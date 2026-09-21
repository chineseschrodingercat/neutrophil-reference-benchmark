"""Validate the delivered benchmark, including failed/rejected observations."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib, json, re, sys
import numpy as np
import pandas as pd

P = Path(__file__).resolve().parent
ROOT = P.parent
T = P / 'tables'
DOMAINS = ['provided_cell_set', 'frozen_QC', 'P12_relaxed_QC']
METHODS = {'M4_anchor', 'CellTypist_Low', 'CellTypist_High', 'SingleR_pruned', 'SingleR_raw'}
checks = []

def check(name, passed, details=None):
    checks.append({'check': name, 'passed': bool(passed), 'details': details})

def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def read(relative):
    return json.loads((P / relative).read_text(encoding='utf-8'))

def primary_digest(path):
    d = pd.read_csv(path, sep='\t')
    d = d[d.domain.isin(DOMAINS)].reset_index(drop=True)
    return hashlib.sha256(d.to_csv(index=False, sep='\t').encode()).hexdigest()

def main():
    status = read('tables/aggregation_status.json')
    check('all_99_partitions_aggregated', status.get('all_complete') and
          all(status.get(k) == 99 for k in ['samples_expected', 'RNA_completed', 'SingleR_completed', 'doublet_completed']), status)
    check('provided_cell_total', status.get('rows_in_analysis') == 629185)
    lock = read('ANALYSIS_LOCK.json')
    corrected = read('RUNTIME_CORRECTIONS_HASHES.json')['hashes']
    scheduling = read('audit/scheduling_amendment.json')
    corrected['run_reference_methods.R'] = scheduling['file_sha256']
    for file, expected in lock['protocol_and_methods'].items():
        f = Path(file)
        expected = corrected.get(f.name, expected)
        check('analysis_hash:' + f.name, f.exists() and sha(f) == expected)
    check('priority_SingleR_scheduling_hash', sha(P / 'run_singleR_priority.R') == scheduling['priority_only_sha256'])
    for row in lock['frozen_legacy_inputs']:
        check('legacy_hash:' + row['file'], sha(ROOT / row['file']) == row['sha256'])
    refs = read('references/reference_construction_complete.json')
    cell_reference_names = [f for f in refs['reference_files_sha256'] if '__' in f and f.endswith('.tsv.gz')]
    check('protein_reference_54_files', len(cell_reference_names) == 54)
    for file, expected in refs['reference_files_sha256'].items():
        check('protein_reference_hash:' + file, sha(P / 'references' / file) == expected)
    check('protein_reference_excludes_RNA_and_outcomes', not any(refs[k] for k in [
        'RNA_values_read', 'RNA_predictions_read', 'author_cell_annotations_read',
        'clinical_outcomes_read', 'marker_thresholds_selected_against_RNA']))

    q = pd.read_csv(T / 'QC_by_sample.tsv', sep='\t')
    inventory = pd.read_csv(P / 'audit/prepared_inventory.tsv', sep='\t')
    expected_cells = {'hatje': 322323, 'kwok': 272993, 'abc': 7643, 'plaque': 26226}
    expected_partitions = {'hatje': 21, 'kwok': 48, 'abc': 24, 'plaque': 6}
    check('source_cell_counts', q.groupby('dataset').provided.sum().to_dict() == expected_cells)
    check('source_partition_counts', q.groupby('dataset').size().to_dict() == expected_partitions)
    check('QC_first_failure_accounting', (q.provided == q.frozen_QC + q.first_fail_UMI + q.first_fail_genes + q.first_fail_mito).all())
    check('doublet_class_accounting', (q.provided == q.doublet_flags + q.doublet_singlets + q.doublet_not_evaluated).all())
    detailed = []
    class_counts = {}
    for _, inv in inventory.iterrows():
        key = str(inv.dataset) + '__' + str(inv['sample'])
        folder = P / 'inputs' / key
        base = pd.read_csv(folder / 'cells.tsv.gz', sep='\t', usecols=['barcode', 'donor', 'umi', 'detected_genes', 'mt_pct', 'frozen_QC', 'P12_relaxed_QC'])
        names = base.barcode.tolist()
        valid = len(base) == int(inv.cells) and base.barcode.is_unique
        for rel in [P / 'rna' / (key + '.tsv.gz'), P / 'R_results' / key / 'SingleR.tsv.gz', P / 'R_results' / key / 'scDblFinder.tsv.gz']:
            if not rel.exists():
                valid = False
                continue
            d = pd.read_csv(rel, sep='\t', usecols=['barcode'])
            valid = valid and d.barcode.is_unique and d.barcode.tolist() == names
        if inv.dataset in ['kwok', 'plaque']:
            d = pd.read_csv(P / 'references' / (key + '.tsv.gz'), sep='\t', usecols=['barcode', 'protein_reference'])
            valid = valid and d.barcode.is_unique and d.barcode.tolist() == names and d.protein_reference.isin(['positive', 'negative', 'unknown']).all()
        qc = (base.umi >= 300) & (base.detected_genes >= 200) & (base.mt_pct <= 20)
        alternative = base.detected_genes.between(100, 2500) & (base.mt_pct < 10)
        qcvalid = np.array_equal(qc, base.frozen_QC) and np.array_equal(alternative, base.P12_relaxed_QC)
        dbpath = P / 'R_results' / key / 'scDblFinder.tsv.gz'
        if dbpath.exists():
            db = pd.read_csv(dbpath, sep='\t')
            for label, count in db.scDblFinder_class.value_counts().items():
                class_counts[label] = class_counts.get(label, 0) + int(count)
        detailed.append({'partition': key, 'n': len(base), 'barcodes_exact': bool(valid), 'QC_exact': bool(qcvalid)})
    check('all_partition_barcodes_and_QC', all(r['barcodes_exact'] and r['QC_exact'] for r in detailed))
    (P / 'audit/partition_verification.json').write_text(json.dumps(detailed, indent=2) + '\n')

    coverage = pd.read_csv(P / 'references/reference_coverage.tsv', sep='\t')
    check('protein_reference_accounting', (coverage.n == coverage.positive + coverage.negative + coverage.unknown).all())
    refcounts = coverage.groupby('dataset')[['n', 'positive', 'negative', 'unknown']].sum().astype(int).to_dict('index')
    check('protein_reference_totals', refcounts == {
        'kwok': {'n': 272993, 'positive': 148138, 'negative': 19026, 'unknown': 105829},
        'plaque': {'n': 26226, 'positive': 68, 'negative': 6363, 'unknown': 19795}}, refcounts)
    metric = pd.read_csv(T / 'protein_method_metrics_by_sample.tsv', sep='\t')
    complete_methods = True
    for keys, group in metric.groupby(['dataset', 'sample', 'domain']):
        complete_methods &= len(group) == 5 and set(group.method) == METHODS
    check('all_protein_methods_and_domains', complete_methods and len(metric) == 54 * 5 * 4)
    check('positive_recovery_accounting', ((metric.tp + metric.positive_rejected <= metric.reference_positive_retained) &
          (metric.reference_positive_retained <= metric.reference_positive)).all())
    check('negative_rejection_accounting', (metric.fp + metric.tn_assigned + metric.negative_rejected == metric.reference_negative_retained).all())
    check('all_unknown_cells_in_reference_bounds', np.allclose(metric.reference_upper_percent - metric.reference_lower_percent, 100 * metric.reference_unknown / metric.n_provided))

    pairs = pd.read_csv(T / 'kwok_all_patient_pairs.tsv', sep='\t')
    check('all_nine_pairs_each_method_domain', all(len(g) == 9 and g.patient.nunique() == 9 and g.same_batch.sum() == 3
          for _, g in pairs.groupby(['domain', 'method'])) and len(pairs) == 4 * 5 * 9)
    check('Kwok_39_participants', q[q.dataset == 'kwok'].donor.nunique() == 39)
    check('Hatje_6_distinct_donors', q[q.dataset == 'hatje'].donor.nunique() == 6)
    recon = pd.read_csv(T / 'hatje_author_fraction_reconciliation.tsv', sep='\t')
    check('Hatje_author_roundtrip', len(recon) == 21 and (recon.abs_difference <= .005).all())
    flow = pd.read_csv(T / 'hatje_sample_errors.tsv', sep='\t')
    check('Hatje_all_denominators_methods_domains', len(flow) == 21 * 2 * 4 * 6)
    scope = read('audit/Kwok_source_QC_metric_parity.json')['rows']
    check('Kwok_source_count_and_QC_parity', len(scope) == 48 and all(
        r['RNA_totals_equal'] and r['RNA_gene_counts_equal'] and r['mitochondrial_numerators_equal'] and
        r['frozen_QC_difference_if_source_pct_used'] == 0 and r['alternative_QC_difference_if_source_pct_used'] == 0 for r in scope))
    api = read('audit/celltypist_native_parity.json')
    check('CellTypist_native_API_parity', len(api) == 8 and all(r['labels_equal'] and r['max_abs_error'] < 1e-10 for r in api))
    api = read('audit/SingleR_native_parity.json')
    check('SingleR_native_API_parity', len(api) == 4 and all(r['labels_identical'] and r['pruning_identical'] and r['max_neutrophil_score_difference'] < 1e-10 for r in api.values()))
    prior = read('audit/primary_results_before_doublet_completion.json')
    for name, expected in prior['primary_tables'].items():
        check('primary_results_unchanged:' + name, primary_digest(T / name) == expected)
    for entry in read('figures/figure_metadata.json'):
        check('figure_sources:' + entry['name'], all(sha(T / f) == h for f, h in entry['source_tables'].items()) and bool(entry['source_tables']))
        check('figure_geometry:' + entry['name'], 80 <= entry['width_mm'] <= 184 and entry['no_gridlines'])
    pdfs = read('figures/pdf_quality_checks.json')
    check('six_editable_Arial_PDF_exports', len(pdfs) == 6 and all(r['pages'] == 1 and r['all_Arial'] and r['all_fonts_embedded'] and r['text_characters'] > 100 and sha(P / 'figures' / r['file']) == r['sha256'] for r in pdfs))
    check('primary_plot_rasters_unchanged_after_diagnostics', all(read('audit/final_figure_raster_parity.json').values()))
    check('fresh_R_checkpoint_invocation_completed', read('audit/final_checkpoint_run.json')['fresh_invocation_exit_code'] == 0)
    source_data = read('source_data/SOURCE_DATA_INDEX.json')
    check('all_11_figure_source_tables', len(source_data) == 11 and all(sha(P / 'source_data' / r['file']) == r['sha256'] for r in source_data))
    for filename in ['PHASE14_DECISION.md', 'METHODS_DRAFT.md', 'MANUSCRIPT_RESULTS_DRAFT.md', 'FIGURE_LEGENDS.md', 'EVIDENCE_LEDGER.tsv', 'audit/environment_python.json']:
        check('deliverable_exists:' + filename, (P / filename).is_file())
    broken = []
    for file in P.glob('*.md'):
        for target in re.findall(r'\]\(([^)]+)\)', file.read_text(encoding='utf-8')):
            target = target.strip('<>')
            if target.startswith(('https://', 'http://', '#')):
                continue
            path = Path(target) if Path(target).is_absolute() else file.parent / target
            if not path.exists() and path.resolve() != (P / 'VERIFICATION.json').resolve():
                broken.append({'document': file.name, 'target': target})
    check('document_local_links_resolve', not broken, broken)
    result = {'utc': datetime.now(timezone.utc).isoformat(), 'all_passed': all(c['passed'] for c in checks),
              'n_checks': len(checks), 'failed_checks': [c for c in checks if not c['passed']],
              'doublet_diagnostic_class_counts': class_counts,
              'important_scope': 'Verification checks execution and accounting, not universal model validity or biological causality.',
              'checks': checks}
    (P / 'VERIFICATION.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: result[k] for k in ['all_passed', 'n_checks', 'failed_checks', 'doublet_diagnostic_class_counts']}))
    if not result['all_passed']:
        sys.exit(1)

if __name__ == '__main__':
    main()
