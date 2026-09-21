"""Export plotted biological units, without graphical jitter or omitted failures."""
from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd

P = Path(__file__).resolve().parent
T = P / 'tables'
O = P / 'source_data'
O.mkdir(exist_ok=True)
methods = ['CellTypist_Low', 'CellTypist_High', 'M4_anchor', 'SingleR_pruned']
records = []

def save(d, name, description):
    file = O / (name + '.tsv')
    d.to_csv(file, sep='\t', index=False)
    records.append({'file': file.name, 'rows': len(d), 'description': description,
                    'sha256': hashlib.sha256(file.read_bytes()).hexdigest()})

h = pd.read_csv(T / 'hatje_sample_errors.tsv', sep='\t')
save(h[(h.denominator == 'nonplatelet') & (h.tissue == 'RBCdepl') & h.domain.isin(['provided_cell_set', 'frozen_QC']) & h.method.isin(methods + ['Author_annotation'])],
     'Figure1_AB', 'Donor/preparation/method absolute error in percentage points; all displayed donor points.')
m = pd.read_csv(T / 'protein_method_metrics_by_sample.tsv', sep='\t')
k = m[(m.dataset == 'kwok') & (m.domain == 'frozen_QC') & m.method.isin(methods)]
d = k.groupby(['donor', 'method'], as_index=False).agg(sensitivity=('sensitivity_end_to_end', 'mean'), FPR=('FPR_conditional_QC', 'mean'))
d['recovery_percent'] = 100 * d.sensitivity
d['FPR_percent'] = 100 * d.FPR
save(d, 'Figure2_AB', 'Participant means; missing negative-control fractions remain NA.')
p = pd.read_csv(T / 'kwok_all_patient_pairs.tsv', sep='\t')
save(p[(p.domain == 'frozen_QC') & p.method.isin(methods)], 'Figure2_C', 'All nine paired changes in percentage points, including batch and protein-reference bounds.')
a = pd.read_csv(T / 'abc_by_donor_subtype.tsv', sep='\t')
a = a[(a.domain == 'frozen_QC') & a.method.isin(methods)]
save(a[a.physical_truth == 'positive'], 'Figure3_A', 'Physically sorted mature positives, two donor aliases; fractions multiply by 100 for display.')
n = a[a.physical_truth == 'negative'].groupby(['method', 'donor'], as_index=False).agg(called=('called', 'sum'), provided=('provided', 'sum'))
n['FPR_percent'] = 100 * n.called / n.provided
save(n, 'Figure3_B', 'All physical negative-control donor aliases, including high-error NK controls.')
save(m[(m.dataset == 'plaque') & (m.domain == 'frozen_QC') & m.method.isin(methods)], 'Figure3_CD', 'All six tissue samples; sensitivity/FPR fractions multiply by 100 for display.')
z = m[(m.dataset == 'kwok') & (m.method == 'SingleR_pruned') & m.domain.isin(['frozen_QC', 'P12_relaxed_QC'])]
d = z.groupby(['domain', 'donor'], as_index=False)[['positive_QC_retention', 'negative_QC_retention']].mean()
d['positive_retention_percent'] = 100 * d.positive_QC_retention
d['negative_retention_percent'] = 100 * d.negative_QC_retention
save(d, 'Figure4_A', 'Participant-mean QC retention for the two independent protein compartments.')
save(p[(p.method == 'SingleR_pruned') & p.domain.isin(['provided_cell_set', 'frozen_QC', 'P12_relaxed_QC'])], 'Figure4_B', 'Same nine patients across fixed computational domains; not extra time points.')
save(pd.read_csv(T / 'QC_by_sample.tsv', sep='\t'), 'Supplement1_A', 'All 99 partitions and their provided-cell/QC counts, including diagnostic accounting.')
save(pd.read_csv(P / 'references/reference_coverage.tsv', sep='\t'), 'Supplement1_B', 'All 54 RNA/protein samples and their positive/negative/unadjudicated counts.')
r = []
for sample in ['S066', 'S066_CONV', 'S090', 'S090_CONV']:
    d = pd.read_csv(P / 'references' / ('kwok__' + sample + '.tsv.gz'), sep='\t', usecols=['barcode', 'sample', 'protein_reference', 'ADT_CD15', 'ADT_CD16'])
    d['x_CD15_log10_1p'] = np.log10(1 + d.ADT_CD15)
    d['y_CD16_log10_1p'] = np.log10(1 + d.ADT_CD16)
    r.append(d)
save(pd.concat(r, ignore_index=True), 'Supplement2_ABCD', 'All measured cells in the four illustrative protein panels; classification used the complete marker rule.')
(O / 'SOURCE_DATA_INDEX.json').write_text(json.dumps(records, indent=2) + '\n')
print('SOURCE_DATA_TABLES', len(records))
