"""Validate archived source integrity and, when present, regenerated statistics."""
from pathlib import Path
import ast,csv,hashlib,json,math

repo=Path(__file__).resolve().parents[1]
provenance=json.loads((repo/'PROVENANCE.json').read_text(encoding='utf-8'))
for r in provenance['unchanged_source_files']:
    p=repo/r['path']
    assert p.is_file(),r['path']
    assert hashlib.sha256(p.read_bytes()).hexdigest()==r['sha256'],r['path']
for p in repo.rglob('*.py'):
    if not any(x in p.parts for x in ['workspace','.venv','results']):
        ast.parse(p.read_text(encoding='utf-8'),filename=str(p))
observed=repo/'results/statistical_check/statistical_annotations.tsv'
if observed.exists():
    def read(p):
        with p.open(encoding='utf-8',newline='') as f:return {r['test_id']:r for r in csv.DictReader(f,delimiter='\t')}
    expected=read(repo/'figure_inputs/statistical_annotations.tsv');actual=read(observed)
    assert actual.keys()==expected.keys()
    for k in expected:
        for col in ['p_raw','p_Holm','n_units','n_non_tied','n_positive','n_negative','n_tied','mean_difference']:
            assert math.isclose(float(expected[k][col]),float(actual[k][col]),rel_tol=1e-12,abs_tol=1e-12),(k,col)
        assert expected[k]['annotation']==actual[k]['annotation'],k
    print('All seven recomputed sign tests and annotations match.')
manifest=repo/'RELEASE_MANIFEST.json'
if manifest.exists():
    for r in json.loads(manifest.read_text(encoding='utf-8'))['files']:
        assert hashlib.sha256((repo/r['path']).read_bytes()).hexdigest()==r['sha256'],r['path']
print(f"Verified {len(provenance['unchanged_source_files'])} frozen files and Python syntax.")
