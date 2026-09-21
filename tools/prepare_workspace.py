"""Copy frozen analysis sources to a new workspace and adapt filesystem roots only."""
from pathlib import Path
import argparse,hashlib,json,shutil

repo=Path(__file__).resolve().parents[1]
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--destination',type=Path,required=True)
a=ap.parse_args();dest=a.destination.resolve()
if dest.exists():raise SystemExit('Destination already exists; choose a new workspace to preserve prior results.')
shutil.copytree(repo/'analysis',dest)
changes=[]
for p in sorted(dest.rglob('*')):
    if p.suffix not in {'.py','.R'}:continue
    original=p.read_bytes();s=original.decode('utf-8')
    s=s.replace('C:/P003',dest.as_posix())
    # No scientific rule, input hash or historical lock is rewritten.
    if s.encode('utf-8')!=original:
        p.write_text(s,encoding='utf-8')
        changes.append({'file':p.relative_to(dest).as_posix(),
                        'original_sha256':hashlib.sha256(original).hexdigest(),
                        'relocated_sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
for phase in ['phase9_20260913/reference_model','phase10_20260913/reference_model','phase12_external_identity_20260918/reference']:
    (dest/phase).mkdir(parents=True,exist_ok=True)
(dest/'PATH_ADAPTATIONS.json').write_text(json.dumps({'root':str(dest),'changes':changes,'thresholds_changed':False},indent=2),encoding='utf-8')
print(f'Prepared {dest}; {len(changes)} files received path-only changes.')
