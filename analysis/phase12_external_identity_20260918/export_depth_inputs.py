from pathlib import Path
import gzip,hashlib,json
import numpy as np
from scipy import io,sparse
ROOT=Path(__file__).resolve().parent
for s in json.loads((ROOT/'sample_manifest.json').read_text()):
    gsm=s['GSM'];p=ROOT/'prepared_v2_gene_symbols'/gsm;q=ROOT/'R_inputs'/gsm;q.mkdir(exist_ok=True)
    x=sparse.load_npz(p/'counts.npz').tocsc()
    for fraction in [.5,.25]:
        f=q/('candidates_depth'+str(fraction)+'.mtx.gz')
        if f.exists():continue
        seed=120918+int(hashlib.sha256((gsm+str(fraction)).encode()).hexdigest()[:8],16)
        rng=np.random.default_rng(seed);xx=x.copy();xx.data=rng.binomial(xx.data.astype(np.int64),fraction).astype(np.int32);xx.eliminate_zeros()
        with gzip.open(f,'wb',compresslevel=1) as g:io.mmwrite(g,xx)
    print('depth inputs ready',gsm,flush=True)
