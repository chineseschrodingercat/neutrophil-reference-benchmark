from pathlib import Path
import hashlib,json,sys
import numpy as np,pandas as pd
from scipy import sparse
from scipy.special import expit
ROOT=Path(__file__).resolve().parent;P9=ROOT.parent/'phase9_20260913'
sys.path.insert(0,str(P9))
from annotate_chang_rna_only import classify_model
from celltypist.models import Model
import celltypist,anndata

def exact_shared_predict(counts,names,umi,qc,model,return_decision=False):
    features=list(model.classifier.features);lookup={g:i for i,g in enumerate(features)}
    rows=np.asarray([i for i,g in enumerate(names) if g in lookup]);cols=np.asarray([lookup[names[i]] for i in rows])
    assert len(rows)>0
    q=np.flatnonzero(qc);x=counts[rows][:,q].T.tocsr().astype(float)
    x=x.multiply((1e4/umi[q])[:,None]).tocsr();np.log1p(x.data,out=x.data)
    means=model.scaler.mean_[cols] if model.scaler.with_mean else np.zeros(len(cols))
    scales=model.scaler.scale_[cols];base=-means/scales;coef=model.classifier.coef_[:,cols]
    x.data=np.minimum((x.data-means[x.indices])/scales[x.indices],10)-base[x.indices]
    dec=np.asarray(x@coef.T)+base@coef.T+model.classifier.intercept_
    winner=np.argmax(dec,axis=1);lab=np.asarray(model.classifier.classes_)[winner];prob=expit(dec[np.arange(len(winner)),winner])
    return (lab,prob,dec) if return_decision else (lab,prob)

if __name__=='__main__':
    paths={'Low':P9/'reference_model/Immune_All_Low.pkl','High':ROOT.parent/'phase10_20260913/reference_model/Immune_All_High.pkl'}
    models={k:Model.load(v.as_posix()) for k,v in paths.items()};rows=[]
    for gsm in ['GSM5676978','GSM5676979','GSM5676988','GSM5211133']:
        p=ROOT/'prepared_v2_gene_symbols'/gsm;x=sparse.load_npz(p/'counts.npz').tocsc()
        names=pd.read_csv(p/'genes.tsv',sep='\t').gene.astype(str).to_list();f=pd.read_csv(p/'cells.tsv.gz',sep='\t')
        ii=np.flatnonzero(f.frozen_qc_pass.to_numpy())[:64];x=x[:,ii];umi=np.asarray(x.sum(axis=0)).ravel();qc=np.ones(len(ii),bool)
        norm=x.T.astype(float).tocsr().multiply((1e4/umi)[:,None]).tocsr();np.log1p(norm.data,out=norm.data)
        a=anndata.AnnData(norm,obs=pd.DataFrame(index=f.iloc[ii].barcode.astype(str)),var=pd.DataFrame(index=names))
        for key,model in models.items():
            legacy,_=classify_model(x,names,umi,qc,model,True)
            fixed,prob,dec=exact_shared_predict(x,names,umi,qc,model,True)
            actual=celltypist.annotate(a,model=model,majority_voting=False)
            err=float(np.max(np.abs(actual.decision_matrix.to_numpy()-dec)))
            api=actual.predicted_labels.predicted_labels.to_numpy()
            row={'GSM':gsm,'model':key,'n':len(ii),'model_features':len(model.classifier.features),'shared_features':len(set(names)&set(model.classifier.features)),'legacy_api_disagreements':int((legacy!=api).sum()),'corrected_api_disagreements':int((fixed!=api).sum()),'corrected_api_max_abs_decision_error':err,'api_labels':pd.Series(api).value_counts().to_dict(),'legacy_labels':pd.Series(legacy).value_counts().to_dict()}
            rows.append(row);print(json.dumps(row),flush=True)
            assert err<1e-7 and np.array_equal(fixed,api)
    (ROOT/'celltypist_official_api_parity.json').write_text(json.dumps(rows,indent=2)+'\n')
