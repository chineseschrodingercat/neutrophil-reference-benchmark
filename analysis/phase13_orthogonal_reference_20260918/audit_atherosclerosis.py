from pathlib import Path
import gzip,json,pandas as pd,scipy.io as sio,numpy as np,sys
sys.stdout.reconfigure(encoding='utf-8')
P=Path(__file__).resolve().parent; O=P/'audit';O.mkdir(exist_ok=True)
raw=gzip.decompress((P/'source_raw/GSE253904_family.soft.gz').read_bytes()).decode()
rows=[]
for block in raw.split('^SAMPLE = ')[1:]:
 lines=block.splitlines();gsm=lines[0];title=next(l.split(' = ',1)[1] for l in lines if l.startswith('!Sample_title'));files=[l.split(' = ',1)[1].split('/')[-1] for l in lines if l.startswith('!Sample_supplementary') and 'ftp://' in l]
 if not files:continue
 info={}
 for l in lines:
  if l.startswith('!Sample_characteristics'):
   k,v=l.split(' = ',1)[1].split(': ',1);info[k.lower()]=v
 ff=next(f for f in files if 'features' in f);bf=next(f for f in files if 'barcodes' in f);mf=next(f for f in files if 'matrix' in f)
 features=pd.read_csv(P/'atherosclerosis'/ff,sep='\t',header=None);barcodes=gzip.decompress((P/'atherosclerosis'/bf).read_bytes()).decode().splitlines();matrix=sio.mmread(P/'atherosclerosis'/mf).tocsr()
 assert matrix.shape==(len(features),len(barcodes))
 antibody=(features[2]=='Antibody Capture').to_numpy();rna=(features[2]=='Gene Expression').to_numpy()
 row=dict(gsm=gsm,sample=title.split(',')[0],source_title=title,cells=len(barcodes),features=len(features),RNA_features=int(rna.sum()),ADT_features=int(antibody.sum()),symptom=info.get('symptom presence'),barcode_unique=len(barcodes)==len(set(barcodes)),RNA_sum=int(matrix[rna].sum()),ADT_sum=int(matrix[antibody].sum()))
 for marker in ['CD66b','CD15','CD16','CD14','CD193','CD3','CD19','CD56']:
  idx=np.where(antibody & (features[0]==marker).to_numpy())[0];row[marker+'_present']=len(idx)==1
 if antibody.any():
  pd.DataFrame(matrix[antibody].T.toarray(),index=barcodes,columns=features.loc[antibody,0]).to_csv(O/(gsm+'_ADT_counts.tsv.gz'),sep='\t',compression='gzip')
 rows.append(row)
pd.DataFrame(rows).to_csv(O/'atherosclerosis_sample_inventory.tsv',sep='\t',index=False)
print(pd.DataFrame(rows)[['gsm','sample','cells','RNA_features','ADT_features','symptom','CD66b_present']].to_string(index=False))
print('Total cells',sum(r['cells'] for r in rows),'ADT cells',sum(r['cells'] for r in rows if r['ADT_features']))
