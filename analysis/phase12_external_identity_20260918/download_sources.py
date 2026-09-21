from pathlib import Path
import concurrent.futures, gzip, hashlib, json, time
import requests

ROOT=Path(__file__).resolve().parent
RAW=ROOT/'source_raw'
RAW.mkdir(exist_ok=True)

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20), b''): h.update(b)
    return h.hexdigest()

def download(url):
    p=RAW/url.rsplit('/',1)[-1]
    t=time.time()
    try:
        if not p.exists():
            with requests.get(url,stream=True,timeout=(30,120)) as r:
                r.raise_for_status()
                expected=int(r.headers.get('Content-Length',0))
                with p.with_suffix(p.suffix+'.part').open('wb') as f:
                    for b in r.iter_content(1<<20): f.write(b)
                actual=p.with_suffix(p.suffix+'.part').stat().st_size
                if expected and actual!=expected: raise ValueError((expected,actual))
                p.with_suffix(p.suffix+'.part').replace(p)
        row={'url':url,'file':str(p),'bytes':p.stat().st_size,'sha256':sha(p),'status':'downloaded','seconds':round(time.time()-t,2)}
    except Exception as e: row={'url':url,'status':'failed','error':repr(e)}
    print(json.dumps(row),flush=True)
    return row

def parse(p,study):
    rows=[]
    for line in gzip.open(p,'rt'):
        line=line.strip()
        if line.startswith('^SAMPLE'): rows.append({'study':study,'GSM':line.split(' = ')[1],'files':[],'characteristics':[]})
        elif rows:
            for field,key in [('!Sample_title','title'),('!Sample_organism_ch1','organism')]:
                if line.startswith(field+' = '): rows[-1][key]=line.split(' = ',1)[1]
            if line.startswith('!Sample_characteristics_ch1'):rows[-1]['characteristics'].append(line.split(' = ',1)[1])
            if line.startswith('!Sample_supplementary_file'):rows[-1]['files'].append(line.split(' = ',1)[1].replace('ftp://','https://'))
    return rows

if __name__=='__main__':
    audit=[]; samples=[]
    for study in ['GSE188288','GSE163834']:
        prefix=study[:-3]+'nnn'
        u=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{study}/soft/{study}_family.soft.gz'
        audit.append(download(u))
        samples.extend(parse(RAW/(study+'_family.soft.gz'),study))
    samples=[s for s in samples if s.get('organism')=='Homo sapiens']
    (ROOT/'sample_manifest.json').write_text(json.dumps(samples,indent=2)+'\n')
    urls=[u for s in samples for u in s['files'] if u.startswith('https://')]
    with concurrent.futures.ThreadPoolExecutor(3) as ex:
        for row in ex.map(download,urls):
            audit.append(row)
            (ROOT/'download_manifest.json').write_text(json.dumps(audit,indent=2)+'\n')
    (ROOT/'download_manifest.json').write_text(json.dumps(audit,indent=2)+'\n')
