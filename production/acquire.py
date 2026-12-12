"""Check local files. Download only manifest entries explicitly marked download."""
from pathlib import Path
import hashlib,sys,time,csv,requests
def digest(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for block in iter(lambda:f.read(1048576),b''):h.update(block)
 return h.hexdigest()
fail=[]
for r in csv.DictReader(open('data/dataset_manifest.tsv'),delimiter='\t'):
 f=Path(r['expected_filename']);expect=r['checksum']
 if not f.exists() and r['acquisition']=='manual' and f.parent==Path('workbooks'):
  if all((Path('research/final_inputs')/n).is_file() for n in ['sharova_s2.tsv.gz','steinbrecht_kinetics.tsv.gz','alamillo_proteins.tsv.gz']):continue
 if not f.exists() and r['acquisition']=='download' and '--fetch' in sys.argv:
  f.parent.mkdir(exist_ok=True,parents=True);tmp=f.with_suffix(f.suffix+'.part')
  for attempt in range(3):
   try:
    print('Retrieving',f,attempt+1,flush=True)
    with requests.get(r['exact_download_URL'],stream=True,timeout=45) as stream,tmp.open('wb') as g:
     stream.raise_for_status()
     for block in stream.iter_content(1048576):
      if g.tell()+len(block)>150_000_000:raise ValueError('size cap')
      g.write(block)
    if digest(tmp)!=expect:raise ValueError('snapshot hash differs')
    tmp.replace(f);break
   except Exception as e:print(e);tmp.unlink(missing_ok=True);time.sleep(2**attempt)
 if not f.is_file() or (expect!='unavailable' and digest(f)!=expect):fail.append(str(f))
 else:print('Found',f, 'unverified upstream bytes' if expect=='unavailable' else 'SHA256 matched')
if fail:sys.exit('Missing or different inputs. See data/README.md\n'+'\n'.join(fail))
