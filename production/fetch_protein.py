"""Opt-in retrieval of two PMC supplements for local use, after checking terms."""
import csv,hashlib,time
from pathlib import Path
import requests
with open('data/dataset_manifest.tsv') as f:
    rows=[r for r in csv.DictReader(f,delimiter='\t') if r['resource_name']=='Alamillo supplement']
for r in rows:
    path=Path(r['expected_filename'])
    if str(path) not in ['workbooks/mmc5.xlsx','workbooks/mmc7.xlsx']:raise ValueError(path)
    url='https://pmc-oa-opendata.s3.amazonaws.com/PMC12296481.1/'+path.name
    if url!=r['exact_download_URL']:raise ValueError(url)
    path.parent.mkdir(exist_ok=True)
    if not path.exists():
        for attempt in range(3):
            try:
                print('Fetching',path,'attempt',attempt+1,flush=True)
                with requests.get(url,stream=True,timeout=45) as response:
                    response.raise_for_status()
                    raw=response.raw.read(2000001)
                if len(raw)>2000000 or hashlib.sha256(raw).hexdigest()!=r['checksum']:
                    raise ValueError('Unexpected workbook version')
                with path.open('xb') as f:f.write(raw)
                break
            except requests.RequestException:
                if attempt==2:raise
                time.sleep(2**attempt)
    if hashlib.sha256(path.read_bytes()).hexdigest()!=r['checksum']:
        raise ValueError('Existing workbook differs, preserved '+str(path))
    print('Verified',path)
