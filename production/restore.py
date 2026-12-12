"""Prepare excluded plotting inputs locally. No network calls."""
import argparse, csv, gzip, hashlib, io
from pathlib import Path
import pandas as pd
import numpy as np

root = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--protein', type=Path, help='Directory with mmc5.xlsx and mmc7.xlsx')
p.add_argument('--extracted', type=Path, help='Existing local alamillo_proteins.tsv.gz')
p.add_argument('--respiration', type=Path, help='Local Birket Table 1 TSV in the documented schema')
p.add_argument('--check', action='store_true', help='Validate all three restored input views')
args = p.parse_args()
if not any(vars(args).values()):
    p.error('See data/README.md for local acquisition and options')
targets = ['inputs/birket_table1.tsv','recovered/incorporation.tsv.gz','recovered/quality_counts.tsv.gz']
with (root/'data/local_inputs.tsv').open() as f:
    hashes = {r['path']: r['sha256_uncompressed'] for r in csv.DictReader(f,delimiter='\t')}

def validate(key, payload):
    if hashlib.sha256(payload).hexdigest() != hashes[key]:
        raise SystemExit('Local content differs from the archived view for '+key+'. Check source edition, ordering and formatting.')

def put(key, payload):
    validate(key,payload)
    f = root/'source_data'/key
    f.write_bytes(gzip.compress(payload,mtime=0) if key.endswith('.gz') else payload)
    print('Verified and installed locally',key)

if args.respiration:
    raw=args.respiration.read_text(encoding='utf-8-sig').rstrip('\n')+'\n'
    put(targets[0],raw.encode())
if args.protein or args.extracted:
    if args.extracted:
        d=pd.read_table(args.extracted)
    else:
        a={'UniProt':'uniprot','Protein_k':'self_rate','Protein_R2':'self_r2'}
        b={'UniProt':'uniprot','Protein_k_Differentiation':'exit_rate','Protein_R2_Differentiation':'exit_r2'}
        def load(name,cols):
            return pd.read_excel(args.protein/name,usecols=list(cols)).rename(columns=cols)
        d=load('mmc5.xlsx',a).merge(load('mmc7.xlsx',b),on='uniprot',how='outer',validate='one_to_one')
        d=pd.read_table(io.StringIO(d.to_csv(sep='\t',index=False)))
    d=d.dropna(subset=['self_rate','exit_rate']).copy()
    d['delta_per_h']=d.exit_rate-d.self_rate
    # Use the publication pipeline's intermediate precision and row order.
    d=pd.read_table(io.StringIO(d.to_csv(sep='\t',index=False,float_format='%.10g')))
    xy=pd.DataFrame(dict(log_self=np.log(d.self_rate),log_exit=np.log(d.exit_rate),
        selected=(d.self_r2>=.7)&(d.exit_r2>=.7),delta=d.delta_per_h)).sort_values('log_self')
    quality=d.groupby(['self_r2','exit_r2']).size().reset_index(name='frequency')
    for key,frame in zip(targets[1:],[xy,quality]):
        put(key,frame.to_csv(sep='\t',index=False).encode())
if args.check:
    for key in targets:
        f=root/'source_data'/key
        if not f.is_file():raise SystemExit('External input required for '+key+'. See data/README.md and production/restore.py.')
        validate(key,gzip.decompress(f.read_bytes()) if key.endswith('.gz') else f.read_bytes())
    print('All external plot inputs match the original numerical views.')
