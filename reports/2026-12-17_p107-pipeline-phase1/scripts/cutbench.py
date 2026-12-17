import time, sys, os, json
from pathlib import Path
from astroquery.mast import Tesscut
OUT=Path('/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p107/cutouts'); OUT.mkdir(exist_ok=True)
ra,dec=261.348000099198, 53.3201918816713
res=[]
for sec in [int(x) for x in sys.argv[1].split(',')]:
    d=OUT/f's{sec}'; d.mkdir(exist_ok=True)
    if list(d.glob('*.fits')): continue
    t0=time.time()
    m=Tesscut.download_cutouts(coordinates=f'{ra} {dec}', size=50, sector=sec, path=str(d))
    dt=time.time()-t0
    f=list(d.glob('*.fits'))[0]
    res.append(dict(sector=sec, seconds=dt, mb=f.stat().st_size/1e6))
    print(res[-1], flush=True)
with open(OUT/'download_times.jsonl','a') as fh:
    for r in res: fh.write(json.dumps(r)+'\n')
