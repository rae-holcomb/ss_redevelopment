"""Fetch light curves of 5 unlocked validation stars from several HLSPs. Resumable, atomic (astroquery writes .part? -> we download to tmp then rename)."""
import sys, os, shutil
from pathlib import Path
from astroquery.mast import Observations
OUT=Path('/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p107/lc')
TICS=[int(x) for x in sys.argv[1].split(',')]
PROVS=['tars','TESS-SPOC','QLP','TGLC','GSFC-ELEANOR-LITE']
for tic in TICS:
    obs=Observations.query_criteria(target_name=str(tic), provenance_name=PROVS, dataproduct_type='timeseries')
    if False:
        obs=Observations.query_criteria(target_name=[str(tic),f'TIC {tic}'], provenance_name=PROVS)
    print(tic, len(obs), dict(zip(*__import__('numpy').unique(obs['provenance_name'],return_counts=True))), flush=True)
    prods=Observations.get_product_list(obs)
    prods=prods[[str(f).endswith('.fits') and not str(f).endswith('_tp.fits') and str(t)=='SCIENCE' for f,t in zip(prods['productFilename'],prods['productType'])]]
    pmap={str(a):str(b) for a,b in zip(obs['obsid'],obs['provenance_name'])}
    for r in prods:
        d=OUT/str(tic)/pmap.get(str(r['parent_obsid']),pmap.get(str(r['obsID']),'unknown')); d.mkdir(parents=True,exist_ok=True)
        dest=d/r['productFilename']
        if dest.exists(): continue
        tmp=d/('.tmp_'+r['productFilename'])
        res=Observations.download_file(r['dataURI'], local_path=str(tmp), cache=False)
        if res[0]=='COMPLETE': os.replace(tmp,dest)
        else: print('FAIL',r['productFilename'],res,flush=True)
    print(tic,'done',sum(1 for _ in (OUT/str(tic)).rglob('*.fits')),flush=True)
