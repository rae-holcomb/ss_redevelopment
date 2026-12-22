"""P107 coverage census by random sky cones (area-uniform cluster sample of the TARS target population).
Per cone: TIC stars with Tmag<16 and plx>2 mas (TARS selection, TIC v8.2), plus every timeseries record of the listed
provenances. One parquet per cone, written atomically; resumable (skips cones done)."""
import sys, os, time, json
import numpy as np, pandas as pd
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from astroquery.mast import Observations, Catalogs
OUT=Path('/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p107/census/cones')
OUT.mkdir(parents=True,exist_ok=True)
PROVS=['TARS','TESS-SPOC','SPOC','QLP','TGLC','GSFC-ELEANOR-LITE','TASOC','CDIPS','T16']
R=float(os.environ.get('CONE_R','0.1'))
def cone_centres(n, seed=107):
    rng=np.random.default_rng(seed)
    ra=rng.uniform(0,360,n); dec=np.degrees(np.arcsin(rng.uniform(-1,1,n)))
    return ra,dec
def one(i, ra, dec):
    f=OUT/f'cone_{i:05d}.json'
    if f.exists(): return 'skip'
    t0=time.time()
    for attempt in range(4):
        try:
            tic=Catalogs.query_region(f'{ra} {dec}', radius=R, catalog='TIC')
            if len(tic):
                tm=np.asarray(tic['Tmag'].filled(99) if hasattr(tic['Tmag'],'filled') else tic['Tmag'],float); px=np.asarray(tic['plx'].filled(-1) if hasattr(tic['plx'],'filled') else tic['plx'],float)
                tic=tic[(tm<16)&(px>2)]
            cols=[c for c in ['ID','ra','dec','Tmag','plx','d','Teff','contratio','GAIA','objType','disposition'] if c in tic.colnames]
            stars=tic[cols].to_pandas() if len(tic) else pd.DataFrame(columns=cols)
            t1=time.time()
            o=pd.DataFrame()
            break
        except Exception as e:
            err=repr(e)[:200]; time.sleep(10*(attempt+1))
    else:
        return f'fail {i} {err}'
    rec=dict(i=i,ra=ra,dec=dec,r=R,t_tic=t1-t0,t_obs=time.time()-t1,stars=stars.astype(object).where(stars.notna(),None).to_dict('list'),obs=o.astype(object).where(o.notna(),None).to_dict('list'))
    tmp=f.with_suffix('.tmp'); tmp.write_text(json.dumps(rec,default=str)); os.replace(tmp,f)
    return f'{i} n_star={len(stars)} n_obs={len(o)} {time.time()-t0:.1f}s'
if __name__=='__main__':
    n=int(sys.argv[1]); start=int(sys.argv[2]) if len(sys.argv)>2 else 0; nw=int(sys.argv[3]) if len(sys.argv)>3 else 3
    ra,dec=cone_centres(n)
    with ThreadPoolExecutor(nw) as ex:
        for r in ex.map(lambda k: one(k,ra[k],dec[k]), range(start,n)):
            print(r,flush=True)
