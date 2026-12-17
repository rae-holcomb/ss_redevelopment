"""Stage B of the P107 census: all timeseries records of the listed provenances for a TIC list, by target_name batches.
Writes one CSV per batch (atomic, resumable). Output: provenance, tic, sector, t_exptime, obs_id."""
import sys, os, time
import numpy as np, pandas as pd
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from astroquery.mast import Observations
PROVS=['TARS','TESS-SPOC','SPOC','QLP','TGLC','GSFC-ELEANOR-LITE','TASOC','CDIPS','T16']
def run(tics, outdir, bs=100, nw=3):
    out=Path(outdir); out.mkdir(parents=True,exist_ok=True)
    tics=[str(int(t)) for t in tics]
    batches=[tics[i:i+bs] for i in range(0,len(tics),bs)]
    def one(k):
        f=out/f'b{k:05d}.csv'
        if f.exists(): return 'skip'
        t0=time.time()
        for a in range(5):
            try:
                o=Observations.query_criteria(target_name=batches[k], provenance_name=PROVS, dataproduct_type='timeseries'); break
            except Exception as e:
                err=repr(e)[:150]; time.sleep(15*(a+1))
        else: return f'fail {k} {err}'
        cols=['provenance_name','target_name','sequence_number','t_exptime','obs_id']
        d=o[cols].to_pandas() if len(o) else pd.DataFrame(columns=cols)
        tmp=f.with_suffix('.tmp'); d.to_csv(tmp,index=False); os.replace(tmp,f)
        return f'{k} n={len(d)} {time.time()-t0:.1f}s'
    with ThreadPoolExecutor(nw) as ex:
        for r in ex.map(one, range(len(batches))): print(r, flush=True)
if __name__=='__main__':
    lst=pd.read_csv(sys.argv[1]); run(lst.tic.values, sys.argv[2], bs=int(sys.argv[3]) if len(sys.argv)>3 else 100)
