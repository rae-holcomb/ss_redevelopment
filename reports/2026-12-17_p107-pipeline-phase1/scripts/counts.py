from astroquery.mast import Observations
import sys
for p in sys.argv[1:]:
    try: n=Observations.query_criteria_count(provenance_name=p, dataproduct_type='timeseries')
    except Exception as e: n=repr(e)[:100]
    print(p,n,flush=True)
