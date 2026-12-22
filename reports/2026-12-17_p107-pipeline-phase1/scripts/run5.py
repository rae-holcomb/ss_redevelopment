import sys, json, numpy as np, pandas as pd
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import lcstats as L
ROOT='/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p107/lc'
tics=[int(x) for x in sys.argv[1].split(',')]
mask_rows=[]; junc_rows=[]; ramp_rows=[]; lvl_rows=[]; hdr_rows=[]
for tic in tics:
    for prov,col in [('TARS','raw'),('TESS-SPOC','raw'),('TESS-SPOC','pdc'),('QLP','raw'),('TGLC','raw'),('GSFC-ELEANOR-LITE','raw')]:
        fs=L.star_files(ROOT,tic,prov)
        per={}
        for s,f in fs.items():
            d=L.read(f,prov,col); t,rf,med=L.normalised(prov,d)
            per[s]=(t,rf); lvl_rows.append(dict(tic=tic,prov=prov,col=col,sector=s,median=med))
            ramp_rows.append(dict(tic=tic,prov=prov,col=col,sector=s,ramp=L.ramp_amp(t,rf),rms=np.nanstd(rf),n=len(t)))
            if prov=='TARS':
                h=d['header']; hdr_rows.append(dict(tic=tic,sector=s,PER1=h.get('PER1'),PER2=h.get('PER2'),SNR=h.get('SNR'),APERTURE=h.get('APERTURE')))
        for j in L.junctions(per): junc_rows.append(dict(tic=tic,prov=prov,col=col,**j))
    tf=L.star_files(ROOT,tic,'TARS'); sf=L.star_files(ROOT,tic,'TESS-SPOC')
    for s in sorted(set(tf)&set(sf)):
        r=L.masking_vs_spoc(L.read(tf[s],'TARS'),L.read(sf[s],'TESS-SPOC'))
        bits=r.pop('bits'); r.update(tic=tic,sector=s,bits=json.dumps(bits)); mask_rows.append(r)
out=sys.argv[2]
for n,r in [('mask',mask_rows),('junc',junc_rows),('ramp',ramp_rows),('level',lvl_rows),('tarshdr',hdr_rows)]:
    pd.DataFrame(r).to_csv(f'{out}_{n}.csv',index=False)
print('ok')
