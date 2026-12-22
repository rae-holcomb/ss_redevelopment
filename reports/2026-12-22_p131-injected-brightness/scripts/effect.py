"""P131 (env ss_arm64, repo root): variation by CCD, sector and era; the amplitude earlier studies really injected; how success depends on amplitude."""
import csv,glob,re,sys,warnings
from pathlib import Path
import numpy as np, pandas as pd, matplotlib.pyplot as plt
warnings.filterwarnings("ignore"); sys.path.insert(0,"claude_files")
import pixel_injection as P
from astropy.io import fits
from astropy.wcs import WCS
R=Path("reports/2026-12-22_p131-injected-brightness"); M="/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p112/cutouts/"
D=pd.read_csv(R/"data/stars.csv"); D=D[D.kind=="real"]; r=D[(D.n_full>=20)&(D.nb<.05)&(D.rms_shift<.02)].copy(); rng=np.random.default_rng(0)
def m(v): v=np.asarray(v); return len(v),round(np.median(v),3),round(np.median(rng.choice(v,(2000,len(v))),1).std(),3)
r["rel"]=r.ratio/r.groupby("tic").ratio.transform("median"); r["era"]=np.digitize(r.sector,[27,56])
rep=r[r.groupby("tic").sector.transform("nunique")>=4]
print("same star, relative to its own median, by sector (>=8 stars)"); sec={s:m(g.groupby("tic").rel.median()) for s,g in rep.groupby("sector") if g.tic.nunique()>=8}; print(sec); v=np.array([x[1] for x in sec.values()]); print("sector-to-sector sd",v.std().round(3))
q=r.groupby(["tic","era"]).ratio.median().unstack()
for a,b in((0,1),(1,2),(0,2)): print("era",b,"/",a,m((q[b]/q[a]).dropna()) if (q[b]/q[a]).notna().sum() else 0)
ccd={k:m(g.groupby("tic").ratio.median()) for k,g in r.groupby(["camera","ccd"])}; print("ccd",ccd)
s=r.groupby("tic").ratio; print("within-star sd",round(s.std().median(),3),"between stars (robust sd)",round(1.4826*(s.median()-s.median().median()).abs().median(),3)); b=r[r.Tmag<8.5].groupby("tic").agg(T=("Tmag","first"),ratio=("ratio","median")); print("brightest\n",b)
# amplitude really injected by the pilot code (0.8-pixel Gaussian, 15,000 e-/s, 3x3 pixels) relative to the star's own light in the same pixels
rows=[]
for t in csv.DictReader(open("datasets/proposed/p112_pilot_stars.csv")):
    if t["group"]!="quiet": continue
    for p in sorted(glob.glob(M+t["tic"]+"/*.fits")):
        sct,cam,ccdn=map(int,re.search(r"s(\d{4})-(\d)-(\d)",Path(p).name).groups()); f=D[(D.tic==int(t["tic"]))&(D.sector==sct)&(D.rms_shift<.02)]
        if not len(f): continue
        h1,h2=fits.getheader(p,1),fits.getheader(p,2); k=[n for n in range(1,30) if h1.get(f"TTYPE{n}")=="FLUX"][0]
        x,y=WCS(h2).all_world2pix(float(t["ra"]),float(t["dec"]),0); sh=(h2["NAXIS2"],h2["NAXIS1"]); w=np.s_[int(round(float(y)))-1:int(round(float(y)))+2,int(round(float(x)))-1:int(round(float(x)))+2]
        g=P.GaussianPSF()(sh,float(y),float(x)); e=P.TessPRF(sct,cam,ccdn,(h1[f"2CRV{k}P"],h1[f"1CRV{k}P"]))(sh,float(y),float(x)); i=int(round(float(y))),int(round(float(x)))
        rows.append((int(t["tic"]),sct,f.ratio.iloc[0],g[w].sum()/(e[w].sum()*f.ratio.iloc[0]),g[i]/(e[i]*f.ratio.iloc[0]),1/f.ratio.iloc[0]))
E=pd.DataFrame(rows,columns="tic sector ratio true_over_nominal_3x3 true_over_nominal_1px prf_default".split()); E.round(4).to_csv(R/"data/amplitudes.csv",index=False)
print("quiet stars",E.tic.nunique(),"star-sectors",len(E)); T=E.groupby("tic").median()
for c in("true_over_nominal_3x3","true_over_nominal_1px","prf_default"): print(c,np.percentile(T[c],[0,16,50,84,100]).round(3))
S=float(T.true_over_nominal_3x3.median())
c=pd.read_csv("reports/2026-12-22_p124-evolving-spots/data/counts.csv"); print(c.kind.unique(),c.part.unique(),c.option.unique(),sorted(c.amp.unique()),c.columns.tolist())
c["n"]=c[["alias","none","success","wrong"]].sum(axis=1); c["era"]=0
sp=c[(c.kind=="spots")&(c.period>=7)&(c.period<=30)].groupby(["option","amp"])[["success","n"]].sum(); sp=(100*sp.success/sp.n).unstack(); print(sp.round(1)); la=np.log(np.array(sp.columns,float))
for f in(S,.88):
    o=pd.DataFrame({a:[np.interp(np.log(a/f),la,sp.loc[k]) if a<.02 else np.nan for k in sp.index] for a in sp.columns},index=sp.index); print("success at a TRUE amplitude if real = nominal x",round(f,3),"\n",(o-sp).round(1))
u=pd.read_csv("reports/2026-12-22_p122-unpopular-tuning/data/judge_answers_by_option.csv"); u=u[u.amp>0]; u["ok"]=u.outcome=="correct"; up=100*u.groupby(["option","amp"]).ok.mean().unstack(); print("P122 correct %\n",up.round(1))
plt.rcParams.update({"font.size":9}); f,ax=plt.subplots(1,2,figsize=(9.5,3.4))
xs=list(sec); ax[0].errorbar(range(len(xs)),[sec[z][1] for z in xs],yerr=[sec[z][2] for z in xs],fmt="o",color="C0",capsize=2); ax[0].set_xticks(range(len(xs)),xs,fontsize=7,rotation=90); ax[0].axhline(1,color="k",lw=1); ax[0].set(xlabel="sector",ylabel="brightness / the star's own median",ylim=(.9,1.06))
for k in sp.index:
    if k in("current","A + B","A + D","triple","reference"): ax[1].plot([100*a for a in sp.columns],sp.loc[k],"o-",label="no TESS pixels" if k=="reference" else k)
for a in(.5,1,2): ax[1].axvline(a*S,color="0.7",ls=":",lw=1)
ax[1].set(xscale="log",xlabel="labelled amplitude [%]  (dotted: true, median star)",ylabel="success, spots at 7-30 d [%]",xticks=[.5,1,2],xticklabels=["0.5","1","2"]); ax[1].minorticks_off(); ax[1].legend(frameon=False,fontsize=8)
for a in ax: a.spines[["top","right"]].set_visible(False)
f.tight_layout(); f.savefig(R/"figures/effect.png",dpi=150)
