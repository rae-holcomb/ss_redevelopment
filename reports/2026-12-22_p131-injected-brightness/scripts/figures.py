"""P131 (env ss_arm64, from the repo root): figures and headline numbers from data/stars.csv and data/stamps.npz."""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
import matplotlib.pyplot as plt
R=Path("reports/2026-12-22_p131-injected-brightness"); sys.path.insert(0,"claude_files")
import pixel_injection as P
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False})
D=pd.read_csv(R/"data/stars.csv"); rng=np.random.default_rng(0)
cat=D[(D.n_full>=20)&(D.nb<.05)]; good=cat[cat.rms_shift<.02]; real,added=good[good.kind=="real"],good[good.kind=="added"]
def med(g):
    m=g.groupby("tic").ratio.median().values; return len(m),np.median(m),np.median(rng.choice(m,(4000,len(m))),1).std(),*np.percentile(m,[16,84])
S=real.groupby("tic").ratio.median(); n,m,e,lo,hi=med(real)
print(f"stars {n}, star-sectors {len(real)}: {m:.3f} +- {e:.3f} (16-84%: {lo:.3f}-{hi:.3f}); added {len(added)}: {added.ratio.median():.3f} [{np.percentile(added.ratio,16):.3f} {np.percentile(added.ratio,84):.3f}]")
allr=cat[cat.kind=="real"]; print("no misfit cut",med(allr),"failed fits",(allr.rms_shift>.05).sum(),allr[allr.rms_shift>.05].tic.nunique(),"of",len(allr),allr.tic.nunique())
print("7x7 / 5x5",real.ratio7.median(),real.ratio.median())
f,ax=plt.subplots(figsize=(7,3.4)); b=np.arange(.85,1.3,.01)
ax.hist(added.ratio,b,weights=np.full(len(added),1/len(added)),color="0.7",label=f"test stars added by us ({len(added)})"); ax.hist(S,b,weights=np.full(n,1/n),histtype="step",lw=2,color="C0",label=f"real stars ({n})")
ax.axvline(1,color="k",lw=1); ax.axvline(m,color="C0",ls="--"); ax.set(xlabel="measured brightness / assumed brightness",ylabel="share of stars"); ax.legend(frameon=False); f.tight_layout(); f.savefig(R/"figures/brightness.png",dpi=150)
z=np.load("reports/2026-12-22_p126-pixel-injection/data/star_images.npz"); o=[]
for im,q in zip(z["images"].astype(float),z["meta"]):
    r,c=q[6],q[7]; k=P.TessPRF(int(q[1]),int(q[2]),int(q[3]),(q[4],q[5]))((11,11),r,c); i,j=int(round(r)),int(round(c)); s,w=np.s_[i-1:i+2,j-1:j+2],np.s_[i-2:i+3,j-2:j+3]
    x=np.linalg.lstsq(np.column_stack([k[w].ravel(),np.ones(25)]),im[w].ravel(),rcond=None)[0]; fl=P.star_flux(q[8], P.PILOT_TMAG10_E_PER_S); o.append((im[s].sum()/k[s].sum()/fl,x[0]/fl))
o=np.array(o); print("43 star-sectors: old",np.percentile(o[:,0],[16,50,84]).round(3),"background fitted",np.percentile(o[:,1],[16,50,84]).round(3))
f,ax=plt.subplots(figsize=(6.4,2.6))
for y,(l,v) in enumerate((("this check: 176 stars,\nneighbours modelled",S.values),("same 43, local\nbackground fitted",o[:,1]),("earlier: 43 star-sectors,\nfaintest-pixel background",o[:,0]))):
    a,q,c=np.percentile(v,[16,50,84]); ax.errorbar(q,y,xerr=[[q-a],[c-q]],fmt="o",color="C0",capsize=3); ax.text(q,y+.17,f"{q:.2f}",ha="center"); ax.text(.965,y,l,ha="right",va="center")
ax.axvline(1,color="k",lw=1); ax.set(yticks=[],xlim=(.97,1.22),ylim=(-.5,2.6),xlabel="measured / assumed brightness (median, 16-84%)"); f.tight_layout(); f.savefig(R/"figures/correction.png",dpi=150,bbox_inches="tight")
f,ax=plt.subplots(1,3,figsize=(10,3),sharey=True,gridspec_kw=dict(width_ratios=(7,3,3)))
def pts(a,groups,xl):
    for i,(l,g) in enumerate(groups):
        k=med(g); a.errorbar(i,k[1],yerr=[[k[1]-k[3]],[k[4]-k[1]]],fmt="o",color="C0",capsize=3); a.text(i,1.205,k[0],ha="center",fontsize=8,color="0.4"); print(xl,l,np.round(k,3))
    a.set_xticks(range(len(groups)),[g[0] for g in groups]); a.axhline(1,color="k",lw=1); a.axhline(m,color="C0",ls="--",lw=1); a.set_xlabel(xl)
pts(ax[0],[(f"{x:g}-{y:g}",real[real.Tmag.between(x,y)]) for x,y in((7,9),(9,10),(10,11),(11,12),(12,13),(13,14),(14,14.5))],"TESS magnitude (number of stars above)")
pts(ax[1],[(c,real[real.camera==c]) for c in(2,3,4)],"camera"); pts(ax[2],[(f"{x}-{y}",real[real.sector.between(x,y)]) for x,y in((1,26),(27,55),(56,99))],"sector")
ax[0].set(ylim=(.98,1.22),ylabel="measured / assumed"); f.tight_layout(); f.savefig(R/"figures/dependence.png",dpi=150)
z=np.load(R/"data/stamps.npz"); names=dict(good1="TIC 198518002",bad1="TIC 372913044",bad2="TIC 364398410",bad3="TIC 358466969")
f,ax=plt.subplots(3,4,figsize=(8,6.2))
for j,(k,t) in enumerate(names.items()):
    d,mo,fl=z[k]; fl=fl[0,0]; v=max(np.percentile(d,97),.05*fl)
    for a,x,l in zip(ax[:,j],(d,mo,d-mo),("observed","catalogue + PRF","difference")):
        a.imshow(x/fl,origin="lower",cmap="RdBu_r" if l=="difference" else "gray_r",vmin=-.1 if l=="difference" else 0,vmax=.1 if l=="difference" else v/fl); a.set(xticks=[],yticks=[]); a.plot(4,4,"+",color="C1")
        if j==0: a.set_ylabel(l)
    ax[0,j].set_title(t+("\n(good)" if j==0 else "\n(failed)"),fontsize=9)
f.tight_layout(); f.savefig(R/"figures/examples.png",dpi=130)
