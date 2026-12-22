"""P126 (env ss_arm64, repo root): the Gaussian and the real TESS PRF on one typical star, with residuals. Argument: output file."""
import sys,numpy as np,matplotlib.pyplot as plt
from scipy.special import erf
sys.path.insert(0,'claude_files'); import pixel_injection as P
plt.rcParams.update({'font.size':10})
z=np.load('reports/2026-12-22_p126-pixel-injection/data/star_images.npz')
n=[i for i,q in enumerate(z['meta']) if int(q[0])==255686276 and int(q[1])==5][0]; im,q=z['images'][n].astype(float),z['meta'][n]
r,c=q[6],q[7]; T=P.TessPRF(int(q[1]),int(q[2]),int(q[3]),(q[4],q[5])); G=P.GaussianPSF()
i,j=int(round(r)),int(round(c)); w=np.s_[i-2:i+3,j-2:j+3]; h=4; v=np.s_[i-h:i+h+1,j-h:j+h+1]
def fit(e):
    x=np.linalg.lstsq(np.column_stack([e[w].ravel(),np.ones(25)]),im[w].ravel(),rcond=None)[0]; return x
eg,et=G(im.shape,r,c),T(im.shape,r,c); xg,xt=fit(eg),fit(et)
F=xt[0]; star=(im-xt[1])/F*100; mg,mt=eg*100,et*100; rg,rt=(im-xg[1])/xg[0]*100-mg,star-mt
rms=lambda a:np.sqrt((a[w]**2).mean()); print('TIC',int(q[0]),'sector',int(q[1]),'cam/ccd',int(q[2]),int(q[3]),'Tmag',q[8],'rms',rms(rg),rms(rt),'max',np.abs(rg[w]).max(),np.abs(rt[w]).max(),'centre',star[i,j],mg[i,j],mt[i,j])
g=T.at(r,c); k,o=np.asarray(g.grid),g.oversample; m=(k.shape[0]-1)/2; ax1=(np.arange(k.shape[0])-m)/o
one=lambda x:.5*(erf((x+.5)/(.8*2**.5))-erf((x-.5)/(.8*2**.5))); kg=np.outer(one(ax1),one(ax1))*100; kt=k/k.sum()*o**2*100
f,a=plt.subplots(3,3,figsize=(9.6,9),constrained_layout=True); ext=(-h-.5-(c-j),h+.5-(c-j),-h-.5-(r-i),h+.5-(r-i)); e2=(ax1[0]-.5/o,ax1[-1]+.5/o)*2
vm=max(kg.max(),kt.max()); kw=dict(origin='lower',cmap='magma',norm=plt.matplotlib.colors.PowerNorm(.5,0,vm))
a[0,1].imshow(kg,extent=e2,**kw); s0=a[0,2].imshow(kt,extent=e2,**kw)
for b,x in zip(a[1],(star,mg,mt)): s1=b.imshow(np.clip(x[v],0,None),extent=ext,**kw)
kr=dict(origin='lower',cmap='RdBu_r',vmin=-5,vmax=5,extent=ext); a[2,1].imshow(rg[v],**kr); s2=a[2,2].imshow(rt[v],**kr)
for b in a[2,1:]: b.add_patch(plt.Rectangle((-2.5-(c-j),-2.5-(r-i)),5,5,fill=False,ls='--',color='0.4'))
for b,t in zip(list(a[0,1:])+list(a[1])+list(a[2,1:]),('Gaussian (0.8 pixel), fine detail','Real TESS PRF, fine detail','Star as observed','Gaussian on the pixels','Real PRF on the pixels',f'Star - Gaussian\ntypical misfit {rms(rg):.2f}%',f'Star - real PRF\ntypical misfit {rms(rt):.2f}%')):
    b.set_title(t); b.set(xlim=(-4,4),ylim=(-4,4),xticks=[-4,-2,0,2,4],yticks=[-4,-2,0,2,4]); b.plot(0,0,'+',color='c' if 'misfit' not in t else 'k',ms=7)
b=a[0,0]; m=int(m); b.plot(ax1,kg[m],color='C1',label='Gaussian, along row'); b.plot(ax1,kg[:,m],color='C1',ls=':'); b.plot(ax1,kt[m],color='C0',label='real PRF, along row'); b.plot(ax1,kt[:,m],color='C0',ls=':',label='dotted: along column'); b.set(xlim=(-4,4),ylim=(0,None),xlabel='pixels from the star',ylabel="% of the star's light in a pixel",title='Cut through the centre'); b.legend(frameon=False,fontsize=7.5,loc='upper right'); b.spines[['top','right']].set_visible(False)
b.set_ylim(0,1.35*vm); a[2,0].axis('off'); a[2,0].text(0,.5,f"TIC {int(q[0])}, sector {int(q[1])}\nTESS magnitude {q[8]:.1f}\n\nAxes: pixels from the star's\ncatalogue position (+)\n\nDashed box: the 5x5 pixels\nused for the fit",va='center',transform=a[2,0].transAxes)
f.colorbar(s0,ax=a[:2,2],label="% of the star's light in a pixel",shrink=.8); f.colorbar(s2,ax=a[2,2],label="% of the star's light")
f.savefig(sys.argv[1],dpi=150)
