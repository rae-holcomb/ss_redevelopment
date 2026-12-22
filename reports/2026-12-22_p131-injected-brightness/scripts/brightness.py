"""P131 (env ss_arm64, from the repo root; part 0 or 1). Observed over assumed brightness of stars in the pilot cutouts: PRF fit with catalogued neighbours and a constant background."""
import glob,os,re,sys,time,warnings,numpy as np,pandas as pd
warnings.filterwarnings('ignore'); sys.path.insert(0,'claude_files')
import pixel_injection as P
from astropy.io import fits
from astropy.wcs import WCS
part=int(sys.argv[1])  # 0 or 1: half of the cutouts each, to run side by side
M='/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/'
C=pd.read_pickle('runs/p131/cat.pkl')
bad=set()
for f in('datasets/holdout.csv','datasets/tess_validation_v0.csv','datasets/tess_validation_v1.csv'):
    d=pd.read_csv(f,dtype=str,comment='#')
    for c in d.columns:
        if 'tic' in c.lower(): bad|=set(pd.to_numeric(d[c].str.extract(r'(\d+)')[0],errors='coerce').dropna().astype(int))
print('excluded ids',len(bad))
rows=[]; keep={}; t0=time.time()
SHOW={372913044:'bad1',364398410:'bad2',358466969:'bad3',198518002:'good1',308307384:'good2'}
def solve(im,prf,stars,k,h=2,shift=False):
    """stars: (row,col,flux) with k the target. Returns fitted/assumed flux, misfit rms / flux, neighbours' share of 3x3, constant."""
    r,c,f=stars[k]; i,j=int(round(r)),int(round(c)); w=np.s_[i-h:i+h+1,j-h:j+h+1]; sh=(13,13); o=(i-6,j-6)
    e=prf(im.shape,r,c)[w]; nb=np.zeros_like(e)
    for n,(a,b,g) in enumerate(stars):
        if n!=k and abs(a-r)<9 and abs(b-c)<9: nb+=g*prf(im.shape,a,b)[w]
    cols=[e.ravel(),np.ones(e.size)]
    if shift: cols+=[((prf(im.shape,r+.05,c)-prf(im.shape,r-.05,c))[w]/.1).ravel(),((prf(im.shape,r,c+.05)-prf(im.shape,r,c-.05))[w]/.1).ravel()]
    B=np.column_stack(cols); y=(im[w]-nb).ravel(); x=np.linalg.lstsq(B,y,rcond=None)[0]
    q=np.s_[h-1:h+2,h-1:h+2]
    return x[0]/f,np.std(y-B@x)/f,nb[q].sum()/(f*e[q].sum()),x[1]
for nfile,p in enumerate(sorted(glob.glob(M+'p112/cutouts/*/*.fits'))):
    if nfile%2!=part: continue
    rng=np.random.default_rng(nfile)
    with fits.open(p,memmap=True) as H:
        q=np.flatnonzero(H[1].data['QUALITY']==0); q=q[np.linspace(0,len(q)-1,120).astype(int)]
        cube=np.array(H[1].data['FLUX'][q],float); w=WCS(H[2].header)
    im=np.nanmedian(cube,0); ny,nx=im.shape; cen=w.all_pix2world(nx/2,ny/2,0)
    near=C[(np.abs(C.dec-cen[1])<.35)&(np.abs((C.ra-cen[0]+180)%360-180)*np.cos(np.radians(cen[1]))<.35)]
    x,y=w.all_world2pix(near.ra.values,near.dec.values,0); ok=(x>-6)&(x<nx+6)&(y>-6)&(y<ny+6)
    q=near[ok]; st=[(b,a,P.star_flux(t, P.PILOT_TMAG10_E_PER_S)) for a,b,t in zip(x[ok],y[ok],q.Tmag)]
    full=int((q.src!='tars').sum())
    m=re.search(r's(\d{4})-(\d)-(\d)',os.path.basename(p)); sec,cam,ccd=map(int,m.groups())
    hd=fits.getheader(p,1); k=[n for n in range(1,30) if hd.get(f'TTYPE{n}')=='FLUX'][0]
    prf=P.TessPRF(sec,cam,ccd,(hd[f'2CRV{k}P'],hd[f'1CRV{k}P']))
    ids=q.tic.astype(int).values; T=q.Tmag.values
    for n,(r,c,f) in enumerate(st):
        if not(7<T[n]<14.5) or ids[n] in bad or not(4<r<ny-5 and 4<c<nx-5): continue
        if any(m!=n and np.hypot(a-r,b-c)<4 and g>.3*f for m,(a,b,g) in enumerate(st)): continue
        a=solve(im,prf,st,n); b=solve(im,prf,st,n,shift=True); d=solve(im,prf,st,n,h=3)
        if ids[n] in SHOW and SHOW[ids[n]] not in keep:
            i,j=int(round(r)),int(round(c)); s=np.s_[i-4:i+5,j-4:j+5]; mod=sum(g*prf(im.shape,y0,x0) for y0,x0,g in st if abs(y0-r)<12 and abs(x0-c)<12)
            if im[s].shape==(9,9): keep[SHOW[ids[n]]]=np.stack([im[s]-a[3],mod[s],np.full((9,9),f)])
        rows.append((ids[n],sec,cam,ccd,T[n],full,len(st),*a,b[0],b[1],d[0],'real'))
    for _ in range(4):                                   # stars of known brightness added to the same images
        r,c,t=rng.uniform(6,ny-7),rng.uniform(6,nx-7),rng.uniform(10,14); f=P.star_flux(t, P.PILOT_TMAG10_E_PER_S)
        if any(np.hypot(a-r,b-c)<4 and g>.3*f for a,b,g in st): continue
        im2=im+f*prf(im.shape,r,c); s2=st+[(r,c,f)]; a=solve(im2,prf,s2,len(st)); b=solve(im2,prf,s2,len(st),shift=True); d=solve(im2,prf,s2,len(st),h=3)
        rows.append((-1,sec,cam,ccd,t,full,len(st),*a,b[0],b[1],d[0],'added'))
D=pd.DataFrame(rows,columns='tic sector camera ccd Tmag n_full n_all ratio rms nb const ratio_shift rms_shift ratio7 kind'.split()); D.to_csv(f'runs/p131/part{part}.csv',index=False); np.savez_compressed(f'runs/p131/stamps{part}.npz',**keep)
print(len(D),'rows',round(time.time()-t0),'s')
