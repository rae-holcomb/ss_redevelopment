"""Same 12 evolving, differentially rotating spots through butterpy and fleck (with and without limb darkening). ~20 s."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'claude_files'))
import determinism; determinism.pin_blas_threads()
import numpy as np, astropy.units as u, time as T
from fleck import Star
from butterpy import Surface
rng=np.random.default_rng(0)
t=np.arange(0,100,1/48); P,tau,inc,sh=10.,3.,70.,.3
s=Surface(); s.duration=200
for k in range(12): s.add_region(int(rng.integers(0,80)),rng.uniform(-50,50),rng.uniform(0,360),float(rng.uniform(20,250)))
s.evolve_spots(time=np.array([0.]),period=P,shear=sh,tau_evol=tau,inclination=inc)
bp=sum(s.calc_i(t,i) for i in range(s.nspots))
D2S=86400.
lon=np.array([s.diffrot_func(s.omega,s.shear,s.lat[i])*t*D2S+s.lon[i] for i in range(s.nspots)]).T  # (nt,ns)
area=np.array([s.amax[i]*s.spot_func(t-s.tmax[i],s.tau_emerge,s.tau_decay) for i in range(s.nspots)]).T
def fl(u_ld):
    # time-dependent radii & longitudes: ask fleck for its geometry one time chunk at a time
    out=[]
    for j in range(0,len(t)):
        st=Star(spot_contrast=0.,u_ld=u_ld,phases=np.array([0.])*u.rad)
        r=np.sqrt(area[j])
        out.append(st.light_curve(lon[j][:,None]*u.rad,np.asarray(s.lat)[:,None]*u.rad,r[:,None],inc*u.deg)[0,0]-1)
    return np.array(out)
a=T.time(); f0=fl([0.,0.]); print('time per 4800 pts %.1fs'%(T.time()-a))
print('no LD: max|fleck-butterpy|/ptp = %.2e'%(np.max(np.abs(f0-bp))/np.ptp(bp)), np.ptp(bp),np.ptp(f0))
f1=fl([.4,.2]); sc=np.ptp(f1)/np.ptp(bp); c=np.corrcoef(f1,bp)[0,1]; print('LD ptp ratio %.3f corr %.4f'%(sc,c))
# vectorised attempt
try:
    st=Star(spot_contrast=0.,u_ld=[0.,0.],phases=np.linspace(0,1,len(t))*0*u.rad)
    import inspect; 
    v=st.light_curve(lon[:,:,None]*u.rad,np.broadcast_to(np.asarray(s.lat)[None,:,None],lon.shape+(1,))*u.rad,np.sqrt(area)[:,:,None],inc*u.deg)
    print('vectorised',v.shape,np.max(np.abs(v[:,0]-1-f0))/np.ptp(f0))
except Exception as e: print('vectorised fails:',type(e).__name__,str(e)[:200])
