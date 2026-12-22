"""P131 (env ss_arm64, from the repo root): one TIC star list from the catalogue answers already on disk. No download. -> runs/p131/cat.pkl"""
import glob,os,io,numpy as np,pandas as pd,warnings,re
warnings.filterwarnings('ignore')
from astropy.io import fits
from astropy.wcs import WCS
M='/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/'
T=[]
ren={'TIC':'tic','RAJ2000':'ra','DEJ2000':'dec','TICID':'tic','Disp':'disp','disposition':'disp'}
def add(d,src):
    d=d.rename(columns=ren)
    if 'disp' not in d: d['disp']=''
    d=d[['tic','ra','dec','Tmag','disp']].copy()
    for c in('tic','ra','dec','Tmag'): d[c]=pd.to_numeric(d[c],errors='coerce')
    d['src']=src; T.append(d.dropna(subset=['tic','ra','dec','Tmag']))
for root in('p102_cache','p112/cat/cache'):
    for p in glob.glob(M+root+'/*.[ct]sv'):
        with open(p,errors='replace') as f: L=[l for l in f if l.strip() and l[0]!='#']
        h=L[0] if L else ''
        if 'Tmag' in h and ('RAJ2000' in h or ',ra,' in h): add(pd.read_csv(io.StringIO(''.join(L)),sep='\t' if '\t' in h else ',',dtype=str),os.path.basename(p))
for p in glob.glob(M+'p102/*.csv.gz')+glob.glob(M+'p113/stars.csv')+[M+'p112/cat/candidates.csv']+glob.glob('datasets/proposed/p102_noise_cand*'):
    h=pd.read_csv(p,nrows=2).columns
    if {'tic','ra','dec','Tmag'}<=set(h): add(pd.read_csv(p,dtype=str,usecols=lambda c:c in('tic','ra','dec','Tmag','disposition')),os.path.basename(p))
add(pd.read_csv(M+'p107/tars_table_2.csv.zip',dtype=str,usecols=['TICID','ra','dec','Tmag']),'tars')
C=pd.concat(T).sort_values('src',kind='stable').drop_duplicates('tic'); C=C[~C.disp.fillna('').isin(['ARTIFACT','DUPLICATE'])]
print('catalogue stars',len(C))
C.to_pickle('runs/p131/cat.pkl')
