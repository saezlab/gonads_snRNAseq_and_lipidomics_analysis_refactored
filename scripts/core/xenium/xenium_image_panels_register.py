"""Finds each Xenium Explorer export on the slide (top two rows of cores) by normalised cross-correlation.

  python -s scripts/core/xenium/xenium_image_panels_register.py BUNDLE OUT_JSON

The published result is data/Xenium/image_panels/panel_data/coarse_registration.json. Needs
scikit-image, which scripts/core/xenium/environment.yml does not hold.

Transcript exports are compared with the per-cell counts of their gene, DAPI exports with nucleus
positions, at 2 um per pixel. The scale comes from the burned-in scale bar and is tested at +-1.5%.
"""
import sys,numpy as np,pandas as pd,h5py,scipy.sparse as sp,json
from pathlib import Path
from scipy.ndimage import gaussian_filter
from skimage.transform import resize
from scipy.signal import fftconvolve
def match_template(R,t):
    R=R.astype(float);t=t.astype(float)-t.mean();o=np.ones_like(t)
    num=fftconvolve(R,t[::-1,::-1],'valid')
    m=fftconvolve(R,o,'valid')/o.size;v=fftconvolve(R*R,o,'valid')/o.size-m*m
    ok=v>0.02*R.var()
    out=np.full(num.shape,-1.);out[ok]=num[ok]/(np.sqrt(v[ok]*o.size)*np.sqrt((t*t).sum()));return out
gb=lambda a,s:gaussian_filter(a.astype(np.float32),s)
from PIL import Image
def bar(p):
    a=np.asarray(Image.open(p).convert('RGB')).astype(int);H,Wd,_=a.shape
    best=(0,)
    for y in range(H-140,H-20):
        for g in range(3,10):
            if y+g>=H: continue
            c=(a[y].min(1)>225)&(a[y+g].min(1)>225)&(a[y+1:y+g].max(2).min(0)<60)
            d=np.diff(np.r_[0,c.astype(int),0]);s=np.where(d==1)[0];e=np.where(d==-1)[0]
            if len(s):
                k=(e-s).argmax()
                if e[k]-s[k]>best[0]: best=(int(e[k]-s[k]),y,y+g,int(s[k]),int(e[k]))
    return best,(Wd,H)
B,OUT=sys.argv[1]+'/',sys.argv[2]
E=str(Path(__file__).resolve().parents[3]/'data/Xenium/image_panels/source_images')+'/'
c=pd.read_csv(B+'cells.csv.gz')
with h5py.File(B+'cell_feature_matrix.h5') as f:
    m=f['matrix'];M=sp.csc_matrix((m['data'][:],m['indices'][:],m['indptr'][:]),shape=m['shape'][:]).tocsr()
    names=[x.decode() for x in m['features/name'][:]];bc=[x.decode() for x in m['barcodes'][:]]
assert (np.array(bc)==c.cell_id.values).all()
x,y=c.x_centroid.values,c.y_centroid.values
print('extent',x.min(),x.max(),y.min(),y.max())
S=2.0;nx,ny=int(x.max()/S)+20,int(5200/S)
KEEP=y<5190
def ref(g):
    v=np.ones(len(c)) if g=='nuc' else M[names.index(g)].toarray().ravel()
    r=np.zeros((ny,nx),np.float32);np.add.at(r,((y[KEEP]/S).astype(int),(x[KEEP]/S).astype(int)),v[KEEP])
    return r
xist=M[names.index('Xist')].toarray().ravel()>0; alb=M[names.index('Cyp2e1')].toarray().ravel()+M[names.index('Cyp2f2')].toarray().ravel()>20
jobs=[('20260414/female_cyp2f2','Cyp2f2',500),('20260414/female_cyp2e1','Cyp2e1',500),
('20260520/female_cyp2f2_viridisdensity','Cyp2f2',1000),('20260520/male_cyp2f2_viridisdensity','Cyp2f2',1000),
('20260520/female_aox3_viridisdensity','Aox3',1000),('20260520/male_aox3_viridisdensity','Aox3',1000),
('20260315/fpc_dapi','nuc',100),('20260315/fpp_dapi','nuc',100)]
out={}
for f,g,um in jobs:
    b,(Wd,H)=bar(E+f.split('/')[1]+'.png');ppu=b[0]/um
    a=np.asarray(Image.open(E+f.split('/')[1]+'.png').convert('RGB')).astype(np.float32)
    if 'viridis' in f: a=a[...,1]
    else: a=a.max(2)
    ty=int(H-90);a=a[:ty].copy()                       # drop bar strip
    a[H-560:,80:320]=np.median(a)                      # thumbnail
    sig=8.0 if g!='nuc' else 3.0
    R0=gb(ref(g),sig/S)
    if g=='nuc': a=gb(a,.5*ppu)-gb(a,15*ppu); R0=R0-gb(R0,15/S)
    best=[]
    for k in (.985,1.,1.015):
        s=ppu*k
        t=resize(a,(int(a.shape[0]/s/S),int(a.shape[1]/s/S)),anti_aliasing=True,preserve_range=True)
        t=gb(t,sig/S)
        Q=np.pad(R0,((200,200),(200,1000)))
        r=match_template(Q,t)
        r=np.nan_to_num(r);i=np.unravel_index(r.argmax(),r.shape);v=float(r[i]);loc=(int(i[1]),int(i[0]))
        r2=r.copy();q=int(100/S);r2[max(0,loc[1]-q):loc[1]+q,max(0,loc[0]-q):loc[0]+q]=-1
        best.append((v,round(k,3),(loc[0]-200)*S,(loc[1]-200)*S,float(r2.max())))
    v,k,x0,y0,sec=max(best);w,h=Wd/ppu,H/ppu
    cx,cy=x0+w/2,y0+h/2
    core=(np.hypot(x-cx,y-cy)<1600)&((x>5000)==(cx>5000))&alb
    fld=(x>x0)&(x<x0+w)&(y>y0)&(y<y0+h)&alb
    out[f]=dict(bar_px=b[0],bar_um=um,px_per_um=ppu,ncc=round(v,3),second=round(sec,3),scale_ratio=k,x0=x0,y0=y0,w_um=round(w,1),h_um=round(h,1),cells=int(fld.sum()),xist_field=round(float(xist[fld].mean()),3),xist_core=round(float(xist[core].mean()),3))
    print(f,out[f],flush=True);json.dump(out,open(OUT,"w"),indent=1)
