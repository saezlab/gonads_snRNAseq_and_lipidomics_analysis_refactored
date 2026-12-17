"""Raw-signal quality sheet of the 12 csb327 sections.
usage: python -I hetko_quality_sheet.py <level13_dir> <segment_maps_dir> <out.jpg>"""
import glob,re,sys,numpy as np,tifffile,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Arial','font.size':8})
W,MAPS,out=sys.argv[1:4]
G=[('WT',[3,7,15,23,27,31]),('hetKO',[4,8,11,16,28,32])]
fig,ax=plt.subplots(4,6,figsize=(18,12.5),gridspec_kw=dict(wspace=.03,hspace=.12,height_ratios=[1,.9,1,.9]))
for g,(lab,ids) in enumerate(G):
    for c,n in enumerate(ids):
        f=glob.glob(f'{W}/*CSB327_{n}_*.tif')[0]; im=tifffile.imread(f)[1:3].astype(np.float32)
        z=np.load(glob.glob(f'{MAPS}/*CSB327_{n}_*.npz')[0]); L=z['lab']>=2
        def comp(a,lims):
            o=np.zeros(a.shape[1:]+(3,))
            for k,ch in ((0,[1]),(1,[0,2])):
                v=np.clip((a[k]-lims[k][0])/(lims[k][1]-lims[k][0]),0,1)**.7
                for q in ch:o[...,q]=v
            return o
        k=8; h,w=[s//k*k for s in im.shape[1:]]; s=im[:,:h,:w].reshape(2,h//k,k,w//k,k).mean((2,4))
        m=np.kron(L,np.ones((1,1),bool))  # map is 4x level13
        ys,xs=np.nonzero(m); t=s[:,np.minimum(ys//2,s.shape[1]-1),np.minimum(xs//2,s.shape[2]-1)]
        lims=[np.percentile(t[q],[1,99.5]) for q in (0,1)]
        a=ax[2*g,c]; a.imshow(comp(s,lims)); a.set_title(f'{lab}  {n}   ({L.sum()*float(z["um"])**2/1e6:.0f} mm² analysed)'); a.axis('off')
        cy,cx=int(np.median(ys))*4,int(np.median(xs))*4
        # 1.5 mm field with most analysed tissue
        from scipy.ndimage import uniform_filter
        r=int(1500/float(z['um'])); u=uniform_filter(L.astype(np.float32),r); cy,cx=[int(v)*4 for v in np.unravel_index(u.argmax(),u.shape)]
        q=int(750/1.3); y0=max(cy-q,0);x0=max(cx-q,0); b=im[:,y0:y0+2*q,x0:x0+2*q]
        a.add_patch(plt.Rectangle((x0/k,y0/k),2*q/k,2*q/k,fill=False,ec='white',lw=1))
        a.plot([8,8+1000/1.3/k],[s.shape[1]-8]*2,color='w',lw=2)
        a=ax[2*g+1,c]; a.imshow(comp(b,lims)); a.axis('off'); a.plot([40,40+200/1.3],[b.shape[1]-40]*2,color='w',lw=2)
fig.suptitle('csb327 RNA FISH, raw signal: Cyp2e1 green, Cyp2f2 magenta; contrast scaled per section (brightness not comparable). Bars: 1 mm (whole section), 200 µm (close-up of the boxed 1.5 mm field)',y=.92,fontsize=10)
fig.savefig(out,dpi=170,bbox_inches='tight',pil_kwargs={'quality':90})
