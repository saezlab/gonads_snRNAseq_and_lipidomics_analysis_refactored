#!/usr/bin/env python3
"""One thickness for the connector lines and brackets of a figure.

  python check_connector_lines.py FIGURE.pdf [--width 0.4] [--grid 0.72] [--phase 0.24] [--region x0,y0,x1,y1 ...] [--skip x0,y0,x1,y1 ...]

A connector is an open, solid stroked path of straight lines, --min to --max pt wide (0.35-0.7) and at least --length pt (5) long;
axes and leader lines (0.2-0.3 pt), dashed lines and curves are not. Closed boxes
(frames, box outlines) are a group of their own: their widths are listed and nothing is asked of them. --region keeps only paths inside a rectangle,
--skip drops them (points from the top left corner of the page), for a data line of that weight.
It lists every width found; then, for each horizontal or vertical piece, its distance from the grid (a multiple of --grid plus --phase,
from the top left corner of the page) and the pixels across it in the
page rendered at 200 and 300 dpi. pdftoppm moves a thin line onto
the pixels before drawing it; pdftocairo does not and shows the true position, so both are used. A pixel counts when it holds at least 30% of the line's darkest pixel. Exit code 1 if the
widths differ from each other or from --width, a piece is off the grid, or the pixel counts at one resolution are unequal."""
import argparse,math,os,subprocess,sys,tempfile
from collections import Counter
import numpy as np
from PIL import Image
from pypdf import PdfReader
from pypdf.generic import ContentStream
Image.MAX_IMAGE_PIXELS=None
def mul(a,b): return (a[0]*b[0]+a[1]*b[2],a[0]*b[1]+a[1]*b[3],a[2]*b[0]+a[3]*b[2],a[2]*b[1]+a[3]*b[3],a[4]*b[0]+a[5]*b[2]+b[4],a[4]*b[1]+a[5]*b[3]+b[5])
def strokes(pdf):
    reader=PdfReader(pdf); page=reader.pages[0]; H=float(page.mediabox.height); out=[]; boxes=Counter()
    def walk(stream,res,ctm,depth=0):
        st=dict(ctm=ctm,w=1.0,dash=False,cap=0,join=0); stack=[]; paths=[]
        for args,op in ContentStream(stream,reader).operations:
            op=op.decode() if isinstance(op,bytes) else op
            if op=="q": stack.append(dict(st))
            elif op=="Q" and stack: st=stack.pop()
            elif op=="cm": st["ctm"]=mul([float(x) for x in args],st["ctm"])
            elif op=="w": st["w"]=float(args[0])
            elif op=="J": st["cap"]=int(args[0])
            elif op=="j": st["join"]=int(args[0])
            elif op=="d": st["dash"]=any(float(x)>0 for x in args[0])
            elif op in("m","l"):
                x,y=map(float,args); c=st["ctm"]; p=(x*c[0]+y*c[2]+c[4],H-(x*c[1]+y*c[3]+c[5]))
                if op=="m": paths.append(dict(p=[p],ok=True))
                elif paths: paths[-1]["p"].append(p)
            elif op in("c","v","y","h") and paths: paths[-1]["ok"]=False; paths[-1]["curve"]=paths[-1].get("curve") or op!="h"
            elif op=="re": paths.append(dict(p=[],ok=False))
            elif op in("S","s","f","F","f*","B","B*","b","b*","n"):
                if op=="S":
                    c=st["ctm"]; w=st["w"]*math.sqrt(abs(c[0]*c[3]-c[1]*c[2]))
                    for q in paths:
                        if q["ok"] and len(q["p"])>1 and math.dist(q["p"][0],q["p"][-1])>.05 and not st["dash"]: out.append(dict(p=q["p"],w=w,cap=st["cap"],join=st["join"]))
                if op in("S","s","B","B*","b","b*"):
                    for q in paths:
                        if not q["ok"] and not q.get("curve") or q["ok"] and len(q["p"])>2 and math.dist(q["p"][0],q["p"][-1])<=.05: boxes[round(st["w"]*math.sqrt(abs(st["ctm"][0]*st["ctm"][3]-st["ctm"][1]*st["ctm"][2])),2)]+=1
                paths=[]
            elif op=="Do" and depth<6:
                x=(res or {}).get("/XObject",{}).get(args[0]); x=x.get_object() if x is not None else None
                if x is not None and x.get("/Subtype")=="/Form":
                    walk(x,x.get("/Resources",res),mul([float(v) for v in x.get("/Matrix",[1,0,0,1,0,0])],st["ctm"]),depth+1)
    walk(page.get_contents(),page["/Resources"],(1,0,0,1,0,0)); return out,boxes
def across(ink,dpi,a,b):
    """Pixels across the piece a-b: the median over places along it, so that a crossing line or a corner does not count."""
    s=dpi/72; horizontal=abs(a[1]-b[1])<.02; i=0 if horizontal else 1
    lo,hi=sorted((a[i],b[i])); at=a[1-i]*s; n=[]
    for t in np.linspace(.15,.85,15):
        k=int((lo+t*(hi-lo))*s); j0=int(math.floor(at-1.0*s)); j1=int(math.ceil(at+1.0*s))
        v=ink[j0:j1,k] if horizontal else ink[k,j0:j1]
        if v.size and v.max()>.1: n.append(int((v>=.3*v.max()).sum()))
    return int(np.median(n)) if n else 0
def main():
    p=argparse.ArgumentParser(); p.add_argument("pdf"); p.add_argument("--width",type=float,default=.4); p.add_argument("--phase",type=float,default=.24); p.add_argument("--grid",type=float,default=.72)
    p.add_argument("--min",type=float,default=.35); p.add_argument("--max",type=float,default=.7); p.add_argument("--length",type=float,default=5)
    p.add_argument("--region",action="append",default=[]); p.add_argument("--skip",action="append",default=[]); o=p.parse_args()
    box=lambda t:[float(v) for v in t.split(",")]
    inside=lambda q,b:all(b[0]<=x<=b[2] and b[1]<=y<=b[3] for x,y in q["p"])
    lines,boxes=strokes(o.pdf); found=[q for q in lines if o.min<=q["w"]<=o.max and sum(map(math.dist,q["p"],q["p"][1:]))>=o.length]
    if o.region: found=[q for q in found if any(inside(q,box(b)) for b in o.region)]
    found=[q for q in found if not any(inside(q,box(b)) for b in o.skip)]
    if not found: print("no connector lines"); return 0
    print("frames and box outlines, not checked - width (pt): number",dict(sorted(boxes.items())))
    bad=[]; widths=Counter(round(q["w"],3) for q in found); print(os.path.basename(o.pdf),"-",len(found),"connector paths; stroke widths (pt):",dict(widths))
    if max(widths)-min(widths)>.0015 or any(abs(w-o.width)>.0015 for w in widths): bad.append("stroke widths are not all %.2f pt"%o.width)
    if len({(q["cap"],q["join"]) for q in found})>1: print("  note: caps/joins differ:",dict(Counter((q["cap"],q["join"]) for q in found)))
    tmp=tempfile.mkdtemp(prefix="connector_",dir=os.environ.get("TMPDIR")); ink={}
    for tool,flags,ext in (("pdftoppm",[],"pgm"),("pdftocairo",["-png"],"png")):
        for dpi in (200,300):
            subprocess.run([tool,*flags,"-r",str(dpi),"-gray","-singlefile",o.pdf,f"{tmp}/x"],check=True)
            ink[tool,dpi]=1-np.asarray(Image.open(f"{tmp}/x.{ext}").convert("L"),float)/255; os.remove(f"{tmp}/x.{ext}")
    os.rmdir(tmp); counts={k:Counter() for k in ink}; off_grid=0
    print("   piece (pt from the top left corner)               width  off grid   pixels: pdftoppm 200, 300; pdftocairo 200, 300")
    for q in found:
        for a,b in zip(q["p"],q["p"][1:]):
            h,v=abs(a[1]-b[1])<.02,abs(a[0]-b[0])<.02; name="(%.2f, %.2f) - (%.2f, %.2f)"%(*a,*b)
            if not(h or v): print(f"   {name:48s} {q['w']:.3f}  oblique: width only"); continue
            at=a[1] if h else a[0]; off=at-o.phase-round((at-o.phase)/o.grid)*o.grid; n={d:across(ink[d],d[1],a,b) for d in ink}
            for d in n: counts[d][n[d]]+=1
            if abs(off)>.01: off_grid+=1
            px="  ".join(map(str,n.values())); print(f"   {name:48s} {q['w']:.3f}  {off:+.3f}   {px}")
    if off_grid: bad.append(f"{off_grid} pieces are off the grid {o.grid} n + {o.phase} pt")
    for d in counts:
        print(f"  {d[0]} {d[1]} dpi: pixels across -> number of pieces:",dict(counts[d]))
        if len(counts[d])>1: bad.append(f"unequal thickness in {d[0]} at {d[1]} dpi")
    print("FAIL: "+"; ".join(bad) if bad else "PASS: one width, one grid, one rendered thickness"); return 1 if bad else 0
if __name__=="__main__": sys.exit(main())
