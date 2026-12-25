# Assemble supp_figures/.build/panels/FigS<n><X>_*.pdf into one vector PDF per supplementary
# figure (supp_figures/FigureS<n>.pdf) for polishing in Illustrator. Panels keep
# their layout order; panel letters (Arial Bold 8 pt) and dashed placeholders for
# unscripted panels are drawn by assemble_supp_figures_parts.R.
# Run: python3 assemble_supp_figures.py [S3 ...]  (no argument = all figures).
# Each figure_sN.R calls this for its own figure at the end.
#
# One script per figure since 2026-11-28: figure_sN.R writes FigS<N><X> panels
# and this emits FigureS<N>.pdf. The numbering in FIGS, in the panel filenames,
# in the script names and in the manuscript legends is therefore the same
# numbering, and nothing is renumbered or re-lettered here. Before the split,
# one script could feed several figures and this file renumbered them in dict
# order, so resizing a panel silently moved panels between figures.
import subprocess, glob, os, re, shutil, sys
# fcgl_paper/supp_figures moved under fcgl_paper/misc/data/ on 2026-12-12 (the same move
# fcgl_paths.R's FCGL_ROOT follows). These two paths kept the pre-move location until
# 2026-12-20, so every figure_sN.R's trailing call to this script found no panels and
# silently printed an empty list. FCGL_ROOT overrides the default, as in the R scripts.
ROOT=os.environ.get('FCGL_ROOT','/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/misc/data')
P=os.path.join(ROOT,'supp_figures/.build/panels')
OUT=os.path.join(ROOT,'supp_figures')
PW_MM=6.27*25.4; M=3.0; W=W0=PW_MM-2*M; HMAX=246.2; GAP=4.0; LAB=5.0; LABPT=9    # content width, margin, gap, label space (mm)
FONT=os.path.expanduser('~/.local/share/fonts/arial/')
# Panels per figure, in layout order. A string is a panel letter ('A-D' is one
# file holding four sub-panels); a tuple is (letter, description) for a panel
# with no data yet, drawn as a dashed placeholder.
# Renumbered 2026-11-29 to the manuscript order: the P14 figure was inserted at
# S8, old S8-S19 shifted to S9-S20, and the MALDI and human-zonation figures
# swapped (old S20 -> S22, old S21 stays at S21).
FIGS={
 1:['A','B','C','D','E','F','G','H','I'],
 2:['A','B','C','D'],
 3:['A','B'],
 4:['A-D','E'],
 5:['A','B','C'],
 6:['A','B','C'],
 7:['A','B','C','D','E','F'],
 8:['A','B','C','D'],
 9:['A','B'],
 10:['A','B','C'],
 11:['A','B',('C','Enzyme knockdown lipidomics: concordance (data pending)'),('D','Enzyme knockdown: per-species response (data pending)')],
 12:[('A','Full species-level network (Cytoscape export)'),'B'],
 13:['A'],
 14:['A','B'],
 15:[('A','Knockdown lipidomics vs network prediction (data pending)'),'B','C','D'],
 16:['A','B'],
 17:[('A','Xenium Cyp2f2/Cyp2e1 images'),'B'],
 18:['A',('B','Xenium segmentation examples')],
 19:['A','B','C'],
 20:['A',('B','RNA FISH compartment proportions (data pending)')],
 21:['A','B'],
 22:[('A','Full-section MALDI + Cyp2f2 FISH images'),('B','Targeted MALDI-MS/MS (data pending)'),('C','Positive-mode MALDI (data pending)'),'D',('E','Sorted hepatocytes: lipidomes (data pending)')],
 23:['A',('B','Xenium Aox3 images'),'C'],
 24:['A','B'],
 # 1-24 are the pre-16-December numbers this archival chain keeps (see README.md).
 # 26 is the one figure added later, in the current numbering: figure_s26.R draws the
 # CF453 annotation panels that the manuscript calls Figure S26. It was written as S25
 # on 20 December and renamed on 21 December after the index moved it to S26. There is
 # no 25 here; the current Figure S25 is old S24 above.
 26:['A','B','C','D','E']}
def size(f):
    o=subprocess.run(['pdfinfo',f],capture_output=True,text=True).stdout
    m=re.search(r'Page size:\s+([\d.]+) x ([\d.]+)',o); return float(m[1])*25.4/72,float(m[2])*25.4/72
LABDIR=OUT+'/.build'; PH=[]
INVENTORY=[]
def pack(raw):
    # Rows of panels, left to right, wrapping at the content width.
    rows=[];row=[];x=0
    for b in raw:
        bw=b[2]+LAB
        if row and x+bw>W: rows.append(row);row=[];x=0
        row.append(b);x+=bw+GAP
    if row: rows.append(row)
    return rows
def height_of(rows):
    return M+sum(max(b[3] for b in r)+1+GAP for r in rows)-GAP+M
def boxes_of(n,items):
    raw=[]
    for it in items:
        if isinstance(it,tuple): raw.append((it[0],None,60.0,40.0,it[1])); continue
        fs=glob.glob(f'{P}/FigS{n}{it}_*.pdf')
        if len(fs)!=1: sys.exit(f'S{n}{it}: {fs}')
        w,h=size(fs[0]); raw.append((it,fs[0],w,h,None))
    return raw
def build(n,items):
    raw=boxes_of(n,items)
    # Panels are placed at 100%: every panel script draws at its final page size
    # (see fcgl_theme.R), so a point size declared there is the size that prints.
    # The old shrink-to-fit loop scaled whole figures by 0.38-1.00 and clamped
    # individual panels on top of that, so the same 7 pt label printed anywhere
    # between 1.3 and 7 pt depending on which figure it landed in.
    over=[(b[0],b[2]) for b in raw if b[2]>W-LAB+0.01]
    if over:
        sys.exit('S%d: panel(s) wider than the %.1f mm content width, redraw them '
                 'narrower rather than scaling here: %s'
                 % (n, W-LAB, ', '.join('%s %.1f mm' % t for t in over)))
    rows=pack(raw)
    H=height_of(rows)
    # The figure number comes from the script name now, so a figure that does not
    # fit its page is an error to fix in figure_s<n>.R, not something to split:
    # splitting would emit a figure this numbering has no room for.
    if H>HMAX+0.5:
        sys.exit('S%d: %.0f mm of panels for a %.0f mm page. Make a panel shorter in '
                 'figure_s%d.R (panel heights: %s)'
                 % (n, H, HMAX, n, ', '.join('%s %.0f mm' % (b[0],b[3]) for b in raw)))
    PWID=W+2*M
    os.makedirs(OUT,exist_ok=True)
    body=[];y=M
    for row in rows:
        x=M;rh=max(b[3] for b in row)
        for lab,f,w,h,desc in row:
            INVENTORY.append((f'S{n}',lab,os.path.basename(f) if f else '(placeholder)'))
            body.append(rf'\node[anchor=north west,inner sep=0] at ({x}mm,-{y}mm) {{\includegraphics{{{LABDIR}/lab_{lab}.pdf}}}};')
            if f: body.append(rf'\node[anchor=north west,inner sep=0] at ({x+LAB}mm,-{y+1}mm) {{\includegraphics[width={w:.2f}mm]{{{f}}}}};')
            else:
                ph=f'{LABDIR}/ph_S{n}{lab}.pdf'
                body.append(rf'\node[anchor=north west,inner sep=0] at ({x+LAB}mm,-{y+1}mm) {{\includegraphics[width={w:.2f}mm,height={h:.2f}mm]{{{ph}}}}};')
            x+=w+LAB+GAP
        y+=rh+1+GAP
    stem=f'FigureS{n}'
    tex=rf'''\documentclass{{article}}
\usepackage[paperwidth={PWID}mm,paperheight={H:.1f}mm,margin=0mm]{{geometry}}
\usepackage{{tikz,graphicx}}\pagestyle{{empty}}
\begin{{document}}\noindent\begin{{tikzpicture}}[remember picture,overlay,shift={{(current page.north west)}}]
{chr(10).join(body)}
\end{{tikzpicture}}\end{{document}}'''
    d=LABDIR; open(f'{d}/{stem}.tex','w').write(tex)
    for _ in range(2):
        r=subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error',f'{stem}.tex'],
                         cwd=d,capture_output=True,text=True)
    if r.returncode: sys.exit(r.stdout[-1500:])
    shutil.copy(f'{d}/{stem}.pdf',f'{OUT}/{stem}.pdf')
    # PDF only: the figures are edited in Illustrator, so no raster export. (A PNG
    # of each figure used to be written here for pasting into Google Docs.)
    print(f'S{n}: {PWID:.0f} x {H:.0f} mm, {sum(1 for b in raw if b[1])} panels, '
          f'{sum(1 for b in raw if not b[1])} placeholders')
import csv, fcntl
os.makedirs(LABDIR,exist_ok=True)
# One lock for the whole run. Every figure_sN.R calls this at the end, so with
# 23 scripts in flight on the cluster several copies would otherwise rewrite the
# shared spec.csv and lab_*.pdf, and run pdflatex in the same directory, at the
# same time. The locked section takes a few seconds, so serialising it costs
# nothing next to the R that produced the panels.
_lock=open(LABDIR+'/.assemble.lock','w')
fcntl.flock(_lock,fcntl.LOCK_EX)
for n,it in FIGS.items():
    for i in it:
        if isinstance(i,tuple): PH.append((f'{LABDIR}/ph_S{n}{i[0]}.pdf',i[1]))

labs={i[0] if isinstance(i,tuple) else i for it in FIGS.values() for i in it}
with open(LABDIR+'/spec.csv','w',newline='') as f:
    w=csv.writer(f); [w.writerow([f'lab{LABPT}',f'{LABDIR}/lab_{l}.pdf',l.replace('-','–')]) for l in sorted(labs)]; [w.writerow(['ph',p,d]) for p,d in PH]
r=subprocess.run(['Rscript',os.path.dirname(os.path.abspath(__file__))+'/assemble_supp_figures_parts.R',LABDIR+'/spec.csv'],capture_output=True,text=True)
if r.returncode: sys.exit(r.stderr)
PH.clear()

want={int(a.upper().lstrip('FIGURES')) for a in sys.argv[1:]}   # e.g. S3 or 3; none = all
bad=want-set(FIGS)
if bad: sys.exit('no such figure(s): %s' % ', '.join('S%d' % b for b in sorted(bad)))
if not want:
    for stale in glob.glob(f'{OUT}/FigureS*.pdf'):
        if int(re.search(r'FigureS(\d+)',stale)[1]) not in FIGS: os.remove(stale)
for n,it in FIGS.items():
    if not want or n in want: build(n,it)
print(f'\n{len(FIGS)} supplementary figures: ' + ', '.join(f'FigureS{n}' for n in FIGS))
# Inventory of which panel file sits at which published id. It used to be an
# old -> new mapping, back when this script renumbered figures; the numbering is
# now the same everywhere, so it is just a record of what went in.
if not want:
    with open(OUT+'/panel_inventory.csv','w',newline='') as f:
        w=csv.writer(f); w.writerow(['figure','panel','file']); w.writerows(INVENTORY)
    print(f'panel inventory written to {OUT}/panel_inventory.csv')
fcntl.flock(_lock, fcntl.LOCK_UN)
