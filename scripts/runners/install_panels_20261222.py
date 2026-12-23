#!/usr/bin/env python3
"""Install re-rendered saved panels and refresh results/figure_panels/panel_manifest.csv.

Usage: install_panels_20261222.py RENDER_DIR [RENDER_DIR ...] [--write]
A panel is replaced only where its picture changed (60 dpi colour comparison), in the folder that holds it now:
FigureN/, or _illustrator_superseded/FigureN/ for the panels James rebuilds in Illustrator.
Later RENDER_DIRs win. Without --write it only reports.
"""
import csv, glob, hashlib, os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
FP = 'results/figure_panels'
SUPERSEDED = '_illustrator_superseded/'
def raster(f): return subprocess.run(['pdftoppm', '-r', '60', f], capture_output=True, check=True).stdout
def shelf(ref):
    fig = re.match(r'(S?\d+)', ref).group(1)
    for base in (FP, FP + '/_illustrator_superseded'):
        p = f'{base}/Figure{fig}/Figure{ref}.pdf'
        if os.path.exists(p): return p
def compare(item):
    ref, new = item; old = shelf(ref)
    if not old: return ref, new, None, 'not on the shelf'
    a, b = raster(new), raster(old)
    if len(a) != len(b): return ref, new, old, 'CHANGED (page size)'
    n = sum(abs(x - y) > 40 for x, y in zip(a, b)) / len(a)
    return ref, new, old, f'CHANGED {n:.2%}' if n > 0 else 'same'
dirs = [a for a in sys.argv[1:] if a != '--write']; write = '--write' in sys.argv
new = {}
for d in dirs:
    for f in glob.glob(d + '/**/Figure*.pdf', recursive=True):
        new[re.match(r'Figure(.+)\.pdf', os.path.basename(f)).group(1)] = f
if not new: sys.exit(f'no Figure*.pdf found under {dirs}')
with ThreadPoolExecutor(8) as ex: rows = list(ex.map(compare, sorted(new.items())))
for ref, src, old, state in rows:
    if state != 'same': print(ref, state, old or '')
    if write and old and state.startswith('CHANGED'): shutil.copyfile(src, old)
print(len(rows), 'panels rendered,', sum(r[3] == 'same' for r in rows), 'unchanged')
if write:
    m = FP + '/panel_manifest.csv'; lines = list(csv.DictReader(open(m))); lost, other = [], []
    installed = {old for _, _, old, state in rows if old and state.startswith('CHANGED')}
    for r in lines:
        # A panel is wherever it is now: parked under _illustrator_superseded/, or back in
        # FigureN/ because James has come back to it. Follow it in either direction; following
        # it only into the parked folder left the manifest stale on the way back (22 Dec 2026).
        if not os.path.exists(f"{FP}/{r['file']}"):
            bare = r['file'][len(SUPERSEDED):] if r['file'].startswith(SUPERSEDED) else r['file']
            for cand in (bare, SUPERSEDED + bare):
                if os.path.exists(f"{FP}/{cand}"):
                    r['file'] = cand
                    break
        p = f"{FP}/{r['file']}"
        if os.path.exists(p):
            new_hash = hashlib.sha256(open(p, 'rb').read()).hexdigest()
            if new_hash != r['sha256'] and p not in installed: other.append(r['file'])
            r['sha256'] = new_hash
        else: lost.append(r['file'])
    with open(m, 'w', newline='') as h:
        w = csv.DictWriter(h, lines[0].keys(), lineterminator='\n'); w.writeheader(); w.writerows(lines)
    if other: print('WARNING: hash also refreshed for panels this run did not install; check them:', other)
    print('manifest refreshed;', len(lost), 'files missing', lost)
