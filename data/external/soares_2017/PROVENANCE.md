# Provenance: Soares et al. 2017

Citation: Soares AF, Paz-Montoya J, Lei H, Moniatte M, Gruetter R. Sexual dimorphism in hepatic
lipids is associated with the evolution of metabolic status in mice. NMR Biomed 30(10):e3761
(2017). DOI: 10.1002/nbm.3761. PMID 28661066. Erratum: DOI 10.1002/nbm.3857 (corrects the Table 1
legend equation only; does not affect Fig. 5).

Downloaded: 2026-11-22 (curl, generic User-Agent). The Wiley site (and its Supporting Information)
returned HTTP 403 to scripted access; the publisher's version is deposited open access on EPFL
Infoscience (item 634ef811-2937-477d-9465-feb62f838672, https://infoscience.epfl.ch). Files are
untrusted data and were only parsed as data.

| file | URL | sha256 |
|---|---|---|
| soares_hepaticlipids_NMRBiomed_2017.pdf (publisher's version) | https://infoscience.epfl.ch/server/api/core/bitstreams/b21fd14a-ffd2-4272-8e5d-af683e4ec44d/content | 24937bd49dbe7c68bb87ffa878508431a88a7b98fc0b8e72065633cbb4b61215 |
| soares_hepaticlipids_NMRBiomed_2017.pdf.txt (Infoscience text extraction) | https://infoscience.epfl.ch/server/api/core/bitstreams/3a434776-935c-4c88-b28a-ddd543867878/content | 201eda5261d8f58d175ab16cc225e8141a8423497d653accbe82c053df47390f |
| derived/soares2017_fig5_digitised.csv (made here, see below) | - | bf1ef448fa67834e4cb50691cfc51ee267379c25ff1ed7f4317d33e493e13f67 |

## No numeric data published

The paper gives lipidomic results only as bar charts (Fig. 5). Supporting Information (per the
text, Table S1 = standards and solvents) could not be retrieved and, per the text, does not hold
per-species values. No repository deposit (MetaboLights, Metabolomics Workbench, Zenodo) was found.

## Derived: derived/soares2017_fig5_digitised.csv

Fig. 5 (PDF page 9) is a vector drawing, so the bar heights were read from the drawing
coordinates, not from pixels: `pdftocairo -svg -f 9 -l 9` -> every filled path's bounding box
(rects.py) -> per panel, y-axis tick marks (2.44 x 0.36 pt rectangles) give the scale and zero
line; bars are rectangles standing on the zero line, ordered by x, alternating male (dark fill)
and female (white fill) in B-F; panel A has single white bars. value = (zero_y - bar_end_y) /
pt_per_unit. Precision ~0.01 pt (<0.1% of axis range). Labels were assigned in x order from the
rendered figure (counts checked against the tick labels: A 12, B 19, C 14, D 14, E 11, F 7; the
F legend keys are excluded because they do not stand on the zero line). Error bars (SEM) and the
n per group were not extracted.

Columns: panel, class, label (as printed on the x axis), sex (M/F; panel A: F_rel_M), value,
y_end_pt, zero_pt, pt_per_unit.
- Panel A: "Fold change in female relative to male" per class; the text ("diacylglycerols in
  female liver about one-half of males") matches A = F/M - 1 (DAG -0.49). Used as
  log2(M/F) = -log2(1 + value).
- Panels B-F: % of class (TG, PtdCho, PtdEt, SM, PtdIns), male and female means. Used as
  log2(%M / %F).

Scripts used (run with `python3 -I`, outside this directory):

rects.py
```python
import re, sys
svg = open(sys.argv[1]).read()
body = svg.split('</defs>', 1)[1]
out = []
for m in re.finditer(r'<path style="([^"]*)" d="([^"]*)"(?:\s+transform="([^"]*)")?', body):
    style, d, tr = m.groups()
    nums = re.findall(r'[-\d.]+', d)
    cmds = re.findall(r'[MLCZ]', d)
    fill = re.search(r'fill:rgb\(([^)]*)\)', style)
    stroke = 'stroke:none' not in style
    pts = [(float(nums[i]), float(nums[i+1])) for i in range(0, len(nums) - 1, 2)]
    if not pts: continue
    xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
    out.append((min(xs), max(xs), min(ys), max(ys), 'S' if stroke else 'F', fill.group(1) if fill else '', ''.join(cmds)[:12], tr or ''))
for o in out:
    print('%.3f\t%.3f\t%.3f\t%.3f\t%s\t%s\t%s\t%s' % o)
```

digitize2.py (`python3 -I digitize2.py shapes.tsv > soares2017_fig5_digitised.csv`)
```python
# Soares et al. 2017 Fig. 5: bar heights from the vector drawing of the publisher PDF (page 9).
# input: shapes.tsv (rects.py on pdftocairo -svg output); output: CSV on stdout
import sys
rows = []
for l in open(sys.argv[1]):
    f = l.rstrip('\n').split('\t')
    rows.append(dict(x0=float(f[0]), x1=float(f[1]), y0=float(f[2]), y1=float(f[3]), col=f[5], cmd=f[6]))
dark = lambda r: r['col'].startswith('13.7')
P = {  # panel: (region, tick values top->bottom, class, labels in x order)
 'A': ((120, 300, 60, 160), [1.0, 0.5, 0.0, -0.5, -1.0], 'class',
       ['DAG', 'TG', 'PG', 'LBPA', 'SLBPA', 'PtdCho', 'PtdEt', 'PtdSer', 'PtdIns', 'SM', 'Cer', 'GlcCer']),
 'B': ((330, 480, 60, 160), [20, 15, 10, 5, 0], 'TG',
       ['50:2', '50:3', '52:2', '52:3', '52:4', '52:5', '54:3', '54:4', '54:5', '54:6', '54:7', '56:5', '56:6', '56:7', '56:8', '58:7', '58:8', '58:9', '58:10']),
 'C': ((120, 300, 200, 300), [25, 20, 15, 10, 5, 0], 'PtdCho',
       ['32:0', '32:1', '34:1', '34:2', '34:3', '36:2', '36:3', '36:4', '36:5', '38:4', '38:5', '38:6', '40:6', '40:7']),
 'D': ((330, 480, 200, 300), [25, 20, 15, 10, 5, 0], 'PtdEt',
       ['monoacyl_19:0', 'monoacyl_21:0', 'monoacyl_21:2', 'diacyl_34:2', 'diacyl_36:2', 'diacyl_36:3', 'diacyl_36:4', '1-alkyl,2-acyl_36:5', 'diacyl_38:4', 'diacyl_38:5', '1-alkyl,2-acyl_38:5', 'diacyl_38:6', 'diacyl_40:6', 'diacyl_40:7']),
 'E': ((120, 300, 370, 470), [30, 20, 10, 0], 'SM',
       ['34:1', '36:1', '38:1', '40:1', '40:2', '41:1', '41:2', '42:1', '42:2', '42:3', '44:4']),
 'F': ((330, 480, 370, 470), [80, 60, 40, 20, 0], 'PtdIns',
       ['36:2', '36:4', '38:4', '38:5', '40:4', '40:5', '40:6'])}
print('panel,class,label,sex,value,y_end_pt,zero_pt,pt_per_unit')
for p, ((a, b, c, d), tv, cls, labs) in P.items():
    R = [r for r in rows if r['x0'] > a and r['x1'] < b and r['y0'] > c and r['y1'] < d and r['cmd'] == 'MLLLZM']
    T = [r for r in R if dark(r) and 2.2 < r['x1'] - r['x0'] < 2.7 and r['y1'] - r['y0'] < 0.5]
    tx = min(t['x0'] for t in T)
    ty = sorted(set(round((t['y0'] + t['y1']) / 2, 3) for t in T if abs(t['x0'] - tx) < 0.5))
    assert len(ty) == len(tv), (p, ty)
    ppu = (ty[-1] - ty[0]) / (tv[0] - tv[-1])
    zero = ty[tv.index(0)] if 0 in tv else None
    bars = sorted([r for r in R if 1.2 < r['x1'] - r['x0'] < 12 and r['x0'] > tx + 3 and r['y1'] - r['y0'] < 80], key=lambda r: r['x0'])
    if p == 'A':  # single (white) bars, may extend above or below zero
        assert len(bars) == len(labs) and not any(dark(r) for r in bars), p
        for lab, r in zip(labs, bars):
            yend = r['y0'] if r['y0'] < zero - 0.2 else r['y1']
            print('%s,%s,%s,F_rel_M,%.4f,%.3f,%.3f,%.3f' % (p, 'class', lab, (zero - yend) / ppu, yend, zero, ppu))
    else:
        bars = [r for r in bars if abs(r['y1'] - zero) < 0.3]  # bars stand on the zero line (drops legend keys)
        assert len(bars) == 2 * len(labs), (p, len(bars))
        for i, lab in enumerate(labs):
            m, f = bars[2 * i], bars[2 * i + 1]
            assert dark(m) and not dark(f), (p, lab)
            for s, r in (('M', m), ('F', f)):
                print('%s,%s,"%s",%s,%.4f,%.3f,%.3f,%.3f' % (p, cls, lab, s, (zero - r['y0']) / ppu, r['y0'], zero, ppu))
```

Used by: /omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/gonads_snRNAseq_and_lipidomics_analysis_refactored/scripts/figures/figure_s1.R, section S1J; output
figure_source_data/TableS16_published_lipidome_comparison.csv.
