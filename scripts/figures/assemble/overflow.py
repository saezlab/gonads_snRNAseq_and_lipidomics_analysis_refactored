# Report text that runs off a panel, or words that overprint each other.
#
#   python3 overflow.py                 # every panel in .build/panels
#   python3 overflow.py FigS7E          # one panel (substring match)
#
# Uses pdftotext -bbox, so it reads the glyph boxes the PDF actually carries
# rather than re-deriving them from the ggplot spec. Two checks:
#   OUT  - a word's box crosses the page edge: the text is clipped in print.
#          Reliable - act on these.
#   OVER - two words on the same line overlap by more than TOL. A CANDIDATE,
#          not a verdict: confirm it by eye before changing anything.
#
# Why OVER needs confirming: pdftotext reports a rotated word's box in its own
# rotated frame, so for a 45-degree axis label the box is honest about the text
# but says nothing useful about where the glyphs sit on the page. Rotated
# labels that are visibly clear of each other therefore report as overlapping
# (figure_s7.R's siRNA axes are the standing example). The upright() filter
# below removes the 90-degree cases but cannot catch 45 degrees: a rotated
# fragment and an upright word of the same length have the same box shape.
#
# A panel drawn at its final page size has no outer margin to absorb overflow,
# so a word even slightly outside the media box is genuinely cut.
import glob, os, re, subprocess, sys, html

P = '/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/supp_figures/.build/panels'
MAIN = '/omics/odcf/analysis/OE0538_projects/DO-0012/fcgl_paper/figure_panels'
TOL = 0.6          # pt of overlap to tolerate (kerning, italic side bearings)
EDGE = 0.5         # pt a word may cross the page edge before it counts

WORD = re.compile(
    r'<word xMin="([\d.]+)" yMin="([\d.]+)" xMax="([\d.]+)" yMax="([\d.]+)">(.*?)</word>')
PAGE = re.compile(r'<page width="([\d.]+)" height="([\d.]+)">')


def words(path):
    xml = subprocess.run(['pdftotext', '-bbox', '-q', path, '-'],
                         capture_output=True, text=True).stdout
    m = PAGE.search(xml)
    if not m:
        return None, []
    page = (float(m[1]), float(m[2]))
    out = []
    for w in WORD.finditer(xml):
        out.append((float(w[1]), float(w[2]), float(w[3]), float(w[4]),
                    html.unescape(w[5])))
    return page, out


def check(path):
    page, ws = words(path)
    if page is None:
        return []
    pw, ph = page
    hits = []
    for x0, y0, x1, y1, t in ws:
        if not t.strip():
            continue
        if x0 < -EDGE or y0 < -EDGE or x1 > pw + EDGE or y1 > ph + EDGE:
            over = max(-x0, -y0, x1 - pw, y1 - ph)
            hits.append(('OUT ', t, over))
    # overprint: same text line (y ranges overlap by more than half), x overlap.
    # Rotated words are skipped. pdftotext reports an axis-aligned box, so a
    # 45- or 90-degree label is boxed far wider and taller than its glyphs and
    # neighbouring rotated labels "overlap" when they are in fact clear of each
    # other - that produced false hits on every rotated gene-name axis. A
    # horizontal Arial word is about 0.5 * nchar as wide as it is tall; well
    # under that means the word is turned.
    def upright(w):
        x0, y0, x1, y1, t = w
        n = len(t.strip())
        h = y1 - y0
        # 0.75: a 45-degree word's box is about as wide as it is tall, so a
        # short fragment like "xra" sat just above a tighter threshold
        return n == 0 or h <= 0 or (x1 - x0) >= 0.75 * 0.5 * n * h

    ws2 = [w for w in ws if w[4].strip() and upright(w)]
    for i in range(len(ws2)):
        xa0, ya0, xa1, ya1, ta = ws2[i]
        for j in range(i + 1, len(ws2)):
            xb0, yb0, xb1, yb1, tb = ws2[j]
            dy = min(ya1, yb1) - max(ya0, yb0)
            if dy <= 0.5 * min(ya1 - ya0, yb1 - yb0):
                continue
            dx = min(xa1, xb1) - max(xa0, xb0)
            if dx > TOL:
                hits.append(('OVER', f'{ta!r} / {tb!r}', dx))
    return hits


def main():
    pat = sys.argv[1] if len(sys.argv) > 1 else ''
    files = sorted(glob.glob(f'{P}/*.pdf') + glob.glob(f'{MAIN}/*.pdf'))
    files = [f for f in files if pat.lower() in os.path.basename(f).lower()]
    bad = 0
    for f in files:
        hits = check(f)
        if not hits:
            continue
        bad += 1
        print(f'\n{os.path.basename(f)}')
        for kind, t, v in sorted(hits, key=lambda h: -h[2])[:6]:
            print(f'   {kind} {v:5.1f} pt  {t[:72]}')
        if len(hits) > 6:
            print(f'   ... and {len(hits) - 6} more')
    print(f'\n{bad} of {len(files)} panels with clipped or overprinted text')


main()
