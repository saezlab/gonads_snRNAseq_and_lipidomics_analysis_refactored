#!/usr/bin/env python3
"""Table S30: the cohorts of the study, the datasets generated from each and the panels
drawn from each dataset (part a), and every main and supplementary panel mapped to its
dataset, strain, platform, unit of replication, sample numbers and exclusions (part b).

Run from the repository root:
    python3 -I scripts/workflows/30_table_s30.py --output=FRESH_DIRECTORY [--manuscript=TXT]

Every count is taken from a tracked roster, data file or saved result that the
panel uses. Where no tracked file gives the number, the value is taken from the
legend or Methods (confidence "from-legend-only") or left as XYZ. Nothing here
reads RDS/h5ad objects. Standard library only.

Outputs, in a fresh --output directory (the promoted copy lives in
results/current/01_gonadal_sex_and_hepatic_lipid_homeostasis/supplementary_tables/):
TableS30_cohort_dataset_panels.csv (part a: one row per dataset, grouped by the cohort
it came from, with the panels drawn from it),
TableS30.csv (part b: one row per panel and table),
TableS30_cohorts.csv (the counting evidence, one row per comparison key),
TableS30_discrepancies.csv (legend or Methods text against the data) and
TableS30_inputs.csv (every file read, with its SHA-256).

--manuscript optionally takes a plain-text export of the manuscript and prints
whether each quoted legend or Methods phrase occurs in it; that check is not
written to the outputs, because the manuscript is not part of the repository.
"""
import argparse, csv, hashlib, json, os, re, sys, zipfile
import xml.etree.ElementTree as ET
from collections import Counter

R = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
P = argparse.ArgumentParser()
P.add_argument("--output", required=True)
P.add_argument("--manuscript", default="")
a = P.parse_args()
a.out = os.path.abspath(a.output)
for protected in ("results/current", "results/figure_panels", "data", "scripts", "docs"):
    if a.out == os.path.join(R, protected) or a.out.startswith(os.path.join(R, protected) + os.sep):
        sys.exit(f"Refusing to write under {protected}; choose a fresh directory and promote by copy.")
if os.path.exists(a.out):
    sys.exit(f"Choose a fresh output directory: {a.output}")
INPUTS = []  # (path relative to the repository, used for, sha256)


def track(path, why):
    full = os.path.join(R, path)
    if not os.path.exists(full):
        sys.exit(f"Missing tracked input: {path}")
    INPUTS.append((path, why, hashlib.sha256(open(full, "rb").read()).hexdigest()))
    return full


def rd(path, why):
    with open(track(path, why), encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def xlsx_rows(path, sheet):
    """Rows of one worksheet, values as strings (standard library only)."""
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    rel = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
    with zipfile.ZipFile(path) as z:
        shared = [("".join(t.text or "" for t in si.iter(f"{{{ns['m']}}}t")))
                  for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si", ns)] if "xl/sharedStrings.xml" in z.namelist() else []
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rid = next(sh.get(rel) for sh in wb.find("m:sheets", ns) if sh.get("name") == sheet)
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        target = next(r.get("Target") for r in rels if r.get("Id") == rid).lstrip("/")
        target = target if target.startswith("xl/") else "xl/" + target
        out = []
        for row in ET.fromstring(z.read(target)).iter(f"{{{ns['m']}}}row"):
            vals = {}
            for c in row.findall("m:c", ns):
                col = re.match(r"[A-Z]+", c.get("r")).group(0)
                idx = 0
                for ch in col:
                    idx = idx * 26 + ord(ch) - 64
                v = c.find("m:v", ns)
                if c.get("t") == "inlineStr":
                    txt = "".join(t.text or "" for t in c.iter(f"{{{ns['m']}}}t"))
                elif v is None:
                    txt = None
                elif c.get("t") == "s":
                    txt = shared[int(v.text)]
                else:
                    txt = v.text
                vals[idx - 1] = txt
            out.append([vals.get(i) for i in range(max(vals) + 1)] if vals else [])
        return out


def fmt(c, order=None):
    keys = order or sorted(c)
    return ", ".join(f"{k} {c[k]}" for k in keys if k in c)


V, L, D, U = "verified-from-data", "from-legend-only", "from-repo-doc", "unknown"
C = {}  # cohort key -> dict

# ---------------------------------------------------------------- FCG roster
grp = {}
for r in xlsx_rows(track("data/Suppl_Table_1_OverviewData.xlsx", "FCG roster (sheet 'Sample overview')"), "Sample overview")[1:]:
    if len(r) > 2 and r[1]:
        grp[r[1]] = r[2]
meta = rd("data/RNA/meta_data_df.csv", "FCG sci-RNA-seq pseudobulk roster")
lipclean = track("data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv", "FCG lipid sample rows")
norm = lambda s: "sx42_" + str(int(re.split(r"[-_]", s)[1]))
rna_s = {norm(r["sample_name"]) for r in meta} if meta else set()
lip_s = set()
with open(lipclean) as fh:
    next(fh)
    lip_s = {norm(l.split(",")[0]) for l in fh if l.strip()}
G4 = ["XXO", "XXT", "XYO", "XYT"]
if grp and rna_s and lip_s:
    shared = rna_s & lip_s
    cg = Counter(grp[s] for s in shared)
    wt = sorted((s for s in lip_s if grp.get(s) == "XYT-WT"), key=lambda s: int(s.split("_")[1]))
    gon = Counter("gonadal F" if grp[s] in ("XXO", "XYO") else "gonadal M" for s in shared)
    chrom = Counter("XX" if grp[s].startswith("XX") else "XY" for s in shared)
    fcg = dict(n=fmt(cg, G4) + f" (gonadal F {gon['gonadal F']}, gonadal M {gon['gonadal M']})",
               total=str(len(shared)), conf=V, wt=wt, cg=cg, gon=gon, chrom=chrom)
else:
    fcg = dict(n="XXO 10, XXT 11, XYO 11, XYT 11 (gonadal F 21, gonadal M 22)", total="43", conf=L, wt=["XYZ"],
               cg=Counter(XXO=10, XXT=11, XYO=11, XYT=11), gon=Counter({"gonadal F": 21, "gonadal M": 22}),
               chrom=Counter(XX=21, XY=22))
EX_FCG = (f"None of the 43 FCG mice excluded. The 5 wild-type XY-testes males ({', '.join(fcg['wt'])}), profiled in the "
          "same batch, are excluded by design (used only in Fig S1E).")
C["FCG_LIP"] = dict(ds="FCG cohort (12-wk FCG, C57BL/6J background), whole-liver bulk lipidomics",
                    pl="Untargeted LC-MS/MS lipidomics (Vanquish UHPLC-Orbitrap Exploris 240), pos+neg mode, TIC-normalised",
                    unit="mice", n=fcg["n"], total=fcg["total"], ex=EX_FCG, conf=fcg["conf"],
                    ev="Suppl_Table_1_OverviewData.xlsx x fcg_liver_csb126_matrix.csv x meta_data_df.csv (shared roster)")
C["FCG_RNA"] = dict(ds="FCG cohort, liver sci-RNA-seq, pseudobulk per mouse x cell type (5 cell types)",
                    pl="sci-RNA-seq (single-nucleus combinatorial indexing), NovaSeq 6000",
                    unit="mice (pseudobulk profiles)", n=fcg["n"], total=fcg["total"],
                    ex=EX_FCG.replace("(used only in Fig S1E)", "(their 46,506 nuclei are dropped; 419,906 nuclei of the 43 FCG mice used)") +
                    " Nucleus-level QC/doublet removal as in Methods.",
                    conf=fcg["conf"], ev="data/RNA/meta_data_df.csv (43 mice x 5 cell types = 215 profiles)")
ch = fcg["chrom"]
C["FCG_RNA_CHR"] = dict(C["FCG_RNA"], n=f"XX {ch['XX']} (XXO+XXT), XY {ch['XY']} (XYO+XYT)")
C["FCG_LIP_CHR"] = dict(C["FCG_LIP"], n=f"XX {ch['XX']} (XXO+XXT), XY {ch['XY']} (XYO+XYT)")
C["FCG_LIP_XX"] = dict(C["FCG_LIP"], n=f"XXT {fcg['cg']['XXT']}, XXO {fcg['cg']['XXO']}", total=str(fcg['cg']['XXT'] + fcg['cg']['XXO']))
C["FCG_RNA_XX"] = dict(C["FCG_RNA"], n=f"XXT {fcg['cg']['XXT']}, XXO {fcg['cg']['XXO']}", total=str(fcg['cg']['XXT'] + fcg['cg']['XXO']))
C["FCG_LIP_WT"] = dict(C["FCG_LIP"], ds="FCG cohort XY-testes vs wild-type C57BL/6J males (same batch), bulk lipidomics",
                       n=f"XYT {fcg['cg']['XYT']}, XYT-WT {len(fcg['wt'])}", total=str(fcg['cg']['XYT'] + len(fcg['wt'])),
                       ex="None. Only comparison in which the 5 XYT-WT males are used.")
zon = rd("data/RNA/zonation/current/fcg/meta_data_df_zonation.csv", "FCG zonal pseudobulk roster")
if zon:
    zc = Counter((r["gonadal_type"], r["zonation_type"]) for r in zon)
    zn = len({r["sample_name"] for r in zon})
    C["FCG_ZON"] = dict(C["FCG_RNA"], ds="FCG cohort, sci-RNA-seq hepatocyte nuclei split into pericentral/periportal (UCell score), zonal pseudobulk per mouse",
                        unit="mice (x 2 zones)", n=f"gonadal F {zc[('Ovaries','Pericentral')]}, gonadal M {zc[('Testes','Pericentral')]} (each with PC + PP profile)",
                        total=str(zn), conf=V,
                        ex=C["FCG_RNA"]["ex"] + " Hepatocyte nuclei without a scorable zonation signal excluded from zonal analyses (42,317 per S13B legend).",
                        ev="data/RNA/zonation/current/fcg/meta_data_df_zonation.csv; zonation from pcppheps_score.rds (not read here)")
else:
    C["FCG_ZON"] = dict(C["FCG_RNA"], conf=L)

# ---------------------------------------------------------------- GDX cohort
with open(track("data/metabolomics/lipidomics_gdxhr.csv", "GDX vehicle-only lipidomics sample columns"), encoding="utf-8-sig") as fh:
    gl = [h for h in next(csv.reader(fh)) if h.startswith("csb177-")]
grna = rd("data/RNA/meta_data_df_gdxhr.csv", "GDX vehicle-only sci-RNA-seq roster")
hr = rd("data/cohorts/gdx_hormone_replacement/gdx_hormone_roster_44mice_pump_status.csv", "GDX/hormone-replacement 44-mouse roster with pump status")
nopump = sorted([r["sequencing_name"] for r in hr if r["pump_status"] != "yes"], key=lambda s: int(s.split("_")[1])) if hr else []
nopump_grp = {r["sequencing_name"]: r["group"] for r in hr} if hr else {}
GL = {"f_s_v": "F sham", "f_g_v": "F GDX", "m_s_v": "M sham", "m_g_v": "M GDX"}
gdx_c = Counter(GL[h.split("_", 1)[1]] for h in gl)
gdx_ids = {h.split("_")[0].replace("-", "_").replace("_0", "_") for h in gl}
veh_nopump = [s for s in nopump if nopump_grp.get(s, "").endswith("_v") and s in gdx_ids]
EX_GDX = ("No mouse excluded: no hormone was intended for a vehicle animal, and this comparison controls for the surgery (Methods).")
GO = ["F sham", "F GDX", "M sham", "M GDX"]
C["GDX_LIP"] = dict(ds="Gonadectomy cohort csb177 (sham vs GDX, vehicle arms only), whole-liver bulk lipidomics",
                    pl="Untargeted LC-MS/MS lipidomics", unit="mice", n=fmt(gdx_c, GO) if gl else "XYZ", total=str(len(gl)) if gl else "XYZ",
                    ex=EX_GDX, conf=V if gl else U, ev="data/metabolomics/lipidomics_gdxhr.csv; pump status from data/cohorts/gdx_hormone_replacement roster")
if grna:
    rc = Counter(GL[r["group"].replace("-", "_")] for r in grna if r["cell_type"] == "Hepatocytes")
    C["GDX_RNA"] = dict(C["GDX_LIP"], ds="Gonadectomy cohort csb177 (sham vs GDX, vehicle arms), liver sci-RNA-seq pseudobulk",
                        pl="sci-RNA-seq", n=fmt(rc, GO), total=str(sum(rc.values())), conf=V, ev="data/RNA/meta_data_df_gdxhr.csv")
else:
    C["GDX_RNA"] = dict(C["GDX_LIP"], conf=U)
for k, sexes, lab in (("GDX_LIP_M", ("M sham", "M GDX"), "male"), ("GDX_RNA_M", ("M sham", "M GDX"), "male")):
    base = C[k[:-2]]
    cc = gdx_c if k.startswith("GDX_LIP") else rc
    C[k] = dict(base, n=fmt(cc, list(sexes)), total=str(sum(cc[s] for s in sexes)))
if hr:
    # The imported roster keeps its original column name (used_in_S8CD); those panels are now Figure S5C-D.
    used = [r for r in hr if r["used_in_S8CD"] == "TRUE"]
    hc = Counter(r["group"] for r in used)
    order = ["f_s_v", "f_g_v", "f_g_e", "f_g_t", "m_s_v", "m_g_v", "m_g_e", "m_g_t"]
    C["GDX_HR"] = dict(ds="Gonadectomy + hormone replacement cohort csb177 (8 arms: sham-vehicle, GDX-vehicle, GDX-estradiol, GDX-testosterone per sex)",
                       pl="sci-RNA-seq (S5C) and bulk LC-MS lipidomics (S5D)", unit="mice",
                       n=fmt(hc, order) + " (s=sham, g=GDX; v=vehicle, e=estradiol, t=testosterone)", total=str(len(used)),
                       ex="Mice without an osmotic pump are excluded from every comparison involving hormone supplementation (Methods).",
                       conf=V, ev="data/cohorts/gdx_hormone_replacement/gdx_hormone_roster_44mice_pump_status.csv (used_in_S8CD)")
else:
    C["GDX_HR"] = dict(ds="Gonadectomy + hormone replacement cohort", pl="sci-RNA-seq + lipidomics", unit="mice", n="XYZ", total="38",
                       ex="38 of 44 mice of the roster", conf=L, ev="Methods")
# Zone-resolved and whole-hepatocyte profiles of the same arms (Workflow 33), counted from the profile rosters
for k, role, pl in (("GDX_HR_ZON", "gdx_hormone_zonation", "sci-RNA-seq, paired pericentral/periportal hepatocyte pseudobulk per mouse"),
                    ("GDX_HR_PROG", "gdx_hormone_cell_types", "sci-RNA-seq, hepatocyte pseudobulk per mouse (all hepatocytes and by zone)")):
    path = f"data/RNA/cell_type_counts/{role}/profiles.csv"
    mice = {(r["sample_name"], r["group"].replace("-", "_")) for r in rd(path, "Hormone-replacement pseudobulk profiles")}
    mc = Counter(g for _, g in mice)
    C[k] = dict(C["GDX_HR"], pl=pl, total=str(len(mice)), conf=V, ev=path,
                n=fmt(mc, ["f_s_v", "f_g_v", "f_g_e", "f_g_t", "m_s_v", "m_g_v", "m_g_e", "m_g_t"]) + " (s=sham, g=GDX; v=vehicle, e=estradiol, t=testosterone)")

# Targeted plasma steroids of the same 44 animals (Workflows 58 to 60). The run carries no external
# calibration, so its values are peak-area ratios to the isotope-labelled internal standard and are
# never concentrations; the six pumpless mice are excluded on recorded pump status, never on a value.
ster = rd("data/metabolomics/plasma_steroids_lcms/gdxhr_steroids_area_ratio.csv", "GDXHR plasma steroid area ratios")
if ster:
    ster_assayed = {r["sequencing_name"] for r in ster}
    ster_pump = {r["sequencing_name"] for r in ster if r["pump_status"] == "yes"}
    ster_vehicle = {r["sequencing_name"] for r in ster if r["arm"].endswith("_v")}
    ster_arm = Counter(r["arm"] for r in ster
                       if r["sequencing_name"] in ster_pump and r["hormone"] == "Testosterone")
    ster_nd = Counter(r["hormone"] for r in ster if r["censored"] == "True" or r["censored"] == "TRUE")
    assert len(ster_assayed) == 44 and len(ster_pump) == 38 and sum(ster_arm.values()) == 38 \
        and len(ster_vehicle) == 22, (len(ster_assayed), len(ster_pump), sum(ster_arm.values()), len(ster_vehicle))
    C["GDX_STER"] = dict(
        ds="Gonadectomy + hormone replacement cohort csb177, targeted plasma steroid LC-MS/MS",
        pl="Targeted LC-MS/MS (Agilent 1290 Infinity, Kinetex 1.3 um, SPE steroid extraction, ESI+, SciexOS); "
           "peak-area ratio to the matching isotope-labelled internal standard, no external calibration",
        unit="mice",
        n=fmt(ster_arm, ["f_s_v", "f_g_v", "f_g_e", "f_g_t", "m_s_v", "m_g_v", "m_g_e", "m_g_t"])
          + " (s=sham, g=GDX; v=vehicle, e=estradiol, t=testosterone)"
          + f"; {len(ster_assayed)} assayed, {len(ster_pump)} with a pump retained, "
          + f"{len(ster_vehicle)} vehicle mice for the GDX-versus-sham and sham-male-versus-sham-female contrasts",
        total=str(len(ster_pump)),
        ex="6 of 44 mice excluded from the replacement contrasts on recorded pump status and never on a hormone "
           "value: " + ", ".join(nopump) + ". The vehicle contrasts keep all 22 vehicle mice, since no hormone was "
           "intended for a vehicle animal. Non-detections are not imputed and not dropped: they enter a Tobit model "
           "as values below that animal's own limit (testosterone "
           + str(ster_nd["Testosterone"]) + ", estradiol " + str(ster_nd["Estradiol"]) + " of 44 assayed).",
        conf=V, ev="data/metabolomics/plasma_steroids_lcms/gdxhr_steroids_area_ratio.csv")
else:
    C["GDX_STER"] = dict(C["GDX_HR"], ds="Gonadectomy + hormone replacement cohort csb177, plasma steroids",
                         pl="Targeted LC-MS/MS", conf=U)

# ---------------------------------------------------------------- FISH
seg = rd("results/current/04_pericentral_and_periportal_hepatocyte_bias/gdx_rna_fish/tables/segment_per_slide.csv", "Fig S13H FISH per-section table")
if seg:
    fc = Counter(GL[r["group"]] for r in seg)
    np_ = [r["sample"] + f" ({r['group']})" for r in seg if r["pump_status"] != "yes"]
    C["FISH"] = dict(ds="Gonadectomy cohort csb177, whole-section RNA FISH (Cyp2e1 PC / Cyp2f2 PP)",
                     pl="RNA FISH (Cyp2e1, Cyp2f2), Olympus VS200 slide scanner, pixel-level segmentation",
                     unit="sections (1 per mouse)", n=fmt(fc, ["F sham", "M sham", "M GDX"]), total=str(len(seg)),
                     ex="1 scan replaced: 24 Nov scan of CSB177_41 (low contrast, tile shading, bead) -> 4 Dec rescan used; 18 scans, 17 analysed. "
                        "No-pump mice " + ", ".join(np_) + " retained (pump-only sensitivity test, 4 v 4, in segment_tests.csv). Edge band, brightest 0.5% pixels and slide-edge artefacts masked.",
                     conf=V, ev="results/current/04_*/gdx_rna_fish/tables/segment_per_slide.csv")
else:
    C["FISH"] = dict(ds="GDX FISH", pl="RNA FISH", unit="sections", n="F sham 6, M sham 6, M GDX 5", total="17", ex="XYZ", conf=L, ev="legend")

kseg = rd("results/current/04_pericentral_and_periportal_hepatocyte_bias/cyp2c38ko_rna_fish/tables/segment_per_slide.csv", "Fig S14E FISH per-section table")
if kseg:
    kf = Counter({"m_wt": "M WT", "m_hetko": "M hetKO"}[r["group"]] for r in kseg)
    C["FISH_KO"] = dict(ds="Cyp2c38 hetKO cohort csb327, whole-section RNA FISH (Cyp2e1 PC / Cyp2f2 PP)",
                        pl="RNA FISH (Cyp2e1, Cyp2f2), Olympus VS200 slide scanner, pixel-level segmentation",
                        unit="sections (1 per mouse)", n=fmt(kf, ["M WT", "M hetKO"]), total=str(len(kseg)),
                        ex="No scan excluded. Edge band, brightest 0.5% pixels and slide-edge artefacts masked.",
                        conf=V, ev="results/current/04_*/cyp2c38ko_rna_fish/tables/segment_per_slide.csv")
else:
    C["FISH_KO"] = dict(ds="Cyp2c38 hetKO FISH", pl="RNA FISH", unit="sections", n="M WT 6, M hetKO 6", total="12", ex="XYZ", conf=L, ev="legend")

# ---------------------------------------------------------------- P14
p14 = rd("data/cohorts/p14/sex_assignment.csv", "P14 sex assignment")
if p14:
    pc = Counter(r["sex_called"] for r in p14)
    agree = all(r["agrees"] == "TRUE" for r in p14)
    C["P14"] = dict(ds="Pre-pubertal wild-type C57BL/6J mice at postnatal day 14 (csb303)", pl="sci-RNA-seq (hepatocyte pseudobulk; 2 sequencing batches)",
                    unit="mice", n=f"female {pc['female']}, male {pc['male']}", total=str(len(p14)),
                    ex="None. Sex from Xist / chrY expression; " + ("agrees with recorded sex for all mice." if agree else "DISAGREES with record for some mice."),
                    conf=V, ev="data/cohorts/p14/sex_assignment.csv")
else:
    C["P14"] = dict(ds="P14 mice", pl="sci-RNA-seq", unit="mice", n="female 3, male 3", total="6", ex="XYZ", conf=L, ev="legend")

# ---------------------------------------------------------------- XO vs XX
xo = {}
for m in ("neg", "pos"):
    t = track(f"data/metabolomics/xx_vs_xo_20260619/raw/{m}/Normalized_TIC/Normalized-TIC_curated.txt", f"XO/XX lipidomics {m} curated TIC class row")
    with open(t, encoding="utf-8", errors="replace") as fh:
        xo[m] = Counter(f for f in fh.readline().rstrip("\n").split("\t") if f in ("XO", "XX"))
assert xo["neg"] == xo["pos"], "XO/XX rosters differ between ion modes"
xo = xo["neg"]
C["XO"] = dict(ds="XO and XX female mice (ovaries in both), whole-liver lipidomics", pl="Untargeted LC-MS/MS lipidomics (pos+neg)",
               unit="mice", n=f"XO {xo['XO']}, XX {xo['XX']}" if xo else "XO 14, XX 10", total=str(sum(xo.values())) if xo else "24",
               ex="None recorded (all 24 sample columns present in curated TIC export).", conf=V if xo else L,
               ev="data/metabolomics/xx_vs_xo_20260619/raw/*/Normalized_TIC/Normalized-TIC_curated.txt class row (both modes agree)")

# ---------------------------------------------------------------- sorted hepatocytes
s22 = rd("results/current/04_pericentral_and_periportal_hepatocyte_bias/sorted_fractions/source_data/FigureS15E_sorted_lipid_zonation_stats.csv", "S15E sorted-lipid stats (n_female/n_male)")
nf, nm = s22[0]["n_female"], s22[0]["n_male"]
C["SORT"] = dict(ds="Wild-type mice, magnetically sorted hepatocytes (PC-enriched and PP-enriched fractions per mouse; cohort TFN29)",
                 pl="Bulk LC-MS lipidomics, small-molecule metabolomics and bulk RNA-seq on the same sort",
                 unit="mice (x 2 fractions)", n=f"female {nf}, male {nm}", total=str(int(nf) + int(nm)),
                 ex="None recorded. Lipids: internal standards and lower-QC duplicate ions removed (feature-level, not samples).",
                 conf=V, ev="results/current/04_*/sorted_fractions/source_data/FigureS15E_sorted_lipid_zonation_stats.csv (n_female, n_male)")

# ---------------------------------------------------------------- Xenium
xc = rd("results/current/02_gonadal_sex_and_hepatocyte_gene_expression/xenium/checks/sex_by_core_xist.csv", "Xenium sex-by-core Xist check (Workflow 10)")
xs = Counter(r["sex"] for r in xc)
heps = sum(int(r["hepatocytes"]) for r in xc)
C["XEN"] = dict(ds="Wild-type 12-wk C57BL/6J liver tissue microarray, one slide; public BioImage Archive S-BIAD3448",
                pl="10x Xenium in situ (mMulti 100-gene panel)", unit="TMA cores (cells analysed; one 3 mm biopsy core per mouse)",
                n=f"female {xs['female']} cores, male {xs['male']} cores ({heps:,} hepatocytes after merging)", total=f"{len(xc)} cores; 10 mice",
                ex="No cores excluded. Cell-level: cells with <10 marker-gene counts removed (252,071 of 253,169 kept); 2 artefact nuclei outlines dropped; 14,694 touching hepatocyte nucleus pairs merged. "
                   "Statistics are cell-level Wilcoxon (cells as replicates).",
                conf=V, ev="results/current/02_*/xenium/checks/sex_by_core_xist.csv (Workflow 10); docs/workflow_plans/10_xenium_analysis.md; laboratory notebook entry CSB199 (mouse list, one biopsy per mouse)")

# ---------------------------------------------------------------- MALDI
m2 = track("data/maldi_msi/expt2/derived/expt2_analysed_extra_plot_var_20260518-1.csv", "MALDI experiment 2 ion export (373 ions)")
with open(m2, encoding="utf-8-sig") as fh:
    nion2 = sum(1 for _ in fh) - 1
secs = rd("data/maldi_msi/expt2/sections.csv", "MALDI experiment 2 sections (one per mouse)")
ss = Counter(r["sex"].lower() for r in secs)
C["MALDI2"] = dict(ds="Wild-type liver whole sections, MALDI experiment 2 (negative mode), same-section Cyp2f2 RNA FISH",
                   pl="MALDI-TIMS-MSI (timsTOF flex), negative ion mode + Cyp2f2 RNA FISH (15 um pixel)",
                   unit="mice (one whole section each; pixels analysed)",
                   n=f"female {ss['female']}, male {ss['male']} ({'; '.join(r['section'] for r in secs)}); {nion2} ions",
                   total=f"{len(secs)} mice",
                   ex="Off-tissue pixel clusters, pixels with <10 ions and ions in <50 pixels removed (Methods); no section excluded. With one section per sex the estimates are descriptive.",
                   conf=V, ev="data/maldi_msi/expt2/sections.csv; data/maldi_msi/expt2/derived/expt2_analysed_extra_plot_var_20260518-1.csv")
cores = rd("data/maldi_msi/expt4/samples.csv", "MALDI experiment 4 core -> sex map (one core per mouse)")
cs = Counter(r["sex"].lower() for r in cores)
with open(track("results/current/04_pericentral_and_periportal_hepatocyte_bias/maldi_msi/source_data/Figure4H_points.csv", "Fig 4E ions (Workflow 24)"), encoding="utf-8") as fh:
    nion4 = sum(1 for _ in fh) - 1
C["MALDI4"] = dict(ds="Wild-type liver tissue microarray, MALDI experiment 4 (negative mode), FISH-registered zones",
                   pl="MALDI-TIMS-MSI (timsTOF flex), negative ion mode + Cyp2e1/Cyp2f2 RNA FISH",
                   unit="mice (one TMA core each)", n=f"female {cs['female']}, male {cs['male']} mice; {nion4} unflagged ions",
                   total=f"{len(cores)} mice", ex="No core excluded; flagged ions removed (Workflow 24).",
                   conf=V, ev="data/maldi_msi/expt4/samples.csv; results/current/04_*/maldi_msi/source_data/Figure4H_points.csv")
mh = rd("results/current/04_pericentral_and_periportal_hepatocyte_bias/maldi_msi/source_data/FigureS16C_summary.csv", "S16C matched ions")
C["MALDI24"] = dict(C["MALDI4"], ds="MALDI experiments 2 and 4 (ions matched by m/z)", unit="mice per experiment; matched ions",
                    n=f"experiment 4: {C['MALDI4']['n'].split(';')[0]}; experiment 2: female {ss['female']}, male {ss['male']}; {mh[0]['n_ions']} matched ions",
                    total=f"{len(cores)} + {len(secs)} mice", ev=C["MALDI4"]["ev"] + "; data/maldi_msi/expt2/sections.csv; FigureS16C_summary.csv")
msms = rd("data/maldi_msi/expt4/msms_identifications.csv", "on-tissue MS/MS identifications (S15D)")
C["MSMS"] = dict(C["MALDI4"], ds="MALDI experiment 4, on-tissue iPRM-PASEF MS/MS of CerP 40:1;O2, SM 40:1;O2, PI 36:2 and PI 40:6", pl="iPRM-PASEF MALDI-MS/MS (timsTOF flex)",
                 unit="TMA cores", n="two TMA cores of Experiment 4; core identity not recorded", total="2 cores", ex="Not applicable (identification, not a group comparison).",
                 ev="data/maldi_msi/expt4/msms_identifications.csv; data/maldi_msi/expt4/msms_report/README.md")

# ---------------------------------------------------------------- proteomics
pr = [c for c in rd("data/proteomics/wt_liver_proteomics.csv", "WT bulk liver TMT proteomics (header)")[0] if re.match(r"(fe)?male_rep", c)]
pcn = Counter(c.split("_")[0] for c in pr)
C["PROT"] = dict(ds="Wild-type 12-wk C57BL/6J livers, bulk proteomics (P3225, fractionated)", pl="TMT LC-MS/MS (Orbitrap Fusion Lumos)",
                 unit="mice", n=f"female {pcn['female']}, male {pcn['male']}", total=str(len(pr)),
                 ex="None (feature-level: contaminants and duplicate-gene proteins removed).", conf=V, ev="data/proteomics/wt_liver_proteomics.csv")
pm = rd("results/current/03_gonadal_sex_biased_regulatory_circuitry/cyp2c38_in_vivo/protein_lipid_pairing/sample_pairing_manifest.csv", "hetKO protein-lipid pairing manifest")
kc = Counter(r["group"] for r in pm)
miss = [r["sample_id"] for r in pm if r["CYP2C38_measured"] != "TRUE"]
KO = ["F_WT", "F_KO", "M_WT", "M_KO"]
pk = rd("data/metabolomics/pnpla3ko_liver_20250424/raw/samples.csv", "Pnpla3 hetKO tissue lipidomics mice")
pkc = Counter(r["group"] for r in pk)
C["PNPLA3KO"] = dict(ds="Pnpla3 heterozygous knockout (hetKO, +/-) and control (+/+) liver, mice 10-11 weeks old (70-76 days), lipidomics April 2025; no male hetKO group, so the genotype "
                        "contrast is within females and the sex contrast within controls",
                     pl="LC-MS/MS lipidomics (liver tissue)", unit="mice",
                     n=", ".join(f"{k} {v}" for k, v in sorted(pkc.items())).replace("KO", "hetKO") + " mice, one batch, 8 pooled QC injections",
                     total=f"{len(pk)} mice",
                     ex="None: all 21 mice of the two notebook animal lists were analysed. Diet and body weight are recorded neither in the delivery nor in the notebook.",
                     conf=V, ev="data/metabolomics/pnpla3ko_liver_20250424/raw/samples.csv; data/metabolomics/pnpla3ko_liver_20250424/README.md; laboratory notebook entries CSB245 and CSB256 (birth and collection dates) and CSB263 (dates of death)")
C["KO"] = dict(ds="Cyp2c38 heterozygous KO (+/-) and WT littermates, whole-liver lipidomics + DIA proteomics (P4562; csb327)",
               pl="LC-MS/MS lipidomics; DIA proteomics (Orbitrap Astral)", unit="mice",
               n=fmt(kc, KO).replace("_", " ").replace("KO", "hetKO"), total=str(len(pm)),
               ex=f"No mouse excluded. CYP2C38 not detected in {len(miss)} male hetKO livers ({', '.join(miss)}): imputed, down-weighted (0.01), kept in test, drawn as open circles at zero in Fig 3E and left out of its boxes.",
               conf=V, ev="results/current/03_*/cyp2c38_in_vivo/protein_lipid_pairing/sample_pairing_manifest.csv")
org = rd("data/phenotyping/cyp2c38ko/Organ-collection-database---both-batches.csv", "hetKO organ-weight records")
oc = Counter((r["Sex"], r["Genotype"]) for r in org)
labs = Counter((r["Sex"], r["Label"]) for r in org)
dup = [f"{s}/{l}" for (s, l), n in labs.items() if n > 1]
# Figure S11A shows the 32 omics mice, selected exactly as in Workflow 19
# (scripts/reports/cohort_panels_phenotype.R, phenotype_omics_subset): batch-1
# organ rows 1-32 joined to the CSB327 sample key; row 4 (one of two labelled 19) is
# label 20; labels 23, 24 and 27 take the key's genotype. The sample sheet of laboratory
# notebook entry CSB327 settles both: it gives label 20 the weights and time of row 4,
# and the key's genotype for all 32 mice.
key = rd("data/phenotyping/cyp2c38ko/cyp2c38ko_liver_samples.csv", "Cyp2c38 hetKO sample sheet (S11A selection)")
b1 = org[:len(key)]
assert len(key) == 32 and len({r["mouse_label"] for r in key}) == 32 and len(org) > 32
assert not any(r["Label"] in {k["mouse_label"] for k in key} for r in org[32:])
assert [i for i, r in enumerate(b1, 1) if r["Label"] == "19"] == [4, 8] and not any(r["Label"] == "20" for r in b1)
b1_labels = [r["Label"] for r in b1]; b1_labels[3] = "20"
kbl = {k["mouse_label"]: k for k in key}
assert set(b1_labels) == set(kbl)
gflip = sorted(int(l) for r, l in zip(b1, b1_labels) if ("KO" if r["Genotype"] == "ko" else "WT") != kbl[l]["genotype"])
assert all(r["Sex"].upper() == kbl[l]["sex"] for r, l in zip(b1, b1_labels)) and gflip == [23, 24, 27]
sc = Counter((kbl[l]["sex"], kbl[l]["genotype"]) for l in b1_labels)
assert [sc[("F", "WT")], sc[("F", "KO")], sc[("M", "WT")], sc[("M", "KO")]] == [8, 8, 7, 9]
S11A_N = f"females {sc[('F','WT')]} WT, {sc[('F','KO')]} hetKO; males {sc[('M','WT')]} WT, {sc[('M','KO')]} hetKO"
C["KO_PHENO"] = dict(ds="Cyp2c38 hetKO omics mice (CSB327 key; batch-1 organ records)", pl="Body and liver weight", unit="mice",
                     n=f"F WT {sc[('F','WT')]}, F hetKO {sc[('F','KO')]}, M WT {sc[('M','WT')]}, M hetKO {sc[('M','KO')]}", total=str(len(b1)),
                     ex=f"Batch-2 records ({len(org) - len(b1)}) not plotted (historical 53-record version: --omics-key=all). "
                        "Organ row 4 is labelled 19 but is label 20 (weights and time of death in the CSB327 sample sheet). "
                        f"Labels {', '.join(map(str, gflip))}: organ-table genotype is wrong; the key, the CSB327 sample sheet and the proteomics agree and are used.",
                     conf=V, ev="data/phenotyping/cyp2c38ko/Organ-collection-database---both-batches.csv; data/phenotyping/cyp2c38ko/cyp2c38ko_liver_samples.csv; "
                        "results/current/03_*/cyp2c38_organ_weights/FigureS11A_collection_records.csv; laboratory notebook entry CSB327 (sample sheet)")

# ---------------------------------------------------------------- knockdowns and treatments
def kd_cols(path, why):
    with open(track(path, why), encoding="utf-8-sig") as fh:
        h = next(csv.reader(fh))[1:]
    return Counter(c.rsplit("_rep", 1)[0] for c in h)
apr = kd_cols("data/metabolomics/lipidomics_20250423transfections.csv", "April 2025 siRNA lipidomics wells")
s19 = rd("results/current/03_gonadal_sex_biased_regulatory_circuitry/supplementary_tables/TableS19_knockdown_efficiency_all_rounds.csv", "Table S19 per-round n_control/n_sirna")
def kd(keys):
    return ", ".join(f"{k} {apr[k]} wells" for k in keys)
EX_KD = "No samples excluded (Table S19 excluded_samples = 'none' for every round)." if all(r["excluded_samples"] == "none" for r in s19) else "See Table S19 excluded_samples."
KD_DS = "Primary hepatocytes from 9-13-wk WT female C57BL/6J; one preparation pooled from two animals; siRNA round 2025-04-23"
C["KD_APR_RNA"] = dict(ds=KD_DS, pl="Bulk RNA-seq (STAR/HTSeq)", unit="wells (technical replicates of 1 pooled preparation)",
                       n=kd(["neg2", "cyp2d9", "cyp2c38"]), total=f"{sum(apr[k] for k in ('neg2', 'cyp2d9', 'cyp2c38'))} wells", ex=EX_KD, conf=V,
                       ev="lipidomics_20250423transfections.csv columns (RNA wells matched 1:1 per Table S19 n=4/4)")
C["KD_APR_LIP"] = dict(C["KD_APR_RNA"], pl="LC-MS/MS lipidomics (primary hepatocytes)")
C["KD_MTMR11"] = dict(C["KD_APR_RNA"], n=kd(["neg2", "mtmr11"]), total=f"{apr['neg2'] + apr['mtmr11']} wells")
C["KD_MTMR11_LIP"] = dict(C["KD_MTMR11"], pl="LC-MS/MS lipidomics (primary hepatocytes)")
rr = {}
for r in s19:
    rr.setdefault(r["round"], set()).add(f"{r['n_control']}/{r['n_sirna']}")
C["KD_ALL"] = dict(ds=f"Primary hepatocyte siRNA, all {len(rr)} rounds ({', '.join(rr)}; {len(s19)} siRNA x target rows)",
                   pl="Bulk RNA-seq (+ lipidomics where available)", unit="wells per arm (control/siRNA)",
                   n="; ".join(f"{k}: {'/'.join(sorted(v))}" for k, v in rr.items()), total="see n per group",
                   ex=EX_KD, conf=V, ev="Table S19 (n_control, n_sirna, excluded_samples)")
rows = [r for r in s19 if r["round"] == "CSB336 (2026-11)"]
C["KD_CSB336"] = dict(C["KD_ALL"], ds="Primary hepatocyte siRNA, prespecified COSMOS+ designs (Pld1, Pld1+Pld2, Rxra, Cebpb, Pla2g4a), CSB336", pl="Bulk RNA-seq",
                      n=", ".join(sorted({f"{r['n_control']} control / {r['n_sirna']} siRNA wells per target" for r in rows})),
                      total=f"{(len({r['sirna'] for r in rows}) + 1) * int(rows[0]['n_control'])} wells ({len({r['sirna'] for r in rows})} designs + 1 shared control arm)")
l336 = Counter(r["sirna"] for r in rd("data/metabolomics/enzyme_kd_csb336_exp4_20261119/raw/samples_csb336.csv", "CSB336 lipidomics wells"))
C["KD_CSB336_LIP"] = dict(C["KD_CSB336"], pl="LC-MS/MS lipidomics (primary hepatocytes)",
                          n=", ".join(sorted({f"{l336['Control']} control / {v} siRNA wells per target" for k, v in l336.items() if k != "Control"})),
                          total=f"{sum(l336.values())} wells ({len(l336) - 1} designs + 1 shared control arm)",
                          ev="data/metabolomics/enzyme_kd_csb336_exp4_20261119/raw/samples_csb336.csv; Table S19")
apr_rows = [r for r in s19 if r["round"] == "2025-04-23"]
C["KD_APR2504"] = dict(C["KD_ALL"], pl="Bulk RNA-seq (STAR/HTSeq)",
                       ds="Primary hepatocyte siRNA, April 2025 round ("
                          + ", ".join(sorted(r["gene"] for r in apr_rows)) + "); one preparation pooled from two female mice",
                       n=", ".join(sorted({f"{r['n_control']} control / {r['n_sirna']} siRNA wells per target" for r in apr_rows})),
                       total=f"{(len({r['sirna'] for r in apr_rows}) + 1) * int(apr_rows[0]['n_control'])} wells "
                             f"({len({r['sirna'] for r in apr_rows})} targets + 1 shared control arm)")
ek = rd("data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/samples.csv", "CSB334 enzyme-knockdown lipidomics wells")
ekc = Counter(r["sirna"] for r in ek)
C["KD_CSB334"] = dict(ds="Primary hepatocyte siRNA, enzyme knockdown (Cers6, Sgms1, Scd1, Elovl1, Elovl6), CSB334; one preparation pooled from two female mice",
                      pl="LC-MS/MS lipidomics + bulk RNA-seq (primary hepatocytes)", unit="wells (technical replicates of 1 pooled preparation)",
                      n=", ".join(f"{k} {v}" for k, v in ekc.items()) + f" wells ({len(set(r['replicate_block'] for r in ek))} replicate sets)",
                      total=f"{len(ek)} wells", ex=EX_KD, conf=V, ev="data/metabolomics/enzyme_kd_csb334_exp2_20261111/raw/samples.csv; Table S19")
lt = rd("data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/samples.csv", "CSB335 lipid-treatment lipidomics wells")
ltc = Counter(r["treatment"] for r in lt)
C["LIPTREAT"] = dict(ds="Primary hepatocytes treated with lipids, CSB335 (vehicle and six lipids); one preparation pooled from two female mice",
                     pl="Bulk RNA-seq (S11B, Table S21) and LC-MS/MS lipidomics (Table S31)", unit="wells (technical replicates of 1 pooled preparation)",
                     n=", ".join(f"{k} {v}" for k, v in ltc.items()) + f" wells ({len(set(r['replicate_block'] for r in lt))} replicate sets)",
                     total=f"{len(lt)} wells", ex="None recorded.", conf=V, ev="data/metabolomics/lipid_treatment_csb335_exp3_20261113/raw/samples.csv")

# ---------------------------------------------------------------- WD cohort
wd = rd("results/current/06_western_diet_and_gene_lipid_circuitry/cf453_models/tables/metadata.csv", "CF453 Western-diet roster")
wc = Counter(r["group"] for r in wd)
complete = all(r["hepatocyte_profile"] not in ("", "NA") and r["lipid_sample"] not in ("", "NA") for r in wd)
C["WD"] = dict(ds="Chronic diet cohort CF453, SD or WD for 35 wk", pl="Whole-liver LC-MS lipidomics + liver sci-RNA-seq (PC/PP hepatocyte pseudobulks)",
               unit="mice", n=fmt(wc, ["female-sd", "female-wd", "male-sd", "male-wd"]), total=str(len(wd)),
               ex="None; every mouse has lipid and RNA profiles." if complete else "Some mice lack a lipid or RNA profile (see metadata.csv).",
               conf=V, ev="results/current/06_*/cf453_models/tables/metadata.csv")

# Eight standard-diet mice of the same cohort whose liver nuclei were also sorted into 2n and 4n (S14D).
# That mouseN of the sort is cf453-N is confirmed against the husbandry records.
sx = rd("data/cohorts/ploidy_sorted/sex_assignment.csv", "Sorted 2n/4n nuclei: sex assignment per library")
pp_ = rd("results/current/04_pericentral_and_periportal_hepatocyte_bias/zonation_nuclear_ploidy/tables/nuclear_ploidy_per_mouse.csv", "S14D per-mouse composition")
ps = Counter(sex for _, sex in {(r["mouse"], r["sex_called"]) for r in sx})
assert all(r["agrees"] == "TRUE" for r in sx) and {r["mouse"] for r in sx} == {r["mouse"] for r in pp_ if r["fraction"] != "unsorted"}
nn = {f: sum(int(r["n_nuclei"]) for r in pp_ if r["fraction"] == f and r["sorted_too"] == "TRUE") for f in ("2n", "4n")}
C["WD_PLOIDY"] = dict(ds="Chronic diet cohort CF453, standard-diet mice whose liver nuclei were also sorted by DNA content (2n and 4n)",
                      pl="sci-RNA-seq of FACS-sorted 2n and 4n nuclei (3 sequencing runs); UCell zonation score",
                      unit="mice (each with a 2n and a 4n profile)", n=f"female {ps['female']}, male {ps['male']}", total=str(sum(ps.values())),
                      ex=f"None of the sorted mice excluded; the other {len({r['mouse'] for r in pp_}) - sum(ps.values())} standard-diet mice are not in these runs. "
                         f"Hepatocyte nuclei: 2n {nn['2n']:,}, 4n {nn['4n']:,}; nuclei outside the UMI window, doublets and other cell types removed (Workflow 00g).",
                      conf=V, ev="data/cohorts/ploidy_sorted/sex_assignment.csv; results/current/04_*/zonation_nuclear_ploidy/tables/nuclear_ploidy_per_mouse.csv")

# ------------------------------------------------------- pure C57BL/6J of similar age
# CSB343: the second genetic background behind Figures S19A and S19B. Standard diet only, its own
# batch, six mice per sex. Entered the Workflow 49 intake and was used by no
# panel until Workflow 51 drew the comparison.
b6 = Counter(r["class"] for r in rd("data/metabolomics/b6_38wk_liver_csb343/b6_38wk_liver_csb343_samples.csv",
                                    "Lipidomics sample sheet, b6_38wk_liver_csb343"))
C["B6SD"] = dict(ds="Pure C57BL/6J cohort CSB343, 38 weeks old, standard diet only, whole-liver bulk lipidomics",
                 pl="Untargeted LC-MS/MS lipidomics (pos+neg)", unit="mice",
                 n=f"female {b6['F_SD']}, male {b6['M_SD']}", total=str(sum(b6.values())),
                 ex="None; every mouse of the batch is used.", conf=V,
                 ev="data/metabolomics/b6_38wk_liver_csb343/b6_38wk_liver_csb343_samples.csv; "
                    "results/current/06_*/b6_vs_f1_standard_diet/tables/cohorts.csv")

# ---------------------------------------------------------------- human and published data
hd = rd("data/external/GSE210077/human_rahman_fitted_donors.csv", "human snRNA-seq fitted donors")
led = rd("support/human_gse210077_donors.csv", "GSE210077 public donor ledger")
le = Counter(r["sex"] for r in hd if r["fitted_age_le50_min20"] == "TRUE")
gt = Counter(r["sex"] for r in hd if r["fitted_age_gt50_min20"] == "TRUE")
al = [r for r in hd if r["fitted_all_ages_min20"] == "TRUE"]
exd = [f"{r['title']} ({r['gsm']}, {r['sex']}, {r['age']}): {r['excluded_reason']}" for r in hd if r["excluded_reason"]]
C["HUMAN"] = dict(ds="Human liver snRNA-seq, Rahman et al. 2026 (GEO GSE210077)", pl="snRNA-seq (public), hepatocyte donor x zone pseudobulk",
                  unit="donors", n=f"age <=50: female {le['female']}, male {le['male']}; age >50: female {gt['female']}, male {gt['male']}",
                  total=str(len(al)),
                  ex=f"{len(led)} GEO records, {len(hd)} metadata-eligible; excluded: " + "; ".join(exd) + ". Donor-zone profiles need >=20 zoned hepatocytes.",
                  conf=V, ev="data/external/GSE210077/human_rahman_fitted_donors.csv; support/human_gse210077_donors.csv")
gh = rd("docs/provenance/gh_stat5_public_tables.csv", "GH/STAT5 public GEO tables (Workflow 25)")
C["GHPUB"] = dict(ds="Published GH/STAT5 mouse liver studies: " + ", ".join(dict.fromkeys(r["accession"] for r in gh)) +
                  " (Hao and Waxman 2021; Connerney et al. 2017; Lau-Corona et al. 2022)",
                  pl="Bulk RNA-seq (authors' processed GEO differential-expression tables)", unit="published gene-level statistics",
                  n="Stat5a/b KO study 2 pooled libraries per group (5-6 mice per sex and genotype, 2-3 livers per library); GH pulse 2 pooled libraries per condition (8 individual RNA samples pooled into 2 replicates per condition, as the GEO series record puts it); STAT5ca 4 control and 5 AAV8-STAT5ca males, one library per mouse (GSE196015 sample records)",
                  total="33 published RNA-seq libraries across the four series",
                  ex="Not applicable (published summary statistics).", conf=D,
                  ev="docs/provenance/gh_stat5_public_tables.csv; docs/workflow_plans/25_gh_stat5_public_reanalysis.md; GEO series records GSE93381 and GSE93379 (overall design)")
C["PLASMA"] = dict(ds="Published human plasma lipidome: AusDiab (Beyene et al. 2020)", pl="LC-MS plasma lipidomics (published summary statistics)",
                   unit="lipid species (matched); participants (published)", n="305 matched species; men vs women: AusDiab 5,110 men and 5,229 women; menopause contrast n = 1,920 women aged 40-60 (HRT excluded)",
                   total="10,339 participants (AusDiab), the number the Figure 1I schematic states; the match uses the 747 AusDiab species and Busselton is not used", ex="HRT users and uncertain menopausal status excluded by the source study.", conf=D, ev="data/external/beyene_2020/journal.pbio.3000870.s035.csv (S16 Table); data/external/beyene_2020/PROVENANCE.md")
C["HUMPROT"] = dict(ds="Published human liver proteome: GTEx (Fang et al. 2026)", pl="TMT LC-MS/MS (published, rank-normalised per protein)",
                    unit="donors (published)", n="men 89, women 41; women aged 50 and over 28, under 50 13", total="130 donors",
                    ex="None beyond the published matrix; a protein is tested where each group has at least 10 donors", conf=V, ev="data/external/fang_2026/liver_proteome_donors.csv")
C["PUBMOUSE"] = dict(ds="Published mouse liver lipidomes: Soares et al. 2017 (digitised Fig 5) and Surma et al. 2021 (Suppl. Data 1)", pl="Published lipidomics",
                     unit="mice (published)", n="Soares male 10, female 10 (cohort; no separate n is given for the LC-MS); Surma liver rows female 12, male 11 (both strains/protein diets)", total="Soares 20; Surma 23",
                     ex="Soares no animal exclusion stated; species below 1% of the class signal in both sexes not considered by the authors; Surma none (all 23 liver samples used)", conf=D, ev="data/external/soares_2017/PROVENANCE.md; docs/workflow_plans/19_manuscript_cohort_panels.md")
C["CHIP"] = dict(ds="Published AR and ERalpha liver ChIP-seq (Li et al. 2012; E-MTAB-805, GLITR peaks)", pl="ChIP-seq (public)", unit="ChIP-seq peak sets",
                 n="one library per receptor: AR, untreated male; ERalpha, untreated female (number of mice not deposited)", total="2 libraries",
                  ex="Other libraries of the series not used", conf=D, ev="data/external/E-MTAB-805/E-MTAB-805.sdrf.txt; Workflow 19 --cohort=binding inputs")
C["BENMOSHE"] = dict(ds="Ben-Moshe et al. 2019 FACS-sorted zonal hepatocytes (reference)", pl="Bulk RNA-seq of 8 FACS gates (public)", unit="mice (published)",
                     n="5 reference mice (gates 1-4 PC, 5-8 PP)", total="5", ex="None (all 40 samples, 5 mice x 8 gates, used)", conf=D, ev="docs/workflow_plans/19_manuscript_cohort_panels.md")

# Strain as stated in Methods; Pnpla3 as noted below.
B6J = "C57BL/6J wild type (Janvier Labs)"
STRAIN = {"FCG": "FCG on C57BL/6J background (JAX 010905)", "FCG_LIP_WT": "FCG on C57BL/6J background (JAX 010905); wild-type C57BL/6J males (Janvier Labs)",
          "GDX": "C57BL/6J wild type (Charles River)", "FISH": "C57BL/6J wild type (Charles River)", "P14": B6J,
          "B6SD": B6J, "XO": "XY* line B6J.Cg-Y(IsXPAR;Y)Ei/EiJArnoMmucd (MMRRC 043694-UCD), backcrossed to C57BL/6J (N14+)", "SORT": B6J, "XEN": B6J, "MALDI": B6J, "MSMS": B6J, "PROT": B6J,
          "KO": "Cyp2c38em1(IMPC)Bay, mixed C57BL/6N and C57BL/6J background", "FISH_KO": "Cyp2c38em1(IMPC)Bay, mixed C57BL/6N and C57BL/6J background", "KD": "C57BL/6J wild type, female (Janvier Labs)", "LIPTREAT": "C57BL/6J wild type, female (Janvier Labs)",
          "WD": "F1 Mus musculus castaneus (mother) x C57BL/6J (father)", "HUMAN": "Human", "PLASMA": "Human", "HUMPROT": "Human", "PUBMOUSE": "As published", "CHIP": "As published",
          "BENMOSHE": "As published", "GHPUB": "As published",
          # Zygosity and allele from the colony records; the April 2025 delivery records neither.
          "PNPLA3KO": "B6N.129S6-Pnpla3tm1Eek/J (JAX 020621), heterozygous knockout with controls of the same colony"}
for k, c in C.items():
    c["st"] = STRAIN.get(k) or next(v for p_, v in sorted(STRAIN.items(), key=lambda kv: -len(kv[0])) if k.startswith(p_))
def join(*keys):
    cs = [C[k] for k in keys]
    f = lambda fld, sep=" | ": sep.join(dict.fromkeys(c[fld] for c in cs))
    confs = [c["conf"] for c in cs]
    conf = next((x for x in (U, L, D, V) if x in confs), "unknown")
    return dict(ds=f("ds"), st=f("st"), pl=f("pl"), unit=f("unit"), n=f("n", " || "), total=f("total", " || "), ex=f("ex", " || "), conf=conf, ev=f("ev"))


NA = dict(ds="Schematic / method illustration", st="-", pl="-", unit="-", n="not applicable", total="not applicable", ex="not applicable", conf="not applicable", ev="")

# ---------------------------------------------------------------- panels
# The enzyme panel of Figure S7 and Table S15 is counted from the Workflow 26 source data,
# so a longer panel changes the descriptions below without an edit here.
EP = "results/current/03_gonadal_sex_biased_regulatory_circuitry/enzyme_panel/source_data/"
n_enzymes = len(rd(EP + "enzyme_sex_bias_by_group.csv", "Figure S7A: enzymes of the panel expressed in hepatocytes"))
# (figure, panel, short description, cohort keys, legend n as written, index ref)
PANELS = [
 ("1", "A", "FCG design schematic; lipidomics on all 4 genotypes", ["FCG_LIP"], "n = 43 mice", "Fig1A"),
 ("1", "B", "Lipid PCA, coloured by gonadal sex", ["FCG_LIP"], "-", "Fig1B"),
 ("1", "C", "FCG vs male-GDX lipid t-statistics (r = -0.72)", ["FCG_LIP", "GDX_LIP_M"], "-", "Fig1C"),
 ("1", "D", "Lipid class enrichment (ULM), gonadal male vs female", ["FCG_LIP"], "-", "Fig1D"),
 ("1", "E", "TG log2FC by carbon number x double bonds", ["FCG_LIP"], "-", "Fig1E"),
 ("1", "F", "PG log2FC by carbon number x double bonds", ["FCG_LIP"], "-", "Fig1F"),
 ("1", "G", "BMP log2FC by carbon number x double bonds", ["FCG_LIP"], "-", "Fig1G"),
 ("1", "H", "SM log2FC by carbon number x double bonds", ["FCG_LIP"], "-", "Fig1H"),
 ("1", "I", "Schematic: mouse liver vs human plasma lipid matching", ["FCG_LIP", "PLASMA"], "n = 305 matched species", "Fig1I"),
 ("1", "J", "Class-level mean effects, mouse vs human", ["FCG_LIP", "PLASMA"], "-", "Fig1J"),
 ("1", "K", "Sphingolipid sex bias by N-acyl chain length, mouse liver vs human plasma", ["FCG_LIP", "PLASMA"], "-", "Fig1K"),
 ("2", "A", "FCG design schematic; sci-RNA-seq on all 4 genotypes", ["FCG_RNA"], "n = 43 mice, 419,906 nuclei", "Fig2A"),
 ("2", "B", "sci-RNA-seq PC1 per cell type, by gonadal sex", ["FCG_RNA"], "43 mice", "Fig2B"),
 ("2", "C", "Xenium TMA design schematic", ["XEN"], "-", "Fig2C"),
 ("2", "D", "Xenium hepatocyte sex DE volcano (cell-level Wilcoxon)", ["XEN"], "no n stated", "Fig2D"),
 ("2", "E", "Representative Xenium images (Cyp2b9, C8a)", ["XEN"], "representative; n not stated", "Fig2E"),
 ("2", "F", "Sex bias of the eight lipid-enzyme classes in hepatocyte RNA and in the liver proteome", ["FCG_RNA", "PROT"], "324 enzymes in RNA, 219 in protein; 43 pseudobulk profiles; 12 TMT channels", "Fig2F"),
 ("2", "G", "Knockdown efficiency: target RNA level, control vs knockdown, one row per arm", ["KD_CSB334"], "4 control and 4 target wells per arm; 24 wells, four replicate sets", "Fig2G"),
 ("2", "H", "Knockdown effect by N-acyl chain length, one row per arm", ["KD_CSB334", "FCG_LIP"], "as 2G; FCG n = 43", "Fig2H"),
 ("3", "A", "MOFA variance explained + gonadal factor enrichment", ["FCG_RNA", "FCG_LIP"], "-", "Fig3A"),
 ("3", "B", "Hepatocyte gene-lipid-TF network (MOFA factor)", ["FCG_RNA", "FCG_LIP"], "-", "Fig3B"),
 ("3", "C", "Cyp subnetwork", ["FCG_RNA", "FCG_LIP"], "-", "Fig3C"),
 ("3", "D", "Design: Cyp2c38 heterozygous knockout cohort, lipidomics and proteomics", ["KO"], "8 female +/+, 8 female +/-, 7 male +/+, 9 male +/- mice", "Fig3D"),
 ("3", "E", "CYP2C38 protein (DIA proteomics)", ["KO"], "3 of 9 male hetKO not detected, drawn as open circles; 6 of 9 in the box and the test", "Fig3E"),
 ("3", "F", "Females: predicted Cyp2c38-lipid r vs hetKO lipid t", ["FCG_RNA", "FCG_LIP", "KO"], "21 gonadal female FCG; female 8 v 8", "Fig3F"),
 ("3", "G", "Males: predicted Cyp2c38-lipid r vs hetKO lipid t", ["FCG_RNA", "FCG_LIP", "KO"], "22 gonadal male FCG; male 7 v 9", "Fig3G"),
 ("3", "H", "Design: lipid treatment of primary hepatocytes", ["LIPTREAT"], "6 lipids + vehicle, 4 wells per arm", "Fig3H"),
 ("3", "I", "Abundance of each applied lipid in treated hepatocytes, fold change over vehicle", ["LIPTREAT"], "n = 4 wells per arm; single preparation pooled from 2 animals", "Fig3I"),
 ("3", "J", "Sphingolipid sex effect by N-acyl chain length, and genes changed by each applied chain", ["FCG_LIP", "LIPTREAT"], "FCG n = 43, 138 N-acyl-resolved sphingolipids; n = 4 wells per arm", "Fig3J"),
 ("3", "K", "Twelve sex-biased genes: FCG testes over ovaries, and C22:0 ceramide over vehicle", ["FCG_RNA", "LIPTREAT"], "FCG n = 43; n = 4 replicate blocks", "Fig3K"),
 ("4", "A", "Sex bias vs zonation bias, 81 genes (Xenium)", ["XEN"], "-", "Fig4A"),
 ("4", "B", "Representative Xenium images (Cyp2c38, C9)", ["XEN"], "one core per sex shown", "Fig4B"),
 ("4", "C", "Aox3 and Gls2 transcript density in Xenium images, one core per sex", ["XEN"], "one core per sex shown; Aox3 checked in all ten cores", "Fig4C"),
 ("4", "D", "MALDI-MSI and RNA FISH design schematic", ["MALDI4"], "one TMA core from each of three mice per sex (D-G)", "Fig4D"),
 ("4", "E", "MALDI lipid sex bias vs zonation bias, experiment 4", ["MALDI4"], "497 lipid ions; three mice per sex", "Fig4E"),
 ("4", "F", "Cyp2e1/Cyp2f2 FISH and MALDI images of PE 38:6, SM 40:1;O2 and CerP 40:1;O2, experiment 4, shared scales", ["MALDI4"], "one core per sex shown (female core 05, male core 02) of three mice per sex", "Fig4F"),
 ("4", "G", "MALDI images of PI 36:2 and PI 34:2, experiment 4, shared scales", ["MALDI4"], "the cores of F", "Fig4G"),
 ("4", "H", "Spatial sorting design schematic", ["SORT"], "5 female, 5 male; two fractions each", "Fig4H"),
 ("4", "I", "MALDI-MSI zonation vs sorted-hepatocyte zonation, ion by ion, mean of the sexes", ["SORT", "MALDI4"], "126 sorted-to-MALDI matched ions; 5 + 5 sorted, 3 + 3 MALDI mice", "Fig4I"),
 ("4", "J", "SM 40:1;O2 (pericentral) and PE 38:6 (periportal) level by sex, per mouse, sorted hepatocytes and MALDI-MSI", ["SORT", "MALDI4"], "sorted 5 female, 5 male; MALDI-MSI 3 female, 3 male", "Fig4J"),
 ("4", "K", "PC / PP ratio of PI 36:2 and PI 34:2 by sex, per mouse, sorted hepatocytes and MALDI-MSI", ["SORT", "MALDI4"], "sorted 5 female, 5 male; MALDI-MSI 3 female, 3 male", "Fig4K"),
 ("5", "A", "PP vs PC t in females vs males; 173 sex-polarised genes", ["FCG_ZON"], "-", "Fig5A"),
 ("5", "B", "Sex-polarised gene counts + gene-lipid correlation design", ["FCG_ZON", "FCG_LIP"], "21 female, 22 male", "Fig5B"),
 ("5", "C", "Zonal RNA associations by lipid class", ["FCG_ZON", "FCG_LIP"], "-", "Fig5C"),
 ("5", "D", "Four representative zonal gene-lipid subnetworks", ["FCG_ZON", "FCG_LIP"], "-", "Fig5D"),
 ("5", "E", "Mtmr11 knockdown RNA level", ["KD_MTMR11"], "n = 4 wells per condition; single preparation pooled from 2 animals", "Fig5E"),
 ("5", "F", "Mtmr11: male PP in vivo r vs in vitro KD lipid t", ["FCG_ZON", "FCG_LIP", "KD_MTMR11_LIP"], "22 male FCG mice; n = 4 per group", "Fig5F"),
 # The spatial-sorting design cartoon was 5I until it was folded into Figure 4F
 # (4H) and dropped from Figure 5; the chain panel that was J took the letter back.
 ("6", "A", "Western diet study design", ["WD"], "n = 7 per sex and diet", "Fig6A"),
 ("6", "B", "Composite liver pathology score by sex and diet", ["WD"], "n = 7 mice per sex and diet", "Fig6B"),
 ("6", "C", "Representative H&E sections by sex and diet", ["WD"], "representative", "Fig6C"),
 ("6", "D", "Diet x sex interaction, hepatocyte genes, averaged over the two zones", ["WD"], "n = 7 mice per sex and diet", "Fig6D"),
 ("6", "E", "Diet x sex interaction, whole-liver lipids", ["WD"], "-", "Fig6E"),
 ("6", "F", "PP vs PC t in females vs males, both diets together; 111 genes zonated in one sex", ["WD"], "n = 7 mice per sex and diet", "Fig6F"),
 ("6", "G", "Lipid classes associated with the selected genes, on each diet", ["WD"], "n = 7 mice per sex and diet", "Fig6G"),
 ("6", "H", "Representative zonal gene-lipid networks, standard diet", ["WD"], "n = 7 mice per sex and diet", "Fig6H"),
 ("6", "I", "Representative zonal gene-lipid networks, Western diet", ["WD"], "n = 7 mice per sex and diet", "Fig6I"),
 ("S1", "A", "Lipid PCA by chromosomal sex", ["FCG_LIP_CHR"], "-", "FigS1A"),
 ("S1", "B", "Lipid DA, XY vs XX", ["FCG_LIP_CHR"], "-", "FigS1B"),
 ("S1", "C", "Male and female GDX lipid t vs FCG gonadal t", ["FCG_LIP", "GDX_LIP"], "-", "FigS1C"),
 ("S1", "D", "Lipid DA, XXT vs XXO", ["FCG_LIP_XX"], "-", "FigS1D"),
 ("S1", "E", "Lipid DA, FCG XYT vs wild-type XYT", ["FCG_LIP_WT"], "-", "FigS1E"),
 ("S1", "F", "XO vs XX female lipid t vs FCG chromosomal t", ["XO", "FCG_LIP_CHR"], "n = 14 and 10", "FigS1F"),
 ("S1", "G", "Gonad x chromosome interaction model, lipids", ["FCG_LIP"], "-", "FigS1G"),
 ("S1", "H", "Gonadal lipid bias in sorted hepatocytes vs FCG", ["SORT", "FCG_LIP"], "5 male and 5 female", "FigS1H"),
 ("S1", "I", "Lipid sex effect in seven independent adult comparisons against the FCG gonadal effect", ["FCG_LIP", "B6SD", "KO", "PNPLA3KO", "GDX_LIP", "SORT", "WD"], "male, female: 6, 6; 7, 8; 5, 7; 6, 6; 5, 5; 7, 7 on each diet", "FigS1I"),
 ("S2", "A", "Comparison with published mouse liver lipidomes", ["FCG_LIP", "PUBMOUSE"], "-", "FigS2A"),
 ("S2", "B", "Chain length and double bonds by lipid class across cohorts", ["FCG_LIP", "PLASMA", "WD", "B6SD", "KO", "GDX_LIP"], "n = 8 rows in 4 mouse cohorts and AusDiab", "FigS2B"),
 ("S2", "C", "The TG and SM exceptions of Fig 1E and 1H, one number per mouse, in six cohorts", ["FCG_LIP", "WD", "B6SD", "KO", "GDX_LIP"], "FCG 22 male and 21 female; the other cohorts 6-7 male and 6-8 female", "FigS2C"),
 ("S2", "D", "Mouse liver vs human plasma lipidomes: species and class means", ["FCG_LIP", "PLASMA"], "n = 305; n = 1,920", "FigS2D"),
 ("S2", "E", "Ether against diacyl species, mouse liver and human plasma", ["FCG_LIP", "PLASMA", "WD", "B6SD", "KO", "GDX_LIP"], "n = 244 diacyl and 97 ether mouse features; 96 and 52 matched species", "FigS2E"),
 ("S2", "F", "Peroxisomal PTS2 import (Pex7, Agps, Gnpat) and the PTS1 control Pex5 across gonadectomy and hormone add-back", ["GDX_HR"], "22 vehicle mice for the sham sex and gonadectomy contrasts (rule B); 38 mice in eight groups for the four hormone arms", "FigS2F"),
 ("S3", "A", "sci-RNA-seq QC: median UMIs per sample", ["FCG_RNA"], "-", "FigS3A"),
 ("S3", "B", "sci-RNA-seq QC: median genes per sample", ["FCG_RNA"], "-", "FigS3B"),
 ("S3", "C", "sci-RNA-seq QC: median % mitochondrial per sample", ["FCG_RNA"], "-", "FigS3C"),
 ("S3", "D", "sci-RNA-seq QC: nuclei per sample", ["FCG_RNA"], "-", "FigS3D"),
 ("S3", "E", "Chromosomal sex assignment from Xist / Y-linked genes", ["FCG_RNA_CHR"], "-", "FigS3E"),
 ("S3", "F", "UMAP of nuclei from 43 FCG mice", ["FCG_RNA"], "43 FCG mice", "FigS3F"),
 ("S3", "G", "Top-5 marker dot plot per cell type", ["FCG_RNA"], "up to 10,000 nuclei per cell type", "FigS3G"),
 ("S3", "H", "Cell-type composition by gonadal sex", ["FCG_RNA"], "-", "FigS3H"),
 ("S3", "I", "Pathway enrichment (ULM) across cell types", ["FCG_RNA"], "-", "FigS3I"),
 ("S4", "A", "Gonad x chromosome interaction model, hepatocyte genes", ["FCG_RNA"], "-", "FigS4A"),
 ("S4", "B", "Overlap of sex-biased genes with AR / ERalpha binding", ["FCG_RNA", "CHIP"], "-", "FigS4B"),
 ("S4", "C", "Ghr, Esr1, Ar, Esr2, Gper1 expression by cell type", ["FCG_RNA"], "21 gonadal female, 22 gonadal male", "FigS4C"),
 ("S4", "D", "Cux2, Bcl6, Stat5a, Stat5b: gonadal bias and GDX response", ["FCG_RNA", "GDX_RNA"], "-", "FigS4D"),
 ("S4", "E", "Hepatocyte RNA sex bias vs bulk liver proteomics", ["FCG_RNA", "PROT"], "21-22 per gonadal sex; proteomics 6 per sex", "FigS4E"),
 ("S4", "F", "Chromosomal sex: cell-type PC1 ridgelines + hepatocyte XY vs XX volcano", ["FCG_RNA_CHR"], "-", "FigS4F"),
 ("S5", "A", "P14 hepatocyte sex bias vs adult gonadal effect (363 genes)", ["P14", "FCG_RNA"], "3 male, 3 female", "FigS5A"),
 ("S5", "B", "P14 CI exclusion by adult effect-size band", ["P14", "FCG_RNA"], "as S5A", "FigS5B"),
 ("S5", "C", "Hormone replacement: hepatocyte genes (902 sham sex-biased genes in the 38-mouse hormone fit, 654 in the 22-mouse vehicle fit)", ["GDX_HR"], "38 mice in eight groups, 3-6 per group; the two gonadectomy rows use all 22 vehicle-treated mice", "FigS5C"),
 ("S5", "D", "Hormone replacement: lipids (351 sham sex-biased lipids in the 38-mouse hormone fit, 314 in the 22-mouse vehicle fit)", ["GDX_HR"], "as S5C", "FigS5D"),
 ("S5", "E", "Hormone replacement and the gonadal sex-biased regulatory programme (MOFA Factor 1)", ["FCG_RNA", "FCG_LIP", "GDX_HR_PROG"], "-", "FigS5E"),
 ("S5", "F", "FCG sex-biased genes and transcription factor activities in independent adult cohorts", ["FCG_RNA", "GDX_RNA", "SORT", "WD", "PNPLA3KO", "PROT", "KO"], "as Fig S1I; TMT proteome 6 mice per sex", "FigS5F"),
 ("S5", "G", "Pnpla3 hepatocyte expression: gonadal sex, and gonadectomy against sham in males", ["FCG_RNA", "GDX_RNA_M"], "21 gonadal female, 22 gonadal male; 6 sham and 5 gonadectomized males", "FigS5G"),
 ("S5", "H", "Pnpla3 heterozygous knockout liver lipidome and the sex difference in the same run", ["PNPLA3KO"], "9 female hetKO, 7 female control, 5 male control", "FigS5H"),
 ("S5", "I", "Pnpla3 is periportal and its sex difference is concentrated there", ["FCG_ZON"], "21 gonadal female, 22 gonadal male", "FigS5I"),
 ("S6", "A", "FCG gonadal log2FC vs intact male-female log2FC in Stat5a/b KO study (451 genes)", ["FCG_RNA", "GHPUB"], "451 genes", "FigS6A"),
 ("S6", "B", "Loss of sex bias in Stat5a/b-KO liver, observed vs expected", ["FCG_RNA", "GHPUB"], "-", "FigS6B"),
 ("S6", "C", "Odds ratio for GH-pulse responsiveness by expression decile", ["FCG_RNA", "GHPUB"], "-", "FigS6C"),
 ("S6", "D", "Sex-biased genes responsive to STAT5ca", ["FCG_RNA", "GHPUB"], "-", "FigS6D"),
 ("S6", "E", "Human vs mouse hepatocyte sex bias, gonadal and chromosomal contrasts (<=50), and their Spearman correlation with each donor withheld, by age group", ["FCG_RNA", "HUMAN"], "donors: <=50 9 women/4 men; >50 22 (11/11)", "FigS6E"),
 ("S6", "F", "Direction agreement of mouse sex-biased genes in human, by age group; donor-level permutation test", ["FCG_RNA", "HUMAN"], "no donor n in legend; Methods: <=50 9 women/4 men; >50 22 (11/11)", "FigS6F"),
 ("S6", "G", "Human hepatocyte zonation assignment", ["HUMAN"], "-", "FigS6G"),
 ("S6", "H", "Zone-resolved human direction agreement by age", ["FCG_ZON", "HUMAN"], "-", "FigS6H"),
 ("S7", "A", f"Gonadal sex bias of {n_enzymes} chain-length/saturation enzymes", ["FCG_RNA"], "-", "FigS7A"),
 ("S7", "B", "Enzyme expression across liver cell types", ["FCG_RNA"], "-", "FigS7B"),
 ("S7", "C", "Lipid-metabolic enzyme enrichment among sex-biased features in hepatocyte RNA and liver protein", ["FCG_RNA", "GDX_RNA", "SORT", "WD", "PNPLA3KO", "PROT", "KO"], "5,853 genes measured in all eight datasets, 207 enzymes", "FigS7C"),
 ("S7", "D", "Sex bias by sphingolipid N-acyl chain length, FCG and an independent wild-type cohort on standard diet", ["FCG_LIP", "WD"], "-", "FigS7D"),
 ("S7", "E", "Enzyme-panel enrichment among sex-biased features: RNA, TMT proteome, Astral proteome", ["FCG_RNA", "PROT", "KO"], "43 pseudobulk profiles; 12 TMT channels; 8 female and 7 male WT of 32 KO-cohort mice", "FigS7E"),
 ("S7", "F", "Sex bias of the enzyme panel in two liver proteomes, enzyme by enzyme", ["PROT", "KO"], "209 enzymes; 12 TMT channels; 8 female and 7 male WT of 32 KO-cohort mice", "FigS7F"),
 ("S7", "G", "Lipid-enzyme sex bias by enzyme group: mouse and human liver proteomes", ["PROT", "HUMPROT"], "190 enzymes in both species; 12 TMT channels; 89 men and 41 women", "FigS7G"),
 ("S8", "A", "Decomposition of lipid sex bias by acyl chain", ["FCG_LIP"], "-", "FigS8A"),
 ("S8", "B", "Sphingolipid N-acyl chain length", ["FCG_LIP"], "-", "FigS8B"),
 ("S8", "C", "Lipidomic response to Cers6/Sgms1/Scd1/Elovl6 KD vs in vivo sex effect (458 lipids)", ["KD_CSB334", "FCG_LIP"], "n = 4 wells per siRNA, hepatocytes pooled from two female mice", "FigS8C"),
 ("S8", "D", "Knockdown effect on each stated lipid set, one row per arm", ["KD_CSB334"], "as 2G", "FigS8D"),
 ("S9", "A", "Full species-level hepatocyte gene-lipid-TF network", ["FCG_RNA", "FCG_LIP"], "-", "FigS9A"),
 ("S9", "B", "Hepatocyte identity markers after Ctrl/Cyp2d9/Cyp2c38 siRNA", ["KD_APR_RNA"], "-", "FigS9B"),
 ("S9", "C", "Cyp2d9: in vivo gene-lipid r vs in vitro KD lipid t", ["FCG_RNA", "FCG_LIP", "KD_APR_LIP"], "FCG n = 43; n = 4 per condition", "FigS9C"),
 ("S9", "D", "Cyp2c38 knockdown RNA level", ["KD_APR_RNA"], "n = 4 wells per condition; single preparation pooled from 2 animals", "FigS9D"),
 ("S9", "E", "Cyp2c38: in vivo gene-lipid r vs in vitro KD lipid t", ["FCG_RNA", "FCG_LIP", "KD_APR_LIP"], "FCG n = 43; n = 4 per condition", "FigS9E"),
 ("S10", "A", "Shared vs target-specific transcript responses to KD", ["KD_APR2504", "KD_CSB336"], "-", "FigS10A"),
 ("S10", "B", "KD efficiency and lipid outcomes, all rounds", ["KD_ALL"], "no samples were excluded", "FigS10B"),
 ("S10", "C", "Gene expression checks of the prespecified enzyme designs", ["KD_CSB336"], "-", "FigS10C"),
 ("S10", "D", "Lipid response to each COSMOS+ knockdown by lipid class, ion modes merged (803 lipids)", ["KD_CSB336_LIP"], "-", "FigS10D"),
 ("S11", "A", "Liver and body weight, hetKO omics mice (Fig 3E-G)", ["KO_PHENO"], S11A_N, "FigS11A"),
 ("S11", "B", "Gene expression response to lipid treatment", ["LIPTREAT"], "-", "FigS11B"),
 ("S11", "C", "The Cyp2c family in lipid-treated hepatocytes", ["LIPTREAT"], "seven arms, n = 4 wells per arm", "FigS11C"),
 ("S11", "D", "Hallmark enrichment of the C22:0 ceramide response", ["LIPTREAT"], "-", "FigS11D"),
 ("S11", "E", "LPS 18:0* in lipid-treated hepatocytes, vehicle vs LPS(18:0) per replicate set", ["LIPTREAT"], "-", "FigS11E"),
 ("S11", "F", "Lipids changed by the applied SM(18:0;O2/16:0)", ["LIPTREAT"], "4 wells per arm", "FigS11F"),
 ("S12", "A", "COSMOS+ directed TF-to-lipid network", ["FCG_RNA", "FCG_LIP", "KD_CSB336_LIP", "KD_CSB336"], "-", "FigS12A"),
 ("S12", "B", "Rxra knockdown: two phosphatidic acids, and the Rxra and Pld1 transcripts, across the five designs", ["KD_CSB336_LIP", "KD_CSB336"], "24 wells; four replicate sets of six arms", "FigS12B"),
 ("S12", "C", "COSMOS+ stability across cutoffs/depth", ["FCG_RNA", "FCG_LIP"], "-", "FigS12C"),
 ("S13", "A", "Published zonation markers in assigned zones", ["FCG_ZON"], "-", "FigS13A"),
 ("S13", "B", "UCell zonation score distribution, F vs M", ["FCG_ZON"], "123,726 PC, 114,577 PP, 42,317 not scorable nuclei", "FigS13B"),
 ("S13", "C", "Representative Xenium images, Cyp2f2 / Cyp2e1", ["XEN"], "representative", "FigS13C"),
 ("S13", "D", "Xenium segmentation examples", ["XEN"], "representative", "FigS13D"),
 ("S13", "E", "Representative Xenium images, C9", ["XEN"], "representative", "FigS13E"),
 ("S13", "F", "Representative Xenium images of Cyp2c38, one field per sex", ["XEN"], "representative", "FigS13F"),
 ("S13", "G", "Aox3 sex inversion of zonation across eight cohorts, with Aox1 as the negative control", ["FCG_ZON", "XEN", "SORT", "GDX_RNA", "PNPLA3KO", "BENMOSHE"], "one estimate per cohort; see each cohort's own row", "FigS13G"),
 ("S13", "H", "Whole-section FISH PC/PP tissue area: F sham, M sham, M GDX", ["FISH"], "6 female sham, 6 male sham, 5 male GDX", "FigS13H"),
 ("S14", "A", "Zone proportions under alternative classification rules", ["FCG_ZON"], "-", "FigS14A"),
 ("S14", "B", "Score-based vs two-marker assignment per gene", ["FCG_ZON"], "-", "FigS14B"),
 ("S14", "C", "Sex bias of published zonation markers, whole and by zone", ["FCG_ZON"], "-", "FigS14C"),
 ("S14", "D", "Pericentral and periportal shares of sorted 2n and 4n hepatocyte nuclei", ["WD_PLOIDY"], "n = 4 mice per sex", "FigS14D"),
 ("S14", "E", "Whole-section FISH PC/PP tissue area: male Cyp2c38 hetKO vs WT", ["FISH_KO"], "6 male wild type, 6 male hetKO", "FigS14E"),
 ("S14", "F", "Wnt/beta-catenin and HIF2a-VHL programme sex bias", ["FCG_ZON"], "-", "FigS14F"),
 ("S14", "G", "PC/PP hepatocyte nucleus proportions per mouse", ["FCG_ZON"], "21 female, 22 male", "FigS14G"),
 ("S15", "A", "Sorting check: zonal markers, Ben-Moshe comparison, metabolites", ["SORT", "BENMOSHE"], "n = 5 mice per sex", "FigS15A"),
 ("S15", "B", "Whole sections (FISH, CerP 40:1;O2, SM 40:1;O2)", ["MALDI2"], "-", "FigS15B"),
 ("S15", "C", "Whole sections (FISH, PI 36:2, PI 40:6)", ["MALDI2"], "-", "FigS15C"),
 ("S15", "D", "On-tissue iPRM-PASEF MS/MS of CerP 40:1;O2, SM 40:1;O2, PI 36:2 and PI 40:6", ["MSMS"], "two TMA cores of Experiment 4; core identity not recorded", "FigS15D"),
 ("S15", "E", "Sorted-fraction lipidomes: sex x zone of PI 36:2 and PI 40:6 and Fig 5C comparison", ["SORT", "FCG_ZON"], "n = 5 mice per sex", "FigS15E"),
 ("S15", "F", "Sorted fractions vs MALDI-MSI: sex x zone interaction lipid by lipid (126 matched ions)", ["SORT", "MALDI4"], "n = 5 mice per sex (sorted); three mice per sex (MALDI)", "FigS15F"),
 ("S15", "G", "Sorted-fraction lipid species with opposite zonation in the two sexes (all 774 species)", ["SORT"], "774 species, n = 5 mice per sex; 41 opposite-sign species with nominal p < 0.05 in one sex, none surviving BH", "FigS15G"),
 ("S15", "H", "Pericentral level of Elovl3 and Cers6 and PC / PP ratio of Mtmr11 and Fads2 by gonadal sex, per mouse", ["FCG_ZON"], "21 gonadal female, 22 gonadal male", "FigS15H"),
 ("S16", "A", "Experiment 4 cores zoned without Cyp2f2: taurocholate, FISH zones and lipid-only Leiden zones", ["MALDI4"], "three mice per sex", "FigS16A"),
 ("S16", "B", "Ion zonation and sex effects with FISH versus lipid-only Leiden zones", ["MALDI4"], "497 lipid ions; three mice per sex", "FigS16B"),
 ("S16", "C", "Agreement between MALDI experiments 2 and 4 (283 matched ions)", ["MALDI24"], "283 ions; three mice per sex vs one section per sex", "FigS16C"),
 ("S16", "D", "Per-mouse zonation of CerP 40:1;O2, SM 40:1;O2, PI 36:2 and PI 40:6", ["MALDI4"], "three mice per sex", "FigS16D"),
 ("S17", "A", "FCG zonation and sex x zone interaction in independent adult cohorts, genes and lipids", ["FCG_ZON", "GDX_RNA", "SORT", "WD", "PNPLA3KO", "MALDI4"], "126 matched ions", "FigS17A"),
 ("S17", "B", "Entropy-optimised interaction threshold", ["FCG_ZON"], "-", "FigS17B"),
 ("S17", "C", "FCG sex x zone interaction vs zonation after GDX and GDX + T", ["FCG_ZON", "GDX_HR_ZON"], "-", "FigS17C"),
 ("S17", "D", "Zonation markers after Mtmr11 siRNA", ["KD_MTMR11"], "-", "FigS17D"),
 ("S17", "E", "Cell death and stress programmes, every in vitro arm and culture vs fresh hepatocytes", ["KD_ALL", "LIPTREAT", "SORT"], "33 arms, 4 wells per arm (2 in the March rounds); fresh reference 5 female mice, 10 libraries", "FigS17E"),
 ("S17", "F", f"Zonation of the {n_enzymes} chain-length/saturation enzymes in each gonadal sex", ["FCG_ZON", "FCG_RNA"], "-", "FigS17F"),
 ("S17", "G", "Cers6 by gonadal sex inside each hepatocyte zone", ["FCG_ZON"], "21 gonadal female, 22 gonadal male", "FigS17G"),
 ("S17", "H", "Sphingolipid abundance by N-acyl chain length in each gonadal sex and zone of sorted hepatocytes", ["SORT"], "n = 5 mice per sex", "FigS17H"),
 ("S17", "I", "Zonation of 20,123 genes in gonadal females against males; the four genes with opposite zonation", ["FCG_ZON"], "21 gonadal female, 22 gonadal male", "FigS17I"),
 ("S18", "A", "WD cohort QC: liver-to-body weight, sci-RNA-seq and lipid metrics", ["WD"], "one liver weight missing (n = 6 female WD)", "FigS18A"),
 ("S18", "B", "Liver weight by sex and diet", ["WD"], "n = 7 mice per sex and diet; n = 6 for female WD", "FigS18B"),
 ("S18", "C", "Representative whole livers and Sirius Red staining by sex and diet", ["WD"], "representative", "FigS18C"),
 ("S18", "D", "CF453 atlas after filtering: unintegrated UMAP of all nuclei by cell type", ["WD"], "345,861 nuclei from 28 mice", "FigS18D"),
 ("S18", "E", "Lineage-marker detection in the nine retained clusters", ["WD"], "15 markers; 9 clusters at resolution 0.03", "FigS18E"),
 ("S19", "A", "Standard-diet sex effect of each CF453 sex-biased lipid, CF453 against pure C57BL/6J",
  ["WD", "B6SD"], "n = 7 mice per sex (CF453 SD), 6 per sex (B6)", "FigS19A"),
 ("S19", "B", "The same by lipid class, 18 classes with at least five shared species",
  ["WD", "B6SD"], "n = 7 mice per sex (CF453 SD), 6 per sex (B6)", "FigS19B"),
 ("S19", "C", "Baseline FCG sex bias of WD-remodelled lipids", ["WD", "FCG_LIP"], "-", "FigS19C"),
 ("S19", "D", "Diet x sex lipid effects adjusted for body weight", ["WD"], "n = 7 mice per sex and diet", "FigS19D"),
 ("S19", "E", "Sex difference of each lipid class on each diet", ["WD"], "n = 7 mice per sex and diet", "FigS19E"),
 ("S19", "F", "Agreement of gene-lipid associations between diets, by sex and zone", ["WD"], "n = 7 mice per sex and diet", "FigS19F"),
 ("S19", "G", "Agreement of gene-lipid associations with the FCG cohort", ["WD", "FCG_RNA", "FCG_ZON", "FCG_LIP"], "n = 7 mice per sex and diet", "FigS19G"),
 ("S19", "H", "PP vs PC t in females vs males on the standard diet, with the genes of Figure 6F", ["WD"], "n = 7 mice per sex and diet", "FigS19H"),
 ("S19", "I", "PP vs PC t in females vs males on the Western diet, with the genes of Figure 6F", ["WD"], "n = 7 mice per sex and diet", "FigS19I"),
 ("S19", "J", "Number of genes zonated in one sex, both diets together", ["WD"], "n = 7 mice per sex and diet", "FigS19J"),
 ("S19", "K", "Cyp network of Figure 3C in the FCG mice", ["FCG_RNA", "FCG_LIP"], "-", "FigS19K"),
 ("S19", "L", "Cyp network in the diet cohort, standard diet", ["WD", "FCG_RNA", "FCG_LIP"], "n = 7 mice per sex and diet", "FigS19L"),
 ("S19", "M", "Cyp network in the diet cohort, Western diet", ["WD", "FCG_RNA", "FCG_LIP"], "n = 7 mice per sex and diet", "FigS19M"),
 ("S19", "N", "Zonal networks of Figure 5D in the FCG mice", ["FCG_ZON", "FCG_LIP"], "-", "FigS19N"),
 ("S19", "O", "Zonal networks in the diet cohort, standard diet", ["WD", "FCG_ZON", "FCG_LIP"], "n = 7 mice per sex and diet", "FigS19O"),
 ("S19", "P", "Zonal networks in the diet cohort, Western diet", ["WD", "FCG_ZON", "FCG_LIP"], "n = 7 mice per sex and diet", "FigS19P"),
 ("S20", "A", "Body weight by sex and diet", ["WD"], "n = 7 mice per sex and diet", "FigS20A"),
 ("S20", "B", "Gonadal sex differences in genes and lipids on each diet", ["WD", "FCG_RNA", "FCG_LIP"], "n = 7 mice per sex and diet", "FigS20B"),
 ("S20", "C", "Stability of sex-polarised zonation across diets", ["WD"], "-", "FigS20C"),
 ("S20", "D", "Sex bias by sphingolipid N-acyl chain length on each diet", ["WD"], "n = 7 mice per sex and diet", "FigS20D"),
 ("S20", "E", "Cers6 expression by sex and diet", ["WD"], "n = 7 mice per sex and diet", "FigS20E"),
 ("S20", "F", "Scd1 expression by sex and diet", ["WD"], "n = 7 mice per sex and diet", "FigS20F"),
 ("S20", "G", "Glycerolipids with and without a 16:1 or 18:1 chain by sex and diet", ["WD"], "n = 7 mice per sex and diet", "FigS20G"),
 ("S21", "A", "Plasma steroids by arm, six analytes", ["GDX_STER"], "n = 38 mice with a pump retained", "FigS21A"),
 ("S21", "B", "Change in plasma testosterone and estradiol with gonadectomy and with each pump", ["GDX_STER"], "n = 38 with a pump retained; 22 vehicle mice for GDX versus sham", "FigS21B"),
 ("S21", "C", "Hepatocyte and lipid responses to gonadectomy against the hormone each surgery removed", ["GDX_STER", "GDX_RNA", "GDX_LIP"], "n = 22 vehicle mice", "FigS21C"),
]

vehicle = Counter(r["group"] for r in hr if r["group"].endswith("_v"))
assert sum(vehicle.values()) == 22, vehicle  # the sham-versus-GDX fit of 24 December 2026 (Tables S10a-b, n_mice)
VEHICLE_22 = "; GDX-versus-sham rows: all 22 vehicle mice, " + fmt(vehicle, ["f_s_v", "f_g_v", "m_s_v", "m_g_v"])
SPECIAL = {  # per-panel overrides on top of the cohort join
 ("S18", "A"): dict(ex_add=" Liver weight missing for 1 female WD mouse (verified in data/cohorts/cf453/Mouse_phenotypes.csv)."),
 ("S18", "B"): dict(ex_add=" Liver weight missing for 1 female WD mouse (verified in data/cohorts/cf453/Mouse_phenotypes.csv)."),
 ("S5", "C"): dict(n_add=VEHICLE_22), ("S5", "D"): dict(n_add=VEHICLE_22),
}
# ("5", "I") was here while 5I was the spatial-sorting design cartoon; it left Figure 5 for Figure 4F
# and Figure 5I was then the N-acyl chain panel (S17H), which is not a schematic.
SCHEM = {("1", "A"), ("1", "I"), ("2", "A"), ("2", "C"), ("3", "D"), ("3", "H"), ("4", "D"), ("4", "H"), ("6", "A")}

idx = json.load(open(track("docs/manuscript_index.json", "panel -> workflow/asset map")))
SRC = {}
for e in idx["entries"]:
    for ref in e["refs"]:
        wf = ", ".join(e.get("workflows", [])) or e.get("producer") or "none listed"
        assets = "; ".join(x for x in e.get("assets", [])[:4] if x) or "no asset listed"
        SRC[ref] = f"Workflow {wf} | {assets} | state={e['state']}"
want = {f"Fig{f}{l}" for f, ls in idx["figures"].items() for l in ls}
have = {r[5] for r in PANELS}
assert want == have, f"Panel list out of step with docs/manuscript_index.json: missing {sorted(want - have)}, extra {sorted(have - want)}"

HEAD = ["Figure", "Panel", "What is shown", "Dataset/cohort", "Strain", "Platform/assay", "Unit of n", "n per group", "Total n",
        "Exclusions", "Source (repository workflow + file)", "Confidence", "Legend n (as written)", "Count evidence"]
rows = []
for fig, pan, what, keys, leg, ref in PANELS:
    j = join(*keys) if keys else dict(NA)
    for k, v in SPECIAL.get((fig, pan), {}).items():
        if k == "ex_add":
            j["ex"] += v
        elif k == "n_add":
            j["n"] += v
        else:
            j[k] = v
    if (fig, pan) in SCHEM:
        what += " [schematic; n refers to the cohort depicted]"
    src = SRC.get(ref, "no manuscript_index entry")
    rows.append([f"Figure {fig}", pan, what, j["ds"], j["st"], j["pl"], j["unit"], j["n"], j["total"], j["ex"], src, j["conf"], leg, j["ev"]])

# ---------------------------------------------------------------- tables
TABLES = [
 ("S1", "FCG lipidomics, gonadal sex", ["FCG_LIP"]), ("S2", "Gonadectomy lipidomics", ["GDX_LIP", "GDX_HR"]),
 ("S3", "Gonadal sex-biased lipids vs published mouse, human plasma, sorted hepatocytes", ["FCG_LIP", "PUBMOUSE", "PLASMA", "SORT"]),
 ("S4", "Gonad x chromosome model, lipids and hepatocyte genes", ["FCG_LIP", "FCG_RNA"]), ("S5", "XO vs XX lipidomics", ["XO"]),
 ("S6", "FCG sci-RNA-seq", ["FCG_RNA"]), ("S7", "AR / ERalpha binding overlap", ["FCG_RNA", "CHIP"]),
 ("S8", "Hormone receptor expression by cell type", ["FCG_RNA"]), ("S9", "P14 hepatocyte sex bias", ["P14"]),
 ("S10", "Hormone replacement after GDX", ["GDX_HR"]), ("S11", "Gonadectomy sci-RNA-seq", ["GDX_RNA"]),
 ("S12", "Proteomics", ["PROT", "KO"]), ("S13", "Xenium sex DE by cell type", ["XEN"]), ("S14", "Human snRNA-seq cross-species", ["HUMAN", "FCG_RNA"]),
 ("S15", "Chain-length/saturation enzyme panel", ["FCG_RNA", "GDX_RNA_M", "KD_CSB334"]), ("S16", "Hepatocyte gene-lipid-TF network", ["FCG_RNA", "FCG_LIP"]),
 ("S17", "COSMOS+ stability", ["FCG_RNA", "FCG_LIP"]), ("S18", "Hepatocyte network validation scores", ["KD_ALL"]),
 ("S19", "KD efficiency and lipid outcomes, all siRNA rounds", ["KD_ALL"]), ("S20", "Shared/target-specific KD responses", ["KD_CSB334", "KD_CSB336", "KD_APR2504"]),
 ("S21", "Lipid treatment gene expression response", ["LIPTREAT"]), ("S22", "Robustness of zonal assignment", ["FCG_ZON"]),
 ("S23", "Score-based vs two-marker assignments", ["FCG_ZON"]), ("S24", "Zonation FCG sci-RNA-seq", ["FCG_ZON"]),
 ("S25", "Zonation Xenium", ["XEN"]), ("S26", "Zonation MALDI-MSI", ["MALDI4", "MALDI2"]), ("S27", "Sex-polarised zonation genes", ["FCG_ZON"]),
 ("S28", "Zonation gene-lipid-TF network", ["FCG_ZON", "FCG_LIP"]), ("S29", "Zonation network validation scores", ["FCG_ZON", "KD_MTMR11_LIP"]),
 ("S31", "Lipidomic response of primary hepatocytes to lipid treatment", ["LIPTREAT"]),
 ("S32", "Gonadal hepatocyte effects against public GH/STAT5 perturbations", ["FCG_RNA", "GHPUB"]),
 ("S33", "Western diet x sex and x zone interactions, per hepatocyte gene", ["WD"]),
]
for t, what, keys in TABLES:
    j = join(*keys)
    rows.append([f"Table {t}", "-", what, j["ds"], j["st"], j["pl"], j["unit"], j["n"], j["total"], j["ex"],
                 SRC.get(f"Table{t}", "no manuscript_index entry"), j["conf"], "-", j["ev"]])
rows.insert(len(PANELS) + 29, ["Table S30", "-", "This table", "-", "-", "-", "-", "-", "-", "-", "scripts/workflows/30_table_s30.py (Workflow 30)", "not applicable", "-", ""])
assert len(TABLES) + 1 == idx["table_count"], "Table list out of step with manuscript_index table_count"

# ---------------------------------------------------------------- discrepancies
DISC = []
def disc(panel, quote, data_value, issue, sev):
    DISC.append([panel, quote, data_value, issue, sev])
if veh_nopump:
    disc("Fig 1C, S1C, S4D, Tables S2/S11 (GDX vehicle arms)", "leaving 38 mice (Table S10)",
         "Vehicle-only analyses use 22 mice",
         "Matches the stated rule: hormone-supplementation comparisons exclude every mouse without a pump (38 mice); sham versus gonadectomy among vehicle-treated mice uses all 22, since no hormone was intended for them. Methods state both.", "info")
disc("Fig S13H", "6 female sham, 6 male sham and 5 male GDX mice", C["FISH"]["n"],
     "n matches. Legend does not mention the no-pump mice or the pump-only sensitivity test.", "low")
disc("Fig 2D, 2E, 4A-C, S13C, S13D, S13E, Tables S13/S25", "cell-level two-sided Wilcoxon rank-sum test", C["XEN"]["n"],
     "Legends give no sample n. Unit = TMA cores, one core per mouse, 10 mice; tests treat cells as replicates.", "medium")
disc("Fig 2G, 2H, 3I-K, 5E-F, S8C-D, S9B, S9D-E, S17D", "single hepatocyte preparation pooled from two animals", "4 wells per arm",
     "n = 4 are technical wells from one preparation; the biological n is 1 preparation (pooled from 2 mice). Stated in the legends of Fig S9D, 3I, 5E and S8C; the legends of S9B and S17D give no n.", "low")
disc("Fig S10B / Table S19", "no samples were excluded", C["KD_ALL"]["n"],
     "Consistent (no exclusions). n differs between rounds; the panel prints it for every target, the legend does not.", "low")
disc("Fig S6E-G, Table S14", "donors aged 50 years or younger (9 female, 4 male donors) or older than 50 years (22 donors", C["HUMAN"]["n"],
     "Matches Methods. Figure legends state no donor n.", "low")
disc("Methods: FCG roster", "10 XX-Ovaries, 11 XX-Testes, 11 XY-Ovaries and 11 XY-Testes", C["FCG_LIP"]["n"], "Matches data.", "info")
disc("Fig S5C-D / Table S10", "leaving 38 mice (Table S10)", C["GDX_HR"]["n"], "Total matches; per-arm n not given in the legend.", "low")
disc("Fig S18A", "One liver weight is missing (n = 6 female Western diet)", C["WD"]["n"], "Matches data/cohorts/cf453/Mouse_phenotypes.csv.", "info")
disc("Fig 1I-K, S2D", "n = 1,920", "men vs women: AusDiab 5,110 men and 5,229 women (10,339); menopause contrast: 1,920 women",
     "Legends state only the menopause n. The AusDiab n of the men-versus-women contrast is in Results, not in the legends.", "low")
disc("Fig S11A vs 3E", "females, 8 wild-type and 8 hetKO; males, 7 wild-type and 9 hetKO", C["KO_PHENO"]["n"],
     "Matches data. The organ table's label and genotype errors are settled by the CSB327 sample sheet: row 4 is label 20; labels 23, 24 and 27 have the key's genotype.", "info")

# ---------------------------------------------------------------- cohorts, datasets and panels (part a)
# One row per dataset, grouped by the cohort it came from. A cohort is one group of animals; in
# vitro it is the hepatocyte preparation of one experiment, and for published data it is one
# study. A dataset is one assay run on a cohort: a cohort may carry several datasets, a dataset
# has exactly one cohort. COHORT, DATASET, KEY_DS and PICK are curated; the checks beside them
# fail when a comparison key, a lipidomics experiment, an animal or a panel is left without a place.
def samples(experiment):
    return rd(f"data/metabolomics/{experiment}/{experiment}_samples.csv", f"Lipidomics sample sheet, {experiment}")


def ids(prefix, names):
    """Animal ids as prefix_N, whatever separator, case and zero padding the sample name uses."""
    pattern = re.compile(rf"(?i){prefix}[-_ ]?(\d+)")
    return {f"{prefix}_{int(pattern.match(n).group(1))}" for n in names}


def fractions(names):
    """(mouse, zone) of sorted-hepatocyte sample names such as 12_M6_PC or M6_PC."""
    return {re.search(r"(M\d+)_(PC|PP)$", n).groups() for n in names}


def arms(counter, expected, wells):
    assert set(counter) == set(expected.split()) and set(counter.values()) == {wells}, counter
    return f"{wells} wells per arm"


# Every lipidomics experiment of the Workflow 49 intake is one dataset here, or is named as unused.
LIPIDOMICS = {"fcg_lip": "fcg_liver_csb126", "csb177_lip": "gdx_hormone_csb177", "xo_lip": "xx_vs_xo_20260619",
              "tfn29_lip": "sorted_hepatocytes_exp1_20261106", "pnpla3_lip": "pnpla3ko_liver_20250424",
              "csb327_lip": "cyp2c38ko_liver_20260609", "cf453_lip": "cf453_liver_diet_20260617",
              "m19_lip": "transfections_hepatocytes_20250319", "m25_lip": "transfections_hepatocytes_20250325",
              "apr_lip": "transfections_hepatocytes_20250423", "k334_lip": "enzyme_kd_csb334_exp2_20261111",
              "t335_lip": "lipid_treatment_csb335_exp3_20261113", "k336_lip": "enzyme_kd_csb336_exp4_20261119",
              "csb343_lip": "b6_38wk_liver_csb343"}
NO_PANEL = set()  # every lipidomics experiment of the intake now carries a dataset
registry = {r["experiment"] for r in rd("data/metabolomics/manifest.csv", "Lipidomics experiment registry (Workflow 49)")}
assert registry == set(LIPIDOMICS.values()) | NO_PANEL and len(set(LIPIDOMICS.values())) == len(LIPIDOMICS), \
    f"Lipidomics experiments without a dataset in part (a): {sorted(registry - set(LIPIDOMICS.values()) - NO_PANEL)}"
LS = {d: samples(e) for d, e in LIPIDOMICS.items()}

# Animals of each cohort, from its roster, and of each dataset, from that dataset's own sample sheet.
sci_fcg = ids("sx42", (r["sequencing_name"] for r in rd("data/cohorts/fcg/sci_metadata.csv", "FCG sci-RNA-seq library roster")))
sci_gdx = ids("csb177", (r["sequencing_name"] for r in rd("data/cohorts/gdx/sci_metadata.csv", "csb177 sci-RNA-seq library roster")))
veh_rna = ids("csb177", (r["sample_name"] for r in grna))
pump_rna = ids("csb177", (r["sample_name"] for r in rd("data/RNA/cell_type_counts/gdx_hormone_cell_types/profiles.csv", "Hormone-replacement pseudobulk profiles")))
pheno = rd("data/cohorts/cf453/Mouse_phenotypes.csv", "CF453 body weight, liver weight and histopathology scores")
no_liver = [r["Group"] for r in pheno if r["Liver absolute weight (g)"] in ("", "NA")]
with open(track("data/RNA/sorted_hepatocytes/tfn29/salmon.merged.gene_counts_length_scaled.tsv", "TFN29 sorted-hepatocyte RNA-seq libraries (header)")) as fh:
    tfn_rna = fh.readline().rstrip("\r\n").split("\t")[2:]
with open(track("data/metabolomics/sorted_hepatocytes_metab_exp1_20261103/raw/neg/Normalized_TIC/Normalized-TIC_curated_TIC.txt",
                "TFN29 sorted-hepatocyte metabolomics sample columns (header)"), encoding="utf-8", errors="replace") as fh:
    tfn_met = [f for f in next(l for l in fh if l.startswith("Alignment ID")).rstrip("\r\n").split("\t") if re.fullmatch(r"\d+_M\d+_P[CP]", f)]
tfn_lip = [r["sample_id"] for r in LS["tfn29_lip"]]
kl = {k["sample_id"]: k["mouse_id"].replace("Cyp", "csb327") for k in key}
assert {r["sample_id"] for r in LS["csb327_lip"]} == set(kl), "Cyp2c38 hetKO lipidomics samples differ from the CSB327 key"
ROSTER = {"csb343": ids("CSB343", (r["sample_id"] for r in LS["csb343_lip"])), "fcg": set(grp), "csb177": ids("csb177", (r["sequencing_name"] for r in hr)), "csb327": ids("csb327", (k["mouse_id"].replace("Cyp", "csb327") for k in key)),
          "cf453": ids("cf453", (r["mouse_id"] for r in wd)), "tfn29": {f"tfn29_{m}" for m, _ in fractions(tfn_lip)}}
MEMBERS = {
 "fcg_lip": ids("sx42", (r["sample_id"] for r in LS["fcg_lip"])), "fcg_rna": sci_fcg | rna_s,
 "csb177_lip": ids("csb177", (r["sample_id"] for r in LS["csb177_lip"])), "csb177_rna": sci_gdx | veh_rna | pump_rna,
 "csb177_fish": ids("csb177", (r["sample"] for r in seg)),
 "csb177_steroids": ids("csb177", ster_assayed),
 "csb327_lip": ids("csb327", (kl[r["sample_id"]] for r in LS["csb327_lip"])), "csb327_prot": ids("csb327", (r["mouse_id"].replace("Cyp", "csb327") for r in pm)),
 "csb327_fish": ids("csb327", (r["sample"] for r in kseg)), "csb327_pheno": ids("csb327", (kbl[l]["mouse_id"].replace("Cyp", "csb327") for l in b1_labels)),
 "csb343_lip": ids("CSB343", (r["sample_id"] for r in LS["csb343_lip"])),
 "cf453_lip": ids("cf453", (r["sample_id"] for r in LS["cf453_lip"])),
 "cf453_rna": ids("cf453", (r["mouse_id"] for r in wd if r["hepatocyte_profile"] not in ("", "NA"))),
 "cf453_ploidy": ids("cf453", (r["mouse"].replace("mouse", "cf453-") for r in sx)), "cf453_pheno": ids("cf453", (r["Cf, library index"] for r in pheno)),
 "tfn29_lip": {f"tfn29_{m}" for m, _ in fractions(tfn_lip)}, "tfn29_met": {f"tfn29_{m}" for m, _ in fractions(tfn_met)},
 "tfn29_rna": {f"tfn29_{m}" for m, _ in fractions(tfn_rna)},
}
assert sum(len(v) for v in ROSTER.values()) == len(set().union(*ROSTER.values())), "An animal id is on two cohort rosters"
assert MEMBERS["fcg_lip"] == sci_fcg == ROSTER["fcg"] and rna_s == ROSTER["fcg"] - set(fcg["wt"]), "FCG datasets and roster disagree"
assert MEMBERS["csb177_lip"] == sci_gdx == ROSTER["csb177"] and len(veh_rna) == sum(vehicle.values()) \
    and pump_rna == ids("csb177", (r["sequencing_name"] for r in used)), "csb177 datasets and roster disagree"
assert MEMBERS["csb327_lip"] == MEMBERS["csb327_prot"] == MEMBERS["csb327_pheno"] == ROSTER["csb327"], "csb327 datasets and key disagree"
assert MEMBERS["cf453_lip"] == MEMBERS["cf453_rna"] == MEMBERS["cf453_pheno"] == ROSTER["cf453"], "CF453 datasets and roster disagree"
assert {r["diet"] for r in wd if ids("cf453", [r["mouse_id"]]) <= MEMBERS["cf453_ploidy"]} == {"SD"}, "A sorted-nuclei mouse is not on standard diet"
assert fractions(tfn_lip) == fractions(tfn_met) == fractions(tfn_rna) and len(fractions(tfn_lip)) == 2 * (int(nf) + int(nm)), "TFN29 fractions differ between assays"
assert Counter(r["class"] for r in LS["xo_lip"]) == xo and {r["sample_id"] for r in LS["pnpla3_lip"]} == {r["sample_id"] for r in pk}
assert len(no_liver) == 1 and no_liver[0] == "Female-WD", no_liver

# In vitro: arms and libraries of each experiment, from its RNA-seq sample sheet and its lipidomics sample sheet.
PH = "data/RNA/primary_hepatocytes/"
rna_arm = {rnd: Counter(r.get("target") or r["group"] for r in rd(f"{PH}{rnd}transfections/metadata.csv", f"siRNA round {rnd}: RNA-seq sample sheet"))
           for rnd in ("20250319", "20250325", "20250423")}
rna_lib = {rnd: sum(c.values()) for rnd, c in rna_arm.items()}
for sheet in ("coldata_JC_20261024.csv", "coldata_JC_20261113.csv"):
    rna_lib.update(Counter(r["submission_batch"] for r in rd(f"{PH}salmon/{sheet}", "CSB334, CSB335 and CSB336: RNA-seq run sample sheets")))
assert {r["applied_compound"] for r in lt} == {"vehicle only", "Cer(d18:1/16:0)", "Cer(d18:1/18:0)", "Cer(d18:1/22:0)", "Cer(d18:1/24:1(15Z))", "SM(d18:0/16:0)", "LPS(18:0)"}
assert Counter(r["class"] for r in LS["m19_lip"])["21neg2 (control)"] == 1 and len(LS["m19_lip"]) == rna_lib["20250319"] - 1

MOUSE, PREP, PUB = "This study: mouse cohort", "This study: primary hepatocyte preparation", "Published study"
FCGN = {"XXO": "XX-Ovaries", "XXT": "XX-Testes", "XYO": "XY-Ovaries", "XYT": "XY-Testes"}
ARM = {"s_v": "sham", "g_v": "GDX", "g_e": "GDX + estradiol", "g_t": "GDX + testosterone"}
arm_n = Counter(r["group"] for r in hr)
assert len(set(wc.values())) == 1, wc
HEP, HEP_N = C["KD_APR_RNA"]["st"], "2 female mice, 9-13 weeks old, pooled into one preparation"
WELLS4 = arms(rna_arm["20250423"], "neg2 cyp2b9 cyp2c38 cyp2d9 sult3a1 mtmr11", 4)
# id -> (origin, cohort, strain or source, design and groups, animals or donors)
COHORT = {
 "fcg": (MOUSE, "Four Core Genotypes (FCG) cohort (csb126; sequencing names sx42)", C["FCG_LIP_WT"]["st"],
         "12 weeks old; " + ", ".join(f"{FCGN[g]} {fcg['cg'][g]}" for g in G4) + f"; {len(fcg['wt'])} wild-type XY males profiled in the same batch",
         f"{len(grp)} ({fcg['total']} FCG, {len(fcg['wt'])} wild type)"),
 "csb177": (MOUSE, "Gonadectomy and hormone replacement cohort (csb177)", C["GDX_HR"]["st"],
            "Sham surgery or gonadectomy (GDX), then vehicle, estradiol or testosterone; "
            + "; ".join(f"{sex} " + ", ".join(f"{lab} {arm_n[s + '_' + arm]}" for arm, lab in ARM.items()) for s, sex in (("f", "female"), ("m", "male"))),
            f"{len(hr)} ({len(used)} with an osmotic pump)"),
 "csb303": (MOUSE, "Pre-pubertal cohort, postnatal day 14 (csb303)", C["P14"]["st"], f"female {pc['female']}, male {pc['male']}", str(len(p14))),
 "xo": (MOUSE, "XO and XX female cohort (sample names YS-L)", C["XO"]["st"], f"Females with ovaries: XO {xo['XO']}, XX {xo['XX']}", str(sum(xo.values()))),
 "csb199": (MOUSE, "Wild-type tissue microarray for Xenium (notebook entry CSB199)", C["XEN"]["st"],
            f"12 weeks old; female {xs['female']}, male {xs['male']}; one 3 mm biopsy per mouse on one slide", str(len(xc))),
 "p3225": (MOUSE, "Wild-type livers for bulk proteomics (facility project P3225)", C["PROT"]["st"],
           f"12 weeks old; female {pcn['female']}, male {pcn['male']}", str(len(pr))),
 "maldi4": (MOUSE, "Wild-type tissue microarray for MALDI imaging (Experiment 4)", C["MALDI4"]["st"],
            f"female {cs['female']}, male {cs['male']}; one core per mouse", str(len(cores))),
 "maldi2": (MOUSE, "Wild-type whole liver sections for MALDI imaging (Experiment 2)", C["MALDI2"]["st"],
            f"female {ss['female']}, male {ss['male']}; one section per mouse", str(len(secs))),
 "tfn29": (MOUSE, "Wild-type mice for magnetically sorted hepatocytes (TFN29)", C["SORT"]["st"],
           f"female {nf}, male {nm}; a pericentral-enriched and a periportal-enriched fraction per mouse", str(int(nf) + int(nm))),
 "pnpla3": (MOUSE, "Pnpla3 heterozygous knockout cohort (notebook animal lists CSB245 and CSB256)", C["PNPLA3KO"]["st"],
            f"10-11 weeks old; female hetKO {pkc['Female-KO']}, female control {pkc['Female-Ctrl']}, male control {pkc['Male-Ctrl']}", str(len(pk))),
 "csb327": (MOUSE, "Cyp2c38 heterozygous knockout cohort (csb327)", C["KO"]["st"],
            "Heterozygous knockout (hetKO) and wild-type (WT) littermates; " + S11A_N, str(len(key))),
 "csb343": (MOUSE, "Pure C57BL/6J cohort at 38 weeks (CSB343)", C["B6SD"]["st"],
            f"38 weeks old, standard diet only; female {b6['F_SD']}, male {b6['M_SD']}", str(sum(b6.values()))),
 "cf453": (MOUSE, "Chronic diet cohort (CF453)", C["WD"]["st"],
           f"Standard or Western diet for about 35 weeks, from about 7 to about 42-43 weeks of age; {wc['female-sd']} mice per sex and diet", str(len(wd))),
 "m19": (PREP, "Primary hepatocyte preparation, siRNA round 2025-03-19", HEP, "siRNA against Cyp2b9, Cyp2b13, Cyp2c38 and Cyp2d9; Neg2 and luciferase controls; "
         + arms(rna_arm["20250319"], "neg2 luc cyp2b9 cyp2b13 cyp2c38 cyp2d9", 2), HEP_N),
 "m25": (PREP, "Primary hepatocyte preparation, siRNA round 2025-03-25", HEP, "siRNA against Sult3a1, Abcb1a, Cyp2a4, Mtmr11, Mindy3, Esco2 and Kitl; Neg2 control; "
         + arms(rna_arm["20250325"], "neg2 sult3a1 abcb1a cyp2a4 mtmr11 mindy3 esco2 kitl", 2), HEP_N),
 "apr": (PREP, "Primary hepatocyte preparation, siRNA round 2025-04-23", HEP, "siRNA against Cyp2b9, Cyp2c38, Cyp2d9, Sult3a1 and Mtmr11; Neg2 control; " + WELLS4, HEP_N),
 "csb334": (PREP, "Primary hepatocyte preparation, enzyme knockdown CSB334", HEP,
            "siRNA against Cers6, Sgms1, Scd1, Elovl6 and Elovl1; Neg2 control; "
            + arms(ekc, "Neg2 Cers6 Elovl1 Elovl6 Scd1 Sgms1", 4), HEP_N),
 "csb335": (PREP, "Primary hepatocyte preparation, lipid treatment CSB335", HEP,
            "Vehicle, Cer(d18:1/16:0), Cer(d18:1/18:0), Cer(d18:1/22:0), Cer(d18:1/24:1), SM(d18:0/16:0) or LPS(18:0); "
            + arms(ltc, "VO C16-Cer C18-Cer C22-Cer C24-Cer SM LPS", 4), HEP_N),
 "csb336": (PREP, "Primary hepatocyte preparation, knockdown CSB336", HEP, "siRNA against Pld1, Pld1 + Pld2, Rxra, Cebpb and Pla2g4a; control siRNA; "
            + arms(l336, "Control Pld1 Pld1_Pld2 Rxra Cebpb Pla2g4a", 4), HEP_N),
 "rahman": (PUB, "Human liver snRNA-seq (Rahman et al. 2026)", C["HUMAN"]["st"],
            f"Donors aged 50 or younger: female {le['female']}, male {le['male']}; older than 50: female {gt['female']}, male {gt['male']}", str(len(al))),
 "beyene": (PUB, "Human plasma lipidome, AusDiab (Beyene et al. 2020)", C["PLASMA"]["st"],
            "Men against women (AusDiab: 5,110 men, 5,229 women); menopause contrast in 1,920 women aged 40-60", "10,339"),
 "fang": (PUB, "Human liver proteome, GTEx (Fang et al. 2026)", C["HUMPROT"]["st"],
          "Men 89, women 41; women aged 50 and over 28, under 50 13", "130"),
 "soares": (PUB, "Mouse liver lipidome (Soares et al. 2017)", C["PUBMOUSE"]["st"], "male 10, female 10", "20"),
 "surma": (PUB, "Mouse liver lipidome (Surma et al. 2021)", C["PUBMOUSE"]["st"], "Liver samples: female 12, male 11; two strains and protein diets", "23"),
 "li": (PUB, "AR and ERalpha liver ChIP-seq (Li et al. 2012)", C["CHIP"]["st"], "AR in untreated male liver, ERalpha in untreated female liver", ""),
 "hao": (PUB, "Hepatocyte Stat5a/b knockout liver (Hao and Waxman 2021)", C["GHPUB"]["st"],
         "Male and female liver, intact and knockout; 5-6 mice per sex and genotype", ""),
 "connerney": (PUB, "GH pulse in hypophysectomised male liver (Connerney et al. 2017)", C["GHPUB"]["st"],
               "GH pulse for 30, 90 or 240 min against no pulse", ""),
 "lau": (PUB, "Constitutively active STAT5b in male liver (Lau-Corona et al. 2022)", C["GHPUB"]["st"], "AAV8-STAT5ca 5, control 4", "9"),
 "benmoshe": (PUB, "FACS-sorted zonal hepatocytes (Ben-Moshe et al. 2019)", C["BENMOSHE"]["st"],
              "Reference mice; gates 1-4 pericentral, 5-8 periportal", "5"),
}
LIP, SCI, DE = "LC-MS/MS lipidomics", "Liver sci-RNA-seq", "Bulk RNA-seq, authors' differential-expression tables"
WHOLE, CELLS = "Whole-liver " + LIP, LIP + " of the cells"
# id -> (cohort, dataset, samples in the dataset)
DATASET = {
 "fcg_lip": ("fcg", WHOLE, f"{len(LS['fcg_lip'])} livers; the {len(fcg['wt'])} wild-type males are used only in Figure S1E"),
 "fcg_rna": ("fcg", SCI, f"{len(rna_s)} FCG mice; the {len(fcg['wt'])} wild-type males were sequenced and are not analysed"),
 "csb177_lip": ("csb177", WHOLE, f"{len(LS['csb177_lip'])} livers; sham against GDX on the {sum(vehicle.values())} vehicle mice, hormone contrasts on the {len(used)} mice with a pump"),
 "csb177_rna": ("csb177", SCI, f"{len(veh_rna | pump_rna)} mice; sham against GDX on the {len(veh_rna)} vehicle mice, hormone contrasts on the {len(pump_rna)} mice with a pump"),
 "csb177_fish": ("csb177", "Whole-section RNA FISH (Cyp2e1, Cyp2f2)", f"{len(seg)} sections, one per mouse: " + C["FISH"]["n"]),
 "csb177_steroids": ("csb177", "Targeted plasma steroid LC-MS/MS (corticosterone, DHT, testosterone, progesterone, estradiol, estrone)",
                     f"{len(ster_assayed)} mice assayed; {len(ster_pump)} with a pump retained for the replacement contrasts, "
                     f"{sum(vehicle.values())} vehicle mice for the gonadectomy and sham contrasts"),
 "csb303_rna": ("csb303", SCI, f"{len(p14)} mice"),
 "xo_lip": ("xo", WHOLE, f"{len(LS['xo_lip'])} livers"),
 "xen": ("csb199", "10x Xenium in situ, 100-gene panel", f"{len(xc)} cores, one per mouse"),
 "wt_prot": ("p3225", "TMT proteomics", f"{len(pr)} livers"),
 "maldi4_msi": ("maldi4", "MALDI-MS imaging with same-section RNA FISH", f"{len(cores)} cores, one per mouse"),
 "maldi4_msms": ("maldi4", "On-tissue MALDI-MS/MS", "2 cores; which two is not recorded"),
 "maldi2_msi": ("maldi2", "MALDI-MS imaging with same-section RNA FISH", f"{len(secs)} whole sections, one per mouse"),
 "tfn29_lip": ("tfn29", LIP + " of the sorted fractions", f"{len(tfn_lip)} fractions"),
 "tfn29_met": ("tfn29", "LC-MS metabolomics of the sorted fractions", f"{len(tfn_met)} fractions"),
 "tfn29_rna": ("tfn29", "Bulk RNA-seq of the sorted fractions (nf-core/rnaseq, STAR and Salmon)", f"{len(tfn_rna)} libraries"),
 "pnpla3_lip": ("pnpla3", WHOLE, f"{len(LS['pnpla3_lip'])} livers, one batch"),
 "pnpla3_rna": ("pnpla3", "sci-RNA-seq of liver nuclei, reprocessed through the paper's own pipeline (Workflow 00H)", "21 libraries, the same animals as the lipidomics, sequenced on two flowcells and combined"),
 "csb327_lip": ("csb327", WHOLE, f"{len(LS['csb327_lip'])} livers"),
 "csb327_prot": ("csb327", "DIA proteomics (facility project P4562)", f"{len(pm)} livers"),
 "csb327_fish": ("csb327", "Whole-section RNA FISH (Cyp2e1, Cyp2f2)", f"{len(kseg)} sections, one per mouse: " + C["FISH_KO"]["n"]),
 "csb327_pheno": ("csb327", "Body and liver weight", f"{len(b1)} mice"),
 "csb343_lip": ("csb343", WHOLE, f"{len(LS['csb343_lip'])} livers, one batch"),
 "cf453_lip": ("cf453", WHOLE, f"{len(LS['cf453_lip'])} livers"),
 "cf453_rna": ("cf453", SCI, f"{len(MEMBERS['cf453_rna'])} mice"),
 "cf453_ploidy": ("cf453", "sci-RNA-seq of sorted 2n and 4n nuclei",
                  f"{sum(ps.values())} standard-diet mice (female {ps['female']}, male {ps['male']}), a 2n and a 4n library each"),
 "cf453_pheno": ("cf453", "Body and liver weight, histology and pathology score", f"{len(pheno)} mice; one liver weight missing (female, Western diet)"),
 "m19_rna": ("m19", "Bulk RNA-seq", f"{rna_lib['20250319']} libraries"),
 "m19_lip": ("m19", CELLS, f"{len(LS['m19_lip'])} wells; one Neg2 well was lost, luciferase is the control"),
 "m25_rna": ("m25", "Bulk RNA-seq", f"{rna_lib['20250325']} libraries"),
 "m25_lip": ("m25", CELLS, f"{len(LS['m25_lip'])} wells"),
 "apr_rna": ("apr", "Bulk RNA-seq (STAR/HTSeq)", f"{rna_lib['20250423']} libraries"),
 "apr_lip": ("apr", CELLS, f"{len(LS['apr_lip'])} wells"),
 "k334_rna": ("csb334", "Bulk RNA-seq (nf-core/rnaseq, Salmon)", f"{rna_lib['CSB334']} libraries, from the wells of the lipidomics"),
 "k334_lip": ("csb334", CELLS, f"{len(LS['k334_lip'])} wells"),
 "t335_rna": ("csb335", "Bulk RNA-seq (nf-core/rnaseq, Salmon)", f"{rna_lib['CSB335']} libraries"),
 "t335_lip": ("csb335", CELLS, f"{len(LS['t335_lip'])} wells"),
 "k336_rna": ("csb336", "Bulk RNA-seq (nf-core/rnaseq, Salmon)", f"{rna_lib['CSB336']} libraries"),
 "k336_lip": ("csb336", CELLS, f"{len(LS['k336_lip'])} wells"),
 "pub_human": ("rahman", "snRNA-seq, hepatocyte pseudobulk per donor and zone", f"{len(al)} donors"),
 "pub_plasma": ("beyene", "Plasma lipidomics, published summary statistics", "305 lipid species matched to mouse liver"),
 "pub_humprot": ("fang", "Tandem mass tag proteomics of whole liver", "130 donors"),
 "pub_soares": ("soares", "Liver lipidomics, digitised from the published Figure 5", "20 mice"),
 "pub_surma": ("surma", "Liver lipidomics, published Supplementary Data 1", "23 livers"),
 "pub_chip": ("li", "ChIP-seq peak sets", "2 libraries, one per receptor"),
 "pub_hao": ("hao", DE, "2 pooled libraries per group, 2-3 livers per library"),
 "pub_connerney": ("connerney", DE, "2 pooled libraries per condition (8 RNA samples pooled into 2, as the GEO record words it)"),
 "pub_lau": ("lau", DE, "9 libraries, one per mouse"),
 "pub_benmoshe": ("benmoshe", "Bulk RNA-seq of FACS gates", "40 samples, 8 gates per mouse"),
}
KD_RNA, KD_LIP = ["m19_rna", "m25_rna", "apr_rna", "k334_rna", "k336_rna"], ["m19_lip", "m25_lip", "apr_lip"]
# Comparison key -> the dataset(s) it draws on. A key that names several datasets either uses all of
# them in every panel (MALDI24, PUBMOUSE) or is split panel by panel in PICK.
KEY_DS = {
 "FCG_LIP": ["fcg_lip"], "FCG_LIP_CHR": ["fcg_lip"], "FCG_LIP_XX": ["fcg_lip"], "FCG_LIP_WT": ["fcg_lip"],
 "FCG_RNA": ["fcg_rna"], "FCG_RNA_CHR": ["fcg_rna"], "FCG_RNA_XX": ["fcg_rna"], "FCG_ZON": ["fcg_rna"],
 "GDX_LIP": ["csb177_lip"], "GDX_LIP_M": ["csb177_lip"], "GDX_RNA": ["csb177_rna"], "GDX_RNA_M": ["csb177_rna"],
 "GDX_HR": ["csb177_rna", "csb177_lip"], "GDX_HR_ZON": ["csb177_rna"], "GDX_HR_PROG": ["csb177_rna"],
 "GDX_STER": ["csb177_steroids"],
 "FISH": ["csb177_fish"], "FISH_KO": ["csb327_fish"], "P14": ["csb303_rna"], "XO": ["xo_lip"],
 "SORT": ["tfn29_lip", "tfn29_met", "tfn29_rna"], "XEN": ["xen"], "PROT": ["wt_prot"],
 "MALDI4": ["maldi4_msi"], "MALDI2": ["maldi2_msi"], "MALDI24": ["maldi4_msi", "maldi2_msi"], "MSMS": ["maldi4_msms"],
 "PNPLA3KO": ["pnpla3_lip", "pnpla3_rna"], "KO": ["csb327_lip", "csb327_prot"], "KO_PHENO": ["csb327_pheno"],
 "KD_APR_RNA": ["apr_rna"], "KD_MTMR11": ["apr_rna"], "KD_APR2504": ["apr_rna"], "KD_APR_LIP": ["apr_lip"], "KD_MTMR11_LIP": ["apr_lip"],
 "KD_ALL": KD_RNA + KD_LIP, "KD_CSB336": ["k336_rna"], "KD_CSB336_LIP": ["k336_lip"], "KD_CSB334": ["k334_rna", "k334_lip"],
 "LIPTREAT": ["t335_rna", "t335_lip"], "WD": ["cf453_lip", "cf453_rna", "cf453_pheno"], "WD_PLOIDY": ["cf453_ploidy"],
 "B6SD": ["csb343_lip"],
 "HUMAN": ["pub_human"], "PLASMA": ["pub_plasma"], "HUMPROT": ["pub_humprot"], "PUBMOUSE": ["pub_soares", "pub_surma"], "CHIP": ["pub_chip"],
 "GHPUB": ["pub_hao", "pub_connerney", "pub_lau"], "BENMOSHE": ["pub_benmoshe"],
}
# Which panels use which dataset of a key that covers several. Figure S10B shows knockdown efficiency for
# all five siRNA rounds and a lipid score for the three rounds of 2025; for CSB334 and CSB336 it only
# points to the panels that show their lipids.
PICK = {
 "GDX_HR": {"csb177_rna": "S5C S2F", "csb177_lip": "S5D"},
 "SORT": {"tfn29_lip": "4H 4I 4J 4K S1H S1I S17A S17H S15E S15F S15G", "tfn29_met": "S15A", "tfn29_rna": "S5F S7C S17A S15A S17E S13G"},
 "KO": {"csb327_lip": "3D 3F 3G S1I S2E S2B S2C", "csb327_prot": "3D 3E S5F S7C S7E S7F"},
 "PNPLA3KO": {"pnpla3_lip": "S1I S5H", "pnpla3_rna": "S5F S7C S13G S17A"},
 "KD_CSB334": {"k334_rna": "2G", "k334_lip": "2H S8C S8D"},
 "LIPTREAT": {"t335_rna": "3H 3J 3K S11D S11B S11C S17E", "t335_lip": "3H 3I S11E S11F"},
 "WD": {"cf453_lip": "6A 6E 6G 6H 6I S20B S20D S20G S1I S2E S2B S2C S7D S18A S19C S19D S19E S19F S19G S19L S19M S19O S19P S19A S19B",
        "cf453_rna": "6A 6D 6F 6G 6H 6I S20B S20C S20E S20F S5F S7C S17A S18A S18D S18E S19F S19G S19H S19I S19J S19L S19M S19O S19P",
        "cf453_pheno": "6A S20A 6B 6C S18A S18B S18C S19D"},
 "KD_ALL": {**{d: "S10B S17E" for d in KD_RNA}, **{d: "S10B" for d in KD_LIP}},
 "GHPUB": {"pub_hao": "S6A S6B", "pub_connerney": "S6C", "pub_lau": "S6D"},
}
assert set(KEY_DS) == set(C), f"Comparison keys without a dataset: {sorted(set(C) - set(KEY_DS))}; unknown keys: {sorted(set(KEY_DS) - set(C))}"
assert {d for ds in KEY_DS.values() for d in ds} == set(DATASET), "A dataset is named by no comparison key, or a key names an unknown dataset"
assert {v[0] for v in DATASET.values()} == set(COHORT), "A dataset names an unknown cohort, or a cohort has no dataset"
assert all(MEMBERS[d] <= ROSTER[DATASET[d][0]] for d in MEMBERS), "A dataset holds an animal that is not on its cohort's roster"
for k, ds in KEY_DS.items():  # the strain of every comparison is the strain of the cohort its datasets came from
    assert all(COHORT[DATASET[d][0]][2].startswith(C[k]["st"]) for d in ds), f"Strain of {k} differs from its cohort's"
by_ds = {d: set() for d in DATASET}
for fig, pan, _, keys, _, _ in PANELS:
    for k in keys:
        used_here = [d for d in KEY_DS[k] if k not in PICK or fig + pan in PICK[k][d].split()]
        assert used_here, f"Figure {fig}{pan} uses {k}, and PICK places it under none of that key's datasets"
        for d in used_here:
            by_ds[d].add((fig, pan))
for k, pick in PICK.items():
    listed, using = {p for ps in pick.values() for p in ps.split()}, {f + p for f, p, _, keys, _, _ in PANELS if k in keys}
    assert set(pick) == set(KEY_DS[k]) and listed == using, f"PICK[{k}] is out of step with the panels: {sorted(listed ^ using)}"
assert set().union(*by_ds.values()) == {(f, p) for f, p, *_ in PANELS}, "A panel sits under no dataset"
assert all(by_ds.values()), f"Datasets without a panel: {[d for d, v in by_ds.items() if not v]}"


def panel_list(panels, supplementary):
    """Panels in figure order, letters of one figure run together: 1A-K; 2E, G, H (with an en dash)."""
    figs = {}
    for f, p in panels:
        if f.startswith("S") == supplementary:
            figs.setdefault(f, []).append(p)
    out = []
    for f in sorted(figs, key=lambda f: int(f.lstrip("S"))):
        L, runs, i = sorted(figs[f]), [], 0
        while i < len(L):
            j = i
            while j + 1 < len(L) and ord(L[j + 1]) == ord(L[j]) + 1:
                j += 1
            runs.append(L[i] if j == i else f"{L[i]}, {L[j]}" if j == i + 1 else f"{L[i]}\u2013{L[j]}")
            i = j + 1
        out.append(f + ", ".join(runs))
    return "; ".join(out)


HEAD_A = ["Origin", "Cohort", "Strain or source", "Design and groups", "Animals or donors (n)", "Dataset", "Samples in the dataset",
          "Main-figure panels", "Supplementary-figure panels"]
cohort_order = list(COHORT)
rows_a = [list(COHORT[c]) + [name, n, panel_list(by_ds[d], False), panel_list(by_ds[d], True)]
          for d, (c, name, n) in sorted(DATASET.items(), key=lambda kv: cohort_order.index(kv[1][0]))]

# ---------------------------------------------------------------- write
os.makedirs(a.out, exist_ok=True)
def write(name, head, data):
    with open(os.path.join(a.out, name), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n"); w.writerow(head); w.writerows(data)
write("TableS30.csv", HEAD, rows)
write("TableS30_discrepancies.csv", ["Panel(s)", "Legend/Methods text", "Data value", "Issue", "Severity"], DISC)
write("TableS30_cohort_dataset_panels.csv", HEAD_A, rows_a)
part_a = lambda k, i, src: "; ".join(dict.fromkeys(src[d][i] for d in KEY_DS[k]))
write("TableS30_cohorts.csv", ["Key", "Dataset", "Strain", "Platform", "Unit", "n per group", "Total", "Exclusions", "Confidence", "Evidence",
                               "Cohort in part (a)", "Dataset in part (a)"],
      [[k, v["ds"], v["st"], v["pl"], v["unit"], v["n"], v["total"], v["ex"], v["conf"], v["ev"],
        part_a(k, 1, {d: COHORT[DATASET[d][0]] for d in DATASET}), part_a(k, 1, DATASET)] for k, v in C.items()])
write("TableS30_inputs.csv", ["path", "used_for", "sha256"], sorted(set(INPUTS)))
pr_ = [r for r in rows if r[0].startswith("Figure")]
print(f"part (a): {len(COHORT)} cohorts ({', '.join(f'{n} {o}' for o, n in Counter(v[0] for v in COHORT.values()).items())}), "
      f"{len(DATASET)} datasets, {len(set().union(*by_ds.values()))} panels placed, {len(ROSTER)} rosters checked against {len(MEMBERS)} datasets")
print(f"panel rows {len(pr_)}, table rows {len(rows) - len(pr_)}; confidence {dict(Counter(r[11] for r in pr_))}; discrepancies {len(DISC)}")
print("panel rows with XYZ in n/total:", sum(1 for r in pr_ if "XYZ" in r[7] or "XYZ" in r[8]))
if a.manuscript:
    manu = open(a.manuscript, encoding="utf-8").read()
    for d in DISC:
        print(("found     " if d[1] in manu else "NOT FOUND ") + d[1][:90])
