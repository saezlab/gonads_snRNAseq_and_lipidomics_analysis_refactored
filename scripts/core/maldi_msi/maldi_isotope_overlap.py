"""Isotope overlap of the sorted-to-MALDI ions of Figure 4I, and through them of the labels of Figure 4E: the
share of an ion's signal that the M+1 and M+2 peaks of lighter ions can explain.

An ion 2 Da above a stronger one carries part of that ion's M+2 isotope peak into the same 20 mDa window, so a
fraction of its signal is not its own. The estimate here is an upper one: the window may cut the isotope peak,
and the carbon number is read from the species name. Figure 4 names no lipid whose estimated share is above a
quarter (FIG4_ISOTOPE_LIMIT in scripts/reports/figure_4_helpers.R); points are neither corrected nor removed.

Run from the repository root:

    python3 scripts/core/maldi_msi/maldi_isotope_overlap.py OUT_CSV

The default place for OUT_CSV is the maldi_msi source_data folder of the current release, as
Figure4E_isotope_overlap.csv.
"""
import csv, glob, re, sys

t=glob.glob("results/current/04*/maldi_msi/tables/")[0]; S={r["id"]:r for r in csv.DictReader(open(t+"TableS26_expt4_ion_statistics.csv"))}
Z={}
for r in csv.DictReader(open("data/maldi_msi/expt4/core_zone_means.csv")):
    if r["zone_method"]=="fish_zone" and r["zone"] in("pericentral","periportal"): Z.setdefault(r["id"],{})[r["core"],r["zone"]]=float(r["mean_intensity"])
HEAD=dict(PE=5,PC=8,PI=9,PS=6,PA=3,PG=6,CL=9,FA=0,SM=5,CerP=0,Cer=0,LPE=5,LPC=8,LPI=9,DGGA=9,ST=0)
def carbons(sp,mz):
    c=re.match(r"[A-Za-z]+",sp).group(0); ch=[int(x) for x in re.findall(r"(\d+):\d",sp)]; return sum(ch)+HEAD[c] if c in HEAD and ch else round(mz*.0585)
def m2(C): return (C*.010816)**2/2+.0205*C/45+.0001*C       # 13C2, 18O (8 O in a phospholipid) and 2H13C
rows=[]
def one(i,name):
    s=S[i]; mz=float(s["mz"]); C=carbons(name,mz); out={}
    for tag,d,f in(("M+2",2.0067,m2(C)),("M+1",1.00335,C*.010816)):
        near=[k for k in S if abs(mz-float(S[k]["mz"])-d)<.012 and k in Z]
        k=max(near,key=lambda k:sum(Z[k].values()),default=None); v=[f*Z[k][q]/Z[i][q] for q in Z[i]] if k else [0]
        out[tag]=(k,min(v),max(v),sum(v)/len(v))
    return out
ions=list(csv.DictReader(open(glob.glob("results/current/04*/sorted_fractions/source_data/FigureS15F_sorted_maldi_ions.csv")[0])))
for r in ions:
    o=one(r["maldi_id"],r["species"]); s=S[r["maldi_id"]]; g=lambda k:float(r[k])
    so=(g("sorted_female_log2_PC_PP")+g("sorted_male_log2_PC_PP"))/2; ma=(g("maldi_log2_PC_PP_female")+g("maldi_log2_PC_PP_male"))/2; v=[float(s["log2_pc_vs_pp_core0%d"%c]) for c in range(1,7)]
    rows.append(dict(species=r["species"],id=r["maldi_id"],mz=round(float(s["mz"]),3),ppm=round(g("delta_ppm"),1),tier=r["tier"],n_species=r["n_sorted_species_on_ion"],flagged=s["flagged"],m2_share=round(m2(carbons(r["species"],float(s["mz"])))*sum(Z[o["M+2"][0]].values())/sum(Z[r["maldi_id"]].values()),3) if o["M+2"][0] else 0,category=s["category"],m2_from=o["M+2"][0] or "",m2_min=round(o["M+2"][1],2),m2_max=round(o["M+2"][2],2),m1_from=o["M+1"][0] or "",m1_max=round(o["M+1"][2],2),
      sorted_F=round(g("sorted_female_log2_PC_PP"),2),sorted_M=round(g("sorted_male_log2_PC_PP"),2),sorted=round(so,3),maldi=round(ma,3),maldi_zonation_all=round(-ma,3),sex=round(float(s["sex_log2fc_combined"]),2),same_sign_six=all(x>0 for x in v) or all(x<0 for x in v),
      q_zone_F=round(float(s["padj_pericentral_vs_periportal_female"]),3),q_zone_M=round(float(s["padj_pericentral_vs_periportal_male"]),3),q_sex_PC=round(float(s["padj_female_vs_male_pericentral"]),3),q_sex_PP=round(float(s["padj_female_vs_male_periportal"]),3),intensity=round(sum(Z[r["maldi_id"]].values())/12),agreed=round(min(abs(so),abs(ma)) if so*ma>0 else 0,3),
      other_ms1=s["ms1_candidate_annotations"][:60]))
out = sys.argv[1] if len(sys.argv) > 1 else glob.glob("results/current/04*/maldi_msi/source_data/")[0] + "Figure4E_isotope_overlap.csv"
w=csv.DictWriter(open(out,"w",newline="\n"),list(rows[0])); w.writeheader(); w.writerows(rows)
c=one("3653","CerP(40:1)"); print("wrote", out)
print("CerP 40:1;O2 (not among the sorted lipids)",c)
