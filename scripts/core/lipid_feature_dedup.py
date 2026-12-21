"""One compound, one row: the duplicate-feature rule shared by every lipidomics intake.

James, 21 December 2026: "i dont want any likely duplicate lipid species anywhere in
the paper". MS-DIAL can report one compound more than once: as several adducts in one
ion mode ([M+H]+ and [M+Na]+), once in each ion mode ([M+CH3COO]- and [M+H]+), and
under different names (a lyso lipid is "LPC 18:0" in negative mode and "LPC 18:0/0:0"
in positive; a chain-resolved name in one mode can meet a sum-composition name in the
other). Names cannot decide it: "LPC 18:2" and "LPC 18:2/0:0" are, in every cohort
checked, two chromatographic peaks 0.15-0.33 min apart (the sn-2- and sn-1-acyl
regioisomers), while "LPC 18:0" and "LPC 18:0/0:0" co-elute.

Rule. Two features are one compound when EITHER
  (1) they carry the same annotation (the most resolved name MS-DIAL gives, the text
      after "|") - the rule the earlier, manual curation applied, unchanged; OR
  (2) they carry the same neutral molecular formula AND co-elute:
  - same ion mode, different adduct: |dRT| <= SAME_MODE_TOL_MIN;
  - different ion modes: |dRT - offset(RT)| <= CROSS_MODE_TOL_MIN, where offset(RT)
    is the dataset's own positive-minus-negative retention-time shift at that point
    of the gradient: the median dRT of all cross-mode same-formula pairs closer than
    OFFSET_WINDOW_MIN whose negative-mode RT lies within OFFSET_RT_SPAN_MIN. (The
    shift drifts along the gradient, e.g. 0 to +0.10 min in the Pnpla3 tissue run.)

Calibration (21 Dec 2026, five per-mode experiments pooled): deviations of all
cross-mode same-formula pairs from the local offset are 1,124 pairs at 0-0.03 min,
about 40 at 0.05-0.10 and the rest from 0.12 min on; CROSS_MODE_TOL_MIN = 0.05 sits
in that trough. Co-eluting pairs with DIFFERENT names correlate across samples as
tightly as pairs carrying the same name in both modes (median r 0.96-0.98 vs
0.98-0.99), and more tightly than same-formula pairs 0.15 min or more apart.
Same mode, different adduct (11 experiments x 2 modes pooled): 1,742 pairs within
0.01 min, correlations falling from 0.96 to 0.38 by 0.04 min, a trough at 0.04-0.10;
SAME_MODE_TOL_MIN = 0.05. Under (2) two features of the same mode and adduct are
never merged: MS-DIAL already aligned them as separate peaks.

Features are visited from the highest mean QC intensity down; each is kept unless it
is one compound with a feature already kept, so every compound keeps its most intense
ion (James's "keep the higher QC" rule) for its VALUES. Its NAME is the most
structurally resolved annotation in its group (most acyl chains resolved), so a
sum-composition [M+Na]+ ion that wins on intensity still carries the chain-resolved
name its negative-mode acetate partner was given; ties keep the kept ion's own name.
A name that another kept feature already carries is not borrowed.

Separate peaks that share one annotation (e.g. n-3 vs n-6 22:5 isomers) fall under
(1) and keep one row, as before; peaks with different annotations that do not
co-elute (e.g. LPC 18:2 and LPC 18:2/0:0, sn-2 and sn-1 regioisomers) both stay.

Internal standards and isotope-labelled features are removed before the rule
(they are not part of the lipidome) and are reported with their own fate.
"""
import re
import statistics

SAME_MODE_TOL_MIN = 0.05
CROSS_MODE_TOL_MIN = 0.05
OFFSET_WINDOW_MIN = 0.20
OFFSET_RT_SPAN_MIN = 1.5


def ion_mode(adduct):
    a = str(adduct).strip()
    if a.endswith("+"):
        return "pos"
    if a.endswith("-"):
        return "neg"
    raise ValueError(f"cannot tell the ion mode of adduct {adduct!r}")


def is_internal_standard(name, ontology=""):
    return str(name).startswith("IS") or str(ontology) == "IS"


# MS-DIAL files a few annotations under ontology "Others". Each was reviewed by hand
# (21 Dec 2026, every experiment): a nucleotide sugar and a plasticiser are not lipids
# and are removed; the tentative sphinganine is a sphingoid base and is kept as SPB.
# Workflow 49 stops on any "Others" annotation not listed here, so a new one is
# reviewed before it can reach an analysis.
NON_LIPID_PREFIXES = (
    "Uridine-5-diphosphoacetylglucosamine",  # UDP-GlcNAc, nucleotide sugar (FCG liver, neg)
    "Dioctyl phthalate",                     # plasticiser contaminant (transfections 23 Apr, pos)
)
OTHERS_LIPID_CLASS = {
    "C18-Sphinganine*": "SPB",  # tentative (Bernie's asterisk), CSB335 pos; RT 2.41, not the SPB 18:0;O2 peak
}


def is_non_lipid(name):
    return str(name).strip().startswith(NON_LIPID_PREFIXES)


def is_isotope_labelled(name):
    return re.search(r"\([dD][0-9]+\)|\b[0-9]+[Cc]\b", str(name)) is not None


def annotation(name):
    """The most resolved name MS-DIAL gives: the text after the last '|'."""
    return str(name).split("|")[-1].strip()


def resolution(name):
    """Number of resolved acyl/alkyl chains in an annotation (vacant 0:0 not counted)."""
    a = annotation(name)
    tail = a.split(" ", 1)[1] if " " in a else ""
    chains = [c for c in re.split(r"[_/]", tail) if c and not c.startswith("0:0")]
    return len(chains) if re.search(r"[_/]", tail) else (1 if tail else 0)


def offset_pairs(features):
    """(negative-mode RT, pos-minus-neg dRT) of cross-mode same-formula pairs."""
    by = {}
    for f in features:
        by.setdefault(f["formula"], []).append(f)
    d = []
    for group in by.values():
        pos = [f for f in group if f["mode"] == "pos"]
        neg = [f for f in group if f["mode"] == "neg"]
        for p in pos:
            for n in neg:
                x = p["rt"] - n["rt"]
                if abs(x) < OFFSET_WINDOW_MIN:
                    d.append((n["rt"], x))
    return d


def local_offset(pairs, rt):
    near = [x for r, x in pairs if abs(r - rt) <= OFFSET_RT_SPAN_MIN]
    use = near if near else [x for _, x in pairs]
    return statistics.median(use) if use else 0.0


def same_compound(a, b, pairs):
    if annotation(a["name"]) == annotation(b["name"]):
        return True
    if a["formula"] != b["formula"] or not a["formula"]:
        return False
    if a["mode"] == b["mode"]:
        if a["adduct"] == b["adduct"]:
            return False
        return abs(a["rt"] - b["rt"]) <= SAME_MODE_TOL_MIN
    pos, neg = (a, b) if a["mode"] == "pos" else (b, a)
    return abs((pos["rt"] - neg["rt"]) - local_offset(pairs, neg["rt"])) <= CROSS_MODE_TOL_MIN


def deduplicate(features):
    """features: list of dicts with keys id, name, formula, adduct, rt, avg_qc
    (and optionally ontology). Adds 'mode', 'fate' and 'duplicate_of' to each and
    returns (features, n_offset_pairs). fate is one of kept, unannotated,
    internal_standard, isotope_labelled, non_lipid, duplicate_same_name_lower_QC,
    duplicate_coeluting_lower_QC. Kept features also get 'lipid', the annotation the
    row is reported under, and 'name_from', the id of the feature that name came from."""
    for f in features:
        f["mode"] = ion_mode(f["adduct"])
        f["duplicate_of"] = ""
        f["lipid"] = ""
        f["name_from"] = ""
        if not str(f["name"]).strip() or str(f["name"]).startswith(("Unknown", "w/o MS2", "RIKEN")):
            f["fate"] = "unannotated"
        elif is_internal_standard(f["name"], f.get("ontology", "")):
            f["fate"] = "internal_standard"
        elif is_isotope_labelled(f["name"]):
            f["fate"] = "isotope_labelled"
        elif is_non_lipid(f["name"]):
            f["fate"] = "non_lipid"
        else:
            f["fate"] = ""
    live = [f for f in features if f["fate"] == ""]
    pairs = offset_pairs(live)
    kept = []
    by_formula, by_name = {}, {}
    for f in sorted(live, key=lambda f: (-f["avg_qc"], str(f["id"]))):
        hit = by_name.get(annotation(f["name"]))
        if hit is not None:
            f["fate"], f["duplicate_of"] = "duplicate_same_name_lower_QC", hit["id"]
            continue
        hit = next((k for k in by_formula.get(f["formula"], []) if same_compound(f, k, pairs)), None)
        if hit is not None:
            f["fate"], f["duplicate_of"] = "duplicate_coeluting_lower_QC", hit["id"]
            continue
        f["fate"] = "kept"
        kept.append(f)
        by_name[annotation(f["name"])] = f
        if f["formula"]:
            by_formula.setdefault(f["formula"], []).append(f)
    members = {}
    for f in features:
        if f["fate"].startswith("duplicate"):
            members.setdefault(f["duplicate_of"], []).append(f)
    taken = {annotation(k["name"]) for k in kept}
    for k in kept:
        k["lipid"], k["name_from"] = annotation(k["name"]), k["id"]
        best = max(members.get(k["id"], []), key=lambda d: (resolution(d["name"]), d["avg_qc"]), default=None)
        if best is not None and resolution(best["name"]) > resolution(k["name"]) and annotation(best["name"]) not in taken:
            taken.discard(k["lipid"])
            k["lipid"], k["name_from"] = annotation(best["name"]), best["id"]
            taken.add(k["lipid"])
    return features, len(pairs)
