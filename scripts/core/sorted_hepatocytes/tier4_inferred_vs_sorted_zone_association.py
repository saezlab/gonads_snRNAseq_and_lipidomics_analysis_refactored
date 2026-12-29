#!/usr/bin/env python3
"""
Tier 4: does the zone that Figure 5 INFERS for a lipid (from the zone of the
sex-polarised zonation gene whose expression it tracks) match the zone in
which that lipid is MEASURED in magnetically sorted hepatocytes?

Manuscript text being tested (Results, "Gene-lipid associations with gonadal
sex-polarised zonation bias"; Figure 6B-C, Table S28):
  "Correlating the expression of each of the 173 genes with the sex-matched
   abundances of 1,254 lipids ... we identified 580 associated lipid species
   (|r| >= 0.65) ... we refer to them as zone-associated to indicate the
   compartment of the gene whose expression they track, not a measured zonal
   distribution."
The sorted-hepatocyte lipidomics supplies that measured distribution.

Inputs (argv)
  TAR    spatial_sorting_metabolomics/20261106_Lipidomics_Hepatocytes_Exp1.tar
  REPO   clone of saezlab/gonads_snRNAseq_and_lipidomics_analysis_refactored
  OUT    output directory

  From REPO, results/current/05_sex_polarised_zonation_gene_lipid_interactions/:
    supplementary_tables/TableS14_current_thresholded_zonal_network.csv
        gene_lipid edges (1,176; 123 genes, 520 lipids since the 22 December 2026 lipid
        re-run; 1,290, 124 and 580 before), |r| >= 0.65, with
        category TPC/TPP/OPC/OPP (T = testes = male, O = ovaries = female)
    supplementary_tables/TableS13_selected_zonation_genes.csv   (173 genes)

Merging and cleaning the sorted data: sorted_lipidomics_clean.py, the
FCG/GDX recipe (Normalized_TIC only; neg + pos stacked; internal standards,
isotope-labelled features, repository-excluded classes and acyl-sphingolipids
dropped; replicate ions with the same Metabolite name resolved by keeping the
HIGHER Avg QC; names canonicalised with the repo's wp1_canonical_lipid(),
which is how the FCG names in Figure 5 were made).

Measured zone, per sex: mean over the 5 mice of log2(PC) - log2(PP) in the
paired fractions (M1-M5 male, M6-M10 female; checked against the header).
Positive = pericentral.

Inferred zone: the zone of the gene category (PC or PP) in the matching sex.
The manuscript's zone association ignores the sign of r; that is the primary
comparison. A signed variant (a negatively correlated lipid is expected in the
OPPOSITE zone) is reported as a secondary readout.

Three levels of agreement are reported, each with a null:
  gene   (headline; what the user asked for): for each of the 123 genes with
         partners, the fraction of its matched partner lipids measured in the
         gene's own zone in sorted cells from the gene's sex; a gene "agrees"
         when that fraction is > 0.5. Null: the measured PC/PP values are
         permuted across lipids (10,000 times), keeping every gene's partner
         count, which preserves the base rate of PC- vs PP-enriched lipids.
  edge   each gene-lipid pair once; null as above.
  lipid  per sex, lipids whose inferred zone in that sex is unambiguous
         (PC only or PP only); agreement against the base rate.
A stricter variant counts only lipids whose measured zonation is itself
nominally supported (|log2 PC/PP| > 0.05 and paired t p < 0.05 in that sex).

numpy + pandas, plus stats_util.py from this folder. No scipy.
"""
import sys, os, io, re, math, tarfile, zipfile
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'gdx_rna_fish'))  # stats_util.py (identical to the backlog lib copy)
from stats_util import _t_sf

TAR, REPO, OUT = sys.argv[1:4]
os.makedirs(OUT, exist_ok=True)
F5 = os.path.join(REPO, 'results/current/05_sex_polarised_zonation_gene_lipid_interactions')
RNG = np.random.default_rng(20261205)
NPERM = 10000
ZONE_MIN = 0.05
FEMALE, MALE = list(range(6, 11)), list(range(1, 6))
log = []


def say(s=''):
    print(s)
    log.append(str(s))


# ------------------------------------------------------------ merge pos + neg
from sorted_lipidomics_clean import clean, canonical

mat, ledger, samples, kept = clean(TAR)
merged = kept.reset_index().rename(columns={'index': 'canonical'})
merged['mean_sample_intensity'] = merged[samples].mean(axis=1)
say('=' * 78)
say('Sorted hepatocytes: neg + pos merged and cleaned as for FCG/GDX')
say('=' * 78)
say(f"curated rows: {ledger.ion_mode.value_counts().to_dict()}; fates: {ledger.fate.value_counts().to_dict()}")
say(f"lipids kept: {len(merged)} (by retained mode {merged.ion_mode.value_counts().to_dict()})")
say()

# ------------------------------------------------------------ measured zone
def colof(mouse, zone):
    return [c for c in samples if re.fullmatch(rf'\d+_M{mouse}_{zone}', c)][0]


L = np.log2(merged[samples].clip(lower=1e-12))
for sex, mice in (('male', MALE), ('female', FEMALE)):
    D = np.column_stack([L[colof(m, 'PC')].values - L[colof(m, 'PP')].values for m in mice])
    mu, sd = D.mean(1), D.std(1, ddof=1)
    t = np.where(sd > 0, mu / (sd / math.sqrt(len(mice))), 0.0)
    merged[f'log2_PC_PP_{sex}'] = mu
    merged[f'p_{sex}'] = [2 * _t_sf(abs(x), len(mice) - 1) for x in t]
meas = merged.set_index('canonical')

# ------------------------------------------------------------ inferred zone
E = pd.read_csv(os.path.join(F5, 'supplementary_tables/TableS14_current_thresholded_zonal_network.csv'))
E = E[E.edge_type == 'gene_lipid'].copy()
G = pd.read_csv(os.path.join(F5, 'supplementary_tables/TableS13_selected_zonation_genes.csv'))
# 173 genes at 4.4
assert G.gene.nunique() > 1 and E.node2.nunique() > 1
E['sexkey'] = np.where(E.category.str.startswith('T'), 'male', 'female')
E['zone'] = E.category.str[1:]          # PC / PP
E['matched'] = E.node2.isin(meas.index)
say('=' * 78)
say('Figure 5 network vs sorted data')
say('=' * 78)
say(f'Figure 5: {E.node1.nunique()} genes with partners (of {G.gene.nunique()}), {E.node2.nunique()} lipids, {len(E)} edges')
say(f'lipids matched by canonical name in sorted data: {E.loc[E.matched, "node2"].nunique()} / {E.node2.nunique()}; '
    f'edges matched {E.matched.sum()} / {len(E)}; genes with >= 1 matched partner '
    f'{E.loc[E.matched, "node1"].nunique()}')
Em = E[E.matched].copy()
Em['meas'] = [meas.at[l, f'log2_PC_PP_{s}'] for l, s in zip(Em.node2, Em.sexkey)]
Em['meas_p'] = [meas.at[l, f'p_{s}'] for l, s in zip(Em.node2, Em.sexkey)]
Em['meas_zone'] = np.where(Em.meas > 0, 'PC', 'PP')
Em['supported'] = (Em.meas.abs() > ZONE_MIN) & (Em.meas_p < 0.05)
Em['agree'] = Em.meas_zone == Em.zone
exp_zone_signed = np.where(Em.correlation > 0, Em.zone, np.where(Em.zone == 'PC', 'PP', 'PC'))
Em['agree_signed'] = Em.meas_zone == exp_zone_signed
say()

base = {s: (meas[f'log2_PC_PP_{s}'] > 0).mean() for s in ('male', 'female')}
base_matched = {s: (meas.loc[meas.index.isin(E.node2), f'log2_PC_PP_{s}'] > 0).mean() for s in ('male', 'female')}
say('Base rate of PC-enriched lipids in sorted cells (log2 PC/PP > 0):')
for s in ('male', 'female'):
    say(f'  {s:6s}: all merged lipids {base[s]:.1%}; the matched Figure 5 lipids {base_matched[s]:.1%}')
say()


# ------------------------------------------------------------ gene level
def gene_table(df, agree_col):
    g = df.groupby(['node1', 'category', 'sexkey', 'zone']).agg(
        n_partners=(agree_col, 'size'), n_agree=(agree_col, 'sum')).reset_index()
    g['frac_agree'] = g.n_agree / g.n_partners
    g['gene_agrees'] = g.frac_agree > 0.5
    g['gene_tied'] = g.frac_agree == 0.5
    return g


def perm_null(df, agree_fn, stat_fn):
    """Permute measured log2 PC/PP across the matched lipids within each sex."""
    vals = {s: meas.loc[meas.index.isin(df.node2.unique()), f'log2_PC_PP_{s}'] for s in ('male', 'female')}
    lip = {s: vals[s].index.values for s in vals}
    out = np.empty(NPERM)
    for b in range(NPERM):
        mp = {s: dict(zip(lip[s], RNG.permutation(vals[s].values))) for s in vals}
        m = np.array([mp[s][l] for l, s in zip(df.node2, df.sexkey)])
        out[b] = stat_fn(df.assign(agree_p=agree_fn(df, m)))
    return out


def unsigned(df, m):
    return np.where(m > 0, 'PC', 'PP') == df.zone.values


def signed(df, m):
    ez = np.where(df.correlation > 0, df.zone, np.where(df.zone == 'PC', 'PP', 'PC'))
    return np.where(m > 0, 'PC', 'PP') == ez


def frac_genes(d):
    g = d.groupby('node1').agree_p.mean()
    return (g > 0.5).mean()


def frac_edges(d):
    return d.agree_p.mean()


rows_summary = []


def report(label, df, agree_col, fn):
    g = gene_table(df, agree_col)
    obs_g, obs_e = g.gene_agrees.mean(), df[agree_col].mean()
    ng = perm_null(df, fn, frac_genes)
    ne = perm_null(df, fn, frac_edges)
    pg = (np.sum(np.abs(ng - ng.mean()) >= abs(obs_g - ng.mean()) - 1e-12) + 1) / (NPERM + 1)
    pe = (np.sum(np.abs(ne - ne.mean()) >= abs(obs_e - ne.mean()) - 1e-12) + 1) / (NPERM + 1)
    say(f'[{label}]')
    say(f'  genes agreeing (> 50% of matched partners in the inferred zone): '
        f'{g.gene_agrees.sum()} / {len(g)} = {obs_g:.1%}   (ties at 50%: {g.gene_tied.sum()})')
    say(f'     null mean {ng.mean():.1%} [95% {np.quantile(ng, .025):.1%}-{np.quantile(ng, .975):.1%}], two-sided perm p = {pg:.3g}')
    say(f'  edges agreeing: {df[agree_col].sum()} / {len(df)} = {obs_e:.1%}   '
        f'null mean {ne.mean():.1%} [{np.quantile(ne, .025):.1%}-{np.quantile(ne, .975):.1%}], p = {pe:.3g}')
    for cat in ('TPC', 'TPP', 'OPC', 'OPP'):
        gc = g[g.category == cat]; dc = df[df.category == cat]
        if len(gc):
            say(f'    {cat}: genes {gc.gene_agrees.sum()}/{len(gc)} = {gc.gene_agrees.mean():.1%};'
                f' edges {dc[agree_col].sum()}/{len(dc)} = {dc[agree_col].mean():.1%}')
    rows_summary.append(dict(comparison=label, level='gene', n=len(g), n_agree=int(g.gene_agrees.sum()),
                             pct_agree=round(100 * obs_g, 1), null_mean_pct=round(100 * ng.mean(), 1),
                             null_lo_pct=round(100 * np.quantile(ng, .025), 1),
                             null_hi_pct=round(100 * np.quantile(ng, .975), 1), perm_p=pg))
    rows_summary.append(dict(comparison=label, level='edge', n=len(df), n_agree=int(df[agree_col].sum()),
                             pct_agree=round(100 * obs_e, 1), null_mean_pct=round(100 * ne.mean(), 1),
                             null_lo_pct=round(100 * np.quantile(ne, .025), 1),
                             null_hi_pct=round(100 * np.quantile(ne, .975), 1), perm_p=pe))
    return g


say('=' * 78)
say('GENE and EDGE level: inferred zone of the gene vs measured zone of its partner lipids')
say('=' * 78)
g_main = report('unsigned, all matched partners (primary)', Em, 'agree', unsigned)
say()
g_sign = report('signed (negative r -> opposite zone)', Em, 'agree_signed', signed)
say()
Es = Em[Em.supported]
g_supp = report(f'unsigned, partners with supported measured zonation (|log2|>{ZONE_MIN}, p<0.05)', Es, 'agree', unsigned)
say()

# ------------------------------------------------------------ sensitivity: sum-composition matching
# Not every Figure 5 lipid matches by exact canonical name, mostly because the
# two exports annotate at different structural levels (e.g. CL chain order,
# Cer hydroxylation). Here unmatched lipids are matched on SUM composition
# (first pipe segment of the MS-DIAL name, e.g. "PC 38:6"), taken for the FCG
# lipids from ../misc/data/metabolomics/fcg_liver_csb126/lipidomics_fcg.csv, and only where the sum
# composition is unique on BOTH sides.
fcg = pd.read_csv(os.path.join(REPO, '../misc/data/metabolomics/fcg_liver_csb126/lipidomics_fcg.csv'), usecols=['Metabolite name'],
                  encoding='utf-8-sig')
fcg['canonical'] = fcg['Metabolite name'].map(canonical)
fcg['sum'] = fcg['Metabolite name'].str.split('|').str[0].str.strip()
fsum = fcg.drop_duplicates('canonical').set_index('canonical')['sum']
merged['sum'] = merged['Metabolite name'].str.split('|').str[0].str.strip()
uniq_sorted = merged['sum'].value_counts(); uniq_fcg = fcg.drop_duplicates('canonical')['sum'].value_counts()
sum2can = merged[merged['sum'].map(uniq_sorted) == 1].set_index('sum')['canonical']
alias = {}
for l in E.node2.unique():
    if l in meas.index or l not in fsum.index:
        continue
    sm = fsum[l]
    if uniq_fcg.get(sm, 0) == 1 and sm in sum2can.index:
        alias[l] = sum2can[sm]
E2 = E.copy()
E2['node2m'] = [l if l in meas.index else alias.get(l) for l in E2.node2]
E2 = E2[E2.node2m.notna()].copy()
say('=' * 78)
say('SENSITIVITY: exact name OR unique sum-composition match')
say('=' * 78)
say(f'extra lipids matched by sum composition: {len(alias)}; total lipids {E2.node2.nunique()} / {E.node2.nunique()}; '
    f'edges {len(E2)}; genes {E2.node1.nunique()}')
E2['meas'] = [meas.at[l, f'log2_PC_PP_{s}'] for l, s in zip(E2.node2m, E2.sexkey)]
E2['agree'] = np.where(E2.meas > 0, 'PC', 'PP') == E2.zone
E2s = E2.assign(node2=E2.node2m)
g_sum = report('unsigned, exact + sum-composition matches', E2s, 'agree', unsigned)
say()

# ------------------------------------------------------------ lipid level
say('=' * 78)
say('LIPID level: lipids with an unambiguous inferred zone in a sex')
say('=' * 78)
B = pd.read_csv(os.path.join(F5, 'fcg05/lipid_category_binary_matrix.csv'))
lip_rows = []
for sex, pc, pp in (('male', 'TPC', 'TPP'), ('female', 'OPC', 'OPP')):
    sub = B[(B[pc] + B[pp]) == 1].copy()
    sub['inferred'] = np.where(sub[pc] == 1, 'PC', 'PP')
    sub = sub[sub.lipid.isin(meas.index)]
    sub['meas'] = meas.loc[sub.lipid, f'log2_PC_PP_{sex}'].values
    sub['meas_p'] = meas.loc[sub.lipid, f'p_{sex}'].values
    sub['agree'] = np.where(sub.meas > 0, 'PC', 'PP') == sub.inferred
    pcrate = (sub.meas > 0).mean()
    expct = np.where(sub.inferred == 'PC', pcrate, 1 - pcrate).mean()
    say(f'{sex:6s}: {sub.agree.sum()} / {len(sub)} = {sub.agree.mean():.1%} agree '
        f'(expected from the base rate {expct:.1%}); inferred PC {int((sub.inferred == "PC").sum())}, PP {int((sub.inferred == "PP").sum())}')
    for z in ('PC', 'PP'):
        s2 = sub[sub.inferred == z]
        say(f'    inferred {z}: measured {z} in {s2.agree.sum()}/{len(s2)} = {s2.agree.mean():.1%}')
    ss = sub[(sub.meas.abs() > ZONE_MIN) & (sub.meas_p < 0.05)]
    say(f'    supported measured zonation only: {ss.agree.sum()} / {len(ss)} = '
        f'{(ss.agree.mean() if len(ss) else float("nan")):.1%}')
    sub['sex'] = sex
    lip_rows.append(sub[['sex', 'lipid', 'inferred', 'meas', 'meas_p', 'agree']])
    rows_summary.append(dict(comparison=f'lipid, {sex}', level='lipid', n=len(sub), n_agree=int(sub.agree.sum()),
                             pct_agree=round(100 * sub.agree.mean(), 1), null_mean_pct=round(100 * expct, 1),
                             null_lo_pct=np.nan, null_hi_pct=np.nan, perm_p=np.nan))
say()

# ------------------------------------------------------------ write
g_main.merge(g_sign[['node1', 'n_agree', 'frac_agree', 'gene_agrees']], on='node1', suffixes=('', '_signed'), how='left') \
      .merge(g_supp[['node1', 'n_partners', 'n_agree', 'frac_agree', 'gene_agrees']], on='node1',
             suffixes=('', '_supported'), how='left') \
      .rename(columns={'node1': 'gene'}).to_csv(os.path.join(OUT, 'tier4_gene_zone_agreement.csv'), index=False)
Em.rename(columns={'node1': 'gene', 'node2': 'lipid'})[
    ['gene', 'lipid', 'category', 'sexkey', 'zone', 'correlation', 'meas', 'meas_p', 'meas_zone',
     'supported', 'agree', 'agree_signed']].rename(columns={'sexkey': 'sex', 'zone': 'inferred_zone',
                                                            'meas': 'sorted_log2_PC_PP', 'meas_p': 'sorted_p'}) \
    .to_csv(os.path.join(OUT, 'tier4_edge_zone_agreement.csv'), index=False)
pd.concat(lip_rows).to_csv(os.path.join(OUT, 'tier4_lipid_zone_agreement.csv'), index=False)
merged[['canonical', 'Metabolite name', 'ion_mode', 'Adduct type', 'mean_sample_intensity',
        'log2_PC_PP_male', 'p_male', 'log2_PC_PP_female', 'p_female']] \
    .to_csv(os.path.join(OUT, 'tier4_sorted_merged_zonation.csv'), index=False)
pd.DataFrame(rows_summary).to_csv(os.path.join(OUT, 'tier4_summary.csv'), index=False)
with open(os.path.join(OUT, 'tier4_inferred_vs_sorted_report.txt'), 'w') as fh:
    fh.write('\n'.join(log) + '\n')
