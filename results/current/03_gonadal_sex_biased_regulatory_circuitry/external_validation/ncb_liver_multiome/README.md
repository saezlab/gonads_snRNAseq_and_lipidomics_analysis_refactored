# Figure 3 TF layer versus an independent chromatin-informed regulon atlas

External reference: Sarker et al. 2026 Nat Cell Biol (doi:10.1038/s41556-026-02138-w), CC BY 4.0.
Their hepatocyte eRegulons: 80 TFs, of which 54 were also scored in our hepatocytes.
Ours: 367 TFs scored by decoupleR ULM; the Figure 3 layer is the 51 with |activity| > 2.

Enrichment: 14 of 51 (27.5%) strong TFs have a hepatocyte eRegulon, versus 40 of 316 (12.7%) of the rest.
  Fisher odds ratio 2.60 (95% CI 1.19-5.46), p = 0.00971.
  |activity| median 1.23 with an eRegulon versus 0.79 without (Wilcoxon p = 0.00172).

Regulon size is a genuine confound: a TF with many annotated targets is easier to detect in
both studies (log target count in the logistic model, p = 2.51e-05). The enrichment survives it:
  strong TF, adjusted log odds 0.88, p = 0.0175; likelihood-ratio p = 0.0221.
  size-matched permutation (10000 draws): observed 14, null mean 6.9, p = 0.0024.

Target-set agreement for the 14 shared TFs: 62 shared targets against 12.5 expected;
  6 of 14 TFs individually significant at FDR < 0.05 (Ppara, Nr1i2, Foxo3, Nfe2l2, Esr1, Nr1i3).

Caveats to carry into the manuscript:
  - Their mice are gonadally intact, so nothing here speaks to the gonadal/chromosomal
    split; this supports the TF layer, not the FCG design.
  - Ar and Esr1, the terminal nodes of the Figure 3 lipid-to-TF route, have 0 and 2
    shared targets respectively; both regulons are small in each study, so the target-level
    test is underpowered for exactly those two nodes and must not be reported as support.
  - Only eRegulon identity and membership are used. Their per-sex specificity scores are
    computed within sex across ages and cannot give a male-versus-female contrast.

Files: summary.csv (all statistics), tf_layer_vs_ncb_eregulons.csv (per TF),
shared_tf_target_overlap.csv (per shared TF target overlap).
