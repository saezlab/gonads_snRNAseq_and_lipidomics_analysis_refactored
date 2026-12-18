# One lipid-class vocabulary for every lipidomics cohort (FCG, GDX, WD, CF453, Cyp2c38 KO, in vitro).
#
# The FCG lipidome (Figures 1-5) is the reference. Exports the facility curated later annotate species types that
# the FCG export does not: FAHFA, TG estolides (TG ...;O(FA ...)) and SM with an esterified acyl chain (SM_3O).
# Every species is kept. Each is assigned to the FCG class that covers it: FAHFA to FA (the FCG export annotates
# comparable long, odd-total features such as FA 34:1 as FA), TG estolides to TG and SM_3O to SM (the class prefix
# already does this). The CoQ homologues CoQ8, CoQ9 and CoQ10 form one class, CoQ.
# Class-level summaries report a class only when it has at least lipid_class_min_species species in that cohort,
# the threshold of the FCG class enrichment (Workflow 03).
#
# Input: canonical labels "CLASS(structure)" from wp1_canonical_lipid(), or plain FCG column names. Base R only.

lipid_class_min_species <- 5L

harmonised_lipid_class <- function(lipid) {
  cls <- sub("\\(.*$", "", as.character(lipid))
  cls <- sub("[[:space:]].*$", "", cls)
  cls[cls == "FAHFA"] <- "FA"
  cls[grepl("^CoQ[0-9]+$", cls)] <- "CoQ"
  cls
}
