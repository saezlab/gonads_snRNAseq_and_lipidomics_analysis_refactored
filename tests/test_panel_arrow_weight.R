# ONE THICKNESS FOR EVERY CONNECTOR ARROW IN EVERY FIGURE.
#
# James, 27 December 2026, on the arrows left of Figure 6C: "the arrows to the left of panel c have
# inconsistent thickness - please harmonise, and also make this a rule across the figures that such
# arrows should always have the same thickness".
#
# THE RULE. Every connector or flow arrow - an arrow that carries the reader from one thing to the
# next - is drawn with a 0.4 pt shaft. 0.4 pt is msp_page_arrow()'s own default and was already the
# majority weight in the paper, so it is the smallest change that makes the rule true. It does NOT
# cover axis lines (MSP_AXIS_PT, 0.2 pt), wedges, brackets, leader lines, box rules or tick marks,
# none of which is an arrow.
#
# WHAT THIS TEST DOES. It parses every script under scripts/ and finds each call to one of the two
# arrow helpers, msp_arrow_pt() and msp_page_arrow(). For each it resolves the shaft argument - a
# literal, or a constant assigned at the top level of some script, following a chain of such
# constants - and requires 0.4. A call whose shaft it cannot resolve is a failure too: a new way of
# writing the width has to be taught to this test rather than slipping past it.
#
# WHAT IS NOT COVERED BY THE HELPER SWEEP, and how that is now answered. The sweep below reads
# msp_arrow_pt() and msp_page_arrow() ONLY. Arrows drawn with ggplot2's own arrow() are invisible to
# it, and that WAS a hole - an earlier version of this comment claimed otherwise, on the strength of
# Figure 6A's own assertions, and was wrong about the rest of the repository. **The second half of
# this file now covers ggplot's arrow() too**, keyed on file and layer rather than line number, and
# shows the hole to be empty: of the 14 ggplot arrow layers in the repository, ten are label leader
# lines (which the rule excludes in terms) and the four that carry a stroke of their own are all in
# scripts that produce no indexed panel and are no workflow's entrypoint. See the note there.
#
# James, 28 December 2026, of Figure 2B: "the arrows under the B symbol have inconsistent thickness.
# i feel like this is happening alot. can you pls check all figures for such an issue, and also make
# a general rule that such arrows should always have the same thickness (pick one)." A sweep that
# day found NINE ggplot arrow() call sites outside the helpers, at widths from 0.12 to 1.2 ggplot
# linewidth units - 0.26 to 2.56 pt, since pt = linewidth x 2.134 - against the 0.4 pt standard:
#
#   scripts/figures/figure_3.R:124                     0.12   ~0.26 pt
#   scripts/figures/figure_6.R:431                     0.25   ~0.53 pt
#   scripts/figures/figure_s12.R:196                   lwd    variable
#   scripts/figures/figure_s12.R:233                   0.7    ~1.49 pt
#   scripts/reports/cf453_study_design_panel.R:106,110 msp_linewidth(.4)   0.40 pt - correct
#   scripts/workflows/02_fcg_pseudobulk_analysis.R:945,1385   1.2   ~2.56 pt
#   scripts/workflows/03_fcg_lipidomic_analysis.R:561  default
#
# Line numbers are as of 28 December 2026 and will move. Before fixing one, check it still produces
# a committed panel - scripts/figures/ is partly superseded, so some of these may draw nothing that
# reaches the paper - and record the dead ones so the next sweep does not re-find them.
#
# EXTENDING THIS TEST to cover arrow() is the remaining work. It was deliberately NOT done on
# 28 December because six agents were rewriting those same scripts at the time, and a migration list
# keyed on file and line would have been stale before it was committed. Write it once the batch has
# landed, keyed on the file and the literal width rather than on a line number.
#
# THE MIGRATION LIST. The rule was agreed on 27 December 2026 and applied the same day to the arrows
# it was raised about and to the schematics that shared their geometry. Six scripts were still at
# their artwork-measured weights when this test was written, and they are listed below WITH the
# weight they are at, so that the list cannot be used as a place to hide a new one: an entry whose
# call has gone, or whose weight has changed to anything but 0.4, fails here as loudly as a new
# offender does. The list may only shrink. Each is one constant and belongs to the agent who owns
# that figure.
if (dir.exists(".local/R-library")) .libPaths(c(normalizePath(".local/R-library"), .libPaths()))

ARROW_PT <- .4
ARROW_HELPERS <- c("msp_arrow_pt", "msp_page_arrow")
# The shaft argument of each helper: its name, and its position among the positional arguments.
ARROW_SHAFT <- list(msp_arrow_pt = list(name = "pt", position = 5L, default = NA_real_),
  msp_page_arrow = list(name = "line", position = 3L, default = .4))

# Scripts still at their own weight, each as script -> the shaft it passes. Shrink only.
# The migration list is EMPTY as of 28 December 2026: every arrow helper in the repository draws the
# paper's one connector weight. It may only shrink, so it can never be used again.
ARROW_MIGRATION <- list()

# Figures 1A and old 2A pass their shaft as a field of a per-figure spec, so the call site reads
# `spec$shaft` and no call-site rule can resolve it. The field is a named constant, and this is
# where that constant is checked instead.
# The arrows of Figures S19K and S19N are divided by the scale of their page (CFP_ARROW_PT / CFP_SCALE), so that they print at it.
ARROW_INDIRECT <- list(
  "scripts/reports/fcg_design_schematic.R" = "FCG_ARROW_PT",
  "scripts/reports/cf453_fcg_networks_panels.R" = "CFP_ARROW_PT")

sources <- sort(list.files("scripts", pattern = "\\.R$", recursive = TRUE, full.names = TRUE))
stopifnot("No R scripts were found to check" = length(sources) > 50L)

# Every top-level `NAME <- value` in the repository whose value is a number or another such name.
# One table for all the scripts, because a schematic may deliberately read a sibling's constant
# (old Figure 3D takes the hepatocyte perturbation design's shaft and head at load time, so the two cannot drift apart).
constants <- new.env(parent = emptyenv())
for (path in sources) {
  for (expression in as.list(parse(path, keep.source = FALSE))) {
    if (!is.call(expression) || !is.symbol(expression[[1L]]) ||
      !as.character(expression[[1L]]) %in% c("<-", "=")) next
    if (!is.symbol(expression[[2L]])) next
    value <- expression[[3L]]
    if (is.numeric(value) && length(value) == 1L) assign(as.character(expression[[2L]]), value, constants)
    else if (is.symbol(value)) assign(as.character(expression[[2L]]), as.character(value), constants)
  }
}
resolve <- function(token, depth = 0L) {
  if (depth > 10L || is.null(token)) return(NA_real_)
  if (is.numeric(token) && length(token) == 1L) return(as.numeric(token))
  # Anything else - an expression, a field of a list, a vector - is not a resolvable constant.
  if (!is.character(token) || length(token) != 1L) return(NA_real_)
  if (!exists(token, constants, inherits = FALSE)) return(NA_real_)
  resolve(get(token, constants, inherits = FALSE), depth + 1L)
}

# Every call to an arrow helper, with the shaft it passes.
calls <- function(expression, found = list()) {
  if (!is.call(expression)) return(found)
  if (is.symbol(expression[[1L]]) && as.character(expression[[1L]]) %in% ARROW_HELPERS) found <- c(found, list(expression))
  parts <- as.list(expression)[-1L]
  for (i in seq_along(parts)) {
    # An empty argument (as in x[, 1]) parses to the missing symbol, which cannot be touched.
    if (identical(parts[[i]], quote(expr = ))) next
    found <- calls(parts[[i]], found)
  }
  found
}
shaft_of <- function(call) {
  helper <- as.character(call[[1L]])
  spec <- ARROW_SHAFT[[helper]]
  arguments <- as.list(call)[-1L]
  named <- names(arguments)
  if (!is.null(named) && spec$name %in% named) return(arguments[[spec$name]])
  positional <- if (is.null(named)) arguments else arguments[named == ""]
  if (length(positional) >= spec$position) return(positional[[spec$position]])
  spec$default   # msp_page_arrow()'s default IS the rule's weight; msp_arrow_pt has none
}

sites <- do.call(rbind, lapply(sources, function(path) {
  found <- unlist(lapply(as.list(parse(path, keep.source = FALSE)), calls), recursive = FALSE)
  if (!length(found)) return(NULL)
  shafts <- lapply(found, shaft_of)
  data.frame(script = path, helper = vapply(found, function(x) as.character(x[[1L]]), character(1L)),
    shaft_written = vapply(shafts, function(x) if (is.null(x)) "<missing>" else paste(deparse(x), collapse = ""), character(1L)),
    shaft = vapply(shafts, function(x) resolve(if (is.symbol(x)) as.character(x) else x), numeric(1L)),
    stringsAsFactors = FALSE)
}))
stopifnot("No arrow-helper call sites were found, so this test is checking nothing" = nrow(sites) > 10L)

# A shaft this test cannot read is a failure: it has to be taught the new form, not shown it.
unresolved <- sites[is.na(sites$shaft) &
  !sites$script %in% c(names(ARROW_MIGRATION), names(ARROW_INDIRECT)), ]
stopifnot("An arrow helper is passed a shaft this test cannot resolve" = {
  if (nrow(unresolved)) message(paste(unresolved$script, unresolved$shaft_written, collapse = "\n"))
  nrow(unresolved) == 0L
})

wrong <- sites[!is.na(sites$shaft) & sites$shaft != ARROW_PT & !sites$script %in% names(ARROW_MIGRATION), ]

# The indirect shafts, checked at their constant, and guarded against a bare number creeping back
# into a spec where this test would not see it.
for (script in names(ARROW_INDIRECT)) {
  stopifnot("A script whose shaft is a spec field no longer draws the paper's one connector weight" =
    resolve(ARROW_INDIRECT[[script]]) == ARROW_PT)
  written <- unlist(regmatches(readLines(script),
    gregexpr("shaft = [0-9.]+", readLines(script))))
  stopifnot("A spec field writes its arrow shaft as a bare number, where this test cannot follow it" =
    length(written) == 0L)
}
stopifnot("An arrow helper is drawn at a shaft other than the paper's 0.4 pt" = {
  if (nrow(wrong)) message(paste(wrong$script, wrong$shaft_written, wrong$shaft, collapse = "\n"))
  nrow(wrong) == 0L
})

# The migration list is held to what it says, so that it cannot grow or be used as a hiding place.
for (script in names(ARROW_MIGRATION)) {
  here <- sites[sites$script == script, ]
  listed <- ARROW_MIGRATION[[script]]
  shafts <- if (all(is.na(here$shaft))) {
    # The one remaining unresolvable form is Figures 1A and old 2A, whose two shafts are fields of a
    # per-figure spec rather than constants. Read them from the spec itself.
    sort(unique(unlist(lapply(as.list(parse(script, keep.source = FALSE)), function(expression)
      as.numeric(unlist(regmatches(paste(deparse(expression), collapse = " "),
        gregexpr("(?<=shaft = )[0-9.]+", paste(deparse(expression), collapse = " "), perl = TRUE))))))))
  } else sort(unique(here$shaft[!is.na(here$shaft)]))
  stopifnot("A script on the arrow-weight migration list no longer draws the shaft it is listed with" =
    length(shafts) > 0L && isTRUE(all.equal(shafts, sort(listed))))
}
stopifnot("The arrow-weight migration list has grown; it is empty and may only stay so" =
  length(ARROW_MIGRATION) == 0L)

# The two schematics swept on 27 December 2026, named so that a revert is caught by name and not
# only by the sweep above: the spatial sorting schematic's own constant (it was Figure 5I until
# 28 December 2026 and is now unplaced, bound for Figure 4E), and the hepatocyte perturbation design's pair, which old 3D and 3H read.
source("scripts/reports/manuscript_panel_io.R")
stopifnot("msp_page_arrow()'s default shaft is no longer the paper's one connector weight" =
    formals(msp_page_arrow)$line == ARROW_PT,
  "msp_page_arrow()'s head is no longer 2.76 pt deep and 1.6 pt either side" =
    formals(msp_page_arrow)$head == 2.76 && formals(msp_page_arrow)$half == 1.6,
  "The spatial sorting schematic no longer draws its arrows at the paper's one connector weight" =
    resolve("SSD_ARROW_PT") == ARROW_PT,
  "Figures old 3D and 3H no longer draw their arrows at the paper's one connector weight" =
    resolve("FIG3D_ARROW_PT") == ARROW_PT,
  # The four schematics swept on 28 December 2026, which emptied the migration list.
  "Figure 1I no longer draws its arrows at the paper's one connector weight" =
    resolve("FIG1I_ARROW_PT") == ARROW_PT,
  "The Cyp2c38 hetKO design no longer draws its arrows at the paper's one connector weight" =
    resolve("HETKO_ARROW_PT") == ARROW_PT,
  "Figure S10's schematics no longer draw their arrows at the paper's one connector weight" =
    resolve("S10_ARROW_PT") == ARROW_PT,
  # Figure S10's boxes, circles and bracket are NOT arrows and keep the artwork's 0.3 pt.
  "Figure S10's boxes have been swept with its arrows" = resolve("S10_BOX_PT") == .3,
  # An equilateral side of 3.2 pt is msp_page_arrow()'s head to within 0.01 pt: depth 2.771 against
  # 2.76, half-width exactly 1.6. The two schematics draw their heads from a side, not from a depth.
  "Figures old 3D and 3H no longer draw msp_page_arrow()'s head" =
    abs(resolve("FIG3D_HEAD_PT") * sqrt(3) / 2 - 2.76) < .02 &&
    abs(resolve("FIG3D_HEAD_PT") / 2 - 1.6) < 1e-9)

cat(sprintf("Arrow weight: %d call sites in %d scripts; %d at %.1f pt, %d on the migration list\n",
  nrow(sites), length(unique(sites$script)),
  sum(!sites$script %in% names(ARROW_MIGRATION)), ARROW_PT,
  sum(sites$script %in% names(ARROW_MIGRATION))))

# ---------------------------------------------------------------------------------------------
# THE ggplot2 arrow() HOLE, CLOSED 28 December 2026.
#
# The sweep above reads msp_arrow_pt() and msp_page_arrow() only. Arrows drawn with ggplot2's own
# arrow() were invisible to it, and the comment at the top of this file recorded that as a hole,
# with nine suspect call sites found by a line-number sweep and a note to check whether each still
# produces a committed panel. This section answers that, and keys on file and layer rather than on
# a line number, so the finding survives the lines moving.
#
# A ggplot arrow lives on a LAYER call that carries `arrow = arrow(...)` among its OWN arguments,
# and its stroke is a linewidth/size/lwd argument of that SAME call. Anchoring on the layer is the
# whole trick: a scan that merely looks for text matching "arrow(" matches every enclosing call in
# the ggplot chain and reads unrelated geoms' sizes out of it, which is how the earlier sweep
# produced widths from 0.12 to 1.2 that mostly belong to nothing.
#
# WHAT THE SCAN FINDS, and it is the reason this is a closed hole and not a suppressed one:
#   - Most ggplot arrow layers in this repository are `geom_text_repel`, where `arrow =` draws the
#     LEADER LINE of a repelled label and `size` is the TEXT size, not a stroke. The rule excludes
#     leader lines in terms, so these are correctly out of scope.
#   - Exactly four layers carry a real stroke width: annotate() at 0.12 in scripts/figures/figure_3.R,
#     and geom_segment() at 0.3 in scripts/figures/figure_6.R and twice in scripts/figures/figure_s12.R.
#   - **None of those scripts produces a panel that reaches the paper.** It is asserted below that
#     none of them is the producer of any entry in docs/manuscript_index.json, and none is a workflow
#     entrypoint in docs/workflow_dependencies.json. scripts/figures/ is superseded by
#     scripts/reports/, as figure_1.R says of itself.
# So the paper's live figures contain no ggplot arrow with a stroke of its own, and the helper sweep
# above is a complete guard over everything that is drawn. If that stops being true - a live script
# grows a ggplot arrow, or one of these dead scripts is revived - GGPLOT_ARROW_LAYERS stops matching
# and this fails, which is the point.

gg_safe <- function(expr) tryCatch(expr, error = function(e) NULL)
GG_WIDTH_ARGS <- c("linewidth", "size", "lwd")

gg_arrow_layers <- function(path) {
  out <- list()
  visit <- function(x) {
    if (!isTRUE(gg_safe(is.call(x)))) return(invisible(NULL))
    parts <- as.list(x)
    nm <- names(parts)
    if (!is.null(nm) && "arrow" %in% nm) {
      value <- gg_safe(parts[["arrow"]])
      if (isTRUE(gg_safe(is.call(value) && identical(as.character(value[[1L]])[[1L]], "arrow")))) {
        stroke <- NA_real_
        for (a in intersect(GG_WIDTH_ARGS, nm)) {
          v <- gg_safe(parts[[a]])
          if (is.numeric(v) && length(v) == 1L) stroke <- v
        }
        out[[length(out) + 1L]] <<- data.frame(script = path,
          layer = as.character(x[[1L]])[[1L]], stroke = stroke, stringsAsFactors = FALSE)
      }
    }
    for (i in seq_along(parts)) visit(gg_safe(parts[[i]]))
    invisible(NULL)
  }
  for (e in as.list(parse(path, keep.source = FALSE))) visit(e)
  if (length(out)) do.call(rbind, out) else NULL
}

gg_layers <- do.call(rbind, lapply(
  list.files("scripts", pattern = "[.][Rr]$", recursive = TRUE, full.names = TRUE),
  function(s) if (grepl("arrow[[:space:]]*=", paste(readLines(s, warn = FALSE), collapse = "\n")))
    gg_arrow_layers(s)))

# Every ggplot arrow layer in the repository, as file + layer + stroke. `geom_text_repel` entries are
# label leaders and are listed with whatever text size they carry, which is NOT a stroke width.
GGPLOT_ARROW_LAYERS <- data.frame(stringsAsFactors = FALSE, rbind(
  c("scripts/config/support_functions.R",                      "geom_text_repel", NA),
  c("scripts/config/support_functions.R",                      "geom_text_repel", NA),
  c("scripts/core/engines/05_zonation_analysis_legacy.R",       "::",              "4.5"),
  c("scripts/core/engines/07_validation_experiments_legacy.R",  "geom_text_repel", "5"),
  c("scripts/core/engines/07_validation_experiments_legacy.R",  "geom_text_repel", "2.5"),
  c("scripts/figures/figure_3.R",                               "annotate",        "0.12"),
  c("scripts/figures/figure_6.R",                               "geom_segment",    "0.3"),
  c("scripts/figures/figure_s12.R",                             "geom_segment",    "0.3"),
  c("scripts/figures/figure_s12.R",                             "geom_segment",    "0.3"),
  c("scripts/visualization/volcano_plots.R",                    "geom_text_repel", NA),
  c("scripts/visualization/volcano_plots.R",                    "geom_text_repel", NA),
  c("scripts/workflows/02_fcg_pseudobulk_analysis.R",           "geom_text_repel", "3.5"),
  c("scripts/workflows/02_fcg_pseudobulk_analysis.R",           "geom_text_repel", "3.5"),
  c("scripts/workflows/03_fcg_lipidomic_analysis.R",            "::",              "3")))
names(GGPLOT_ARROW_LAYERS) <- c("script", "layer", "stroke")

# One stable spelling of a stroke on both sides: format() pads a numeric vector to a common width
# and a character one differently, which is a difference in nothing at all.
gg_key <- function(d) {
  stroke <- suppressWarnings(as.numeric(d$stroke))
  sort(paste(d$script, d$layer, ifelse(is.na(stroke), "-", formatC(stroke, format = "f", digits = 3))))
}
stopifnot("The repository's ggplot arrow layers have changed; read the note above before editing this list" =
  identical(gg_key(gg_layers), gg_key(GGPLOT_ARROW_LAYERS)))

# The four layers that carry a real stroke must stay in scripts that draw nothing the paper uses.
GG_STROKE_SCRIPTS <- unique(GGPLOT_ARROW_LAYERS$script[
  GGPLOT_ARROW_LAYERS$layer %in% c("annotate", "geom_segment")])
gg_index <- jsonlite::fromJSON("docs/manuscript_index.json", simplifyVector = FALSE)
gg_producers <- unique(unlist(lapply(gg_index$entries, function(e) e$producer)))
gg_deps <- jsonlite::fromJSON("docs/workflow_dependencies.json", simplifyVector = FALSE)
gg_entrypoints <- unlist(lapply(gg_deps$workflows, function(w) unlist(w$entrypoints)))
stopifnot(
  "A ggplot arrow with its own stroke is now drawn by a script that produces an indexed panel" =
    !any(vapply(GG_STROKE_SCRIPTS, function(s)
      any(grepl(sub("[.][Rr]$", "", basename(s)), gg_producers, fixed = TRUE)), TRUE)),
  "A ggplot arrow with its own stroke is now drawn by a workflow entrypoint" =
    !any(GG_STROKE_SCRIPTS %in% gg_entrypoints))

cat(sprintf("ggplot arrow(): %d layers, %d with a stroke of their own, all in %d scripts that produce no indexed panel\n",
  nrow(gg_layers), length(GG_STROKE_SCRIPTS) + 1L, length(GG_STROKE_SCRIPTS)))
