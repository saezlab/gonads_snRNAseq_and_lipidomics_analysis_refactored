# Readers and source tracking for the saved-result manuscript panels.
msp_readers <- function() {
  cache <- new.env(parent = emptyenv())
  hashes <- character()
  panel_paths <- character()
  hash <- function(path) digest::digest(path, file = TRUE, algo = "sha256")
  read <- function(paths, reader, key) {
    paths <- normalizePath(paths, winslash = "/", mustWork = TRUE)
    panel_paths <<- union(panel_paths, paths)
    missing <- setdiff(paths, names(hashes))
    if (length(missing)) hashes[missing] <<- vapply(missing, hash, character(1L))
    id <- paste(c(key, paths), collapse = "\n")
    if (!exists(id, envir = cache, inherits = FALSE)) assign(id, reader(paths), envir = cache)
    get(id, envir = cache, inherits = FALSE)
  }
  list(
    read = read,
    csv = function(path) read(path, function(p) utils::read.csv(p, check.names = FALSE,
      na.strings = c("", "NA"), fileEncoding = "UTF-8-BOM"), "CSV"),
    rdata = function(path, object) read(path, function(p) {
      env <- new.env(parent = emptyenv())
      load(p, envir = env)
      get(object, envir = env, inherits = FALSE)
    }, object),
    sheet = function(path, sheet) read(path, function(p) as.data.frame(readxl::read_excel(p, sheet = sheet)),
      paste("Excel", sheet)),
    panel_paths = function() {
      files <- panel_paths
      panel_paths <<- character()
      files
    },
    hashes = function() {
      stopifnot(identical(unname(hashes), unname(vapply(names(hashes), hash, character(1L)))))
      hashes
    }
  )
}

msp_file_paths <- function(root, sections) {
  section <- function(id, path) file.path(root, sections[[id]], path)
  list(
    lipid = section("01", "lipidomic"), lipid_tables = section("01", "supplementary_tables"),
    rna = section("02", "pseudobulk"),
    xenium = section("02", "xenium/liver4g_Xenium_DGE_results_2024_08_06/DGE_hepatocytes_results.xlsx"),
    # These ids spent part of 20 December 2026 one higher, while a lipid Figure 3 had a section
    # of its own. That figure became supplementary the same evening and the section
    # went with it, so the ids are 03-06 again. The folders these entries read never changed.
    mofa = section("03", "mofa"), mofa_tables = section("03", "supplementary_tables"),
    global = section("03", "in_vitro_validation/fig3fg_matched"),
    vivo = section("03", "cyp2c38_in_vivo/ulm_followup"),
    zone_counts = section("04", "fcg_zonation/Figure4C_gene_counts.csv"),
    zone = section("05", "fcg05"), zonal_validation = section("05", "fcg07"),
    diet = section("06", "cf453_direct_diet/tables/lipid_results.csv"),
    fcg_matrix = "data/metabolomics/fcg_liver_csb126/fcg_liver_csb126_matrix.csv",
    overview = "data/Suppl_Table_1_OverviewData.xlsx", rna_meta = "data/RNA/meta_data_df.csv",
    xenium_panel = "support/FCGL_Xenium_Panel.csv"
  )
}

msp_pca <- function(matrix) {
  stopifnot(!anyDuplicated(colnames(matrix)), ncol(matrix) > 2L)
  fit <- stats::prcomp(t(matrix[stats::complete.cases(matrix), , drop = FALSE]), rank. = 2L)
  list(points = data.frame(sample = row.names(fit$x), fit$x, row.names = NULL),
    variance = data.frame(PC = c("PC1", "PC2"), percent = 100 * fit$sdev[1:2]^2 / sum(fit$sdev^2)))
}

msp_lipid_effects <- function(io, paths, contrast) {
  result <- io$rdata(file.path(paths$lipid, "ttop_full_list.RData"), "ttop_full_list")[[contrast]][[contrast]]
  msp_require(result, c("logFC", "t", "P.Value", "adj.P.Val"), "ID")
  result
}

# 24 December 2026: the column limma calls `logFC` here is NOT a log2 fold change. Workflows 01 and
# 02 fit limma on the Seurat `scale.data` layer, i.e. each gene z-scored across the 215 pseudobulk
# profiles, so the coefficient is a difference of mean z-scores and its unit is a standard deviation
# of that gene across profiles. Checked over all 20,123 genes of the Testes vs Ovaries hepatocyte
# contrast: max |logFC - (mean z of Testes - mean z of Ovaries)| = 1.8e-15. Direction, t and FDR are
# unaffected; magnitude is not comparable with a fold change (Cyp2b9 reads -2.92 here against a
# voom log2FC of -8.30). Panels drawn from this table therefore say "SD units", never "log2FC".
msp_rna_effects <- function(io, paths, contrast) {
  result <- io$rdata(file.path(paths$rna, "ttop_full_list.RData"), "ttop_full_list")[[contrast]][["Hepatocytes"]]
  msp_require(result, c("logFC", "t_Hepatocytes", "P.Value", "adj.P.Val"), "ID")
  result$t <- result$t_Hepatocytes
  result
}

msp_format_p <- function(x, digits = 2) formatC(x, digits = digits, format = "g")

# The curved display gate is the one used by volcano_nice(). The input p or
# q family stays as saved, including for plots restricted to an assay panel.
#
# first_submission draws the volcano as it was assembled under old Figures 2B and 2C in FCGL_Fig2.ai: no headroom
# above the highest point, ticks every five with only nought and the top labelled, the gate solid instead of
# dashed, larger points on a slightly darker grey, a plain "\u2212log10(p-value)" y title and no legend (the two
# group names are set beside the x title on the page). It changes nothing for any other panel. placement is the
# table msp_placed_labels() takes, for a panel whose gene names are set at fixed positions rather than by
# repulsion; without it the names are repelled as before. label_padding is ggrepel's box.padding, raised
# only by a panel whose repelled names would otherwise collide (Figure S1D); the default changes nothing.
msp_volcano <- function(data, x_title, colours, probability = "adj.P.Val", direction = 1,
                        curved = TRUE, labels = 0L, label_ids = NULL, cap = Inf, rotated = FALSE, italic = FALSE,
                        first_submission = FALSE, placement = NULL, label_padding = .18) {
  msp_require(data, c("ID", "logFC", probability), "ID")
  data <- data[is.finite(data$logFC) & is.finite(data[[probability]]), ]
  stopifnot(nrow(data) > 0, all(data[[probability]] >= 0 & data[[probability]] <= 1))
  data$plot_effect <- direction * data$logFC
  data$plot_logp <- pmin(cap, -log10(pmax(data[[probability]], .Machine$double.xmin)))
  x_limit <- max(1, ceiling(max(abs(data$plot_effect))))
  threshold <- -log10(.05)
  minimum <- x_limit / 10
  gate <- function(x) abs(threshold - 1 + abs(x) / (abs(x) - minimum))
  highlighted <- if (curved) abs(data$plot_effect) > minimum & data$plot_logp > gate(data$plot_effect) else
    data[[probability]] < .05
  data$display_group <- ifelse(highlighted, ifelse(data$plot_effect > 0, names(colours)[2L], names(colours)[1L]), "Other")
  best <- head(order(data[[probability]], seq_len(nrow(data))), labels)
  data$labelled <- if (is.null(label_ids)) seq_len(nrow(data)) %in% best & highlighted else data$ID %in% label_ids
  data <- data[order(data$display_group != "Other"), ]
  y_limit <- max(threshold, data$plot_logp) * if (first_submission) 1 else 1.16
  # Plain text with a true minus, as the first submission set it: figure_s1.R gave S1B "-log10(p)" and
  # the 18 December style pass gave Figure 6E "\u2212log10(BH q)" (cf453_revised_figure6_plots.R). Until
  # 24 December 2026 this was plotmath, which cost twice over: R draws a plotmath subscript at 0.7 em, so
  # the "10" of an 8 pt title printed at 5.6 pt, under the paper's 7 pt floor, and it stretches the
  # delimiters to enclose their content, so the two brackets printed at 10 pt, over the 9 pt ceiling.
  # Illustrator also opens plotmath as loose pieces rather than one text object. Neither p nor q is set
  # italic here, because neither 5F nor figure_s1.R italicises it and plain text cannot carry one.
  y_title <- if (probability == "P.Value") "\u2212log10(p)" else "\u2212log10(BH q)"
  # old 2B, old 2C and cell_type_pseudobulk_pca keep the wording of the first submission, with the same true minus.
  if (first_submission) y_title <- if (probability == "P.Value") "\u2212log10(p-value)" else "\u2212log10(BH q-value)"
  p <- ggplot2::ggplot(data, ggplot2::aes(plot_effect, plot_logp))
  if (curved) {
    # The gate reaches the top edge of the plot exactly: its first point is the effect at which it crosses the
    # expanded y limit, so that nothing has to be cut away there.
    top <- y_limit * 1.05
    start <- if (first_submission) minimum * (top - threshold + 1) / (top - threshold) else minimum + .001
    xs <- seq(start, x_limit, length.out = 500L)
    curves <- data.frame(x = c(-rev(xs), xs), y = c(gate(rev(xs)), gate(xs)), side = rep(c("left", "right"), each = length(xs)))
    # The gate is a reference line, so it takes the house rule weight, 0.2 pt (28 December 2026).
    # It was 0.6 pt, a weight the artwork left behind and that this paper uses nowhere else; the
    # eight distinct stroke widths on old Figure 2B's page were how that showed. old 2C and
    # cell_type_pseudobulk_pca are the only other panels that take this branch and move with it.
    gate_line <- if (first_submission) list(linetype = "solid", colour = "black", alpha = .7, linewidth = msp_pt_to_linewidth(.2)) else
      list(linetype = "dashed", colour = "grey46", alpha = 1, linewidth = .22)
    if (!first_submission) curves <- subset(curves, y <= y_limit)
    p <- p + do.call(ggplot2::geom_line, c(list(data = curves, mapping = ggplot2::aes(x, y, group = side),
      inherit.aes = FALSE), gate_line))
  } else {
    p <- p + ggplot2::geom_hline(yintercept = threshold, linetype = "dashed", colour = "grey42", linewidth = .25)
  }
  p <- p + ggplot2::geom_point(ggplot2::aes(colour = display_group),
      size = if (first_submission) 1.284 else .72, stroke = 0) +
    ggplot2::scale_colour_manual(values = c(colours, Other = if (first_submission) "#A6A7AA" else "#BDBDBD"),
      breaks = names(colours), name = NULL) +
    ggplot2::labs(x = x_title, y = y_title) + msp_theme() +
    ggplot2::theme(legend.position = if (first_submission) "none" else "top")
  if (first_submission) {
    # Ticks every fifth of the drawn height and every second unit of effect; only the ends and nought carry a label.
    y_breaks <- seq(0, y_limit, by = y_limit / 5)
    x_breaks <- seq(-2, 2, 2) * (x_limit %/% 2)
    p <- p + ggplot2::scale_y_continuous(breaks = y_breaks, labels = msp_sparse_labels(range(y_breaks))) +
      ggplot2::scale_x_continuous(breaks = seq(min(x_breaks), max(x_breaks), 2), labels = msp_sparse_labels(x_breaks))
  }
  if (any(data$labelled) && is.null(placement)) {
    p <- p + msp_labels(transform(data, display_label = ifelse(labelled, ID, "")),
      ggplot2::aes(plot_effect, plot_logp, label = display_label, colour = display_group), italic = italic,
      size = if (first_submission) 7.5 else 6.5, padding = label_padding)
  } else if (!is.null(placement)) {
    stopifnot(setequal(placement$ID, data$ID[data$labelled]))
    p <- p + msp_placed_labels(transform(data, category = display_group), placement, "ID", "plot_effect", "plot_logp",
      c(colours, Other = "#A6A7AA"), gap = x_limit / 100, size = 7.5,
      # A label leader is a connector, so it takes the paper's one connector weight, 0.4 pt
      # (28 December 2026). It was 0.359 pt, which matched nothing else on the page.
      face = if (italic) "italic" else "plain", line = msp_pt_to_linewidth(.4))
  }
  # Gene names above the top of the plot are part of the design of old 2B and old 2C, so nothing is cut there.
  clip <- if (first_submission) "off" else "on"
  limits <- if (rotated) ggplot2::coord_flip(xlim = c(-x_limit, x_limit), ylim = c(0, y_limit), clip = clip) else
    ggplot2::coord_cartesian(xlim = c(-x_limit, x_limit), ylim = c(0, y_limit), clip = clip)
  list(plot = p + limits, data = data)
}

# Collision-free label placement, as scripts/figures/figure_1.R (and figure_3.R ... figure_6.R)
# place the labelled lipids and genes of their scatter panels. Each label is put near its point so
# that neither the text nor its leader line touches any point, another label, another leader or the
# panel edge; the arrangement with the shortest total leader length wins. Measurement is in inches
# at the final page size with real font metrics, so the plot must be passed at the size it is saved
# at. p: the finished plot without labels; pts: every plotted point (x, y); lab: the points to
# label (x, y, label); seg_pts: the points the leaders must avoid (default: all of them); angles:
# optional list giving, per label, the allowed leader directions in degrees (default every 10), in
# order of preference. Stops if no overlap-free arrangement exists, rather than drawing a collision.
msp_place_labels <- function(p, pts, lab, width, height, fontsize = 18, family = manuscript_panel_font,
                             fontface = "plain", r_in = 0.03, pad_in = 0.04,
                             seg_pad_in = 0.012, n_orders = 20, max_cand = 400,
                             seg_pts = NULL, angles = NULL) {
  tmp <- tempfile(fileext = ".pdf")
  grDevices::cairo_pdf(tmp, width = width, height = height)
  on.exit({
    grDevices::dev.off()
    unlink(tmp)
  })
  print(p)
  grid::grid.force()
  vps <- grid::grid.ls(viewports = TRUE, grobs = FALSE, print = FALSE)$name
  grid::seekViewport(grep("^panel", vps, value = TRUE)[1])
  pw <- grid::convertWidth(grid::unit(1, "npc"), "in", TRUE)
  ph <- grid::convertHeight(grid::unit(1, "npc"), "in", TRUE)
  gp <- grid::gpar(fontfamily = family, fontsize = fontsize, fontface = fontface)
  tw <- sapply(lab$label, function(s) grid::convertWidth(grid::grobWidth(grid::textGrob(s, gp = gp)), "in", TRUE))
  th <- grid::convertHeight(grid::grobHeight(grid::textGrob("Hg(", gp = gp)), "in", TRUE)

  b <- ggplot2::ggplot_build(p)
  xr <- b$layout$panel_params[[1]]$x.range
  yr <- b$layout$panel_params[[1]]$y.range
  X <- function(x) (x - xr[1]) / diff(xr) * pw
  Y <- function(y) (y - yr[1]) / diff(yr) * ph
  P <- unique(round(cbind(X(pts$x), Y(pts$y)), 3))
  S <- if (is.null(seg_pts)) P else unique(round(cbind(X(seg_pts$x), Y(seg_pts$y)), 3))

  seg_pt_dist <- function(a, c, q) {
    v <- c - a; L2 <- sum(v^2)
    t <- if (L2 == 0) 0 else pmax(0, pmin(1, ((q[, 1] - a[1]) * v[1] + (q[, 2] - a[2]) * v[2]) / L2))
    sqrt((q[, 1] - a[1] - t * v[1])^2 + (q[, 2] - a[2] - t * v[2])^2)
  }
  rect_pt_dist <- function(r, q) {
    dx <- pmax(r[1] - q[, 1], 0, q[, 1] - r[2]); dy <- pmax(r[3] - q[, 2], 0, q[, 2] - r[4])
    sqrt(dx^2 + dy^2)
  }
  rects_overlap <- function(r, s) !(r[2] < s[1] || s[2] < r[1] || r[4] < s[3] || s[4] < r[3])
  seg_hits_rect <- function(a, c, r) {
    s <- seq(0, 1, length.out = 80)
    sx <- a[1] + s * (c[1] - a[1]); sy <- a[2] + s * (c[2] - a[2])
    any(sx >= r[1] & sx <= r[2] & sy >= r[3] & sy <= r[4])
  }
  segs_cross <- function(a, b2, c, d) {
    o <- function(p, q, r) sign((q[1] - p[1]) * (r[2] - p[2]) - (q[2] - p[2]) * (r[1] - p[1]))
    o(a, b2, c) != o(a, b2, d) && o(c, d, a) != o(c, d, b2)
  }

  # overlap-free candidate positions for one label (nearest first), ignoring other labels
  candidates <- function(k) {
    a <- c(X(lab$x[k]), Y(lab$y[k]))
    near <- sqrt((S[, 1] - a[1])^2 + (S[, 2] - a[2])^2) < 2.2 * r_in
    others <- S[!near, , drop = FALSE]
    out <- list()
    for (d in seq(0.15, 3, by = 0.04)) {
      for (ang in (if (is.null(angles)) seq(0, 350, by = 10) else angles[[k]]) * pi / 180) {
        u <- c(cos(ang), sin(ang))
        c0 <- a + d * u
        right <- u[1] >= -1e-9
        r <- c(if (right) c0[1] else c0[1] - tw[k], if (right) c0[1] + tw[k] else c0[1], c0[2] - th / 2, c0[2] + th / 2)
        rp <- r + c(-1, 1, -1, 1) * pad_in
        if (rp[1] < 0 || rp[2] > pw || rp[3] < 0 || rp[4] > ph) next
        if (any(rect_pt_dist(rp, P) < r_in)) next
        s0 <- a + 2.2 * r_in * u
        if (any(seg_pt_dist(s0, c0, others) < r_in + seg_pad_in)) next
        out[[length(out) + 1]] <- list(s0 = a + r_in * u, c0 = c0, r = rp, d = d, hjust = if (right) 0 else 1)
        if (length(out) >= max_cand) return(out)
      }
    }
    out
  }
  cand <- lapply(seq_len(nrow(lab)), candidates)
  empty <- which(lengths(cand) == 0)
  if (length(empty)) stop("No overlap-free position for label ", paste(lab$label[empty], collapse = ", "))

  fits <- function(cd, placed) {
    for (q in placed) {
      if (rects_overlap(cd$r, q$r) || seg_hits_rect(cd$s0, cd$c0, q$r) || seg_hits_rect(q$s0, q$c0, cd$r) ||
        segs_cross(cd$s0, cd$c0, q$s0, q$c0)) {
        return(FALSE)
      }
    }
    TRUE
  }
  set.seed(1)
  orders <- unique(c(
    list(seq_len(nrow(lab)), order(lengths(cand))),
    replicate(n_orders, sample(nrow(lab)), simplify = FALSE)
  ))
  best <- NULL
  for (ord in orders) {
    placed <- list()
    for (k in ord) {
      hit <- Find(function(cd) fits(cd, placed), cand[[k]])
      if (is.null(hit)) break
      placed[[as.character(k)]] <- hit
    }
    if (length(placed) == nrow(lab)) {
      total <- sum(sapply(placed, `[[`, "d"))
      if (is.null(best) || total < best$total) best <- list(placed = placed, total = total)
    }
  }
  if (is.null(best)) stop("No overlap-free arrangement for labels: ", paste(lab$label, collapse = ", "))

  do.call(rbind, lapply(seq_len(nrow(lab)), function(k) {
    q <- best$placed[[as.character(k)]]
    gap <- 0.03 * (if (q$hjust == 0) 1 else -1)
    data.frame(
      label = lab$label[k],
      x = xr[1] + q$s0[1] / pw * diff(xr), y = yr[1] + q$s0[2] / ph * diff(yr),
      lx = xr[1] + q$c0[1] / pw * diff(xr), ly = yr[1] + q$c0[2] / ph * diff(yr),
      sx = xr[1] + (q$c0[1] - gap) / pw * diff(xr), hjust = q$hjust
    )
  }))
}
