#' Barcode-gap figure from a CaliTax model
#'
#' Draws, for the two lowest ranks (usually genus and species), how similar
#' each reference sequence is to its nearest relative in the same taxon and in
#' a different taxon. The distributions come from the training search in
#' [fit_calitax()], so no extra search is needed:
#'
#' * same taxon: for species, the nearest other sequence of the same species;
#'   for genus, the nearest sequence from a different species of the same
#'   genus;
#' * different taxon: the nearest sequence once the whole taxon is hidden.
#'
#' A solid line marks the identity that best separates the two (balanced F1),
#' for reference only: CaliTax decides with its probability model, not this
#' line. If `res` is given, each ASV's best-hit identity is drawn as a tick
#' below each panel, in rows by the rank it was named to.
#'
#' Needs the suggested packages 'ggplot2' and 'ragg'.
#'
#' @param model A `calitax_model` from [fit_calitax()].
#' @param res Optional result of [classify_calitax()].
#' @param file PNG file to write.
#' @param reference Name of the reference, for the caption.
#' @return The PNG path, or `NULL` if 'ggplot2' or 'ragg' is not installed.
#' @export
#' @examples
#' \donttest{
#' ref <- system.file("extdata", "example_reference.fasta", package = "CaliTax")
#' if (requireNamespace("DECIPHER", quietly = TRUE) &&
#'     requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("ragg", quietly = TRUE)) {
#'   model <- fit_calitax(ref, threads = 1, verbose = FALSE)
#'   png <- calitax_gap_figure(model, file = tempfile(fileext = ".png"))
#' }
#' }
calitax_gap_figure <- function(model, res = NULL, file = tempfile(fileext = ".png"),
                               reference = "the reference") {
  for (p in c("ggplot2", "ragg")) if (!requireNamespace(p, quietly = TRUE)) return(NULL)
  tr <- model$training
  rk2 <- tail(model$settings$ranks, 2L)            # e.g. genus, species
  pick <- function(rk, type) tr$d1[tr$rank == rk & tr$type == type & (type == "novel" | tr$correct)]
  within_type <- c("present_child_removed", "present"); names(within_type) <- rk2
  if (!length(pick(rk2[1], "present_child_removed"))) within_type[1] <- "present"
  gap <- do.call(rbind, lapply(rk2, function(rk) rbind(
    data.frame(rank = rk, case = "within",  id = pick(rk, within_type[[rk]])),
    data.frame(rank = rk, case = "between", id = pick(rk, "novel")))))
  if (!nrow(gap)) return(NULL)
  lab <- setNames(tools::toTitleCase(rk2), rk2)
  learn_cut <- function(w, b) {
    th <- seq(80, 100, by = 0.1)
    tpr <- sapply(th, function(t) mean(w >= t)); fpr <- sapply(th, function(t) mean(b >= t))
    prec <- ifelse(tpr + fpr > 0, tpr / (tpr + fpr), 0)
    f1 <- ifelse(prec + tpr > 0, 2 * prec * tpr / (prec + tpr), 0)
    i <- which.max(f1); data.frame(cut = th[i], fpr = fpr[i], fnr = 1 - tpr[i])
  }
  cuts <- do.call(rbind, lapply(rk2, function(rk) cbind(rank = rk,
    learn_cut(gap$id[gap$rank == rk & gap$case == "within"], gap$id[gap$rank == rk & gap$case == "between"]))))
  case_lab <- c(within = "Nearest relative in the same taxon", between = "Nearest relative in a different taxon")
  gap <- gap[gap$id >= 80, ]
  gap$rank_f <- factor(lab[gap$rank], lab); gap$case_f <- factor(case_lab[gap$case], case_lab)
  cuts$rank_f <- factor(lab[cuts$rank], lab)
  peak <- sapply(levels(gap$rank_f), function(rf) max(sapply(case_lab, function(cl) {
    v <- gap$id[gap$rank_f == rf & gap$case_f == cl]
    if (length(v) < 2) 0 else max(stats::density(v, adjust = 1.3, from = 80, to = 100)$y) })))
  cuts$ytop <- peak[as.character(cuts$rank_f)]
  cuts$label <- sprintf("Learned cut-off %.1f%%", cuts$cut)
  cuts$err <- sprintf("%.0f%% of other-%s neighbours are above it\n%.0f%% of same-%s neighbours are below it",
                      100 * cuts$fpr, cuts$rank, 100 * cuts$fnr, cuts$rank)
  ink <- "#0b0b0b"; ink2 <- "#52514e"; muted <- "#898781"; surface <- "#fcfcfb"
  font <- if (.Platform$OS.type == "windows") "Segoe UI" else "sans"
  p <- ggplot2::ggplot(gap, ggplot2::aes(id, fill = case_f, colour = case_f)) +
    ggplot2::geom_density(alpha = 0.35, linewidth = 0.6, adjust = 1.3, bounds = c(80, 100)) +
    ggplot2::geom_segment(data = cuts, ggplot2::aes(x = cut, xend = cut, y = 0, yend = ytop * 1.05), inherit.aes = FALSE,
                 colour = ink, linewidth = 0.7) +
    ggplot2::geom_text(data = cuts, ggplot2::aes(x = 80.4, y = ytop * 1.02, label = label), inherit.aes = FALSE,
              hjust = 0, vjust = 1, size = 3.3, fontface = "bold", colour = ink, family = font) +
    ggplot2::geom_text(data = cuts, ggplot2::aes(x = 80.4, y = ytop * 0.86, label = err), inherit.aes = FALSE,
              hjust = 0, vjust = 1, size = 2.9, colour = ink2, family = font, lineheight = 1.05) +
    ggplot2::facet_wrap(~rank_f, ncol = 1, scales = "free_y") +
    ggplot2::scale_fill_manual(values = c("#2a78d6", "#eb6834")) +
    ggplot2::scale_colour_manual(values = c("#2a78d6", "#eb6834")) +
    ggplot2::scale_x_continuous(breaks = seq(80, 100, 2), limits = c(80, 100), expand = c(0, 0.15)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(if (is.null(res)) 0.08 else 0.02, 0.04))) +
    ggplot2::labs(x = "Identity to nearest relative (%)", y = NULL,
         caption = paste0("From the CaliTax training search of ", reference,
                          ". Solid line: cut-off maximising balanced F1 (for reference; CaliTax uses its ",
                          "probability model, not this line).",
                          if (!is.null(res)) "\nTicks under each panel: best-hit identity of each ASV, in rows by the rank it was named to." else "")) +
    ggplot2::theme_minimal(base_family = font, base_size = 11) +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = surface, colour = NA),
          panel.grid.major = ggplot2::element_line(colour = "#e1e0d9", linewidth = 0.3), panel.grid.minor = ggplot2::element_blank(),
          axis.text = ggplot2::element_text(colour = muted, size = 9), axis.text.y = ggplot2::element_blank(),
          axis.title = ggplot2::element_text(colour = ink2, size = 10),
          plot.caption = ggplot2::element_text(colour = muted, size = 8, hjust = 0),
          strip.text = ggplot2::element_text(colour = ink, size = 11, face = "bold", hjust = 0),
          legend.position = "top", legend.justification = "left", legend.title = ggplot2::element_blank(),
          legend.text = ggplot2::element_text(colour = ink2, size = 9.5),
          panel.spacing = ggplot2::unit(1.6, "lines"), plot.margin = ggplot2::margin(8, 18, 8, 10))
  if (!is.null(res)) {
    # one row of ticks per rank the ASV was named to, under each panel
    rc <- intersect(c("kingdom", "phylum", "class", "order", "family", "genus", "species"), names(res))
    k <- rowSums(!is.na(as.matrix(res[, rc, drop = FALSE])))
    deep <- ifelse(k == 0, "unassigned", rc[pmax(k, 1)])
    lane_names <- c(species = "Named to species", genus = "Genus only", family = "Family or higher only")
    lane <- ifelse(deep == "species", "species", ifelse(deep == "genus", "genus",
                   ifelse(deep == "unassigned", NA, "family")))
    keep <- !is.na(lane) & !is.na(res$best_identity) & res$best_identity >= 80
    lane_i <- match(lane[keep], names(lane_names))
    ticks <- do.call(rbind, lapply(levels(gap$rank_f), function(rf) {
      yt <- peak[[rf]]; step <- 0.11 * yt
      data.frame(rank_f = rf, id = res$best_identity[keep], lane = lane[keep],
                 y0 = -step * lane_i + 0.01 * yt, y1 = -step * (lane_i - 1) - 0.012 * yt)
    }))
    ticks$rank_f <- factor(ticks$rank_f, levels(gap$rank_f))
    lanes <- do.call(rbind, lapply(levels(gap$rank_f), function(rf) {
      yt <- peak[[rf]]; step <- 0.11 * yt
      data.frame(rank_f = rf, lane = names(lane_names), y = -step * (seq_along(lane_names) - 0.5),
                 label = lane_names)
    }))
    lanes$rank_f <- factor(lanes$rank_f, levels(gap$rank_f))
    lanes <- lanes[lanes$lane %in% unique(lane[keep]), ]
    tick_col <- c(species = "#0b0b0b", genus = "#1baf7a", family = "#7a5c00")
    p <- p +
      ggplot2::geom_segment(data = ticks, ggplot2::aes(x = id, xend = id, y = y0, yend = y1, colour = NULL),
                   colour = tick_col[ticks$lane], linewidth = 0.45, alpha = 0.8, inherit.aes = FALSE) +
      ggplot2::geom_segment(data = lanes, ggplot2::aes(x = 80.3, xend = 80.8, y = y, yend = y), colour = tick_col[lanes$lane],
                   linewidth = 1.6, inherit.aes = FALSE, lineend = "round") +
      ggplot2::geom_text(data = lanes, ggplot2::aes(x = 81.1, y = y, label = label), inherit.aes = FALSE, hjust = 0,
                size = 2.8, colour = ink2, family = font)
  }
  ggplot2::ggsave(file, p, width = 9, height = 5.6, dpi = 150, device = ragg::agg_png, bg = surface)
  file
}
