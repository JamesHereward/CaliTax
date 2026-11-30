# Fitting the per-rank probability models

# Candidate taxon at rank r from one query's hits, with its identity (d1) and
# margin over the best hit from any other taxon. Returns taxon = NA when the
# near-best hits tie or don't agree.
.predict_rank <- function(subj, idv, ref_tax, r, near_best, consensus, censor, cap_margin = 15) {
  if (!length(subj)) return(NULL)
  t_all <- ref_tax[subj, r]
  near <- idv >= (idv[1L] - near_best)
  t_near <- t_all[near]
  id_near <- idv[near]

  valid_n <- !is.na(t_near)
  if (!any(valid_n)) return(list(taxon = NA_character_, d1 = idv[1L], margin = NA_real_, n_ties = 0L))

  tx_max <- tapply(id_near[valid_n], t_near[valid_n], max)
  tx_cnt <- table(t_near[valid_n])
  n_ties <- length(tx_max)

  # Top taxon by best identity, then by number of near-best hits
  ord_tx <- order(-as.numeric(tx_max), -as.integer(tx_cnt[names(tx_max)]))
  top <- names(tx_max)[ord_tx[1L]]
  top_id <- unname(tx_max[top])

  if (n_ties > 1L) {
    runner_id <- unname(tx_max[names(tx_max)[ord_tx[2L]]])
    # an exact tie is ambiguous, whatever the sequence counts
    if (abs(top_id - runner_id) < 1e-9) {
      return(list(taxon = NA_character_, d1 = top_id, margin = 0, n_ties = n_ties))
    }
    # otherwise the top taxon needs `consensus` of the near-best hits
    if (as.integer(tx_cnt[top]) / sum(near) < consensus) {
      return(list(taxon = NA_character_, d1 = top_id, margin = top_id - runner_id, n_ties = n_ties))
    }
  }

  is_top <- !is.na(t_all) & t_all == top
  other  <- !is.na(t_all) & t_all != top
  d1 <- max(idv[is_top])
  d2 <- if (any(other)) max(idv[other]) else censor
  margin <- min(max(0, d1 - d2), cap_margin)
  list(taxon = top, d1 = d1, margin = margin, n_ties = n_ties)
}

.prob_from_fit <- function(fit, d1, margin) {
  fr <- fit$feature_range
  nd <- data.frame(
    d1 = pmin(pmax(d1, fr$d1[1L]), fr$d1[2L]),
    margin = pmin(pmax(margin, fr$margin[1L]), fr$margin[2L])
  )
  as.numeric(predict(fit, nd, type = "response"))
}

# Spline logistic model; falls back from 3 to 2 df to linear until the
# probability rises with identity.
.fit_monotone_glm <- function(d, verbose = FALSE, rk = "") {
  med_m <- median(d$margin, na.rm = TRUE)
  d1_grid <- seq(quantile(d$d1, 0.05), max(d$d1), length.out = 25)
  formulas <- list(
    ns3    = correct ~ splines::ns(d1, df = 3) + splines::ns(margin, df = 3),
    ns2    = correct ~ splines::ns(d1, df = 2) + splines::ns(margin, df = 2),
    linear = correct ~ d1 + margin
  )
  fit <- NULL
  for (nm in names(formulas)) {
    fit <- tryCatch(
      suppressWarnings(glm(formulas[[nm]], family = quasibinomial(), data = d, weights = d$w)),
      error = function(e) NULL
    )
    if (is.null(fit) || any(!is.finite(coef(fit)))) next
    fit$feature_range <- list(d1 = range(d$d1), margin = range(d$margin))
    fit$model_form <- nm
    p_grid <- .prob_from_fit(fit, d1_grid, rep(med_m, length(d1_grid)))
    if (all(diff(p_grid) >= -0.01) || nm == "linear") {
      if (verbose && nm != "ns3") {
        message(sprintf("  [%s] used the '%s' model so probability rises with identity.", rk, nm))
      }
      return(fit)
    }
  }
  fit
}

#' Fit CaliTax models to a reference database
#'
#' Learns, for each rank, the probability that a nearest-neighbour call is
#' correct, from the reference database itself.
#'
#' A sample of reference sequences (at most `max_per_leaf` per species,
#' distinct sequences first) is searched against the reference. For each
#' sampled sequence and rank, three kinds of training case are made from its
#' hits:
#'
#' * **present**: the sequence itself is hidden, so its taxon is still
#'   represented by other sequences;
#' * **present, child removed** (ranks above species): its whole species is
#'   hidden, so the genus model learns what a missing species in a known genus
#'   looks like;
#' * **novel**: its whole taxon at that rank is hidden.
#'
#' For each case the candidate taxon is the one the near-best hits (within
#' `near_best` points of the top hit) agree on, and two features are measured:
#' `d1`, the identity to the best hit of that taxon, and `margin`, how far `d1`
#' is above the best hit from any other taxon. A logistic model of
#' P(correct | d1, margin), with natural splines, is fitted for each rank that
#' has enough cases. Novel cases are weighted to make up `prior_novel` of the
#' total.
#'
#' A `scope_floor` is also learned: the identity below which an ASV is treated
#' as outside the reference group (1st percentile of within-taxon identity at
#' the highest modelled rank, minus 2 points, and at least 75%).
#'
#' @param ref_seqs Reference sequences: a FASTA path or `DNAStringSet`. Headers
#'   carry the taxonomy in SINTAX format, dada2 `assignTaxonomy()` format, or
#'   as an ID followed by the taxonomy (see [parse_and_clean_taxonomy()]).
#' @param ref_taxonomy Optional taxonomy instead of the headers: a character
#'   vector of headers, or a matrix with one column per rank.
#' @param ranks Optional rank names to use, in order. `NULL` uses every rank
#'   found. For dada2-format headers, the names of the levels (default
#'   `kingdom` to `species`).
#' @param ref_format Header format: `"auto"` (detect), `"sintax"`, `"dada2"`
#'   or `"id_taxonomy"`.
#' @param gated_ranks Ranks to fit probability models for (default: all).
#' @param n_sample Maximum number of reference sequences used as training
#'   queries.
#' @param max_per_leaf Maximum sequences per species in the training search,
#'   so abundant species don't fill the candidate list.
#' @param prior_novel Expected share of ASVs whose taxon is missing from the
#'   reference. Higher values make CaliTax more cautious.
#' @param near_best Hits within this many identity points of the top hit count
#'   as near-best.
#' @param consensus Share of near-best hits that must belong to the top taxon
#'   when another taxon is also near-best.
#' @param cap_margin Margins are capped at this value.
#' @param max_candidates Maximum hits kept per query.
#' @param min_identity Minimum percent identity for a hit.
#' @param min_qcov Minimum query coverage (percent) for a hit.
#' @param fix_case Merge case variants of taxon names (see
#'   [parse_and_clean_taxonomy()]).
#' @param threads Number of threads for the search.
#' @param vsearch_bin Optional path to the vsearch executable.
#' @param search `"auto"`, `"vsearch"` or `"decipher"`; see [calitax_search()].
#'   The same search is used later by [classify_calitax()].
#' @param seed Random seed for sampling training queries.
#' @param verbose Print progress.
#'
#' @return An object of class `calitax_model`: a list with the fitted `models`
#'   (one per rank), a `summary` table of in-sample precision and recall at
#'   several probability cut-offs, the `scope_floor`, the reference sequences
#'   and taxonomy, the `training` cases and the `settings` used.
#' @seealso [classify_calitax()], [calitax_report()]
#' @export
#' @examples
#' \donttest{
#' ref <- system.file("extdata", "example_reference.fasta", package = "CaliTax")
#' if (requireNamespace("DECIPHER", quietly = TRUE)) {
#'   model <- fit_calitax(ref, threads = 1)
#'   model
#' }
#' }
fit_calitax <- function(ref_seqs,
                        ref_taxonomy = NULL,
                        ranks = NULL,
                        ref_format = c("auto", "sintax", "dada2", "id_taxonomy"),
                        gated_ranks = NULL,
                        n_sample = 3000L,
                        max_per_leaf = 8L,
                        prior_novel = 0.05,
                        near_best = 0.5,
                        consensus = 0.80,
                        cap_margin = 15,
                        max_candidates = 100L,
                        min_identity = 70,
                        min_qcov = 80,
                        fix_case = TRUE,
                        threads = 2L,
                        vsearch_bin = NULL,
                        search = c("auto", "vsearch", "decipher"),
                        seed = 1L,
                        verbose = TRUE) {
  search <- .resolve_search(search[1L], vsearch_bin, verbose)
  ref_format <- match.arg(ref_format)
  ref_dna <- .as_dna(ref_seqs)
  raw_tax <- if (is.null(ref_taxonomy)) names(ref_dna) else ref_taxonomy
  hdr_format <- if (ref_format == "auto") .detect_ref_format(names(ref_dna)) else ref_format
  ref_ids <- .ref_ids(names(ref_dna), hdr_format)
  ref_tax <- if (is.matrix(raw_tax)) {
    if (!is.null(ranks)) raw_tax[, intersect(ranks, colnames(raw_tax)), drop = FALSE] else raw_tax
  } else {
    parse_and_clean_taxonomy(raw_tax, ranks = ranks, format = ref_format, fix_case = fix_case,
                             verbose = verbose)
  }
  ranks <- colnames(ref_tax)
  if (is.null(gated_ranks)) gated_ranks <- ranks
  gated_ranks <- intersect(gated_ranks, ranks)

  # Training subset: distinct sequences first, at most max_per_leaf per species
  leaf_col <- ref_tax[, ncol(ref_tax)]
  seq_chr <- as.character(ref_dna)
  dt_idx <- data.table(orig_i = seq_along(ref_dna), leaf = leaf_col, seq = seq_chr)
  dt_idx[, dup_k := seq_len(.N), by = list(leaf, seq)]
  setorder(dt_idx, dup_k, orig_i)
  sub_i <- sort(dt_idx[, head(orig_i, max_per_leaf), by = leaf]$V1)
  sub_dna <- ref_dna[sub_i]
  sub_tax <- ref_tax[sub_i, , drop = FALSE]

  old_seed <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  set.seed(seed)
  q_idx <- sort(sample(length(sub_dna), min(as.integer(n_sample), length(sub_dna))))
  if (verbose) {
    message(sprintf("Training search (%s): %d queries against %d reference sequences (%d in total, %d ranks) ...",
                    search, length(q_idx), length(sub_dna), length(ref_dna), length(ranks)))
  }

  # Pass 1: against the capped reference
  h1 <- .search_hits(search, query = sub_dna[q_idx], ref_seqs = sub_dna,
                     min_identity = min_identity, min_qcov = min_qcov,
                     strand = "top", max_candidates = max_candidates + 1L,
                     threads = threads, vsearch_bin = vsearch_bin)

  # Pass 2: against up to 5 representatives per taxon at each higher rank, so
  # large clades don't fill the candidate list and hide other taxa
  extra_hits <- list()
  for (hr in setdiff(ranks, tail(ranks, 1L))) {
    vals <- sub_tax[, hr]
    if (length(unique(na.omit(vals))) < 2L) next
    rep_dt <- data.table(sub_pos = seq_along(vals), tx = vals)[!is.na(tx)]
    rep_pos <- sort(rep_dt[, head(sub_pos, 5L), by = tx]$V1)
    if (length(rep_pos) < 2L || length(rep_pos) > 5000L) next
    h2 <- .search_hits(search, query = sub_dna[q_idx], ref_seqs = sub_dna[rep_pos],
                       min_identity = max(60, min_identity - 5), min_qcov = min_qcov,
                       strand = "top", max_candidates = 40L,
                       threads = threads, vsearch_bin = vsearch_bin)
    if (nrow(h2) > 0L) {
      h2$subject <- rep_pos[h2$subject]
      extra_hits[[hr]] <- h2
    }
  }
  if (length(extra_hits) > 0L) {
    h_all <- rbindlist(c(list(as.data.table(h1)), lapply(extra_hits, as.data.table)), use.names = TRUE)
    setorder(h_all, query, -identity, -qcov)
    h_all <- unique(h_all, by = c("query", "subject"))
    h <- as.data.frame(h_all)
  } else {
    h <- h1
  }

  hq <- split(h, factor(h$query, levels = seq_along(q_idx)))
  counts <- lapply(ranks, function(rk) table(sub_tax[, rk]))
  names(counts) <- ranks

  rows <- vector("list", length(q_idx) * length(gated_ranks) * 3L)
  k <- 0L
  for (j in seq_along(q_idx)) {
    q <- q_idx[j]
    hj <- hq[[j]]
    hj <- hj[hj$subject != q, , drop = FALSE]
    if (!nrow(hj)) next
    for (rk in gated_ranks) {
      r <- match(rk, ranks)
      truth <- sub_tax[q, r]
      if (is.na(truth)) next
      add_row <- function(pr, type) {
        if (is.null(pr) || is.na(pr$taxon)) return(NULL)
        data.frame(rank = rk, type = type, d1 = pr$d1, margin = pr$margin,
                   correct = (pr$taxon == truth), stringsAsFactors = FALSE)
      }
      shares <- sub_tax[hj$subject, r] == truth
      shares[is.na(shares)] <- FALSE

      if (counts[[rk]][[truth]] > 1L) {
        # present: only the sequence itself hidden
        k <- k + 1L
        rows[[k]] <- add_row(.predict_rank(hj$subject, hj$identity, sub_tax, r,
                                           near_best, consensus, min_identity, cap_margin), "present")
        # present, child removed: the whole species (or child taxon) hidden
        if (r < length(ranks)) {
          ch_truth <- sub_tax[q, r + 1L]
          if (!is.na(ch_truth)) {
            same_ch <- sub_tax[hj$subject, r + 1L] == ch_truth
            same_ch[is.na(same_ch)] <- FALSE
            keep_nc <- !same_ch
            if (any(shares & keep_nc)) {
              k <- k + 1L
              rows[[k]] <- add_row(.predict_rank(hj$subject[keep_nc], hj$identity[keep_nc], sub_tax, r,
                                                 near_best, consensus, min_identity, cap_margin),
                                   "present_child_removed")
            }
          }
        }
      }
      # novel: the whole taxon at this rank hidden
      keep_nov <- !shares
      if (any(keep_nov)) {
        k <- k + 1L
        rows[[k]] <- add_row(.predict_rank(hj$subject[keep_nov], hj$identity[keep_nov], sub_tax, r,
                                           near_best, consensus, min_identity, cap_margin), "novel")
      }
    }
  }
  train <- do.call(rbind, rows[seq_len(k)])
  if (is.null(train)) stop("No training cases: the reference search returned no usable hits.", call. = FALSE)

  models <- list()
  summ <- list()
  highest_learnable_present_d1 <- NULL
  for (rk in gated_ranks) {
    d <- train[train$rank == rk, , drop = FALSE]
    n_p_self  <- sum(d$type == "present")
    n_p_child <- sum(d$type == "present_child_removed")
    n_n       <- sum(d$type == "novel")
    n_p_tot   <- n_p_self + n_p_child
    # Need >= 2 taxa, enough present and novel cases, and a rank that isn't a
    # synonym split (several labels sharing a single child taxon)
    n_unique_rk <- length(unique(na.omit(sub_tax[, rk])))
    r_pos <- match(rk, ranks)
    child_is_single <- (r_pos < length(ranks)) &&
      (length(unique(na.omit(sub_tax[, ranks[r_pos + 1L]]))) <= 1L)
    fit <- NULL
    if (n_unique_rk >= 2L && !child_is_single && n_p_tot >= 20L && n_n >= 20L &&
        sum(d$correct) >= 10L && sum(!d$correct) >= 10L) {
      w <- numeric(nrow(d))
      w[d$type == "novel"] <- prior_novel / n_n
      if (n_p_child >= 20L && n_p_self >= 20L) {
        w[d$type == "present"] <- (0.5 * (1 - prior_novel)) / n_p_self
        w[d$type == "present_child_removed"] <- (0.5 * (1 - prior_novel)) / n_p_child
      } else {
        w[d$type != "novel"] <- (1 - prior_novel) / n_p_tot
      }
      d$w <- w * nrow(d)
      fit <- .fit_monotone_glm(d, verbose = verbose, rk = rk)
      if (!is.null(fit)) {
        if (is.null(highest_learnable_present_d1)) {
          highest_learnable_present_d1 <- if (n_p_child >= 20L) {
            d$d1[d$type == "present_child_removed" & d$correct]
          } else {
            d$d1[d$type == "present" & d$correct]
          }
        }
        p <- .prob_from_fit(fit, d$d1, d$margin)
        for (mp in c(0.5, 0.7, 0.8, 0.85, 0.9, 0.95)) {
          acc <- p >= mp
          summ[[length(summ) + 1L]] <- data.frame(
            rank = rk, model_form = fit$model_form, min_prob = mp,
            precision = round(sum(d$w[acc & d$correct]) / max(sum(d$w[acc]), 1e-9), 3),
            recall_present = round(mean(acc[d$type == "present" & d$correct]), 3),
            recall_novel_child = if (n_p_child >= 20L) round(mean(acc[d$type == "present_child_removed" & d$correct]), 3) else NA_real_,
            novel_accepted = round(mean(acc[d$type == "novel"]), 3),
            stringsAsFactors = FALSE
          )
        }
      }
    } else if (verbose && n_unique_rk >= 2L) {
      message(sprintf("  [%s] no probability model (taxa = %d, present = %d, novel = %d); the scope floor applies.",
                      rk, n_unique_rk, n_p_tot, n_n))
    }
    if (!is.null(fit)) models[[rk]] <- fit
  }

  scope_floor <- if (!is.null(highest_learnable_present_d1) && length(highest_learnable_present_d1) >= 10L) {
    max(75.0, round(unname(quantile(highest_learnable_present_d1, 0.01)) - 2.0, 1))
  } else {
    80.0
  }
  if (verbose) {
    message(sprintf("Models fitted for: %s | scope floor %.1f%%",
                    if (length(models)) paste(names(models), collapse = ", ") else "none", scope_floor))
  }
  # Ranks that have several taxa but no model: classification can't go past
  # them unless a lower rank's model (or an id floor) confirms them
  multi <- vapply(ranks, function(rk) length(unique(na.omit(ref_tax[, rk]))) > 1L, TRUE)
  unmodelled <- ranks[multi & !ranks %in% names(models)]
  if (length(unmodelled) && tail(ranks, 1L) %in% unmodelled) {
    n_cases <- if (!is.null(train)) sum(train$rank == tail(ranks, 1L) & train$type == "novel") else 0L
    top_single <- which(cumsum(multi) == 0L)          # ranks shared by the whole reference
    stop_at <- if (length(top_single)) ranks[max(top_single)] else "no rank (unassigned)"
    # example floors (typical for COI) for the unmodelled ranks they cover
    ex <- c(order = 85, family = 90, genus = 95, species = 98)
    ex <- ex[names(ex) %in% unmodelled]
    if (!length(ex)) ex <- c(order = 85, family = 90, genus = 95, species = 98)
    ex_txt <- paste0("c(", paste(names(ex), ex, sep = " = ", collapse = ", "), ")")
    warning(sprintf(paste0(
      "No probability model could be fitted for: %s. The reference is too small ",
      "(%d sequences, %d %s-level training cases; at least 20 present and 20 missing-taxon ",
      "cases are needed). classify_calitax() will not name these ranks unless a lower ",
      "rank confirms them, so ASVs will stop at %s. Use a larger reference, or give ",
      "identity floors for the ranks you want named, e.g.\n",
      "  classify_calitax(asvs, model, id_floors = %s)\n",
      "(typical values for COI; adjust them for your marker).%s"),
      paste(unmodelled, collapse = ", "), length(ref_dna), n_cases, tail(ranks, 1L), stop_at,
      ex_txt,
      if (is.null(highest_learnable_present_d1)) " The scope floor is the default 80%." else ""),
      call. = FALSE)
  }

  parent_map <- lapply(seq_along(ranks), function(r) {
    if (r == 1L) return(NULL)
    ok <- !is.na(ref_tax[, r]) & !is.na(ref_tax[, r - 1L])
    tapply(ref_tax[ok, r - 1L], ref_tax[ok, r], function(x) names(which.max(table(x))))
  })
  names(parent_map) <- ranks

  structure(list(
    models = models,
    summary = if (length(summ)) do.call(rbind, summ) else NULL,
    scope_floor = scope_floor,
    ref_seqs = ref_dna,
    ref_tax = ref_tax,
    ref_ids = ref_ids,
    parent_map = parent_map,
    training = train,
    settings = list(
      ranks = ranks, gated_ranks = gated_ranks,
      near_best = near_best, consensus = consensus,
      cap_margin = cap_margin, max_candidates = max_candidates,
      min_identity = min_identity, min_qcov = min_qcov,
      prior_novel = prior_novel, search = search
    )
  ), class = "calitax_model")
}

#' @export
print.calitax_model <- function(x, ...) {
  st <- x$settings
  cat("CaliTax model\n")
  cat(sprintf("  Reference:   %d sequences, %d species, ranks %s\n", length(x$ref_seqs),
              length(unique(na.omit(x$ref_tax[, ncol(x$ref_tax)]))), paste(st$ranks, collapse = ", ")))
  cat(sprintf("  Models for:  %s\n", if (length(x$models)) paste(names(x$models), collapse = ", ") else "none"))
  multi <- vapply(st$ranks, function(rk) length(unique(na.omit(x$ref_tax[, rk]))) > 1L, TRUE)
  unmod <- st$ranks[multi & !st$ranks %in% names(x$models)]
  if (length(unmod)) {
    cat(sprintf("  No model for: %s (several taxa, too few training cases). These ranks are named\n", paste(unmod, collapse = ", ")))
    cat("                only when a lower rank's model or an id floor confirms them.\n")
  }
  cat(sprintf("  Scope floor: %.1f%%   prior_novel: %s   search: %s\n", x$scope_floor, st$prior_novel, st$search))
  if (!is.null(x$summary)) {
    s <- x$summary[x$summary$min_prob == 0.85, c("rank", "precision", "recall_present", "novel_accepted")]
    cat("  In-sample performance at min_prob = 0.85:\n")
    print(s, row.names = FALSE)
  }
  invisible(x)
}
