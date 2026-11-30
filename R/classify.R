#' Classify ASVs with a fitted CaliTax model
#'
#' Searches the ASVs against the reference held in `model` and names each rank
#' from the top down. A rank is accepted when the near-best hits agree on one
#' taxon, that taxon is consistent with the rank above, and the calibrated
#' probability P(correct | d1, margin) is at least `min_prob`. Classification
#' stops at the first rank that fails. ASVs whose best hit is below the
#' model's scope floor are left unassigned (they are probably not in the
#' reference group at all).
#'
#' Every ASV gets a `label`:
#'
#' * named to species: the species, e.g. `"Anopheles farauti"`;
#' * named to a higher rank: the lowest rank assigned and the nearest reference
#'   species (every species within `near_best` points of the best hit) with
#'   the percentage difference, e.g. `"Anopheles sp. nr. bancroftii (3.7%)"`;
#' * unassigned: the nearest reference, e.g.
#'   `"Unassigned (nearest Mansonia dives, 28.4%)"`.
#'
#' "nr." means "near". It does not mean the ASV belongs to that species.
#'
#' **Ranks without a model.** A rank with a single taxon in the whole
#' reference (for example one family) is accepted for any ASV above the scope
#' floor. A rank with several taxa but no model (the reference was too small
#' to fit one) and no `id_floors` entry is accepted only when a lower rank
#' passes its model or floor; otherwise classification stops there with
#' `stopped_by = "no_model"`. With a very small reference, give `id_floors`
#' for the ranks you want named, or use a larger reference.
#'
#' @param asvs ASVs: a FASTA path, `DNAStringSet`, named character vector, or a
#'   dada2 sequence table (samples in rows, ASV sequences as column names). A
#'   sequence table also records reads and samples per ASV for
#'   [calitax_report()].
#' @param model A `calitax_model` from [fit_calitax()].
#' @param min_prob Minimum calibrated probability to accept a modelled rank.
#'   Higher values give fewer, more reliable names.
#' @param id_floors Optional named vector of minimum identities per rank,
#'   applied on top of the models, e.g. `c(genus = 94, species = 97)`.
#' @param use_scope_floor Leave ASVs below the model's scope floor unassigned.
#' @param strand `"both"` or `"top"` (forward only).
#' @param check_coding Add stop-codon columns from [check_orf_numts()].
#' @param genetic_code Genetic code for `check_coding`, e.g. `"5"`
#'   (invertebrate mitochondrial).
#' @param hits Optional hits from an earlier run (`attr(res, "hits")`), to
#'   re-classify with other settings without searching again.
#' @param threads Number of threads for the search.
#' @param vsearch_bin Optional path to the vsearch executable.
#' @param search `NULL` (default) uses the search the model was fitted with,
#'   so identities are on the same scale. Or `"auto"`, `"vsearch"`,
#'   `"decipher"`.
#' @param name_unresolved If `TRUE`, ASVs named above species get their label
#'   in the species column as well (useful for phyloseq). The label is always
#'   in the `label` column.
#'
#' @return A data frame with one row per ASV:
#'   \describe{
#'     \item{`query`}{ASV name.}
#'     \item{`kingdom` ... `species`}{The assignment; `NA` below the deepest rank named.}
#'     \item{`label`}{Species name, or nearest-relative label (see Details).}
#'     \item{`p_<rank>`}{Calibrated probability at each modelled rank.}
#'     \item{`best_identity`, `best_qcov`}{Identity and coverage of the best hit.}
#'     \item{`leaf_margin`}{Margin at species level.}
#'     \item{`best_hit`, `best_hit_taxonomy`}{Best reference record and its taxonomy.}
#'     \item{`assigned_rank`}{Deepest rank named.}
#'     \item{`stopped_by`}{Why classification stopped: `none`, `low_probability`,
#'       `ambiguous_hits`, `inconsistent_hits`, `identity_floor`,
#'       `no_model` (the next rank has several taxa but the reference was too
#'       small to fit a model for it; see Details), `below_scope_floor` or
#'       `no_hits`.}
#'     \item{`nearest_species`, `pct_diff_nearest`}{Nearest reference species
#'       (separated by `|`) and percentage difference to the best hit.}
#'     \item{`seq_len`, `gc_pct`, `min_stop_codons`, `putative_numt`}{With
#'       `check_coding = TRUE`.}
#'   }
#'   The hits are kept in `attr(, "hits")` and the settings in
#'   `attr(, "settings")`.
#' @seealso [fit_calitax()], [calitax_report()]
#' @export
#' @examples
#' \donttest{
#' ref  <- system.file("extdata", "example_reference.fasta", package = "CaliTax")
#' asvs <- system.file("extdata", "example_asvs.fasta", package = "CaliTax")
#' if (requireNamespace("DECIPHER", quietly = TRUE)) {
#'   model <- fit_calitax(ref, threads = 1, verbose = FALSE)
#'   res <- classify_calitax(asvs, model, threads = 1)
#'   res[, c("query", "genus", "species", "label", "stopped_by")]
#' }
#' }
classify_calitax <- function(asvs,
                             model,
                             min_prob = 0.85,
                             id_floors = NULL,
                             use_scope_floor = TRUE,
                             strand = c("both", "top"),
                             check_coding = FALSE,
                             genetic_code = "5",
                             hits = NULL,
                             threads = 2L,
                             vsearch_bin = NULL,
                             search = NULL,
                             name_unresolved = FALSE) {
  if (!inherits(model, "calitax_model") && !all(c("models", "ref_seqs", "settings") %in% names(model))) {
    stop("`model` must come from fit_calitax().", call. = FALSE)
  }
  strand <- match.arg(strand)
  if (is.null(search)) search <- model$settings$search
  if (is.null(search)) search <- "auto"
  search <- .resolve_search(search, vsearch_bin, verbose = TRUE)
  if (!is.null(model$settings$search) && search != model$settings$search) {
    warning("Classifying with ", search, " but the model was fitted with ", model$settings$search,
            "; identities may not be on the same scale.", call. = FALSE)
  }

  abundance <- NULL
  if (is.matrix(asvs)) {
    abundance <- data.frame(reads = as.numeric(colSums(asvs)), samples = as.integer(colSums(asvs > 0)))
  }
  query <- .as_dna(asvs)
  q_names <- sub(";.*$", "", names(query))
  names(query) <- q_names

  ref_seqs <- model$ref_seqs
  ref_tax  <- model$ref_tax
  parent   <- model$parent_map
  st       <- model$settings
  ranks    <- st$ranks

  floors <- setNames(rep(NA_real_, length(ranks)), ranks)
  if (length(id_floors)) {
    matched <- intersect(names(id_floors), ranks)
    floors[matched] <- id_floors[matched]
  }
  has_model <- ranks %in% names(model$models)
  gated <- has_model | !is.na(floors)
  # Ranks with one taxon in the whole reference (e.g. a single-family database)
  # are accepted above the scope floor. Ranks with several taxa but no model or
  # floor are only accepted when a lower rank that passes a model or floor
  # confirms them.
  n_taxa <- vapply(ranks, function(rk) length(unique(na.omit(ref_tax[, rk]))), 1L)
  single <- n_taxa <= 1L

  if (is.null(hits)) {
    hits <- .search_hits(search, query = query, ref_seqs = ref_seqs,
                         min_identity = st$min_identity, min_qcov = st$min_qcov,
                         strand = strand, max_candidates = st$max_candidates,
                         threads = threads, vsearch_bin = vsearch_bin)
  }
  hq <- split(hits, factor(hits$query, levels = seq_along(query)))
  ref_names <- if (!is.null(model$ref_ids)) model$ref_ids else .ref_ids(names(ref_seqs))

  n <- length(query)
  R <- length(ranks)
  final <- matrix(NA_character_, n, R, dimnames = list(q_names, ranks))
  prob  <- matrix(NA_real_, n, R, dimnames = list(NULL, paste0("p_", ranks)))
  diag  <- data.frame(
    best_identity = rep(NA_real_, n),
    best_qcov = rep(NA_real_, n),
    leaf_margin = rep(NA_real_, n),
    best_hit = rep(NA_character_, n),
    best_hit_taxonomy = rep(NA_character_, n),
    assigned_rank = rep(NA_character_, n),
    stopped_by = rep(NA_character_, n),
    nearest_species = rep(NA_character_, n),
    pct_diff_nearest = rep(NA_real_, n),
    stringsAsFactors = FALSE
  )
  nearest_list <- vector("list", n)

  for (i in seq_len(n)) {
    h <- hq[[i]]
    if (!nrow(h)) {
      diag$stopped_by[i] <- "no_hits"
      next
    }
    diag$best_identity[i] <- h$identity[1L]
    diag$best_qcov[i] <- h$qcov[1L]
    diag$best_hit[i] <- ref_names[h$subject[1L]]
    diag$best_hit_taxonomy[i] <- paste(na.omit(ref_tax[h$subject[1L], ]), collapse = ";")
    win <- h$identity >= h$identity[1L] - st$near_best
    nearest_list[[i]] <- unique(na.omit(ref_tax[h$subject[win], R]))
    diag$nearest_species[i] <- paste(nearest_list[[i]], collapse = "|")
    diag$pct_diff_nearest[i] <- round(100 - h$identity[1L], 1)

    if (use_scope_floor && h$identity[1L] < model$scope_floor) {
      diag$stopped_by[i] <- "below_scope_floor"
      next
    }

    cand <- rep(NA_character_, R)
    deepest_ok <- 0L
    stop_reason <- "none"
    for (r in seq_len(R)) {
      pr <- .predict_rank(h$subject, h$identity, ref_tax, r, st$near_best,
                          st$consensus, st$min_identity, st$cap_margin)
      if (r == R && !is.null(pr)) diag$leaf_margin[i] <- round(pr$margin, 2)
      if (is.null(pr) || is.na(pr$taxon)) {
        stop_reason <- "ambiguous_hits"
        break
      }
      if (r > 1L && !identical(unname(parent[[r]][pr$taxon]), cand[r - 1L])) {
        stop_reason <- "inconsistent_hits"
        break
      }
      cand[r] <- pr$taxon
      if (!gated[r]) {
        # single-taxon rank: accepted; multi-taxon rank without a model: pending
        if (single[r] && deepest_ok == r - 1L) deepest_ok <- r
        next
      }
      if (!is.na(floors[r]) && pr$d1 < floors[r]) {
        stop_reason <- "identity_floor"
        break
      }
      if (has_model[r]) {
        p <- .prob_from_fit(model$models[[ranks[r]]], pr$d1, pr$margin)
        prob[i, r] <- round(p, 4)
        if (p < min_prob) {
          stop_reason <- "low_probability"
          break
        }
      }
      deepest_ok <- r   # also confirms any pending ranks above
    }
    k <- deepest_ok
    if (stop_reason == "none" && k < R) stop_reason <- "no_model"
    if (k > 0L) final[i, seq_len(k)] <- cand[seq_len(k)]
    diag$assigned_rank[i] <- if (k > 0L) ranks[k] else NA_character_
    diag$stopped_by[i] <- stop_reason
  }

  label <- .nearest_labels(final, nearest_list, diag$pct_diff_nearest, ranks)
  if (name_unresolved) {
    fill <- rowSums(!is.na(final)) > 0L & is.na(final[, R])
    final[fill, R] <- label[fill]
  }

  keep_p <- colSums(!is.na(prob)) > 0L
  out <- data.frame(query = q_names, final, label = label, prob[, keep_p, drop = FALSE], diag,
                    check.names = FALSE, stringsAsFactors = FALSE)
  if (check_coding) out <- cbind(out, check_orf_numts(query, genetic_code = genetic_code))
  rownames(out) <- q_names
  attr(out, "hits") <- hits
  attr(out, "abundance") <- abundance
  attr(out, "settings") <- c(st[setdiff(names(st), "search")],
                             list(min_prob = min_prob, id_floors = id_floors,
                                  scope_floor = model$scope_floor, search = search,
                                  name_unresolved = name_unresolved))
  out
}

# "<lowest taxon> sp. nr. <nearest species> (<% diff>)" for ASVs not named to species
.nearest_labels <- function(final, nearest_list, pct_diff, ranks) {
  n <- nrow(final)
  R <- length(ranks)
  label <- character(n)
  for (i in seq_len(n)) {
    k <- max(c(0L, which(!is.na(final[i, ]))))
    near <- nearest_list[[i]]
    if (k == R) {
      label[i] <- gsub("_", " ", final[i, R])
      next
    }
    if (!length(near)) {
      label[i] <- "Unassigned (no hit)"
      next
    }
    gen <- if ("genus" %in% ranks) final[i, "genus"] else NA_character_
    short <- vapply(near, function(s) {
      if (!is.na(gen) && startsWith(s, paste0(gen, "_"))) substring(s, nchar(gen) + 2L) else s
    }, character(1))
    short <- gsub("_", " ", short)
    if (length(short) > 3L) short <- c(short[1:3], sprintf("+%d more", length(short) - 3L))
    nr <- paste(short, collapse = " / ")
    pct <- sprintf("%.1f%%", pct_diff[i])
    label[i] <- if (k > 0L) {
      sprintf("%s sp. nr. %s (%s)", gsub("_", " ", final[i, k]), nr, pct)
    } else {
      sprintf("Unassigned (nearest %s, %s)", nr, pct)
    }
  }
  label
}

#' Taxonomy matrix for phyloseq
#'
#' Returns the rank columns of a [classify_calitax()] result as a character
#' matrix, with ASV sequences or names as row names, ready for
#' `phyloseq::tax_table()`.
#'
#' @param res Result of [classify_calitax()].
#' @param asvs Optional ASV sequences (as passed to [classify_calitax()]); when
#'   given, rows are named by sequence, as dada2 sequence tables are.
#' @return A character matrix with one row per ASV and one column per rank.
#' @export
#' @examples
#' res <- data.frame(query = "ASV1", kingdom = "Metazoa", genus = "Aedes", species = NA)
#' calitax_tax_table(res)
calitax_tax_table <- function(res, asvs = NULL) {
  rk <- intersect(c("domain", "kingdom", "phylum", "class", "order", "family", "genus", "species"), names(res))
  m <- as.matrix(res[, rk, drop = FALSE])
  rownames(m) <- if (!is.null(asvs)) as.character(.as_dna(asvs)) else res$query
  m
}
