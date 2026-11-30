# Internal helpers: sequence input and taxonomy parsing

# Coerce a FASTA path, DNAStringSet, character vector or dada2 sequence table
# to a named DNAStringSet.
.as_dna <- function(x) {
  if (inherits(x, "DNAStringSet")) return(x)
  if (is.matrix(x)) {
    # dada2 seqtab / seqtab.nochim: columns are ASV sequences
    seqs <- colnames(x)
    dna <- DNAStringSet(seqs)
    names(dna) <- paste0("ASV", seq_along(seqs))
    return(dna)
  }
  if (is.character(x) && length(x) == 1L && file.exists(x)) {
    return(readDNAStringSet(x))
  }
  if (is.character(x)) {
    dna <- DNAStringSet(x)
    if (is.null(names(dna))) names(dna) <- paste0("ASV", seq_along(x))
    return(dna)
  }
  stop("Unsupported sequence input: pass a FASTA path, DNAStringSet, character vector ",
       "or dada2 sequence table.", call. = FALSE)
}

#' Parse and tidy reference taxonomy headers
#'
#' Reads the taxonomy from FASTA headers in SINTAX format
#' (`>id;tax=k:Metazoa,p:Arthropoda,...,s:Genus_species`) or semicolon format
#' (`>id Root;Metazoa;Arthropoda;...`), and fixes common problems:
#'
#' * mixed `d:` (domain) and `k:` (kingdom) codes are merged into `kingdom`
#'   when no record has both;
#' * taxon names that differ only in case (`anopheles` and `Anopheles`) are
#'   merged to the most common capitalised spelling, and remaining lowercase
#'   names are capitalised;
#' * when a rank has several labels that all share one child taxon (for
#'   example `Metazoa` and `Animalia`, both containing only `Arthropoda`), they
#'   are merged to the most common label.
#'
#' @param headers Character vector of FASTA headers.
#' @param ranks Optional character vector of rank names to keep, in order.
#'   `NULL` keeps every rank found.
#' @param fix_case Merge case variants and capitalise taxon names.
#' @param verbose Report the fixes made.
#'
#' @return A character matrix with one row per header and one column per rank
#'   (`kingdom`, `phylum`, ..., `species`). Missing ranks are `NA`. The number
#'   of case fixes per rank is in `attr(, "case_fixes")`.
#' @export
#' @examples
#' parse_and_clean_taxonomy(c(
#'   "A1;tax=d:Animalia,p:Arthropoda,g:Aedes,s:Aedes_aegypti",
#'   "A2;tax=k:Metazoa,p:Arthropoda,g:aedes,s:aedes_albopictus"
#' ))
parse_and_clean_taxonomy <- function(headers,
                                     ranks = NULL,
                                     fix_case = TRUE,
                                     verbose = TRUE) {
  is_sintax <- mean(grepl("tax=", headers, fixed = TRUE)) > 0.5

  if (is_sintax) {
    tax_str <- ifelse(grepl("tax=", headers, fixed = TRUE), sub("^.*tax=", "", headers), "")
    tax_str <- sub(";.*$", "", tax_str)
    found <- unique(unlist(regmatches(tax_str, gregexpr("(?<=^|,)([a-z])(?=:)", tax_str, perl = TRUE))))
    ord <- names(DEFAULT_RANK_MAP)
    codes <- c(ord[ord %in% found], setdiff(found, ord))

    mat <- matrix(NA_character_, nrow = length(headers), ncol = length(codes),
                  dimnames = list(NULL, codes))
    for (rc in codes) {
      pat <- paste0("(^|,)", rc, ":([^,;]+)")
      m <- regmatches(tax_str, regexec(pat, tax_str, perl = TRUE))
      mat[, rc] <- vapply(m, function(x) {
        if (length(x) >= 3L && nzchar(x[3L])) x[3L] else NA_character_
      }, character(1))
    }

    # Merge mutually exclusive d: (domain) and k: (kingdom) codes
    if (all(c("d", "k") %in% colnames(mat)) && !any(!is.na(mat[, "d"]) & !is.na(mat[, "k"]))) {
      miss_k <- is.na(mat[, "k"])
      mat[miss_k, "k"] <- mat[miss_k, "d"]
      mat <- mat[, setdiff(colnames(mat), "d"), drop = FALSE]
      if (verbose) message("Merged mutually exclusive 'd:' and 'k:' codes into 'kingdom'.")
    }

    mapped <- ifelse(colnames(mat) %in% names(DEFAULT_RANK_MAP),
                     unname(DEFAULT_RANK_MAP[colnames(mat)]),
                     colnames(mat))
    colnames(mat) <- mapped
    if (!is.null(ranks)) {
      keep_r <- intersect(ranks, colnames(mat))
      mat <- mat[, keep_r, drop = FALSE]
    }
  } else {
    # Semicolon-delimited taxonomy, e.g. ">ID Root;Metazoa;Arthropoda;..."
    body <- sub("^[^\\s;]+[\\s;]+", "", headers, perl = TRUE)
    body <- sub("^Root;", "", body)
    parts <- strsplit(body, ";", fixed = TRUE)
    max_r <- max(lengths(parts))
    r_names <- if (!is.null(ranks) && length(ranks) >= max_r) {
      ranks[seq_len(max_r)]
    } else {
      tail(unname(DEFAULT_RANK_MAP), max_r)
    }
    mat <- matrix(NA_character_, nrow = length(headers), ncol = length(r_names),
                  dimnames = list(NULL, r_names))
    for (i in seq_along(parts)) {
      p <- trimws(parts[[i]])
      p <- p[nzchar(p)]
      if (length(p)) {
        k <- min(length(p), ncol(mat))
        mat[i, seq_len(k)] <- p[seq_len(k)]
      }
    }
  }

  # Merge capitalisation variants (e.g. 'anopheles' vs 'Anopheles')
  case_fixes <- list()
  if (fix_case) {
    for (rk in colnames(mat)) {
      v <- mat[, rk]
      ok <- !is.na(v)
      if (!any(ok)) next
      low <- tolower(v[ok])
      dt_c <- data.table(orig = v[ok], low = low)[, .N, by = list(low, orig)]
      dt_c[, starts_upper := grepl("^[A-Z]", orig)]
      setorder(dt_c, low, -starts_upper, -N, orig)
      canon <- dt_c[, list(canonical = orig[1], n_var = .N), by = low]
      n_merged <- sum(canon$n_var > 1L)
      if (n_merged > 0L) {
        case_fixes[[rk]] <- n_merged
        map_v <- setNames(canon$canonical, canon$low)
        mat[ok, rk] <- unname(map_v[low])
      }
      still_low <- ok & grepl("^[a-z]", mat[, rk])
      if (any(still_low)) {
        mat[still_low, rk] <- paste0(
          toupper(substr(mat[still_low, rk], 1L, 1L)),
          substr(mat[still_low, rk], 2L, nchar(mat[still_low, rk]))
        )
      }
    }
    if (verbose && length(case_fixes) > 0L) {
      msg <- paste(sprintf("%s=%d", names(case_fixes), unlist(case_fixes)), collapse = ", ")
      message("Merged case-variant taxon labels: ", msg)
    }
  }

  # Merge synonym labels at a rank whose rows all share one child taxon
  if (ncol(mat) >= 2L) {
    for (r_idx in seq_len(ncol(mat) - 1L)) {
      v_curr <- mat[, r_idx]
      v_next <- mat[, r_idx + 1L]
      u_curr <- unique(na.omit(v_curr))
      u_next <- unique(na.omit(v_next))
      if (length(u_curr) > 1L && length(u_next) == 1L) {
        modal_lab <- names(sort(table(v_curr), decreasing = TRUE))[1L]
        mat[!is.na(v_curr), r_idx] <- modal_lab
        if (verbose) {
          message(sprintf("Merged synonym labels at '%s' (%s) -> '%s' (single child '%s').",
                          colnames(mat)[r_idx], paste(u_curr, collapse = "/"), modal_lab, u_next))
        }
      }
    }
  }

  attr(mat, "case_fixes") <- case_fixes
  mat
}

#' Screen coding sequences for stop codons (possible NUMTs)
#'
#' Translates each sequence in the three forward reading frames and counts stop
#' codons. For a protein-coding marker such as COI, a sequence with a stop
#' codon in every frame is likely a nuclear copy of the mitochondrial gene
#' (NUMT) or contains an error.
#'
#' @param dna A FASTA path, `DNAStringSet` or character vector of sequences.
#' @param genetic_code Genetic code passed to [Biostrings::getGeneticCode()],
#'   e.g. `"5"` (invertebrate mitochondrial) or `"2"` (vertebrate
#'   mitochondrial).
#'
#' @return A data frame with one row per sequence: `seq_len`, `gc_pct`,
#'   `min_stop_codons` (fewest stop codons in any forward frame) and
#'   `putative_numt` (`TRUE` when every frame has a stop codon).
#' @export
#' @examples
#' check_orf_numts(c(a = "ATGGCTGCTTAAGCT", b = "ATGGCTGCTGCTGCT"))
check_orf_numts <- function(dna, genetic_code = "5") {
  dna <- .as_dna(dna)
  gc_tab <- getGeneticCode(genetic_code)
  n <- length(dna)
  stops_mat <- matrix(NA_integer_, nrow = n, ncol = 3L)
  for (fr in 1:3) {
    sub_end <- width(dna) - ((width(dna) - fr + 1L) %% 3L)
    valid <- sub_end >= (fr + 2L)
    if (any(valid)) {
      aa <- suppressWarnings(translate(subseq(dna[valid], start = fr, end = sub_end[valid]),
                                       genetic.code = gc_tab, if.fuzzy.codon = "solve"))
      stops_mat[valid, fr] <- vcountPattern("*", aa)
    }
  }
  min_stops <- apply(stops_mat, 1L, function(x) if (all(is.na(x))) NA_integer_ else min(x, na.rm = TRUE))
  gc_pct <- round(100 * rowSums(letterFrequency(dna, letters = c("G", "C"), as.prob = TRUE)), 2)
  data.frame(
    seq_len = width(dna),
    gc_pct = gc_pct,
    min_stop_codons = min_stops,
    putative_numt = !is.na(min_stops) & min_stops > 0L,
    stringsAsFactors = FALSE
  )
}
