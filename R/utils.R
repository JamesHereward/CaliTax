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

# Reference header format: "sintax" (id;tax=k:..), "id_taxonomy" (id<space>a;b;c)
# or "dada2" (a;b;c; with no ID)
.detect_ref_format <- function(headers) {
  h <- headers[!is.na(headers) & nzchar(headers)]
  if (!length(h)) return("dada2")
  if (mean(grepl("tax=", h, fixed = TRUE)) > 0.5) return("sintax")
  # an ID token, whitespace, then a ;-separated taxonomy
  id_tax <- grepl("^[^;[:space:]]+[[:space:]]+[^[:space:]].*;", h)
  if (mean(id_tax) > 0.5) "id_taxonomy" else "dada2"
}

# Record IDs for reporting best hits: the ID part of each header, or ref1, ref2 ...
# for dada2 headers, which have none.
.ref_ids <- function(headers, format = .detect_ref_format(headers)) {
  ids <- switch(format,
                sintax = sub(";.*$", "", headers),
                id_taxonomy = sub("[[:space:]].*$", "", headers),
                rep(NA_character_, length(headers)))
  bad <- is.na(ids) | !nzchar(ids)
  ids[bad] <- paste0("ref", seq_along(headers))[bad]
  ids
}

#' Parse and tidy reference taxonomy headers
#'
#' Reads the taxonomy from FASTA headers in any of these formats:
#'
#' * **SINTAX** (vsearch/usearch):
#'   `>MN123456;tax=k:Metazoa,p:Arthropoda,...,g:Aedes,s:Aedes_aegypti;`
#' * **dada2** (`assignTaxonomy()` training sets): the taxonomy only, no
#'   sequence ID, e.g. `>Metazoa;Arthropoda;Insecta;Diptera;Culicidae;Aedes;Aedes_aegypti;`.
#'   Six levels (ending at genus, as in many dada2 training sets) or seven
#'   (ending at species) both work;
#' * **ID then taxonomy** (IDTAXA, QIIME-style):
#'   `>MN123456 Root;Metazoa;Arthropoda;...;Aedes;Aedes_aegypti`.
#'
#' For the dada2 and ID formats, levels are read by position and named
#' `kingdom`, `phylum`, `class`, `order`, `family`, `genus`, `species` (or
#' `domain` first, if there are eight). Pass `ranks` if your levels differ.
#' Empty levels and `NA` stay empty, and their position is kept. Prefixes such
#' as `k__` or `g__` are removed.
#'
#' Common problems are then fixed:
#'
#' * species given as an epithet only (`aegypti`) get their genus added
#'   (`Aedes_aegypti`), and spaces in species names become underscores;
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
#' @param ranks Optional character vector of rank names. For SINTAX, the
#'   ranks to keep; for the dada2 and ID formats, the names of the levels in
#'   order. `NULL` uses every rank found, named as described above.
#' @param format `"auto"` (detect from the headers), `"sintax"`, `"dada2"`
#'   or `"id_taxonomy"`.
#' @param fix_case Merge case variants and capitalise taxon names.
#' @param verbose Report the fixes made.
#'
#' @return A character matrix with one row per header and one column per rank
#'   (`kingdom`, `phylum`, ..., `species`). Missing ranks are `NA`. The number
#'   of case fixes per rank is in `attr(, "case_fixes")`.
#' @export
#' @examples
#' # SINTAX
#' parse_and_clean_taxonomy(c(
#'   "A1;tax=d:Animalia,p:Arthropoda,g:Aedes,s:Aedes_aegypti",
#'   "A2;tax=k:Metazoa,p:Arthropoda,g:aedes,s:aedes_albopictus"
#' ))
#' # dada2 assignTaxonomy() format
#' parse_and_clean_taxonomy(c(
#'   "Metazoa;Arthropoda;Insecta;Diptera;Culicidae;Aedes;aegypti;",
#'   "Metazoa;Arthropoda;Insecta;Diptera;Culicidae;Culex;Culex pipiens;"
#' ))
parse_and_clean_taxonomy <- function(headers,
                                     ranks = NULL,
                                     format = c("auto", "sintax", "dada2", "id_taxonomy"),
                                     fix_case = TRUE,
                                     verbose = TRUE) {
  format <- match.arg(format)
  if (format == "auto") format <- .detect_ref_format(headers)
  if (verbose) message("Reference taxonomy format: ", format)

  if (format == "sintax") {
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
    # Positional, semicolon-separated: dada2 ("Metazoa;Arthropoda;...;") or
    # an ID followed by the taxonomy ("MN123 Root;Metazoa;...")
    body <- if (format == "id_taxonomy") sub("^\\S+\\s+", "", headers, perl = TRUE) else headers
    body <- sub("^\\s*Root;", "", body)
    parts <- lapply(strsplit(body, ";", fixed = TRUE), function(p) {
      p <- trimws(p)
      p <- sub("^[a-z]__", "", p)                     # k__Metazoa -> Metazoa
      p[p %in% c("", "NA", "na", "<NA>")] <- NA_character_
      p
    })
    max_r <- max(lengths(parts))
    r_names <- if (!is.null(ranks) && length(ranks) >= max_r) {
      ranks[seq_len(max_r)]
    } else if (max_r <= 7L) {
      c("kingdom", "phylum", "class", "order", "family", "genus", "species")[seq_len(max_r)]
    } else {
      c(unname(DEFAULT_RANK_MAP), paste0("rank", seq_len(max(0L, max_r - 8L)) + 8L))[seq_len(max_r)]
    }
    mat <- matrix(NA_character_, nrow = length(headers), ncol = length(r_names),
                  dimnames = list(NULL, r_names))
    for (i in seq_along(parts)) {
      p <- parts[[i]]
      if (length(p)) {
        k <- min(length(p), ncol(mat))
        mat[i, seq_len(k)] <- p[seq_len(k)]
      }
    }
  }

  # Placeholder values count as missing (e.g. "k:NA" in SINTAX headers)
  mat[!is.na(mat) & trimws(mat) %in% c("", "NA", "na", "<NA>", "null", "NULL")] <- NA_character_

  # Species as Genus_epithet: add the genus to bare epithets, spaces -> underscores
  if (all(c("genus", "species") %in% colnames(mat))) {
    sp <- gsub("\\s+", "_", trimws(mat[, "species"]))
    bare <- !is.na(sp) & !grepl("_", sp, fixed = TRUE) & !is.na(mat[, "genus"]) &
      tolower(sp) != tolower(mat[, "genus"])
    sp[bare] <- paste0(mat[bare, "genus"], "_", sp[bare])
    if (verbose && any(bare)) message("Added the genus to ", sum(bare), " species given as an epithet only.")
    mat[, "species"] <- sp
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
