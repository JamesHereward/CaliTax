# Reference search: vsearch (external program) or DECIPHER (R package)

.find_vsearch <- function(vsearch_bin = NULL, required = TRUE) {
  cands <- c(vsearch_bin, getOption("calitax.vsearch"))
  for (f in cands) {
    if (!is.null(f) && nzchar(f) && file.exists(f)) return(normalizePath(f, winslash = "/"))
  }
  sys_v <- Sys.which("vsearch")
  if (nzchar(sys_v)) return(unname(sys_v))
  if (required) {
    stop("vsearch was not found. Put it on your PATH, pass vsearch_bin =, set ",
         "options(calitax.vsearch = \"/path/to/vsearch\"), or use search = \"decipher\".",
         call. = FALSE)
  }
  NULL
}

.has_decipher <- function() requireNamespace("DECIPHER", quietly = TRUE)

# "auto" = vsearch if it can be found, otherwise DECIPHER
.resolve_search <- function(search, vsearch_bin = NULL, verbose = TRUE) {
  search <- match.arg(search, c("auto", "vsearch", "decipher"))
  if (search == "auto") {
    search <- if (!is.null(.find_vsearch(vsearch_bin, required = FALSE))) "vsearch" else "decipher"
    if (verbose && search == "decipher") message("vsearch not found: using DECIPHER for the search (slower).")
  }
  if (search == "vsearch") .find_vsearch(vsearch_bin, required = TRUE)
  if (search == "decipher" && !.has_decipher()) {
    stop("search = \"decipher\" needs the Bioconductor package DECIPHER: ",
         "BiocManager::install(\"DECIPHER\"). Alternatively install vsearch.", call. = FALSE)
  }
  search
}

#' Search query sequences against a reference
#'
#' Global alignment search used by [fit_calitax()] and [classify_calitax()].
#' Both backends return the same columns, so the rest of CaliTax does not
#' depend on which one ran.
#'
#' * `"vsearch"` runs `vsearch --usearch_global --iddef 2`. Identity
#'   excludes terminal gaps, so a short ASV is not penalised against a longer
#'   barcode. vsearch is found from `vsearch_bin`,
#'   `getOption("calitax.vsearch")` or the `PATH`.
#' * `"decipher"` uses [DECIPHER::IndexSeqs()], [DECIPHER::SearchIndex()] and
#'   [DECIPHER::AlignPairs()], entirely within R. Identity is matches divided
#'   by aligned columns over the overlap. Unaligned query ends that could have
#'   aligned count as mismatches. It is about two times slower than vsearch.
#' * `"auto"` uses vsearch when it can be found, otherwise DECIPHER.
#'
#' @param query,ref_seqs A FASTA path, `DNAStringSet` or character vector of
#'   sequences.
#' @param search `"auto"`, `"vsearch"` or `"decipher"`.
#' @param min_identity Minimum percent identity to keep a hit.
#' @param min_qcov Minimum query coverage (percent).
#' @param strand `"both"` or `"top"` (forward only).
#' @param max_candidates Maximum hits kept per query.
#' @param threads Number of threads.
#' @param vsearch_bin Optional path to the vsearch executable.
#'
#' @return A data frame with columns `query` and `subject` (indices into
#'   `query` and `ref_seqs`), `identity` and `qcov` (percent), sorted by query
#'   and decreasing identity.
#' @export
#' @examples
#' \donttest{
#' if (requireNamespace("DECIPHER", quietly = TRUE)) {
#'   ref  <- system.file("extdata", "example_reference.fasta", package = "CaliTax")
#'   asvs <- system.file("extdata", "example_asvs.fasta", package = "CaliTax")
#'   hits <- calitax_search(asvs, ref, search = "decipher", threads = 1)
#'   head(hits)
#' }
#' }
calitax_search <- function(query, ref_seqs, search = c("auto", "vsearch", "decipher"),
                           min_identity = 70, min_qcov = 80, strand = c("both", "top"),
                           max_candidates = 100L, threads = 2L, vsearch_bin = NULL) {
  search <- .resolve_search(search[1L], vsearch_bin, verbose = TRUE)
  strand <- match.arg(strand)
  .search_hits(search, .as_dna(query), .as_dna(ref_seqs), min_identity, min_qcov,
               strand, max_candidates, threads, vsearch_bin)
}

.search_hits <- function(search, query, ref_seqs, min_identity, min_qcov, strand,
                         max_candidates, threads, vsearch_bin) {
  if (search == "vsearch") {
    .search_vsearch(query = query, ref_seqs = ref_seqs, min_identity = min_identity,
                    min_qcov = min_qcov, strand = strand, max_candidates = max_candidates,
                    threads = threads, vsearch_bin = vsearch_bin)
  } else {
    .search_decipher(query = query, ref_seqs = ref_seqs, min_identity = min_identity,
                     min_qcov = min_qcov, strand = strand, max_candidates = max_candidates,
                     threads = threads)
  }
}

.empty_hits <- function() {
  data.frame(query = integer(), subject = integer(), identity = numeric(), qcov = numeric())
}

.search_vsearch <- function(query, ref_seqs, min_identity = 70, min_qcov = 80,
                            strand = c("top", "both"), max_candidates = 100L,
                            threads = 2L, vsearch_bin = NULL) {
  strand <- match.arg(strand)
  vbin <- .find_vsearch(vsearch_bin)
  work_dir <- tempfile("calitax_")
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(work_dir, recursive = TRUE, force = TRUE), add = TRUE)

  q_dna <- .as_dna(query)
  r_dna <- .as_dna(ref_seqs)
  names(q_dna) <- as.character(seq_along(q_dna))
  names(r_dna) <- as.character(seq_along(r_dna))
  q_fa <- file.path(work_dir, "query.fa")
  r_fa <- file.path(work_dir, "ref.fa")
  o_ts <- file.path(work_dir, "hits.tsv")
  writeXStringSet(q_dna, q_fa, width = 80)
  writeXStringSet(r_dna, r_fa, width = 80)

  args <- c(
    "--usearch_global", shQuote(q_fa),
    "--db", shQuote(r_fa),
    "--id", as.character(min_identity / 100),
    "--iddef", "2",
    "--strand", if (strand == "both") "both" else "plus",
    "--maxaccepts", as.character(as.integer(max_candidates)),
    "--maxrejects", as.character(max(128L, as.integer(max_candidates) * 2L)),
    "--userout", shQuote(o_ts),
    "--userfields", "query+target+id+qcov+tcov",
    "--threads", as.character(as.integer(threads)),
    "--quiet"
  )
  st <- system2(vbin, args = args)
  if (st != 0L) stop("vsearch --usearch_global failed with exit code ", st, call. = FALSE)

  if (!file.exists(o_ts) || file.info(o_ts)$size == 0) return(.empty_hits())
  dt <- fread(o_ts, col.names = c("query", "subject", "identity", "qcov", "tcov"),
              sep = "\t", showProgress = FALSE)
  dt <- dt[qcov >= min_qcov]
  setorder(dt, query, -identity, -qcov)
  as.data.frame(dt[, list(query, subject, identity, qcov)])
}

.search_decipher <- function(query, ref_seqs, min_identity = 70, min_qcov = 80,
                             strand = c("top", "both"), max_candidates = 100L,
                             threads = 2L, K = 9L) {
  strand <- match.arg(strand)
  q_dna <- .as_dna(query)
  r_dna <- .as_dna(ref_seqs)
  names(q_dna) <- NULL
  names(r_dna) <- NULL
  procs <- as.integer(threads)
  idx <- DECIPHER::IndexSeqs(r_dna, K = K, processors = procs, verbose = FALSE)
  run_one <- function(q) {
    h <- DECIPHER::SearchIndex(q, idx, r_dna, perPatternLimit = as.integer(max_candidates),
                               processors = procs, verbose = FALSE)
    if (!nrow(h)) return(NULL)
    a <- DECIPHER::AlignPairs(q, r_dna, pairs = h, processors = procs, verbose = FALSE)
    qlen <- width(q)[a$Pattern]
    slen <- width(r_dna)[a$Subject]
    pen_l <- pmin(a$PatternStart - 1L, a$SubjectStart - 1L)
    pen_r <- pmin(qlen - a$PatternEnd, slen - a$SubjectEnd)
    data.table(query = a$Pattern, subject = a$Subject,
               identity = round(100 * a$Matches / (a$AlignmentLength + pen_l + pen_r), 1),
               qcov = round(100 * (a$PatternEnd - a$PatternStart + 1) / qlen, 1))
  }
  dt <- rbindlist(list(run_one(q_dna),
                       if (strand == "both") run_one(reverseComplement(q_dna))))
  if (!nrow(dt)) return(.empty_hits())
  dt <- dt[identity >= min_identity & qcov >= min_qcov]
  setorder(dt, query, -identity, -qcov)
  dt <- unique(dt, by = c("query", "subject"))
  dt <- dt[, head(.SD, max_candidates), by = query]
  as.data.frame(dt[, list(query, subject, identity, qcov)])
}
