#' CaliTax: calibrated nearest-neighbour taxonomy for ASVs
#'
#' CaliTax names amplicon sequence variants (ASVs) from their nearest
#' neighbours in a reference database, and decides how far down the taxonomy
#' each ASV can be named from per-rank probability models that are calibrated
#' on the reference itself.
#'
#' The workflow has three steps:
#'
#' 1. [fit_calitax()] learns, for each rank, the probability that the
#'    nearest-neighbour call is correct, from two features: the identity to the
#'    best hit of the candidate taxon, and the margin by which that taxon leads
#'    the next best one. Training cases come from searching the reference
#'    against itself with each sequence hidden ("taxon present") and with its
#'    whole species or genus hidden ("taxon missing").
#' 2. [classify_calitax()] searches the ASVs against the reference and names
#'    each rank, from the top down, while the calibrated probability stays at
#'    or above `min_prob`. ASVs not named to species get a label with their
#'    nearest reference species and the percentage difference.
#' 3. [calitax_report()] writes a self-contained HTML report.
#'
#' Searches use 'vsearch' when it can be found and 'DECIPHER' otherwise; see
#' [calitax_search()].
#'
#' @keywords internal
#' @importFrom Biostrings DNAStringSet readDNAStringSet writeXStringSet width
#'   reverseComplement subseq translate getGeneticCode vcountPattern letterFrequency
#' @importFrom data.table data.table as.data.table rbindlist setorder fread := .N .SD
#' @importFrom stats glm quasibinomial predict coef median quantile na.omit setNames
#' @importFrom utils head tail
"_PACKAGE"

# data.table needs this to treat the package as data.table-aware
.datatable.aware <- TRUE

# Column names used inside data.table and ggplot2 expressions
utils::globalVariables(c(
  ".", "dup_k", "leaf", "orig_i", "V1", "tx", "sub_pos", "query", "subject",
  "identity", "qcov", "starts_upper", "low", "orig", "N", "id", "case_f",
  "cut", "ytop", "label", "err", "y0", "y1", "y", ".data"
))

# SINTAX rank codes and their full names
DEFAULT_RANK_MAP <- c(
  d = "domain", k = "kingdom", p = "phylum", c = "class",
  o = "order", f = "family", g = "genus", s = "species"
)
