# Builds the simulated example data in inst/extdata (run from the package root):
#   example_reference.fasta  SINTAX reference: 6 genera x 6 species, 3-6 sequences each
#   example_asvs.fasta       16 query ASVs
#   example_truth.csv        what each ASV really is
#
# Sequences are 313 bp, codon-aware (no stop codons in frame 1 under the
# invertebrate mitochondrial code) and mutate mostly at third codon positions,
# loosely like a COI barcode. Taxon names are invented.

suppressPackageStartupMessages(library(Biostrings))
set.seed(2026)

n_codons <- 104                      # 312 bp + 1 = 313 bp
bases <- c("A", "C", "G", "T")
probs <- c(0.32, 0.16, 0.14, 0.38)   # AT-rich, as in insect COI
stops <- c("TAA", "TAG")

random_seq <- function() {
  cod <- character(n_codons)
  for (i in seq_len(n_codons)) {
    repeat {
      c3 <- paste(sample(bases, 3, TRUE, probs), collapse = "")
      if (!c3 %in% stops) break
    }
    cod[i] <- c3
  }
  c(strsplit(paste(cod, collapse = ""), "")[[1]], sample(bases, 1, prob = probs))
}

mutate <- function(s, rate) {
  n_mut <- rbinom(1, length(s), rate)
  done <- 0
  while (done < n_mut) {
    pos3 <- runif(1) < 0.8
    pos <- if (pos3) sample(seq(3, 3 * n_codons, 3), 1) else sample(seq_along(s), 1)
    new <- sample(setdiff(bases, s[pos]), 1, prob = probs[bases != s[pos]])
    s2 <- s; s2[pos] <- new
    ci <- (pos - 1) %/% 3
    if (ci < n_codons && paste(s2[ci * 3 + 1:3], collapse = "") %in% stops) next
    s <- s2; done <- done + 1
  }
  s
}

genera <- c("Alphamyia", "Betamyia", "Gammamyia", "Deltamyia", "Epsilomyia", "Zetamyia", "Omegamyia")
epithets <- c("prima", "secunda", "tertia", "quarta", "quinta", "sexta", "septima", "octava")
higher <- "k:Metazoa,p:Arthropoda,c:Insecta,o:Diptera,f:Exampleidae"

root <- random_seq()
ref <- list(); ref_tax <- character(); queries <- list(); truth <- list()
add_query <- function(s, type, g, sp) {
  queries[[length(queries) + 1]] <<- s
  truth[[length(truth) + 1]] <<- data.frame(type = type, genus = g, species = sp)
}

k <- 0
for (gi in seq_along(genera)) {
  g <- genera[gi]
  g_anc <- mutate(root, 0.07)
  n_sp <- if (g == "Omegamyia") 2 else 8          # 6 in the reference + 2 withheld (Omegamyia: all withheld)
  for (si in seq_len(n_sp)) {
    sp <- paste0(g, "_", epithets[si])
    s_anc <- mutate(g_anc, 0.03)
    withheld <- g == "Omegamyia" || si > 6
    if (!withheld) {
      for (j in seq_len(sample(3:6, 1))) {
        k <- k + 1
        ref[[k]] <- mutate(s_anc, 0.004)
        ref_tax[k] <- sprintf("SIM%03d;tax=%s,g:%s,s:%s", k, higher, g, sp)
      }
    }
    if (!withheld && si <= 2 && gi <= 4) add_query(mutate(s_anc, 0.004), "known_species", g, sp)
    if (withheld && g != "Omegamyia" && gi <= 2) add_query(mutate(s_anc, 0.004), "novel_species", g, sp)
    if (g == "Omegamyia") add_query(mutate(s_anc, 0.004), "novel_genus", g, sp)
  }
}
# two off-target sequences: far from everything in the reference
add_query(mutate(root, 0.30), "off_target", NA, NA)
add_query(random_seq(), "off_target", NA, NA)

ref_set <- DNAStringSet(vapply(ref, paste, "", collapse = ""))
names(ref_set) <- ref_tax
q_set <- DNAStringSet(vapply(queries, paste, "", collapse = ""))
names(q_set) <- paste0("ASV", seq_along(q_set))
tr <- do.call(rbind, truth)
tr <- cbind(asv = names(q_set), tr)

dir.create("inst/extdata", recursive = TRUE, showWarnings = FALSE)
writeXStringSet(ref_set, "inst/extdata/example_reference.fasta", width = 80)
writeXStringSet(q_set, "inst/extdata/example_asvs.fasta", width = 80)
write.csv(tr, "inst/extdata/example_truth.csv", row.names = FALSE, na = "")
cat(length(ref_set), "reference sequences;", length(q_set), "ASVs\n")
print(table(tr$type))
