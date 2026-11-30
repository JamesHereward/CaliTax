ref   <- system.file("extdata", "example_reference.fasta", package = "CaliTax")
asvs  <- system.file("extdata", "example_asvs.fasta", package = "CaliTax")
truth <- utils::read.csv(system.file("extdata", "example_truth.csv", package = "CaliTax"))

check_calls <- function(res) {
  known <- truth$type == "known_species"
  novel <- truth$type == "novel_species"
  off   <- truth$type %in% c("off_target", "novel_genus")
  # known species are named, and correctly
  expect_true(all(res$species[known] == truth$species[known]))
  # missing species stop at genus, in the right genus, with a "nr." label
  expect_true(all(is.na(res$species[novel])))
  expect_true(all(res$genus[novel] == truth$genus[novel]))
  expect_true(all(grepl(" sp\\. nr\\. ", res$label[novel])))
  # nothing is named to genus for missing genera or off-target sequences
  expect_true(all(is.na(res$genus[off])))
}

test_that("fit and classify with DECIPHER", {
  skip_if_not_installed("DECIPHER")
  m <- fit_calitax(ref, search = "decipher", threads = 1, verbose = FALSE)
  expect_s3_class(m, "calitax_model")
  expect_true(all(c("genus", "species") %in% names(m$models)))
  expect_output(print(m), "CaliTax model")
  res <- classify_calitax(asvs, m, threads = 1, check_coding = TRUE)
  expect_equal(nrow(res), nrow(truth))
  expect_true(all(c("label", "stopped_by", "putative_numt", "p_species") %in% names(res)))
  check_calls(res)

  # re-classify from saved hits, writing labels into the species column
  res2 <- classify_calitax(asvs, m, hits = attr(res, "hits"), name_unresolved = TRUE)
  novel <- truth$type == "novel_species"
  expect_equal(res2$species[novel], res2$label[novel])

  # the report is written
  f <- tempfile(fileext = ".html")
  calitax_report(res, f, asvs = asvs, model = m, reference = "Example")
  expect_true(file.exists(f))
  html <- paste(readLines(f, warn = FALSE), collapse = "\n")
  expect_match(html, "Named to species")
  expect_match(html, "ASV1")
})

test_that("a dada2-format reference gives the same calls", {
  skip_if_not_installed("DECIPHER")
  dna <- Biostrings::readDNAStringSet(ref)
  tax <- parse_and_clean_taxonomy(names(dna), verbose = FALSE)
  # dada2 style: no ID, species as epithet only, trailing semicolon
  epithet <- sub("^[^_]+_", "", tax[, "species"])
  names(dna) <- paste0(apply(cbind(tax[, 1:6], epithet), 1, paste, collapse = ";"), ";")
  f <- tempfile(fileext = ".fasta")
  Biostrings::writeXStringSet(dna, f)
  m <- fit_calitax(f, search = "decipher", threads = 1, verbose = FALSE)
  expect_equal(m$ref_ids[1:2], c("ref1", "ref2"))
  res <- classify_calitax(asvs, m, threads = 1)
  check_calls(res)
  expect_true(all(grepl("^ref[0-9]+$", stats::na.omit(res$best_hit))))
})

test_that("a reference too small for models does not name species", {
  skip_if_not_installed("DECIPHER")
  dna <- Biostrings::readDNAStringSet(ref)
  tiny <- dna[c(1:3, 20:22, 60:61, 100, 140)]          # 10 sequences, too few for models
  expect_warning(m <- fit_calitax(tiny, search = "decipher", threads = 1, verbose = FALSE),
                 "No probability model")
  expect_length(m$models, 0)
  res <- classify_calitax(asvs, m, threads = 1)
  # family is the only rank shared by the whole reference: nothing below it is named
  expect_true(all(is.na(res$genus)))
  expect_true(any(res$stopped_by == "no_model"))
  expect_false(any(res$stopped_by == "none"))
  # with identity floors the user can still name ranks
  res_f <- classify_calitax(asvs, m, hits = attr(res, "hits"),
                            id_floors = c(genus = 90, species = 98))
  expect_true(any(!is.na(res_f$species)))
})

test_that("NA in SINTAX headers is read as missing", {
  m <- parse_and_clean_taxonomy(c("A;tax=k:Metazoa,p:Chordata,g:Homo,s:Homo_sapiens",
                                  "B;tax=k:NA,p:NA,g:Scutigera,s:Scutigera_sp."), verbose = FALSE)
  expect_true(is.na(m[2, "kingdom"]))
  expect_equal(unique(na.omit(m[, "kingdom"])), "Metazoa")
})

test_that("fit and classify with vsearch", {
  skip_if(is.null(CaliTax:::.find_vsearch(required = FALSE)), "vsearch not available")
  m <- fit_calitax(ref, search = "vsearch", threads = 1, verbose = FALSE)
  res <- classify_calitax(asvs, m, threads = 1)
  check_calls(res)
})

test_that("tax table has ranks as columns", {
  res <- data.frame(query = c("a", "b"), kingdom = "Metazoa", genus = c("Aedes", NA), species = NA,
                    label = "x")
  tt <- calitax_tax_table(res)
  expect_equal(colnames(tt), c("kingdom", "genus", "species"))
  expect_equal(rownames(tt), c("a", "b"))
})
