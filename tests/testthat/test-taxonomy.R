test_that("SINTAX headers are parsed, with d:/k: merged and case fixed", {
  h <- c(
    "A1;tax=d:Animalia,p:Arthropoda,g:Aedes,s:Aedes_aegypti",
    "A2;tax=k:Animalia,p:Arthropoda,g:aedes,s:aedes_albopictus",
    "A3;tax=k:Animalia,p:Arthropoda,g:Aedes,s:Aedes_aegypti;"
  )
  m <- parse_and_clean_taxonomy(h, verbose = FALSE)
  expect_equal(colnames(m), c("kingdom", "phylum", "genus", "species"))
  expect_equal(unname(m[, "kingdom"]), rep("Animalia", 3))
  expect_equal(unname(m[, "genus"]), rep("Aedes", 3))
  expect_equal(unname(m[2, "species"]), "Aedes_albopictus")
})

test_that("semicolon headers are parsed", {
  h <- c("X1 Root;Metazoa;Arthropoda;Insecta;Diptera;Culicidae;Aedes;Aedes_aegypti")
  m <- parse_and_clean_taxonomy(h, verbose = FALSE)
  expect_equal(unname(m[1, "species"]), "Aedes_aegypti")
  expect_equal(unname(m[1, "kingdom"]), "Metazoa")
})

test_that("dada2 assignTaxonomy headers are parsed by position", {
  h <- c("Metazoa;Arthropoda;Insecta;Diptera;Culicidae;Aedes;aegypti;",
         "Metazoa;Arthropoda;Insecta;Diptera;Culicidae;Culex;Culex pipiens;",
         "Metazoa;Arthropoda;Insecta;Diptera;Culicidae;Anopheles;")
  expect_equal(CaliTax:::.detect_ref_format(h), "dada2")
  m <- parse_and_clean_taxonomy(h, verbose = FALSE)
  expect_equal(colnames(m), c("kingdom", "phylum", "class", "order", "family", "genus", "species"))
  expect_equal(unname(m[, "kingdom"]), rep("Metazoa", 3))
  expect_equal(unname(m[, "species"]), c("Aedes_aegypti", "Culex_pipiens", NA))
  # record IDs: dada2 headers have none
  expect_equal(CaliTax:::.ref_ids(h), c("ref1", "ref2", "ref3"))
})

test_that("genus-level dada2 sets, prefixes and empty levels", {
  h <- c("k__Metazoa;p__Arthropoda;c__Insecta;o__Diptera;f__Culicidae;g__Aedes;",
         "k__Metazoa;p__Arthropoda;c__Insecta;o__Diptera;;g__Culex;")
  m <- parse_and_clean_taxonomy(h, verbose = FALSE)
  expect_equal(colnames(m), c("kingdom", "phylum", "class", "order", "family", "genus"))
  expect_equal(unname(m[, "genus"]), c("Aedes", "Culex"))
  expect_true(is.na(m[2, "family"]))
})

test_that("formats are detected and IDs extracted", {
  s <- "MN1;tax=k:Metazoa,g:Aedes,s:Aedes_aegypti;"
  i <- "MN2 Root;Metazoa;Arthropoda;Insecta;Diptera;Culicidae;Aedes;Aedes_aegypti"
  expect_equal(CaliTax:::.detect_ref_format(s), "sintax")
  expect_equal(CaliTax:::.detect_ref_format(i), "id_taxonomy")
  expect_equal(CaliTax:::.ref_ids(s), "MN1")
  expect_equal(CaliTax:::.ref_ids(i), "MN2")
})

test_that("synonym labels sharing one child are merged", {
  h <- c("A;tax=k:Metazoa,p:Arthropoda,s:S_a", "B;tax=k:Metazoa,p:Arthropoda,s:S_b",
         "C;tax=k:Animalia,p:Arthropoda,s:S_c")
  m <- parse_and_clean_taxonomy(h, verbose = FALSE)
  expect_equal(unique(unname(m[, "kingdom"])), "Metazoa")
})

test_that("stop codons are flagged in every frame", {
  # frame 1: TAA TTA AGT AAG; frame 2: AAT TAA GTA; frame 3: ATT AAG TAA
  x <- c(clean = "ATGGCTGCTGCTGCTGCT", numt = "TAATTAAGTAAG")
  r <- check_orf_numts(x, genetic_code = "5")
  expect_false(r$putative_numt[1])
  expect_true(r$putative_numt[2])
})

test_that("nearest-relative labels are formatted", {
  ranks <- c("family", "genus", "species")
  final <- rbind(c("Culicidae", "Aedes", "Aedes_vexans"),
                 c("Culicidae", "Aedes", NA),
                 c("Culicidae", NA, NA),
                 c(NA, NA, NA))
  colnames(final) <- ranks
  near <- list("Aedes_vexans", c("Aedes_bekkui", "Aedes_lineatopennis"),
               "Verrallina_funerea", "Mansonia_dives")
  lab <- CaliTax:::.nearest_labels(final, near, c(0, 3.8, 9.3, 28.4), ranks)
  expect_equal(lab[1], "Aedes vexans")
  expect_equal(lab[2], "Aedes sp. nr. bekkui / lineatopennis (3.8%)")
  expect_equal(lab[3], "Culicidae sp. nr. Verrallina funerea (9.3%)")
  expect_equal(lab[4], "Unassigned (nearest Mansonia dives, 28.4%)")
})
