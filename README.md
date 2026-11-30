# CaliTax

**Calibrated nearest-neighbour taxonomy for amplicon sequence variants (ASVs).**

CaliTax names ASVs, for example from [dada2](https://benjjneb.github.io/dada2/),
from their nearest neighbours in a reference database. It decides how far down
the taxonomy each ASV can be named using probability models that it calibrates
on your own reference database. It needs no fixed identity cut-offs and no assumptions
about where the barcode gap lies in your group.

* An ASV from a species in the reference is named to species.
* An ASV from a species missing from the reference stops at genus, and is
  labelled with its nearest reference species and how different it is, for
  example `Anopheles sp. nr. bancroftii (3.7%)`.
* An ASV from outside the reference group (off-target amplification) stays
  unassigned.

## Why

Common classifiers handle missing taxa badly:

* **Top hit and fixed thresholds** (BLAST-style, "≥ 97% = species") name many
  missing species as their nearest relative. Barcode gaps also differ between
  groups, so one cut-off doesn't fit all.
* **SINTAX and the RDP naive Bayes classifier** report bootstrap confidence,
  which is often high for a missing species whose genus is well sampled.
* **IDTAXA** is conservative, but its confidence drops at every rank for
  sequences that are 89–97% to the reference. With a database of a single
  family, that leaves obvious members of the family unassigned.

CaliTax learns from the reference what a represented taxon and a missing taxon
look like. It then asks, for each ASV and rank, how likely its nearest-neighbour
call is to be right.

## How it works

1. **Training search.** `fit_calitax()` searches a sample of reference
   sequences (at most 8 per species) against the reference three ways:
   * with only the sequence itself hidden: its taxon is still present;
   * with its whole species hidden: a missing species in a known genus;
   * with its whole taxon at each rank hidden: a missing taxon.
2. **Two features.** For each case, the candidate taxon is the one the
   near-best hits (within 0.5 points of the top hit) agree on. CaliTax records
   `d1`, the identity to that taxon's best hit, and `margin`, how far that
   taxon leads the best hit from any other taxon.
3. **Calibration.** For each rank with enough data, a logistic model with
   natural splines estimates P(correct | d1, margin). Missing-taxon cases are
   weighted to `prior_novel` (default 5%), your expectation of how often an
   ASV's taxon is missing from the reference.
4. **Scope floor.** The lowest identity seen within known taxa sets a floor,
   below which an ASV is treated as outside the reference group.
5. **Classification.** `classify_calitax()` names each rank from the top down
   while the near-best hits agree, the taxon fits the rank above, and
   P(correct) ≥ `min_prob` (default 0.85). Exact ties between taxa stop it.

![Barcode gap in a mosquito COI reference, with ASVs marked](man/figures/barcode_gap.png)

*Barcode gap in MozDB v1.1, a mosquito COI reference (313 bp minibarcode),
from the CaliTax training search. Blue: nearest relative in the same taxon.
Orange: nearest relative in a different taxon. The ticks show 233 ASVs from a
field study, in rows by the rank CaliTax named them to. ASVs in the overlap
are the ones CaliTax stops at a higher rank.*

## Installation

CaliTax needs R ≥ 4.1 and the Bioconductor package Biostrings. For the search,
it uses [vsearch](https://github.com/torognes/vsearch) if it is installed, and
otherwise the Bioconductor package DECIPHER (pure R, about two times slower).

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("Biostrings", "DECIPHER"))
remotes::install_github("JamesHereward/CaliTax")
```

**Optional packages for the report.** The barcode-gap figure and the
interactive parts of the report (sequence pop-ups, export, the identity/margin
chart) need ggplot2, ragg, base64enc and jsonlite. Classification works without
them, and without them the report is still written, just without those parts.
To get the full report:

```r
install.packages(c("ggplot2", "ragg", "base64enc", "jsonlite"))
```

**vsearch (optional, faster).** Install it from the
[vsearch releases](https://github.com/torognes/vsearch/releases) or with
`conda install -c bioconda vsearch`. CaliTax finds it on your `PATH`, or you
can point to it:

```r
options(calitax.vsearch = "C:/tools/vsearch/bin/vsearch.exe")
```

## Quick start

```r
library(CaliTax)

# 1. Fit models to your reference (SINTAX or dada2 format). Do this once per
#    reference database and save the result.
model <- fit_calitax("my_reference.fasta")
model
saveRDS(model, "my_reference_calitax.rds")

# 2. Classify ASVs from a FASTA file ...
res <- classify_calitax("my_asvs.fasta", model, check_coding = TRUE)   # check_coding: COI stop codons

# 3. ... and write the report
calitax_report(res, "calitax_report.html", asvs = "my_asvs.fasta", model = model,
               reference = "My reference")
write.csv(res, "calitax_taxonomy.csv", row.names = FALSE)
```

ASVs can be a FASTA file (as above), a `DNAStringSet`, a named character
vector of sequences, or a dada2 sequence table. With a sequence table, the read
and sample counts go into the report, and `calitax_tax_table()` gives a
taxonomy table for phyloseq:

```r
seqtab <- readRDS("seqtab.nochim.rds")
res <- classify_calitax(seqtab, model, check_coding = TRUE)
calitax_report(res, "calitax_report.html", asvs = seqtab, model = model)
taxa <- calitax_tax_table(res, seqtab)   # rows named by sequence, as in seqtab
```

To try it on the small simulated data set that comes with the package:

```r
ref  <- system.file("extdata", "example_reference.fasta", package = "CaliTax")
asvs <- system.file("extdata", "example_asvs.fasta", package = "CaliTax")
model <- fit_calitax(ref)
res <- classify_calitax(asvs, model)
res[, c("query", "genus", "species", "label", "stopped_by")]
```

See `vignette("CaliTax")` and the help pages (`?fit_calitax`,
`?classify_calitax`, `?calitax_report`).

## Reference database format

CaliTax reads three header formats and detects which one you have:

```
# SINTAX (vsearch/usearch)
>MN123456;tax=k:Metazoa,p:Arthropoda,c:Insecta,o:Diptera,f:Culicidae,g:Aedes,s:Aedes_aegypti;

# dada2 assignTaxonomy() training set (no sequence ID)
>Metazoa;Arthropoda;Insecta;Diptera;Culicidae;Aedes;Aedes_aegypti;

# ID followed by the taxonomy (IDTAXA, QIIME-style)
>MN123456 Root;Metazoa;Arthropoda;Insecta;Diptera;Culicidae;Aedes;Aedes_aegypti
```

The dada2 and ID formats are read by position, as `kingdom`, `phylum`,
`class`, `order`, `family`, `genus`, `species`. A six-level dada2 file ending
at genus works too: CaliTax then names ASVs to genus at most. If your levels
are different, name them with `ranks`, e.g.
`fit_calitax("ref.fasta", ranks = c("phylum", "class", "order", "family", "genus", "species"))`.
To override the detection, use `ref_format = "sintax"`, `"dada2"` or
`"id_taxonomy"`. dada2 headers have no record ID, so best hits are reported
as `ref1`, `ref2` and so on, in file order.

CaliTax tidies the taxonomy as it reads it (`parse_and_clean_taxonomy()`):

* prefixes such as `k__` or `g__` are removed, and empty levels stay empty;
* species given as an epithet only (`aegypti`) get their genus added
  (`Aedes_aegypti`), and spaces in species names become underscores;
* `d:` and `k:` codes are merged;
* names differing only in case (`anopheles` and `Anopheles`) are merged;
* synonym labels that share a single child taxon are merged.

It does not remove anything. Records named only to genus (`Aedes_sp.`) lump
unrelated species, so it is best to remove them before fitting.

### Small references

CaliTax learns from the reference, so the reference needs enough sequences:
roughly 20 or more species, several of them with two or more sequences. With
fewer, `fit_calitax()` warns that it could not fit a species model.
`classify_calitax()` then names only the ranks shared by the whole reference
(e.g. the phylum), and stops with `stopped_by = "no_model"`. To name further
with a small reference, give identity floors, which classify like SINTAX or
BLAST thresholds without probabilities:

```r
res <- classify_calitax(asvs, model,
                        id_floors = c(order = 85, family = 90, genus = 95, species = 98))
```

A reference made only from the best hits of your ASVs has a further problem.
Anything that isn't in it, such as bacteria amplified off-target, can only
match the nearest thing that is. If off-target sequences are common, add
representative ones (e.g. bacterial COI) to the reference so they have
somewhere to go.

## Output

`classify_calitax()` returns one row per ASV:

| Column | Meaning |
|---|---|
| `kingdom` … `species` | The assignment; `NA` below the deepest rank named |
| `label` | The species, or `<lowest taxon> sp. nr. <nearest reference species> (<% difference>)`, or `Unassigned (nearest …)` |
| `p_genus`, `p_species` | Calibrated probability that the call at that rank is correct |
| `best_identity`, `best_hit`, `best_hit_taxonomy` | The best reference hit |
| `leaf_margin` | Margin over the next species |
| `assigned_rank` | Deepest rank named |
| `stopped_by` | `none`, `low_probability`, `ambiguous_hits` (near-best hits split between taxa), `inconsistent_hits`, `identity_floor`, `below_scope_floor` or `no_hits` |
| `nearest_species`, `pct_diff_nearest` | Every reference species within 0.5 points of the best hit, and the % difference |
| `putative_numt` | With `check_coding = TRUE`: a stop codon in every forward frame |

"nr." means "near". It does not mean the ASV belongs to that species. With
`name_unresolved = TRUE`, the label is also written into the species column
(useful in phyloseq).

## The report

`calitax_report()` writes one HTML file that opens in any browser, offline. It
contains:

* counts of ASVs (and reads) named to species, genus and family, and
  unassigned;
* a chart of ASVs per genus, split by the rank they were named to;
* the barcode-gap figure above, with your ASVs marked;
* a chart of identity against margin, with the probability boundary, so you
  can see why each ASV was or wasn't named to species;
* tables by deepest rank, a filter box, and export to CSV or FASTA;
* for each ASV: its sequence, nearest reference species, why it stopped where
  it did, and buttons to copy it, run NCBI BLAST or open the BOLD ID engine.
  Nothing is sent to NCBI or BOLD unless you click.

## Benchmark

On MozDB v1.1 (5,825 mosquito COI sequences), the test hid sequences and
classified them:

* 300 sequences from species that stay in the reference;
* 128 whole species, whose genus stays;
* 4 whole genera (20 species).

| Method | Known species → species (wrong) | Missing species → genus (wrong) | Missing genus → family | Wrong in total |
|---|---|---|---|---|
| Top hit + fixed thresholds | 256 (34) | 24 (56) | 16 | 90 |
| LCA of hits within 1% + thresholds | 209 (6) | 51 (25) | 16 | 31 |
| RDP naive Bayes, bootstrap 80 | 243 (18) | 48 (39) | 20 | 57 |
| SINTAX, cut-off 0.8 | 233 (15) | 43 (47) | 19 | 63 |
| IDTAXA, confidence 60 | 221 (14) | 38 (22) | 0 | 36 |
| **CaliTax** (defaults) | 208 (6) | **72** (19) | 19 | **25** |

CaliTax makes the fewest errors in total, ties with LCA for the fewest on known
species, and places nearly twice as many missing species in the right genus as
IDTAXA. The cost is fewer species-level names. The species it declines to name
are mostly ones whose barcodes overlap with a neighbouring species, where the
evidence can't separate them. Raising `prior_novel` or `min_prob` makes it
more cautious still.

## Citation

If you use CaliTax, please cite this repository:

> Hereward, J. (2026). CaliTax: calibrated nearest-neighbour taxonomic
> classification of amplicon sequence variants. R package version 0.1.2.
> https://github.com/JamesHereward/CaliTax

and the search tool you used: vsearch (Rognes et al. 2016, *PeerJ* 4:e2584)
or DECIPHER (Wright 2016, *The R Journal* 8:352–359).

## Licence

MIT © James Hereward
