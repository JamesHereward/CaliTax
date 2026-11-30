# CaliTax 0.1.1

* Reference databases in dada2 `assignTaxonomy()` format
  (`>Kingdom;Phylum;...;Genus;Species;`, no sequence ID) are now read
  correctly, as well as SINTAX and "ID then taxonomy" headers. The format is
  detected automatically; set it with `fit_calitax(ref_format = )` or
  `parse_and_clean_taxonomy(format = )`.
* Positional (dada2 / ID) taxonomies are now named from `kingdom` down, so
  six-level genus-level training sets get the right rank names. Empty levels
  keep their position, and `k__`-style prefixes are removed.
* Species given as an epithet only get their genus added.
* Best hits are reported by record ID (`ref1`, `ref2`, ... for dada2 headers).

# CaliTax 0.1.0

* First release.
* `fit_calitax()` learns per-rank probability models from a reference database.
* `classify_calitax()` names ASVs with calibrated probabilities, a learned scope
  floor and nearest-relative labels for ASVs not named to species.
* `calitax_search()` runs vsearch, or DECIPHER when vsearch isn't installed.
* `calitax_report()` writes a self-contained HTML report.
* `calitax_gap_figure()`, `calitax_tax_table()`, `parse_and_clean_taxonomy()`
  and `check_orf_numts()`.
