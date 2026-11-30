# CaliTax 0.1.0

* First release.
* `fit_calitax()` learns per-rank probability models from a reference database.
* `classify_calitax()` names ASVs with calibrated probabilities, a learned scope
  floor and nearest-relative labels for ASVs not named to species.
* `calitax_search()` runs vsearch, or DECIPHER when vsearch isn't installed.
* `calitax_report()` writes a self-contained HTML report.
* `calitax_gap_figure()`, `calitax_tax_table()`, `parse_and_clean_taxonomy()`
  and `check_orf_numts()`.
