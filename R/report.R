#' HTML report of a CaliTax classification
#'
#' Writes a single self-contained HTML page (no internet connection needed to
#' view it) that summarises a [classify_calitax()] result:
#'
#' * counts of ASVs named to species, genus, family and higher, and
#'   unassigned (with reads, if available);
#' * a chart of ASVs per genus, split by the rank they were named to;
#' * with `model`: the barcode-gap figure from [calitax_gap_figure()], with each
#'   ASV marked, and a chart of identity against margin for every ASV that
#'   reached the species step, with the `min_prob` boundary of the species
#'   model;
#' * tables of ASVs by deepest rank. Genus-only and family-only ASVs are also
#'   grouped by their nearest reference species, which can reveal unsampled
#'   species;
#' * a filter box, and buttons to export the ASVs shown as CSV or FASTA;
#' * with `asvs`: clicking an ASV opens its sequence, nearest reference species
#'   and why it stopped where it did, with buttons to copy it, run NCBI BLAST,
#'   open the NCBI BLAST form, or open the BOLD identification engine.
#'
#' Reads and sample counts come from `seqtab`, from `abundance`, or from a
#' dada2 sequence table passed to [classify_calitax()].
#'
#' The BLAST button sends the sequence to NCBI; nothing is sent unless it is
#' clicked.
#'
#' @param res Result of [classify_calitax()].
#' @param file HTML file to write.
#' @param asvs Optional ASV sequences as passed to [classify_calitax()];
#'   enables the sequence pop-up, export and the identity/margin chart.
#' @param seqtab Optional dada2 sequence table (samples in rows, sequences as
#'   column names); needs `asvs`.
#' @param abundance Optional reads per ASV, named by ASV.
#' @param model Optional `calitax_model` used for the classification; enables
#'   the barcode-gap figure, the nearest-reference table and the probability
#'   boundary.
#' @param title Page title.
#' @param reference Name of the reference database, shown in the header.
#' @return The path of the HTML file, invisibly.
#' @export
#' @examples
#' \donttest{
#' ref  <- system.file("extdata", "example_reference.fasta", package = "CaliTax")
#' asvs <- system.file("extdata", "example_asvs.fasta", package = "CaliTax")
#' if (requireNamespace("DECIPHER", quietly = TRUE)) {
#'   model <- fit_calitax(ref, threads = 1, verbose = FALSE)
#'   res <- classify_calitax(asvs, model, threads = 1)
#'   out <- calitax_report(res, tempfile(fileext = ".html"), asvs = asvs, model = model,
#'                         reference = "Example reference")
#'   # utils::browseURL(out)
#' }
#' }
calitax_report <- function(res, file = "calitax_report.html",
                           asvs = NULL, seqtab = NULL, abundance = NULL,
                           model = NULL,
                           title = "CaliTax classification report",
                           reference = NULL) {
  st <- attr(res, "settings")
  if (is.null(st)) stop("`res` must be the result of classify_calitax().", call. = FALSE)
  if (!is.null(asvs)) {
    asvs <- .as_dna(asvs)
    names(asvs) <- sub(";.*$", "", names(asvs))
  }
  rank_cols <- intersect(c("domain", "kingdom", "phylum", "class", "order", "family", "genus", "species"),
                         names(res))
  leaf <- tail(rank_cols, 1L)
  n <- nrow(res)
  ids <- if (!is.null(res$query)) res$query else rownames(res)

  # ---- reads / samples per ASV (optional) ----
  reads <- samples <- NULL
  if (!is.null(seqtab)) {
    if (is.null(asvs)) stop("Pass asvs (the sequences classified) together with seqtab.", call. = FALSE)
    seq_chr <- as.character(asvs)[match(ids, names(asvs))]
    j <- match(seq_chr, colnames(seqtab))
    reads   <- ifelse(is.na(j), NA, colSums(seqtab)[j])
    samples <- ifelse(is.na(j), NA, colSums(seqtab > 0)[j])
  } else if (!is.null(abundance)) {
    reads <- unname(abundance[ids])
  } else if (!is.null(attr(res, "abundance"))) {
    reads <- attr(res, "abundance")$reads
    samples <- attr(res, "abundance")$samples
  }
  has_reads <- !is.null(reads)

  # ---- deepest rank (ignoring labels written into the species column) ----
  m <- as.matrix(res[, rank_cols, drop = FALSE])
  if (isTRUE(st$name_unresolved)) m[grepl(" sp\\. nr\\. ", m[, leaf]), leaf] <- NA
  k <- rowSums(!is.na(m))
  deepest <- ifelse(k == 0, "unassigned", rank_cols[pmax(k, 1)])

  esc <- function(x) { x <- as.character(x); x[is.na(x)] <- ""
    x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE)
    gsub(">", "&gt;", x, fixed = TRUE) }
  nice <- function(x) gsub("_", " ", x)
  fmt_id <- function(x) ifelse(is.na(x), "", sprintf("%.1f%%", x))
  fmt_p  <- function(x) ifelse(is.na(x), "", sprintf("%.2f", x))
  fmt_n  <- function(x) ifelse(is.na(x), "", formatC(x, format = "d", big.mark = ","))
  why <- function(s, d) {
    nxt <- rank_cols[pmin(match(d, rank_cols) + 1L, length(rank_cols))]
    out <- switch(s,
      low_probability   = sprintf("P(%s) below %s", nxt, st$min_prob),
      ambiguous_hits    = sprintf("near-best hits split between several %s",
                                  switch(nxt, species = "species", genus = "genera", family = "families",
                                         class = "classes", phylum = "phyla", paste0(nxt, "s"))),
      inconsistent_hits = "hits disagree with the higher-rank taxonomy",
      identity_floor    = sprintf("identity below the %s floor", nxt),
      below_scope_floor = sprintf("below the scope floor (%.1f%%): probably outside the reference group", st$scope_floor),
      no_hits           = "no reference hit",
      no_model          = sprintf("no probability model for %s: the reference is too small to fit one", nxt),
      none = "", s)
    if (is.null(out)) "" else out
  }
  why_v <- function(s, d) vapply(seq_along(s), function(i) why(s[i], d[i]), "")
  p_next <- function(i, d) {     # probability at the rank where it stopped
    nxt <- rank_cols[pmin(match(d, rank_cols) + 1L, length(rank_cols))]
    vapply(seq_along(i), function(z) { cn <- paste0("p_", nxt[z])
      if (cn %in% names(res)) res[[cn]][i[z]] else NA_real_ }, 0)
  }
  table_html <- function(header, rows, num = integer()) {
    th <- paste0("<th", ifelse(seq_along(header) %in% num, " class='n'", ""), ">", header, "</th>", collapse = "")
    body <- apply(rows, 1, function(r) paste0("<tr>", paste0("<td", ifelse(seq_along(r) %in% num, " class='n'", ""),
                                                          ">", r, "</td>", collapse = ""), "</tr>"))
    paste0("<div class='tw'><table><thead><tr>", th, "</tr></thead><tbody>",
           paste(body, collapse = "\n"), "</tbody></table></div>")
  }
  # ---- sequences for the popup ----
  seq_map <- NULL
  if (!is.null(asvs)) {
    s_chr <- as.character(asvs)
    s_ids <- if (!is.null(names(s_chr))) sub(";.*$", "", names(s_chr)) else ids
    seq_map <- setNames(toupper(unname(s_chr)), s_ids)
  }
  asv_list <- function(i) paste(vapply(i, function(z) asv_cell(z), ""), collapse = ", ")
  asv_cell <- function(i) {
    if (is.null(seq_map)) return(esc(ids[i]))
    ok <- ids[i] %in% names(seq_map)
    ifelse(ok, sprintf("<button class='asv' data-id='%s' title='Show sequence'>%s</button>", esc(ids[i]), esc(ids[i])),
           esc(ids[i]))
  }
  reads_cols <- function(i) if (has_reads) cbind(fmt_n(reads[i]), if (!is.null(samples)) fmt_n(samples[i])) else NULL
  reads_head <- if (has_reads) c("Reads", if (!is.null(samples)) "Samples") else character()

  sections <- character()
  # ---- species ----
  i_sp <- which(deepest == leaf)
  if (length(i_sp)) {
    g <- split(i_sp, res[[leaf]][i_sp])
    g <- g[order(-vapply(g, function(x) if (has_reads) sum(reads[x], na.rm = TRUE) else length(x), 0), names(g))]
    pcol <- paste0("p_", leaf)
    rows <- t(vapply(names(g), function(s) { x <- g[[s]]
      idr <- range(res$best_identity[x], na.rm = TRUE)
      c(paste0("<i>", esc(nice(s)), "</i>"),
        if ("genus" %in% rank_cols) esc(res$genus[x[1]]) else NULL,
        length(x),
        if (has_reads) fmt_n(sum(reads[x], na.rm = TRUE)) else NULL,
        if (!is.null(samples)) fmt_n(max(samples[x], na.rm = TRUE)) else NULL,
        if (idr[1] == idr[2]) fmt_id(idr[1]) else paste0(fmt_id(idr[1]), "&ndash;", fmt_id(idr[2])),
        if (pcol %in% names(res)) fmt_p(min(res[[pcol]][x], na.rm = TRUE)) else "",
        paste0("<span class='ids'>", asv_list(x), "</span>"))
    }, character(5 + ("genus" %in% rank_cols) + has_reads + !is.null(samples))))
    hdr <- c("Species", if ("genus" %in% rank_cols) "Genus", "ASVs", if (has_reads) "Reads",
             if (!is.null(samples)) "Max samples", "Identity to reference", "Lowest P(species)", "ASV IDs")
    nums <- which(hdr %in% c("ASVs", "Reads", "Max samples", "Identity to reference", "Lowest P(species)"))
    sections <- c(sections, sprintf(
      "<details open><summary><h2>Named to species <span class='c'>%d ASVs &middot; %d species</span></h2></summary>%s</details>",
      length(i_sp), length(g), table_html(hdr, rows, nums)))
  }
  # ---- each higher rank ----
  for (rk in rev(head(rank_cols, -1L))) {
    i_r <- which(deepest == rk)
    if (!length(i_r)) next
    i_r <- i_r[order(res[[rk]][i_r], -res$best_identity[i_r])]
    rows <- cbind(asv_cell(i_r), esc(nice(res[[rk]][i_r])), esc(res$label[i_r]),
                  fmt_id(res$best_identity[i_r]), fmt_p(p_next(i_r, rep(rk, length(i_r)))),
                  reads_cols(i_r), esc(why_v(res$stopped_by[i_r], rep(rk, length(i_r)))))
    nxt <- rank_cols[match(rk, rank_cols) + 1L]
    hdr <- c("ASV", tools::toTitleCase(rk), "Label (nearest reference, % difference)", "Identity",
             sprintf("P(%s)", nxt), reads_head, "Why it stopped here")
    # grouped by nearest reference species (several ASVs near the same species
    # may be one unsampled species)
    by_near <- ""
    if ("nearest_species" %in% names(res)) {
      gk <- paste(res[[rk]][i_r], res$nearest_species[i_r], sep = "\r")
      gs <- split(i_r, gk)
      gs <- gs[order(-lengths(gs), names(gs))]
      nr <- t(vapply(gs, function(x) {
        pd <- range(res$pct_diff_nearest[x], na.rm = TRUE)
        c(esc(nice(res[[rk]][x[1]])),
          paste0("<i>", esc(gsub("\\|", " / ", nice(res$nearest_species[x[1]]))), "</i>"),
          length(x),
          if (pd[1] == pd[2]) sprintf("%.1f%%", pd[1]) else sprintf("%.1f&ndash;%.1f%%", pd[1], pd[2]),
          paste0("<span class='ids'>", asv_list(x), "</span>"))
      }, character(5)))
      by_near <- paste0("<h3 class='sh'>By nearest reference species</h3>",
                        table_html(c(tools::toTitleCase(rk), "Nearest reference species", "ASVs",
                                     "% difference", "ASV IDs"), nr, c(3, 4)),
                        "<h3 class='sh'>Each ASV</h3>")
    }
    sections <- c(sections, sprintf(
      "<details open><summary><h2>Named to %s only <span class='c'>%d ASVs &middot; %d %s</span></h2></summary>%s%s</details>",
      rk, length(i_r), length(unique(res[[rk]][i_r])),
      if (length(unique(res[[rk]][i_r])) == 1L) rk else switch(rk, genus = "genera", family = "families",
                                                               class = "classes", paste0(rk, "s")),
      by_near, table_html(hdr, rows, c(4, 5, if (has_reads) 6:(5 + length(reads_head))))))
  }
  # ---- unassigned ----
  i_u <- which(deepest == "unassigned")
  if (length(i_u)) {
    i_u <- i_u[order(-res$best_identity[i_u])]
    numt <- if ("putative_numt" %in% names(res)) ifelse(res$putative_numt[i_u], "stop codon", "") else NULL
    rows <- cbind(asv_cell(i_u), esc(nice(sub(".*;", "", res$best_hit_taxonomy[i_u]))),
                  fmt_id(res$best_identity[i_u]), reads_cols(i_u),
                  esc(vapply(res$stopped_by[i_u], why, "", d = "kingdom")), numt)
    hdr <- c("ASV", "Nearest reference", "Identity", reads_head, "Why unassigned", if (!is.null(numt)) "NUMT check")
    sections <- c(sections, sprintf(
      "<details open><summary><h2>Unassigned <span class='c'>%d ASVs</span></h2></summary>%s</details>",
      length(i_u), table_html(hdr, rows, c(3, if (has_reads) 4:(3 + length(reads_head))))))
  }

  # ---- summary tiles ----
  lev <- c(rev(rank_cols), "unassigned")
  cnt <- table(factor(deepest, lev))
  cnt <- cnt[cnt > 0 | names(cnt) %in% c(leaf, "genus", "family", "unassigned")]
  tiles <- paste0(vapply(names(cnt), function(r) {
    rd <- if (has_reads) sprintf("<div class='sub'>%s reads (%.1f%%)</div>",
                                 fmt_n(sum(reads[deepest == r], na.rm = TRUE)),
                                 100 * sum(reads[deepest == r], na.rm = TRUE) / sum(reads, na.rm = TRUE)) else ""
    lab <- if (r == "unassigned") "Unassigned" else paste("To", r)
    sprintf("<div class='tile'><div class='lab'>%s</div><div class='num'>%d</div><div class='sub'>%.0f%% of ASVs</div>%s</div>",
            lab, cnt[[r]], 100 * cnt[[r]] / n, rd)
  }, ""), collapse = "")
  set_txt <- paste(c(
    if (!is.null(reference)) paste("Reference:", esc(reference)),
    sprintf("%d ASVs", n),
    sprintf("min P = %s", st$min_prob),
    sprintf("prior_novel = %s", st$prior_novel),
    sprintf("scope floor %.1f%%", st$scope_floor),
    if (length(st$id_floors)) paste("identity floors", paste(names(st$id_floors), st$id_floors, collapse = ", ")) else "no identity floors",
    sprintf("search: %s", st$search),
    format(Sys.Date(), "%d %b %Y")), collapse = " &middot; ")

  # ---- chart: ASVs per genus, by how far they were named ----
  seg_col <- c(species = "var(--sp)", genus = "#1baf7a", higher = "#7a5c00", unassigned = "#c3c2b7")   # same as the gap-figure ticks
  seg_lab <- c(species = paste("Named to", leaf), genus = "Genus only", higher = "Family or higher only",
               unassigned = "Unassigned")
  grp <- ifelse(deepest == leaf, "species", ifelse(deepest == "genus", "genus",
                ifelse(deepest == "unassigned", "unassigned", "higher")))
  row_name <- ifelse(grp %in% c("species", "genus") & "genus" %in% rank_cols, paste0("<i>", esc(res$genus), "</i>"),
              ifelse(grp == "higher", vapply(seq_len(n), function(i) {
                       r <- deepest[i]; if (!r %in% rank_cols) return("")
                       sprintf("%s <span class='rk'>(%s only)</span>", esc(res[[r]][i]), r) }, ""),
                     ifelse(grp == "unassigned", "Unassigned", esc(res[[leaf]]))))
  by_row <- split(seq_len(n), row_name)
  tot <- vapply(by_row, length, 1L)
  is_un <- names(by_row) == "Unassigned"; is_hi <- grepl("only\\)", names(by_row))
  ord <- order(is_un, is_hi, -tot, names(by_row))
  maxn <- max(tot)
  bars <- vapply(ord, function(o) {
    ix <- by_row[[o]]
    segs <- vapply(names(seg_col), function(g) {
      k <- sum(grp[ix] == g); if (!k) return("")
      tip <- sprintf("%s: %d ASV%s%s", seg_lab[[g]], k, if (k > 1) "s" else "",
                     if (has_reads) sprintf(" (%s reads)", fmt_n(sum(reads[ix][grp[ix] == g], na.rm = TRUE))) else "")
      sprintf("<span class='seg' style='flex:%d;background:%s' data-tip='%s'></span>", k, seg_col[[g]], esc(tip))
    }, "")
    sprintf("<div class='br'><div class='bl'>%s</div><div class='bt'><div class='bf' style='width:%.2f%%'>%s</div></div><div class='bn'>%d</div></div>",
            names(by_row)[o], 100 * tot[[o]] / maxn, paste(segs, collapse = ""), tot[[o]])
  }, "")
  used <- names(seg_col)[names(seg_col) %in% grp]
  legend <- paste0("<div class='lg'>", paste0(sprintf("<span><i style='background:%s'></i>%s</span>",
                                                     seg_col[used], seg_lab[used]), collapse = ""), "</div>")
  chart <- paste0("<section class='card'><h2>ASVs by genus, and how far each was named</h2>",
                  "<div class='cs'>Bar length = number of ASVs. Hover a segment for its count.</div>",
                  legend, paste(bars, collapse = ""), "</section>")

  # ---- barcode gap figure (embedded PNG) ----
  fig <- ""
  if (!is.null(model)) {
    png_file <- tryCatch(calitax_gap_figure(model, res, reference = if (is.null(reference)) "the reference" else reference),
                         error = function(e) { message("Gap figure skipped: ", conditionMessage(e)); NULL })
    if (!is.null(png_file) && requireNamespace("base64enc", quietly = TRUE)) {
      fig <- paste0("<section class='card'><h2>Barcode gap in the reference</h2>",
                    "<div class='cs'>How similar each reference sequence is to its nearest relative in the same ",
                    "taxon (blue) and in a different taxon (orange). ASVs to the right of the overlap can be named ",
                    "with confidence; ASVs in the overlap are where CaliTax stops at a higher rank.</div>",
                    "<img class='fig' alt='Barcode gap density plot for genus and species' src='data:image/png;base64,",
                    base64enc::base64encode(png_file), "'></section>")
    }
  }

  css <- "
:root{--bg:#fff;--fg:#1d1d1f;--mut:#6b6b70;--line:#e4e4e7;--tile:#f6f6f8;--acc:#2a78d6;--row:#fafafb;--sp:#2b2b2e}
@media (prefers-color-scheme:dark){:root{--bg:#161618;--fg:#ececee;--mut:#9a9aa2;--line:#2e2e33;--tile:#1f1f23;--acc:#6aa5ec;--row:#1b1b1e;--sp:#e4e4e7}}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--fg);font:14px/1.45 'Segoe UI',system-ui,sans-serif}
main{max-width:1180px;margin:0 auto;padding:28px 24px 60px}
h1{font-size:24px;margin:0 0 4px}.meta{color:var(--mut);font-size:13px;margin-bottom:20px}
.tiles{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));gap:12px;margin-bottom:18px}
.tile{background:var(--tile);border-radius:10px;padding:12px 14px}.lab{color:var(--mut);font-size:12px;text-transform:capitalize}
.num{font-size:28px;font-weight:600;font-variant-numeric:tabular-nums}.sub{color:var(--mut);font-size:12px}
.filter{width:100%;max-width:360px;padding:8px 10px;border:1px solid var(--line);border-radius:8px;background:var(--bg);color:var(--fg);font:inherit;margin:6px 0 8px}
details{border-top:1px solid var(--line);padding-top:6px;margin-top:14px}summary{cursor:pointer;list-style:none}
summary::-webkit-details-marker{display:none}summary h2{display:inline;font-size:17px}
summary h2::before{content:'\\25B8';display:inline-block;width:16px;color:var(--mut);transition:transform .15s}
details[open] summary h2::before{transform:rotate(90deg)}
.c{color:var(--mut);font-weight:400;font-size:13px;margin-left:6px}
.tw{overflow-x:auto;margin-top:8px}table{border-collapse:collapse;width:100%;font-size:13px}
th{position:sticky;top:0;background:var(--bg);text-align:left;font-weight:600;color:var(--mut);border-bottom:1px solid var(--line);padding:6px 8px;white-space:nowrap}
td{padding:5px 8px;border-bottom:1px solid var(--line);vertical-align:top}tbody tr:hover{background:var(--row)}
.n{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}.ids{color:var(--mut);font-size:12px}
.note{color:var(--mut);font-size:12px;margin-top:26px}
.card{border:1px solid var(--line);border-radius:12px;padding:16px 18px;margin:0 0 16px}
.card h2{font-size:16px;margin:0 0 2px}.cs{color:var(--mut);font-size:12px;margin-bottom:10px}
.lg{display:flex;flex-wrap:wrap;gap:14px;font-size:12px;color:var(--mut);margin-bottom:10px}
.lg i{display:inline-block;width:10px;height:10px;border-radius:2px;margin-right:6px;vertical-align:-1px}
.br{display:grid;grid-template-columns:190px 1fr 40px;align-items:center;gap:10px;padding:3px 0}
.bl{font-size:13px;white-space:nowrap;overflow:hidden;text-overflow:ellipsis}.rk{color:var(--mut);font-size:12px}
.bt{height:16px}.bf{display:flex;gap:2px;height:100%;min-width:6px}
.seg{height:100%}.seg:first-child{border-radius:4px 0 0 4px}.seg:last-child{border-radius:0 4px 4px 0}
.seg:only-child{border-radius:4px}.seg:hover{filter:brightness(1.12)}
.bn{font-size:13px;font-variant-numeric:tabular-nums;color:var(--mut)}
#tip{position:fixed;pointer-events:none;background:var(--fg);color:var(--bg);font-size:12px;padding:5px 8px;border-radius:6px;display:none;z-index:9}
img.fig{width:100%;height:auto;border-radius:8px;display:block}
button.asv{font:inherit;color:var(--acc);background:none;border:0;padding:0;cursor:pointer;text-decoration:underline;text-underline-offset:2px}
dialog{border:1px solid var(--line);border-radius:12px;padding:18px 20px;max-width:min(720px,92vw);width:100%;background:var(--bg);color:var(--fg)}
dialog::backdrop{background:rgba(0,0,0,.35)}
.dh{display:flex;justify-content:space-between;align-items:baseline;gap:12px}.dh h3{margin:0;font-size:16px}
.dl{color:var(--mut);font-size:13px;margin:2px 0 10px}
.seq{font:12px/1.5 Consolas,'Courier New',monospace;background:var(--tile);border-radius:8px;padding:10px 12px;word-break:break-all;white-space:pre-wrap;max-height:40vh;overflow:auto;margin:0}
.btns{display:flex;gap:8px;margin-top:12px;align-items:center}
.btns button{font:inherit;font-size:13px;padding:6px 12px;border-radius:7px;border:1px solid var(--line);background:var(--bg);color:var(--fg);cursor:pointer}
.btns button.pri{background:var(--acc);border-color:var(--acc);color:#fff}
.btns .hint{color:var(--mut);font-size:12px;margin-left:auto}
.x{font:inherit;font-size:18px;line-height:1;background:none;border:0;color:var(--mut);cursor:pointer}
.fr{display:flex;flex-wrap:wrap;align-items:center;gap:10px}.fr .filter{margin:6px 0}
.xb{display:flex;gap:8px;align-items:center}.xb button{font:inherit;font-size:13px;padding:6px 12px;border-radius:7px;border:1px solid var(--line);background:var(--bg);color:var(--fg);cursor:pointer}
.hint{color:var(--mut);font-size:12px}
h3.sh{font-size:13px;color:var(--mut);font-weight:600;margin:12px 0 0}
#dhits table{font-size:12px}#dhits th{position:static}
#sc svg{display:block;max-height:380px}"
  js <- "document.getElementById('q').addEventListener('input',function(){var v=this.value.toLowerCase();
document.querySelectorAll('tbody tr').forEach(function(r){r.style.display=r.textContent.toLowerCase().indexOf(v)>-1?'':'none'})});
var tip=document.getElementById('tip');
document.addEventListener('mousemove',function(e){if(e.target.closest('.pt'))return;var s=e.target.closest('.seg');if(!s){tip.style.display='none';return}
 tip.textContent=s.dataset.tip;tip.style.display='block';tip.style.left=(e.clientX+12)+'px';tip.style.top=(e.clientY+12)+'px'})"
  # popup: sequence, nearest references, Copy, BLAST, BOLD; plus export and scatter data
  scatter <- export_html <- ""
  if (!is.null(seq_map) && requireNamespace("jsonlite", quietly = TRUE)) {
    export_html <- paste0("<span class='xb'><button id='xcsv'>Export shown as CSV</button>",
                          "<button id='xfa'>Export shown as FASTA</button><span class='hint' id='xmsg'></span></span>")
    i_pop <- which(ids %in% names(seq_map))
    # nearest reference species per ASV (from the search CaliTax ran)
    hits <- attr(res, "hits")
    top_hits <- vector("list", n)
    if (!is.null(hits) && !is.null(model) && nrow(hits)) {
      rt <- model$ref_tax
      rn <- if (!is.null(model$ref_ids)) model$ref_ids else .ref_ids(names(model$ref_seqs))
      hq <- split(hits, factor(hits$query, levels = seq_len(n)))
      for (i in seq_len(n)) {
        h <- hq[[i]]; if (!nrow(h)) next
        sp <- rt[h$subject, ncol(rt)]
        o <- !duplicated(sp)
        cnt <- table(sp)
        top <- head(which(o), 6)
        top_hits[[i]] <- lapply(top, function(t) list(nice(sp[t]), h$identity[t], as.integer(cnt[[sp[t]]]), rn[h$subject[t]]))
      }
    }
    csv_cols <- intersect(c(rank_cols, "label", "best_identity", "p_genus", "p_species", "stopped_by",
                            "nearest_species", "pct_diff_nearest"), names(res))
    csv_q <- function(v) { v <- as.character(v); v[is.na(v)] <- ""
      ifelse(grepl("[\",\n]", v), paste0("\"", gsub("\"", "\"\"", v), "\""), v) }
    csv_line <- do.call(paste, c(list(csv_q(ids), csv_q(deepest)), lapply(csv_cols, function(cc) csv_q(res[[cc]])),
                                 sep = ","))      # sequence is appended in the browser
    num <- function(x) ifelse(is.na(x), NA, round(x, 3))
    pcol_l <- paste0("p_", leaf)
    asvd <- lapply(i_pop, function(i) list(
      s = unname(seq_map[ids[i]]), l = if (is.na(res$label[i])) "" else res$label[i], rk = deepest[i],
      tax = paste(stats::na.omit(m[i, ]), collapse = " > "),
      id = num(res$best_identity[i]),
      mg = if ("leaf_margin" %in% names(res)) num(res$leaf_margin[i]) else NA,
      p = if (pcol_l %in% names(res)) num(res[[pcol_l]][i]) else NA,
      w = why(res$stopped_by[i], deepest[i]),
      h = if (is.null(top_hits[[i]])) list() else top_hits[[i]],
      c = csv_line[i]))
    names(asvd) <- ids[i_pop]
    data_js <- paste0("var ASVD=", jsonlite::toJSON(asvd, auto_unbox = TRUE, na = "null", digits = NA), ";",
                      "var CSVH=", jsonlite::toJSON(paste(c("asv", "deepest_rank", csv_cols, "sequence"), collapse = ",")),
                      ";", "var SEQ=ASVD;")

    # P(species) = min_prob boundary in identity x margin, from the fitted model
    bnd <- list()
    fit <- if (!is.null(model)) model$models[[leaf]] else NULL
    if (!is.null(fit)) {
      fr <- fit$feature_range
      mg_grid <- seq(0, 15, by = 0.05)
      for (d in seq(80, 100, by = 0.1)) {
        nd <- data.frame(d1 = pmin(pmax(d, fr$d1[1]), fr$d1[2]), margin = pmin(pmax(mg_grid, fr$margin[1]), fr$margin[2]))
        p <- as.numeric(stats::predict(fit, nd, type = "response"))
        j <- which(p >= st$min_prob)[1]
        if (!is.na(j)) bnd[[length(bnd) + 1]] <- c(d, mg_grid[j])
      }
    }
    data_js <- paste0(data_js, "var BND=", jsonlite::toJSON(bnd), ";var MINP=", st$min_prob, ";var LEAF='", leaf, "';")
    n_sc <- sum(!is.na(res$leaf_margin[i_pop]))
    scatter <- paste0("<section class='card'><h2>Why each ASV was or wasn't named to ", leaf, "</h2>",
                      "<div class='cs'>Identity to the best reference hit against the margin: how far that species ",
                      "leads the next-best species. Above the line, P(", leaf, ") &ge; ", st$min_prob,
                      " and CaliTax names the species. Click a point to open its sequence. ", n_sc,
                      " ASVs reached the ", leaf, " step; margins above 6 points are drawn at 6.</div>",
                      "<div class='lg' id='sclg'></div><div id='sc'></div></section>")

    js <- paste0(js, ";", data_js, "
var dlg=document.getElementById('dlg'),cur=null;
function openAsv(id){cur=id;var d=ASVD[id];document.getElementById('dt').textContent=id;
 document.getElementById('dlab').textContent=d.l+'  \\u00b7  '+d.s.length+' bp';
 document.getElementById('dtax').textContent=d.tax?d.tax:'Unassigned';
 document.getElementById('dwhy').textContent=d.w?('Stopped here: '+d.w):'';
 var t='';if(d.h&&d.h.length){t='<table><thead><tr><th>Nearest reference species</th><th class=n>Identity</th><th class=n>Seqs in hits</th><th>Best record</th></tr></thead><tbody>';
  d.h.forEach(function(r){t+='<tr><td><i>'+r[0]+'</i></td><td class=n>'+r[1].toFixed(1)+'%</td><td class=n>'+r[2]+'</td><td class=ids>'+r[3]+'</td></tr>'});t+='</tbody></table>'}
 document.getElementById('dhits').innerHTML=t;
 document.getElementById('dseq').textContent=d.s;document.getElementById('dmsg').textContent='';dlg.showModal()}
document.addEventListener('click',function(e){var b=e.target.closest('button.asv');if(!b)return;openAsv(b.dataset.id)});
function fasta(id){return '>'+id+'\\n'+ASVD[id].s}
function copyText(t,msg){return navigator.clipboard.writeText(t).then(function(){document.getElementById('dmsg').textContent=msg})}
document.getElementById('dbold').onclick=function(){copyText(fasta(cur),'FASTA copied: paste it into BOLD').catch(function(){});
 window.open('https://id.boldsystems.org/','_blank')};
function shownIds(){var s=new Set();document.querySelectorAll('main tbody tr').forEach(function(r){if(r.style.display==='none'||r.closest('details:not([open])'))return;
 r.querySelectorAll('button.asv').forEach(function(b){s.add(b.dataset.id)})});return Array.from(s)}
function save(name,text,type){var a=document.createElement('a');a.href=URL.createObjectURL(new Blob([text],{type:type}));a.download=name;
 document.body.appendChild(a);a.click();setTimeout(function(){URL.revokeObjectURL(a.href);a.remove()},0)}
document.getElementById('xcsv').onclick=function(){var ids=shownIds();save('calitax_asvs.csv',CSVH+'\\n'+ids.map(function(i){return ASVD[i].c+','+ASVD[i].s}).join('\\n')+'\\n','text/csv');
 document.getElementById('xmsg').textContent=ids.length+' ASVs exported'};
document.getElementById('xfa').onclick=function(){var ids=shownIds();save('calitax_asvs.fasta',ids.map(fasta).join('\\n')+'\\n','text/plain');
 document.getElementById('xmsg').textContent=ids.length+' ASVs exported'};
(function(){var el=document.getElementById('sc');if(!el)return;
 var pts=Object.keys(ASVD).filter(function(k){return ASVD[k].mg!==null&&ASVD[k].id!==null}).map(function(k,i){return {k:k,d:ASVD[k],i:i}});
 if(!pts.length){el.parentNode.style.display='none';return}
 var col={species:'var(--sp)',genus:'#1baf7a',family:'#7a5c00'},lab={species:'Named to '+LEAF,genus:'Genus only',family:'Family or higher only'};
 var rkOf=function(r){return r===LEAF?'species':(r==='genus'?'genus':'family')};
 var cap=6,W=1000,H=340,L=52,R=16,T=12,B=40;
 var xmin=Math.floor(Math.min.apply(null,pts.map(function(p){return p.d.id}))-0.5),xmax=100.2;
 var X=function(v){return L+(v-xmin)/(xmax-xmin)*(W-L-R)},Y=function(v){return T+(1-Math.min(v,cap)/cap)*(H-T-B)};
 var s='<svg viewBox=\"0 0 '+W+' '+H+'\" width=\"100%\" role=\"img\" aria-label=\"Identity against margin for each ASV\">';
 for(var g=Math.ceil(xmin);g<=100;g++){s+='<line x1=\"'+X(g)+'\" x2=\"'+X(g)+'\" y1=\"'+T+'\" y2=\"'+(H-B)+'\" stroke=\"var(--line)\"/><text x=\"'+X(g)+'\" y=\"'+(H-B+16)+'\" text-anchor=\"middle\" font-size=\"11\" fill=\"var(--mut)\">'+g+'</text>'}
 for(var m=0;m<=cap;m++){s+='<line x1=\"'+L+'\" x2=\"'+(W-R)+'\" y1=\"'+Y(m)+'\" y2=\"'+Y(m)+'\" stroke=\"var(--line)\"/><text x=\"'+(L-8)+'\" y=\"'+(Y(m)+4)+'\" text-anchor=\"end\" font-size=\"11\" fill=\"var(--mut)\">'+m+'</text>'}
 s+='<text x=\"'+((L+W-R)/2)+'\" y=\"'+(H-6)+'\" text-anchor=\"middle\" font-size=\"12\" fill=\"var(--mut)\">Identity to best reference hit (%)</text>';
 s+='<text transform=\"rotate(-90)\" x=\"'+(-(T+H-B)/2)+'\" y=\"14\" text-anchor=\"middle\" font-size=\"12\" fill=\"var(--mut)\">Margin over next species (points)</text>';
 var bp=BND.filter(function(b){return b[0]>=xmin&&b[1]<=cap});
 if(bp.length){s+='<polyline fill=\"none\" stroke=\"var(--fg)\" stroke-width=\"1.5\" points=\"'+bp.map(function(b){return X(b[0])+','+Y(b[1])}).join(' ')+'\"/>';
  var lb=bp[0];s+='<text x=\"'+(X(lb[0])+6)+'\" y=\"'+(Y(lb[1])-6)+'\" font-size=\"11\" fill=\"var(--fg)\">P('+LEAF+') = '+MINP+'</text>'}
 var seen={};pts.forEach(function(p){var r=rkOf(p.d.rk);seen[r]=1;var jx=((p.i%5)-2)*0.025;
  s+='<circle class=\"pt\" data-id=\"'+p.k+'\" cx=\"'+X(p.d.id+jx)+'\" cy=\"'+Y(p.d.mg)+'\" r=\"5\" fill=\"'+col[r]+'\" stroke=\"var(--bg)\" stroke-width=\"2\" style=\"cursor:pointer\"/>'});
 el.innerHTML=s+'</svg>';
 document.getElementById('sclg').innerHTML=['species','genus','family'].filter(function(r){return seen[r]}).map(function(r){return '<span><i style=\"background:'+col[r]+';border-radius:50%\"></i>'+lab[r]+'</span>'}).join('')+
  '<span><i style=\"background:var(--fg);height:2px;vertical-align:3px\"></i>P('+LEAF+') = '+MINP+'</span>';
 el.addEventListener('click',function(e){var c=e.target.closest('.pt');if(c)openAsv(c.dataset.id)});
 el.addEventListener('mousemove',function(e){var c=e.target.closest('.pt');if(!c){tip.style.display='none';return}var d=ASVD[c.dataset.id];
  tip.textContent=c.dataset.id+': '+d.l+' \\u00b7 '+d.id.toFixed(1)+'%, margin '+d.mg.toFixed(1)+(d.p!==null?', P='+d.p.toFixed(2):'');
  tip.style.display='block';tip.style.left=(e.clientX+12)+'px';tip.style.top=(e.clientY+12)+'px'});
 el.addEventListener('mouseleave',function(){tip.style.display='none'})})();
document.getElementById('dx').onclick=function(){dlg.close()};
dlg.addEventListener('click',function(e){if(e.target===dlg)dlg.close()});
document.getElementById('dcopy').onclick=function(){var t='>'+cur+'\\n'+SEQ[cur].s;
 navigator.clipboard.writeText(t).then(function(){document.getElementById('dmsg').textContent='Copied as FASTA'},
 function(){var r=document.createRange();r.selectNodeContents(document.getElementById('dseq'));
  var s=getSelection();s.removeAllRanges();s.addRange(r);document.getElementById('dmsg').textContent='Selected: press Ctrl+C'})};
document.getElementById('dblast').onclick=function(){var f=document.createElement('form');
 f.method='POST';f.action='https://blast.ncbi.nlm.nih.gov/Blast.cgi';f.target='_blank';
 var v={CMD:'request',PAGE_TYPE:'BlastSearch',PROGRAM:'blastn',BLAST_PROGRAMS:'megaBlast',MEGABLAST:'on',
  DATABASE:'core_nt',FORMAT_TYPE:'HTML',NEW_VIEW:'true',SHOW_OVERVIEW:'on',SHOW_LINKOUT:'on',JOB_TITLE:cur,QUERY:'>'+cur+'\\n'+SEQ[cur].s};
 for(var k in v){var i=document.createElement('input');i.type='hidden';i.name=k;i.value=v[k];f.appendChild(i)}
 document.body.appendChild(f);f.submit();f.remove()};
document.getElementById('dform').onclick=function(){window.open('https://blast.ncbi.nlm.nih.gov/Blast.cgi?PROGRAM=blastn&PAGE_TYPE=BlastSearch&LINK_LOC=blasthome&QUERY='+
 encodeURIComponent('>'+cur+'\\n'+SEQ[cur].s),'_blank')};")
    dialog <- paste0("<dialog id='dlg' aria-labelledby='dt'><div class='dh'><h3 id='dt'></h3>",
                     "<button class='x' id='dx' aria-label='Close'>&times;</button></div>",
                     "<div class='dl' id='dlab'></div><div class='dl' id='dtax' style='margin-top:-8px'></div>",
                     "<div class='dl' id='dwhy' style='margin-top:-8px'></div>",
                     "<div class='tw' id='dhits' style='max-height:24vh;margin:0 0 10px'></div><pre class='seq' id='dseq'></pre>",
                     "<div class='btns'><button class='pri' id='dblast'>BLAST</button>",
                     "<button id='dform'>Open in BLAST form</button><button id='dbold'>BOLD ID</button>",
                     "<button id='dcopy'>Copy</button><span class='hint' id='dmsg'></span></div>",
                     "<div class='dl' style='margin-top:10px'><b>BLAST</b> submits this sequence to NCBI blastn (megablast, core_nt) in a new tab. ",
                     "<b>Open in BLAST form</b> opens NCBI's search page with the sequence filled in; press BLAST there. ",
                     "<b>BOLD ID</b> copies the sequence as FASTA and opens the BOLD identification engine; paste it there.</div></dialog>")
  } else dialog <- ""
  note <- paste0("<p class='note'>Labels for ASVs not named to species give the lowest rank assigned, the nearest ",
                 "reference species (all species within ", st$near_best, " points of the best hit), and the % difference to the best hit. ",
                 "<i>nr.</i> = near; it does not mean the ASV belongs to that species. ",
                 "P(rank) is CaliTax's calibrated probability that the call at that rank is correct.</p>")
  html <- paste0("<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>",
                 "<meta name='viewport' content='width=device-width,initial-scale=1'><title>", esc(title),
                 "</title><style>", css, "</style></head><body><main><h1>", esc(title), "</h1><div class='meta'>",
                 set_txt, "</div><div class='tiles'>", tiles, "</div>", chart, fig, scatter, "<div id='tip'></div>",
                 "<div class='fr'><input id='q' class='filter' placeholder='Filter by taxon or ASV ID' aria-label='Filter tables'>",
                 export_html, "</div>",
                 paste(sections, collapse = "\n"), note, "</main>", dialog, "<script>", js, "</script></body></html>")
  writeLines(html, file, useBytes = TRUE)
  invisible(file)
}
