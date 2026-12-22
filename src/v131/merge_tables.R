# =============================================================================
# 旧結果の表に v1.3.1 の再計算分を差し込み、集計の入力にする表を作る
#
#   metrics, perclass : method ∈ {gpls, aggpca, aggpca_ls} かつ k_rule = "Km1" の値を
#                       v1.3.1 の値に置き換える (行の順序は旧表のまま)。それ以外
#                       (gpls_sqrt, gpls_mean, pls_paired, guided-CCA, k_rule = "K") は旧結果
#   fit_stats         : 上の 3 手法の行を v1.3.1 の fit 記録に置き換える
#   spectrum, components : 旧結果のまま (全特異値のランク解析と k_rule = "K" の成分診断)
# 置き換える行は旧表と一対一に対応しなければならない (欠損・重複・余りがあれば停止)。
# =============================================================================
# Usage: Rscript src/v131/merge_tables.R <old_tables_dir> <new_tables_dir> <methods,csv> <out_dir>
# =============================================================================
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
old_dir <- args[1]; new_dir <- args[2]; methods <- strsplit(args[3], ",")[[1]]; out_dir <- args[4]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
rd <- function(d, nm) fread(file.path(d, paste0(nm, ".tsv")), sep = "\t", na.strings = "NA")
wr <- function(dt, nm) fwrite(dt, file.path(out_dir, paste0(nm, ".tsv")), sep = "\t", na = "NA")
prov <- list()
note <- function(table, source, dt) prov[[length(prov) + 1]] <<-
  dt[, .(rows = .N), by = c(intersect(c("method", "k_rule"), names(dt)))][, `:=`(table = table, source = source)]

replace_values <- function(nm, keys, vals) {
  old <- rd(old_dir, nm); new <- rd(new_dir, nm)
  old[, .row := .I]
  tgt <- old[method %in% methods & k_rule == "Km1"]
  stopifnot(!anyDuplicated(new, by = keys), !anyDuplicated(tgt, by = keys), nrow(new) == nrow(tgt),
            all(new$method %in% methods), all(new$k_rule == "Km1"))
  j <- merge(tgt[, c(keys, ".row"), with = FALSE], new[, c(keys, vals), with = FALSE], by = keys)
  stopifnot(nrow(j) == nrow(tgt), !anyNA(j[, ..vals]))
  for (v in vals) set(old, i = j$.row, j = v, value = j[[v]])
  note(nm, "v1.3.1 (recomputed)", old[j$.row]); note(nm, "reused (2026-12-08 results)", old[-j$.row])
  old[, .row := NULL]; wr(old, nm)
  cat(sprintf("%s: %d of %d rows replaced\n", nm, nrow(j), nrow(old)))
}
idk <- c("exp", "scenario", "noise", "seed", "variant", "K_meta", "method", "k_rule", "k_used", "truth_level")
replace_values("metrics", c(idk, "metric"), "value")
replace_values("perclass", c(idk, "class", "direction", "n_target", "n_source"), c("recall", "precision", "f1"))

fs_old <- rd(old_dir, "fit_stats"); fs_new <- rd(new_dir, "fit_stats")
fk <- c("exp", "scenario", "noise", "seed", "variant", "method")
stopifnot(!anyDuplicated(fs_new, by = fk), nrow(fs_new) == nrow(fs_old[method %in% methods]),
          nrow(merge(fs_new[, ..fk], fs_old[method %in% methods, ..fk], by = fk)) == nrow(fs_new),
          all(fs_new$status == "ok"), all(fs_new$n_warnings == 0))
fs <- rbind(fs_old[!method %in% methods], fs_new[, names(fs_old), with = FALSE])
wr(fs, "fit_stats")
note("fit_stats", "v1.3.1 (recomputed)", fs_new); note("fit_stats", "reused (2026-12-08 results)", fs_old[!method %in% methods])
for (nm in c("spectrum", "components")) {
  d <- rd(old_dir, nm); wr(d, nm); note(nm, "reused (2026-12-08 results)", d)
}
p <- rbindlist(prov, fill = TRUE)
setcolorder(p, c("table", "source", intersect(c("method", "k_rule"), names(p)), "rows"))
fwrite(p[order(table, source, method)], file.path(out_dir, "provenance.tsv"), sep = "\t", na = "NA")
cat("Done.\n")
