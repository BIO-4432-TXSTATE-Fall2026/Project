# Frequency-based contaminant calls with the Bioconductor decontam package, as the
# baseline the TR-diversity classifier is compared against.
#
# Reads a wide fragment-count matrix (one row per Salter run, one column per genus) and the
# per-run concentration table, and runs decontam::isContaminant(method = "frequency")
# twice: pooled over every run, and with the kit as the batch. A genus whose share of a
# sample falls as input rises is called a contaminant.
#
# `input_cells` is a design proxy, not a measured DNA concentration: it is the number of
# cells that entered the extraction under the dilution design, so it is only trustworthy as
# an ordinal axis that happens to be on a log scale. See
# docs/data/derived/salter-concentration.md. The frequency model is fitted to it as if it
# were a concentration, so the p-values are a baseline, not calibrated evidence.
#
# Runs with no fragments carry no relative frequency, so they are dropped and named on
# stderr; genera with no fragments in the remaining runs are dropped too, since decontam
# cannot take a zero-total column. A missing or non-positive input_cells is an error:
# decontam requires conc > 0.
#
# Output: one row per genus and mode, sorted by mode then genus, with
#   genus, freq (mean relative frequency across runs), prev (runs the genus is present in),
#   p (the pooled frequency-model p-value), p_batch (the same with kit as the batch; decontam
#   combines the per-kit p-values), contaminant (the call made by `mode`), mode (pooled or
#   batch). Both p-values appear on both rows, so `mode` only picks which one drives
#   `contaminant`. Numbers are in %.6e so a rerun is byte-identical.
#
# Usage:
#   Rscript frequency.R --abundance salter-abundance.tsv \
#       --concentration salter-concentration-used.tsv --threshold 0.1 --out decontam.tsv

suppressPackageStartupMessages({
  library(optparse)
  library(decontam)
})

fail <- function(...) {
  message("frequency.R: ", ...)
  quit(save = "no", status = 1)
}

fmt <- function(x) ifelse(is.na(x), "NA", formatC(x, format = "e", digits = 6))

opts <- parse_args(OptionParser(option_list = list(
  make_option("--abundance", help = "wide run x genus count matrix, first column `run`"),
  make_option("--concentration", help = "TSV with run, kit, input_cells; # lines are comments"),
  make_option("--threshold", type = "double", default = 0.1,
              help = "decontam threshold [default %default]"),
  make_option("--out", default = "decontam.tsv", help = "output TSV [default %default]")
)))
for (k in c("abundance", "concentration")) {
  if (is.null(opts[[k]])) fail("--", k, " is required")
}

counts <- read.delim(opts$abundance, comment.char = "#", check.names = FALSE,
                     stringsAsFactors = FALSE)
meta <- read.delim(opts$concentration, comment.char = "#", stringsAsFactors = FALSE)
if (!"run" %in% names(counts)) fail("the abundance file has no `run` column")
need <- c("run", "kit", "input_cells")
if (!all(need %in% names(meta))) fail("the concentration file needs columns ", paste(need, collapse = ", "))
if (anyDuplicated(counts$run) || anyDuplicated(meta$run)) fail("duplicate run in an input")

only_counts <- setdiff(counts$run, meta$run)
only_meta <- setdiff(meta$run, counts$run)
if (length(only_counts) || length(only_meta)) {
  fail("runs differ between the files; only in abundance: [", paste(only_counts, collapse = ","),
       "], only in concentration: [", paste(only_meta, collapse = ","), "]")
}

meta <- meta[match(counts$run, meta$run), ]
seqtab <- as.matrix(counts[, setdiff(names(counts), "run"), drop = FALSE])
rownames(seqtab) <- counts$run
storage.mode(seqtab) <- "double"
if (anyNA(seqtab)) fail("the abundance matrix has missing counts")
if (any(is.na(meta$input_cells)) || any(meta$input_cells <= 0)) {
  fail("input_cells must be present and > 0 for every run")
}
empty <- rowSums(seqtab) == 0
if (any(empty)) {
  message("frequency.R: dropped runs with no fragments: ",
          paste(rownames(seqtab)[empty], collapse = ", "))
  seqtab <- seqtab[!empty, , drop = FALSE]
  meta <- meta[!empty, , drop = FALSE]
}
if (nrow(seqtab) < 2) fail("fewer than two runs have any fragments")
seqtab <- seqtab[, colSums(seqtab) > 0, drop = FALSE]
if (ncol(seqtab) == 0) fail("no genus has any fragments")

kit <- factor(meta$kit)
conc <- as.numeric(meta$input_cells)

# decontam warns about small batches; with 22 runs in a handful of kits that is expected.
pooled <- suppressWarnings(isContaminant(seqtab, conc = conc, method = "frequency",
                                         threshold = opts$threshold))
batched <- suppressWarnings(isContaminant(seqtab, conc = conc, method = "frequency",
                                          batch = kit, threshold = opts$threshold))

genus <- colnames(seqtab)
rows <- rbind(
  data.frame(genus = genus, freq = pooled$freq, prev = pooled$prev, p = pooled$p.freq,
             p_batch = batched$p.freq, contaminant = pooled$contaminant, mode = "pooled"),
  data.frame(genus = genus, freq = batched$freq, prev = batched$prev, p = pooled$p.freq,
             p_batch = batched$p.freq, contaminant = batched$contaminant, mode = "batch")
)
rows <- rows[order(rows$mode, rows$genus, method = "radix"), ]

out <- data.frame(
  genus = rows$genus, freq = fmt(rows$freq), prev = as.character(rows$prev), p = fmt(rows$p),
  p_batch = fmt(rows$p_batch),
  contaminant = ifelse(is.na(rows$contaminant), "NA", ifelse(rows$contaminant, "true", "false")),
  mode = rows$mode
)
write.table(out, opts$out, sep = "\t", quote = FALSE, row.names = FALSE)
