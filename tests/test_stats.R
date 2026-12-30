# edgeR の検定が、段階 2e の統計スクリプト (evaluate.R の fast()) の手順と一致するかと、n = 1 の扱い。
# 使い方: Rscript test_stats.R <作業フォルダ>
suppressPackageStartupMessages(library(DESeq2))
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[[1]])))
script_dir <- file.path(here, "..", "scripts", "r")
for (f in c("analysis_runtime.R", "deseq2_common.R", "deseq2_data.R", "edger_data.R")) source(file.path(script_dir, f))
ok <- function(x, what) { if (!isTRUE(x)) stop("[NG] ", what, ": ", paste(format(x), collapse = " "), call. = FALSE); cat("[ok]", what, "\n") }

set.seed(1)
ng <- 2000
samples <- c(paste0("a", 1:3), paste0("b", 1:3), paste0("c", 1:2))
groups <- c(rep("ctrl+", 3), rep("ctrl-", 3), rep("c", 2))   # make.names で同じになる群名を含める
mu <- 2^runif(ng, -2, 9)
m <- sapply(seq_along(samples), function(j) {
  fc <- if (groups[[j]] == "ctrl-") rep(c(4, 1), c(100, ng - 100)) else 1
  rnbinom(ng, mu = mu * fc * c(1, 1.5, .7, 1, 2, .8, 1.2, 1)[[j]], size = 10)
})
dimnames(m) <- list(sprintf("g%04d", seq_len(ng)), samples)
mat <- function(s) cbind(tibble::tibble(ens_gene = rownames(m), ext_gene = rownames(m), biotype = NA_character_, chr = "1"), as.data.frame(m[, s]))
def <- function(s) tibble::tibble(count_prefix = s, barcode = "X", sample = s, group = groups[match(s, samples)])
quiet <- function(x) suppressWarnings(suppressMessages(x))

d <- def(samples)
contrasts <- build_contrasts_from_deftable(d)
prep <- quiet(build_deseq_dds(mat(samples), d))
fit <- quiet(fit_stats(prep$dds, contrasts))
ok(identical(pic_stats_method, "edgeR"), "edgeR is used with replicates")

x <- m[rowSums(m) > 0, ]
grp <- factor(c("A", "B", "C")[match(groups, unique(groups))])
design <- model.matrix(~grp)
sf <- estimateSizeFactorsForMatrix(x)
lib <- colSums(x)
eff <- sf * exp(mean(log(lib))) / exp(mean(log(sf)))
y <- edgeR::DGEList(x, lib.size = lib, group = NULL)
y$samples$norm.factors <- eff / lib
keep <- edgeR::filterByExpr(y, design = design, min.count = 3)
f <- edgeR::glmQLFit(y[keep, , keep.lib.sizes = TRUE], design, robust = TRUE)
ref <- list(c(0, -1, 0), c(0, 0, -1), c(0, 1, -1))   # A-B, A-C, B-C
for (i in seq_along(contrasts)) {
  t <- edgeR::glmQLFTest(f, contrast = ref[[i]])$table
  r <- fit$stats[[i]]
  k <- match(rownames(t), rownames(r))
  ok(all.equal(r$log2FoldChange[k], t$logFC) , paste(names(contrasts)[[i]], "logFC"))
  ok(all.equal(r$stat[k], sign(t$logFC) * sqrt(t$F)), paste(names(contrasts)[[i]], "stat"))
  ok(all.equal(r$padj[k], p.adjust(t$PValue, "BH")), paste(names(contrasts)[[i]], "padj"))
  ok(sum(!keep) > 0 && all(is.na(r[-k, c("log2FoldChange", "stat", "pvalue", "padj")])) && all(r$baseMean > 0),
     "untested genes keep only baseMean")
}
st <- build_stats_tables(fit$stats, contrasts, tibble::tibble(), 0.1)$stats
ok(identical(names(st), c("aspect", "ens_gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")), "columns of the stats table")
up <- fit$stats[[1]][sprintf("g%04d", 1:100), "log2FoldChange"]
ok(median(up, na.rm = TRUE) < -1, "direction: numerator / denominator")

s1 <- c("a1", "b1")
d1 <- def(s1)
p1 <- quiet(build_deseq_dds(mat(s1), d1))
c1 <- build_contrasts_from_deftable(d1)
a <- quiet(fit_stats(p1$dds, c1))
ok(identical(pic_stats_method, "DESeq2"), "n = 1 uses DESeq2")
b <- quiet(fit_stats(p1$dds, c1, pipeline = "legacy"))
ok(identical(as.data.frame(a$stats[[1]]), as.data.frame(b$stats[[1]])), "n = 1 is the same as legacy")
