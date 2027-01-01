# 標準の流れの統計 (edgeR だけ) が手順どおりの計算と一致するかと、n = 1・共変量・legacy の扱い。
# 使い方: Rscript test_stats.R <作業フォルダ>
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[[1]])))
script_dir <- file.path(here, "..", "scripts", "r")
for (f in c("analysis_runtime.R", "deseq2_common.R", "deseq2_data.R", "edger_data.R", "legacy_deseq2.R",
            "dimension_plots.R")) source(file.path(script_dir, f))
ok <- function(x, what) { if (!isTRUE(x)) stop("[NG] ", what, ": ", paste(format(x), collapse = " "), call. = FALSE); cat("[ok]", what, "\n") }
load_required_packages("all", "standard")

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
def <- function(s) tibble::tibble(count_prefix = s, barcode = "X", sample = s, group = groups[match(s, samples)], lot = rep(c("1", "2"), length.out = length(s)))
quiet <- function(x) suppressWarnings(suppressMessages(x))
args <- function(...) utils::modifyList(list(pipeline = "standard", covariates = character(0), threads = 1L, mem_gb = Inf), list(...))
run <- function(s, a = args()) {
  d <- def(s); contrasts <- build_contrasts_from_deftable(d)
  prep <- quiet(prepare_stats(mat(s), d, a))
  list(prep = prep, contrasts = contrasts, fit = quiet(fit_stats(prep, contrasts, a)))
}

# --- 反復あり ---
r0 <- run(samples)
x <- m[rowSums(m) > 0, ]
design <- model.matrix(~factor(c("A", "B", "C")[match(groups, unique(groups))]))
y <- edgeR::DGEList(x)
keep <- edgeR::filterByExpr(y, design = design, min.count = 3)
y <- edgeR::normLibSizes(y[keep, , keep.lib.sizes = TRUE])
f <- edgeR::glmQLFit(y, design, robust = TRUE)
ref <- list(c(0, -1, 0), c(0, 0, -1), c(0, 1, -1))   # A-B, A-C, B-C
for (i in seq_along(ref)) {
  t <- edgeR::glmQLFTest(f, contrast = ref[[i]])$table
  r <- r0$fit$stats[[i]]
  k <- match(rownames(t), rownames(r))
  nm <- names(r0$contrasts)[[i]]
  ok(all.equal(r$log2FoldChange[k], t$logFC), paste(nm, "logFC"))
  ok(all.equal(r$stat[k], sign(t$logFC) * sqrt(t$F)), paste(nm, "stat"))
  ok(all.equal(r$padj[k], p.adjust(t$PValue, "BH")), paste(nm, "padj"))
  ok(sum(!keep) > 0 && all(is.na(r[-k, c("log2FoldChange", "stat", "pvalue", "padj")])) && all(r$baseMean > 0),
     "untested genes keep only baseMean")
}
ok(identical(r0$fit$params$stats_method, "edgeR") && identical(r0$prep$params$size_factor_method, "TMM"), "recorded as edgeR + TMM")
ok(max(abs(y$samples$norm.factors - 1)) > 1e-3, "TMM factors are not trivial")
cpm_ref <- t(t(x) / (colSums(x) * y$samples$norm.factors)) * 1e6
ok(all.equal(r0$prep$norm, cpm_ref), "normalized table is CPM with the TMM library sizes (all genes)")
lx <- log_expression(r0$prep, args())
ok(all.equal(lx, edgeR::cpm(y, log = TRUE)), "log expression is cpm(log = TRUE) of the tested genes")
ok(all.equal(build_sample_correlation(r0$prep$norm), cor(x)), "correlation does not depend on the normalization")
st <- build_stats_tables(r0$fit$stats, r0$contrasts, tibble::tibble(), 0.1)$stats
ok(identical(names(st), c("aspect", "ens_gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")), "columns of the stats table")
up <- r0$fit$stats[[1]][sprintf("g%04d", 1:100), "log2FoldChange"]
ok(median(up, na.rm = TRUE) < -1, "direction: numerator / denominator")

# --- 共変量 ---
rc <- run(samples, args(covariates = "lot"))
ok(ncol(rc$prep$design) == 4 && sum(!is.na(rc$fit$stats[[1]]$pvalue)) > 0, "covariate is in the design")

# --- 反復なし (edgeR の手引き 2.12 の 3) ---
r1 <- run(c("a1", "b1"))
x1 <- m[rowSums(m[, c("a1", "b1")]) > 0, c("a1", "b1")]
d1 <- model.matrix(~factor(1:2))
y1 <- edgeR::DGEList(x1)
y1 <- edgeR::normLibSizes(y1[edgeR::filterByExpr(y1, design = d1, min.count = 3), , keep.lib.sizes = TRUE])
y1 <- edgeR::estimateGLMCommonDisp(y1, method = "deviance", robust = TRUE, subset = NULL, interval = c(0, 100))
t1 <- edgeR::glmLRT(edgeR::glmFit(y1, d1), contrast = c(0, -1))$table
s1 <- r1$fit$stats[[1]][rownames(t1), ]
ok(isTRUE(all.equal(s1$log2FoldChange, t1$logFC)) && isTRUE(all.equal(s1$pvalue, t1$PValue)), "n = 1: glmLRT with the common dispersion")
ok(all.equal(s1$stat, sign(t1$logFC) * sqrt(pmax(t1$LR, 0))), "n = 1: stat")
ok(is.numeric(r1$fit$params$stats_common_dispersion), "n = 1: the dispersion is recorded")
# ばらつきが大きすぎる浅い検体でも止まらない (共通の分散が 4 を超える)
set.seed(2)
m0 <- m
m[, c("a1", "b1")] <- rnbinom(2 * ng, mu = 4, size = 0.1)
ok(run(c("a1", "b1"))$fit$params$stats_common_dispersion > 4, "n = 1: a dispersion above 4 does not stop the run")
m <- m0

# --- 標準の流れはここまで DESeq2 を読み込まない ---
ok(!"DESeq2" %in% loadedNamespaces(), "the standard pipeline does not load DESeq2")

# --- legacy ---
la <- args(pipeline = "legacy")
load_required_packages("all", "legacy")
rl <- run(samples, la)
dds <- quiet(DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(x, data.frame(g = factor(c("A", "B", "C")[match(groups, unique(groups))])), ~g)))
want <- DESeq2::results(dds, contrast = c("g", "A", "B"), independentFiltering = FALSE, cooksCutoff = FALSE)
ok(isTRUE(all.equal(rl$fit$stats[[1]]$pvalue, want$pvalue)) && isTRUE(all.equal(rl$fit$stats[[1]]$log2FoldChange, want$log2FoldChange)), "legacy is DESeq2")
ok(identical(rl$prep$params$size_factor_method, "ratio") && is.null(rl$fit$params$stats_method) &&
     all(lengths(c(rl$prep$params, rl$fit$params)) == 1), "legacy is recorded as before")
