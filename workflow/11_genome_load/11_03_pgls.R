#!/usr/bin/env Rscript
# pgls_hgt_load.R
# PGLS of per-genome foreign-HGT load against assembly quality and genome size.
#   response : log10(HGT genes + 1)
#   lambda   : estimated by maximum likelihood (lambda = 0 ~ ordinary regression)
# Usage: Rscript pgls_hgt_load.R [pgls_table.csv] [pgls_tree.nwk] [output_prefix]
# Packages: install.packages(c("ape", "caper")); optional: phytools

suppressPackageStartupMessages({ library(ape); library(caper) })

args       <- commandArgs(trailingOnly = TRUE)
tab_file   <- if (length(args) >= 1) args[1] else "pgls_table.csv"
tree_file  <- if (length(args) >= 2) args[2] else "pgls_tree.nwk"
out_prefix <- if (length(args) >= 3) args[3] else "pgls"

dat  <- read.csv(tab_file, stringsAsFactors = FALSE)
tree <- read.tree(tree_file)

# ---- consistency checks ------------------------------------------------------
stopifnot(!anyDuplicated(dat$Genome))
if (length(setdiff(tree$tip.label, dat$Genome)) || length(setdiff(dat$Genome, tree$tip.label)))
  stop("Tree tips and table genomes differ; rerun build_pgls_table.py")
cat(sprintf("%d genomes, %d tips\n", nrow(dat), Ntip(tree)))

# ---- branch lengths ----------------------------------------------------------
if (is.null(tree$edge.length)) {
  message("Tree has no branch lengths: using ape::compute.brlen(method = 'Grafen').")
  tree <- compute.brlen(tree, method = "Grafen")
} else {
  nz <- tree$edge.length <= 0
  if (any(nz)) {
    eps <- min(tree$edge.length[!nz]) / 100
    tree$edge.length[nz] <- eps
    message(sprintf("%d branches with length <= 0 set to %.2e.", sum(nz), eps))
  }
}
if (!is.rooted(tree)) warning("Tree is not rooted; results depend on the root position.")

# ---- variables ---------------------------------------------------------------
dat$log10_HGT1 <- log10(dat$HGT_Count + 1)
dat$log10_CDS  <- log10(dat$N_CDS)

models <- list(
  "Size only"             = log10_HGT1 ~ log10_CDS,
  "Completeness"          = log10_HGT1 ~ Completeness,
  "Contamination"         = log10_HGT1 ~ Contamination,
  "Completeness+Contam."  = log10_HGT1 ~ Completeness + Contamination,
  "Full (+ genome size)"  = log10_HGT1 ~ Completeness + Contamination + log10_CDS
)

fit_one <- function(label, f) {
  d <- dat[, c("Genome", all.vars(f))]
  d <- d[complete.cases(d), ]
  if (nrow(d) < nrow(dat))
    message(sprintf("[%s] %d genomes dropped (NA in model variables)", label, nrow(dat) - nrow(d)))
  cd <- comparative.data(tree, d, names.col = Genome, vcv = TRUE,
                         force.root = TRUE, warn.dropped = FALSE)
  m <- tryCatch(pgls(f, data = cd, lambda = "ML"),
                error = function(e) { message("[", label, "] PGLS failed: ", conditionMessage(e)); NULL })
  if (is.null(m)) return(NULL)
  ci <- tryCatch(as.numeric(pgls.confint(m, "lambda")$ci.val), error = function(e) c(NA, NA))
  if (length(ci) != 2) ci <- c(NA, NA)
  s <- summary(m)
  list(m = m, summary = s, ols = lm(f, data = d), data = d,
       lambda = unname(m$param["lambda"]), lambda_ci = ci,
       adj_r2 = if (!is.null(s$adj.r.squared)) s$adj.r.squared else NA)
}

fits <- list(); rows <- list()
for (label in names(models)) {
  r <- fit_one(label, models[[label]])
  if (is.null(r)) next
  fits[[label]] <- r
  co  <- r$summary$coefficients
  oco <- summary(r$ols)$coefficients
  rows[[label]] <- data.frame(
    Model = label, Term = rownames(co),
    Estimate = co[, 1], SE = co[, 2], t = co[, 3], p = co[, 4],
    OLS_Estimate = oco[rownames(co), 1], OLS_p = oco[rownames(co), 4],
    Lambda = r$lambda, Lambda_lo = r$lambda_ci[1], Lambda_hi = r$lambda_ci[2],
    N = nrow(r$data), Adj_R2 = r$adj_r2, row.names = NULL)
}
res <- do.call(rbind, rows)
write.csv(res, paste0(out_prefix, "_results.csv"), row.names = FALSE)
cat("\n=== PGLS results (estimates are per unit of the predictor, on log10(HGT + 1)) ===\n")
print(format(res, digits = 3), row.names = FALSE)

# ---- phylogenetic signal of HGT load alone (optional, needs phytools) ---------
if (requireNamespace("phytools", quietly = TRUE)) {
  y  <- setNames(dat$log10_HGT1, dat$Genome)[tree$tip.label]
  ps <- phytools::phylosig(tree, y, method = "lambda", test = TRUE)
  cat(sprintf("\nPagel's lambda of log10(HGT + 1) alone: %.3f (LRT p = %.3g)\n", ps$lambda, ps$P))
}

# ---- figures -------------------------------------------------------------------
if (!is.null(fits[["Full (+ genome size)"]])) {
  pdf(paste0(out_prefix, "_diagnostics.pdf"), width = 8, height = 8)
  plot(fits[["Full (+ genome size)"]]$m)
  dev.off()
}

pdf(paste0(out_prefix, "_scatter.pdf"), width = 9, height = 4.2)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2, 1))
for (v in c("Completeness", "Contamination")) {
  r <- fits[[v]]
  if (is.null(r)) next
  plot(dat[[v]], dat$log10_HGT1, pch = 19, col = adjustcolor("#1A6B5A", 0.7),
       xlab = paste0(v, " (%)"), ylab = expression(log[10](HGT~genes + 1)))
  abline(a = coef(r$m)[1], b = coef(r$m)[2], lwd = 2, col = "#C17B2F")
  legend("topleft", bty = "n", cex = 0.85,
         legend = sprintf("PGLS slope p = %.2g, lambda = %.2f", r$summary$coefficients[2, 4], r$lambda))
}
dev.off()
cat(sprintf("\nWritten: %s_results.csv, %s_diagnostics.pdf, %s_scatter.pdf\n",
            out_prefix, out_prefix, out_prefix))
