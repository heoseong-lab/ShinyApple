# =====================================================================
# fig3_pca_stability_R1.R  -  stability of the PCA of Figure 3C (Response 26, Table S14)
#   Run after 06_fig3_tables_rebuild_R1.R (uses its objects if present, otherwise sources it).
#   Observed baseline: site means of 2018-2025 with L/D recomputed (longitudinal / transverse)
#   and the invalid color record of Chungju 2024 excluded. Late period: projected site means
#   of 2081-2100 under SSP5-8.5 (held fixed in the resampling).
# =====================================================================
if (!exists("fig4_pca_input")) source(file.path(Sys.getenv("APPLE_FIG_SRC", "H:/Climate_change_20260824/Figures/Fig3_Composite/R1"), "06_fig3_tables_rebuild_R1.R"), encoding = "UTF-8")
set.seed(20261204)
BASE <- sub("/$", "", Sys.getenv("APPLE_BASE", "H:/Climate_change_20260824"))
ob <- read.csv(file.path(BASE, "04_CIRG/apple_quality_with_weather_available.csv"))
ob$LD <- ob$Longitudinal.diameter / ob$Transverse.diameter
ob$CIRG[ob$Region == "Chungju" & ob$Year == 2024] <- NA
tr <- c("CIRG", "LD_ratio", "Acidity", "SSC")
late <- as.data.frame(fig4_pca_input[fig4_pca_input$Period == "Late-century", c("Region", tr)]); late <- late[order(late$Region), ]
means <- function(d) { b <- aggregate(cbind(CIRG, LD_ratio = LD, Acidity, SSC = Sugar.content) ~ Region, data = d,
                                      FUN = function(x) mean(x, na.rm = TRUE), na.action = na.pass); b[order(b$Region), ] }
ana <- function(b, lt) {
  X <- rbind(as.matrix(b[, tr]), as.matrix(lt[, tr])); Z <- scale(X); p <- prcomp(Z, center = FALSE); n <- nrow(b)
  dz <- Z[(n + 1):(2 * n), , drop = FALSE] - Z[1:n, , drop = FALSE]; md <- colMeans(dz)        # mean displacement, standardized units
  v1 <- p$rotation[, 1]; if (sum(v1 * md) < 0) v1 <- -v1; v2 <- p$rotation[, 2]; if (sum(v2 * md) < 0) v2 <- -v2
  sc <- Z %*% p$rotation[, 1:2]; d2 <- sc[(n + 1):(2 * n), , drop = FALSE] - sc[1:n, , drop = FALSE]
  list(pv = 100 * p$sdev^2 / sum(p$sdev^2), v1 = v1, v2 = v2, md = md, dpc1 = drop(dz %*% v1), len = sqrt(rowSums(d2^2)))
}
cosv <- function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2))
b <- means(ob); f <- ana(b, late)
cat("Explained variance PC1 / PC2 (%):", round(f$pv[1:2], 1), "\n")
print(round(rbind(PC1 = f$v1, PC2 = f$v2), 2))
cat("All eight sites displaced in the common direction along PC1:", all(f$dpc1 > 0), "\n")
loo <- t(sapply(seq_len(nrow(b)), function(i) { g <- ana(b[-i, ], late[-i, ]); c(g$pv[1], abs(cosv(g$v1, f$v1)), cosv(g$md, f$md), all(sign(g$md) == sign(f$md))) }))
cat("Leave-one-site-out: PC1 %", round(range(loo[, 1]), 1), "| min |cos| of loading vector", round(min(loo[, 2]), 4),
    "| cos of mean displacement", round(range(loo[, 3]), 3), "| sign pattern kept:", all(loo[, 4] == 1), "\n")
bs <- t(replicate(2000, { o2 <- do.call(rbind, lapply(split(ob, ob$Region), function(d) d[sample(nrow(d), replace = TRUE), ])); g <- ana(means(o2), late)
  c(cosv(g$md, f$md), all(sign(g$md) == sign(f$md)), all(g$dpc1 > 0)) }))
cat("Bootstrap (2,000 resamples of site-years within sites): cos median", round(median(bs[, 1]), 3), "95% interval", round(quantile(bs[, 1], c(.025, .975)), 3),
    "| sign pattern reproduced (%)", round(100 * mean(bs[, 2]), 1), "| all eight sites in the common PC1 direction (%)", round(100 * mean(bs[, 3]), 1), "\n")
