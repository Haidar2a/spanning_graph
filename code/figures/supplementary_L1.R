# L1-SVM figures and tables for the supplementary material.
# Run from the repository root: Rscript code/figures/supplementary_L1.R

## Figures: reuse the main-paper scripts, switching the classifier and output name.
make_fig <- function(script, from, to) {
  s <- readLines(file.path("code/figures", script))
  stopifnot(any(grepl('SVM_USE <- "L2-SVM"', s, fixed = TRUE)), any(grepl(from, s, fixed = TRUE)))
  s <- sub('SVM_USE <- "L2-SVM"', 'SVM_USE <- "L1-SVM"', s, fixed = TRUE)
  s <- sub(from, to, s, fixed = TRUE)
  eval(parse(text = s), envir = new.env(parent = globalenv()))
}
make_fig("fig2_boxplots.R", "paper/pboxplots_v2.pdf", "paper/supplementary/supp_boxplots_L1.pdf")
make_fig("fig3sim.R", "paper/fig3sim.pdf", "paper/supplementary/supp_fig_sim_L1.pdf")
make_fig("fig4real.R", "paper/fig4real.pdf", "paper/supplementary/supp_fig_real_L1.pdf")

## Tables
num <- function(x, d) ifelse(is.na(x), "--", formatC(x, format = "f", digits = d))
pval <- function(p) ifelse(is.na(p), "--", ifelse(p < 0.001, "$<0.001$", formatC(p, format = "f", digits = 3)))
cfg <- function(x) sprintf("$(%s)$", sub("_", ",", x))
rows <- function(m, file) writeLines(paste(apply(m, 1, paste, collapse = " & "), "\\\\"), file)

# Simulation, kappa = 8
a <- rbind(read.csv("results/simulation/summary/art_tests_k4_9.csv"),
           read.csv("results/simulation/summary/art_tests_k10.csv"))
a <- a[a$kappa == 8 & a$SVM == "L1-SVM", ]
sim <- do.call(rbind, lapply(split(a, a$Config), function(x) {
  sn <- x[grepl("^\\(?Symmetric\\)? - \\(?(Non-symmetric|Non-regular non-symmetric)\\)?$", x$contrast), ]
  sr <- x[grepl("^\\(?Symmetric\\)? - \\(?Regular non-symmetric\\)?$", x$contrast), ]
  stopifnot(nrow(sn) == 1, nrow(sr) <= 1)
  data.frame(k = sn$k, m = sn$m, Config = sn$Config, Sym = sn$mean_first,
             Reg = if (nrow(sr)) sr$mean_second else NA, Non = sn$mean_second,
             p_SN = sn$p_holm, p_SR = if (nrow(sr)) sr$p_holm else NA)
}))
sim <- sim[order(sim$k, sim$m), ]
stopifnot(nrow(sim) == 22)
rows(with(sim, cbind(cfg(Config), num(100 * Sym, 2), num(100 * Reg, 2), num(100 * Non, 2),
                     num(100 * (Sym - Non), 2), pval(p_SN), pval(p_SR))), "paper/supplementary/supp_tab_sim.tex")

# Real data
r <- read.csv("results/real/summary/real_v2_by_config.csv")
r <- r[order(r$k, r$Dataset, r$m), ]
l1 <- r[r$SVM == "L1-SVM", ]; l2 <- r[r$SVM == "L2-SVM", ]
stopifnot(nrow(l1) == 43, nrow(l2) == 43)
rows(with(l1, cbind(Dataset, cfg(Config), num(100 * Sym, 2), num(100 * Reg, 2), num(100 * Non, 2),
                    num(gain, 2), pval(p_SN), pval(p_SR))), "paper/supplementary/supp_tab_real.tex")

summarise_svm <- function(x) do.call(rbind, lapply(unique(x$Dataset), function(d) {
  y <- x[x$Dataset == d, ]
  data.frame(Dataset = d, k = y$k[1], K = num(y$K[1], 3),
    sig = sprintf("%d/%d", sum(y$p_SN < 0.05 & y$gain > 0), nrow(y)),
    gain = if (nrow(y) == 1) num(y$gain, 2) else paste0(num(min(y$gain), 2), "--", num(max(y$gain), 2)),
    eq = if (any(y$eq_sym)) sprintf("$%.0f\\%%$", min(y$pct[y$eq_sym])) else "--")
}))
s1 <- summarise_svm(l1)
rows(as.matrix(s1), "paper/supplementary/supp_tab_summary.tex")
cat("\nL1 summary\n"); print(s1, row.names = FALSE)
cat("\nL2 summary (must match the table in the main paper)\n"); print(summarise_svm(l2), row.names = FALSE)

# L1 versus L2 on the 43 real configurations
b <- read.csv("results/real/summary/L1_vs_L2/accuracy_by_config.csv")
b <- merge(l1[, c("Dataset", "k", "m", "Config")], b[, c("Dataset", "Config", "L1", "L2", "diff", "p_holm")],
           by = c("Dataset", "Config"))
b <- b[order(b$k, b$Dataset, b$m), ]
stopifnot(nrow(b) == 43)
rows(with(b, cbind(Dataset, cfg(Config), num(100 * L1, 2), num(100 * L2, 2), num(100 * diff, 2), pval(p_holm))),
     "paper/supplementary/supp_tab_L1L2.tex")
cat("\nL2 significantly better:", sum(b$p_holm < 0.05 & b$diff > 0), " L1:", sum(b$p_holm < 0.05 & b$diff < 0), "of 43\n")
cat("Simulation L1: Sym > Non significant in", sum(sim$p_SN < 0.05 & sim$Sym > sim$Non), "of 22\n")
