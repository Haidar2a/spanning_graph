suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
BASE <- "results/real"
OUT <- file.path(BASE, "summary", "L1_vs_L2"); dir.create(OUT, showWarnings = FALSE)
DS <- c("Dry Bean" = "dry_bean", "Satimage" = "satimage", "Segment" = "segment",
        "MNIST" = "mnist", "Catalan" = "catalan", "Letter" = "letter")
acc <- bind_rows(lapply(names(DS), function(nm) {
  a <- readRDS(file.path(BASE, DS[[nm]], "df_agg_all_configs.rds")) %>% group_by(Config, m, SVM) %>%
    summarise(acc = mean(Accuracy), .groups = "drop") %>% pivot_wider(names_from = SVM, values_from = acc) %>%
    transmute(Config, m, L1 = `L1-SVM`, L2 = `L2-SVM`, diff = L2 - L1)
  p <- read.csv(file.path(BASE, DS[[nm]], "figures", "ART_L1_vs_L2_by_config.csv")) %>% select(Config, p_holm)
  left_join(a, p, by = "Config") %>% mutate(Dataset = nm, k = as.integer(sub("_.*", "", Config)))
}))
write.csv(acc, file.path(OUT, "accuracy_by_config.csv"), row.names = FALSE)
pq <- bind_rows(lapply(names(DS), function(nm) {
  f <- Sys.glob(file.path(BASE, DS[[nm]], "rcache_*.rds")); f <- f[which.max(file.mtime(f))]
  rc <- readRDS(f)
  bind_rows(lapply(rc, function(x) {
    k <- x$k; y <- x$yte
    bind_rows(lapply(c(L1 = "rL1", L2 = "rL2"), function(sv) {
      r <- x[[sv]]; pt <- unlist(lapply(1:(k - 1), function(i) unlist(lapply((i + 1):k, function(j) {
        s <- which(y %in% c(i, j)); ifelse(y[s] == i, r[i, j, s], r[j, i, s]) }))))
      data.frame(Run = x$run, LogLoss = -mean(log(pt)), Brier = mean((1 - pt)^2))
    }), .id = "SVM")
  })) %>% mutate(Dataset = nm)
}))
w <- pq %>% pivot_wider(id_cols = c(Dataset, Run), names_from = SVM, values_from = c(LogLoss, Brier)) %>%
  mutate(dLL_pct = 100 * (LogLoss_L2 - LogLoss_L1) / LogLoss_L1, dBr_pct = 100 * (Brier_L2 - Brier_L1) / Brier_L1)
write.csv(w, file.path(OUT, "probability_quality_by_split.csv"), row.names = FALSE)
s <- w %>% group_by(Dataset) %>% summarise(
  LL_L1 = mean(LogLoss_L1), LL_L2 = mean(LogLoss_L2), LL_change_pct = 100 * (mean(LogLoss_L2) / mean(LogLoss_L1) - 1),
  runs_L2_better_LL = sum(LogLoss_L2 < LogLoss_L1), p_LL = wilcox.test(LogLoss_L2, LogLoss_L1, paired = TRUE, exact = FALSE)$p.value,
  Br_change_pct = 100 * (mean(Brier_L2) / mean(Brier_L1) - 1),
  p_Br = wilcox.test(Brier_L2, Brier_L1, paired = TRUE, exact = FALSE)$p.value, .groups = "drop") %>%
  mutate(p_LL_holm = p.adjust(p_LL, "holm"), p_Br_holm = p.adjust(p_Br, "holm"))
sa <- acc %>% group_by(Dataset, k) %>% summarise(configs = n(), L1 = mean(L1), L2 = mean(L2), diff_pp = 100 * mean(diff),
  L2_higher = sum(diff > 0), L2_sig = sum(p_holm < 0.05 & diff > 0), L1_sig = sum(p_holm < 0.05 & diff < 0), .groups = "drop")
summ <- left_join(sa, s, by = "Dataset") %>% arrange(k, Dataset)
write.csv(summ, file.path(OUT, "summary_L1_vs_L2.csv"), row.names = FALSE)
print(as.data.frame(summ %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))))
