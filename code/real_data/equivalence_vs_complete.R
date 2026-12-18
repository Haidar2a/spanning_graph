suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
MARGIN <- 0.01
BASE <- "results/real"
dsets <- commandArgs(TRUE)
if (!length(dsets)) dsets <- c("dry_bean", "satimage", "segment", "mnist", "catalan", "letter")

res <- list()
for (ds in dsets) {
  g <- read.csv(file.path(BASE, ds, "stats", "run_level_group_means.csv"))
  M <- max(g$m); KK <- g$k[1]; COMPLETE <- sprintf("%d_%d", KK, M)
  k9 <- g %>% filter(Config == COMPLETE) %>% select(SVM, Run, K9 = Acc)
  x <- g %>% filter(Config != COMPLETE) %>% inner_join(k9, by = c("SVM", "Run")) %>% mutate(d = Acc - K9)
  res[[ds]] <- x %>% group_by(Config, m, Group, SVM) %>% summarise(
    Dataset = ds, Edge_pct = 100 * first(m) / M, Mean_group = mean(Acc), Mean_K9 = mean(K9),
    Diff = mean(d), SE = sd(d) / sqrt(n()), n = n(), .groups = "drop") %>%
    mutate(CI90_lo = Diff - qt(0.95, n - 1) * SE, CI90_hi = Diff + qt(0.95, n - 1) * SE,
           p_lower = pt((Diff + MARGIN) / SE, n - 1, lower.tail = FALSE),
           p_upper = pt((Diff - MARGIN) / SE, n - 1),
           p_TOST = pmax(p_lower, p_upper), Equivalent = p_TOST < 0.05)
}
r <- bind_rows(res) %>% select(Dataset, Config, Edge_pct, Group, SVM, Mean_group, Mean_K9, Diff,
                               CI90_lo, CI90_hi, p_TOST, Equivalent) %>% arrange(Dataset, SVM, Edge_pct, Group)
for (ds in dsets) {
  write.csv(r %>% filter(Dataset == ds), file.path(BASE, ds, "stats", "equivalence_vs_K9.csv"), row.names = FALSE)
  z <- r %>% filter(Dataset == ds)
  png(file.path(BASE, ds, "stats", "loss_vs_complete_graph.png"), width = 1500, height = 650, res = 140)
  par(mfrow = c(1, 2), mar = c(4.5, 4.8, 3, 1))
  for (sv in c("L1-SVM", "L2-SVM")) {
    o <- z %>% filter(SVM == sv) %>% mutate(loss = -100 * Diff, lo = -100 * CI90_hi, hi = -100 * CI90_lo)
    yl <- range(c(0, o$lo, o$hi, 100 * MARGIN))
    plot(NA, xlim = c(15, 90), ylim = yl, xlab = "edges (% of complete graph)",
         ylab = sprintf("loss vs K%d (accuracy points)", KK), main = sv)
    rect(0, -100 * MARGIN, 100, 100 * MARGIN, col = "grey92", border = NA); abline(h = 0, col = "grey50")
    for (gp in list(c("VT", "#1f77b4", 19, 0), c("Regular_nonVT", "#2ca02c", 15, 0.8), c("Random_nonVT", "#d62728", 17, -0.8))) {
      q <- o %>% filter(Group == gp[1]) %>% arrange(Edge_pct); if (!nrow(q)) next
      xx <- q$Edge_pct + as.numeric(gp[4])
      lines(xx, q$loss, col = gp[2], lwd = 2, type = "b", pch = as.integer(gp[3]))
      arrows(xx, q$lo, xx, q$hi, angle = 90, code = 3, length = 0.03, col = gp[2])
    }
    legend("topright", c("symmetric", "regular non-symmetric", "non-symmetric", "equivalence margin +-1 pt"),
           col = c("#1f77b4", "#2ca02c", "#d62728", "grey80"), pch = c(19, 15, 17, 15), lty = c(1, 1, 1, NA),
           pt.cex = c(1, 1, 1, 2), bty = "n", cex = 0.85)
  }
  invisible(dev.off())
}
options(width = 220)
print(as.data.frame(r %>% mutate(across(c(Mean_group, Mean_K9, Diff, CI90_lo, CI90_hi), ~ round(.x, 4)),
                                 p_TOST = signif(p_TOST, 3))), row.names = FALSE)
