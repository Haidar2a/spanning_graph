suppressPackageStartupMessages({ library(ARTool); library(dplyr); library(tidyr) })
OUT <- "results/simulation/summary"; dir.create(OUT, showWarnings = FALSE)
DIRS <- c("4" = "results/simulation/kappa4/all_connected_6_9_7_14", "8" = "results/simulation/kappa8/all_connected_6_9_7_14",
          "16" = "results/simulation/kappa16/all_connected_6_9_7_14")
GROUP_LAB <- c(VT = "Symmetric", RegNonVT = "Regular\nnon-symmetric", NonRegNonVT = "Non-regular\nnon-symmetric",
               NonVT = "Non-symmetric")
GROUP_COL <- c(VT = "#1f77b4", RegNonVT = "#2ca02c", NonRegNonVT = "#d62728", NonVT = "#d62728")

run_means <- function(dir) {
  d <- readRDS(file.path(dir, "df_agg_all_configs.rds"))
  rc <- grep("^Acc_Run", names(d), value = TRUE)
  d <- d %>% mutate(Group = case_when(VT ~ "VT",
                                      Config == "7_14" & Regular ~ "RegNonVT",
                                      Config == "7_14" ~ "NonRegNonVT",
                                      TRUE ~ "NonVT"))
  d %>% select(Config, SVM, Group, all_of(rc)) %>% pivot_longer(all_of(rc), names_to = "Run", values_to = "Acc") %>%
    group_by(Config, SVM, Group, Run) %>% summarise(Acc = mean(Acc), N_graphs = n() / 1, .groups = "drop")
}
fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))

res <- list(); rm_all <- list()
for (kp in names(DIRS)) {
  rm <- run_means(DIRS[[kp]]) %>% mutate(kappa = as.integer(kp))
  rm_all[[kp]] <- rm
  for (cfg in c("6_9", "7_14")) for (sv in c("L1-SVM", "L2-SVM")) {
    x <- rm %>% filter(Config == cfg, SVM == sv) %>% mutate(Group = factor(Group), Run = factor(Run))
    m <- art(Acc ~ Group + (1 | Run), data = x)
    a <- as.data.frame(anova(m))
    pc <- as.data.frame(art.con(m, "Group", adjust = "holm"))
    w <- x %>% select(Run, Group, Acc) %>% pivot_wider(names_from = Group, values_from = Acc)
    pc$Mean_diff <- vapply(as.character(pc$contrast), function(cc) {
      g <- trimws(strsplit(cc, " - ")[[1]]); mean(w[[g[1]]] - w[[g[2]]]) }, 0)
    pc$Runs_first_better <- vapply(as.character(pc$contrast), function(cc) {
      g <- trimws(strsplit(cc, " - ")[[1]]); sum(w[[g[1]]] > w[[g[2]]]) }, 0)
    res[[paste(kp, cfg, sv)]] <- data.frame(kappa = as.integer(kp), Config = cfg, SVM = sv,
      ART_F = a$F, ART_df = a$Df, ART_df_res = a$Df.res, ART_p = a$`Pr(>F)`,
      contrast = pc$contrast, Mean_diff = pc$Mean_diff, Runs_first_better = pc$Runs_first_better,
      p_holm = pc$p.value)
  }
}
res <- do.call(rbind, res); rownames(res) <- NULL
rm_all <- bind_rows(rm_all)
write.csv(res, file.path(OUT, "ART_6_9_7_14_groups.csv"), row.names = FALSE)
write.csv(rm_all, file.path(OUT, "run_means_6_9_7_14_groups.csv"), row.names = FALSE)

draw_box <- function(x, pcs, groups, title, ylab = "accuracy (mean over graphs, per run)") {
  x$Group <- factor(x$Group, levels = groups)
  yr <- range(x$Acc); h <- diff(yr); top <- yr[2] + h * (0.15 + 0.17 * (nrow(pcs) - 1)) + h * 0.12
  boxplot(Acc ~ Group, data = x, names = GROUP_LAB[groups], col = adjustcolor(GROUP_COL[groups], 0.35),
          border = GROUP_COL[groups], ylim = c(yr[1] - 0.05 * h, top), ylab = ylab, xlab = "", main = title,
          outline = FALSE, lwd = 1.5, las = 1, cex.axis = 0.9)
  w <- x %>% select(Run, Group, Acc) %>% pivot_wider(names_from = Group, values_from = Acc)
  w <- w[, c("Run", groups)]
  set.seed(1)
  for (i in seq_along(groups))
    points(jitter(rep(i, nrow(w)), amount = 0.12), w[[groups[i]]], pch = 19, cex = 0.7, col = adjustcolor(GROUP_COL[groups[i]], 0.85))
  for (b in seq_len(nrow(pcs))) {
    g <- trimws(strsplit(as.character(pcs$contrast[b]), " - ")[[1]])
    i1 <- match(g[1], groups); i2 <- match(g[2], groups)
    yb <- yr[2] + h * (0.08 + 0.17 * (b - 1))
    segments(i1, yb, i2, yb); segments(c(i1, i2), yb, c(i1, i2), yb - h * 0.03)
    text(mean(c(i1, i2)), yb + h * 0.05, fmt_p(pcs$p_holm[b]), cex = 0.9, font = 2)
  }
}
order_pcs <- function(p, groups) {
  span <- vapply(as.character(p$contrast), function(cc) { g <- trimws(strsplit(cc, " - ")[[1]])
    abs(match(g[1], groups) - match(g[2], groups)) }, 0)
  p[order(span), ]
}
G69 <- c("VT", "NonVT"); G714 <- c("VT", "RegNonVT", "NonRegNonVT")

for (cfg in c("6_9", "7_14")) {
  groups <- if (cfg == "6_9") G69 else G714
  x <- rm_all %>% filter(kappa == 8, Config == cfg, SVM == "L2-SVM")
  pcs <- order_pcs(res %>% filter(kappa == 8, Config == cfg, SVM == "L2-SVM"), groups)
  png(file.path(OUT, sprintf("box_%s_kappa8_L2.png", cfg)), width = 1100, height = 900, res = 160)
  par(mar = c(5, 5, 4, 1))
  draw_box(x, pcs, groups, sprintf("(%s)  L2-SVM, kappa = 8", sub("_", ",", cfg)))
  mtext("dots = 20 runs; ART, run as block, Holm-adjusted", side = 1, line = 3.5, cex = 0.7, col = "grey30")
  invisible(dev.off())
}
png(file.path(OUT, "box_6_9_7_14_all_kappa_L2.png"), width = 2100, height = 1300, res = 160)
par(mfrow = c(2, 3), mar = c(5, 5, 3.5, 1))
for (cfg in c("6_9", "7_14")) for (kp in c(4, 8, 16)) {
  groups <- if (cfg == "6_9") G69 else G714
  draw_box(rm_all %>% filter(kappa == kp, Config == cfg, SVM == "L2-SVM"),
           order_pcs(res %>% filter(kappa == kp, Config == cfg, SVM == "L2-SVM"), groups), groups,
           sprintf("(%s), kappa = %d", sub("_", ",", cfg), kp))
}
invisible(dev.off())

options(width = 200)
print(res %>% filter(SVM == "L2-SVM") %>% select(kappa, Config, ART_p, contrast, Mean_diff, Runs_first_better, p_holm), digits = 3, row.names = FALSE)
