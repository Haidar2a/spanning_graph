library(ARTool)

KAPPA <- 8; SVM_USE <- "L2-SVM"
# Font sizes before reduction to one paper column.
AXIS_TICK_PT <- 16; AXIS_CATEGORY_PT <- 15; AXIS_TITLE_PT <- 17; P_VALUE_PT <- 13

LAB <- c(VT = "Symmetric", RegNonVT = "Regular\nnon-symmetric", NonRegNonVT = "Non-\nsymmetric",
         NonVT = "Non-symmetric ")

COL <- c(VT = "#2a78d6", RegNonVT = "#1baf7a", NonRegNonVT = "#eb6834", NonVT = "#eb6834")
fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))

rm_all <- read.csv("results/simulation/summary/run_means_6_9_7_14_groups.csv")

draw_box <- function(cfg, groups) {
  x <- rm_all[rm_all$kappa == KAPPA & rm_all$Config == cfg & rm_all$SVM == SVM_USE, ]
  x$Group <- factor(x$Group); x$Run <- factor(x$Run)

  pc <- as.data.frame(art.con(art(Acc ~ Group + (1 | Run), data = x), "Group", adjust = "holm"))
  pairs <- lapply(as.character(pc$contrast), function(cc) trimws(strsplit(cc, " - ")[[1]]))
  pc <- pc[order(sapply(pairs, function(g) abs(diff(match(g, groups))))), ]
  cat("\n(", sub("_", ",", cfg), ")\n", sep = ""); print(pc[, c("contrast", "p.value")], row.names = FALSE)

  x$Group <- factor(x$Group, levels = groups)
  yr <- range(x$Acc); h <- diff(yr); top <- yr[2] + h * (0.15 + 0.17 * (nrow(pc) - 1)) + h * 0.12
  boxplot(Acc ~ Group, data = x, names = LAB[groups], col = adjustcolor(COL[groups], 0.35), border = COL[groups],
          ylim = c(yr[1] - 0.05 * h, top), ylab = "Accuracy (mean over graphs, per run)", xlab = "",
          outline = FALSE, lwd = 1.5, las = 1, xaxt = "n", yaxt = "n",
          cex.lab = AXIS_TITLE_PT / par("ps"))
  axis(1, at = seq_along(groups), labels = FALSE)
  # Align the first label lines so the original two-line label has room below.
  category_cex <- AXIS_CATEGORY_PT / par("ps")
  label_y <- par("usr")[3] - 1.2 * strheight("M", cex = category_cex)
  label_x <- seq_along(groups)
  # Keep a visible gap between neighbouring labels by moving the outer ones apart.
  label_widths <- strwidth(trimws(LAB[groups]), cex = category_cex)
  needed <- head(label_widths, -1) / 2 + tail(label_widths, -1) / 2 +
    strwidth(if (length(groups) == 2) "MM" else "M", cex = category_cex) - diff(label_x)
  needed <- pmax(needed, 0)
  if (length(groups) == 2) {
    label_x <- label_x + c(-1, 1) * needed / 2
  } else {
    label_x <- label_x + c(-needed[1], 0, needed[2])
  }
  text(label_x, label_y, trimws(LAB[groups]), adj = c(0.5, 1),
       cex = category_cex, font = 1, col = "#000000", xpd = NA)
  axis(2, las = 1, cex.axis = AXIS_TICK_PT / par("ps"))

  set.seed(1)
  for (i in seq_along(groups)) {
    y <- x$Acc[x$Group == groups[i]]
    points(jitter(rep(i, length(y)), amount = 0.12), y, pch = 19, cex = 0.7, col = adjustcolor(COL[groups[i]], 0.85))
  }

  for (b in seq_len(nrow(pc))) {
    g <- trimws(strsplit(as.character(pc$contrast[b]), " - ")[[1]])
    i <- match(g, groups); yb <- yr[2] + h * (0.08 + 0.17 * (b - 1))
    segments(i[1], yb, i[2], yb); segments(i, yb, i, yb - h * 0.03)
    text(mean(i), yb + h * 0.05, fmt_p(pc$p.value[b]), cex = P_VALUE_PT / par("ps"), font = 2)
  }
}

pdf("paper/pboxplots_v2.pdf", width = 9.0, family = "Helvetica")
layout(matrix(c(1, 2), nrow = 1), widths = c(1.2, 1.6))
par(mar = c(5.5, 6, 1.5, 1), mgp = c(3.5, 0.9, 0),
    font.axis = 1, font.lab = 1, col.axis = "#000000", col.lab = "#000000")
draw_box("6_9", c("VT", "NonVT"))
draw_box("7_14", c("VT", "RegNonVT", "NonRegNonVT"))
dev.off()

