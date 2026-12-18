# Box plots over the 20 splits: graph with the most spanning trees versus the best
# graph type of each degree, with the complete graph as a horizontal line.
# Run from the repository root, after code/selection/graph_selection.R.
D <- "results/real/summary/graph_selection"
acc   <- read.csv(file.path(D, "run_level_accuracy.csv"))
types <- read.csv(file.path(D, "type_accuracy_and_properties.csv"))
DEGREES <- 3:6
COL <- c(best = "#9B7BC8", selected = "#F2C94C")  # not used elsewhere in the paper

pdf("paper/fig5selection.pdf", width = 3.5, height = 2.5, pointsize = 8)
layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), heights = c(1, 0.12))
par(mar = c(2.8, 3, 1.5, 0.3), mgp = c(2, 0.5, 0), las = 1, tcl = -0.3)
for (ds in c("mnist", "catalan")) {
  a <- acc[acc$Dataset == ds, ]
  runs <- function(row) { z <- a[a$Row == row, ]; 100 * z$Acc[order(z$Run)] }
  vals <- list(); same <- c()
  for (d in DEGREES) {
    s <- types[types$d == d, ]
    best <- s$Row[which.max(s[[paste0("Acc_", ds)]])]
    sel  <- s$Row[which.max(s$LogSpanningTrees)]
    vals <- c(vals, list(runs(best), runs(sel)))
    cat(sprintf("%-8s d=%d  best %.2f  selected %.2f  same graph %s\n",
                ds, d, mean(runs(best)), mean(runs(sel)), best == sel))
  }
  complete <- mean(runs(0))
  at <- as.vector(rbind(DEGREES - 0.18, DEGREES + 0.18))
  boxplot(vals, at = at, boxwex = 0.3, col = rep(COL, length(DEGREES)), xaxt = "n",
          xlim = c(2.5, 6.5), ylim = range(unlist(vals), complete), pch = 20, cex = 0.7,
          lty = 1, ylab = if (ds == "mnist") "Test accuracy (%)" else "")
  abline(h = complete, lty = 2, lwd = 1.2)
  axis(1, at = DEGREES)
  mtext("Degree d", side = 1, line = 1.7, cex = 0.85)
  title(main = c(mnist = "MNIST", catalan = "Catalan")[[ds]], font.main = 1, line = 0.6)
}
par(mar = c(0, 0, 0, 0)); plot.new()
legend("center", horiz = TRUE, bty = "n",
       legend = c("Best graph", "Most spanning trees", "Complete graph"),
       fill = c(COL, NA), border = c("black", "black", NA),
       lty = c(NA, NA, 2), lwd = c(NA, NA, 1.2), x.intersp = 0.4, cex = 0.9, seg.len = 1.2, text.width = NA)
invisible(dev.off())
