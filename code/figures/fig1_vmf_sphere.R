tammes7_centers_3d <- function() {
  M <- rbind(
    c( 0.000000000000000,  0.000000000000000,  1.000000000000000),
    c( 0.951056516295154,  0.000000000000000,  0.309016994374947),
    c(-0.475528258147577,  0.823639103546332,  0.309016994374947),
    c(-0.475528258147577, -0.823639103546332,  0.309016994374947),
    c( 0.587785252292473,  0.809016994374947, -0.309016994374947),
    c(-0.951056516295154,  0.000000000000000, -0.309016994374947),
    c( 0.363271264002680, -0.809016994374947, -0.309016994374947)
  )
  M / sqrt(rowSums(M^2))
}

rvmf_3d <- function(n, mu, kappa) {
  mu <- as.numeric(mu)
  mu <- mu / sqrt(sum(mu^2))
  if (kappa < 1e-8) {
    X <- matrix(rnorm(n * 3), n, 3)
    return(X / sqrt(rowSums(X^2)))
  }
  b  <- (-2 * kappa + sqrt(4 * kappa^2 + 4)) / 2
  x0 <- (1 - b) / (1 + b)
  c  <- kappa * x0 + 2 * log(1 - x0^2)
  W <- numeric(n)
  i <- 1
  while (i <= n) {
    z <- rbeta(1, 1, 1)
    u <- runif(1)
    w <- (1 - (1 + b) * z) / (1 - (1 - b) * z)
    if (kappa * w + 2 * log(1 - x0 * w) - c >= log(u)) {
      W[i] <- w
      i <- i + 1
    }
  }
  V <- matrix(rnorm(n * 3), n, 3)
  V <- V - tcrossprod(V %*% mu, mu)
  V <- V / sqrt(rowSums(V^2))
  sqrt(1 - W^2) * V + W * matrix(mu, n, 3, byrow = TRUE)
}

gen_vmf7 <- function(centers, kappa, n_per_class, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  kappa <- rep_len(kappa, 7)
  X <- do.call(rbind, lapply(1:7, function(c0) rvmf_3d(n_per_class, centers[c0, ], kappa[c0])))
  list(X = X, y = rep(1:7, each = n_per_class))
}

ctr <- tammes7_centers_3d()
sim_data <- gen_vmf7(ctr, kappa = 8, n_per_class = 50, seed = 121)

# Static projection of the sphere. Marker shapes and large mean symbols keep classes readable in black and white.
COL <- c("#1b7f5f", "#d95f02", "#3b53a4", "#c0398f", "#4d8a10", "#a87b00", "#6b4226")
PCH <- c(16, 0, 17, 6, 3, 8, 4)
unit <- function(a) a / sqrt(sum(a^2))
cross <- function(a, b) c(a[2]*b[3] - a[3]*b[2], a[3]*b[1] - a[1]*b[3], a[1]*b[2] - a[2]*b[1])
az <- 53 * pi / 180; el <- 15 * pi / 180     # matches the current saved view
v <- c(cos(el) * cos(az), cos(el) * sin(az), sin(el))
rt <- unit(cross(c(0, 0, 1), v)); up <- cross(v, rt)
proj <- function(M) list(x = drop(M %*% rt), y = drop(M %*% up), d = drop(M %*% v))
arc <- function(M) {
  p <- proj(M)
  for (front in c(FALSE, TRUE)) {
    keep <- (p$d >= 0) == front
    lines(ifelse(keep, p$x, NA), ifelse(keep, p$y, NA),
          col = if (front) "grey72" else "grey85", lty = if (front) 1 else 3, lwd = 0.8)
  }
}
pdf("paper/vMFD.pdf", width = 7.4, height = 5.4, family = "Helvetica", pointsize = 14)
layout(matrix(1:2, 1), widths = c(5.4, 2))
par(mar = c(0, 0, 0, 0))
plot(NA, xlim = c(-1.13, 1.13), ylim = c(-1.13, 1.13), asp = 1, axes = FALSE, xlab = "", ylab = "")
t <- seq(0, 2 * pi, length.out = 361)
polygon(cos(t), sin(t), col = "grey97", border = "grey45", lwd = 1)
for (lat in seq(-60, 60, 30) * pi / 180) arc(cbind(cos(lat) * cos(t), cos(lat) * sin(t), sin(lat)))
for (lon in seq(0, 150, 30) * pi / 180) arc(cbind(cos(t) * cos(lon), cos(t) * sin(lon), sin(t)))
P <- proj(sim_data$X); k <- sim_data$y; fr <- P$d >= 0
points(P$x[!fr], P$y[!fr], pch = PCH[k[!fr]], col = adjustcolor(COL[k[!fr]], 0.6), cex = 0.7, lwd = 1.1)
points(P$x[fr], P$y[fr], pch = PCH[k[fr]], col = COL[k[fr]], cex = 0.85, lwd = 1.5)
C <- proj(ctr)
# mean directions: the class's own symbol, larger, on a white disc with a black edge
for (i in order(C$d)) {
  a <- if (C$d[i] >= 0) 1 else 0.75
  points(C$x[i], C$y[i], pch = 21, cex = 3.1, lwd = 1.4, bg = adjustcolor("white", 0.95),
         col = adjustcolor("black", a))
  points(C$x[i], C$y[i], pch = PCH[i], cex = 1.7, lwd = 3, col = adjustcolor(COL[i], a))
}
# small orientation indicator
o <- c(-0.98, -0.95); A <- proj(diag(3))
arrows(o[1], o[2], o[1] + 0.19 * A$x, o[2] + 0.19 * A$y, length = 0.05, lwd = 1)
text(o[1] + 0.26 * A$x, o[2] + 0.26 * A$y, c("X", "Y", "Z"), cex = 0.8, xpd = NA)
plot.new()
legend("left", legend = paste("Class", 1:7), pch = PCH, col = COL, pt.lwd = 1.6, pt.cex = 1.15,
       bty = "n", y.intersp = 1.35, xpd = NA)
invisible(dev.off())
