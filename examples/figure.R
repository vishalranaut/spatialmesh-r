library(spatialmesh)
set.seed(2607)
destination <- commandArgs(trailingOnly = TRUE)
file <- if (length(destination)) destination[1] else "docs/example.png"
png(file, width = 1440, height = 720, res = 144, bg = "#FAFBF9")
ink <- "#152E43"
teal <- "#087D77"
rust <- "#C84B27"
gold <- "#E2B040"
muted <- "#536878"
fog <- "#DDE7E8"
par(family = "sans", fg = ink, col = ink, col.lab = muted, col.axis = muted,
    mar = c(4.1, 4.8, 4.8, 1.6), las = 1, mgp = c(2.7, .65, 0), tcl = 0)
heading <- function(title, subtitle) {
  mtext(title, side = 3, line = 2.58, adj = 0, cex = 1.32, font = 2, col = ink)
  mtext(subtitle, side = 3, line = 1.06, adj = 0, cex = .91, col = muted)
}
canvas <- function(x, y, xlab, ylab, ticks = TRUE) {
  plot(x, y, type = "n", axes = FALSE, xlab = "", ylab = "")
  abline(h = axTicks(2), col = fog)
  if (ticks) axis(1)
  axis(2)
  mtext(xlab, 1, line = 2.4, cex = .94, col = muted)
  mtext(ylab, 2, line = 3.3, cex = .94, col = muted, las = 0)
}

p <- matrix(runif(200), ncol = 2)
p <- p[(p[, 1] - .6)^2 + (p[, 2] - .45)^2 > .045,]
v <- sin(p[, 1] * 5) + cos(6 * p[, 2]) + rnorm(nrow(p), sd = .1)
m <- fit_field(p, v)
u <- seq(0, 1, length.out = 64)
a <- krige_field(m, as.matrix(expand.grid(u, u)))
par(mfrow = c(1, 2), mar = c(2.5, 2.7, 4.3, 1), cex = 1)
for (j in 1:2) {
  z <- matrix(list(a$mean, sqrt(a$variance))[[j]], length(u))
  pal <- if (j == 1) c(ink, teal, "#F4D664") else c("#E5F3F2", "#EDA460", "#982B23")
  image(u, u, z, col = grDevices::colorRampPalette(pal)(80), xlab = "", ylab = "",
        useRaster = TRUE, axes = FALSE)
  contour(u, u, z, add = TRUE, col = "#FFFFFFC0", labcex = .7)
  points(p, pch = 21, col = ink, bg = "white", cex = .65)
  axis(1)
  axis(2)
  mtext(c("Estimated surface", "Prediction uncertainty")[j], side = 3, line = 2.25,
        adj = 0, cex = 1.2, font = 2, col = ink)
  mtext(c("Yellow indicates a higher mean", "Red indicates higher standard error")[j],
        side = 3, line = .7, adj = 0, cex = .85, col = muted)
}
invisible(dev.off())
