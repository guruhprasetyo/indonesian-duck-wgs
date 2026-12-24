#!/usr/bin/env Rscript
# Heatmaps of evalAdmix residual correlations per K (own base-R implementation).
# Upper colour limit 0.1 as in Garcia-Erill & Albrechtsen (2020); values beyond are truncated.
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
files <- list.files(dir, pattern = '^K[0-9]+\\.corres\\.ordered\\.tsv$', full.names = TRUE)
ks <- as.integer(sub('^K([0-9]+)\\..*', '\\1', basename(files)))
files <- files[order(ks)]; ks <- sort(ks)
pal <- colorRampPalette(c('#2166ac', '#f7f7f7', '#b2182b'))(101)
draw <- function(f, k) {
  d <- read.delim(f, check.names = FALSE)
  m <- as.matrix(d[, -(1:2)]); pop <- d$Population; n <- nrow(m)
  m[m > 0.1] <- 0.1; m[m < -0.1] <- -0.1
  image(1:n, 1:n, t(m[n:1, ]), col = pal, zlim = c(-0.1, 0.1), axes = FALSE, xlab = '', ylab = '',
        main = paste0('K = ', k), useRaster = TRUE)
  b <- cumsum(rle(as.character(pop))$lengths)
  abline(v = b[-length(b)] + 0.5, h = n - b[-length(b)] + 0.5, lwd = 1)
  mids <- (c(0, b[-length(b)]) + b) / 2 + 0.5
  axis(1, at = mids, labels = rle(as.character(pop))$values, las = 2, tick = FALSE, cex.axis = 0.6)
  axis(2, at = n - mids + 1, labels = rle(as.character(pop))$values, las = 1, tick = FALSE, cex.axis = 0.6)
}
ncol <- min(3, length(files)); nrow <- ceiling(length(files) / ncol)
for (dev in c('pdf', 'png')) {
  out <- file.path(dir, paste0('evaladmix_residuals.', dev))
  if (dev == 'pdf') pdf(out, width = 4.2 * ncol, height = 4.4 * nrow + 1) else
    png(out, width = 4.2 * ncol, height = 4.4 * nrow + 1, units = 'in', res = 200)
  layout(rbind(matrix(seq_len(nrow * ncol), nrow, byrow = TRUE), nrow * ncol + 1),
         heights = c(rep(1, nrow), 0.22))
  par(mar = c(5.5, 6, 2, 1))
  for (i in seq_along(files)) draw(files[i], ks[i])
  for (i in seq_len(nrow * ncol - length(files))) plot.new()
  par(mar = c(2.5, 10, 0.5, 10))
  image(seq(-0.1, 0.1, length.out = 101), 1, matrix(seq(-0.1, 0.1, length.out = 101)), col = pal,
        axes = FALSE, xlab = '', ylab = '')
  axis(1, at = c(-0.1, -0.05, 0, 0.05, 0.1), labels = c('<= -0.1', '-0.05', '0', '0.05', '>= 0.1'),
       cex.axis = 0.8)
  invisible(dev.off())
}
cat('evalAdmix plots written to', dir, '\n')
