# Two figures from the cross-validation results (results/search_cv_<name>.rds, made by search_cv.R)
#   results/search_ledger_<name>.png   per outcome: what the theory predicts out of sample, what the theory plus the
#                                      search's additions predicts, and what the best model without constructs predicts
#   results/search_forced.png          forcing in more and more empty constructs: in-sample against out-of-sample R2
# Args: [names ...]
args <- commandArgs(TRUE); nms <- if (length(args)) args else c("ecsi", "corp"); nms <- nms[file.exists(sprintf("results/search_cv_%s.rds", nms))]
titles <- c(ecsi = "ECSI (mobi)", corp = "Corporate reputation")
ink <- "#191919"; ink2 <- "#666666"; grid <- "#e7e7e7"; axis_col <- "#c2c2c2"                 # text, secondary text, gridline, baseline
light_blue <- "#84b9f3"; dark_blue <- "#1757ac"; blue <- "#257de0"; orange <- "#f47230"       # validated: two steps of one hue; categorical slots 1 and 2
load_cv <- function(nm) { r <- readRDS(sprintf("results/search_cv_%s.rds", nm)); ok <- !vapply(r$cv, is.character, TRUE); cv <- r$cv[ok]; y <- r$y; case <- unlist(r$jobs[ok]); Y <- y[case, , drop = FALSE]
  pool <- function(k) do.call(rbind, lapply(cv, `[[`, k)); E0 <- colSums((Y - pool("naive"))^2)
  list(r = r, cv = cv, y = y, out = function(k) 1 - colSums((Y - pool(k))^2) / E0, inn = function(k) 1 - colSums((y - r$ins[[k]])^2) / colSums((y - rep(colMeans(y), each = nrow(y)))^2),
       reps = round(sum(lengths(r$jobs)) / nrow(y)), folds = length(r$jobs) / round(sum(lengths(r$jobs)) / nrow(y))) }
dot <- function(x, y, col, cex = 1.15) points(x, y, pch = 21, bg = col, col = "white", lwd = 2, cex = cex)   # marker with a ring in the surface colour

# ---- figure 1: the ledger, one file per data set ---------------------------------------------------------
for (nm in nms) { L <- load_cv(nm); th <- L$out("theory"); se <- L$out("search"); nc <- pmax(L$out("items_ridge"), L$out("items_forest")); outs <- names(th); q <- length(outs); ypos <- rev(seq_len(q))
  png(sprintf("results/search_ledger_%s.png", nm), width = 8, height = 1.9 + 0.5 * q, units = "in", res = 200)
  par(family = "sans", mar = c(3.4, 7.2, 4.6, 1.2), bg = "white", fg = ink, col.axis = ink2, col.lab = ink2, las = 1, mgp = c(2.1, 0.6, 0), tcl = 0, cex.lab = 0.9)
  xmax <- ceiling(max(th, se, nc) * 10 + 0.5) / 10; plot(NA, xlim = c(0, xmax), ylim = c(0.4, q + 0.6), axes = FALSE, xlab = expression("Out-of-sample " * R^2 * " of the outcome's scale score"), ylab = "", xaxs = "i")
  left <- grconvertX(0.015, "ndc", "user")                                                     # left edge for title, subtitle and legend
  xt <- seq(0, xmax, by = 0.1); abline(v = xt, col = grid, lwd = 1); abline(v = 0, col = axis_col, lwd = 1)
  axis(1, at = xt, labels = formatC(xt, format = "f", digits = 1), lwd = 0, cex.axis = 0.85); axis(2, at = ypos, labels = outs, lwd = 0, cex.axis = 0.95, col.axis = ink)
  segments(th, ypos, se, ypos, col = light_blue, lwd = 2, lend = 1)
  segments(nc, ypos - 0.2, nc, ypos + 0.2, col = ink2, lwd = 1.6, lend = 1)                   # reference mark: the best model without constructs
  dot(th, ypos, light_blue); dot(se, ypos, dark_blue)
  big <- which(se - th >= 0.02); if (length(big)) text(se[big], ypos[big] + 0.42, sprintf("%.2f", se[big]), cex = 0.8, col = ink)       # label only where the search changed something
  if (length(big)) text(th[big], ypos[big] + 0.42, sprintf("%.2f", th[big]), cex = 0.8, col = ink)
  mtext(sprintf("%s: what each outcome's upstream data predict", titles[[nm]]), side = 3, line = 3.1, adj = 0, at = left, cex = 1.1, font = 2, col = ink)
  mtext(sprintf("%d-fold cross-validation x %d; the search is repeated inside every training fold", L$folds, L$reps), side = 3, line = 2.0, adj = 0, at = left, cex = 0.8, col = ink2)
  par(xpd = NA); lx <- left; ly <- q + 0.95; w <- strwidth("M", cex = 0.8)
  dot(lx + w, ly, light_blue, 1); text(lx + 2.2 * w, ly, "theory structure", adj = 0, cex = 0.8, col = ink2); x2 <- lx + 2.2 * w + strwidth("theory structure", cex = 0.8) + 2.5 * w
  dot(x2, ly, dark_blue, 1); text(x2 + 1.2 * w, ly, "theory + additions of the search", adj = 0, cex = 0.8, col = ink2); x3 <- x2 + 1.2 * w + strwidth("theory + additions of the search", cex = 0.8) + 2.5 * w
  segments(x3, ly - 0.16, x3, ly + 0.16, col = ink2, lwd = 1.6, lend = 1); text(x3 + 1.2 * w, ly, "best model without constructs", adj = 0, cex = 0.8, col = ink2)
  dev.off() }

# ---- figure 2: the forced path, one panel per data set ------------------------------------------------------
# Left: 0 to 6 additions forced in (best remaining first, by robust gain minus a BIC penalty, no test).
# Right, apart from the path: the model of the calibrated search (in sample: the model chosen on all cases;
# out of sample: the whole search repeated inside every training fold).
if (length(nms)) { png("results/search_forced.png", width = max(9.4, 4.7 * length(nms)), height = 4.4, units = "in", res = 200)
  par(mfrow = c(1, max(2, length(nms))), family = "sans", bg = "white", fg = ink, col.axis = ink2, col.lab = ink2, las = 1, mgp = c(2.2, 0.6, 0), tcl = 0, oma = c(0, 0, 2.6, 0), cex.lab = 0.9)
  for (nm in nms) { L <- load_cv(nm); steps <- nrow(L$r$ins$forced_tab); fk <- paste0("forced_", seq_len(steps))
    inn <- c(mean(L$inn("theory")), vapply(fk, function(k) mean(L$inn(k)), 0)); out <- c(mean(L$out("theory")), vapply(fk, function(k) mean(L$out(k)), 0)); x <- 0:steps
    full <- if (file.exists(sprintf("results/search_%s.rds", nm))) readRDS(sprintf("results/search_%s.rds", nm)) else NULL
    s_in <- mean(L$inn("search")); s_out <- mean(L$out("search")); xs <- steps + 1.5
    rng <- range(inn, out, s_in, s_out); pad <- 0.12 * diff(rng); yl <- c(floor((rng[1] - pad) * 50) / 50, ceiling((rng[2] + pad) * 50) / 50); yt <- seq(yl[1], yl[2], by = 0.02)
    par(mar = c(4.4, 3.6, 2.4, 1.4)); plot(NA, xlim = c(-0.25, xs + 0.9), ylim = yl, axes = FALSE, xlab = "", ylab = "", yaxs = "i")
    segments(-0.25, yt, xs + 0.9, yt, col = grid, lwd = 1); segments(-0.25, yl[1], xs + 0.9, yl[1], col = axis_col, lwd = 1); segments(steps + 0.75, yl[1], steps + 0.75, yl[2], col = axis_col, lwd = 1)
    axis(1, at = x, lwd = 0, cex.axis = 0.85); axis(2, at = yt, labels = formatC(yt, format = "f", digits = 2), lwd = 0, cex.axis = 0.85)
    k <- if (is.null(full)) NA else length(full$added)
    axis(1, at = xs, labels = if (is.na(k)) "calibrated\nsearch" else sprintf("calibrated\nsearch: %d", k), lwd = 0, cex.axis = 0.78, padj = 0.55, col.axis = ink)
    mtext("Number of additions forced in, best remaining first", side = 1, line = 2.3, at = steps / 2, cex = 0.72, col = ink2)
    lines(x, inn, col = blue, lwd = 2); lines(x, out, col = orange, lwd = 2); dot(x, inn, blue, 1); dot(x, out, orange, 1); dot(xs, s_in, blue, 1); dot(xs, s_out, orange, 1)
    text(steps - 0.05, inn[steps + 1], "in sample", adj = c(1, -1.0), cex = 0.8, col = ink); text(steps - 0.05, out[steps + 1], "out of sample", adj = c(1, 2.0), cex = 0.8, col = ink)
    text(xs, s_in, sprintf("%.3f", s_in), adj = c(0.5, -1.0), cex = 0.72, col = ink); text(xs, s_out, sprintf("%.3f", s_out), adj = c(0.5, 2.0), cex = 0.72, col = ink)
    mtext(titles[[nm]], side = 3, line = 0.9, adj = 0, cex = 0.9, font = 2, col = ink); mtext(expression("Mean " * R^2 * " of the outcomes' scale scores"), side = 3, line = 0.0, adj = 0, cex = 0.7, col = ink2) }
  mtext("Forcing in more and more empty constructs, against stopping where the calibrated search stops", side = 3, outer = TRUE, line = 1.1, adj = 0.02, cex = 1.0, font = 2, col = ink)
  dev.off() }
cat("figures written for:", paste(nms, collapse = ", "), "\n")
