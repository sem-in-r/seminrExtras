# Is Image -> Quality an omitted path or an unreliable mediator (Expectation)? Disattenuated (PLSc) estimates of the revised ECSI model
options(width = 200); suppressMessages(library(seminr)); source("specs.R")
sm_rev <- relationships(paths(from = "Image", to = c("Expectation", "Quality", "Satisfaction", "Loyalty")), paths(from = "Expectation", to = c("Quality", "Value", "Satisfaction")),
  paths(from = "Quality", to = c("Value", "Satisfaction")), paths(from = "Value", to = "Satisfaction"), paths(from = "Satisfaction", to = c("Complaints", "Loyalty")), paths(from = "Complaints", to = "Loyalty"))
pA <- suppressMessages(estimate_pls(mobi, mobi_mms[[1]], sm_rev)); pC <- suppressWarnings(suppressMessages(estimate_pls(mobi, as.reflective(mobi_mms[[1]]), sm_rev)))
rel <- summary(pA)$reliability; cat("reliability (composite model):\n"); print(round(rel[, c("alpha", "rhoA", "AVE")], 3))
cat("\nQuality equation:           Image->Quality  Expectation->Quality  R2\n")
cat(sprintf("PLS Mode A                  %.3f           %.3f                 %.3f\n", pA$path_coef["Image", "Quality"], pA$path_coef["Expectation", "Quality"], pA$rSquared[1, "Quality"]))
cat(sprintf("PLSc (disattenuated)        %.3f           %.3f                 %.3f\n", pC$path_coef["Image", "Quality"], pC$path_coef["Expectation", "Quality"], pC$rSquared[1, "Quality"]))
cs <- c("Image", "Expectation", "Quality"); R <- cor(pA$construct_scores[, cs]); ra <- rel[cs, "rhoA"]; Rd <- R / sqrt(outer(ra, ra)); diag(Rd) <- 1
cat("\ncomposite correlations:\n"); print(round(R, 3)); cat("disattenuated by rho_A:\n"); print(round(Rd, 3))
# how unreliable must Expectation be for full mediation (Image -> Expectation -> Quality) to hold?  need r(I,Q) = r(I,E) r(E,Q) / rel_E  (others error-free)
cat("\nreliability of Expectation at which the direct Image->Quality path vanishes (Image, Quality taken as error-free):", round(R[1, 2] * R[2, 3] / R[1, 3], 3), "\n")
cat("same using rho_A-disattenuated Image and Quality:", round((R[1, 2] * R[2, 3]) / (R[1, 3]) * 1, 3), "-> with rho_A(Image) =", round(ra[1], 3), ", rho_A(Quality) =", round(ra[3], 3), ": required rel_E =", round(R[1, 2] * R[2, 3] / R[1, 3], 3), "(unchanged: the Image and Quality reliabilities cancel)\n")
set.seed(1); b <- replicate(200, { d <- mobi[sample(nrow(mobi), replace = TRUE), ]; p <- tryCatch(suppressWarnings(suppressMessages(estimate_pls(d, as.reflective(mobi_mms[[1]]), sm_rev))), error = function(e) NULL); if (is.null(p)) c(NA, NA) else c(p$path_coef["Image", "Quality"], p$path_coef["Expectation", "Quality"]) })
cat("PLSc bootstrap (200): Image->Quality median", round(median(b[1, ], na.rm = TRUE), 3), "2.5%/97.5%", round(quantile(b[1, ], c(.025, .975), na.rm = TRUE), 3), "| Expectation->Quality median", round(median(b[2, ], na.rm = TRUE), 3), "2.5%/97.5%", round(quantile(b[2, ], c(.025, .975), na.rm = TRUE), 3), "| failed", sum(is.na(b[1, ])), "\n")
