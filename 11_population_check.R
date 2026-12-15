#!/usr/bin/env Rscript
# Deterministic population calculations for Tables 3 and 4.
# Run from any working directory: Rscript path/to/code/11_population_check.R
# Only base/recommended R packages are required. No simulation seed is used.
# All 16 binary profiles are integrated under the stated latent-normal model.

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
if (length(file_arg) != 1L) stop("Run this script with Rscript.")
script_file <- normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)
package_root <- dirname(dirname(script_file))
source(file.path(package_root, "code", "00_lib.R"))
out_dir <- file.path(package_root, "results", "population")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
tables_dir <- file.path(package_root, "tables")
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
options(digits = 16)

mu <- c(.8, .6, .4, .2)
g <- c(.16, .12, .08, .04)
s <- c(.03, .06, .09, .12)
d <- 1 - s - g
a <- g + d * mu
r <- d / a
cuts <- qnorm(mu)
profiles <- as.matrix(expand.grid(rep(list(0:1), 4)))
colnames(profiles) <- paste0("alpha", 1:4)

profile_probabilities <- function(rho) {
  ans <- apply(profiles, 1L, function(al) {
    integrand <- function(z) vapply(z, function(zz) {
      pk <- pnorm((cuts - sqrt(rho) * zz) / sqrt(1 - rho))
      dnorm(zz) * prod(ifelse(al == 1L, pk, 1 - pk))
    }, numeric(1))
    integrate(integrand, -Inf, Inf, rel.tol = 1e-11,
              abs.tol = 1e-13, stop.on.error = TRUE)$value
  })
  stopifnot(all(ans > 0), abs(sum(ans) - 1) < 1e-10)
  ans / sum(ans)
}

weighted_cov <- function(x, weight, y = x) {
  x <- sweep(x, 2L, colSums(x * weight), "-")
  y <- sweep(y, 2L, colSums(y * weight), "-")
  crossprod(x * sqrt(weight), y * sqrt(weight))
}

pairwise_cells <- function(means, covariance) {
  p11 <- outer(means, means) + covariance
  diag(p11) <- means
  p10 <- outer(means, rep(1, length(means))) - p11
  p01 <- outer(rep(1, length(means)), means) - p11
  p00 <- 1 - p11 - p10 - p01
  list(p11 = p11, p10 = p10, p01 = p01, p00 = p00)
}

population_assoc <- function(cells) {
  od <- row(cells$p11) != col(cells$p11)
  all_cells <- unlist(lapply(cells, function(z) z[od]))
  # A valid population distribution is required; no fallback or clipping of
  # probabilities is used. The .99 cap below is the estimator's association cap.
  if (any(!is.finite(all_cells)) || any(all_cells <= 0))
    stop("The population association requires positive, valid pairwise cells.")
  odds <- cells$p11 * cells$p00 / (cells$p10 * cells$p01)
  assoc <- cos(pi / (1 + sqrt(odds)))
  diag(assoc) <- 1
  stopifnot(all(is.finite(assoc)))
  assoc[od] <- pmax(pmin(assoc[od], .99), -.99)
  fix_psd(assoc)
}

# Instrumentation of recover_Q: the same sequence of updates, with the ratios
# used for the last support decision retained before the next scale update.
# The returned Q is explicitly checked against the shared unmodified estimator.
recover_details <- function(L, half = .5, eps = 1e-10, maxit = 100L) {
  initial_L <- L <- as.matrix(L)
  J <- nrow(L); K <- ncol(L)
  Q <- matrix(0L, J, K)
  for (j in 1:J) {
    mj <- max(abs(L[j, ]))
    if (mj <= 0 || !is.finite(mj)) Q[j, which.max(abs(L[j, ]))] <- 1L
    else {
      Q[j, ] <- as.integer(abs(L[j, ]) >= half * mj)
      if (sum(Q[j, ]) == 0) Q[j, which.max(abs(L[j, ]))] <- 1L
    }
  }
  pr <- estimate_pr_given_Q(L, Q, eps = eps)
  p <- pr$p; r_scale <- pr$r
  converged <- FALSE
  for (it in 1:maxit) {
    old <- Q
    L <- L %*% procrustes_R(L, outer(p, r_scale) * Q)
    eta <- abs(L) / (outer(p, r_scale) + eps)
    ratios <- eta / apply(eta, 1L, max)
    for (j in 1:J) {
      mj <- max(eta[j, ])
      if (mj <= 0 || !is.finite(mj)) {
        Q[j, ] <- 0L; Q[j, which.max(eta[j, ])] <- 1L
      } else {
        Q[j, ] <- as.integer(eta[j, ] >= half * mj)
        if (sum(Q[j, ]) == 0) Q[j, which.max(eta[j, ])] <- 1L
      }
    }
    pr <- estimate_pr_given_Q(L, Q, eps = eps)
    p <- pr$p; r_scale <- pr$r
    if (sum(abs(Q - old)) == 0) { converged <- TRUE; break }
  }
  stopifnot(identical(Q, recover_Q(initial_L, half, eps, maxit)))
  stopifnot(all(is.finite(ratios)))
  refit_eta <- abs(L) / (outer(p, r_scale) + eps)
  refit_ratios <- refit_eta / apply(refit_eta, 1L, max)
  list(Q = Q, ratios = ratios, refit_ratios = refit_ratios,
       iterations = it, converged = converged)
}

save_matrix <- function(x, filename) {
  write.csv(data.frame(row = seq_len(nrow(x)), x),
            file.path(out_dir, filename), row.names = FALSE)
}

table3 <- table4 <- checks <- ratio_rows <- profile_rows <- k3_rows <- NULL
invalid_noB <- data.frame(design = character(), rho = numeric(),
                         item1 = integer(), item2 = integer(),
                         cell = character(), probability = numeric())
spectra <- NULL
for (rho in c(.1, .3, .5)) {
  weights <- profile_probabilities(rho)
  stopifnot(max(abs(colSums(profiles * weights) - mu)) < 1e-10)
  profile_rows <- rbind(profile_rows,
    data.frame(rho = rho, profile = 1:16, profiles, probability = weights))
  Sigma_alpha <- weighted_cov(profiles, weights)
  for (design in c("Q_I", "Q_II")) {
    Q <- get(design)
    prefix <- paste0(design, "_rho", format(rho, nsmall = 1))
    P <- t(apply(profiles, 1L, function(al)
      apply(Q, 1L, function(q) prod((g + d * al)[q == 1L]))))
    means <- colSums(P * weights)
    p_at_mu <- apply(Q, 1L, function(q) prod(a[q == 1L]))
    A <- outer(p_at_mu, r) * Q
    linear <- sweep(profiles, 2L, mu, "-") %*% t(A)
    remainder <- sweep(P, 2L, p_at_mu, "-") - linear
    C_mean <- weighted_cov(P, weights)
    Psi <- diag(colSums(P * (1 - P) * weights))
    Sigma_X <- C_mean + Psi
    C_linear <- A %*% Sigma_alpha %*% t(A)
    B <- C_mean - C_linear
    cross_term <- weighted_cov(linear, weights, remainder)
    B_expansion <- cross_term + t(cross_term) +
      weighted_cov(remainder, weights)
    covariance_identity_error <- max(abs(B - B_expansion))
    bernoulli_variance_error <- max(abs(diag(Sigma_X) - means * (1 - means)))
    response_expansion_error <- max(abs(P -
      (sweep(linear + remainder, 2L, p_at_mu, "+"))))
    stopifnot(covariance_identity_error < 1e-12,
              bernoulli_variance_error < 1e-12,
              response_expansion_error < 1e-12)

    cells <- pairwise_cells(means, Sigma_X)
    od <- row(Sigma_X) != col(Sigma_X)
    minimum_cell <- min(unlist(lapply(cells, function(z) z[od])))
    assoc <- population_assoc(cells)
    fit <- recover_details(fa_rotate(assoc, 4L))
    permutations <- all_perms(4L)
    scores <- apply(permutations, 1L, function(p) mean(fit$Q[, p] == Q))
    permutation <- permutations[which.max(scores), ]
    fitted_Q <- fit$Q[, permutation, drop = FALSE]
    ratios <- fit$ratios[, permutation, drop = FALSE]
    refit_ratios <- fit$refit_ratios[, permutation, drop = FALSE]
    stopifnot(identical(fitted_Q, q_align(fit$Q, Q)))
    min_required <- min(ratios[Q == 1L])
    max_absent <- max(ratios[Q == 0L])
    table4 <- rbind(table4, data.frame(
      design = design, rho = rho, entry_accuracy = mean(fitted_Q == Q),
      smallest_required_ratio = min_required,
      largest_nonrequired_ratio = max_absent,
      required_margin = min_required - .5,
      nonrequired_margin = .5 - max_absent,
      minimum_separation_margin = min(min_required - .5, .5 - max_absent),
      iterations = fit$iterations, converged = fit$converged))
    idx <- expand.grid(item = seq_len(nrow(Q)), attribute = seq_len(ncol(Q)))
    ratio_rows <- rbind(ratio_rows, data.frame(
      design = design, rho = rho, idx, true_q = as.vector(Q),
      estimated_q = as.vector(fitted_Q), decision_ratio = as.vector(ratios),
      post_refit_ratio = as.vector(refit_ratios)))

    lin_eigen <- eigen(C_linear, symmetric = TRUE, only.values = TRUE)$values
    checks <- rbind(checks, data.frame(
      design = design, rho = rho, probability_sum = sum(weights),
      minimum_full_pairwise_cell = minimum_cell,
      covariance_identity_error = covariance_identity_error,
      bernoulli_variance_error = bernoulli_variance_error,
      response_expansion_error = response_expansion_error,
      final_decision_support_matches = all((ratios >= .5) == fitted_Q),
      post_refit_support_matches = all((refit_ratios >= .5) == fitted_Q),
      B_spectral_norm = norm(B, type = "2"),
      fourth_linear_eigenvalue = lin_eigen[4L],
      B_to_fourth_eigenvalue = norm(B, type = "2") / lin_eigen[4L],
      noB_diagonal_mismatch = max(abs(diag(C_linear + Psi) - means * (1 - means)))))
    pearson_eigen <- eigen(cov2cor(Sigma_X), symmetric = TRUE, only.values = TRUE)$values
    residual <- residual_allK(assoc, 6L)
    spectra <- rbind(spectra, data.frame(design = design, rho = rho,
      eigenvalue1 = pearson_eigen[1], eigenvalue2 = pearson_eigen[2],
      eigenvalue3 = pearson_eigen[3], eigenvalue4 = pearson_eigen[4],
      eigenvalue5 = pearson_eigen[5], eigenvalue6 = pearson_eigen[6],
      D3 = residual[3] - residual[4], D4 = residual[4] - residual[5]))

    # Feasibility diagnostic only: this matrix is NOT passed to the estimator.
    # A retained exact mean with the linear covariance may fail Bernoulli bounds.
    noB_cells <- pairwise_cells(means, C_linear + Psi)
    for (nm in names(noB_cells)) {
      Z <- noB_cells[[nm]]
      bad <- which(Z < -1e-12 & upper.tri(Z), arr.ind = TRUE)
      if (nrow(bad)) invalid_noB <- rbind(invalid_noB, data.frame(
        design = design, rho = rho, item1 = bad[, 1], item2 = bad[, 2],
        cell = nm, probability = Z[bad]))
    }

    if (design == "Q_I") {
      Q3 <- recover_Q(fa_rotate(assoc, 3L))
      padded <- cbind(Q3, 0L)
      padded_scores <- apply(permutations, 1L,
        function(p) mean(padded[, p, drop = FALSE] == Q))
      padded_perm <- permutations[which.max(padded_scores), ]
      omitted <- which(padded_perm == 4L)
      k3_rows <- rbind(k3_rows, data.frame(rho = rho,
        omitted_attribute = omitted,
        padded_entry_accuracy = max(padded_scores),
        aligned_estimated_column_for_attribute1 = padded_perm[1],
        aligned_estimated_column_for_attribute2 = padded_perm[2],
        aligned_estimated_column_for_attribute3 = padded_perm[3],
        aligned_estimated_column_for_attribute4 = padded_perm[4]))
      standardized <- sweep(sweep(profiles, 2L, mu, "-"), 2L, r, "*")
      Dj <- apply(Q, 1L, function(q) {
        active <- which(q == 1L)
        z <- standardized[, active, drop = FALSE]
        lin <- rowSums(z)
        high <- apply(1 + z, 1L, prod) - 1 - lin
        sqrt(sum(weights * high^2) / sum(weights * lin^2))
      })
      E <- C_mean; diag(E) <- 0
      L <- C_linear; diag(L) <- 0
      complexity <- rowSums(Q)
      table3 <- rbind(table3, data.frame(rho = rho,
        mean_RMS_ratio_m2 = mean(Dj[complexity == 2]),
        mean_RMS_ratio_m3 = mean(Dj[complexity == 3]),
        mean_RMS_ratio_m4 = mean(Dj[complexity == 4]),
        offdiagonal_relative_Frobenius = sqrt(sum((E - L)^2) / sum(E^2)),
        offdiagonal_correlation = cor(E[upper.tri(E)], L[upper.tri(L)])))
    }
    save_matrix(Sigma_X, paste0(prefix, "_Sigma_X.csv"))
    save_matrix(C_linear, paste0(prefix, "_linear_covariance.csv"))
    save_matrix(B, paste0(prefix, "_B.csv"))
    save_matrix(assoc, paste0(prefix, "_association.csv"))
    write.csv(data.frame(item = seq_along(means), mean = means,
                        conditional_variance_mean = diag(Psi)),
              file.path(out_dir, paste0(prefix, "_means.csv")), row.names = FALSE)
  }
}

# Q_N is the particular 16-item sensitivity design in Section 4.1.1.
# It changes item count, pure-item frequency and complexity together.
Q_N <- rbind(diag(4L), diag(4L), matrix(c(
  1,1,0,0, 1,0,1,0, 1,0,0,1, 0,1,1,0,
  0,1,0,1, 0,0,1,1, 1,1,0,0, 0,0,1,1), byrow = TRUE, ncol = 4L))
for (rho in c(.1, .3, .5)) {
  weights <- profile_probabilities(rho)
  P <- t(apply(profiles, 1L, function(al)
    apply(Q_N, 1L, function(q) prod((g + d * al)[q == 1L]))))
  means <- colSums(P * weights)
  Sigma_X <- weighted_cov(P, weights) + diag(colSums(P * (1 - P) * weights))
  assoc <- population_assoc(pairwise_cells(means, Sigma_X))
  eigenvalues <- eigen(cov2cor(Sigma_X), symmetric = TRUE, only.values = TRUE)$values
  residual <- residual_allK(assoc, 6L)
  spectra <- rbind(spectra, data.frame(design = "Q_N", rho = rho,
    eigenvalue1 = eigenvalues[1], eigenvalue2 = eigenvalues[2],
    eigenvalue3 = eigenvalues[3], eigenvalue4 = eigenvalues[4],
    eigenvalue5 = eigenvalues[5], eigenvalue6 = eigenvalues[6],
    D3 = residual[3] - residual[4], D4 = residual[4] - residual[5]))
  save_matrix(Sigma_X, paste0("Q_N_rho", format(rho, nsmall = 1), "_Sigma_X.csv"))
}

outputs <- list(table3_remainder = table3, table4_full_population = table4,
                population_checks = checks, population_spectrum = spectra,
                profile_probabilities = profile_rows, aligned_ratios = ratio_rows,
                noB_feasibility_diagnostic = invalid_noB,
                QI_K3_alignment = k3_rows)
for (nm in names(outputs))
  write.csv(outputs[[nm]], file.path(out_dir, paste0(nm, ".csv")), row.names = FALSE)

# Canonical publication-table paths replace the obsolete full/no-B comparison.
publication_table4 <- data.frame(
  Q = gsub("_", "", table4$design), rho = table4$rho,
  version = "full_covariance", n_invalid_tables = 0L,
  accuracy = table4$entry_accuracy,
  n_wrong = as.integer(round(60 * (1 - table4$entry_accuracy))),
  min_ratio_required = table4$smallest_required_ratio,
  max_ratio_nonrequired = table4$largest_nonrequired_ratio,
  minimum_separation_margin = table4$minimum_separation_margin,
  iterations = table4$iterations,
  wrong_entries = vapply(seq_len(nrow(table4)), function(i) {
    z <- ratio_rows[ratio_rows$design == table4$design[i] &
                    ratio_rows$rho == table4$rho[i], ]
    z <- z[z$true_q != z$estimated_q, ]
    if (!nrow(z)) "none" else paste(sprintf("(%d,%d,%s)", z$item,
      z$attribute, ifelse(z$true_q == 0, "spurious", "missed")), collapse = " ")
  }, character(1)))
write.csv(publication_table4, file.path(tables_dir, "table_population_check.csv"),
          row.names = FALSE)
publication_eigen <- data.frame(Q = gsub("_", "", spectra$design), rho = spectra$rho,
  spectra[, paste0("eigenvalue", 1:6)])
names(publication_eigen)[3:8] <- paste0("lambda", 1:6)
write.csv(publication_eigen, file.path(tables_dir, "pa_eigenvalues.csv"), row.names = FALSE)

report <- capture.output({
  cat("DETERMINISTIC POPULATION CHECKS\n\n")
  cat("All 16 profiles; base-R adaptive quadrature; no simulation seed.\n")
  cat("Numerical integration tolerances: relative 1e-11; absolute 1e-13.\n")
  cat("Profile mass, prevalences, expansion, covariance identity and Bernoulli diagonals checked.\n")
  cat("Table 4 uses the exact full population only, with all pairwise cells positive.\n")
  cat("Instrumented support output agrees exactly with the shared recover_Q function.\n\n")
  cat("TABLE 3\n"); print(table3, row.names = FALSE)
  cat("\nTABLE 4 (FULL POPULATION ONLY)\n"); print(table4, row.names = FALSE)
  cat("\nPOPULATION SPECTRA\n"); print(spectra, row.names = FALSE)
  cat("\nQ_I POPULATION RECOVERY WITH K=3\n"); print(k3_rows, row.names = FALSE)
  cat("\nIDENTITY AND FEASIBILITY CHECKS\n"); print(checks, row.names = FALSE)
  cat("\nDIAGNOSTIC: INVALID NO-B PAIRWISE CELLS\n")
  print(invalid_noB, row.names = FALSE)
  cat("No no-B recovery result is calculated or used for the manuscript.\n")
  cat("\nSESSION INFORMATION\n"); print(sessionInfo())
})
writeLines(report, file.path(out_dir, "population_check.txt"))
writeLines(report, file.path(tables_dir, "text_section_4_1_population.txt"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
writeLines(c(
  "Population verification outputs",
  "",
  "Run: Rscript code/11_population_check.R (also works from another working directory).",
  "The script uses base R and no random seed. Results use deterministic quadrature",
  "over the one-factor representation of the equicorrelated latent-normal model.",
  "All 16 binary attribute profiles are included, with the manuscript's attribute-level",
  "g, s and prevalence values. Precision is numerical, not symbolic exactness.",
  "",
  "table3_remainder.csv supplies the covariance/remainder summaries in Table 3.",
  "table4_full_population.csv supplies the full-population recovery in Table 4.",
  "The canonical tables/table_population_check.csv now contains only full-covariance",
  "results; the obsolete no-B recovery comparison is not retained in that table.",
  "aligned_ratios.csv contains all item/attribute ratios after the best column permutation.",
  "The decision_ratio values are those used at the final support decision, before",
  "re-estimating scales. They supply the ratio summaries in Table 4. For transparency,",
  "post_refit_ratio records the ratio after the final scale update; this second ratio",
  "is not used for the stopping iteration's support decision. Both support checks",
  "are recorded in population_checks.csv.",
  "Positive minimum_separation_margin means every required ratio exceeds .5 and",
  "every nonrequired ratio is below .5. It is a diagnostic for the tested population",
  "and does not prove a perturbation guarantee for arbitrary covariances or samples.",
  "",
  "population_checks.csv verifies the full covariance decomposition and Bernoulli",
  "variance diagonal. It also records the B spectral norm for transparency.",
  "population_spectrum.csv contains exact-moment Pearson eigenvalues and the",
  "proposed selector's population off-diagonal residual gains D3 and D4.",
  "QI_K3_alignment.csv gives Stage 2 at K=3 after padding by one zero column",
  "and finding the best permutation against Q_I; estimated column 4 is that",
  "padding column. This is a recovered-support matching result, not a statement",
  "that a principal component corresponds to a particular attribute.",
  "",
  "noB_feasibility_diagnostic.csv is an audit diagnostic only. Subtracting B while",
  "retaining exact means can produce negative pairwise probabilities; no such",
  "matrix is passed to the estimator and no repaired no-B accuracy is reported.",
  "Each row is an invalid cell for an unordered item pair; the four rows in",
  "Q_I at rho=.5 concern four distinct unordered two-by-two tables.",
  "The matrix files and means provide the full numerical inputs to the checks.",
  "population_check.txt and sessionInfo.txt record the results and execution environment."
), file.path(out_dir, "README.txt"))
cat(paste(report, collapse = "\n"), "\n")
