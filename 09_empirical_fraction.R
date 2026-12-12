################################################################################
# 09_empirical_fraction.R
#
# Section 4.2: the fraction subtraction data of de la Torre (2009), 536
# examinees, 15 items, 5 attributes, distributed as CDM::data.fraction1.
#   Stage 1 : the permutation selector (K_max = 6, B = 100) and the proportion
#             of the total variance of the association matrix carried by its
#             first two components
#   Stage 2 : the proposed method at the selected K (its columns are compared
#             with the columns of the expert Q-matrix Q_D) and at K = 5, which
#             gives Q_E of Table 2; Q_E is aligned to Q_D by the best column
#             permutation and the agreement, extra and missing entries are
#             counted
# Stage 2 is deterministic; the seed covers the selector's permutations only.
# Output : tables/table2_QE.csv (Q_D and the aligned Q_E), tables/text_section_4_2.txt
# Requires the CDM package.
################################################################################
this_file <- (function() { a <- commandArgs(); f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) return(normalizePath(f[1])); for (fr in rev(sys.frames())) if (!is.null(fr$ofile)) return(normalizePath(fr$ofile))
  stop("run this script with Rscript, or source() it by file name") })()
ROOT <- normalizePath(file.path(dirname(this_file), "..")); setwd(ROOT); source(file.path("code", "00_lib.R"))
dir.create("tables", showWarnings = FALSE)
suppressMessages(library(CDM))
data("data.fraction1", package = "CDM")
X <- as.matrix(data.fraction1$data); Q_D <- as.matrix(data.fraction1$q.matrix); storage.mode(Q_D) <- "integer"
stopifnot(nrow(X) == 536L, ncol(X) == 15L, all(dim(Q_D) == c(15L, 5L)))
## Q_D and Q_E as printed in Table 2 of the manuscript, for verification
Q_D_paper <- matrix(c(1,0,0,0,0, 1,1,1,1,0, 1,0,0,0,0, 1,1,1,1,1, 0,0,1,0,0, 1,1,1,1,0, 1,1,1,1,0, 1,1,0,0,0, 1,0,1,0,0, 1,0,1,1,1,
                      1,0,1,0,0, 1,0,1,1,0, 1,1,1,1,0, 1,1,1,1,1, 1,1,1,1,0), byrow = TRUE, ncol = 5)
Q_E_paper <- matrix(c(1,1,0,1,1, 0,0,0,1,0, 1,0,0,0,0, 1,0,0,1,1, 0,0,1,0,0, 1,0,0,1,0, 1,0,0,1,0, 1,0,0,0,0, 1,0,0,0,0, 1,0,0,1,1,
                      1,0,0,0,0, 1,0,0,1,0, 1,0,0,1,0, 1,0,0,1,1, 1,0,0,1,0), byrow = TRUE, ncol = 5)
if (!all(Q_D == Q_D_paper)) warning("CDM::data.fraction1$q.matrix differs from Q_D as printed in Table 2")

set.seed(20240901)
R_hat <- or_cosine_assoc(X); ev <- eigen(R_hat, symmetric = TRUE, only.values = TRUE)$values
K_hat <- select_K(X, 6L, 100L); var2 <- sum(ev[1:2]) / sum(ev)
Q_at_Khat <- estimate_Q(X, K_hat, "varimax")
col_match <- sapply(seq_len(ncol(Q_at_Khat)), function(k) apply(Q_D, 2, function(qd) mean(Q_at_Khat[, k] == qd)))
dimnames(col_match) <- list(paste0("Q_D attribute ", 1:5), paste0("estimated column ", seq_len(ncol(Q_at_Khat))))
Q_E <- estimate_Q(X, 5L, "varimax"); Q_E_aligned <- q_align(Q_E, Q_D)
agree <- sum(Q_E_aligned == Q_D); extra <- sum(Q_E_aligned == 1 & Q_D == 0); missing <- sum(Q_E_aligned == 0 & Q_D == 1)
same_as_paper <- all(Q_E_aligned == Q_E_paper)

lines <- c("Section 4.2 (fraction subtraction data, CDM::data.fraction1)",
  sprintf("Stage 1: K_hat = %d; the first two components carry %.1f%% of the total variance of the association matrix (eigenvalues %s)",
          K_hat, 100 * var2, paste(formatC(ev, format = "f", digits = 3), collapse = ", ")),
  sprintf("Stage 2 at K_hat = %d: proportion of entries in which each estimated column equals each column of Q_D", K_hat),
  capture.output(print(round(col_match, 3))),
  sprintf("Stage 2 at K = 5 (Q_E, aligned to Q_D): agreement %d of 75 (%.1f%%), %d extra entries, %d missing entries", agree, 100 * agree / 75, extra, missing),
  sprintf("Q_E aligned equals Q_E as printed in Table 2: %s", if (same_as_paper) "yes" else "NO (compare tables/table2_QE.csv with Table 2)"))
writeLines(lines, "tables/text_section_4_2.txt"); cat(lines, sep = "\n")
out <- data.frame(item = 1:15, Q_D, Q_E_aligned); names(out) <- c("item", paste0("QD_a", 1:5), paste0("QE_a", 1:5))
write.csv(out, "tables/table2_QE.csv", row.names = FALSE)
cat("written: tables/table2_QE.csv, tables/text_section_4_2.txt\n")
