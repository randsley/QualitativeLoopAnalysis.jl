# Records the output of the R package LoopAnalyst in reference.txt, which
# test/runtests.jl compares with this package. Not run by the tests. To regenerate:
#
#     Rscript test/loopanalyst/generate.R > test/loopanalyst/reference.txt
#
# The networks are the models bundled with LoopAnalyst and a few random ones.
suppressMessages(library(LoopAnalyst))

out <- function(name, M) {
  cat(name, "\n", sep = "")
  cells <- format(round(M, 8), digits = 9, drop0trailing = TRUE)
  cat(apply(cells, 1, paste, collapse = " "), sep = "\n")
}

record <- function(name, source, A) {
  A <- unname(A)
  cat("\nnetwork ", name, "\n", "# ", source, "\n", sep = "")
  out("A", A)
  out("adjoint", unname(make.adjoint(A)))
  out("T", unname(make.T(A)))
  out("wfm", unname(make.wfm(A, digits = 8)))
}

cat("# Output of the R package LoopAnalyst (Alexis Dinno), recorded by generate.R.\n")
cat("# Source: https://cran.r-project.org/package=LoopAnalyst, version ",
    as.character(packageVersion("LoopAnalyst")), ", licence GPL-2\n", sep = "")
cat("# Functions: make.adjoint, make.T, make.wfm(digits = 8)\n")
cat("# ", R.version.string, "; recorded ", format(Sys.Date()), "\n", sep = "")

data(cm.levins, cm.DLR, cm.dambacher, submatrix)
record("cm.levins", "LoopAnalyst data: Levins & Schultz (1996), figure 2", cm.levins)
record("cm.DLR", "LoopAnalyst data: Dambacher, Levins & Rossignol (2005), figure 2", cm.DLR)
record("cm.dambacher", "LoopAnalyst data: Dambacher, Li & Rossignol (2002), figure 1", cm.dambacher)
record("submatrix", "LoopAnalyst data: derived from cm.dambacher", submatrix)

# Random signs on a directed ring plus random links, so every variable has a parent and
# a child, with some self-effects.
set.seed(20261230)
sizes <- c(5, 6, 6, 7)
for (r in seq_along(sizes)) {
  n <- sizes[r]
  A <- matrix(0, n, n)
  for (j in 1:n) A[j %% n + 1, j] <- sample(c(-1, 1), 1)
  free <- which(A == 0)
  k <- sample(free, round(0.35 * length(free)))
  A[k] <- sample(c(-1, 1), length(k), replace = TRUE)
  record(paste0("random", r), paste("random network of", n, "variables"), A)
}
