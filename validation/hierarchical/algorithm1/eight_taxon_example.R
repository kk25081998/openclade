# The authors' R functions (github.com/stjohn/hsj) on the eight-taxon tree, with the scores and labels of every node shown.
# Run it with the folder "code" of that repository:  Rscript eight_taxon_example.R path/to/hsj/code
# It needs no R packages. hsjHelper() is changed in one place only: it also returns its table of scores and its labels.
src <- commandArgs(TRUE)[1]
for (f in c("hsjScorer.R", "dissimilarity_functions.R")) for (e in parse(file.path(src, f))) if (is.call(e) && as.character(e[[1]]) %in% c("<-", "=") && as.character(e[[2]]) %in% c("hsjHelper", "initialInternalLabels", "alpha.coefficient")) eval(e, globalenv())
b <- body(hsjHelper); stopifnot(identical(b[[length(b)]], quote(return(score)))); b[[length(b)]] <- quote(return(list(score = score, scores = scores, labels = clad$Matrix_1$Matrix))); body(hsjHelper) <- b
tips <- c(A = "00", B = "11", C = "-", D = "00", E = "-", F = "00", G = "-", H = "10")
M <- t(sapply(tips, function(x) if (x == "-") c("0", "", "") else c("1", strsplit(x, "")[[1]])))
clad <- list(Matrix_1 = list(Matrix = M, Ordering = rep("unord", 3), Weights = rep(1, 3), MinVals = rep(0, 3), MaxVals = rep(1, 3)))
# nodes 9 = (G,H), 10 = (F,(G,H)), ... 15 = the root; two edges to a parent, children first
E <- NULL; below <- 8; nm <- "H"; nodes <- character(0)
for (i in 7:1) { p <- 16 - i; E <- rbind(E, c(p, i), c(p, below)); nm <- paste0("(", names(tips)[i], ",", nm, ")"); nodes[as.character(p)] <- nm; below <- p }
tree <- list(edge = E, Nnode = 7); types <- data.frame(Char = c("1", "2", "3"), Type = c("P", "S", "S"), Sub = c(NA, "1", "1"))
run <- function(title, set = NULL) {
  L <- initialInternalLabels(tree, clad, 8, 15)
  if (!is.null(set)) L$Matrix_1$Matrix[10, 2:3] <- set
  r <- hsjHelper(tree, L, 8, 15, 1, cPrim = TRUE, charTypes = types)
  cat("\n", title, ": score ", r$score, "\n", sep = "")
  print(data.frame(node = nodes, absent = r$scores[9:15, 1], present = r$scores[9:15, 2], label = paste(r$labels[9:15, 2], r$labels[9:15, 3], sep = ","), row.names = NULL), right = FALSE)
}
run("As published"); run("With 0,0 at (F,(G,H))", c("0", "0")); run("With 0/1,0 at (F,(G,H))", c("0/1", "0"))
