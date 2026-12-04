# Uncorrected PCoA and PERMANOVA inference.
uncorrected_pcoa <- function(d) {
  ord <- ape::pcoa(d, correction = "none")
  eig <- ord$values$Eigenvalues
  positive <- eig[eig > 0]
  list(coordinates = ord$vectors,
       explained = 100 * positive / sum(positive),
       eigenvalues = data.frame(Axis = seq_along(eig), Eigenvalue = eig,
         Positive_inertia = sum(positive), Negative_inertia = sum(eig[eig < 0]),
         Negative_absolute_fraction = sum(abs(eig[eig < 0])) / sum(abs(eig))))
}

permanova_table <- function(formula, data, permutations, by = "margin") {
  # adonis2 tests each term conditional on all other terms when by="margin".
  test <- vegan::adonis2(formula, data = data, permutations = permutations,
                         by = by, add = FALSE, sqrt.dist = FALSE)
  tab <- as.data.frame(test)
  # Within-station permutations do not test differences between stations.
  if ("Station" %in% rownames(tab)) tab["Station", "Pr(>F)"] <- NA_real_
  tab
}
