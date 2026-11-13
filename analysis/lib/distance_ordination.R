# Uncorrected PCoA and distance-based RDA permutation inference.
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

dbrda_table <- function(formula, data, permutations, by = "margin") {
  model_env <- new.env(parent = environment(formula))
  model_env$data <- data
  environment(formula) <- model_env
  fit <- vegan::dbrda(formula, data = data, add = FALSE, sqrt.dist = FALSE)
  test <- as.data.frame(anova(fit, permutations = permutations, by = by, model = "reduced"))
  inertia <- if ("Variance" %in% names(test)) test$Variance else test$SumOfSqs
  tab <- data.frame(Df = test$Df, SumOfSqs = inertia, R2 = inertia / fit$tot.chi,
                    F = test$F, check.names = FALSE)
  tab$`Pr(>F)` <- test$`Pr(>F)`
  rownames(tab) <- rownames(test)
  tab["Total", ] <- c(nrow(data)-1, fit$tot.chi, 1, NA, NA)
  tab$Permutations <- nrow(attr(test, "F.perm"))
  attr(tab, "model") <- fit
  tab
}
