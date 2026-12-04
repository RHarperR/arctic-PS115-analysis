# Primary treatment model with a Station random intercept.
# Exports degrees of freedom, F, per-term partial R2 (SS_term/(SS_term+SS_resid)),
# model-level Nakagawa R2 and the treatment contrast estimates, so that every
# reported P value is accompanied by an effect size.
# Nakagawa R2 computed directly from the fitted variance components. performance::r2
# returns NA conditional R2 when a variance component is estimated very close to zero,
# which happens for the smaller PCoA axes.
nakagawa_r2 <- function(fit) {
  vc <- as.data.frame(lme4::VarCorr(fit))
  var_rand <- sum(vc$vcov[vc$grp != "Residual"])
  var_res <- sum(vc$vcov[vc$grp == "Residual"])
  var_fix <- stats::var(stats::predict(fit, re.form = NA))
  total <- var_fix + var_rand + var_res
  c(marginal = var_fix / total, conditional = (var_fix + var_rand) / total)
}

export_alpha_comparison <- function(ad, out_dir) {
  ad$Substrate <- factor(ad$Substrate, levels=c("control", "light_oil", "heavy_oil"))
  ad$Nutrient_amendment <- factor(ad$Nutrient_amendment, levels=c("unamended", "amended"))
  ad$Pressure_status <- factor(ad$Pressure_status, levels=c("ambient", "pressurized"))
  specifications <- c(Neither="Substrate + Nutrient_amendment + Pressure_status")
  tests <- list(); coefs <- list(); i <- 0L; j <- 0L
  for (response in c("Shannon","Chao1")) for (spec in names(specifications)) {
    form <- as.formula(paste(response,"~",specifications[[spec]],"+ (1 | Station)"))
    fit <- lmerTest::lmer(form,data=ad,REML=TRUE)
    tab <- as.data.frame(anova(fit,type=3,ddf="Satterthwaite"))
    ss_resid <- sum(residuals(fit)^2)
    tab$Partial_R2 <- tab[["Sum Sq"]] / (tab[["Sum Sq"]] + ss_resid)
    tab$Term <- rownames(tab); tab$Response <- response; tab$Specification <- spec
    tab$Formula <- paste(deparse(form),collapse=" "); tab$Singular <- lme4::isSingular(fit)
    r2 <- nakagawa_r2(fit)
    tab$Marginal_R2 <- unname(r2[["marginal"]])
    tab$Conditional_R2 <- unname(r2[["conditional"]])
    i <- i+1L; tests[[i]] <- tab

    co <- as.data.frame(summary(fit)$coefficients)
    names(co) <- c("Estimate","Std_error","df","t_value","p_raw")
    co$Contrast <- rownames(co); co$Response <- response; co$Specification <- spec
    co <- co[grepl("^Substrate|^Nutrient_amendment|^Pressure_status", co$Contrast), ]
    j <- j+1L; coefs[[j]] <- co
  }
  tests <- do.call(rbind,tests)
  coefs <- do.call(rbind,coefs)
  treatments <- c(Substrate="Oil treatment",Nutrient_amendment="Nutrient amendment",Pressure_status="Pressure status")
  selected <- tests[tests$Term %in% names(treatments),]
  write.csv(tests,file.path(out_dir,"alpha_model_comparison_all_tests.csv"),row.names=FALSE)
  write.csv(selected,file.path(out_dir,"alpha_model_comparison_treatment_tests.csv"),row.names=FALSE)
  write.csv(coefs,file.path(out_dir,"alpha_treatment_contrast_estimates.csv"),row.names=FALSE)

  # One row per index x treatment x model, carrying df, F, partial R2 and P.
  table <- data.frame()
  lines <- c("**Table S4. Effects of incubation treatments on alpha diversity with a Station random intercept.**",
             "", "| Diversity index | Treatment factor | Source adjustment | NumDF | DenDF | F | Partial R\u00B2 | Marginal R\u00B2 | Conditional R\u00B2 | P |",
             "|---|---|---|---:|---:|---:|---:|---:|---:|---:|")
  scientific <- function(p) {
    if (!is.finite(p)) return("NA")
    parts <- strsplit(sprintf("%.2e",p),"e",fixed=TRUE)[[1]]
    paste0(parts[1]," \u00D7 10^",as.integer(parts[2]))
  }
  spec_labels <- c(Neither="Treatment-only")
  for (response in c("Shannon","Chao1")) for (term in names(treatments)) for (spec in names(specifications)) {
    row <- selected[selected$Response==response & selected$Term==term &
                      selected$Specification==spec, ]
    stopifnot(nrow(row)==1L, is.finite(row$`Pr(>F)`))
    table <- rbind(table, data.frame(Response=response, Treatment=treatments[[term]],
                                     Specification=spec, NumDF=row$NumDF,
                                     DenDF=row$DenDF, F_value=row$`F value`,
                                     Partial_R2=row$Partial_R2,
                                     Marginal_R2=row$Marginal_R2,
                                     Conditional_R2=row$Conditional_R2,
                                     P=row$`Pr(>F)`))
    lines <- c(lines, paste0("| ", response, " | ", treatments[[term]], " | ",
                             spec_labels[[spec]], " | ", row$NumDF, " | ",
                             sprintf("%.1f", row$DenDF), " | ",
                             sprintf("%.2f", row$`F value`), " | ",
                             sprintf("%.3f", row$Partial_R2), " | ",
                             sprintf("%.3f", row$Marginal_R2), " | ",
                             sprintf("%.3f", row$Conditional_R2), " | ",
                             scientific(row$`Pr(>F)`), " |"))
  }
  write.csv(table,file.path(out_dir,"Table_S4_alpha_comparison.csv"),row.names=FALSE)
  lines <- c(lines,"",
    paste("All models include oil treatment, nutrient amendment and pressure status as fixed",
          "effects and Station as a random intercept; the current treatment-only specification is used.",
          "Type III F tests use Satterthwaite denominator degrees of freedom."),
    paste("Partial R\u00B2 = SS_term / (SS_term + SS_resid) for that term; marginal and",
          "conditional R\u00B2 are Nakagawa R\u00B2 for the whole model (performance::r2).",
          "The same 143 bottles rarefied to 6,000 reads are used. Oil P values are omnibus",
          "tests; contrast estimates (light or heavy oil versus control) are given in",
          "alpha_treatment_contrast_estimates.csv."))
  writeLines(lines,file.path(out_dir,"Table_S4_alpha_comparison.md"),useBytes=TRUE)
}
