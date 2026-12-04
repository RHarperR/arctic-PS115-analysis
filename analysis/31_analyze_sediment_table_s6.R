# Reanalyse the saved 6,000-read sediment datasets for Table S6.
# Run from the project root: Rscript analysis/31_analyze_sediment_table_s6.R
suppressPackageStartupMessages({library(phyloseq); library(vegan); library(permute); library(lmerTest)})
base <- file.path('analysis','sediment_diversity','rarefaction_6000_main')
out <- file.path('analysis','sediment_diversity','table_s6')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
surface <- read.csv(file.path(base,'surface_station_representatives.csv'))
depth <- read.csv(file.path(base,'depth_profile_samples.csv'))
scores <- read.csv(file.path(base,'PCoA_surface_weighted_scores.csv'))
dscores <- read.csv(file.path(base,'PCoA_depth_weighted_scores.csv'))
for (axis in paste0('PCoA',1:3)) {
  surface[[axis]] <- scores[[axis]][match(surface$Sample_id,scores$Sample_id)]
  depth[[axis]] <- dscores[[axis]][match(depth$Sample_id,dscores$Sample_id)]
}
stopifnot(nrow(surface)==24, nrow(depth)==14, !anyNA(surface$PCoA1), !anyNA(depth$PCoA1))
surface$Ecosystem <- factor(surface$Ecosystem); surface$Region <- factor(surface$Region)
depth$Station <- factor(depth$Station); depth$Depth <- factor(depth$Depth, levels=c('surface','core'))
rows <- list()
add <- function(comparison,response,model,term,df,F,R2,p,nperm=NA) {
  rows[[length(rows)+1L]] <<- data.frame(comparison,response,model,term,df,F,R2,p,nperm)
}
for (y in c('Shannon','Chao1',paste0('PCoA',1:3))) {
  for (term in c('Ecosystem','Region')) {
    mode <- 'combined'
    rhs <- 'Ecosystem + Region'
    fit <- lm(as.formula(paste(y,'~',rhs)),surface)
    reduced <- update(fit, as.formula(paste('. ~ . -',term)))
    a <- anova(reduced,fit); ss <- a$RSS[1]-a$RSS[2]
    add('Spatial',y,mode,term,a$Df[2],a$F[2],ss/(ss+deviance(fit)),a$`Pr(>F)`[2])
  }
  mixed <- lmer(as.formula(paste(y,'~ Depth + (1 | Station)')), depth, REML=TRUE)
  aa <- anova(mixed,type=3); f <- aa['Depth','F value']; den <- aa['Depth','DenDF']
  add('Depth',y,if(isSingular(mixed)) 'station_random_singular' else 'station_random','Depth',1,f,f/(f+den),aa['Depth','Pr(>F)'])
}
ps <- readRDS(file.path(base,'original_sediment_rarefied.rds'))
distance_for <- function(md) {
  obj <- prune_samples(md$Sample_id,ps); obj <- prune_taxa(taxa_sums(obj)>0,obj)
  dist <- UniFrac(obj,weighted=TRUE,normalized=TRUE,parallel=FALSE)
  as.dist(as.matrix(dist)[md$Sample_id,md$Sample_id])
}
spdist <- distance_for(surface); dpdist <- distance_for(depth)
set.seed(999)
a <- adonis2(spdist ~ Ecosystem + Region,data=surface,by='margin',permutations=9999)
total <- a['Total','SumOfSqs']
for (term in c('Ecosystem','Region')) add('Spatial','Overall community','combined',term,a[term,'Df'],a[term,'F'],a[term,'SumOfSqs']/total,a[term,'Pr(>F)'],9999)
ctrl <- how(nperm=9999, blocks=depth$Station)
a <- adonis2(dpdist ~ Station + Depth,data=depth,by='margin',permutations=ctrl)
add('Depth','Overall community','station_fixed','Depth',a['Depth','Df'],a['Depth','F'],a['Depth','SumOfSqs']/a['Total','SumOfSqs'],a['Depth','Pr(>F)'],NA_integer_)
results <- do.call(rbind,rows)
results$q_BH <- NA_real_
for (y in unique(results$response)) {
  idx <- which(results$comparison=='Spatial' & results$model=='combined' & results$response==y)
  if(length(idx)) results$q_BH[idx] <- p.adjust(results$p[idx],method='BH')
}
write.csv(results,file.path(out,'table_s6_results.csv'),row.names=FALSE,na='')
capture.output(sessionInfo(),file=file.path(out,'session_info.txt'))
write.csv(as.data.frame(with(surface,table(Ecosystem,Region))),file.path(out,'habitat_region_counts.csv'),row.names=FALSE)
print(results)
