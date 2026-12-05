# Nine-node Spearman/Fisher and partial-rank correlations; extract SparCC from 238-ASV results.
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
a <- dirname(normalizePath(script_file)); out <- file.path(a,"focal_network")
source(file.path(a,"lib","read_microcosm_input.R"))
input <- read_microcosm_input(file.path(a,"input"))
n <- read.csv(file.path(out,"nodes.csv"), check.names=FALSE)
x <- input$counts
md <- input$metadata
stopifnot(nrow(n)==9, ncol(x)==143, identical(colnames(x),rownames(md)), all(n$ASV %in% rownames(x)))
rel <- sweep(x,2,colSums(x),"/")
md$Nutrient <- factor(ifelse(md$Nutrition=="None","unamended","amended"))
md$Pressure <- factor(ifelse(md$OverPressure=="withoutPressure","ambient","pressurized"))
station_map <- c(`6752`="PS115-04", `6769`="PS115-05", `6841`="PS115-09",
                 `6849`="PS115-09", `6893`="PS115-17", `6918`="PS115-19",
                 `6944`="PS115-26", `7008`="PS115-47", `7036`="PS115-48",
                 `7043`="PS115-50", `7088`="PS115-51", `7136`="PS115-C11")
md$Station <- factor(unname(station_map[as.character(md$Original_Sample_id_alternative)]))
stopifnot(!anyNA(md$Station), nlevels(md$Station)==11L)
X <- model.matrix(~ Nutrient + Pressure + Station,md)
stopifnot(qr(X)$rank==ncol(X))
ranked <- apply(t(rel[n$ASV,,drop=FALSE]),2,rank,ties.method="average")
res <- qr.resid(qr(X),ranked); df <- nrow(X)-qr(X)$rank-1
rows <- list(); k <- 0L
for(i in 1:8) for(j in (i+1):9) {
 u <- rel[n$ASV[i],]; v <- rel[n$ASV[j],]
 sp <- suppressWarnings(cor.test(u,v,method="spearman",exact=FALSE))
 ft <- fisher.test(table(factor(u>0,levels=c(FALSE,TRUE)),factor(v>0,levels=c(FALSE,TRUE))))
 rho <- cor(res[,i],res[,j]); tt <- rho*sqrt(df/(1-rho^2))
 k <- k+1L
 rows[[k]] <- data.frame(ASV1=n$ASV[i],ASV2=n$ASV[j],Genus1=n$Genus[i],Genus2=n$Genus[j],
   spearman_rho=unname(sp$estimate),spearman_p=sp$p.value,fisher_OR=unname(ft$estimate),fisher_p=ft$p.value,
   rho=rho,p_partial=2*pt(-abs(tt),df))
}
z <- do.call(rbind,rows)
z$spearman_q36 <- p.adjust(z$spearman_p,"BH")
z$fisher_q36 <- p.adjust(z$fisher_p,"BH")
z$partial_q36 <- p.adjust(z$p_partial,"BH")
key <- function(u,v) ifelse(u<v,paste(u,v,sep="|"),paste(v,u,sep="|"))
z$key <- key(z$ASV1,z$ASV2)
s <- read.csv(file.path(out,"sparcc238_all_pairs.csv"))
stopifnot(nrow(s)==choose(238,2), !anyDuplicated(key(s$ASV1,s$ASV2)))
# Keep all 28,203 pairs in the BH denominator, including missing empirical P values.
s$q_all_28203 <- p.adjust(s$p,method="BH",n=nrow(s))
m <- match(z$key,key(s$ASV1,s$ASV2));stopifnot(!anyNA(m))
z$r <- s$r[m];z$p_sparcc <- s$p[m];z$q_all_28203 <- s$q_all_28203[m]
# Saved-result comparison is optional, so a clean rebuild needs no previous output.
if ("--check-saved" %in% commandArgs(trailingOnly=TRUE)) {
previous <- read.csv(file.path(out,"pairs_36.csv"),fileEncoding="UTF-8-BOM")
previous <- previous[match(z$key,key(previous$ASV1,previous$ASV2)),]

for(column in c("spearman_rho","spearman_q36","fisher_OR","fisher_q36","rho","partial_q36","r","q_all_28203")) {
 cat(column, ":", as.character(all.equal(z[[column]],previous[[column]],tolerance=1e-7,check.attributes=FALSE)), "\n")
 if (!isTRUE(all.equal(z[[column]],previous[[column]],tolerance=1e-7,check.attributes=FALSE))) stop(paste("Saved results differ:",column))
}
}
write.csv(z,file.path(out,"pairs_36.csv"),row.names=FALSE)
cat("Computed and wrote 36 pairs; full SparCC BH denominator:",nrow(s),"\n")
