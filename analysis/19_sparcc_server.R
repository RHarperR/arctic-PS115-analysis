# Execute on a Linux server, from a directory containing sparcc238_input.csv.
# Prepare the input with analysis/18_prepare_sparcc.R. Copy lib/sparcc_functions.R here.
source("sparcc_functions.R")
x <- as.matrix(read.csv("sparcc238_input.csv",row.names=1,check.names=FALSE))
stopifnot(nrow(x)==143,ncol(x)==238)
set.seed(20261108)
bt <- sparccboot(x,R=999,ncpus=32,sparcc.params=list(iter=20,inner_iter=10,th=0.1))
saveRDS(bt,"sparcc238_server_boot999.rds")
p <- pval.sparccboot(bt,sided="both");saveRDS(p,"sparcc238_server_pvalues.rds")
a <- colnames(x);ij <- which(upper.tri(matrix(0,length(a),length(a))),arr.ind=TRUE)
d <- data.frame(ASV1=a[ij[,1]],ASV2=a[ij[,2]],r=p$cors,p=p$pvals)
d$q_all_28203 <- p.adjust(d$p,"BH",n=nrow(d))
write.csv(d,"sparcc238_all_pairs.csv",row.names=FALSE)
