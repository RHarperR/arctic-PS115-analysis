script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE),value=TRUE))
a <- dirname(normalizePath(script_file))
source(file.path(a,"lib","read_microcosm_input.R"))
input <- read_microcosm_input(file.path(a,"input"))
n <- read.csv(file.path(a,"oil_response","dream","any_oil_positive_union_BH0.05.csv"))
x <- input$counts
# Preserve the saved abundance-ranking order used by the archived SparCC run.
r <- read.csv(file.path(a,"oil_response","dream","union_BH0.05_ranked_by_oil_abundance.csv"))
stopifnot(nrow(n)==238,setequal(n$ASV,r$ASV))
write.csv(t(x[r$ASV,,drop=FALSE]),file.path(a,"focal_network","sparcc238_input.csv"),row.names=TRUE)
