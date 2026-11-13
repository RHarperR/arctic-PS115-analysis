# Rebuild Fig. 2a-d in the original 2x2 layout from 6,000-read counts.
suppressPackageStartupMessages({library(phyloseq);library(ggplot2);library(gridExtra)})
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
analysis_dir <- dirname(normalizePath(script_file))
project_dir <- normalizePath(file.path(analysis_dir,".."))
source_dir <- file.path(analysis_dir,"sediment_diversity","rarefaction_6000_main")
out_dir <- file.path(analysis_dir,"sediment_composition")
dir.create(out_dir,showWarnings=FALSE)
ps <- readRDS(file.path(source_dir,"original_sediment_rarefied.rds"))
surface <- read.csv(file.path(source_dir,"surface_station_representatives.csv"),stringsAsFactors=FALSE)
depth <- read.csv(file.path(source_dir,"depth_profile_samples.csv"),stringsAsFactors=FALSE)
stopifnot(nrow(surface)==24L,nrow(depth)==14L,
          all(c(surface$Sample_id,depth$Sample_id)%in%sample_names(ps)))
surface$Ecosystem <- factor(surface$Ecosystem,levels=c("coast","shelf","deep sea"),
                            labels=c("Coast","Shelf","Deep sea"))
surface <- surface[order(surface$Ecosystem,surface$Station),]
depth <- depth[order(depth$Station,depth$Depth_start_cm),]
counts <- as(otu_table(ps),"matrix")
if (!taxa_are_rows(ps)) counts <- t(counts)
tax <- as(tax_table(ps),"matrix")
stopifnot(identical(rownames(counts),rownames(tax)),
          all(colSums(counts[,unique(c(surface$Sample_id,depth$Sample_id)),drop=FALSE])==6000L))
blast_file <- file.path(analysis_dir,"input","hydrocarbon_reference_matches.tsv")
blast_ids <- unique(read.delim(blast_file,header=FALSE,sep="\t",quote="",
                               stringsAsFactors=FALSE)[[1]])
degrader_ids <- intersect(rownames(counts),blast_ids)
stopifnot(length(degrader_ids)>0L)
export_full_family <- function(md,label) {
  raw <- counts[degrader_ids,md$Sample_id,drop=FALSE]
  families_all <- as.character(tax[degrader_ids,"Family"])
  families_all[is.na(families_all)|families_all==""] <- "Unassigned"
  by_family <- rowsum(raw,group=families_all,reorder=FALSE)/60
  full <- as.data.frame(as.table(by_family),stringsAsFactors=FALSE)
  names(full) <- c("Family","Sample_id","Relative_abundance_pct")
  full <- merge(full,md[,c("Sample_id","Station","Ecosystem","Sediment_depth")],
                by="Sample_id",sort=FALSE)
  write.csv(full,file.path(out_dir,paste0(label,"_all_candidate_families.csv")),row.names=FALSE)
  invisible(full)
}
export_full_family(surface,"surface_24_rarefied")
export_full_family(depth,"depth_14_rarefied")

phyla <- c("Proteobacteria","Thaumarchaeota","Chloroflexi","Bacteroidetes",
           "Planctomycetes","Atribacteria","Acidobacteria","Actinobacteria",
           "Cyanobacteria","Patescibacteria")
families <- c("Burkholderiaceae","Rhodobacteraceae","Flavobacteriaceae",
              "Sphingomonadaceae","Rhodanobacteraceae","Microbacteriaceae",
              "Intrasporangiaceae","Rhizobiaceae","Desulfobacteraceae",
              "Desulfobulbaceae","Halieaceae")
palette <- c("#A6CEE3","#B15928","#33A02C","#B2DF8A","#1F78B4",
             "#FB9A99","#FDBF6F","#E31A1C","#6A3D9A","#765AA7","#CAB2D6")

make_data <- function(md,rank,selected,display_taxa) {
  raw <- counts[selected,md$Sample_id,drop=FALSE]
  labels <- as.character(tax[selected,rank])
  labels[is.na(labels)|labels==""] <- "Unassigned"
  by_taxon <- rowsum(raw,group=labels,reorder=FALSE)/60
  classification <- ifelse(rownames(by_taxon)%in%display_taxa,
                           rownames(by_taxon),"Other")
  shown <- rowsum(by_taxon,group=classification,reorder=FALSE)
  if (!"Other"%in%rownames(shown)) shown<-rbind(shown,Other=rep(0,ncol(shown)))
  dat <- as.data.frame(as.table(shown),stringsAsFactors=FALSE)
  names(dat)<-c("Taxon","Sample_id","Relative_abundance_pct")
  dat$Taxon<-factor(dat$Taxon,levels=c(display_taxa,"Other"))
  dat$Sample_id<-factor(dat$Sample_id,levels=md$Sample_id)
  dat<-merge(dat,md[,c("Sample_id","Station","Sediment_depth","Ecosystem")],
             by="Sample_id",sort=FALSE)
  dat$Sample_id<-factor(dat$Sample_id,levels=md$Sample_id)
  dat
}
surface_phylum <- make_data(surface,"Phylum",rownames(counts),phyla)
depth_phylum <- make_data(depth,"Phylum",rownames(counts),phyla)
surface_family <- make_data(surface,"Family",degrader_ids,families)
depth_family <- make_data(depth,"Family",degrader_ids,families)
write.csv(surface_phylum,file.path(out_dir,"Fig2a_rarefied_submission_data.csv"),row.names=FALSE)
write.csv(depth_phylum,file.path(out_dir,"Fig2b_rarefied_submission_data.csv"),row.names=FALSE)
write.csv(surface_family,file.path(out_dir,"Fig2c_rarefied_submission_data.csv"),row.names=FALSE)
write.csv(depth_family,file.path(out_dir,"Fig2d_rarefied_submission_data.csv"),row.names=FALSE)

theme_fig <- theme_bw(base_size=16)+theme(
  panel.grid=element_blank(),plot.title=element_text(face="bold",size=20),
  strip.text=element_text(face="bold",size=15),
  axis.title=element_text(size=16),axis.text.y=element_text(size=14),
  axis.text.x=element_text(size=12,angle=70,hjust=1),
  legend.title=element_text(size=15),legend.text=element_text(size=13),
  legend.key.size=grid::unit(.46,"cm"),
  plot.margin=margin(5,5,5,5))
make_plot <- function(dat,md,group,title,rank,ylim=NULL) {
  dat$Panel <- factor(dat[[group]],levels=unique(md[[group]]))
  if (group=="Ecosystem") {
    dat$Panel <- factor(paste0("\n",as.character(dat$Panel),"\n"),
                        levels=paste0("\n",unique(as.character(md[[group]])),"\n"))
  }
  if (group=="Station") {
    station_md <- md[!duplicated(md$Station),]
    strip_regions <- ifelse(station_md$Abbrevation=="Fram Strait", "Fram\nStrait",station_md$Abbrevation)
    region_labels <- setNames(paste0(station_md$Station,"\n(",strip_regions,")"),station_md$Station)
    dat$Panel <- factor(region_labels[as.character(dat$Panel)],
                        levels=unname(region_labels[unique(as.character(md$Station))]))
  }
  lab <- if (group=="Ecosystem") setNames(paste0(md$Station," (",md$Abbrevation,")"),md$Sample_id) else
    setNames(paste0(md$Sediment_depth," cm"),md$Sample_id)
  shown <- if (rank=="Phylum") phyla else families
  colors <- c(setNames(palette[seq_along(shown)],shown),Other="#D3D3D3")
  p <- ggplot(dat,aes(Sample_id,Relative_abundance_pct,fill=Taxon))+
    geom_col(width=.93)+facet_grid(~Panel,scales="free_x",space="free_x")+
    scale_x_discrete(labels=lab)+scale_fill_manual(values=colors,drop=FALSE)+
    labs(title=title,x=NULL,y="Relative abundance (%)",fill=rank)+theme_fig
  if (!is.null(ylim)) p<-p+coord_cartesian(ylim=ylim)
  p
}
a<-make_plot(surface_phylum,surface,"Ecosystem","a","Phylum",c(0,100))
b<-make_plot(depth_phylum,depth,"Station","b","Phylum",c(0,100))
c<-make_plot(surface_family,surface,"Ecosystem","c","Family")
d<-make_plot(depth_family,depth,"Station","d","Family")
plots<-list(a=a,b=b,c=c,d=d)
# Match the actual plotting regions, not just the outer image rectangles.
# Each column has the same facets; share its axis, panel and legend widths.
grobs <- lapply(plots,ggplotGrob)
for (pair in list(c("a","c"),c("b","d"))) {
  stopifnot(length(grobs[[pair[1]]]$widths)==length(grobs[[pair[2]]]$widths))
  shared_widths <- grid::unit.pmax(grobs[[pair[1]]]$widths,grobs[[pair[2]]]$widths)
  for (nm in pair) grobs[[nm]]$widths <- shared_widths
}
# Share title, facet-strip, panel and x-axis heights across all four plots.
# Reserve enough space for the longest regional label and facet heading.
stopifnot(length(unique(vapply(grobs,function(g)length(g$heights),integer(1))))==1L)
shared_heights <- do.call(grid::unit.pmax,lapply(grobs,function(g)g$heights))
for (nm in names(grobs)) grobs[[nm]]$heights <- shared_heights
fig_dir <- file.path(project_dir,"figures")
dir.create(fig_dir,showWarnings=FALSE)
combined<-arrangeGrob(grobs=grobs,ncol=2)
ggsave(file.path(fig_dir,"fig2.png"),combined,
       width=22,height=13,dpi=300)
ggsave(file.path(fig_dir,"fig2.pdf"),combined,
       width=22,height=13)
ggsave(file.path(fig_dir,"fig2.tif"),combined,
       width=22,height=13,dpi=300,compression="lzw")
writeLines(c(
  "Figure 2. Indigenous sediment community composition after rarefaction to 6,000 reads per sample.",
  "Panels a/c: 24 uppermost samples, labelled with station and region. Panels b/d: 14 samples from five depth-profile stations, with station and region in facet headers.",
  "Panels a/b show phylum-level composition; c/d show reference-matched putative hydrocarbon-degrader ASVs aggregated by family, as a percentage of each full sample library.",
  "Regional abbreviations: EG Ridge, East Greenland Ridge; NG shelf, Northeast Greenland Shelf; HE Land, Hans Egede Land; HT Land, Herluf Trolle Land; JVJ Land, Johannes V. Jensen Land; KC Land, Kronprins Christian Land. Fram Strait, Wandel Sea and Lincoln Sea are shown in full."
),file.path(out_dir,"Fig2_caption_region_labels.txt"))
