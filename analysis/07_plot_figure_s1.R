# Figure S1 revision: weighted UniFrac only; depth points shaped by Station.
suppressPackageStartupMessages({library(ggplot2); library(gridExtra)})
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
out_dir <- file.path(dirname(normalizePath(script_file)), "sediment_diversity",
                     "rarefaction_6000_main")
surface <- read.csv(file.path(out_dir,"PCoA_surface_weighted_scores.csv"))
depth <- read.csv(file.path(out_dir,"PCoA_depth_weighted_scores.csv"))
surface_axis <- read.csv(file.path(out_dir,"surface_weighted_UniFrac_axis_variance.csv"))$Explained_percent
depth_axis <- read.csv(file.path(out_dir,"depth_weighted_UniFrac_axis_variance.csv"))$Explained_percent
stopifnot(nrow(surface)==24L,nrow(depth)==14L,length(unique(depth$Station))==5L)
theme_s1 <- theme_bw(base_size=25)+theme(
  panel.grid.minor=element_blank(),
  plot.title=element_text(face="bold",size=30),
  axis.title=element_text(size=27),
  axis.text=element_text(size=23),
  legend.title=element_text(size=26),
  legend.text=element_text(size=23),
  legend.key.size=grid::unit(0.85,"cm"),
  plot.margin=margin(12,18,12,12),
  legend.position="right")
p_habitat <- ggplot(surface,aes(PCoA1,PCoA2,color=Ecosystem))+
  geom_point(size=4.5,alpha=.9)+theme_s1+
  labs(title="a  Habitat",x=sprintf("PCoA1 (%.1f%%)",surface_axis[1]),
       y=sprintf("PCoA2 (%.1f%%)",surface_axis[2]),color="Habitat")
p_region <- ggplot(surface,aes(PCoA1,PCoA2,color=Region))+
  geom_point(size=4.5,alpha=.9)+theme_s1+
  labs(title="b  Region",x=sprintf("PCoA1 (%.1f%%)",surface_axis[1]),
       y=sprintf("PCoA2 (%.1f%%)",surface_axis[2]),color="Region")
depth$Depth <- factor(depth$Depth,levels=c("surface","core"),
                      labels=c("Surface","Subsurface"))
depth$Station <- factor(depth$Station,levels=sort(unique(depth$Station)))
shapes <- setNames(c(16,17,15,18,8),levels(depth$Station))
p_depth <- ggplot(depth,aes(PCoA1,PCoA2,color=Depth,shape=Station))+
  geom_point(size=5.5,alpha=.95,stroke=1.25)+
  scale_color_manual(values=c(Surface="#0072B2",Subsurface="#D55E00"))+
  scale_shape_manual(values=shapes)+theme_s1+
  labs(title="c  Sediment depth",x=sprintf("PCoA1 (%.1f%%)",depth_axis[1]),
       y=sprintf("PCoA2 (%.1f%%)",depth_axis[2]),color="Depth",shape="Station")
fig_dir <- file.path(dirname(normalizePath(script_file)), "..", "figures")
dir.create(fig_dir,showWarnings=FALSE)
combined <- arrangeGrob(p_habitat,p_region,p_depth,ncol=3)
ggsave(file.path(fig_dir,"fig_s1.png"),combined,width=30,height=8.5,dpi=300)
ggsave(file.path(fig_dir,"fig_s1.pdf"),combined,width=30,height=8.5)
quit(save="no",status=0L)
