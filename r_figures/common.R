library(ggplot2)
library(patchwork)
library(ragg)
argv <- commandArgs(trailingOnly=FALSE)
entry <- sub("^--file=", "", argv[grepl("^--file=", argv)][1])
ROOT <- normalizePath(file.path(dirname(entry), "..", ".."), mustWork=TRUE)
DATA <- file.path(ROOT, "data", "figures")
OUT <- Sys.getenv("ORDER_FIGURE_OUTPUT", file.path(ROOT, "outputs"))
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
blue <- '#3977AD'; orange <- '#D58B45'; purple <- '#8970AD'; teal <- '#469C91'; grey <- '#92989E'; ink <- '#30343B'
load <- function(n) read.csv(file.path(DATA,paste0(n,'.csv')), check.names=FALSE)
export <- function(p,name,h) {
  f <- file.path(OUT,name); wi <- 145/25.4; hi <- h/25.4
  grDevices::cairo_pdf(paste0(f,'.pdf'),width=wi,height=hi,family='Arial'); print(p); dev.off()
  svglite::svglite(paste0(f,'.svg'),width=wi,height=hi); print(p); dev.off()
  ggsave(paste0(f,'.png'),p,width=wi,height=hi,device=ragg::agg_png,dpi=600,bg='white')
}
theme_set(theme_classic(base_size=8,base_family='Helvetica')+theme(
 text=element_text(colour=ink),plot.background=element_rect(fill='white',colour=NA),
 axis.line=element_line(linewidth=.3),axis.ticks=element_line(linewidth=.3),
 axis.text=element_text(size=7.5,colour=ink),axis.title=element_text(size=8),
 plot.title=element_text(size=10.5,face='bold',margin=margin(b=7)),plot.tag=element_text(size=13,face='bold'),
 legend.position='bottom',legend.title=element_blank(),legend.text=element_text(size=7.5),
 legend.key.width=grid::unit(11,'pt'),legend.key.height=grid::unit(10,'pt'),
 plot.margin=margin(8,9,7,7),strip.background=element_blank(),strip.text=element_text(size=8,face='bold')))
