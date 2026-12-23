library(data.table)
library(ggplot2)
library(patchwork)
library(scales)
root <- "data/1000g_output/figures"
tbs <- readRDS(file.path(root,"cache","panels.rds"))
ink <- "#163249"
tableau <- c(blue="#4E79A7",orange="#F28E2B",red="#E15759",teal="#76B7B2",
             green="#59A14F",yellow="#EDC948",purple="#B07AA1",pink="#FF9DA7",
             brown="#9C755F",grey="#BAB0AC")
blue <- tableau[["blue"]]
teal <- tableau[["teal"]]
orange <- tableau[["orange"]]
motif_cols <- setNames(tableau[c(1,2,5,3,7,4,6,9)],levels(tbs[["1A"]]$bin))
region_cols <- setNames(tableau[c(7,5,2,4,3,1,10)],levels(tbs[["1B"]]$region))
theme_set(theme_minimal(base_size=12)+theme(
  text=element_text(colour=ink),axis.text=element_text(colour=ink),
  panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
  plot.title=element_text(face="bold",size=13),plot.title.position="plot",
  strip.text=element_text(face="bold",colour=ink),legend.position="bottom",
  plot.margin=margin(10,14,10,14)))
savefig <- function(id,p,title,subtitle,height=7) {
  fig <- p + plot_annotation(title=paste0("Figure ",id,"   /   ",title),subtitle=subtitle,
    theme=theme(plot.title=element_text(size=18,face="bold",colour=ink),
                plot.subtitle=element_text(size=11,colour="#496679"),plot.margin=margin(14,16,10,16)))
  path <- file.path(root,paste0("Figure_",id),paste0("Figure_",id))
  ggsave(paste0(path,".png"),fig,width=13,height=height,device=ragg::agg_png,dpi=240,bg="white")
  ggsave(paste0(path,".pdf"),fig,width=13,height=height,device=cairo_pdf,bg="white")
  ggsave(file.path(root,"cache",paste0(id,".png")),fig,width=13,height=height,device=ragg::agg_png,dpi=60,bg="white")
}
motif <- "Motif size (bp)"
counts <- function(id,x,title,palette) {
  tab <- copy(tbs[[id]])
  tab[,label:=paste0(comma(n,accuracy=1),"  (",percent(n/sum(n),accuracy=.1),")")]
  ggplot(tab,aes(n,.data[[x]],fill=.data[[x]]))+geom_col(width=.65)+
    geom_text(aes(label=label),hjust=-.07,size=3.25,colour=ink)+
    scale_fill_manual(values=palette,guide="none")+
    scale_y_discrete(limits=rev(names(palette)))+
    scale_x_continuous(labels=label_number(scale_cut=cut_short_scale()),expand=expansion(mult=c(0,.48)))+
    theme(panel.grid.major.y=element_blank(),panel.grid.major.x=element_line(colour="#EBEBEB"))+
    labs(title=title,x="Loci",y=NULL)
}
a <- counts("1A","bin","A   Repeat motif size (bp)",motif_cols)
b <- counts("1B","region","B   Genomic region",region_cols)
e <- ggplot(tbs[["1E"]],aes(bin,mid,ymin=lo,ymax=hi,colour=bin))+
  geom_pointrange(linewidth=1.2)+scale_colour_manual(values=motif_cols,guide="none")+
  scale_y_continuous(limits=c(0,120),breaks=seq(0,120,20))+
  labs(title="E   Reference tract length",x=motif,y="Median and IQR (bp)")
savefig(1,(a|b)/e,"Tandem repeats across the autosomes",
        paste("476 samples   /  ",comma(sum(tbs[["1A"]]$n)),"loci   /   At least 90% sample call rate and 857 measured alleles"))
heat <- function(id,k,title,fmt,transform="identity") {
  x <- copy(tbs[[id]])
  x[,value:=get(k)]
  x[,label:=fmt(value)]
  if(id=="2B") x[value>0 & value<.001,label:="<0.1%"]
  if(id=="3B") x[value>0 & value<.0005,label:="<0.1%"]
  upper <- if(id %in% c("2A","2C")) max(tbs[["2A"]]$mean_het,tbs[["2C"]]$mid) else if(id=="2B") 1 else max(x$value)
  ggplot(x,aes(bin,region,fill=value))+geom_tile(colour="white",linewidth=1)+
    geom_text(aes(label=label,colour=value>upper*if(transform=="sqrt") .28 else .55),size=3.1)+
    scale_y_discrete(limits=rev(levels(x$region)))+
    scale_colour_manual(values=c("FALSE"=ink,"TRUE"="white"),guide="none")+
    scale_fill_gradient(low="#F7F9FB",high=if(id=="2B") tableau[["brown"]] else blue,limits=c(0,upper),transform=transform,guide="none")+
    labs(title=title,x=motif,y=NULL)
}
a <- heat("2A","mean_het","A   Mean heterozygosity across all loci",label_number(accuracy=.001),"sqrt")
b <- heat("2B","invariant","B   Invariant loci",label_percent(accuracy=.1))
poly <- heat("2C","mid","C   Median heterozygosity at polymorphic loci",label_number(accuracy=.001),"sqrt")
dplot <- ggplot(tbs[["2D"]],aes(cn,mid,ymin=lo,ymax=hi,colour=region))+
  geom_pointrange(position=position_dodge(.38),linewidth=.85)+
  scale_colour_manual(values=region_cols[c("CDS","Intron")],name=NULL)+
  labs(title="D   Trinucleotide repeats by reference copy number",x="Reference copies (upper boundary included)",y="Median heterozygosity and IQR")
savefig(2,(a|b)/(poly|dplot),"Copy-number diversity",
        sprintf("%s autosomal loci. Panel C includes only the %s loci with multiple observed copy numbers. Panel D includes invariant loci.",
                comma(sum(tbs[["2A"]]$n)),comma(sum(tbs[["2C"]]$n))),9)
a <- ggplot(tbs[["3A"]],aes(bin,n,fill=factor(status)))+geom_col(position="fill",width=.76)+
  scale_fill_manual(values=unname(tableau[c(1,4,2,3)]),
                    labels=c("Sole mode","Tied","Less frequent","Absent"),name=NULL)+
  scale_y_continuous(labels=percent)+labs(title="A   Frequency rank of GRCh38",x=motif,y="Loci")
b <- heat("3B","hi","B   Expanded-allele frequency at the 75th percentile",label_percent(accuracy=.1),"sqrt")
density <- function(id,title,x,y) {
  ggplot(tbs[[id]],aes(x,y,fill=n))+geom_tile()+
    scale_fill_gradientn(transform="log10",colours=c("#EAF2F8",teal,blue,ink),name="Loci",
                         labels=label_number(scale_cut=cut_short_scale()))+
  labs(title=title,x=x,y=y)
}
cplot <- density("3C",paste0("C   Gain among expanded alleles    (",comma(sum(tbs[["3C"]]$n))," loci)"),"Expanded allele fraction","Median gain (bp)")+
  scale_y_continuous(breaks=0:4,labels=10^(0:4))
direction <- density("3D","D   Direction relative to GRCh38","Contracted allele fraction","Expanded allele fraction")+
  geom_abline(slope=1,intercept=0,linetype=2,colour=ink)
pair_counts <- tbs[["3E_pairs"]]
pair_labels <- setNames(paste0(pair_counts$type,"   /   ",comma(pair_counts$n)," loci"),pair_counts$type)
e <- density("3E","E   Interruptions and diversity","Interrupted allele fraction","CN heterozygosity")+
  facet_wrap(~type,nrow=1,labeller=as_labeller(pair_labels))
savefig(3,(a|b)/(cplot|direction)/e,"Allele lengths relative to GRCh38",
        "Expansion means CN above reference. Panel E requires paired CN and LPS for at least 90% of called alleles.",11)
original_theme <- theme_set(theme_minimal(base_size=12)+theme(
  text=element_text(colour=ink),axis.text=element_text(colour=ink),
  panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
  plot.title.position="plot",plot.title=element_text(face="bold",size=14),
  plot.subtitle=element_text(size=10.5,colour="#405970",margin=margin(b=12)),
  plot.margin=margin(12,16,12,16)))
deciles <- function() scale_x_continuous(breaks=1:10,
  labels=c("1\nStrongest",2:9,"10\nWeakest"),expand=expansion(add=.8))
a <- ggplot(tbs[["5A_matched"]],aes(bin,100*het))+
  geom_col(aes(fill=het<0),width=.65)+
  scale_fill_manual(values=c("TRUE"=blue,"FALSE"=orange),guide="none")+
  geom_hline(yintercept=0,colour=ink)+
  geom_text(aes(label=sprintf("%+.2f",100*het),vjust=ifelse(het<0,1.45,-.5)),size=3.5)+
  scale_y_continuous(expand=expansion(mult=.12))+
  labs(title="A   Intronic repeats inside versus outside enhancers",
       subtitle="Negative values mean lower diversity inside enhancers.\nControls match motif size, tract length band and allele count band.",
       x="Motif size (bp)",y="Mean heterozygosity\ndifference (percentage points)")
b <- ggplot(tbs[["5B"]],aes(dec,mean_het))+
  geom_pointrange(aes(ymin=lo,ymax=hi),colour=blue,linewidth=.8)+
  geom_text(aes(y=hi,label=percent(mean_het,accuracy=.01)),vjust=-.7,size=3.2)+
  deciles()+scale_y_continuous(labels=label_percent(accuracy=.1),expand=expansion(mult=c(.06,.16)))+
  labs(title="B   Coding repeat diversity by gene constraint",
       subtitle="Dots show mean heterozygosity across coding repeats.\nIntervals show 95% confidence limits from resampling genes.",
       x="Gene constraint (LOEUF decile)",y="Mean heterozygosity")
cplot <- ggplot(tbs[["5C"]],aes(dec,invariant))+
  geom_col(fill=blue,width=.7)+
  geom_text(aes(label=percent(invariant,accuracy=.1)),vjust=-.6,size=3.2)+
  deciles()+scale_y_continuous(labels=label_percent(accuracy=1),limits=c(0,1),expand=expansion(mult=c(0,.02)))+
  labs(title="C   Invariant coding repeats by gene constraint",
       subtitle="Invariant loci have one observed copy number across the cohort.\nEach bar uses the same coding loci as panel B.",
       x="Gene constraint (LOEUF decile)",y="Share of invariant loci")
path <- head(tbs[["5D"]],6)
path[,term:=factor(label,levels=rev(label))]
dp <- ggplot(path,aes(hits/expected,term))+
  geom_segment(aes(x=1,xend=hits/expected,yend=term),colour="#9BC8C6")+
  geom_point(aes(size=hits,colour=fdr<.05))+scale_colour_manual(values=c(teal,orange),guide="none")+
  geom_text(aes(label=hits),nudge_x=.33,size=3.4,colour=ink)+
  scale_x_continuous(expand=expansion(mult=c(.05,.14)))+
  scale_size(range=c(3,6),guide="none")+
  labs(title="D   Reactome pathways",subtitle="Six smallest nominal P values. Labels count genes.\nOrange indicates FDR < 0.05.",
       x="Observed / expected genes",y=NULL)
fig <- (a|b)/(cplot|dp)+plot_annotation(title="Figure 5   /   Regulatory context and gene constraint",
  theme=theme(plot.title=element_text(size=19,face="bold",colour=ink)))
out <- file.path(root,"Figure_5","Figure_5")
ggsave(paste0(out,".png"),fig,width=15,height=9,dpi=220,device=ragg::agg_png,bg="white")
ggsave(paste0(out,".pdf"),fig,width=15,height=9,device=cairo_pdf,bg="white")
ggsave(file.path(root,"cache","5.png"),fig,width=15,height=9,dpi=76,device=ragg::agg_png,bg="white")

theme_set(original_theme)
hwe <- function(id,group,title) {
  x <- copy(tbs[[id]])
  x[,fraction:=n/sum(n),by=c(group)]
  captions <- x[,.(total=sum(n)),by=c(group)]
  labels <- setNames(paste0(captions[[group]],"   (n = ",comma(captions$total,accuracy=1),")"),captions[[group]])
  ggplot(x,aes((bucket+.5)/20,fraction,fill=.data[[group]]))+geom_col(width=.047)+
    scale_fill_manual(values=if(group=="bin") motif_cols else region_cols,guide="none")+
    facet_wrap(vars(.data[[group]]),ncol=2,labeller=as_labeller(labels))+
    scale_y_continuous(labels=percent,limits=c(0,.5),expand=expansion(mult=c(0,.03)))+
    labs(title=title,x="Raw HWE P value",y="Share of tested loci")
}
savefig(6,hwe("6A","region","A   Genomic region")|hwe("6B","bin","B   Motif size (bp)"),
        "Hardy-Weinberg equilibrium in the pooled cohort",
        "Polymorphic autosomal loci with at least 429 complete diploid calls. Each histogram sums to 100%.",9)

stopifnot(sum(tbs[["1A"]]$n)==sum(tbs[["1B"]]$n),
          sum(tbs[["1A"]]$n)==sum(tbs[["3A"]]$n),
          sum(tbs[["6A"]]$n)==sum(tbs[["6B"]]$n))
writeLines(c('<!doctype html><meta charset="utf-8"><title>476-sample TR figures</title>',
  '<style>body{max-width:1140px;margin:3% auto;font:16px/1.5 Arial;color:#163249;padding:0 2%}img{width:100%}a{color:#00736e}section{padding:20px 0;border-top:1px solid #bfcdd2}</style>',
  '<h1>Population tandem repeats | 476 samples</h1>',
  '<p>Exploratory autosomal analysis. Panels 1C and 1D require callable territory and population data. Figure 4 and Table 6C require additional genotypes or population summaries. HWE results here pool the cohort.</p>',
  vapply(c(1,2,3,5,6),function(i) {
    base <- sprintf("Figure_%s/Figure_%s",i,i)
    sprintf('<section><a href="%s.png"><img alt="Figure %d" src="%s.png"></a><a href="%s.pdf">Open PDF</a> &nbsp; <a href="Figure_%d/">Panel tables</a></section>',base,i,base,base,i)
  },character(1))),file.path(root,"index.html"))
