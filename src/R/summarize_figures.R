library(data.table)
setDTthreads(4)
root <- "data/1000g_output/figures"
cache <- file.path(root,"cache")
d <- readRDS(file.path(cache,"annotated.rds"))
bins <- c("1","2","3","4","5","6","7-10","11+")
regions <- c("CDS","5' UTR","3' UTR","NC exon","Promoter","Intron","Intergenic")
d[, bin:=cut(m,c(0:6,10,Inf),labels=bins)]
d[, region:=factor(regions[region],levels=regions[c(5,2,1,3,4,6,7)])]
stopifnot(!anyNA(d$bin),!anyNA(d$region))
tables <- list()
put <- function(id,x) {
  dir <- file.path(root,paste0("Figure_",substr(id,1,1)))
  dir.create(dir,showWarnings=FALSE)
  fwrite(x,file.path(dir,paste0(id,".tsv")),sep="\t")
  tables[[id]] <<- x
}
summ <- function(x) list(n=length(x),lo=quantile(x,.25),mid=median(x),hi=quantile(x,.75))
put("1A",d[,.(n=.N),by=bin])
put("1B",d[,.(n=.N),by=region])
put("1E",d[tract>0,summ(tract),by=bin])
put("2A",d[,c(summ(het),list(mean_het=mean(het))),by=.(region,bin)])
put("2B",d[,.(n=.N,n_invariant=sum(het==0),invariant=mean(het==0)),by=.(region,bin)])
put("2C",d[het>0,summ(het),by=.(region,bin)])
put("2D",d[m==3 & region %in% c("CDS","Intron"),summ(het),
           by=.(region,cn=cut(ref,c(-Inf,4,6,8,10,Inf),labels=c("<=4","(4,6]","(6,8]","(8,10]",">10")))])
stopifnot(sum(tables[["2A"]]$n)==nrow(d),
          tables[["2B"]][tables[["2C"]],on=.(region,bin),all(n-n_invariant==i.n)],
          sum(tables[["2C"]]$n)==sum(tables[["2B"]][,n-n_invariant]),
          sum(tables[["2D"]]$n)==tables[["2A"]][bin=="3" & region %in% c("CDS","Intron"),sum(n)])
put("3A",d[,.(n=.N),by=.(bin,status)])
put("3B",d[,summ(up),by=.(region,bin)])
put("3B_modal",d[status==1 & region %in% c("CDS","Intron"),summ(up),by=.(region,bin)])
put("3C",d[gain>0,.(n=.N,median_gain_copies=median(gain)),by=.(x=round(up,2),y=round(log10(gain*m),1))])
put("3D",d[,.(n=.N),by=.(x=round(down,2),y=round(up,2))])
paired <- d[paired>=.9*called & is.finite(interrupt)]
paired[,type:=ifelse(m<=6,"STR","VNTR")]
put("3E",paired[,.(n=.N),by=.(type,x=round(interrupt,2),y=round(het,2))])
put("3E_pairs",paired[,summ(paired),by=type])
put("3E_strata",paired[,summ(het),by=.(type,m,length_bin=floor(log2(pmax(1,tract))),interruption_bin=round(interrupt,1))])
put("5A",d[region=="Intron",.(n=.N,het=mean(het),entropy=mean(entropy),expanded=mean(up)),by=.(bin,enhancer)])
matched <- d[region=="Intron",.(n=.N,het=mean(het),entropy=mean(entropy),expanded=mean(up)),
             by=.(bin,m,length_band=floor(log2(pmax(tract,1))),depth_band=floor(n/25),enhancer)]
contrasts <- merge(matched[enhancer==TRUE],matched[enhancer==FALSE],
                   by=c("bin","m","length_band","depth_band"))
put("5A_matched",contrasts[,.(loci=sum(n.x),het=weighted.mean(het.x-het.y,n.x),
       entropy=weighted.mean(entropy.x-entropy.y,n.x),expanded=weighted.mean(expanded.x-expanded.y,n.x)),by=bin])
g <- fread(file.path(cache,"constraint.tsv"),select=c("gene","gene_id","canonical","lof.oe_ci.upper","lof.pLI"))
setnames(g,c("gene","id","canonical","loeuf","pli"))
g <- unique(g[canonical==TRUE & is.finite(loeuf)],by="gene")
g[, dec:=ceiling(10*frank(loeuf)/.N)]
g[, pli_bin:=cut(pli,c(-Inf,.1,.9,Inf),right=FALSE)]
cd <- g[d[region=="CDS" & !is.na(gene)],on="gene",nomatch=NULL]
print(cd[,.(genes=uniqueN(gene),loci=.N)])
stopifnot(nrow(cd)>0)
set.seed(476)
constraint <- function(x) {
  groups <- split(x$het,x$gene)
  boot <- replicate(300,mean(unlist(groups[sample.int(length(groups),replace=TRUE)])))
  list(genes=length(groups),loci=nrow(x),het=median(x$het),entropy=median(x$entropy),
       mean_het=mean(x$het),lo=quantile(boot,.025),hi=quantile(boot,.975))
}
put("5B",cd[,constraint(.SD),by=dec])
put("5B_pli",cd[!is.na(pli_bin),constraint(.SD),by=pli_bin])
inv <- cd[,.(n=.N,n_invariant=sum(het==0),invariant=mean(het==0)),by=dec][order(dec)]
stopifnot(inv[tables[["5B"]],on="dec",all(n==i.loci)],sum(inv$n)==nrow(cd),
          sum(inv$n_invariant)==sum(cd$het==0))
put("5C",inv)
pathways <- fread(file.path(cache,"reactome.tsv"),header=FALSE,quote="",select=c(1,2,4,6))
setnames(pathways,c("id","pathway","label","species"))
cd[,score:=het-median(het),by=.(m,floor(log2(pmax(tract,1))),floor(n/50))]
genes <- cd[,.(score=median(score)),by=.(id,gene)]
genes[,low:=score<quantile(score,.10)]
links <- unique(pathways[species=="Homo sapiens"][genes,on="id",nomatch=NULL],by=c("pathway","gene"))
enrich <- links[,.(size=.N,hits=sum(low),members=paste(sort(gene[low]),collapse=",")),by=.(pathway,label)][size>=10]
enrich[,expected:=size*mean(genes$low)]
enrich[,p:=phyper(hits-1,sum(genes$low),sum(!genes$low),size,lower.tail=FALSE)]
enrich[,fdr:=p.adjust(p,"BH")]
put("5D",enrich[order(p)])
print(genes[,.(total=.N,low=sum(low))])
print(head(enrich[order(p),.(label,hits,expected,fdr)]))
h <- d[het>0 & is.finite(p) & dip>=429]
h[, bucket:=pmin(19L,floor(p*20))]
put("6A",h[,.(n=.N),by=.(region,bucket)])
put("6B",h[,.(n=.N),by=.(bin,bucket)])
saveRDS(tables,file.path(cache,"panels.rds"))
