library(data.table)
setDTthreads(4)
cache <- "data/1000g_output/figures/cache"
d <- readRDS(file.path(cache,"core.rds"))
g <- fread(text=readLines(gzfile(file.path(cache,"gencode49.gz"))),sep="\t",header=FALSE,
           select=c(2:8,10,11,13))
setnames(g,c("tx","chr","strand","a","b","s","e","starts","ends","gene"))
g <- g[chr %in% unique(d$chr)]
# One transcript per gene and chromosome, favouring CDS span then transcript span.
g[, `:=`(span=e-s,width=b-a)]
setorder(g,chr,gene,-span,-width,tx)
g <- unique(g,by=c("chr","gene"))
split_pos <- function(x) lapply(strsplit(x,",",fixed=TRUE),as.integer)
left <- split_pos(g$starts)
right <- split_pos(g$ends)
ex <- g[rep(seq_len(nrow(g)),lengths(left)),.(chr,gene,strand,s,e)]
ex[, `:=`(a=unlist(left),b=unlist(right))]
tracks <- list(
  ex[s<e,.(chr,gene,a=pmax(a,s),b=pmin(b,e),priority=1L)],
  ex[s<e,.(chr,gene,a,b=pmin(b,s),priority=ifelse(strand=="+",2L,3L))],
  ex[s<e,.(chr,gene,a=pmax(a,e),b,priority=ifelse(strand=="+",3L,2L))],
  ex[s==e,.(chr,gene,a,b,priority=4L)],
  g[,.(chr,gene,a=ifelse(strand=="+",a-1000,b),b=ifelse(strand=="+",a,b+1000),priority=5L)],
  g[,.(chr,gene,a,b,priority=6L)])
z <- rbindlist(tracks)[a<b]
z[,b:=b-1L]
setkey(z,chr,a,b)
enh <- fread(file.path(cache,"ccre.bed"),header=FALSE)[grepl("^[dp]ELS",V6),
           .(chr=V1,a=V2,b=V3-1L)]
stopifnot(nrow(enh)>0)
setkey(enh,chr,a,b)
d[, `:=`(region=7L,gene=NA_character_,enhancer=FALSE)]
for (chrom in unique(d$chr)) {
  ix <- which(d$chr==chrom)
  q <- d[ix,.(chr,a=start,b=end-1L)]
  hits <- foverlaps(q,z,which=TRUE,nomatch=NULL)
  hits[, `:=`(rank=z$priority[yid],symbol=z$gene[yid])]
  setorder(hits,xid,rank)
  best <- unique(hits,by="xid")
  gene_hits <- unique(hits[rank!=5,.(xid,symbol)])
  amb <- gene_hits$xid[duplicated(gene_hits$xid)]
  best[xid %in% amb,symbol:=NA_character_]
  d[ix[best$xid],`:=`(region=best$rank,gene=best$symbol)]
  d[ix[foverlaps(q,enh,which=TRUE,nomatch=NULL)$xid],enhancer:=TRUE]
}
print(d[, .N,by=region])
saveRDS(d,file.path(cache,"annotated.rds"),compress=FALSE)
