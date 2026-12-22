library(data.table)
setDTthreads(4)
root <- "data/1000g_output/figures"
cache <- file.path(root, "cache")
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
input <- "data/1000g_output/1000g-ONT-476S.merged_cn_lps_stats.tsv"
fields <- c("chrom","start","end","motif_length","ref_cn","cn_heterozygosity",
            "cn_entropy","cn_allele_histogram","cn_total_genotyped_alleles",
            "cn_expanded_allele_fraction","cn_contracted_allele_fraction",
            "vcf_total_samples","vcf_sample_call_rate","vcf_called_alleles",
            "cn_lps_paired_alleles","interrupted_allele_fraction","hwep","hwe_sample_count")
d <- fread(input, select=fields, na.strings=".", quote="", sep="\t")
setnames(d, fields, c("chr","start","end","m","ref","het","entropy","hist","n","up",
                      "down","samples","rate","called","paired","interrupt","p","dip"))
print(d[, .(rows=.N, samples=median(samples), call=median(rate,na.rm=TRUE)), by=chr])
stopifnot(all(na.omit(unique(d$samples))==476))
d[, auto := chr %in% paste0("chr",1:22)]
d[, eligible := auto & !is.na(rate) & rate>=.9 & n>=857 & !is.na(het) & ref>=0 & m>=1]
d[is.na(eligible), eligible:=FALSE]
fwrite(d[, .(input=.N, retained=sum(eligible)), by=chr],file.path(root,"cohort.tsv"),sep="\t")
d <- d[eligible==TRUE]
d[, tract := ref*m]
message("Parsing CN histograms for ",nrow(d)," loci")
# Parse each distinct histogram/reference combination once.
h <- unique(d[,.(hist,ref)])
parse_hist <- function(hist, ref) {
  z <- matrix(as.numeric(strsplit(hist,"x:|,")[[1]]),nrow=2)
  count <- z[2,]
  delta <- z[1,]-ref
  r <- sum(count[delta==0])
  status <- if (!r) 4 else if (r<max(count)) 3 else if (sum(count==r)>1) 2 else 1
  pos <- delta>0
  gain <- NA_real_
  if (any(pos)) {
    cs <- cumsum(count[pos])
    ranks <- floor((sum(count[pos])+1:2)/2)
    gain <- mean(delta[pos][findInterval(ranks-1,cs)+1])
  }
  c(status,gain,sum(count),sum(count[pos]))
}
v <- vapply(seq_len(nrow(h)),function(i) parse_hist(h$hist[i],h$ref[i]),numeric(4))
idx <- h[d,on=.(hist,ref),which=TRUE]
stopifnot(all(v[3,idx]==d$n), all(abs(v[4,idx]/d$n-d$up)<0.00000051))
d[, `:=`(status=v[1,idx],gain=v[2,idx],hist=NULL)]
saveRDS(d,file.path(cache,"core.rds"),compress=FALSE)
