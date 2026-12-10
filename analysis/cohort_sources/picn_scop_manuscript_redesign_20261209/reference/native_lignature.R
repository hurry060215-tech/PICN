# Run from this script's directory. Official package functions and published LignatureData.
args <- commandArgs(trailingOnly=FALSE)
p <- dirname(normalizePath(sub("--file=", "", args[grepl("^--file=", args)])))
setwd(p)
source("vendor/Lignature-main/R/getSigScore.R")
source("vendor/Lignature-main/R/getLScore.R")
source("vendor/Lignature-main/R/groupSigs.R")
library(stringr)
meta_env <- new.env()
print(load("vendor/data_sigmeta.RData", envir=meta_env))
meta <- meta_env[[ls(meta_env)[1]]]
resource <- new.env()
print(load("vendor/data_siglist.RData", envir=resource))
sigs <- resource[[ls(resource)[1]]]
rm(resource)
lr_env <- new.env()
load("vendor/lr_network_hg.RData", envir=lr_env)
lr <- lr_env[[ls(lr_env)[1]]]
print(table(meta$Organism))
# Only human reference conditions identifiable by their published meta.
human <- grepl("human|homo sapiens",meta$Organism,ignore.case=TRUE)
meta <- meta[human, ,drop=FALSE]
sigs <- sigs[intersect(meta$sig_id,names(sigs))]
stopifnot(length(sigs)>20)
groups <- groupSigs(sigs,meta)
y <- read.delim(gzfile("native_inference_only.tsv.gz"),row.names=1,check.names=FALSE)
original <- sigs[head(names(sigs),8)]
# The native Pearson comparison explicitly intersects genes. Remove only rows
# unavailable in every query before sending the references to worker processes.
sigs <- lapply(sigs,function(s) {
  list(lfc=s$lfc[intersect(names(s$lfc),rownames(y))],
       padj=s$padj[intersect(names(s$padj),rownames(y))])
})
check <- list(lfc=setNames(y[[1]],rownames(y)),padj=numeric(0))
stopifnot(isTRUE(all.equal(getSigScore(original,check),getSigScore(sigs[names(original)],check))))
rm(original); gc()
run_one <- function(col) {
  v <- setNames(y[[col]],rownames(y))
  # A single donor has no DE p-values. With padjcut=1 the native API supports
  # an empty test-side p-value vector; no entries are thresholded.
  arg <- list(lfc=v,padj=numeric(0))
  sc <- getSigScore(sigs,arg)
  ranks <- getLScore(groups$siggroups,lr,sc)
  z <- ranks$mean
  names(z) <- rownames(ranks); z <- z[is.finite(z) & ranks$sig_max != "none"]
  target <- strsplit(col,"_",fixed=TRUE)[[1]][1]
  unit <- strsplit(col,"_",fixed=TRUE)[[1]][2]
  stopifnot(target %in% names(z))
  r <- rank(-z, ties.method="average")
  details <- data.frame(unit=unit,target=target,candidate=names(z),activity=z,rank=r)
  status <- data.frame(dataset="GSE146374",unit=unit,target=target,method="Lignature",candidates=length(z),rank=unname(r[target]),top1=as.integer(r[target]==1),n_infer=length(v))
  list(details=details,status=status)
}
pool <- parallel::makeCluster(3)
parallel::clusterExport(pool,c("sigs","groups","lr","y","getSigScore","getLScore","mymetric","run_one"))
res <- tryCatch(parallel::parLapply(pool,colnames(y),run_one),finally=parallel::stopCluster(pool))
write.table(do.call(rbind,lapply(res,"[[","status")),"native_lignature_units.tsv",sep="\t",row.names=FALSE,quote=FALSE)
write.table(do.call(rbind,lapply(res,"[[","details")),"native_lignature_ranking.tsv",sep="\t",row.names=FALSE,quote=FALSE)

