args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
x <- readRDS(args[1])
stopifnot(!is.null(rownames(x)), !is.null(colnames(x)), !anyDuplicated(rownames(x)), !anyDuplicated(colnames(x)))
con <- gzfile(args[2], open="wt")
tryCatch({
  writeLines(paste(c("target_gene",colnames(x)), collapse="\t"),con)
  for (first in seq.int(1L,nrow(x),by=250L)) {
    idx <- first:min(first+249L,nrow(x))
    write.table(as.matrix(x[idx,,drop=FALSE]), con, sep="\t", quote=FALSE,
                row.names=TRUE, col.names=FALSE)
  }
}, finally=close(con))

