# Native R entry point. Expression is genes x libraries; x=1 stimulus, r=1 intact.
estimate_response <- function(expression, samples, assay=c("counts","log_array"),
                              block=NULL, covariates=character(), output=NULL) {
  assay <- match.arg(assay)
  Y <- as.matrix(expression)
  d <- as.data.frame(samples)
  if (is.null(rownames(Y)) || is.null(colnames(Y)) || is.null(rownames(d)) ||
      anyDuplicated(rownames(Y)) || anyDuplicated(colnames(Y)) || anyDuplicated(rownames(d)) ||
      !setequal(colnames(Y),rownames(d))) stop("Missing, duplicate or unmatched library/gene keys")
  d <- d[colnames(Y),,drop=FALSE]
  if (!is.numeric(Y) || any(!is.finite(Y)) || !all(c("x",covariates,block) %in% names(d)) ||
      anyNA(d[,unique(c("x",block,covariates)),drop=FALSE])) stop("Invalid measurements or metadata")
  if (!is.numeric(d$x) || !setequal(unique(d$x),0:1)) stop("Need numeric x=0,1")
  if (!is.null(block)) d$block <- factor(as.character(d[[block]]))
  has_r <- "r" %in% names(d)
  if (has_r && (!is.numeric(d$r) || anyNA(d$r) || !all(d$r %in% 0:1))) stop("Invalid r")
  factorial <- has_r && length(unique(d$r))==2L
  if (factorial && any(table(d$x,d$r)==0)) stop("NOT_ESTIMABLE: missing factorial cell")
  single_axis <- if(has_r && !factorial && all(d$r==0)) "Q0" else "Q1"
  if (length(intersect(covariates,c("x","r","block",block))) || any(make.names(covariates)!=covariates))
    stop("Use distinct named nuisance columns")
  nested <- factorial && !is.null(block) && all(tapply(d$r,d$block,function(z) length(unique(z))==1))
  x_term <- "x"
  if (!factorial && assay=="counts") {
    d$stimulus <- factor(d$x,levels=0:1,labels=c("control","stimulated"))
    x_term <- "stimulus"
  }
  terms <- c(if (!is.null(block)) "block",covariates,x_term,if (factorial && !nested) "r",if (factorial) "x:r")
  formula <- reformulate(terms,intercept=!nested)
  X <- model.matrix(formula,d)
  if (qr(X)$rank!=ncol(X)) stop("Design has aliases; equivalent contrast parameterization required")
  if (nrow(X)<=ncol(X)) stop("Insufficient residual degrees of freedom")
  T <- matrix(0,ncol(X),if (factorial) 3L else 1L,
              dimnames=list(colnames(X),if(factorial)c("Q0","Q1","QR") else single_axis))
  T[if(x_term=="stimulus") "stimulusstimulated" else "x",single_axis] <- 1
  if (factorial) {T["x","Q0"] <- 1; T["x:r",c("Q1","QR")] <- 1}
  keep <- rep(TRUE,nrow(Y))
  if (assay=="counts") {
    if (any(Y<0) || any(Y!=floor(Y)) || any(colSums(Y)==0)) stop("Need integer counts and positive libraries")
    groups <- if (factorial) interaction(d$x,d$r) else factor(d$x)
    cp <- sweep(Y,2,colSums(Y),"/")*1e6
    keep <- Reduce("|",lapply(levels(groups),function(g) rowSums(cp[,groups==g,drop=FALSE]>1)>=2)) &
            Reduce("&",lapply(levels(groups),function(g) rowSums(Y[,groups==g,drop=FALSE])>0))
    if (!any(keep)) stop("No genes pass the count filter")
    obj <- DESeq2::DESeqDataSetFromMatrix(Y[keep,,drop=FALSE],d,formula)
    fit <- DESeq2::DESeq(obj,quiet=TRUE,parallel=FALSE)
    co <- stats::coef(fit)
    if (!identical(unname(model.matrix(DESeq2::design(fit),as.data.frame(SummarizedExperiment::colData(fit)))),unname(X))) stop("Coefficient design mismatch")
    ok <- S4Vectors::mcols(fit)$betaConv
    extract <- function(v) DESeq2::results(fit,contrast=as.numeric(v),independentFiltering=FALSE,cooksCutoff=FALSE)
    z <- lapply(seq_len(ncol(T)),function(j) extract(T[,j]))
    se <- do.call(cbind,lapply(z,function(a)a$lfcSE))
    pv <- do.call(cbind,lapply(z,function(a)a$pvalue))
    df <- rep(Inf,nrow(co))
    covariance <- function(j,k) if(j==k) se[,j]^2 else (extract(T[,j]+T[,k])$lfcSE^2-se[,j]^2-se[,k]^2)/2
  } else {
    fit <- limma::eBayes(limma::lmFit(Y,X))
    co <- fit$coefficients
    V <- t(T)%*%fit$cov.coefficients%*%T
    se <- sqrt(outer(fit$s2.post,diag(V)))
    df <- fit$df.total
    pv <- 2*pt(-abs((co%*%T)/se),df)
    ok <- rep(TRUE,nrow(co))
    covariance <- function(j,k) V[j,k]*fit$s2.post
  }
  Q <- co%*%T
  ok <- !is.na(ok)&ok&apply(is.finite(Q)&is.finite(se),1,all)
  ans <- data.frame(gene_id=rownames(co),Q0=NA_real_,Q1=NA_real_,QR=NA_real_,
                    fit_state=ifelse(ok,"CONVERGED","FAILED"),df=df)
  for (j in seq_len(ncol(T))) {
    nm <- colnames(T)[j]; h <- qt(.975,df)*se[,j]
    ans[[nm]] <- Q[,j]
    for (k in j:ncol(T)) ans[[paste("cov",nm,colnames(T)[k],sep="_")]] <- covariance(j,k)
    ans[paste(nm,c("SE","lower","upper","p","FDR"),sep="_")] <-
      list(se[,j],Q[,j]-h,Q[,j]+h,pv[,j],p.adjust(replace(pv[,j],!ok,NA),"BH"))
  }
  if (factorial && any(abs(ans$Q1-ans$Q0-ans$QR)>1e-10,na.rm=TRUE)) stop("Contrast identity failed")
  result <- list(response=ans,base_coefficients=co,contrast=T,design=X,
                 gene_filter=setNames(keep,rownames(Y)),assay=assay,formula=deparse(formula))
  if (!is.null(output)) {
    dir.create(output,recursive=TRUE,showWarnings=FALSE)
    write.table(ans,file.path(output,"response.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
    saveRDS(result,file.path(output,"fit.rds"))
  }
  result
}




