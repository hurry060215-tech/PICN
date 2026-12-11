# Rscript --vanilla analysis/cohort_figures/restore_R.R <new library directory>
# Bootstrap renv 1.1.8 in your normal tool library first.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Supply the dedicated R library directory to restore")
script <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
here <- dirname(normalizePath(script))
lib <- args[1]
dir.create(lib,recursive=TRUE,showWarnings=FALSE)
lib <- normalizePath(lib)
if (!requireNamespace("renv",quietly=TRUE)) stop("Install renv before restoring this lockfile")
project <- tempfile("picn-renv-")
dir.create(project)
locked <- read.delim(file.path(here,"r_packages.tsv"),colClasses="character")
# Reuse already installed exact-version binary builds where available. All project
# dependencies are placed in the dedicated library before the figure processes run.
for (i in seq_len(nrow(locked))) {
  pkg <- locked$package[i]
  if(dir.exists(file.path(lib,pkg))) next
  src <- find.package(pkg,quiet=TRUE)
  if(length(src) && packageVersion(pkg,lib.loc=dirname(src))==package_version(locked$version[i])) {
    if(!file.copy(src,lib,recursive=TRUE)) stop("Could not hydrate ",pkg)
  }
}
renv::restore(project=project,library=lib,lockfile=file.path(here,"renv.lock"),prompt=FALSE)
for(i in seq_len(nrow(locked)))
  stopifnot(packageVersion(locked$package[i],lib.loc=lib)==package_version(locked$version[i]))
cat("Set R_LIBS_USER to",lib,"before launching the replay.\n")

