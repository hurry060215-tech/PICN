# Called by the driver so the exact R, fonts, library paths and non-base versions are logged.
args<-commandArgs(trailingOnly=TRUE)
lock<-read.delim(args[1],colClasses="character")
if(as.character(getRversion())!="4.5.2") warning("Verification reference: R 4.5.2")
for(i in seq_len(nrow(lock))) {
  pkg<-lock$package[i];path<-find.package(pkg)
  actual<-as.character(packageVersion(pkg,lib.loc=dirname(path)))
  if(package_version(actual)!=package_version(lock$version[i])) stop(pkg," requires ",lock$version[i],"; found ",actual)
  cat(pkg,actual,path,"\n")
}
cat("R:",R.version.string,"\n","Library paths:",paste(.libPaths(),collapse=" | "),"\n")
cat("Arial:",systemfonts::match_fonts("Arial")$path,"\n")
stopifnot(capabilities("cairo"))

