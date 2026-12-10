args <- commandArgs(TRUE)
source(args[1])
Y <- read.delim(args[2],row.names=1,check.names=FALSE,quote="",na.strings="")
d <- read.delim(args[3],row.names=1,check.names=FALSE,quote="",na.strings="")
block <- if(args[5]=="-") NULL else args[5]
covariates <- if(length(args)>6) args[7:length(args)] else character()
invisible(estimate_response(Y,d,args[4],block,covariates,args[6]))

