# Source this file; estimate_response is native R. The numerical core is shared with Python.
.picn_dir <- normalizePath(dirname(sys.frame(1)$ofile), mustWork=TRUE)
source(file.path(.picn_dir,"response.R"),local=TRUE)
.picn_module <- function() reticulate::import("picn_core",convert=FALSE)
prepare_response_dictionary <- function(profiles) .picn_module()$prepare_response_dictionary(profiles)
match_response_context <- function(profile,target,axis="Q1") .picn_module()$match_response_context(profile,target,axis=axis)
build_communication_design <- function(...) .picn_module()$build_communication_design(...)
fit_multi_lr_model <- function(...) .picn_module()$fit_multi_lr_model(...)
assess_identifiability <- function(design) .picn_module()$assess_identifiability(design)
propagate_uncertainty <- function(...) .picn_module()$propagate_uncertainty(...)
generate_attribution_report <- function(fit,path) .picn_module()$generate_attribution_report(fit,path)


virtual_intervention <- function(...) .picn_module()$virtual_intervention(...)
predict_baseline <- function(...) .picn_module()$predict_baseline(...)
fit_network <- function(...) .picn_module()$fit_network(...)
read_response_dictionary <- function(...) .picn_module()$read_response_dictionary(...)
export_intervention <- function(...) .picn_module()$export_intervention(...)
plot_intervention <- function(...) .picn_module()$plot_intervention(...)
