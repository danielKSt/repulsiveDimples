suppressPackageStartupMessages({
  library(spatstat)
  library(ggplot2)
  library(repulsiveDimples)
  library(dplyr)
})

source(file = "simulation_studies/VarGamma/Trust_region/Helper_scripts/results_analysis_helpers.R")

thinningType <- 1
studyFolder <- paste0("simulation_studies/VarGamma/Trust_region/Thinning_type", thinningType, "/")

type <- c("quad", "sample_error")

#type <- "sample_error"
type <- "quad"
studyNr <- 1

# Fetch start values for the parameters: ----
load(file = paste0(studyFolder, "Data/study", studyNr, ".RDa"))

nu <- par_varGamma$nu
lambda <- -log(1 - pi*rho_hat*par_varGamma$rRange^2)/(pi*par_varGamma$rRange^2)
startFitted <- vargamma.estK(X = K_hat_unions, rmin = 2*par_varGamma$rRange, rmax = max(K_hat_unions$r)*0.8, nu = nu)$clustpar
startVGamma <- c(log(c(startFitted[["kappa"]], startFitted[["scale"]], lambda/startFitted[["kappa"]])), nu)
names(startVGamma) <- c("kappa", "scale", "mu", "nu")

rm(startFitted, lambda, K_hat_unions, nTrue, sidelength, nUnions)
# The sample error fits each start from their own sample, so no single starting value applies.
if(type == "sample_error"){
  startVGamma <- NULL
}

# Look at the results: ----
load(file = paste0(studyFolder, "Results/study", studyNr, "_", type, ".RDa"))

paramsFinal <- combine_params_final(res)
#summary(paramsFinal)

# Boxplots grouped by nSims: one panel per parameter, one box per (stage, nSims).
plot_params_final(paramsFinal, par_varGamma, type = type,
                  thinningType = thinningType, studyNr = studyNr, startParams = startVGamma,
                  title = "Parameter estimates by prefit stage and ensemble size")

# The same on the log scale the optimizer works on, where equal relative spread reads as
# equal visual spread -- easier to compare how fast each parameter tightens.
plot_params_final(paramsFinal, par_varGamma, type = type,
                  thinningType = thinningType, studyNr = studyNr,
                  startParams = startVGamma, log_scale = TRUE, title = "As above, log scale")

# One parameter at full size.
plot_params_final(paramsFinal, par_varGamma, type = type,
                  thinningType = thinningType, studyNr = studyNr,
                  startParams = startVGamma, parameters = "mu")

# How the spread falls with nSims at the end of the fit: ----
finalOnly <- paramsFinal[paramsFinal$prefitNumber == "final", ]
sapply(c("kappa", "omega", "mu"), function(pn)
  tapply(finalOnly[[pn]], finalOnly$nSims, sd))
