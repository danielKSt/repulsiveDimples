# Trust region fits for the Variance gamma studies with the shape nu estimated as well, the
# free-nu twin of quad_run.R: 200 fits per study and thinning type at each of nSims = 500,
# 1000, 5000 and 10000, with the quadratic trust step and pre-fitting, for the settings of
# study1 (nu = 1/2) and study4 (nu = 5/2) and all three thinning types. Everything but the
# free nu and its starting value is as in quad_run.R, the seeds included, so fit i at each
# ensemble size starts from the same seed as its fixed-nu counterpart. Needs the data from
# data_generation.R.
#
# With nu free the optimizer steps on log(nu + 1/2) and log omega, omega the cluster size,
# in place of nu and log scale, and keeps nu at most nu.max, 50 by default. See
# to_optimizer_scale and min_contrast_trust_region_varGamma. That needs repulsiveDimples
# from commit 02ea9e1 on, installed, since the study helpers attach the installed package.
#
# Starting values. (kappa, scale) come from the unthinned Variance gamma K-function fitted
# to the union estimate, and mu from the intensity, as in quad_run.R, but with nu fixed at
# nuStart below rather than at its true value. Profiling that fit over nu is no use as a
# start: on studies 1 and 4, all three thinning types, the minimum sat near the Thomas end,
# at nu = 30, and the contrast at the true nu was only 3-33% above it. nuStart is instead
# the midpoint of the two true values on the optimizer's scale: log(nu + 1/2) is 0 for
# study1 and log(3) for study4, and log(sqrt(3)) at nuStart, so both fits start 0.55 from
# the truth, one on each side.
#
# Run from the project root. The results are saved in
# simulation_studies/VarGamma/Trust_region/Thinning_type<N>/Results as
# study<N>_quad_free_nu.RDa, next to the fixed-nu study<N>_quad.RDa, and record
# parFreeIndex = 1:4, so their fitted parameters have nu as a fourth column.
#
# For a fast end-to-end check, add --dry-run. It reads the data the data_generation.R dry
# run saved in the temporary folder, so run that first:
#   Rscript simulation_studies/VarGamma/Trust_region/data_generation.R --dry-run
#   Rscript simulation_studies/VarGamma/Trust_region/quad_run_free_nu.R --dry-run

source("simulation_studies/VarGamma/Trust_region/Helper_scripts/study_helpers.R")

if(!"nu.max" %in% names(formals(min_contrast_trust_region_varGamma))){
  stop("The repulsiveDimples attached here predates the free-nu optimizer scale and nu.max ",
       "(commit 02ea9e1). Reinstall it before running this script, but not while other R ",
       "sessions are using it: replacing an installed package can break their lazy loading.")
}

dry_run <- "--dry-run" %in% commandArgs(trailingOnly = TRUE)

# Smallest effective sample size, as a fraction of nSims, a proposed iterate may have, as
# in quad_run.R.
eta_trust <- 0.6

studyNrs <- c(1, 4)
thinningTypes <- 1:3
parFreeIndex <- 1:4
variant <- "quad_free_nu"
nuStart <- sqrt(3) - 1/2

# Iterations allowed inside each pre-fitting block, by study, as in quad_run.R.
maxIterPrefit <- c("1" = 10, "4" = 10)

if(dry_run){
  # The parent of tempdir() is the per-user temporary folder, which outlives this R
  # session, so this dry run can find what the data_generation.R one saved.
  studyRoot <- file.path(dirname(tempdir()), "varGamma_trust_region_dry_run/")
  runSettings <- list(nRuns = 2, nCores = 2, nSimsLevels = c(50, 100), seedBases = c(10000, 20000))
} else {
  runSettings <- list(nRuns = 200, nCores = 32, nSimsLevels = c(500, 1000, 5000, 10000),
                      seedBases = c(10000, 20000, 30000, 40000))
}

run_quad_free_nu <- function(studyNr, thinningType){
  # Loaded into an environment of its own, so nothing from one data file can be picked up
  # by the next study's fit.
  dat <- new.env()
  load(file = paste0(study_folder(thinningType), "Data/study", studyNr, ".RDa"), envir = dat)
  start_params <- study_start_params(K_hat_unions = dat$K_hat_unions,
                                     par_varGamma = dat$par_varGamma, rho_hat = dat$rho_hat,
                                     nu = nuStart)
  print(paste0("Starting parameters: ", paste(names(start_params), "=",
                                              signif(c(exp(start_params[1:3]), start_params[4]), 4),
                                              collapse = ", "),
               " (true nu = ", dat$par_varGamma$nu, ")"))
  do.call(run_study, c(list(study = paste0("study", studyNr), variant = variant,
                            start_params = start_params, par_varGamma = dat$par_varGamma,
                            rho_hat = dat$rho_hat, K_hat = dat$K_hat,
                            thinningType = thinningType, eta_trust = eta_trust,
                            max.iter.prefit = maxIterPrefit[[as.character(studyNr)]],
                            parFreeIndex = parFreeIndex),
                       runSettings))
  # run_study has already saved every level, so there is no need to keep its fits in memory.
  invisible(NULL)
}

# Check that every data file is in place before starting, rather than finding a missing one
# a day into the run.
dataFiles <- outer(studyNrs, thinningTypes, function(studyNr, thinningType)
  paste0(study_folder(thinningType), "Data/study", studyNr, ".RDa"))
if(!all(file.exists(dataFiles))){
  stop("Missing data files: ", paste(dataFiles[!file.exists(dataFiles)], collapse = ", "))
}

for(studyNr in studyNrs){
  for(thinningType in thinningTypes){
    print(paste0("Fitting study setting ", studyNr, " with thinning type ", thinningType,
                 ", nu free"))
    run_quad_free_nu(studyNr = studyNr, thinningType = thinningType)
  }
}
