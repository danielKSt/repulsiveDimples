# Helpers for the Variance gamma trust region results, the twin of
# simulation_studies/Thomas/Trust_region/Helper_scripts/results_analysis_helpers.R with
# scale in place of omega, kept as a separate copy for the same reason as study_helpers.R.
# Two additions: every row carries the arm it came from, so fits with and without
# pre-fitting can share one plot, and the plot can colour by that arm instead of nSims.
#
# Only ggplot2 needs to be attached; everything else is base R.

# Parameters at the end of each prefit cycle and at the end of the main fit, for one fit.
#
# One row per stage: "1" .. "<n prefit cycles>" for the state after each cycle (taken at
# the end of the cycle's mu block, which runs last), then "final" for the main fit. A fit
# without pre-fitting has only the "final" row. Parameters come back on the natural scale,
# and nu, which the studies hold fixed, is left out.
#
# res   a single fit, as returned by min_contrast_trust_region_varGamma
# nSims the ensemble size that fit used, carried through as a column
# arm   a label for the kind of fit, carried through as a column
get_params_final <- function(res, nSims, arm = "prefit"){
  finalPars <- exp(res$params[nrow(res$params), 1:3])
  paramsRes <- data.frame(kappa = finalPars[1],
                          scale = finalPars[2],
                          mu    = finalPars[3],
                          prefitNumber = "final",
                          nSims = nSims,
                          arm = arm,
                          row.names = NULL)

  for(i in seq_along(res$prefitResults)){
    loopPars <- exp(res$prefitResults[[i]]$mu$params[1:3])
    paramsRes <- rbind(paramsRes,
                       data.frame(kappa = loopPars[1],
                                  scale = loopPars[2],
                                  mu    = loopPars[3],
                                  prefitNumber = as.character(i),
                                  nSims = nSims,
                                  arm = arm,
                                  row.names = NULL))
  }
  return(paramsRes)
}

# resList  one element per ensemble size, each list(res = <fits>, nSims = <size>), the shape
#          run_study saves
# arm      the label every row gets, see get_params_final
combine_params_final <- function(resList, arm = "prefit", quiet = FALSE){
  perLevel <- lapply(resList, function(level){
    failed <- vapply(level$res, inherits, logical(1), "try-error")
    if(!quiet && any(failed)){
      message(sprintf("nSims = %s: dropping %d of %d fits that returned an error",
                      level$nSims, sum(failed), length(failed)))
    }
    kept <- level$res[!failed]
    if(length(kept) == 0){
      return(NULL)
    }
    do.call(rbind, lapply(kept, get_params_final, nSims = level$nSims, arm = arm))
  })
  return(do.call(rbind, perLevel))
}

# Boxplots of the estimates, one panel per parameter and one box per (stage, fill group).
#
# paramsFinal   as returned by combine_params_final, or several of those rbind-ed together
# par_varGamma  the true parameters, as stored in the study's data file
# thinningType  the Matern thinning type the fits were made under, 1, 2 or 3
# studyNr       the study the fits belong to
# type          the kind of run the fits come from, shown in the title
# startParams   starting parameters ON THE LOG SCALE, (log kappa, log scale, log mu, nu) as
#               the run scripts use them; pass NULL to leave the starting-value line off
# parameters    which parameters to show, and in what order
# fill          what the boxes are coloured by: "nSims", as in the Thomas plots, or "arm"
# log_scale     TRUE plots the y axes on log10, the scale the optimizer works on
# title         the plot's title; the study and thinning type are added to it, and are the
#               whole title when it is NULL
#
# Fits stop pre-fitting after differing numbers of cycles, so the later stages hold fewer
# fits than the earlier ones. The x axis says how many each stage holds, since a box drawn
# from ten fits looks no different from one drawn from fifty.
plot_params_final <- function(paramsFinal, par_varGamma, thinningType, studyNr, type = "quad",
                              startParams = NULL, parameters = c("kappa", "scale", "mu"),
                              fill = c("nSims", "arm"), log_scale = FALSE, title = NULL){
  fill <- match.arg(fill)
  # "final" has to be forced last: left as a character column it sorts ahead of the digits.
  stageNumbers <- setdiff(unique(paramsFinal$prefitNumber), "final")
  stageLevels <- c(stageNumbers[order(as.numeric(stageNumbers))], "final")
  stage <- factor(paramsFinal$prefitNumber, levels = stageLevels)

  fillValues <- if(fill == "nSims"){
    factor(paramsFinal$nSims, levels = sort(unique(paramsFinal$nSims)))
  } else {
    factor(paramsFinal$arm, levels = unique(paramsFinal$arm))
  }

  # Fits per stage, the largest over the fill groups, which for the arm comparison is the
  # pre-fitting arm everywhere and both arms alike at "final".
  counts <- apply(table(stage, fillValues), 1, max)
  stageLabels <- paste0(ifelse(stageLevels == "final", "final", paste("cycle", stageLevels)),
                        "\nn = ", counts[stageLevels])

  long <- do.call(rbind, lapply(parameters, function(pn)
    data.frame(stage = stage,
               group = fillValues,
               parameter = factor(pn, levels = parameters),
               value = paramsFinal[[pn]],
               row.names = NULL)))

  # One row per panel, so the reference lines survive faceting.
  refLines <- data.frame(parameter = factor(parameters, levels = parameters),
                         truth = as.numeric(unlist(par_varGamma[parameters])))

  p <- ggplot2::ggplot(long, ggplot2::aes(x = stage, y = value, fill = group)) +
    ggplot2::geom_hline(data = refLines, ggplot2::aes(yintercept = truth),
                        colour = "red", linetype = 2)

  if(!is.null(startParams)){
    refLines$start <- as.numeric(exp(startParams)[match(parameters,
                                                        c("kappa", "scale", "mu"))])
    p <- p + ggplot2::geom_hline(data = refLines, ggplot2::aes(yintercept = start),
                                 colour = "purple", linetype = 3)
  }

  # The plots look much alike across studies and thinning types, so each one says which it
  # shows.
  studyLabel <- paste0("Study ", studyNr, ", Matern type ", as.roman(thinningType), " thinning, ", type)

  fillScale <- if(fill == "nSims"){
    ggplot2::scale_fill_brewer(palette = "Blues", name = "nSims")
  } else {
    # Fixed categorical order, so an arm keeps its colour whichever arms a plot shows.
    ggplot2::scale_fill_manual(values = c("#2a78d6", "#eb6834", "#1baf7a", "#eda100"),
                               name = NULL)
  }

  p <- p +
    # preserve = "single" keeps a stage that only one arm reaches at the width of one box,
    # rather than stretching it over the space of both.
    ggplot2::geom_boxplot(outlier.size = 0.5, linewidth = 0.3,
                          position = ggplot2::position_dodge2(preserve = "single")) +
    ggplot2::facet_wrap(~ parameter, ncol = 1, scales = "free_y") +
    ggplot2::scale_x_discrete(labels = stageLabels) +
    fillScale +
    ggplot2::labs(x = "prefit cycle (then the main fit)", y = NULL,
                  title = if(is.null(title)) studyLabel else paste0(title, " (", studyLabel, ")"),
                  subtitle = paste0("red dashed = truth",
                                    if(!is.null(startParams)) ", purple dotted = starting value"
                                    else "")) +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "bottom")

  if(log_scale){
    p <- p + ggplot2::scale_y_log10()
  }
  return(p)
}
