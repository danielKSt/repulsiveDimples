#' Complete estimation procedure for the Variance gamma process using importance sampling + simulation + minimum contrast
#' @description
#' Minimum contrast estimation of a Matern thinned Variance gamma process using a
#' derivative-free trust region approach, see \code{\link{trust_region_loop}}. Each
#' iteration simulates an ensemble at the current parameters (see
#' \code{\link{simulation_step}}), minimises the contrast function over the trust
#' region by re-weighting that one ensemble with importance sampling (see
#' \code{\link{trust_step}}), and then re-simulates at the candidate to decide whether
#' to accept the step (see \code{\link{evaluate_improvement}}).
#'
#' Before the main fit, the parameters can optionally be pre-fitted in blocks, exactly as
#' in \code{\link{min_contrast_trust_region_thomas}}: first the kernel parameters
#' `(log kappa, log scale)`, and `nu` too if it is free, against the K-function alone,
#' then `log mu` against the full contrast function. That cycle repeats until one cycle
#' shifts the parameters by less than `tolPrefitLoops`, or until `maxPrefitLoops` cycles
#' have run, whichever comes first. Pre-fitting is skipped entirely when `max.iter.prefit`
#' is 0. It rests on the K-function of the unthinned process not depending on `mu`, which
#' holds for the Variance gamma process as for any Neyman-Scott process, see
#' \code{\link{trust_region_prefit}}.
#'
#' The arguments split into `.main` and `.prefit` versions are those of
#' \code{\link{min_contrast_trust_region_thomas}}, with the same defaults. The measurements
#' quoted in their documentation were all made on the Thomas studies, and none has been
#' repeated for the Variance gamma process.
#'
#' @param params Initial guess for the parameters, `(log kappa, log scale, log mu, nu)`.
#' The shape `nu` is on its natural scale, since it can be negative, and has to be greater
#' than -1/2, below which \code{\link[spatstat.random]{rVarGamma}} cannot simulate, and at
#' most `nu.max`. It is held fixed unless 4 is in `parFreeIndex`.
#' @param parFreeIndex Indices of `params` to estimate. The default leaves `nu` fixed.
#' If `nu` is freed, it is pre-fitted together with `(log kappa, log scale)` in the
#' K-function block, and the optimizer works with `log(nu + 1/2)` in its place and, if
#' the scale is free too, with `log omega` in place of `log scale`, where
#' \eqn{\omega = \sigma\sqrt{2(\nu + 1)}} is the cluster size (see
#' \code{\link{to_optimizer_scale}}).
#'
#' No step can then take `nu` to -1/2 or below, and the trust region restricts `nu + 1/2`
#' multiplicatively, as it does `kappa`, `scale` and `mu`. A trust radius of 0.2 lets
#' `nu + 1/2` change by a factor of up to \eqn{e^{0.2} \approx 1.22}: from `nu = 5/2` to
#' between 1.96 and 3.16, and from `nu = 0` to between -0.09 and 0.11. If the data drive
#' `nu` towards -1/2, `log(nu + 1/2)` keeps falling while `nu` itself barely moves, and the
#' fit stops on `deltaMin` or `max.iter` rather than converging. Such a fit puts `nu` at
#' the boundary; it does not estimate it. The same goes for a fit that ends at `nu.max`.
#'
#' A step in `nu` holds the cluster size fixed, and so moves `scale` with it. That follows
#' the valley the K-function contrast has along constant \eqn{\omega}, which a step at
#' fixed `scale` would cut straight across.
#' @param thinningType Type of Matern thinning, 1, 2 or 3, see \code{\link{matern.thinning}}.
#' It only changes how the ensembles are simulated. The importance sampling weights are
#' taken over the parents and the unthinned daughters, and the thinning does not depend
#' on `(kappa, scale, mu, nu)`, so the same weights are valid for every type.
#' @param max.directions.main,max.directions.prefit How many times
#' \code{\link{trust_step}} may update its conjugate direction set, for the main fit and
#' for the pre-fitting blocks. `NULL` means `2*length(parFreeIndex) - 1`. The defaults,
#' `NULL` for the main fit and 1 for the pre-fitting, are those of
#' \code{\link{min_contrast_trust_region_thomas}}, see there for why. Only used when the
#' corresponding `method` is `"conjugate"`.
#' @inheritParams min_contrast_trust_region_thomas
#' @inheritParams trust_region_loop
#'
#' @return A list with `params` (the matrix of free-coordinate iterates of the main fit,
#' one row per step, with `nu` on its natural scale), `f_vals` (the contrast value at each
#' iterate), `update_evals` (the per-step \code{\link{trust_step}} and
#' \code{\link{evaluate_improvement}} output, on the optimizer's scale, so with
#' `log(nu + 1/2)` in place of a free `nu`, and `log omega` in place of `log scale`
#' alongside it),
#' `prefitResults` (the same three quantities for each pre-fitting block, or `NULL` when no
#' pre-fitting was done), and `prefitMoves` (the distance each pre-fitting cycle moved the
#' parameters, the series `tolPrefitLoops` is tested against). Both prefit entries are
#' trimmed to the cycles that actually ran, as for
#' \code{\link{min_contrast_trust_region_thomas}}.
#'
#' @export
min_contrast_trust_region_varGamma <- function(params, parFreeIndex = c(1, 2, 3), repRange, thinningType = 2,
                                               rho_hat, K_hat, xlims, ylims, nSims, deltaInit, eta, deltaMax,
                                               deltaMin = 0.0001, wq = c(1000, 1/4), r0 = 0, normalized = TRUE,
                                               eta_trust = 0.6, eta_converged = 0.99,
                                               validate.converged = FALSE,
                                               subsection_count.main = 11, subsection_count.prefit = 11,
                                               line_iterations.main = 4, line_iterations.prefit = 4,
                                               max.directions.main = NULL, max.directions.prefit = 1,
                                               carry.directions = FALSE, carry.ess_bounds = TRUE,
                                               method.main = c("quadratic", "conjugate"),
                                               method.prefit = c("quadratic", "conjugate"),
                                               interp_fraction.main = 0.25,
                                               interp_fraction.prefit = 0.25,
                                               bisection_iterations.main = 10,
                                               bisection_iterations.prefit = 10,
                                               tolPrefitLoops = 0.05, maxPrefitLoops = 6,
                                               max.iter.prefit = 10,
                                               tol = 10^-8, max.iter = 1000, printProgress = FALSE,
                                               nu.max = 50){
  if(max.iter < 1){
    stop("max.iter must be at least 1.")
  }
  if(length(params) != 4){
    stop("params must be (log kappa, log scale, log mu, nu), of length 4.")
  }
  # Caught here, fixed or free, rather than by rVarGamma on the first simulation.
  if(!(params[4] > -1/2)){
    stop("nu must be greater than -1/2, the smallest shape rVarGamma can simulate.")
  }
  if(params[4] > nu.max){
    stop("nu must be at most nu.max (", nu.max, "). Raise nu.max to start above it.")
  }
  method.main <- match.arg(method.main)
  method.prefit <- match.arg(method.prefit)
  # A negative tolerance can never fire, which is what 0 already means, so it is far more
  # likely to be a typo than an intent to switch the check off.
  if(tolPrefitLoops < 0){
    stop("tolPrefitLoops must be at least 0. Use 0 to always run maxPrefitLoops cycles.")
  }

  # Prefit loop: ----
  # One cycle fits the kernel parameters, (log kappa, log scale) and nu if it is free,
  # against the K-function alone, then log mu on its own, both restricted to whatever the
  # caller actually left free. See trust_region_prefit, which the Thomas fit shares.
  prefitResults <- NULL
  prefitMoves <- NULL
  if((max.iter.prefit > 0) && (maxPrefitLoops > 0)){
    prefit <- trust_region_prefit(params = params, parFreeIndex = parFreeIndex,
                                  KIndex = c(1, 2, 4), muIndex = 3, wq = wq,
                                  max.iter.prefit = max.iter.prefit,
                                  tolPrefitLoops = tolPrefitLoops,
                                  maxPrefitLoops = maxPrefitLoops,
                                  printProgress = printProgress,
                                  kernelType = "varGamma",
                                  repRange = repRange, thinningType = thinningType,
                                  rho_hat = rho_hat, K_hat = K_hat, r0 = r0,
                                  xlims = xlims, ylims = ylims, nSims = nSims,
                                  deltaInit = deltaInit, eta = eta, deltaMax = deltaMax,
                                  deltaMin = deltaMin, normalized = normalized,
                                  eta_trust = eta_trust, eta_converged = eta_converged,
                                  validate.converged = validate.converged,
                                  subsection_count = subsection_count.prefit,
                                  line_iterations = line_iterations.prefit,
                                  max.directions = max.directions.prefit,
                                  carry.directions = carry.directions,
                                  carry.ess_bounds = carry.ess_bounds,
                                  method = method.prefit,
                                  interp_fraction = interp_fraction.prefit,
                                  bisection_iterations = bisection_iterations.prefit,
                                  tol = tol, nu.max = nu.max)
    params <- prefit$params
    prefitResults <- prefit$prefitResults
    prefitMoves <- prefit$prefitMoves
  }

  # Main fit: ----
  res <- trust_region_loop(params = params, parFreeIndex = parFreeIndex,
                           kernelType = "varGamma",
                           repRange = repRange, thinningType = thinningType,
                           rho_hat = rho_hat, K_hat = K_hat, r0 = r0,
                           xlims = xlims, ylims = ylims, nSims = nSims,
                           deltaInit = deltaInit, eta = eta, deltaMax = deltaMax,
                           deltaMin = deltaMin, wq = wq, normalized = normalized,
                           eta_trust = eta_trust, eta_converged = eta_converged,
                           validate.converged = validate.converged,
                           subsection_count = subsection_count.main,
                           line_iterations = line_iterations.main,
                           max.directions = max.directions.main,
                           carry.directions = carry.directions,
                           carry.ess_bounds = carry.ess_bounds,
                           method = method.main,
                           interp_fraction = interp_fraction.main,
                           bisection_iterations = bisection_iterations.main,
                           tol = tol, max.iter = max.iter,
                           printProgress = printProgress,
                           label = "main fit", nu.max = nu.max)

  return(list(params = res$x_seq,
              f_vals = res$f_vals,
              update_evals = res$update_evals,
              prefitResults = prefitResults,
              prefitMoves = prefitMoves))
}

#' Baseline densities for a freshly simulated Variance gamma ensemble
#' @description
#' Computes the parent and daughter log-densities of `patternSim` under the very
#' parameters it was simulated from, which serve as the denominator of every
#' importance sampling weight taken against that ensemble.
#'
#' The daughter density needs the kernel sums at `(scale_0, nu_0)` (see
#' \code{\link{varGamma_daughter_kernel_sums}}), which are exactly the sums the subsequent
#' trust-region evaluations need whenever they leave `scale` and `nu` unchanged. Their
#' window probabilities come from a window grid of the ensemble (see
#' \code{\link{varGamma_window_grid}}), which every later evaluation needs as well, at
#' whatever `scale` and `nu`. Both are therefore returned alongside the densities, ready to
#' seed `daughter_kernel_cache`, so the ensemble is passed over once instead of once here
#' and again on the first evaluation, and every weight taken against the ensemble uses the
#' same grid for its numerator as this baseline does for its denominator.
#'
#' The log-sums over the daughters are computed here with `besselK`, and no kernel grid
#' (see \code{\link{varGamma_kernel_grid}}) is built. Many ensembles are only ever
#' evaluated at their own parameters, those simulated for a trust step that is then
#' rejected, and for those building it would cost several times what it saves. The first
#' evaluation at another `scale` or `nu` builds it instead.
#'
#' @param patternSim List of simulated point patterns.
#' @param params Parameter vector `(log kappa, log scale, log mu, nu)` that `patternSim`
#' was simulated from.
#' @param printProgress Set to TRUE to report progress while computing.
#'
#' @return A list with `log_f_kappa_0`, `log_fCond_theta_0`, and
#' `daughter_kernel_cache` (in the form `importance_sampling_weights_varGamma` expects,
#' including its `window_grid`).
baseline_densities_varGamma <- function(patternSim, params, printProgress = FALSE){
  kappa_0 <- exp(params[1])
  scale_0 <- exp(params[2])
  mu_0    <- exp(params[3])
  nu_0    <- params[4]

  B_area   <- vapply(patternSim, function(p) p$B_area, numeric(1))
  n_parent <- vapply(patternSim, function(p) nrow(p$parent), numeric(1))
  log_f_kappa_0 <- B_area*(1 - kappa_0) + n_parent*log(kappa_0)

  # The grid is a small part of the work, so only the kernel sums report their progress.
  window_grid <- varGamma_window_grid(patternSim = patternSim, scale = scale_0, nu = nu_0,
                                      lapply_fun = parallel::mclapply)
  sums_0 <- varGamma_ensemble_kernel_sums(patternSim = patternSim, scale = scale_0, nu = nu_0,
                                          window_grid = window_grid,
                                          lapply_fun = if(printProgress) mcprogress::pmclapply
                                                       else parallel::mclapply)
  log_fCond_theta_0 <- daughter_log_density_from_sums(mu = mu_0, kernel_sums = sums_0$kernel_sums)

  return(list(log_f_kappa_0 = log_f_kappa_0,
              log_fCond_theta_0 = log_fCond_theta_0,
              daughter_kernel_cache = list(scale = scale_0, nu = nu_0, kernel_sums = sums_0$kernel_sums,
                                           window_grid = sums_0$window_grid)))
}
