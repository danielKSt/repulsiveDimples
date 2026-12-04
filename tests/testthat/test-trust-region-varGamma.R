# The optimizer pieces for kernelType = "varGamma". Like the Thomas loop tests these
# simulate on a tiny window, so they check bookkeeping and that the ensemble, the
# baseline densities and the weights agree with each other, not statistical quality.

vg_fixture <- function() {
  r <- seq(0, 0.3, by = 0.05)
  list(params = c(log(3), log(0.08), log(4), 1/2),
       repRange = 0.02,
       rho_hat = 12,
       K_hat = data.frame(r = r, trans = pi * r^2),
       xlims = c(0, 1), ylims = c(0, 1), nSims = 6)
}

vg_simulation_step <- function(seed = 1) {
  f <- vg_fixture()
  old <- options(mc.cores = 1)
  on.exit(options(old), add = TRUE)
  set.seed(seed)
  simulation_step(nSims = f$nSims, params = f$params, kernelType = "varGamma",
                  repRange = f$repRange, xlims = f$xlims, ylims = f$ylims, K_hat = f$K_hat)
}

test_that("simulation_step's varGamma baseline matches the weights computed from scratch", {
  # The baseline densities and cache that simulation_step stores have to be exactly what
  # importance_sampling_weights_varGamma would compute itself, or every weight taken
  # against the ensemble is off by the difference.
  f <- vg_fixture()
  sim <- vg_simulation_step()
  expect_equal(sim$kernelType, "varGamma")
  expect_equal(sim$daughter_kernel_cache$scale, exp(f$params[2]))
  expect_equal(sim$daughter_kernel_cache$nu, f$params[4])

  new <- f$params + c(0.05, 0.1, -0.05, 0.2)
  args <- list(kappa = exp(new[1]), scale = exp(new[2]), mu = exp(new[3]), nu = new[4],
               kappa_0 = exp(f$params[1]), scale_0 = exp(f$params[2]),
               mu_0 = exp(f$params[3]), nu_0 = f$params[4], patternSim = sim$patternSim)
  w_scratch <- do.call(importance_sampling_weights_varGamma, args)$w_is
  w_stored <- do.call(importance_sampling_weights_varGamma,
                      c(args, list(log_f_kappa_0 = sim$log_f_kappa_0,
                                   log_fCond_theta_0 = sim$log_fCond_theta_0)))$w_is
  expect_equal(w_stored, w_scratch, tolerance = 1e-10)
})

test_that("contrast_is picks the varGamma weights from the ensemble", {
  f <- vg_fixture()
  sim <- vg_simulation_step()
  # At the simulation parameters every weight is 1, so the ESS is the ensemble size.
  same <- contrast_is(simStepRes = sim, params_0 = f$params, params_new = f$params,
                      rho_hat = f$rho_hat, K_hat = f$K_hat, normalized = TRUE,
                      parallel_IS_weights = FALSE)
  expect_equal(same$ess, f$nSims)
  # Moving only mu reuses the stored kernel sums, and has to give the same answer as
  # recomputing them.
  new <- f$params + c(0, 0, 0.1, 0)
  cached <- contrast_is(simStepRes = sim, params_0 = f$params, params_new = new,
                        rho_hat = f$rho_hat, K_hat = f$K_hat, normalized = TRUE,
                        parallel_IS_weights = FALSE)
  cold <- contrast_is(simStepRes = sim, params_0 = f$params, params_new = new,
                      rho_hat = f$rho_hat, K_hat = f$K_hat, normalized = TRUE,
                      parallel_IS_weights = FALSE,
                      daughter_kernel_cache = list(scale = -1, nu = -1, kernel_sums = NULL))
  expect_equal(cached$f_est, cold$f_est, tolerance = 1e-10)
  expect_true(cached$ess < f$nSims)
})

vg_fit <- function(..., parFreeIndex = c(1, 2, 3), max.iter.prefit = 2, seed = 4) {
  f <- vg_fixture()
  old <- options(mc.cores = 1)
  on.exit(options(old), add = TRUE)
  set.seed(seed)
  min_contrast_trust_region_varGamma(params = f$params, parFreeIndex = parFreeIndex,
                                     repRange = f$repRange,
                                     rho_hat = f$rho_hat, K_hat = f$K_hat,
                                     xlims = f$xlims, ylims = f$ylims,
                                     nSims = f$nSims, deltaInit = 0.2, eta = 0.05,
                                     deltaMax = 1, wq = c(1, 1/4), eta_trust = 0.5,
                                     max.iter = 3, max.iter.prefit = max.iter.prefit,
                                     bisection_iterations.main = 4,
                                     bisection_iterations.prefit = 4, ...)
}

test_that("min_contrast_trust_region_varGamma runs and leaves nu fixed by default", {
  f <- vg_fixture()
  res <- vg_fit(tolPrefitLoops = 0, maxPrefitLoops = 2)
  expect_equal(ncol(res$params), 3L)
  expect_equal(nrow(res$params), length(res$f_vals))
  expect_true(all(is.finite(res$f_vals)))
  # nu is not free, so no block may move it, and the K-function block is (kappa, scale).
  expect_length(res$prefitResults, 2L)
  for (loop in res$prefitResults) {
    expect_equal(ncol(loop$K$x_seq), 2L)
    expect_equal(ncol(loop$mu$x_seq), 1L)
    expect_equal(loop$K$params[4], f$params[4])
    expect_equal(loop$mu$params[4], f$params[4])
  }
})

test_that("the varGamma pre-fitting fits a free nu in the K-function block", {
  # The K-function of the unthinned process depends on nu through the kernel, and not on
  # mu, so nu goes with (kappa, scale) and the mu block stays one-dimensional.
  f <- vg_fixture()
  res <- vg_fit(parFreeIndex = c(1, 2, 3, 4), tolPrefitLoops = 0, maxPrefitLoops = 1)
  K_block <- res$prefitResults[[1]]$K
  mu_block <- res$prefitResults[[1]]$mu
  expect_equal(ncol(K_block$x_seq), 3L)
  expect_equal(ncol(mu_block$x_seq), 1L)
  # Each block holds the coordinates outside it where it found them.
  expect_equal(K_block$params[3], f$params[3])
  expect_equal(mu_block$params[c(1, 2, 4)], K_block$params[c(1, 2, 4)])
  expect_equal(ncol(res$params), 4L)
  # The cycle's move is measured on the scale the trust radii are on, log(nu + 1/2).
  expect_equal(res$prefitMoves[1],
               sqrt(sum((to_optimizer_scale(mu_block$params, 1:4, "varGamma") -
                           to_optimizer_scale(f$params, 1:4, "varGamma"))^2)))
})

test_that("the optimizer's scale replaces a free nu by log(nu + 1/2) and nothing else", {
  x <- c(log(3), log(0.08), 5/2)
  idx <- c(1, 2, 4)
  y <- to_optimizer_scale(x, idx, "varGamma")
  expect_equal(y, c(log(3), log(0.08*sqrt(2*(5/2 + 1))), log(3)))
  expect_equal(from_optimizer_scale(y, idx, "varGamma"), x)
  # Without nu among the coordinates, and for the Thomas process, the scales coincide.
  expect_identical(to_optimizer_scale(x[1:2], 1:2, "varGamma"), x[1:2])
  expect_identical(to_optimizer_scale(x, 1:3, "thomas"), x)
  expect_identical(from_optimizer_scale(x, 1:3, "thomas"), x)
  # A matrix is converted row by row, as x_seq is.
  m <- rbind(x, x + c(0, 0, 1))
  expect_equal(to_optimizer_scale(m, idx, "varGamma")[, 3], log(m[, 3] + 1/2))
  expect_equal(from_optimizer_scale(to_optimizer_scale(m, idx, "varGamma"), idx, "varGamma"), m)
  # Wherever the optimizer goes, nu comes back above -1/2.
  expect_true(all(from_optimizer_scale(c(-20, 0, 20), c(4, 4, 4), "varGamma") > -1/2))
  expect_error(to_optimizer_scale(-1/2, 4, "varGamma"), "-1/2")
})

test_that("the scale becomes log omega only alongside a free nu", {
  # omega = scale*sqrt(2(nu + 1)) is the standard deviation of a daughter's displacement
  # along each axis: the per-axis variance of the kernel is 2*scale^2*(nu + 1).
  scale <- 0.08; nu <- 1.3
  k <- function(r) (r/scale)^nu*besselK(r/scale, nu)/(pi*2^(nu + 1)*scale^2*gamma(nu + 1))
  per_axis_var <- integrate(function(r) r^2*k(r)*2*pi*r, 0, Inf)$value/2
  omega <- exp(to_optimizer_scale(c(log(scale), nu), c(2, 4), "varGamma")[1])
  expect_equal(omega^2, per_axis_var, tolerance = 1e-6)
  # With the scale fixed there is nothing to hold the cluster size with, and with nu fixed
  # log omega would only be log scale moved by a constant.
  expect_identical(to_optimizer_scale(c(log(3), log(4), nu), c(1, 3, 4), "varGamma")[1:2],
                   c(log(3), log(4)))
  expect_identical(to_optimizer_scale(c(log(3), log(scale), log(4)), 1:3, "varGamma"),
                   c(log(3), log(scale), log(4)))
  # A named vector keeps its names, as study start parameters carry them.
  named <- c(kappa = log(3), scale = log(scale), mu = log(4), nu = nu)
  expect_named(to_optimizer_scale(named, 1:4, "varGamma"), names(named))
  expect_equal(from_optimizer_scale(to_optimizer_scale(named, 1:4, "varGamma"), 1:4, "varGamma"),
               named)
})

test_that("params_in_range accepts the parameter space and nothing else", {
  vg <- c(log(3), log(0.08), log(4), 1/2)
  expect_true(params_in_range(vg, "varGamma"))
  expect_true(params_in_range(vg[1:3], "thomas"))
  expect_false(params_in_range(replace(vg, 4, -1/2), "varGamma"))
  expect_true(params_in_range(replace(vg, 4, 50), "varGamma", nu.max = 50))
  expect_false(params_in_range(replace(vg, 4, 50.5), "varGamma", nu.max = 50))
  # Log-scale entries that round to 0 or overflow on the natural scale.
  expect_false(params_in_range(replace(vg, 1, -800), "varGamma"))
  expect_false(params_in_range(replace(vg, 2, 800), "varGamma"))
  expect_false(params_in_range(replace(vg[1:3], 3, NaN), "thomas"))
})

test_that("a free nu near -1/2 stays above it however large the trust radius", {
  # On nu's natural scale, a radius of 1 from nu = -0.3 reached nu = -1.3 in the first box
  # bisection, where the weights cannot be computed, and anything the step proposed below
  # -1/2 could not be simulated. On the optimizer's scale neither can happen.
  f <- vg_fixture()
  params <- c(f$params[1:3], -0.3)
  old <- options(mc.cores = 1)
  on.exit(options(old), add = TRUE)
  set.seed(5)
  # eta_converged = 1 never fires, so every step goes through evaluate_improvement.
  res <- trust_region_loop(params = params, parFreeIndex = 1:4, kernelType = "varGamma",
                           repRange = f$repRange, rho_hat = f$rho_hat, K_hat = f$K_hat,
                           xlims = f$xlims, ylims = f$ylims, nSims = f$nSims,
                           deltaInit = 1, eta = 0.05, deltaMax = 2, wq = c(1, 1/4),
                           eta_trust = 0.5, eta_converged = 1, max.iter = 3,
                           bisection_iterations = 4)
  expect_true(all(res$x_seq[, 4] > -1/2))
  expect_equal(res$x_seq[1, ], params)
  expect_identical(res$params, res$x_seq[nrow(res$x_seq), ])
  # update_evals stays on the optimizer's scale, where nu is log(nu + 1/2) and the scale
  # is log omega.
  expect_length(res$update_evals, nrow(res$x_seq) - 1L)
  for (k in seq_along(res$update_evals)) {
    x_k <- res$update_evals[[k]]$update_eval$x
    expect_equal(exp(x_k[4]) - 1/2, res$x_seq[k + 1, 4])
    expect_equal(from_optimizer_scale(x_k, 1:4, "varGamma"), res$x_seq[k + 1, ])
  }
})

test_that("a free nu never goes past nu.max, and no point past it is evaluated", {
  # A cap just above the start, with a radius that would carry nu well past it. Every
  # evaluation is recorded on the way, so the safety net is checked on what reached the
  # weights, not only on the iterates.
  # The contrast is replaced by one whose minimum is at nu = 10, so every step pulls nu up
  # against the cap. Its small random term stands in for the sampling error of a real
  # contrast: once the cap binds, a step can stay at x_0, and evaluate_improvement divides
  # the change in the contrast there by a predicted change of 0.
  f <- vg_fixture()
  seen_nu <- numeric(0)
  local_mocked_bindings(contrast_is = function(..., params_new) {
    seen_nu <<- c(seen_nu, params_new[4])
    list(f_est = (params_new[4] - 10)^2 + sum((params_new[1:3] - f$params[1:3])^2) +
           stats::runif(1, 0, 1e-8),
         ess = f$nSims, daughter_kernel_cache = NULL)
  }, .package = "repulsiveDimples")
  old <- options(mc.cores = 1)
  on.exit(options(old), add = TRUE)
  set.seed(6)
  res <- trust_region_loop(params = f$params, parFreeIndex = 1:4, kernelType = "varGamma",
                           repRange = f$repRange, rho_hat = f$rho_hat, K_hat = f$K_hat,
                           xlims = f$xlims, ylims = f$ylims, nSims = f$nSims,
                           deltaInit = 1, eta = 0.05, deltaMax = 2, wq = c(1, 1/4),
                           eta_trust = 0.5, eta_converged = 1, max.iter = 3,
                           bisection_iterations = 4, nu.max = 0.6)
  expect_true(length(seen_nu) > 0)
  expect_true(all(seen_nu <= 0.6))
  expect_true(all(res$x_seq[, 4] <= 0.6))
})

test_that("trust_region_loop refuses to start outside the parameter space", {
  f <- vg_fixture()
  start <- function(params, ...) {
    trust_region_loop(params = params, parFreeIndex = 1:4, kernelType = "varGamma",
                      repRange = f$repRange, rho_hat = f$rho_hat, K_hat = f$K_hat,
                      xlims = f$xlims, ylims = f$ylims, nSims = f$nSims, deltaInit = 1,
                      eta = 0.05, deltaMax = 2, max.iter = 2, ...)
  }
  expect_error(start(replace(f$params, 4, -0.6)), "parameter space")
  expect_error(start(f$params, nu.max = 0.4), "parameter space")
})

test_that("min_contrast_trust_region_varGamma refuses nu at or below -1/2, free or fixed", {
  f <- vg_fixture()
  for (free in list(c(1, 2, 3), 1:4)) {
    expect_error(min_contrast_trust_region_varGamma(params = c(f$params[1:3], -1/2),
                                                    parFreeIndex = free,
                                                    repRange = f$repRange,
                                                    rho_hat = f$rho_hat, K_hat = f$K_hat,
                                                    xlims = f$xlims, ylims = f$ylims,
                                                    nSims = f$nSims, deltaInit = 0.2,
                                                    eta = 0.05, deltaMax = 1),
                 "-1/2")
    expect_error(min_contrast_trust_region_varGamma(params = c(f$params[1:3], 60),
                                                    parFreeIndex = free,
                                                    repRange = f$repRange,
                                                    rho_hat = f$rho_hat, K_hat = f$K_hat,
                                                    xlims = f$xlims, ylims = f$ylims,
                                                    nSims = f$nSims, deltaInit = 0.2,
                                                    eta = 0.05, deltaMax = 1),
                 "nu.max")
  }
})

test_that("the varGamma pre-fitting hands the main fit where it ended", {
  res <- vg_fit(tolPrefitLoops = 0, maxPrefitLoops = 2)
  last <- res$prefitResults[[2]]$mu$params
  expect_equal(unname(res$params[1, ]), unname(last[1:3]))
  expect_equal(res$prefitMoves[2],
               sqrt(sum((last[1:3] - res$prefitResults[[1]]$mu$params[1:3])^2)))
})

test_that("skipping the varGamma pre-fitting leaves both prefit slots NULL", {
  f <- vg_fixture()
  res <- vg_fit(max.iter.prefit = 0)
  expect_null(res$prefitResults)
  expect_null(res$prefitMoves)
  expect_equal(unname(res$params[1, ]), unname(f$params[1:3]))
})

test_that("the varGamma fit rejects a negative tolPrefitLoops", {
  expect_error(vg_fit(tolPrefitLoops = -1), "tolPrefitLoops")
})

test_that("min_contrast_trust_region_varGamma refuses a Thomas-length parameter vector", {
  f <- vg_fixture()
  expect_error(min_contrast_trust_region_varGamma(params = f$params[1:3], repRange = f$repRange,
                                                  rho_hat = f$rho_hat, K_hat = f$K_hat,
                                                  xlims = f$xlims, ylims = f$ylims,
                                                  nSims = f$nSims, deltaInit = 0.2,
                                                  eta = 0.05, deltaMax = 1),
               "length 4")
})
