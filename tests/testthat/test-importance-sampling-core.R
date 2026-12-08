# The importance sampling estimates of the K-function, checked against their weighted
# sums written out by hand, for one pattern as well as several.

r <- c(0.1, 0.2, 0.3)
K_base <- list(data.frame(r = r, trans = c(1, 4, 9)),
               data.frame(r = r, trans = c(2, 3, 5)))
rho_base <- c(2, 3)
w <- c(0.5, 1.5)

test_that("a single pattern gives its own weighted estimate", {
  for (normalized in c(FALSE, TRUE)) {
    K_lambda <- K_lambda_importance_sampling(w_is = 0.7, K_lambda_baseline = K_base[1],
                                             normalized = normalized)
    w_used <- if (normalized) 1 else 0.7
    expect_equal(K_lambda$r, r)
    expect_equal(K_lambda$trans, w_used*K_base[[1]]$trans)

    K <- K_importance_sampling(w_is = 0.7, K_lambda_baseline = K_base[1],
                               rho_baseline = rho_base[1], normalized = normalized)
    expect_equal(K$trans, w_used*K_base[[1]]$trans/(w_used*rho_base[1])^2)
  }

  # with unit weight the estimate is the plain per-pattern estimate
  K <- K_importance_sampling(w_is = 1, K_lambda_baseline = K_base[1],
                             rho_baseline = rho_base[1])
  expect_equal(K$trans, K_base[[1]]$trans/rho_base[1]^2)
})

test_that("two patterns give the weighted mean, or the self-normalized weighted sum", {
  K_lambda <- K_lambda_importance_sampling(w, K_base, normalized = FALSE)
  expect_identical(K_lambda$trans,
                   (K_base[[1]]$trans*w[1] + K_base[[2]]$trans*w[2])/2)
  K <- K_importance_sampling(w, K_base, rho_base, normalized = FALSE)
  expect_equal(K$trans, K_lambda$trans/mean(w*rho_base)^2)

  wn <- w/sum(w)
  K_lambda <- K_lambda_importance_sampling(w, K_base, normalized = TRUE)
  expect_identical(K_lambda$trans, K_base[[1]]$trans*wn[1] + K_base[[2]]$trans*wn[2])
  K <- K_importance_sampling(w, K_base, rho_base, normalized = TRUE)
  expect_equal(K$trans, K_lambda$trans/sum(wn*rho_base)^2)
})
