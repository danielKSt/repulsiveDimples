# The union estimators place each independent snapshot in its own box of a disjoint
# union window, so that one spatstat call over the union estimates the same summary
# function the snapshots share. Both loops that build that union used to be written
# with `:`, which counts backwards when the sequence is empty:
#
#   1:(length(snapshots)-1)        becomes 1:0 == c(1, 0) for a single snapshot,
#                                  unioning in a spurious empty box, and
#   (t_first+1):length(snapshots)  becomes 2:1 == c(2, 1), which reads snapshots[2]
#                                  (NA, silently NULL) and then re-adds snapshot 1
#                                  at offset zero, duplicating every point.
#
# Nothing errored: `points_input[[NA]]` is NULL, `NULL[, 1:2] + offset` is numeric(0),
# and `rbind(df, numeric(0))` is a no-op. Only the numbers were wrong -- on study1's
# parameters K(1.0) came back as 9.148 instead of 3.824. A single snapshot is a
# legitimate real-data case, so these tests pin it down.

sidelength <- 40
r_vec <- seq(from = 0, to = 3, by = 0.05)

# study1's parameters, the configuration the bug was measured on.
one_pattern <- function(seed = 99) {
  set.seed(seed)
  sim <- rThomas_matern_thinned(kappa = 0.1234, scale = 0.8, mu = 16.2075,
                                repulsionRange = 0.4,
                                xlims = c(0, sidelength), ylims = c(0, sidelength),
                                saveparents = TRUE)
  sim$thinned
}

as_ppp <- function(pat, l = sidelength) {
  spatstat.geom::ppp(x = pat$x, y = pat$y,
                     window = spatstat.geom::owin(c(0, l), c(0, l)))
}


test_that("a single snapshot reproduces spatstat's translation-corrected Kest", {
  pat <- one_pattern()

  union_K <- K_est.unions(points_input = list(pat), l = sidelength, spacing = 5,
                          r_vec = r_vec, timescale = 1)
  direct_K <- spatstat.explore::Kest(as_ppp(pat), r = r_vec, correction = "translate")

  # On a rectangle spatstat's translation weights are exact, so this is the same
  # estimator computed two ways.
  expect_equal(union_K$trans, direct_K$trans, tolerance = 1e-10)
  expect_equal(union_K$r, direct_K$r, tolerance = 1e-12)
})

test_that("a single snapshot is not silently duplicated", {
  pat <- one_pattern()

  # The duplicate copy landed on top of the original, so spatstat warned about
  # duplicated points and roughly doubled every pair count.
  expect_no_warning(
    K_est.unions(points_input = list(pat), l = sidelength, spacing = 5,
                 r_vec = r_vec, timescale = 1)
  )
})

test_that("a single snapshot does not union in an empty second box", {
  pat <- one_pattern()

  # The spurious box doubled the window area without adding points. The estimated
  # K divides by the intensity estimated over the whole union, so an extra empty box
  # inflates K even once the duplication is gone. Comparing against Kest on the plain
  # window pins the area down; comparing against the pre-fix value guards the number
  # that was actually observed.
  union_K <- K_est.unions(points_input = list(pat), l = sidelength, spacing = 5,
                          r_vec = r_vec, timescale = 1)
  at_one <- union_K$trans[which.min(abs(union_K$r - 1))]

  expect_equal(at_one,
               spatstat.explore::Kest(as_ppp(pat), r = r_vec,
                                      correction = "translate")$trans[which.min(abs(r_vec - 1))],
               tolerance = 1e-10)
  expect_lt(at_one, 5)   # the broken version returned 9.148 here
})

test_that("m identical snapshots give the same K as a single snapshot", {
  pat <- one_pattern()

  one <- K_est.unions(points_input = list(pat), l = sidelength, spacing = 5,
                      r_vec = r_vec, timescale = 1)

  for (m in c(2, 5)) {
    many <- K_est.unions(points_input = rep(list(pat), m), l = sidelength, spacing = 5,
                         r_vec = r_vec, timescale = 1)
    # No pair crosses between copies, so the pair sum grows by m. The squared intensity
    # is n(n-1)/|W*|^2, as in Kest, and n(n-1) grows slightly faster than m^2, so the
    # estimate is rescaled by exactly m(n-1)/(mn-1), the same factor as for the pcf.
    n <- nrow(pat)
    expect_equal(many$trans, one$trans*m*(n - 1)/(m*n - 1), tolerance = 1e-12)
  }
})

test_that("K_est.unions handles snapshots whose only pattern is the last one", {
  pat <- one_pattern()

  # Same backwards loop, reached a different way: leading empty snapshots push t_first
  # up to length(snapshots), so (t_first+1):length(snapshots) counted backwards and
  # re-added the pattern displaced into another box. Both orderings describe one
  # pattern observed in one of three windows, so they must agree.
  trailing <- K_est.unions(points_input = list(0, 0, pat), l = sidelength, spacing = 5,
                           r_vec = r_vec, timescale = 1)
  leading  <- K_est.unions(points_input = list(pat, 0, 0), l = sidelength, spacing = 5,
                           r_vec = r_vec, timescale = 1)

  expect_equal(trailing$trans, leading$trans, tolerance = 1e-12)
})

test_that("pcf_est.unions takes its points in the same coordinates as K_est.unions", {
  # pcf_est.unions used to scale its input by l while K_est.unions did not, so the two
  # estimators disagreed about what a point pattern was. An ordinary observation window
  # pattern handed to the old version landed at l times its coordinates, far outside the
  # window, and spatstat discarded all of it.
  pat <- one_pattern()
  r_grid <- seq(from = 0, to = 3, by = 0.05)

  union_pcf <- suppressWarnings(
    pcf_est.unions(points_input = list(pat), bw = 0.15, l = sidelength,
                   spacing = 5, rMax = 3, dr = 0.05, timescale = 1))
  direct_pcf <- spatstat.explore::pcf.ppp(as_ppp(pat), r = r_grid, bw = 0.15,
                                          divisor = "r", zerocor = NULL)

  # pcf.ppp returns its estimate in `iso`; guard against comparing nothing at all.
  expect_length(union_pcf$iso, length(r_grid))
  expect_true(any(is.finite(union_pcf$iso)))

  expect_equal(union_pcf$iso, direct_pcf$iso, tolerance = 1e-12)
})

test_that("pcf_est.unions keeps its points inside the observation window", {
  # Separate block: a failing expect_no_warning aborts the rest of its test_that, which
  # would mask the comparison above.
  pat <- one_pattern()

  expect_no_warning(
    pcf_est.unions(points_input = list(pat), bw = 0.15, l = sidelength,
                   spacing = 5, rMax = 3, dr = 0.05, timescale = 1)
  )
})

test_that("both estimators lay snapshots out on the same union window", {
  # Rebuild the union by hand and check each estimator against spatstat applied to it.
  # This pins the shared geometry -- box positions, per-snapshot offsets and the
  # coordinate convention -- rather than only the single-snapshot special case.
  pat <- one_pattern()
  m <- 3; spacing <- 5

  # One exact square per box. union.owin would round the corners to polyclip's integer
  # grid, which moves the window by about 1e-9 relative even for three boxes, see
  # union_window.
  win <- spatstat.geom::owin(poly = lapply(seq_len(m) - 1, function(t_ind) {
    a <- spacing*t_ind*sidelength
    list(x = c(a, a + sidelength, a + sidelength, a), y = c(a, a, a + sidelength, a + sidelength))
  }))
  pts <- pat[, 1:2]
  for (t_ind in 2:m) pts <- rbind(pts, pat[, 1:2] + spacing*(t_ind-1)*sidelength)
  by_hand <- spatstat.geom::ppp(x = pts$x, y = pts$y, window = win)

  inp <- rep(list(pat), m)

  # spatstat only approximates the translation weights on a non-rectangular window, so
  # K is checked against the pooled translation estimator written out by hand instead.
  pooled <- sapply(r_vec, function(r) {
    d  <- as.matrix(dist(pat[, 1:2]))
    dx <- abs(outer(pat$x, pat$x, "-")); dy <- abs(outer(pat$y, pat$y, "-"))
    w  <- (d <= r & row(d) != col(d))/(m*(sidelength - dx)*(sidelength - dy))
    n  <- m*nrow(pat)
    m*sum(w)*(m*sidelength^2)^2/(n*(n - 1))
  })
  expect_equal(
    K_est.unions(points_input = inp, l = sidelength, spacing = spacing,
                 r_vec = r_vec, timescale = 1)$trans,
    pooled, tolerance = 1e-10)

  got_pcf <- suppressWarnings(
    pcf_est.unions(points_input = inp, bw = 0.15, l = sidelength, spacing = spacing,
                   rMax = 3, dr = 0.05, timescale = 1))
  expect_true(any(is.finite(got_pcf$iso)))
  expect_equal(
    got_pcf$iso,
    spatstat.explore::pcf.ppp(by_hand, r = seq(from = 0, to = 3, by = 0.05),
                              bw = 0.15, divisor = "r", zerocor = NULL)$iso,
    tolerance = 1e-12)
})

test_that("m identical snapshots leave the pcf unchanged in shape", {
  pat <- one_pattern()
  n <- nrow(pat)
  f <- function(m) pcf_est.unions(points_input = rep(list(pat), m), bw = 0.15,
                                  l = sidelength, spacing = 5, rMax = 3, dr = 0.05,
                                  timescale = 1)
  one <- f(1)

  for (m in c(2, 3, 5)) {
    many <- f(m)
    ok <- is.finite(one$iso) & is.finite(many$iso) & one$iso > 1e-8
    expect_true(sum(ok) > 50)

    # Unlike Kest, pcf.ppp normalises by the unbiased lambda^2 = n(n-1)/|W|^2. Stacking
    # m copies leaves n(n-1) growing slightly faster than m^2, so the estimate is
    # rescaled by exactly m(n-1)/(mn-1) -- about 4e-4 here. That is a constant in r: the
    # shape of the estimate is untouched, which is the property worth pinning down.
    ratio <- many$iso[ok] / one$iso[ok]
    expect_equal(max(ratio) - min(ratio), 0, tolerance = 1e-7)
    expect_equal(mean(ratio), m*(n - 1)/(m*n - 1), tolerance = 1e-6)

    # and the values themselves still agree to that same small factor
    expect_equal(many$iso[ok], one$iso[ok], tolerance = 1e-3)
  }
})

test_that("intensity_est is unaffected by the number of snapshots", {
  pat <- one_pattern()

  # intensity_est loops over 1:length(snapshots), which is well behaved for one
  # snapshot; this pins that down alongside the estimators that were not.
  one <- intensity_est(points_input = list(pat), l = sidelength, timescale = 1)
  expect_equal(one, nrow(pat) / sidelength^2, tolerance = 1e-12)

  for (m in c(2, 5)) {
    expect_equal(intensity_est(points_input = rep(list(pat), m), l = sidelength,
                               timescale = 1),
                 one, tolerance = 1e-12)
  }
})

test_that("every form of empty snapshot is skipped like the numeric sentinel", {
  # The simulators return data.frame(), with no columns at all, for an empty pattern, and
  # both union estimators used to take `[, 1:2]` of it, which fails with "undefined
  # columns selected", so an ensemble with a single empty pattern crashed the estimate.
  # The turbulence data store their empty snapshots as NULL.
  pat <- one_pattern()
  half <- pat[pat$x < sidelength/2, ]
  ref_inp <- list(pat, 0, half)
  ref_K   <- K_est.unions(points_input = ref_inp, l = sidelength, spacing = 5,
                          r_vec = r_vec, timescale = 1)
  ref_pcf <- suppressWarnings(
    pcf_est.unions(points_input = ref_inp, bw = 0.15, l = sidelength, spacing = 5,
                   rMax = 3, dr = 0.05, timescale = 1))

  empties <- list(no_columns = data.frame(), no_rows = pat[0, ], null = NULL,
                  numeric_zero = numeric(0))
  for (name in names(empties)) {
    inp <- list(pat, empties[[name]], half)
    # list(a, NULL, b) keeps the NULL as an element, which is the case to test.
    expect_length(inp, 3)
    expect_equal(K_est.unions(points_input = inp, l = sidelength, spacing = 5,
                              r_vec = r_vec, timescale = 1)$trans,
                 ref_K$trans, tolerance = 1e-12, info = name)
    expect_equal(suppressWarnings(
                   pcf_est.unions(points_input = inp, bw = 0.15, l = sidelength,
                                  spacing = 5, rMax = 3, dr = 0.05, timescale = 1))$iso,
                 ref_pcf$iso, tolerance = 1e-12, info = name)
  }
})

test_that("pcf_est.unions accepts an empty first snapshot", {
  # The old code took the first snapshot that was not a bare number as the start of the
  # combined pattern, so a leading data.frame() failed even when the rest held points.
  pat <- one_pattern()
  expect_no_error(suppressWarnings(
    pcf_est.unions(points_input = list(data.frame(), pat), bw = 0.15, l = sidelength,
                   spacing = 5, rMax = 3, dr = 0.05, timescale = 1)))
})

test_that("pcf_est.unions says so when there are no points to estimate from", {
  expect_error(
    pcf_est.unions(points_input = list(data.frame(), NULL, 0), bw = 0.15, l = sidelength,
                   spacing = 5, rMax = 3, dr = 0.05, timescale = 1),
    "at least two points")
})

test_that("snapshot_points reads simulator output with saveparents = TRUE", {
  set.seed(99)
  sim <- rThomas_matern_thinned(kappa = 0.1234, scale = 0.8, mu = 16.2075,
                                repulsionRange = 0.4,
                                xlims = c(0, sidelength), ylims = c(0, sidelength),
                                saveparents = TRUE)
  expect_equal(snapshot_points(sim), data.frame(x = sim$thinned$x, y = sim$thinned$y))
})

# 1000 copies of [0, 15]^2 with spacing 5 is the vignette's simulated ensemble, where
# union.owin's rounding to polyclip's integer grid moved box edges by around 0.01 and
# rejected the points that close to an edge.
edge_points <- function(l, d) {
  data.frame(x = c(d, l - d, l/2, l/2, l/3), y = c(l/2, l/2, d, l - d, l/3))
}

test_that("a large union window is exact", {
  m <- 1000; l <- 15; spacing <- 5
  win <- union_window(nBoxes = m, l = l, spacing = spacing)
  expect_equal(spatstat.geom::area(win), m*l^2, tolerance = 1e-12)

  # Points just inside every box's four edges are inside, and points just outside are not.
  offsets <- spacing*(seq_len(m) - 1)*l
  d <- 1e-6
  inner <- do.call(rbind, lapply(offsets, function(a) edge_points(l, d) + a))
  outer <- do.call(rbind, lapply(offsets, function(a) edge_points(l, -d) + a))
  expect_true(all(spatstat.geom::inside.owin(inner$x, inner$y, win)))
  expect_false(any(spatstat.geom::inside.owin(outer$x[1:4], outer$y[1:4], win)))
})

test_that("pcf_est.unions keeps points near the box edges of a large union", {
  # These points have no pairs within rMax, so pcf.ppp also warns about an empty min.
  # Only ppp's "points were rejected as lying outside the specified window" is what this
  # test is about, so every warning is collected and that one looked for.
  pats <- rep(list(edge_points(l = 15, d = 0.005)), 1000)
  warned <- character(0)
  withCallingHandlers(
    pcf_est.unions(points_input = pats, bw = 0.15, l = 15, spacing = 5, rMax = 1,
                   dr = 0.05, timescale = 1),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_false(any(grepl("rejected", warned)))
})

test_that("union_window keeps a single box rectangular and refuses touching boxes", {
  expect_equal(union_window(nBoxes = 1, l = 15, spacing = 5)$type, "rectangle")
  expect_error(union_window(nBoxes = 2, l = 15, spacing = 1), "greater than 1")
})
