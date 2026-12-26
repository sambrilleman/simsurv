test_that("simsurv supports arbitrary positive integer nodes for complex hazards", {
  mu <- 2
  sd <- 0.1
  haz_norm <- function(t, x = NULL, betas = NULL) {
    dnorm(x = t, mean = mu, sd = sd) + 0.2
  }
  cumhaz_norm <- function(t, x = NULL, betas = NULL) {
    pnorm(q = t, mean = mu, sd = sd) + 0.2 * t
  }

  x_cov <- data.frame(id = 1:50)
  sim_ch <- simsurv(x = x_cov, cumhazard = cumhaz_norm, seed = 1024771823)
  sim_h100 <- simsurv(x = x_cov, hazard = haz_norm, nodes = 100, seed = 1024771823)
  sim_h200 <- simsurv(x = x_cov, hazard = haz_norm, nodes = 200, seed = 1024771823)

  expect_lt(max(abs(sim_h100$eventtime - sim_ch$eventtime)), 0.01)
  expect_lt(max(abs(sim_h200$eventtime - sim_ch$eventtime)), 1e-3)

  sim_h1 <- simsurv(x = x_cov[1:5, , drop = FALSE], hazard = haz_norm,
                    nodes = 1, seed = 42)
  expect_equal(nrow(sim_h1), 5L)
  expect_true(all(is.finite(sim_h1$eventtime) & sim_h1$eventtime > 0))
})

test_that("simsurv supports custom nodes with loghazard and tde models", {
  x_cov <- data.frame(id = 1:10, trt = rep(c(0, 1), each = 5))
  loghaz <- function(t, x = NULL, betas = NULL) {
    log(0.1) + 0.5 * x$trt
  }
  res_lh <- simsurv(x = x_cov, loghazard = loghaz, nodes = 50, seed = 123)
  expect_equal(nrow(res_lh), 10L)
  expect_true(all(is.finite(res_lh$eventtime) & res_lh$eventtime > 0))

  res_tde <- simsurv(dist = "weibull", lambdas = 0.1, gammas = 1.5,
                     betas = c(trt = -0.5), tde = c(trt = 0.1),
                     x = x_cov, nodes = 50, seed = 123)
  expect_equal(nrow(res_tde), 10L)
  expect_true(all(is.finite(res_tde$eventtime) & res_tde$eventtime > 0))
})

test_that("get_quadpoints returns valid quadrature rules for arbitrary nodes", {
  for (n in c(1, 2, 7, 10, 11, 15, 50, 100, 200)) {
    qq <- simsurv:::get_quadpoints(n)
    expect_named(qq, c("points", "weights"))
    expect_length(qq$points, n)
    expect_length(qq$weights, n)
    expect_true(all(qq$points > -1 & qq$points < 1))
    expect_true(all(qq$weights > 0))
    expect_false(is.unsorted(qq$points, strictly = TRUE))
    expect_equal(sum(qq$weights), 2, tolerance = 1e-12)
    if (n >= 2) {
      expect_equal(sum(qq$weights * qq$points^2), 2 / 3, tolerance = 1e-12)
    }
    if (n >= 6) {
      expect_equal(sum(qq$weights * qq$points^10), 2 / 11, tolerance = 1e-12)
    }
  }
})

test_that("get_quadpoints validates nodes argument", {
  expect_error(simsurv:::get_quadpoints(NULL), "numeric vector of length 1")
  expect_error(simsurv:::get_quadpoints("15"), "numeric vector of length 1")
  expect_error(simsurv:::get_quadpoints(numeric(0)), "numeric vector of length 1")
  expect_error(simsurv:::get_quadpoints(c(7, 15)), "numeric vector of length 1")
  expect_error(simsurv:::get_quadpoints(NA_real_), "positive integer")
  expect_error(simsurv:::get_quadpoints(Inf), "positive integer")
  expect_error(simsurv:::get_quadpoints(0), "positive integer")
  expect_error(simsurv:::get_quadpoints(-5), "positive integer")
  expect_error(simsurv:::get_quadpoints(15.5), "positive integer")
})
