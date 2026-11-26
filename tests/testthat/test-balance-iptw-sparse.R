library(testthat)
library(CohortMethod)

test_that("IPTW SDM variance matches dense calculation for sparse covariates", {
  set.seed(42)
  n1 <- 80
  n0 <- 80
  x1 <- rbinom(n1, 1, 0.5)
  x0 <- rbinom(n0, 1, 0.5)
  w1 <- runif(n1, 0.5, 2.0)
  w0 <- runif(n0, 0.5, 2.0)

  cohorts <- tibble::tibble(
    rowId = seq_len(n1 + n0),
    treatment = c(rep(1L, n1), rep(0L, n0)),
    iptw = c(w1, w0)
  )
  denseCov <- tibble::tibble(
    rowId = cohorts$rowId,
    covariateId = 1,
    covariateValue = as.numeric(c(x1, x0))
  )

  cmdSparse <- Andromeda::andromeda(
    cohorts = cohorts,
    covariates = dplyr::filter(denseCov, .data$covariateValue != 0)
  )
  cmdDense <- Andromeda::andromeda(
    cohorts = cohorts,
    covariates = denseCov
  )
  on.exit(Andromeda::close(cmdSparse), add = TRUE)
  on.exit(Andromeda::close(cmdDense), add = TRUE)

  resSparse <- CohortMethod:::computeMeansPerGroup(cmdSparse$cohorts, cmdSparse, NULL)
  resDense <- CohortMethod:::computeMeansPerGroup(cmdDense$cohorts, cmdDense, NULL)

  wn1 <- w1 / sum(w1)
  wn0 <- w0 / sum(w0)
  m1 <- sum(wn1 * x1)
  m0 <- sum(wn0 * x0)
  sd1 <- sqrt((sum(wn1 * x1^2) - m1^2) / (1 - sum(wn1^2)))
  sd0 <- sqrt((sum(wn0 * x0^2) - m0^2) / (1 - sum(wn0^2)))
  expectedSdmVar <- (sum(wn1^2 * (x1 - m1)^2) + sum(wn0^2 * (x0 - m0)^2)) / ((sd1^2 + sd0^2) / 2)

  expect_equal(resSparse$sdmVariance, expectedSdmVar, tolerance = 1e-12)
  expect_equal(resSparse$sdmVariance, resDense$sdmVariance, tolerance = 1e-12)
})
