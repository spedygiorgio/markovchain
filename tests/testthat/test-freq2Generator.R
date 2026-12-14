# freq2Generator(): regularized generators from transition frequencies
# (Kreinin and Sidelnikova 2001)

isGenerator <- function(Q, tol = 1e-12) {
  all(Q[row(Q) != col(Q)] >= 0) && all(abs(rowSums(Q)) < tol)
}

ratings <- c("A", "B", "D")
Pyear <- matrix(c(0.90, 0.08, 0.02,
                  0.10, 0.85, 0.05,
                  0,    0,    1), 3, byrow = TRUE,
                dimnames = list(ratings, ratings))

test_that("every method returns log(P) / t when it is already a generator", {
  # regression: ctmcd::gmQO 1.4.4 set the A -> D and B -> D rates to zero
  L <- expm::logm(Pyear)
  expect_true(isGenerator(L, 1e-10))
  for (m in c("QO", "WA", "DA")) {
    Q <- freq2Generator(Pyear, 1, method = m)
    expect_equal(Q, L, tolerance = 1e-10, ignore_attr = TRUE)
    expect_equal(dimnames(Q), dimnames(Pyear))
    expect_true(all(Q[c("A", "B"), "D"] > 0))
    expect_equal(expm::expm(Q), Pyear, tolerance = 1e-10)
    expect_equal(freq2Generator(Pyear, 2, method = m), Q / 2,
                 tolerance = 1e-12)
  }
})

# matrix whose logarithm has negative off-diagonal entries
Pneg <- matrix(c(0.70, 0.29, 0.01,
                 0.10, 0.80, 0.10,
                 0.01, 0.30, 0.69), 3, byrow = TRUE)

test_that("QO is the closest generator in Euclidean norm, row by row", {
  L <- expm::logm(Pneg)
  expect_true(any(L[row(L) != col(L)] < 0))
  Q <- freq2Generator(Pneg)
  expect_true(isGenerator(Q))
  # projection by its optimality condition: z[j] = max(a[j] - c, 0), j != i,
  # z[i] = a[i] - c, with c such that the row sums to zero
  for (i in 1:3) {
    a <- L[i, ]
    f <- function(c) a[i] - c + sum(pmax(a[-i] - c, 0))
    c0 <- uniroot(f, range(a) + c(-1, 1), tol = 1e-14)$root
    z <- pmax(a - c0, 0)
    z[i] <- a[i] - c0
    expect_equal(Q[i, ], z, tolerance = 1e-10)
  }
  # and against a quadratic programme
  skip_if_not_installed("quadprog")
  for (i in 1:3) {
    n <- 3
    A <- cbind(rep(1, n), diag(n)[, -i])
    qp <- quadprog::solve.QP(diag(n), L[i, ], A, rep(0, n), meq = 1)
    expect_equal(Q[i, ], qp$solution, tolerance = 1e-10)
  }
})

test_that("QO handles an off-diagonal entry smaller than the diagonal", {
  # the diagonal entry is not the smallest of the row
  a <- c(-0.1, -0.3, 0.4)
  expect_equal(markovchain:::.generatorRowQO(a, 1),
               c(-0.25, 0, 0.25), tolerance = 1e-12)
})

test_that("WA and DA give valid generators with the known formulas", {
  L <- expm::logm(Pneg)
  DA <- freq2Generator(Pneg, method = "DA")
  WA <- freq2Generator(Pneg, method = "WA")
  expect_true(isGenerator(DA))
  expect_true(isGenerator(WA))
  off <- row(L) != col(L)
  expect_equal(DA[off], pmax(L[off], 0))
  # the last row is regularized too (ctmcd 1.4.4 skipped it)
  expect_true(all(WA[3, -3] >= 0))
  for (i in 1:3) {
    o <- L[i, -i]
    B <- sum(pmax(-o, 0))
    G <- sum(pmax(o, 0))
    expect_equal(WA[i, -i], pmax(o - B / G * abs(o), 0), tolerance = 1e-12)
  }
})

test_that("freq2Generator agrees with ctmcd where ctmcd is correct", {
  skip_if_not_installed("ctmcd")
  data(tm_abs, package = "markovchain")
  tmRel <- rbind((tm_abs / rowSums(tm_abs))[1:7, ], c(rep(0, 7), 1))
  expect_equal(freq2Generator(tmRel, 1, "DA"), ctmcd::gmDA(tmRel, 1),
               tolerance = 1e-12)
  expect_equal(freq2Generator(tmRel, 1, "WA"), ctmcd::gmWA(tmRel, 1),
               tolerance = 1e-12)
  expect_true(isGenerator(freq2Generator(tmRel, 1, "QO")))
})

test_that("freq2Generator checks its arguments", {
  expect_error(freq2Generator(Pyear, method = "XX"))
  expect_error(freq2Generator(Pyear, t = 0), "positive")
  expect_error(freq2Generator(Pyear[1:2, ]), "square")
})
