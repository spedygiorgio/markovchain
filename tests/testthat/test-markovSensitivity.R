msChain <- function(A, ct, s = letters[seq_len(nrow(A))], byrow = TRUE) {
  if (!byrow) A <- t(A)
  dimnames(A) <- list(s, s)
  if (ct) new("ctmc", generator = A, states = s, byrow = byrow)
  else new("markovchain", transitionMatrix = A, states = s, byrow = byrow)
}

# Reference values use target-specific hitting systems, direct DTMC sums
# and numerical integration of CTMC probabilities.
msValues <- function(A, ct, absorbing) {
  I <- diag(3)
  L <- if (ct) -A else I - A
  r <- 1:3
  if (absorbing) {
    N <- solve(L[1, 1, drop = FALSE])
    return(list(meanAbsorptionTime = N[1], absorptionProbabilities = N[1] * A[1, 2:3],
                expectedAbsorptionReward = N[1] * 2, occupationTime = N))
  }
  p <- solve(rbind(t(L)[1:2, ], 1), c(0, 0, 1))
  M <- I * 0
  for (k in 1:3) M[-k, k] <- solve(L[-k, -k], c(1, 1))
  X <- if (ct) expm::expm(3 * A) else A %*% A %*% A
  O <- if (ct) {
    # Composite Simpson quadrature
    Reduce("+", lapply(0:60, function(k)
      expm::expm(A * k / 20) * (if (k %in% c(0,60)) 1 else 2 + 2 * (k %% 2)))) / 60
  } else I + A + A %*% A
  H <- A
  H[A <= 0] <- 1
  list(steadyStates = p, meanFirstPassageTime = M, kemenyConstant = sum(M[1, ] * p),
       entropyRate = sum(p * rowSums(A * (ct * (A > 0) - log(H)))) / log(2),
       transitionProbabilities = X, occupationTime = O, expectedRewards = (if (ct) O else O + X) %*% r,
       discountedOccupationTime = solve(if (ct) .4 * I - A else I - .4 * A))
}

test_that("all analytical columns agree with independent differences", {
  for (ct in c(FALSE, TRUE)) for (absorb in c(FALSE, TRUE)) {
    A <- matrix(c(.5,.2,.3, .1,.6,.3, .2,.1,.7), 3, byrow = TRUE)
    if (absorb) A[2:3, ] <- diag(3)[2:3, ]
    if (ct) A <- A - diag(3)
    vals <- msValues(A, ct, absorb)
    dirs <- which(A > 0 & diag(3) == 0, arr.ind = TRUE)
    numericJ <- lapply(seq_len(nrow(dirs)), function(k) {
      d <- A * 0
      d[dirs[k, 1], c(dirs[k, 2], dirs[k, 1])] <- c(1,-1) * 1e-5
      Map(function(u,v) as.numeric(u-v)/2e-5,
          msValues(A+d, ct, absorb), msValues(A-d, ct, absorb))
    })
    for (nm in names(vals)) {
      x <- markovSensitivity(msChain(A, ct), nm, horizon = if (!absorb && nm != "discountedOccupationTime") 3,
                             discount = .4, rewards = if (absorb) 2:4 else 1:3)
      expect_equal(as.numeric(x$value), as.numeric(vals[[nm]]), tolerance = 1e-6)
      expect_equal(unname(x$jacobian), do.call(cbind, lapply(numericJ, "[[", nm)),
                   tolerance = 1e-6)
    }
  }
})

test_that("two-state formulas, orientation, conditioning and boundary diagnostics", {
  A <- matrix(c(.8,.3,.2,.7),2)
  x <- msChain(A, FALSE)
  expect_equal(markovSensitivity(x)$jacobian["a","a->b"], -1.2)
  expect_equal(markovElasticity(x)["a","a->b"], -.4)
  expect_equal(markovConditionNumber(x), 1.2)
  expect_equal(markovSensitivity(msChain(A,FALSE,byrow=FALSE)), markovSensitivity(x))
  expect_error(markovSensitivity(msChain(diag(2), FALSE)), "Singular")
  expect_error(markovSensitivity(msChain(diag(2), FALSE), "entropyRate"), "irreducible")
  expect_warning(markovSensitivity(msChain(diag(2) + 1e-10 * matrix(c(-1,1,1,-1),2),
                                          FALSE)), "Nearly")
  expect_error(markovSensitivity(x, "transitionProbabilities", .5), "horizon")
  expect_error(markovSensitivity(x, "discountedOccupationTime", discount=1), "discount")
  expect_error(markovSensitivity(x, reference=c("a","z")), "reference")
  expect_true(is.na(markovConditionNumber(x, "meanFirstPassageTime")))
})

test_that("birth-death chains are equivariant and missing edges can be opened", {
  Q <- matrix(c(-2,2,0, 1,-4,3, 0,2,-2),3,byrow=TRUE)
  x <- msChain(Q,TRUE)
  a <- markovSensitivity(x)
  idx <- c(3,1,2)
  b <- markovSensitivity(msChain(Q[idx,idx],TRUE,letters[idx]))
  expect_equal(a$jacobian,b$jacobian[rownames(a$jacobian),colnames(a$jacobian)])
  mask <- Q == 0
  mask[1,3] <- FALSE
  z <- markovSensitivity(x,structuralZeros=mask)
  expect_true(any(z$parameters$boundary))
  Q[1,c(1,3)] <- Q[1,c(1,3)] + c(-1,1)*1e-6
  expect_equal(z$jacobian[,"a->c"],(markovSensitivity(msChain(Q,TRUE))$value-a$value)/1e-6,
               tolerance=1e-5)
  expect_error(markovSensitivity(x,"entropyRate",structuralZeros=mask),"differentiable")
})

test_that("delta uses analytic and numerical blocks in original coordinates", {
  cnt <- matrix(c(0,12,8,5,9,7,4,6,10),3,dimnames=list(letters[1:3],letters[1:3]))
  stats <- list(p="steadyStates", k="kemenyConstant", h="entropyRate",
                custom=function(x) x@transitionMatrix[2,2]^2)
  expect_error(deltaMethodProperties(cnt,stats,jacobianMethod="analytic"), "custom")
  a <- deltaMethodProperties(cnt,stats)
  b <- deltaMethodProperties(cnt,stats,jacobianMethod="numeric")
  expect_equal(a$jacobian,b$jacobian,tolerance=1e-6)
  expect_equal(a$vcov,b$vcov,tolerance=1e-6)
  cnt[2:3,] <- 0
  for (ct in c(FALSE,TRUE)) {
    data <- if (ct) list(transitions=cnt,holdingTimes=c(a=10,b=0,c=0)) else cnt
    run <- function(method) deltaMethodProperties(data,c("meanAbsorptionTime",
      "absorptionProbabilities"),if (ct) "ctmc" else "dtmc", absorbing=c("b","c"),
      jacobianMethod=method)
    expect_equal(run("analytic")$jacobian,run("numeric")$jacobian,tolerance=1e-6)
  }
})

test_that("reward endpoints and discounted finite horizons match direct sums", {
  A <- matrix(c(.8,.3,.2,.7),2)
  x <- msChain(A,FALSE)
  for (k in c(0,1,5)) {
    ans <- markovSensitivity(x,"expectedRewards",k,1:2)
    expect_equal(unname(ans$value),expectedRewards(x,k,1:2))
  }
  D <- matrix(c(-1,0,1,0),2)
  z <- markovSensitivity(x,"discountedOccupationTime",3,discount=.5)
  expect_equal(unname(z$jacobian[,"a->b"]),
               as.vector(.5*D + .25*(A %*% D + D %*% A)))
  Q <- A - diag(2)
  y <- msChain(Q,TRUE)
  w <- markovSensitivity(y,"discountedOccupationTime",2,discount=.3)
  f <- function(h) occupationTime(msChain(Q+h*D,TRUE),2,discount=.3)
  expect_equal(unname(w$jacobian[,"a->b"]),as.numeric(f(1e-5)-f(-1e-5))/2e-5,
               tolerance=1e-6)
})

test_that("three-state competing risks have closed-form rate derivatives", {
  x <- msChain(matrix(c(-5,2,3,rep(0,6)),3,byrow=TRUE),TRUE)
  z <- markovSensitivity(x,"absorptionProbabilities")
  expect_equal(unname(z$jacobian),matrix(c(3,-3,-2,2),2)/25)
  expect_equal(as.numeric(markovSensitivity(x,"meanAbsorptionTime")$jacobian),
               rep(-1/25,2))
})

test_that("two-state chain: Kemeny constant, its derivative and elasticity", {
  a <- .2; b <- .3
  x <- new("markovchain", states = c("A", "B"),
           transitionMatrix = matrix(c(1 - a, a, b, 1 - b), 2, byrow = TRUE))
  K <- markovSensitivity(x, "kemenyConstant")
  expect_equal(K$value, 1 / (a + b), tolerance = 1e-12)
  expect_true(max(abs(K$jacobian + 1 / (a + b)^2)) < 1e-12)
  S <- markovSensitivity(x)
  expect_true(max(abs(colSums(S$jacobian))) < 1e-12)
  expect_equal(S$jacobian["B", "A->B"], b / (a + b)^2, tolerance = 1e-12)
  expect_equal(markovElasticity(x)["B", "A->B"], b / (a + b), tolerance = 1e-12)
})

test_that("rank-one Jacobians equal the column-by-column computation", {
  # markovSensitivity() builds the Jacobian with closed rank-one formulas;
  # the internal option markovchain.sensitivityLoop forces the former loop
  # over the parameters (one dense direction E_k at a time). Both must agree
  # up to rounding, for every statistic that has a closed form.
  both <- function(...) {
    fast <- markovSensitivity(...)
    old <- options(markovchain.sensitivityLoop = TRUE)
    on.exit(options(old))
    slow <- markovSensitivity(...)
    expect_identical(fast$value, slow$value)
    expect_identical(fast$parameters, slow$parameters)
    expect_identical(dimnames(fast$jacobian), dimnames(slow$jacobian))
    expect_equal(fast$jacobian, slow$jacobian, tolerance = 1e-12)
  }
  set.seed(31)
  n <- 6
  st <- paste0("s", seq_len(n))
  P <- matrix(stats::runif(n * n), n)
  P[cbind(1:3, 4:6)] <- 0                     # a few structural zeros
  P <- P / rowSums(P)
  mc <- new("markovchain", transitionMatrix = P, states = st)
  Q <- P
  diag(Q) <- 0
  diag(Q) <- -rowSums(Q)
  ct <- new("ctmc", generator = Q, states = st)
  for (obj in list(mc, ct)) {
    for (s in c("steadyStates", "meanFirstPassageTime", "entropyRate", "kemenyConstant")) both(obj, s)
  }
  both(mc, reference = st[max.col(P)])
  both(new("markovchain", transitionMatrix = t(P), states = st, byrow = FALSE))
  both(mc, "discountedOccupationTime", discount = 0.8)
  both(ct, "discountedOccupationTime", discount = 0.3)
  A <- P
  A[c(1, n), ] <- 0
  A[1, 1] <- A[n, n] <- 1
  QA <- A
  diag(QA) <- 0
  diag(QA) <- -rowSums(QA)
  for (obj in list(new("markovchain", transitionMatrix = A, states = st),
                   new("ctmc", generator = QA, states = st))) {
    for (s in c("meanAbsorptionTime", "absorptionProbabilities", "occupationTime")) both(obj, s)
    both(obj, "expectedAbsorptionReward", rewards = seq_len(n))
  }
})
