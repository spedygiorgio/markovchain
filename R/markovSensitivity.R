# Jacobians of rank-one directions.
#
# Every free parameter k moves the chain along E_k = e_i (e_j - e_r)', with
# i = from state, j = to state and r = reference state of the row (for a
# DTMC the entry that absorbs the change so that the row still sums to 1;
# for a CTMC the diagonal, r = i). E_k has rank one, so a product X E_k Y
# is the outer product of the column X[, i] and the row Y[j, ] - Y[r, ].
# The helpers below use this to build all the columns of a Jacobian at
# once, instead of forming the n x n matrix E_k and multiplying dense
# matrices for each of the n^2 parameters (O(n^5) operations in all for the
# stationary distribution, against O(n^3) now). The values are the same up
# to rounding: only the order of the floating point operations changes.
#
# .msRowDiff(Y, j, r): one row per parameter, Y[j_k, ] - Y[r_k, ].
.msRowDiff <- function(Y, j, r) {
  Y[j, , drop = FALSE] - Y[r, , drop = FALSE]
}

# .msRankOne(U, V): column k is as.vector(outer(U[, k], V[, k])), the
# column-major vectorization of the outer product (the order in which a
# matrix-valued derivative was stored in the Jacobian by J[, k] <- D).
.msRankOne <- function(U, V) {
  U[rep(seq_len(nrow(U)), nrow(V)), , drop = FALSE] *
    V[rep(seq_len(nrow(V)), each = nrow(U)), , drop = FALSE]
}

# Binary powering with an optional directional derivative.
.msPower <- function(A, k, E = NULL) {
  B <- diag(nrow(A))
  D <- B * 0
  while (k > 0) {
    if (k %% 2) {
      if (!is.null(E)) D <- D %*% A + B %*% E
      B <- B %*% A
    }
    k <- floor(k / 2)
    if (k > 0) {
      if (!is.null(E)) E <- E %*% A + A %*% E
      A <- A %*% A
    }
  }
  if (is.null(E)) B else D
}

#' Analytical parameter sensitivity of Markov chains
#'
#' @param object A markovchain or ctmc.
#' @param statistic One of the names in Details.
#' @param horizon Nonnegative number of steps (integer) or elapsed time.
#' @param rewards Finite state rewards or reward rates in state order or named by state.
#' @param discount DTMC discount factor in [0,1) or positive CTMC discount rate.
#' @param structuralZeros Logical matrix in source-by-destination order. By default
#'   all zeros are fixed. FALSE at a zero permits a one-sided perturbation.
#' @param reference Optional DTMC balancing destination per row, as state names.
#' @param ... Arguments passed to markovSensitivity.
#' @details
#' For a DTMC, increase a free probability and decrease the reference in
#' its row equally. The default is the diagonal if positive, otherwise
#' the largest probability (ties in state order). Choose another positive
#' reference to expose its derivative. For a CTMC increase an off-diagonal
#' rate and decrease the diagonal. Absorption statistics fix absorbing rows.
#' This measures model parameter sensitivity, unrelated to differential privacy.
#'
#' steadyStates requires a unique stationary law. meanFirstPassageTime
#' (zero diagonal), kemenyConstant and entropyRate require irreducibility.
#' Entropy uses bits per step or CTMC path entropy per unit time relative
#' to counting measure on jump destinations and Lebesgue measure on ordered
#' jump times. Its value depends on time units. Opening a zero edge has
#' no finite entropy derivative.
#'
#' meanAbsorptionTime, absorptionProbabilities, expectedAbsorptionReward
#' and occupationTime without a horizon are evaluated before absorption,
#' starting in transient states. transitionProbabilities uses the specified
#' horizon. occupationTime counts [0,horizon). expectedRewards includes
#' both endpoints in discrete time, matching the package function.
#' discountedOccupationTime defaults to an infinite horizon. A finite
#' horizon uses the same interval as occupationTime.
#'
#' @return markovSensitivity returns a list containing value, jacobian
#' (outputs in column-major order by free parameter), parameters and
#' diagnostics including reducibility, boundary flags and reciprocal
#' condition estimates for linear systems (row-scaled for CTMC absorption). markovElasticity returns the
#' Jacobian scaled by parameter over output (NA for zero outputs).
#' markovConditionNumber returns the maximum absolute row sum of that
#' matrix, the worst relative componentwise amplification (NA if any
#' output is zero). All are local and depend on the chosen coordinates.
#' This is the componentwise relative condition number in the infinity
#' norm for these coordinates. It differs from the norm-wise perturbation
#' bounds compared by Cho and Meyer (2001).
#' @section Derivation:
#' Write L = I - P or -Q and let E be the row-balanced perturbation of P or Q.
#' For a unique stationary law, let H be the inverse of L plus the matrix
#' with every entry 1/n. Then H times the ones vector is the ones vector.
#' Left multiplication of H by the uniform law gives the stationary law p.
#' Differentiating the inverse gives dH = H E H and dp = p E H.
#' Subtracting column j of H from its j-th diagonal entry and dividing by
#' p at j solves the hitting equations with target j and zero boundary value.
#' Apply the quotient rule for the derivative. Weighting by p and summing
#' over targets gives trace(H) - 1, hence derivative trace(H E H).
#'
#' For transient indices T and absorbing indices B, solve L_TT X = F.
#' F is the identity for occupation, ones for time, transient rewards for
#' reward, or the block of transitions from T to B for probabilities.
#' Implicit differentiation gives dX = inverse(L_TT) (E_TT X + dF), where
#' dF is E_TB for probabilities and zero otherwise. The same inverse rule
#' gives dN = N E N for N = inverse(discount I - Q), and discount N E N
#' for N = inverse(I - discount P).
#'
#' For transition probabilities differentiate powers by repeated squaring
#' and the product rule. For continuous time the upper right block of the
#' exponential of a block triangular matrix with tQ on both diagonal
#' blocks and tE above them is the Frechet derivative. To integrate first,
#' augment Q with identity above a zero diagonal block. For discrete sums
#' augment P with identity above an identity block. Multiply by rewards
#' for the expected cumulative reward.
#'
#' With natural logs and zero terms omitted, local entropy h is the row
#' sum of -P log P or the off-diagonal sum of Q (1 - log Q), using
#' entrywise products. The latter follows from the jump log likelihood
#' (sum of log rates minus integrated exit rate). Differentiate p h by
#' the product rule and divide by log(2). In discrete time the extra
#' derivative term vanishes because E has zero row sums.
#' @references
#' Cho, G. E. and Meyer, C. D. (2001). Comparison of perturbation bounds
#' for the stationary distribution of a Markov chain. Linear Algebra and
#' its Applications, 335, 137-150.
#'
#' Kirkland, S. (2003). Conditioning properties of the stationary
#' distribution for a Markov chain. Electronic Journal of Linear Algebra,
#' 10, 1-15.
#'
#' Caswell, H. (2019). Sensitivity Analysis: Matrix Methods in Demography
#' and Ecology. Springer.
#'
#' Schweitzer, P. J. (1968). Perturbation theory and finite Markov chains.
#' Journal of Applied Probability, 5, 401-413. \doi{10.2307/3212261}.
#'
#' Al-Mohy, A. H. and Higham, N. J. (2009). Computing the Frechet derivative
#' of the matrix exponential, with an application to condition number
#' estimation. SIAM Journal on Matrix Analysis and Applications.
#' \doi{10.1137/080716426}.
#' @examples
#' x <- new("markovchain", states = c("A","B"), byrow = TRUE,
#'          transitionMatrix = matrix(c(.8,.2,.3,.7), 2, byrow = TRUE))
#' markovSensitivity(x)
#' markovElasticity(x, "kemenyConstant")
#' markovConditionNumber(x)
#' @export
markovSensitivity <- function(object, statistic = "steadyStates", horizon = NULL,
                              rewards = NULL, discount = NULL, structuralZeros = NULL,
                              reference = NULL) {
  ct <- is(object, "ctmc")
  if (!ct && !is(object, "markovchain")) stop("Expected a markovchain or ctmc")
  A <- if (ct) object@generator else object@transitionMatrix
  if (!object@byrow) A <- t(A)
  s <- object@states
  n <- length(s)
  dimnames(A) <- list(s, s)
  I <- diag(n)
  L <- if (ct) -A else I - A
  if (any(!is.finite(A)) || any(A[I == 0 | !ct] < 0) ||
      any(abs(rowSums(L)) > 1e-10 * pmax(1, rowSums(abs(A)))))
    stop("Invalid transition matrix or generator")
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!is.character(statistic) || length(statistic) != 1L || is.na(statistic))
    stop("Specify one statistic name")
  absorb <- statistic %in% c("meanAbsorptionTime", "absorptionProbabilities",
                             "expectedAbsorptionReward") ||
    (statistic == "occupationTime" && is.null(horizon))
  fixed <- if (is.null(structuralZeros)) A == 0 else structuralZeros
  if (!is.matrix(fixed) || !is.logical(fixed) || !identical(dim(fixed), dim(A)) ||
      anyNA(fixed) || any(A[fixed] != 0)) stop("Invalid structuralZeros mask")
  ref <- seq_len(n)
  if (!is.null(reference)) {
    ref <- match(reference, s)
    if (ct || length(ref) != n || anyNA(ref) || any(A[cbind(seq_len(n), ref)] <= 0))
      stop("Invalid DTMC reference")
  } else if (!ct) {
    zero <- diag(A) == 0
    ref[zero] <- max.col(A, ties.method = "first")[zero]
  }
  off <- A > 0 & I == 0
  absorbing <- rowSums(off) == 0
  if (absorb) fixed[absorbing, ] <- TRUE
  free <- which(!fixed & col(A) != ref)
  i <- row(A)[free]
  j <- col(A)[free]
  pars <- data.frame(from = s[i], to = s[j], reference = s[ref[i]],
                     value = A[free], boundary = A[free] == 0)
  graph <- igraph::graph_from_adjacency_matrix(off * 1, mode = "directed")
  reducible <- !igraph::is_connected(graph, mode = "strong")
  rc <- NULL
  # Each inverse here is itself an occupation or fundamental matrix,
  # reused for every direction. No solves inside the Jacobian loop.
  fundamental <- function(B) {
    rc <<- rcond(B)
    if (!is.finite(rc) || rc <= .Machine$double.eps)
      stop("Singular or numerically singular system; check closed classes")
    if (rc < sqrt(.Machine$double.eps) || max(abs(B)) < sqrt(.Machine$double.eps))
      warning("Nearly singular system; sensitivities may be unreliable")
    solve(B)
  }
  reward <- function() {
    if (!is.numeric(rewards) || !is.null(dim(rewards)) || length(rewards) != n ||
        any(!is.finite(rewards))) stop("Supply one finite reward per state")
    if (is.null(names(rewards))) return(rewards)
    if (!setequal(names(rewards), s)) stop("Invalid reward names")
    rewards[s]
  }
  rows <- cols <- s
  # r: the reference state of the row of each free parameter (see .msRankOne)
  r <- ref[i]
  # jacobian: when the statistic allows it, a function that returns all the
  # columns of the Jacobian at once by the rank-one formulas; otherwise NULL,
  # and the columns are computed one at a time with derivative(E).
  jacobian <- NULL
  discounted <- statistic == "discountedOccupationTime"
  if (discounted && (!scalar(discount) ||
      (if (ct) discount <= 0 else discount < 0 || discount >= 1)))
    stop("Invalid discount")
  if (absorb) {
    a <- which(absorbing)
    b <- which(!absorbing)
    if (!length(a) || !length(b)) stop("Need absorbing and transient states")
    reach <- absorbing
    repeat {
      nextReach <- reach | rowSums(off[, reach, drop = FALSE]) > 0
      if (all(nextReach == reach)) break
      reach <- nextReach
    }
    if (!all(reach)) stop("Singular system: a closed class cannot reach absorption")
    rows <- cols <- s[b]
    B <- L[b, b, drop = FALSE]
    # Scale each CTMC row by its exit rate before checking conditioning.
    # Invert the embedded-chain system, then restore the holding times.
    N <- if (ct) {
      rates <- diag(B)
      sweep(fundamental(B / rates), 2, rates, "/")
    } else fundamental(B)
    prob <- statistic == "absorptionProbabilities"
    if (prob) cols <- s[a]
    rhs <- switch(statistic, meanAbsorptionTime = rep(1, length(b)),
                  expectedAbsorptionReward = reward()[b],
                  absorptionProbabilities = A[b, a, drop = FALSE], diag(length(b)))
    value <- N %*% rhs
    if (is.null(dim(rhs))) value <- as.vector(value)
    derivative <- function(E) {
      dr <- if (prob) E[b, a, drop = FALSE] else 0
      N %*% (E[b, b, drop = FALSE] %*% value + dr)
    }
    # E[b, b] %*% value + dr is zero except in the row of state i, where it
    # is F[j, ] - F[r, ] with F the value on the transient states and, for
    # absorption probabilities, the identity on the absorbing ones (the term
    # dr). (Absorbing rows are fixed, so i is always transient.)
    jacobian <- function() {
      F <- matrix(0, n, NCOL(value))
      F[b, ] <- value
      if (prob) F[a, ] <- diag(length(a))
      .msRankOne(N[, match(i, b), drop = FALSE], t(.msRowDiff(F, j, r)))
    }
  } else if (discounted && (is.null(horizon) || identical(horizon, Inf))) {
    scale <- if (ct) 1 else discount
    value <- fundamental(if (ct) discount * I - A else I - discount * A)
    derivative <- function(E) scale * value %*% E %*% value
    # scale * value[, i] (value[j, ] - value[r, ])'
    jacobian <- function()
      .msRankOne(scale * value[, i, drop = FALSE], t(.msRowDiff(value, j, r)))
  } else if (discounted || statistic %in% c("transitionProbabilities", "occupationTime", "expectedRewards")) {
    if (!scalar(horizon) || horizon < 0 || (!ct && (horizon %% 1 != 0 || horizon >= 2^53)))
      stop("Invalid horizon")
    integral <- statistic != "transitionProbabilities"
    if (!ct && statistic == "expectedRewards") horizon <- horizon + 1
    if (discounted) A <- if (ct) A - discount * I else discount * A
    Z <- 0 * I
    M <- if (integral) rbind(cbind(A, I), cbind(Z, if (ct) Z else I)) else A
    idx <- seq_len(n)
    dest <- if (integral) n + idx else idx
    if (statistic == "expectedRewards") r <- reward()
    project <- function(B) {
      X <- B[idx, dest, drop = FALSE]
      if (statistic == "expectedRewards") as.vector(X %*% r) else X
    }
    value <- project(if (ct) expm::expm(horizon * M) else .msPower(M, horizon))
    derivative <- function(E) {
      if (discounted && !ct) E <- discount * E
      if (integral) E <- rbind(cbind(E, Z), cbind(Z, Z))
      if (!ct) return(project(.msPower(M, horizon, E)))
      block <- rbind(cbind(M, E), cbind(M * 0, M))
      k <- seq_len(nrow(M))
      project(expm::expm(horizon * block)[k, nrow(M) + k, drop = FALSE])
    }
  } else {
    if (!statistic %in% c("steadyStates", "meanFirstPassageTime", "entropyRate",
                          "kemenyConstant")) stop("Unknown statistic")
    if (reducible && statistic != "steadyStates") stop("Requires an irreducible chain")
    # For a CTMC the generator is first divided by its largest exit rate q, so
    # that the result does not depend on the time unit: (L / q + 11'/n)^{-1} / q
    # has column means p / q and trace K + 1 / q, K being Kemeny's constant.
    # (q = 1 if no state is ever left: a single state, or a singular system)
    q <- if (ct && any(diag(L) > 0)) max(diag(L)) else 1
    H <- fundamental(L / q + 1 / n)
    p <- colMeans(H)
    excess <- sum(diag(H)) - 1
    H <- H / q
    dp <- function(E) as.vector(p %*% E %*% H)
    # dH: one row per parameter, H[j, ] - H[r, ]; then the derivative of the
    # stationary distribution along E_k is p E_k H = p[i_k] dH[k, ].
    dH <- .msRowDiff(H, j, r)
    dpAll <- dH * p[i]
    if (statistic == "steadyStates") {
      value <- p
      derivative <- dp
      jacobian <- function() t(dpAll)
    } else if (statistic == "entropyRate") {
      if (any(pars$boundary)) stop("Entropy is not differentiable at a sampling zero")
      logA <- I * 0
      pos <- A > 0
      logA[pos] <- log(A[pos])
      h <- rowSums(A * (ct * pos - logA)) / log(2)
      value <- sum(p * h)
      derivative <- function(E) sum(dp(E) * h) - sum(p * rowSums(E * logA)) / log(2)
      # sum(p * rowSums(E_k * logA)) = p[i] (logA[i, j] - logA[i, r])
      jacobian <- function()
        matrix(as.vector(dpAll %*% h) -
                 p[i] * (logA[cbind(i, j)] - logA[cbind(i, r)]) / log(2), nrow = 1L)
    } else if (statistic == "kemenyConstant") {
      value <- excess / q
      derivative <- function(E) sum(diag(H %*% E %*% H))
      # trace(H E_k H) = (H H)[j, i] - (H H)[r, i]
      jacobian <- function() {
        H2 <- H %*% H
        matrix(H2[cbind(j, i)] - H2[cbind(r, i)], nrow = 1L)
      }
    } else {
      hitting <- function(X) sweep(-X, 2, diag(X), "+")
      value <- sweep(hitting(H), 2, p, "/")
      derivative <- function(E)
        sweep(hitting(H %*% E %*% H) - sweep(value, 2, dp(E), "*"), 2, p, "/")
      # With X = H E_k H = H[, i] d' (d = dH[k, ]), hitting(X)[a, c] =
      # X[c, c] - X[a, c] = d[c] (H[c, i] - H[a, i]), and dp(E_k) = p[i] d,
      # so the derivative is d[c] / p[c] (H[c, i] - H[a, i] - p[i] value[a, c]).
      # This costs O(n^2) per parameter instead of O(n^3).
      jacobian <- function() {
        out <- matrix(0, n * n, length(free))
        for (k in seq_along(free)) {
          h <- H[, i[k]]
          G <- -outer(h, rep(1, n)) + rep(h, each = n) - p[i[k]] * value
          out[, k] <- as.vector(sweep(G, 2, dH[k, ] / p, "*"))
        }
        out
      }
    }
  }
  if (is.matrix(value)) {
    dimnames(value) <- list(rows, cols)
    labels <- names(.flattenMatrix(value))
  } else if (statistic %in% c("entropyRate", "kemenyConstant")) {
    labels <- statistic
  } else {
    names(value) <- labels <- rows
  }
  J <- matrix(0, length(value), length(free),
              dimnames = list(labels, if (length(free)) paste(s[i], s[j], sep = "->")))
  # The option markovchain.sensitivityLoop (internal, used by the tests)
  # forces the former column-by-column computation, to check that the
  # rank-one formulas give the same Jacobian.
  if (length(free) && !is.null(jacobian) &&
      !isTRUE(getOption("markovchain.sensitivityLoop", FALSE))) {
    J[] <- jacobian()
  } else {
    for (k in seq_along(free)) {
      E <- I * 0
      E[i[k], c(j[k], ref[i[k]])] <- c(1, -1)
      J[, k] <- derivative(E)
    }
  }
  if (any(!is.finite(J)) || any(!is.finite(value))) stop("Non-finite sensitivity result")
  list(value = value, jacobian = J, parameters = pars,
       diagnostics = list(reducible = reducible, rcond = rc, boundary = pars$boundary))
}

#' @rdname markovSensitivity
#' @export
markovElasticity <- function(object, statistic = "steadyStates", ...) {
  x <- markovSensitivity(object, statistic, ...)
  y <- as.numeric(x$value)
  y[y == 0] <- NA_real_
  if (!ncol(x$jacobian)) return(x$jacobian)
  sweep(x$jacobian, 2, x$parameters$value, "*") / y
}

#' @rdname markovSensitivity
#' @export
markovConditionNumber <- function(object, statistic = "steadyStates", ...) {
  max(rowSums(abs(markovElasticity(object, statistic, ...))))
}
