#' State reward moments until absorption
#'
#' Compute raw moments and joint variability of accumulated state rewards
#' for finite absorbing chains. Rewards may be signed.
#'
#' @param object A `markovchain` or `ctmc`, with either matrix orientation.
#' @param rewards Numeric vector or matrix with one row per state and one
#'   column per process. Supply all states in chain order or name the states.
#'   Entries are payments per visit (discrete) or rates per time unit
#'   (continuous). A square matrix still denotes separate processes.
#'   Transition payments and terminal lump sums are unsupported.
#' @param k Nonnegative integer orders, returned in the requested order.
#' @param initial State names (default all transient states), a probability
#'   vector over all states, or a matrix of distributions by row. Name the
#'   probabilities or supply them in chain order.
#' @param discount For a DTMC, a factor in `[0, 1)` applied as `discount^n`
#'   at step n. Zero retains only the initial payment. For a CTMC, a finite
#'   nonnegative exponential rate per time unit (zero means no discount).
#'   Use `absorptionRewardMoments()` for undiscounted moments.
#' @return Moments are an array indexed by start, order and reward.
#'   Covariance is an array indexed by reward, reward and start.
#'   Variance returns a list of matrices `variance` and `sd` with starts
#'   in rows and processes in columns. Dimensions are retained for singletons.
#' @details
#' Let H be first entry into any absorbing state. All states must be able
#' to reach absorption, even under discounting. An absorbing start earns zero.
#' Order zero is one everywhere. For positive orders absorbing values vanish.
#'
#' In discrete time the initial visit earns its full payment, including
#' on a one-step path. With transient block P and discount factor
#' \eqn{d}, the sum is
#' \eqn{Y=\sum_{n=0}^{H-1} d^n r(X_n)}. Expanding the first payment
#' plus the discounted continuation gives
#' \deqn{(I-d^k P)m_k=r^k+\sum_{h=1}^{k-1}{k\choose h}d^h r^{k-h}(P m_h).}
#' Products of vectors and powers of rewards are componentwise.
#'
#' In continuous time the initial sojourn earns at its state rate.
#' There is no instantaneous payment. For transient generator T,
#' \eqn{Y=\int_0^H e^{-\delta t}r(X_t)dt}. Conditioning on an
#' infinitesimal interval gives
#' \deqn{(k\delta I-T)m_k=k r m_{k-1}.}
#'
#' For two processes with rewards a,b and undiscounted means u,v,
#' expanding their product gives the cross-moment c satisfying
#' \eqn{(I-P)c=ab+a(Pv)+b(Pu)} or \eqn{-Tc=av+bu}.
#' Subtracting the system for uv yields the centered systems used here.
#' For discrete chains the right side is the covariance of u,v at the
#' next state. For continuous chains it is
#' \eqn{\sum_{j\ne i}q_{ij}(u_j-u_i)(v_j-v_i)}.
#' Both include absorbing destinations with zero means. Mixtures add
#' the covariance of conditional means to mean conditional covariance.
#' A QR factorization is shared across processes and unchanged systems.
#' High orders may overflow or lose precision, especially for signed sums.
#' @references van Daalen & Caswell (2017). Lifetime reproductive output:
#' individual stochasticity, variance, and sensitivity analysis.
#' Theoretical Ecology 10, 355-374.
#' @seealso [expectedAbsorptionReward()], [occupationTime()], [phaseTypeMoments()]
#' @examples
#' s <- c("active", "done")
#' P <- matrix(c(.5, .5, 0, 1), 2, byrow = TRUE, dimnames = list(s, s))
#' chain <- new("markovchain", states = s, transitionMatrix = P)
#' # Geometric visit count with mean 2 and second moment 6
#' absorptionRewardMoments(chain, c(1, 0), initial = s)
#' discountedRewardMoments(chain, c(1, 0), discount = .5)
#'
#' # Synthetic hospital episode. Rates are per day, costs in dollars.
#' s <- c("ICU", "ward", "discharged", "death")
#' Q <- matrix(0, 4, 4, dimnames = list(s, s))
#' Q[1, ] <- c(-.5, .4, 0, .1)
#' Q[2, ] <- c(0, -.25, .25, 0)
#' hospital <- new("ctmc", states = s, generator = Q)
#' r <- cbind(cost = c(3000, 800, 0, 0), days = c(1, 1, 0, 0))
#' mix <- c(.25, .75, 0, 0)
#' # ICU starts average 2 ICU days and 0.8 * 4 ward days.
#' # Mean cost is 8560 for ICU starts and 4540 across admissions.
#' absorptionRewardMoments(hospital, r, initial = mix)
#' absorptionRewardVariance(hospital, r, initial = mix)
#' absorptionRewardCovariance(hospital, r, initial = mix)
#' dailyRate <- log1p(.03) / 365  # annual effective interest of 3%
#' discountedRewardMoments(hospital, r, discount = dailyRate, initial = mix)
#' @name absorptionRewardMoments
NULL

.rewardModel <- function(object, rewards, initial) {
  ct <- is(object, "ctmc")
  if (!ct && !is(object, "markovchain")) stop("Expected a markovchain or ctmc")
  s <- object@states
  n <- length(s)
  P <- if (ct) as.matrix(object@generator) else as.matrix(object@transitionMatrix)
  if (!object@byrow) P <- t(P)
  off <- P
  diag(off) <- 0
  absorbing <- rowSums(off > 0) == 0
  reach <- absorbing
  while (!all(reach)) {
    more <- rowSums(off[, reach, drop = FALSE] > 0) > 0 & !reach
    if (!any(more)) stop("Cannot reach absorption from ", paste(s[!reach], collapse = ", "))
    reach[more] <- TRUE
  }

  align <- function(x, label) {
    if (!is.numeric(x) || !is.matrix(x) || nrow(x) != n ||
        !ncol(x) || any(!is.finite(x))) {
      stop(label, " must supply finite numeric values for every state")
    }
    if (is.null(rownames(x))) rownames(x) <- s
    if (!setequal(rownames(x), s)) stop(label, " names must match the states")
    x[s, , drop = FALSE]
  }
  if (is.null(dim(rewards))) rewards <- cbind(reward = rewards)
  R <- align(rewards, "Reward")
  if (is.null(colnames(R))) colnames(R) <- paste0("reward", seq_len(ncol(R)))

  if (is.null(initial)) initial <- s[!absorbing]
  if (is.character(initial) && is.null(dim(initial))) {
    if (any(!initial %in% s)) stop("Unknown initial state")
    W <- diag(n)[match(initial, s), , drop = FALSE]
    rownames(W) <- initial
  } else {
    if (is.null(dim(initial))) initial <- rbind(mixture = initial)
    W <- t(align(t(initial), "Initial probability"))
    if (any(W < 0) || any(abs(rowSums(W) - 1) > 1e-10)) {
      stop("Initial probabilities must be nonnegative and sum to one")
    }
    W <- W / rowSums(W)
    if (is.null(rownames(W))) rownames(W) <- paste0("initial", seq_len(nrow(W)))
  }
  tr <- !absorbing
  list(ct = ct, P = P, tr = tr, S = P[tr, tr, drop = FALSE],
       R = R[tr, , drop = FALSE], W = W)
}

# Factor once per distinct left hand side. Row scaling separates small
# holding rates from numerical rank deficiency.
.rewardSolver <- function(A) {
  scale <- apply(abs(A), 1, max)
  if (any(scale == 0)) stop("Singular reward system")
  f <- base::qr(A / scale, tol = nrow(A) * .Machine$double.eps)
  if (f$rank < nrow(A)) stop("Singular reward system")
  function(rhs) {
    ans <- base::qr.coef(f, rhs / scale)
    if (any(!is.finite(ans))) stop("Reward calculation overflow")
    ans
  }
}

#' @rdname absorptionRewardMoments
#' @export
absorptionRewardMoments <- function(object, rewards, k = 1:2, initial = NULL) {
  .rewardMoments(object, rewards, NULL, k, initial)
}

#' @rdname absorptionRewardMoments
#' @export
discountedRewardMoments <- function(object, rewards, discount, k = 1:2, initial = NULL) {
  if (!is.numeric(discount) || length(discount) != 1L ||
      !is.finite(discount) || discount < 0) stop("Invalid discount")
  if (is(object, "markovchain") && discount >= 1)
    stop("DTMC discount must be in [0, 1)")
  .rewardMoments(object, rewards, discount, k, initial)
}

.rewardMoments <- function(object, rewards, discount, k, initial) {
  if (!is.numeric(k) || !length(k) || any(!is.finite(k)) ||
      any(k < 0 | k != floor(k) | k >= .Machine$integer.max)) {
    stop("k must contain nonnegative integers")
  }
  b <- .rewardModel(object, rewards, initial)
  if (is.null(discount)) discount <- if (b$ct) 0 else 1
  R <- b$R
  S <- b$S
  W <- b$W[, b$tr, drop = FALSE]
  out <- array(1, c(nrow(W), length(k), ncol(R)),
               list(rownames(W), as.character(k), colnames(R)))
  if (!nrow(R)) {
    out[, k > 0, ] <- 0
    return(out)
  }
  I <- diag(nrow(S))
  previous <- matrix(1, nrow(R), ncol(R))
  future <- vector("list", max(k))
  for (j in seq_len(max(k))) {
    if (j == 1 || (if (b$ct) discount > 0 else discount < 1)) {
      A <- if (b$ct) (j * discount) * I - S else I - discount^j * S
      solveOrder <- .rewardSolver(A)
    }
    if (b$ct) {
      rhs <- j * R * previous
    } else {
      rhs <- R^j
      for (h in seq_len(j - 1L)) {
        rhs <- rhs + choose(j, h) * R^(j - h) * future[[h]]
      }
    }
    previous <- solveOrder(rhs)
    if (!b$ct) future[[j]] <- discount^j * (S %*% previous)
    for (i in which(k == j)) out[, i, ] <- W %*% previous
  }
  out
}

#' @rdname absorptionRewardMoments
#' @export
absorptionRewardCovariance <- function(object, rewards, initial = NULL) {
  b <- .rewardModel(object, rewards, initial)
  R <- b$R
  W <- b$W
  p <- ncol(R)
  out <- array(0, c(p, p, nrow(W)), list(colnames(R), colnames(R), rownames(W)))
  if (!nrow(R)) return(out)
  solveSystem <- .rewardSolver(if (b$ct) -b$S else diag(nrow(R)) - b$S)
  mu <- matrix(0, ncol(W), p)
  mu[b$tr, ] <- solveSystem(R)
  # Conditional covariance of the continuation, or CTMC jump variation.
  variation <- function(weights, center) {
    delta <- sweep(mu, 2, center, "-")
    crossprod(delta, weights * delta)
  }
  jumps <- b$P
  if (b$ct) diag(jumps) <- 0
  rhs <- matrix(0, nrow(R), p * p)
  idx <- which(b$tr)
  for (i in seq_along(idx)) {
    a <- idx[i]
    center <- if (b$ct) mu[a, ] else jumps[a, ] %*% mu
    rhs[i, ] <- variation(jumps[a, ], as.numeric(center))
  }
  within <- W[, b$tr, drop = FALSE] %*% solveSystem(rhs)
  for (i in seq_len(nrow(W))) {
    out[, , i] <- matrix(within[i, ], p) +
      variation(W[i, ], as.numeric(W[i, ] %*% mu))
  }
  out
}

#' @rdname absorptionRewardMoments
#' @export
absorptionRewardVariance <- function(object, rewards, initial = NULL) {
  V <- absorptionRewardCovariance(object, rewards, initial)
  p <- dim(V)[1]
  v <- matrix(V, p * p)[seq(1, p * p, by = p + 1), , drop = FALSE]
  dimnames(v) <- dimnames(V)[c(1, 3)]
  list(variance = t(v), sd = sqrt(pmax(t(v), 0)))
}
