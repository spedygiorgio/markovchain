#' @title Continuous time Markov chain class
#' @name ctmc-class
#' @aliases dim,ctmc-method
#' @aliases initialize,ctmc_method
#' @aliases states,ctmc-method
#' @aliases steadyStates,ctmc-method
#' @aliases plot,ctmc,missing-method
#' @aliases show,ctmc-method
#' @aliases summary,ctmc-method
#' @description The S4 class of continuous time Markov chains, described by
#'   their generator (rate) matrix.
#' 
#' @slot states Names of the states, equal to the row and column names of the
#'   generator.
#' @slot byrow Logical: are the rates out of each state in its row (rows sum
#'   to zero) or in its column?
#' @slot generator The square generator matrix: non-negative off-diagonal
#'   rates, with rows (or columns) summing to zero.
#' @slot name Optional name of the chain.
#' 
#' @section Methods:
#' 
#' \describe{
#' \item{dim}{\code{signature(x = "ctmc")}: method to get the size} 
#' \item{initialize}{\code{signature(.Object = "ctmc")}: initialize
#'   method }
#' \item{states}{\code{signature(object = "ctmc")}: states method. }
#' \item{steadyStates}{\code{signature(object = "ctmc")}: method to get the
#'   steady state vector. For an irreducible birth-death process (a generator
#'   that is non-zero only on the three central diagonals, with positive
#'   rates between adjacent states) it is computed in closed form from the
#'   detailed balance equations, see \code{\link{birthDeathCTMC}}. If the only
#'   closed class is an absorbing state, all the mass is on it. With several
#'   closed classes the stationary distribution is not unique, and the result
#'   is \code{NULL} with a warning. } 
#' \item{plot}{\code{signature(x = "ctmc", y = "missing")}: plot method 
#'   for \code{ctmc} objects }
#' \item{show}{\code{signature(object = "ctmc")}: prints the name, the
#'   states and the generator. }
#' \item{summary}{\code{signature(object = "ctmc")}: prints and returns
#'   (invisibly, as a list) the recurrent and transient classes, whether the
#'   chain is irreducible, its absorbing states and, when they exist, the
#'   stationary distribution (irreducible chains) or the expected times to
#'   absorption. The classes are those of the embedded jump chain. }
#' }
#' 
#' @references
#' Introduction to Stochastic Processes with Applications in the Biosciences
#' (2013), David F. Anderson, University of Wisconsin at Madison. Sai Bhargav
#' Yalamanchi, Giorgio Spedicato
#' 
#' @note The validity method checks that the rows (or columns) of the
#'   generator sum to zero, rounded to the fifth decimal. If the generator has
#'   no state names, the states are named "s1", "s2", ...
#' @seealso \code{\link{generatorToTransitionMatrix}},\code{\link{rctmc}}
#'
#' @examples
#' energyStates <- c("sigma", "sigma_star")
#' byRow <- TRUE
#' gen <- matrix(data = c(-3, 3,
#'                        1, -1), nrow = 2,
#'               byrow = byRow, dimnames = list(energyStates, energyStates))
#' molecularCTMC <- new("ctmc", states = energyStates, 
#'                      byrow = byRow, generator = gen, 
#'                      name = "Molecular Transition Model")
#' steadyStates(molecularCTMC)
#' \donttest{plot(molecularCTMC)}
#' 
#' @keywords classes
#' 
#' @export
# S4 class 'ctmc' = continuous time Markov chain. It is described by a GENERATOR matrix Q
# (off-diagonal entries = jump rates, diagonal = minus the total rate of leaving the state,
# so every row sums to zero), instead of a matrix of probabilities.
setClass("ctmc",
         slots = list(states = "character",
                      byrow = "logical",
                      generator = "matrix",
                      name = "character"),
         prototype = list(
           states = c("a", "b"),
           byrow = TRUE,
           generator = matrix(data = c(-1, 1, 1, -1), byrow = TRUE, nrow = 2,
                              dimnames = list(c("a", "b"), c("a", "b"))),
           name = "Unnamed CTMC")
)

# initialize() is called by new(): it fills in default values for the missing arguments and
# repairs the dimension names before the object is built.
setMethod("initialize",
          signature(.Object = "ctmc"),
          function (.Object, states, byrow, generator,name,...) {
            # put the standard markovchain 
            if(missing(generator)) generator=matrix(data=c(-1, 1, 1, -1), #create a naive matrix
                                                    nrow=2,
                                                    byrow=TRUE, 
                                                    dimnames=list(c("a", "b"), c("a", "b"))
            )
            
            # check names of transition matrix, filling in missing/inconsistent
            # row or column names and resolving the states vector accordingly
            # Shared helper (utils.R): makes row names, column names and states consistent.
            filled <- .fillDimNames(generator, if (missing(states)) NULL else states)
            generator <- filled$matrix
            states <- filled$states
            if(missing(byrow)) byrow=TRUE #set byrow as true by default
            if(missing(name)) name="Unnamed Markov chain"  #generic name to the object
            callNextMethod(.Object, states = states, byrow = byrow, generator=generator,name=name,...)
          }
)

# Accessors: states(x) returns the state names, dim(x) the number of states.
#returns states of the ctmc
setMethod("states", "ctmc", 
          function(object) {
            out <- object@states
            return(out)
          }
)

#returns states of the ctmc
setMethod("dim", "ctmc", 
          function(x) {
            out <- nrow(x@generator)
            return(out)
          }
)

# Validity: runs every time an object is created and returns TRUE or an error message.
# Here it checks that the matrix is a generator (rows, or columns, sum to 0), is square and
# that its names match the states.
setValidity("ctmc",
            function(object) {
              check<-NULL
              # performs a set of check whose results are saved in check
              if (!.isGenRcpp(object@generator)) check <- "Error! Not a generator matrix" 
              # The sums must be zero up to 5e-6, or up to the rounding error of the sum when
              # the rates are very large.
              sumsOf <- if (object@byrow) rowSums else colSums
              sums <- abs(sumsOf(object@generator))
              if (!all(sums <= pmax(5e-6, 1e-12 * sumsOf(abs(object@generator))))) {
                check <- if (object@byrow) "Error! Row sums not equal to zero" else "Error! Col sums not equal to zero"
              }
              if (nrow(object@generator)!=ncol(object@generator)) check <- "Error! Not squared matrix" #check if squalre matrix
              if (!setequal(colnames(object@generator),object@states)) check <- "Error! Colnames <> states" #checks if 
              if (!setequal(rownames(object@generator),object@states)) check <- "Error! Rownames <> states"
              # When the rates are small, 5e-6 can be a large part of them. Such a generator is
              # accepted (it can come from a table with few decimals), with a warning.
              if (is.null(check)) {
                largest <- max(abs(object@generator))
                if (largest < 5e-3 && any(sums > 1e-3 * largest)) {
                  warning("the ", if (object@byrow) "rows" else "columns", " of the generator sum to zero ",
                          "only up to ", signif(max(sums), 2), ", more than 0.1% of its largest rate (",
                          signif(largest, 2), "). If the rates were rounded, set the diagonal to minus ",
                          "the sum of the other rates.", call. = FALSE)
                }
              }
              if ( is.null(check) ) return(TRUE) else return(check)
            }
)

# Finds the eigenvector of the eigenvalue 1 of a matrix. For a stochastic matrix this eigenvector is
# proportional to the stationary distribution. Returns NULL (with a warning) if there is not exactly
# one such eigenvalue, or if the vector is complex.
.ctmcEigen<-function(matr, transpose=TRUE)
{
  # Function to extract eigenvalues, core of get steady states 
  #
  # Args:
  # matr: the matrix to extract
  # transpose:  boolean indicating whether the matrx shall be transpose
  #
  # Results:
  # a matrix / vector
  # Row-stochastic matrices need the transpose: the stationary distribution is a LEFT eigenvector.
  if (transpose) tMatr <- t(matr) else tMatr <- matr #trasposing
  eigenResults <- eigen(x=tMatr,symmetric=FALSE) #perform the eigenvalue extraction
  # Pick the eigenvalues equal to 1 (rounded to 3 digits to absorb numerical noise).
  onesIndex <- which(round(eigenResults$values,3)==1) #takes the one eigenvalue
  #do the following: 1:get eigenvectors whose eigenvalues==1
  #2: normalize
  # Exactly one eigenvalue 1 is required (irreducible embedded chain); otherwise give up with NULL.
  if (length(onesIndex)==0) {
    warning("No eigenvalue = 1 found - the embedded Markov Chain must be irreducible, recurrent")
    return(NULL)
  }
  if(length(onesIndex) > 1){
    warning("Eigenvalue = 1 multiplicity > 1! - the embedded Markov Chain must be irreducible, recurrent")
    return(NULL)
  }
  # The eigenvector must be real (the stationary vector of a stochastic matrix is);
  # a row when the chain is stored by rows, a column otherwise. eigen() of a
  # non-symmetric matrix returns complex vectors, so the (zero) imaginary part is
  # dropped once checked.
  if (transpose)
  {
    eigenTake <- as.matrix(t(eigenResults$vectors[,onesIndex])) 
    if(rowSums(Im(eigenTake)) != 0){
      warning("Eigenvector corresponding to largest eigenvalue has a non-zero imaginary part - the embedded Markov Chain must be irreducible, recurrent")
      return(NULL)
    }
    out <- Re(eigenTake)
  } else {
    eigenTake <- as.matrix(eigenResults$vectors[,onesIndex]) 
    if(colSums(Im(eigenTake)) != 0){
      warning("Eigenvector corresponding to largest eigenvalue has a non-zero imaginary part - the embedded Markov Chain must be irreducible, recurrent")
      return(NULL)
    }
    out <- Re(eigenTake)
  }
  return(out)
}

# Stationary distribution of an irreducible birth-death generator, from the detailed balance
# equations pi[k+1] lambda[k] ... : pi[k+1] = pi[k] * lambda[k] / mu[k]. Computed on the log scale
# and normalised at the end, so that long chains (thousands of states) neither overflow nor
# underflow. lambda[k] > 0 is the rate k -> k+1, mu[k] > 0 the rate k+1 -> k.
.birthDeathStationary <- function(lambda, mu) {
  logPi <- c(0, cumsum(log(lambda) - log(mu)))
  pi <- exp(logPi - max(logPi))
  pi / sum(pi)
}

# If the generator Q (stored by rows) is that of an irreducible birth-death process (tridiagonal,
# with every rate between adjacent states positive), returns its birth rates (superdiagonal) and
# death rates (subdiagonal); otherwise NULL.
.birthDeathRates <- function(Q) {
  n <- nrow(Q)
  if (n < 2) return(NULL)
  lambda <- Q[cbind(1:(n - 1), 2:n)]
  mu <- Q[cbind(2:n, 1:(n - 1))]
  if (any(!is.finite(lambda)) || any(!is.finite(mu)) || any(lambda <= 0) || any(mu <= 0)) {
    return(NULL)
  }
  if (n > 2 && any(Q[abs(row(Q) - col(Q)) > 1] != 0)) return(NULL)
  list(lambda = lambda, mu = mu)
}

# Steady state of a ctmc: (1) take the embedded jump chain (the discrete chain that records only the
# visited states), (2) find its stationary vector, (3) divide each entry by the rate of leaving the
# state (the longer a chain stays in a state, the more weight that state has) and renormalise.
setMethod("steadyStates", "ctmc", 
          function(object) {
            # Irreducible birth-death processes (tridiagonal generators): closed form from the
            # detailed balance equations, instead of the eigenvector of the embedded chain.
            Q <- if (object@byrow) object@generator else t(object@generator)
            bd <- .birthDeathRates(Q)
            if (!is.null(bd)) {
              pi <- .birthDeathStationary(bd$lambda, bd$mu)
              if (object@byrow) {
                return(matrix(pi, nrow = 1, dimnames = list(NULL, object@states)))
              }
              return(matrix(pi, ncol = 1, dimnames = list(object@states, NULL)))
            }
            # (1) embedded jump chain; (2) its stationary vector (rows or columns by byrow)
            transposeYN <- object@byrow
            transMatr <- generatorToTransitionMatrix(object@generator, byrow = object@byrow)
            out<-.ctmcEigen(matr=transMatr, transpose=transposeYN) 
            if(is.null(out)) {
              warning("Warning! No steady state")
              return(NULL)
            }
            if (transposeYN) { 
              colnames(out) <- object@states
            } else {
              rownames(out) <- object@states
            }
            # With a single closed class that is one absorbing state, all the mass is on it (its
            # exit rate is zero, so step (3) would divide by zero). With more closed classes the
            # embedded chain has several unit eigenvalues and the result above is already NULL.
            absorbing <- diag(object@generator) == 0
            if (any(absorbing)) {
              out[] <- as.numeric(absorbing)
              return(out)
            }
            # (3) divide by the exit rate of each state (diag of the generator is minus the rate)
            # and renormalise to a probability vector
            out <- - out / diag(object@generator)
            if (transposeYN) {
              out <- out / rowSums(out)
            }
            else{
              out <- out / colSums(out)
            }
            return(out)
          }
)



# Builds an igraph graph from the generator, for plotting (weights are multiplied by 100 to keep
# the digits when igraph rounds them).
# internal function for plotting ctmc object using igraph
.getNetctmc <- function(object, round = FALSE) {
  # function to get the graph adjacency object to plot and export to igraph
  #
  # Args: 
  # object: a ctmc object
  # round: boolean to round
  #
  # Returns:
  #
  # a graph adjacency
  
  # The graph has an edge i -> j for every positive rate. The generator is
  # taken by rows (transposed if stored by columns), and its diagonal, the
  # negative total exit rates, is left out: as self-loops with negative
  # weights it only made igraph warn and drop all the weights in the layout.
  generator <- if (object@byrow) object@generator else t(object@generator)
  diag(generator) <- 0
  matr <- generator * 100
  if (round) {
    matr <- round(matr, 2)
  }
  
  net <- igraph::graph_from_adjacency_matrix(adjmatrix = matr, weighted = TRUE, mode = "directed")
  return(net)
}


# plot(): the package argument chooses the drawing library; if the chosen one is not installed
# we fall back on igraph, which is always available.
setMethod("plot",signature(x="ctmc",y="missing"),
          function(x,y,package = "igraph",...){
            switch(package,
                   diagram = {
                     if (requireNamespace("diagram", quietly = TRUE)) {
                       .plotdiagram(object = x, ...)
                     } else {
                       netMc <- .getNetctmc(object = x, round = TRUE)
                       edgeLabel <- round(E(netMc)$weight / 100, 2)
                       plot.igraph(x = netMc, edge.label = edgeLabel, ...)
                     }
                   },
                   
                   DiagrammeR = {
                     if (requireNamespace("DiagrammeR", quietly = TRUE)) {
                       .plotDiagrammeR(object = x, ...)
                     } else {
                       netMc <- .getNetctmc(object = x, round = TRUE)
                       edgeLabel <- round(E(netMc)$weight / 100, 2)
                       plot.igraph(x = netMc, edge.label = edgeLabel, ...)
                     }
                   },
                   {
                     netMc <- .getNetctmc(object = x,round = TRUE)
                     edgeLabel <- round(E(netMc)$weight / 100, 2)
                     plot.igraph(x = netMc, edge.label = edgeLabel, ...)
                   })
          }
          )


# 'ictmc' = imprecise CTMC: a generator Q whose rates may vary within the interval given in `range`.

#' An S4 class for representing Imprecise Continuous Time Markovchains
#' 
#' @slot states a vector of states present in the ICTMC model
#' @slot Q matrix representing the generator demonstrated in the form of variables
#' @slot range a matrix that stores values of range of variables
#' @slot name name given to ICTMC
#' 
ictmc <- setClass("ictmc",
                  slots = list(states = "character", Q = "matrix",
                               range = "matrix", name = "character")
                  )




# Default values of the arguments, as for the ctmc class.
setMethod("initialize",
          signature(.Object = "ictmc"),
          function (.Object, states, Q, range, name, ...) {
            
            
            if(missing(Q)) Q=matrix(data=c(-1, 1, 1, -1), #create a naive matrix
                                                    nrow=2,
                                                    byrow=TRUE, 
                                                    dimnames=list(c("n", "y"), c("n", "y"))
            )
            
            
            if(missing(range)) range = matrix(c(1/52, 3/52, 1/2, 2),
                                              nrow = 2,
                                              byrow = 2)
            #if all names are missing it initializes them to "1", "2",...
            filled <- .fillDimNames(Q, if (missing(states)) NULL else states)
            Q <- filled$matrix
            states <- filled$states
            
            if(missing(name)) name="Unnamed imprecise CTMC"  #generic name to the object
            callNextMethod(.Object, states = states, Q = Q, range=range,name=name,...)
          }
          
)




# Validity of an ictmc: Q must be a generator and each interval [low, high] must be well ordered
# and not negative.
setValidity("ictmc",
            function(object) {
              check<-NULL
              # performs a set of check whose results are saved in check
              if (!.isGenRcpp(object@Q)) check <- "Error! Not a generator matrix" 
              if(any(round(rowSums(object@Q),5)!=0)) check <- "Error! Row sums not equal to zero"
              if ( nrow(object@Q) != ncol(object@Q )) check <- "Error! Not squared matrix" #check if square matrix
              if ( !setequal(colnames(object@Q),object@states )) check <- "Error! Colnames <> states" 
              if ( !setequal(rownames(object@Q),object@states )) check <- "Error! Rownames <> states"
              
              
              if(nrow(object@range) != nrow(object@Q) && ncol(object@range) != 2) check <- "Error! dimension of range matrix not correct."
              for(i in 1:nrow(object@Q)){
                if( object@range[i,1] > object@range[i,2] ){
                  check <- "Error, improper values set in range matrix."
                }
                  
              }
              if(min(object@range) < 0){
                check <- "Error, values in the range matrix should be greater than zero."
              }
              
              
              if ( is.null(check) ) return(TRUE) else return(check)
            }
)






