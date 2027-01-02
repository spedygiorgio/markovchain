// probabilistic.cpp: C++ code for the structural (graph-based) and probabilistic analysis of a
// discrete-time Markov chain (DTMC):
//   * communicating classes, recurrent/transient states and classes (Tarjan's algorithm);
//   * reachability / accessibility between states and the period of a chain;
//   * first-passage probabilities, expected rewards, steady states, hitting probabilities, etc.
// The functions with the Rcpp export attribute are callable from R; RcppExports.cpp / RcppExports.R
// are generated automatically from them and must not be edited by hand.
// In this file 'P' is the transition matrix. When a chain is stored by column (byrow = FALSE) the
// functions first transpose it, so that the algorithms can always assume 'row i = probabilities of
// leaving state i'.
// [[Rcpp::depends(RcppArmadillo)]]

// RcppArmadillo gives access to both Rcpp types (NumericMatrix, S4, ...) and Armadillo's
// matrix algebra (mat, vec, ...).
#include <RcppArmadillo.h>
#include <math.h>
#include <unordered_set>
#include <string>
#include <algorithm>
#include <stack>
#include <cmath>
#include <queue>
#include <sstream>
#include <iomanip>

using namespace Rcpp;
using namespace std;
using namespace arma;

// Forward declarations: they tell the compiler that these functions exist (they are defined later
// in this file or in utils.cpp) so they can be called before their definition.
template <typename T>
T sortByDimNames(const T m);

typedef unsigned int uint;

// Defined below, after period().
int periodKernel(NumericMatrix P);


// Returns whether a Markov chain is ergodic
// Declared in this same file
bool isIrreducible(S4 obj);

// Declared in utils.cpp
bool anyElement(const mat& matrix, bool (*condition)(const double&));

// Declared in utils.cpp
bool allElements(const mat& matrix, bool (*condition)(const double&));

// Declared in utils.cpp
bool approxEqual(const cx_double& a, const cx_double& b);


// strongConnect(): recursive step of Tarjan's algorithm for strongly connected components,
// i.e. groups of states that can all reach each other (= communicating classes).
//   disc[v]  = order in which the depth-first search discovered state v (-1 = not yet visited);
//   low[v]   = smallest discovery index reachable from v through the search tree;
//   exploring/onStack = the stack of states currently being explored.
// When low[v] == disc[v], v is the root of a component and the stack is unwound up to v to collect it.
// An edge v -> w exists when P(v, w) > 0.
// Used in commClassesKernel
void strongConnect(int v, vector<int>& disc, vector<int>& low, vector<int>& onStack,
                   int& index, stack<int>& exploring, NumericMatrix& P, 
                   vector<unordered_set<int>>& components, int numStates) {
  
  disc[v] = index;
  low[v] = index;
  ++index;
  exploring.push(v);
  onStack[v] = true;
  
  // For each edge (v, w) that goes out of v
  for (int w = 0; w < numStates; ++w) {
    if (P(v, w) > 0) {
      // If w has not been visited yet, compute [w], and update
      // the minimum node we can travel to from v
      if (disc[w] == -1) {
        strongConnect(w, disc, low, onStack, index, exploring, P, components, numStates);
        low[v] = min(low[v], low[w]);
      // Otherwise, if w is on the stack of nodes been explored,
      // update the minimum node we can travel to from v
      } else if (onStack[w]) {
        low[v] = min(low[v], disc[w]);
      }
      // Otherwise, (v, w) is a cross edge between components 
      // in the DFS tree, do nothing
    }
  }
  
  // If v is the root of [v], unwind the strongly connected 
  // component from the stack
  if (low[v] == disc[v]) {
    bool remaining = true;
    unordered_set<int> component;
    int w;
    
    while (remaining) {
      w = exploring.top();
      exploring.pop();
      component.insert(w);
      onStack[w] = false;
      remaining = w != v;
    }
    
    components.push_back(component);
  }
}

// commClassesKernel(): finds all communicating classes using Tarjan's algorithm (see above).
// This method is based on Tarjan's algorithm to find strongly 
// connected components in a directed graph: 
// https://en.wikipedia.org/wiki/Tarjan's_strongly_connected_components_algorithm
// to compute the communicating classes.
// Output: 
//      - classes: a matrix whose entry (i, j) is true iff i and 
//                 j are in the same communicating class
//      - closed: a vector whose i-th entry indicates whether the 
//                 class [i] is closed
//
// [[Rcpp::export(.commClassesKernelRcpp)]]
List commClassesKernel(NumericMatrix P) {
  // The matrix must be stochastic by rows
  int numStates = P.ncol();
  vector<int> disc(numStates, -1);
  vector<int> low(numStates, -1);
  vector<int> onStack(numStates, false);
  vector<unordered_set<int>> components;
  stack<int> exploring;
  int index = 0;
  
  // If the component [v] has not been computed yet
  // (disc[v] == -1), compute it
  for (int v  = 0; v < numStates; ++v) {
     if (disc[v] == -1)
       strongConnect(v, disc, low, onStack, index, exploring, P, components, numStates);
  }  
  
  // Build the output: for every component mark the pairs of states belonging to it, and decide
  // whether the class is closed (no probability leaks out of it).
  // Create the output data structures
  CharacterVector stateNames = rownames(P);
  LogicalMatrix classes(numStates, numStates);
  classes.attr("dimnames") = P.attr("dimnames");
  std::fill(classes.begin(), classes.end(), false);
  LogicalVector closed(numStates);
  closed.names() = stateNames;
  
  for (auto component : components) {
    bool isClosed = true;
    
    // The class is closed iff there is no edge going out of the class
    for (int i : component) {
      for (int j = 0; j < numStates; ++j)
        if (P(i, j) > 0 && component.count(j) == 0)
          isClosed = false;
    }
    
    // Set the communicating matrix and whether it is closed or not
    for (int i : component) {
      closed(i) = isClosed;
      
      for (int j : component)
        classes(i, j) = true;
    }
  }
  
  return List::create(_["classes"] = classes, _["closed"] = closed);
}

// Helper: turns the logical matrix 'classes' into a list of character vectors, one per class.
// 'computed' avoids listing the same class once per member state.
// Wrapper that computes the communicating states from the matrix generated by 
// commClassesKernel (a matrix where an entry i,j is TRUE iff i and j are in the
// same communicating class). It also needs the list of states names from the
// Markov Chain
List computeCommunicatingClasses(LogicalMatrix& commClasses, CharacterVector& states) {
  int numStates = states.size();
  vector<bool> computed(numStates, false);
  List classesList;
  
  for (int i = 0; i < numStates; ++i) {
    CharacterVector currentClass;
    
    if (!computed[i]) {
      for (int j = 0; j < numStates; ++j) {
        if (commClasses(i, j)) {
          currentClass.push_back(states[j]);
          computed[j] = true;
        }
      }
      
      classesList.push_back(currentClass);
    }
  }
  
  return classesList;
}

// communicatingClasses(): list of communicating classes of a markovchain object.
// [[Rcpp::export(.communicatingClassesRcpp)]]
List communicatingClasses(S4 object) {
  // Returns the underlying communicating classes
  // It is indifferent if the matrices are stochastic by rows or columns
  NumericMatrix transitionMatrix = object.slot("transitionMatrix");
  bool byrow = object.slot("byrow");
  CharacterVector states = object.slot("states");
  
  if (!byrow)
    transitionMatrix = transpose(transitionMatrix);
  
  List commClassesList = commClassesKernel(transitionMatrix);
  LogicalMatrix commClasses = commClassesList["classes"];
  
  return computeCommunicatingClasses(commClasses, states);
}

// Transient states are those whose class is not closed, recurrent states those whose class is closed.
// Wrapper that computes the transient states from a list of the states and a
// vector indicating whether the communicating class for each state is closed
CharacterVector computeTransientStates(CharacterVector& states, LogicalVector& closedClass) {
  CharacterVector transientStates;
  
  for (int i = 0; i < states.size(); i++)
    if (!closedClass[i])
      transientStates.push_back(states[i]);
    
  return transientStates;
}

// Wrapper that computes the recurrent states from a list of states and a
// vector indicating whether the communicating class for each state is closed
CharacterVector computeRecurrentStates(CharacterVector& states, LogicalVector& closedClass) {
  CharacterVector recurrentStates;
  
  for (int i = 0; i < states.size(); i++)
    if (closedClass[i])
      recurrentStates.push_back(states[i]);
    
  return recurrentStates;
}

// transientStates(): names of the transient states of the chain.
// [[Rcpp::export(.transientStatesRcpp)]]
CharacterVector transientStates(S4 object) {
  NumericMatrix transitionMatrix = object.slot("transitionMatrix");
  bool byrow = object.slot("byrow");
  
  if (!byrow)
    transitionMatrix = transpose(transitionMatrix);
  
  List commKernel = commClassesKernel(transitionMatrix);
  LogicalVector closed = commKernel["closed"];
  CharacterVector states = object.slot("states");

  return computeTransientStates(states, closed);
}

// recurrentStates(): names of the recurrent states of the chain.
// [[Rcpp::export(.recurrentStatesRcpp)]]
CharacterVector recurrentStates(S4 object) {
  NumericMatrix transitionMatrix = object.slot("transitionMatrix");
  bool byrow = object.slot("byrow");
  CharacterVector states = object.slot("states");
  
  if (!byrow)
    transitionMatrix = transpose(transitionMatrix);
  
  List commKernel = commClassesKernel(transitionMatrix);
  LogicalVector closed = commKernel["closed"];
  
  return computeRecurrentStates(states, closed);
}

// Same idea as computeCommunicatingClasses(), but keeps only the closed classes (recurrent classes).
// Wrapper that computes the recurrent classes from the matrix given by 
// commClassesKernel (which entry i,j is TRUE iff i and j are in the same
// communicating class), a vector indicating wheter the class for state is
// closed and the states of the Markov Chain
List computeRecurrentClasses(LogicalMatrix& commClasses, 
                             LogicalVector& closedClass, 
                             CharacterVector& states) {
  int numStates = states.size();
  vector<bool> computed(numStates, false);
  List recurrentClassesList;
  bool isRecurrentClass;
  
  for (int i = 0; i < numStates; ++i) {
    CharacterVector currentClass;
    isRecurrentClass = closedClass(i) && !computed[i];
    
    if (isRecurrentClass) {
      for (int j = 0; j < numStates; ++j) {
        if (commClasses(i, j)) {
          currentClass.push_back(states[j]);
          computed[j] = true;
        }
      }
      
      recurrentClassesList.push_back(currentClass);
    }
  }
  
  return recurrentClassesList;
}

// returns the recurrent classes
// [[Rcpp::export(.recurrentClassesRcpp)]]
List recurrentClasses(S4 object) {
  NumericMatrix transitionMatrix = object.slot("transitionMatrix");
  bool byrow = object.slot("byrow");
  CharacterVector states = object.slot("states");
  
  if (!byrow)
    transitionMatrix = transpose(transitionMatrix);
  
  List commClassesList = commClassesKernel(transitionMatrix);
  LogicalMatrix commClasses = commClassesList["classes"];
  LogicalVector closed = commClassesList["closed"];
  
  return computeRecurrentClasses(commClasses, closed, states);
}

// Same, but keeps only the classes that are not closed (transient classes).
// Wrapper that computes the transient classes from the matrix given by 
// commClassesKernel (which entry i,j is TRUE iff i and j are in the same
// communicating class), a vector indicating wheter the class for state is
// closed and the states of the Markov Chain
List computeTransientClasses(LogicalMatrix& commClasses, 
                             LogicalVector& closedClass, 
                             CharacterVector& states) {
  int numStates = states.size();
  vector<bool> computed(numStates, false);
  List transientClassesList;
  bool isTransientClass;
  
  for (int i = 0; i < numStates; ++i) {
    CharacterVector currentClass;
    isTransientClass = !closedClass(i) && !computed[i];
    
    if (isTransientClass) {
      for (int j = 0; j < numStates; ++j) {
        if (commClasses(i, j)) {
          currentClass.push_back(states[j]);
          computed[j] = true;
        }
      }
      
      transientClassesList.push_back(currentClass);
    }
  }
  
  return transientClassesList;
}

// returns the transient classes
// [[Rcpp::export(.transientClassesRcpp)]]
List transientClasses(S4 object) {
  NumericMatrix transitionMatrix = object.slot("transitionMatrix");
  bool byrow = object.slot("byrow");
  CharacterVector states = object.slot("states");
  
  if (!byrow)
    transitionMatrix = transpose(transitionMatrix);
  
  List commClassesList = commClassesKernel(transitionMatrix);
  LogicalMatrix commClasses = commClassesList["classes"];
  LogicalVector closed = commClassesList["closed"];
  
  return computeTransientClasses(commClasses, closed, states);
}


// matrixPow(), the matrix power function, is defined in utils.cpp.
// Defined in probabilistic.cpp
mat matrixPow(const mat& A, int n);


// reachabilityMatrix(): entry (i, j) is TRUE if j can be reached from i in any number of steps.
// Idea: take A = I + sign(P) (1 where a one-step transition is possible, plus the identity); then the
// matrix power A^(m-1) has a positive (i, j) entry iff j can be reached from i in at most m-1 steps, and
// m-1 steps always suffice when there are m states.
// [[Rcpp::export(.reachabilityMatrixRcpp)]]
LogicalMatrix reachabilityMatrix(S4 obj) {
  NumericMatrix matrix = obj.slot("transitionMatrix");
  
  // Reachability matrix
  int m = matrix.nrow();
  mat X(matrix.begin(), m, m, true);
  mat reachability = eye(m, m) + sign(X);
  reachability = matrixPow(reachability, m - 1);
  LogicalMatrix result = wrap(reachability > 0);
  result.attr("dimnames") = matrix.attr("dimnames");

  return result;
}

// isAccessible(): can state 'to' be reached from state 'from'? Uses an iterative depth-first search:
// start from 'from', follow every transition with non-zero probability to a state not visited yet, and
// stop as soon as 'to' is found or there is nothing left to explore.
// [[Rcpp::export(.isAccessibleRcpp)]]
bool isAccessible(S4 obj, String from, String to) {
  NumericMatrix probs = obj.slot("transitionMatrix");
  CharacterVector states = obj.slot("states");
  int fromPos = -1, toPos = -1;
  bool byrow = obj.slot("byrow");
  int m = probs.ncol();
  
  // Compute indices for states from and pos
  for (int i = 0; i < m; ++i) {
    if (states[i] == from)
      fromPos = i;
    if (states[i] == to)
      toPos = i;
  }
  
  if (fromPos == -1 || toPos == -1)
    stop("Please give valid states method");
  
  stack<int> toExplore;
  toExplore.push(fromPos);
  vector<int> visited(m, false);
  visited[fromPos] = true;
  bool isReachable = false;
  
  // DFS until we hit 'to' state or we cannot traverse to more states
  while (!toExplore.empty() && !isReachable) {
    int i = toExplore.top();
    toExplore.pop();
    visited[i] = true;
    isReachable = i == toPos;

    for (int j = 0; j < m; ++j)
      if (((byrow && !approxEqual(probs(i, j), 0)) || (!byrow && !approxEqual(probs(j, i), 0))) 
          && !visited[j])
        toExplore.push(j);
  }
  
  return isReachable;
}


// summaryKernel(): computes the pieces used by summary() of a markovchain: the recurrent and the
// transient classes. In a finite chain the closed classes coincide with the recurrent classes, which is
// why the same list is returned under two names.
// summary of markovchain object
// [[Rcpp::export(.summaryKernelRcpp)]]
List summaryKernel(S4 object) {
  NumericMatrix transitionMatrix = object.slot("transitionMatrix");
  bool byrow = object.slot("byrow");
  CharacterVector states = object.slot("states");
  
  if (!byrow)
    transitionMatrix = transpose(transitionMatrix);
  
  List commClassesList = commClassesKernel(transitionMatrix);
  LogicalMatrix commClasses = commClassesList["classes"];
  LogicalVector closed = commClassesList["closed"];
  List recurrentClasses = computeRecurrentClasses(commClasses, closed, states);
  List transientClasses = computeTransientClasses(commClasses, closed, states);
  
  List summaryResult = List::create(_["closedClasses"]    = recurrentClasses,
                                    _["recurrentClasses"] = recurrentClasses,
                                    _["transientClasses"] = transientClasses);
  
  return(summaryResult);
}

// firstpassageKernel(): probability of reaching each state for the FIRST time exactly at step 1..n,
// starting from state i (1-based). Recursion on matrices: G_1 = P and G_m = P * (G_{m-1} with the
// diagonal set to 0); the diagonal is removed because paths that already hit the target are not allowed
// to continue. Row i of each G_m is stored as row m of the result H.
//here the kernel function to compute the first passage
// [[Rcpp::export(.firstpassageKernelRcpp)]]
NumericMatrix firstpassageKernel(NumericMatrix P, int i, int n) {
  if (P.nrow() != P.ncol()) stop("P must be square");
  if (n < 1) stop("n must be positive");
  if (i < 1 || i > P.nrow()) stop("initial-state index is out of range");
  arma::mat G = as<arma::mat>(P);
  arma::mat Pa = G;
  arma::mat H(n, P.ncol()); 
  
  //here Thoralf suggestion
  //initializing the first row
  for (unsigned int j = 0; j < G.n_cols; j++)
    H(0, j) = G(i-1, j);
  
  arma::mat E = 1 - arma::eye(P.ncol(), P.ncol());

  for (int m = 1; m < n; m++) {
    G = Pa * (G%E);
    
    for (unsigned int j = 0; j < G.n_cols; j ++) 
      H(m, j) = G(i-1, j);
  }
  
  NumericMatrix R = wrap(H);
  
  return R;
}



// firstPassageMultipleRCpp(): same as above, but the target is a SET of states ('setno'): returns,
// for each step, the probability of hitting the set for the first time at that step.
// [[Rcpp::export(.firstPassageMultipleRCpp)]]
NumericVector firstPassageMultipleRCpp(NumericMatrix P,int i, NumericVector setno, int n) {
  if (P.nrow() != P.ncol()) stop("P must be square");
  if (n < 1) stop("n must be positive");
  if (i < 1 || i > P.nrow()) stop("initial-state index is out of range");
  if (setno.size() < 1) stop("target set must not be empty");
  for (R_xlen_t k = 0; k < setno.size(); ++k) {
    if (!R_FINITE(setno[k]) || setno[k] != std::floor(setno[k]) ||
        setno[k] < 1 || setno[k] > P.nrow())
      stop("target-state index is out of range");
  }
  arma::mat G = as<arma::mat>(P);
  arma::mat Pa = G;
  arma::vec H = arma::zeros(n); //here Thoralf suggestion
  unsigned int size = setno.size();
  //initializing the first row
  for (unsigned int k = 0; k < size; k++) {
    H[0] += G(i-1, setno[k]-1);
  }
  
  // paths that already entered the set, through any of its states, are not allowed to continue
  arma::mat E = arma::ones(P.ncol(), P.ncol());
  for (unsigned int k = 0; k < size; k++) {
    E.row(setno[k]-1).zeros();
  }
  
  for (int m = 1; m < n; m++) {
    G = Pa * (G%E);
    
    for (unsigned int k = 0; k < size; k++) {
      H[m] += G(i-1, setno[k]-1);
    }
  }
  
  NumericVector R = wrap(H);
  
  return R;
}

// expectedRewardsRCpp(): expected total reward collected in n steps, for each starting state.
// It uses the backward recursion v(n) = r + P v(n-1), where r is the vector of rewards of the states.
// [[Rcpp::export(.expectedRewardsRCpp)]]
NumericVector expectedRewardsRCpp(NumericMatrix matrix, int n, NumericVector rewards) {
  if (matrix.nrow() != matrix.ncol()) stop("matrix must be square");
  if (rewards.size() != matrix.nrow())
    stop("rewards length must match matrix dimension");
  if (n < 0) stop("n must be non-negative");
  // initialises output vector
  NumericVector out;
  
  // gets no of states
  int no_of_states = matrix.ncol();
  
  // initialises armadillo matrices and vectors
  arma::vec temp = arma::zeros(no_of_states);
  arma::mat matr = as<arma::mat>(matrix);
  arma::vec v = arma::zeros(no_of_states);
  
  // initialses the vector for the base case of dynamic programming expression
  for (int i=0;i<no_of_states;i++) {
    temp[i] = rewards[i];
    v[i] = rewards[i];
  }
  
  // v(n, u) = r + [P]v(n−1, u);
  for (int i=0;i<n;i++) {
    temp = v + matr*temp;
  }
  
  // gets output in form of NumericVector
  out = wrap(temp);
  
  return out;
}

// expectedRewardsBeforeHittingARCpp(): expected reward accumulated over the first n steps starting
// from state s0. Sums, for j = 1..n, the quantity (row s0 of P^j) times the reward vector.
// [[Rcpp::export(.expectedRewardsBeforeHittingARCpp)]]
double expectedRewardsBeforeHittingARCpp(NumericMatrix matrix,int s0,
                               NumericVector rewards, int n ) {
  if (matrix.nrow() != matrix.ncol()) stop("matrix must be square");
  if (rewards.size() != matrix.nrow())
    stop("rewards length must match matrix dimension");
  if (s0 < 1 || s0 > matrix.nrow())
    stop("initial-state index is out of range");
  if (n < 0) stop("n must be non-negative");
  double result = 0.0;
  int size = rewards.size();
  arma::mat matr = as<arma::mat>(matrix);
  arma::mat temp = as<arma::mat>(matrix);
  arma::vec r = as<arma::vec>(rewards);
  arma::mat I = arma::zeros(1,size);    // row vector e_{s0}: picks the starting state
  
  I(0,s0-1) = 1;
  
  // temp = P^(j+1); the expected reward at time j + 1 from s0 is e_{s0} P^(j+1) r
  for (int j = 0; j < n; j++) {
    arma::mat res = I*(temp*r);
    result = result + res(0,0);
    temp = temp*matr;
  }
  
  return result;
}
  

// gcdRcpp(): greatest common divisor of two integers (Euclid's algorithm); helper for period().
// greatest common denominator
// [[Rcpp::export(.gcdRcpp)]]
int gcd (int a, int b) {
  int c;
  a = abs(a);
  b = abs(b);

  while ( a != 0 ) {
    c = a; a = b%a;  b = c;
  }
  
  return b;
}

// period(): period of an irreducible DTMC = gcd of the lengths of all cycles through a state.
// The implementation runs a breadth-first-like search that assigns a level v[j] to every state; every
// edge i -> j that closes a cycle contributes (level(i) + 1 - level(j)) to the gcd. If the chain is not
// irreducible a warning is raised and 0 is returned.
// function to get the period of a DTMC
//' @name period
//' @rdname structuralAnalysis
//' 
//' @export
// [[Rcpp::export(period)]]
int period(S4 object) {
  bool irreducible = isIrreducible(object);
  
  if (!irreducible) {
    warning("The matrix is not irreducible");
    return 0;
  } else {
    NumericMatrix P = object.slot("transitionMatrix");
    return periodKernel(P);
  }
}

// periodKernel(): the search of period() on the transition matrix of an
// irreducible chain, also used by the bootstrap of src/bootstrapProperties.cpp.
// Only the pattern of positive entries matters, so P may be stored by rows or
// by columns.
//
// Method: breadth-first search of the transition graph from state 0, labelling each state
// with its distance v from the start. Whenever an edge i -> j leads to a state already
// reached, it closes a cycle and v[i] + 1 - v[j] is a multiple of the period; the period
// is the gcd of all these numbers (for an irreducible chain). The search stops early as
// soon as the gcd reaches 1 (aperiodic).
//
// A state, once reached (queued or expanded), stays reached, so "already reached" is kept in
// a boolean vector. Until version 1.2.1 it was found by scanning a list that grew at every edge
// and was never emptied, which made the search much slower than quadratic on periodic chains
// (where it cannot stop early); the levels, the gcd and the result are the same.
int periodKernel(NumericMatrix P) {
  {
    int n = P.ncol();
    // T = queue of states to expand (starts with state 0), w = states already expanded,
    // reached[s] = true once s has been queued (it then stays true)
    std::vector<double> T(1), w;
    int d = 0, m = T.size(), i = 0, j = 0;
    
    if (n > 0) {
      arma::vec v(n);     // v[s] = distance of state s from state 0 (the start has v = 1)
      v[0] = 1;
      std::vector<bool> reached(n, false);
      reached[0] = true;
      
      while (m>0 && d!=1) {
        // take the next state i from the queue
        i = T[0];
        T.erase(T.begin());
        w.push_back(i);
        j = 0;
        
        // look at every edge i -> j
        while (j < n) {
          if (P(i,j) > 0) {
            if (reached[j]) {
               // j already reached: the edge closes a cycle, update the gcd
               int b = v[i] + 1 - v[j];
               d = gcd(d, b);
            } else {
              // new state: put it in the queue, one step further from the start
              T.push_back(j);
              v[j] = v[i] + 1;
              reached[j] = true;
            }
          }
          j++;
        }
        m = T.size();
      }
    }
    
    // v = v - floor(v/d)*d;
    return d;
  }
}

// predictiveDistribution(): Bayesian predictive log-probability of a new data set given a past one.
// The hyperparameter matrix defines a Dirichlet prior on every row of the transition matrix (default:
// 1 everywhere); the formula is the closed form obtained with conjugate priors.
//' @title Bayesian predictive probability of new data
//'
//' @description Log-probability of observing the sequence `newData` after
//'   the sequence `stringchar`, under a first-order Markov chain whose rows
//'   have independent Dirichlet priors: the likelihood of `newData` averaged
//'   over the posterior given `stringchar`.
//'
//' @param stringchar The observed sequence of states on which the posterior
//'   is based (a character vector).
//' @param newData The sequence whose predictive probability is computed.
//' @param hyperparam Matrix of Dirichlet hyperparameters, one row per state,
//'   with the states as dimnames (in any order). The default, an empty
//'   matrix, sets all of them to 1 (uniform priors).
//' @return A number, the logarithm of the predictive probability.
//'
//' @details With conjugate Dirichlet priors the predictive probability has a
//'   closed form, a ratio of products of gamma functions (Strelioff et al.
//'   2007), which is what is computed.
//' @references
//' Strelioff, C. C., Crutchfield, J. P. and Hubler, A. W. (2007). Inferring
//' Markov chains: Bayesian estimation, model comparison, entropy rate, and
//' out-of-class modeling. Physical Review E 76, 011106.
//' \doi{10.1103/PhysRevE.76.011106}
//'
//' Yalamanchi, S. B. and Spedicato, G. A. (2015). Bayesian inference of
//' first order Markov chains. Vignette of the markovchain package.
//'
//' @author Sai Bhargav Yalamanchi
//' @family Bayesian inference
//' @examples
//' sequence <- c("a", "b", "a", "a", "a", "a", "b", "a", "b", "a", "b", "a",
//'               "a", "b", "b", "b", "a")
//' hyperMatrix <- matrix(c(1, 2, 1, 4), nrow = 2,
//'                       dimnames = list(c("a", "b"), c("a", "b")))
//' predProb <- predictiveDistribution(sequence[1:10], sequence[11:17],
//'                                    hyperparam = hyperMatrix)
//' predProb
//' # the order of the states in the hyperparameter matrix does not matter
//' hyperMatrix2 <- hyperMatrix[c(2, 1), c(2, 1)]
//' predictiveDistribution(sequence[1:10], sequence[11:17],
//'                        hyperparam = hyperMatrix2) == predProb
//' @export
//' 
// [[Rcpp::export]]
double predictiveDistribution(CharacterVector stringchar, CharacterVector newData, NumericMatrix hyperparam = NumericMatrix()) {
  // List of all the states seen in either data set (sorted).
  // construct list of states
  CharacterVector elements = stringchar;
  
  for (int i = 0; i < newData.size(); i++)
    elements.push_back(newData[i]);
  
  elements = unique(elements).sort();
  int sizeMatr = elements.size();
  
  // Default prior: a matrix of ones.
  // if no hyperparam argument provided, use default value of 1 for all 
  if (hyperparam.nrow() == 1 && hyperparam.ncol() == 1) {
    NumericMatrix temp(sizeMatr, sizeMatr);
    temp.attr("dimnames") = List::create(elements, elements);
    
    for (int i = 0; i < sizeMatr; i++)
      for (int j = 0; j < sizeMatr; j++)
        temp(i, j) = 1;
    
    hyperparam = temp;
  }
  
  // Validity checks on the hyperparameter matrix.
  // validity check
  if (hyperparam.nrow() != hyperparam.ncol())
    stop("Dimensions of the hyperparameter matrix are inconsistent");
    
  if (hyperparam.nrow() < sizeMatr)
    stop("Hyperparameters for all state transitions must be provided");
    
  List dimNames = hyperparam.attr("dimnames");
  CharacterVector colNames = dimNames[1];
  CharacterVector rowNames = dimNames[0];
  int sizeHyperparam = hyperparam.ncol();
  CharacterVector sortedColNames(sizeHyperparam), sortedRowNames(sizeHyperparam);
  
  for (int i = 0; i < sizeHyperparam; i++)
    sortedColNames(i) = colNames(i), sortedRowNames(i) = rowNames(i);

  sortedColNames.sort();
  sortedRowNames.sort();
  
  // The rows and columns of the hyperparameter matrix must carry the same set of unique state names;
  // states that appear only in the hyperparameters are added to 'elements'.
  for (int i = 0; i < sizeHyperparam; i++) {
    if (i > 0 && (sortedColNames(i) == sortedColNames(i-1) || sortedRowNames(i) == sortedRowNames(i-1)))  
      stop("The states must all be unique");
    else if (sortedColNames(i) != sortedRowNames(i))
      stop("The set of row names must be the same as the set of column names");
    
    bool found = false;
    
    for (int j = 0; j < sizeMatr; j++)
      if (elements(j) == sortedColNames(i))
        found = true;
    // hyperparam may contain states not in stringchar
    if (!found)  elements.push_back(sortedColNames(i));
  }
  
  // check for the case where hyperparam has missing data
  for (int i = 0; i < sizeMatr; i++) {
    bool found = false;
    
    for (int j = 0; j < sizeHyperparam; j++)
      if (sortedColNames(j) == elements(i))
        found = true;
    
    if (!found)
      stop("Hyperparameters for all state transitions must be provided");
  }   
      
  elements = elements.sort();
  sizeMatr = elements.size();
  
  for (int i = 0; i < sizeMatr; i++)
    for (int j = 0; j < sizeMatr; j++)
      if (!(hyperparam(i, j) >= 1.))  // also rejects NA and NaN
        stop("The hyperparameter elements must all be greater than or equal to 1");
  
  // permute the elements of hyperparam such that the row, column names are sorted
  hyperparam = sortByDimNames(hyperparam);
  
  // freqMatr = transition counts of the past data; newFreqMatr = transition counts of the new data.
  NumericMatrix freqMatr(sizeMatr), newFreqMatr(sizeMatr);

  double predictiveDist = 0.; // log of the predictive probability

  // populate frequeny matrix for old data; this is used for inference 
  int posFrom = 0, posTo = 0;
  
  for (int i = 0; i < stringchar.size() - 1; i ++) {
    for (int j = 0; j < sizeMatr; j ++) {
      if (stringchar[i] == elements[j]) posFrom = j;
      if (stringchar[i + 1] == elements[j]) posTo = j;
    }
    freqMatr(posFrom,posTo)++;
  }
  
  // frequency matrix for new data
  for (int i = 0; i < newData.size() - 1; i ++) {
    for (int j = 0; j < sizeMatr; j ++) {
      if (newData[i] == elements[j]) posFrom = j;
      if (newData[i + 1] == elements[j]) posTo = j;
    }
    newFreqMatr(posFrom,posTo)++;
  }
 
  // Closed formula (Dirichlet-multinomial). For each row i, with n_ij the old counts, m_ij the new counts
  // and a_ij the hyperparameters, the log predictive probability is
  //   sum_j [lgamma(n_ij + m_ij + a_ij) - lgamma(n_ij + a_ij)] + lgamma(n_i + a_i) - lgamma(n_i + m_i + a_i),
  // where n_i, m_i, a_i are the row sums. lgamma is the logarithm of the Gamma function.
  for (int i = 0; i < sizeMatr; i++) {
    double rowSum = 0, newRowSum = 0, paramRowSum = 0;
    
    for (int j = 0; j < sizeMatr; j++) { 
      rowSum += freqMatr(i, j), newRowSum += newFreqMatr(i, j), paramRowSum += hyperparam(i, j);
      predictiveDist += lgamma(freqMatr(i, j) + newFreqMatr(i, j) + hyperparam(i, j)) -
                        lgamma(freqMatr(i, j) + hyperparam(i, j));
    }
    predictiveDist += lgamma(rowSum + paramRowSum) - lgamma(rowSum + newRowSum + paramRowSum);
  }

  return predictiveDist;
}


// priorDistribution(): log of the prior (Dirichlet) density of each row of a transition matrix,
// given hyperparameters. The roxygen block below documents it for R.
//' @title Prior density of a transition matrix
//'
//' @description Log-density of each row of a transition matrix under
//'   independent Dirichlet priors, the conjugate priors used by the Bayesian
//'   estimation of the package.
//'
//' @param transMatr The transition matrix, with the states as dimnames.
//' @param hyperparam Matrix of Dirichlet hyperparameters, with the states as
//'   dimnames (in any order). The default, an empty matrix, sets all of them
//'   to 1, the uniform prior.
//' @return A named numeric vector with, for each state, the logarithm of the
//'   Dirichlet density of its row of `transMatr`.
//'
//' @references Yalamanchi, S. B. and Spedicato, G. A. (2015). Bayesian
//'   inference of first order Markov chains. Vignette of the markovchain
//'   package.
//'
//' @author Sai Bhargav Yalamanchi, Giorgio Spedicato
//'
//' @note With a prior data set and a prior transition matrix, the
//'   hyperparameters can be inferred with [inferHyperparam()] and the prior
//'   density of the matrix then evaluated with these hyperparameters.
//' @family Bayesian inference
//'
//' @examples
//' priorDistribution(matrix(c(0.5, 0.5, 0.5, 0.5), nrow = 2,
//'                          dimnames = list(c("a", "b"), c("a", "b"))),
//'                   matrix(c(2, 2, 2, 2), nrow = 2,
//'                          dimnames = list(c("a", "b"), c("a", "b"))))
//' @export
// [[Rcpp::export]]
NumericVector priorDistribution(NumericMatrix transMatr, NumericMatrix hyperparam = NumericMatrix()) {
  // Validity checks on the transition matrix: square, entries in [0, 1], rows summing to 1,
  // non-missing dimnames, unique and matching row/column names.
  // begin validity checks for the transition matrix
  if (transMatr.nrow() != transMatr.ncol())
    stop("Transition matrix dimensions are inconsistent");
    
  int sizeMatr = transMatr.nrow();
  
  for (int i = 0; i < sizeMatr; i++) {
    double rowSum = 0., eps = 1e-10;
    
    for (int j = 0; j < sizeMatr; j++)
      if (transMatr(i, j) < 0. || transMatr(i, j) > 1.)
        stop("The entries in the transition matrix must each belong to the interval [0, 1]");
      else
        rowSum += transMatr(i, j);
    
    if (rowSum <= 1. - eps || rowSum >= 1. + eps)
      stop("The rows of the transition matrix must each sum to 1");
  }
  
  List dimNames = transMatr.attr("dimnames");
  
  if (dimNames.size() == 0)
    stop("Provide dimnames for the transition matrix");
  
  CharacterVector colNames = dimNames[1];
  CharacterVector rowNames = dimNames[0];
  CharacterVector sortedColNames(sizeMatr), sortedRowNames(sizeMatr);
  
  for (int i = 0; i < sizeMatr; i++)
    sortedColNames(i) = colNames(i), sortedRowNames(i) = rowNames(i);
  
  sortedColNames.sort();
  sortedRowNames.sort();
  
  for (int i = 0; i < sizeMatr; i++) 
    if (i > 0 && (sortedColNames(i) == sortedColNames(i-1) || sortedRowNames(i) == sortedRowNames(i-1)))  
      stop("The states must all be unique");
    else if (sortedColNames(i) != sortedRowNames(i))
      stop("The set of row names must be the same as the set of column names");
  
  // if no hyperparam argument provided, use default value of 1 for all 
  if (hyperparam.nrow() == 1 && hyperparam.ncol() == 1) {
    NumericMatrix temp(sizeMatr, sizeMatr);
    temp.attr("dimnames") = List::create(sortedColNames, sortedColNames);
  
    for (int i = 0; i < sizeMatr; i++)
      for (int j = 0; j < sizeMatr; j++)
        temp(i, j) = 1;
  
    hyperparam = temp;
  }
  
  // Validity checks on the hyperparameter matrix: same dimension and states as the transition matrix
  // and all entries >= 1.
  // validity check for hyperparam
  if (hyperparam.nrow() != hyperparam.ncol())
    stop("Dimensions of the hyperparameter matrix are inconsistent");
    
  if (hyperparam.nrow() != sizeMatr)
    stop("Hyperparameter and the transition matrices differ in dimensions");
    
  List _dimNames = hyperparam.attr("dimnames");

  if (_dimNames.size() == 0)
    stop("Provide dimnames for the hyperparameter matrix");
  
  CharacterVector _colNames = _dimNames[1];
  CharacterVector _rowNames = _dimNames[0];
  int sizeHyperparam = hyperparam.ncol();
  CharacterVector _sortedColNames(sizeHyperparam), _sortedRowNames(sizeHyperparam);
  
  for (int i = 0; i < sizeHyperparam; i++)
    _sortedColNames(i) = colNames(i), _sortedRowNames(i) = rowNames(i);
  
  _sortedColNames.sort();
  _sortedRowNames.sort();
  
  for (int i = 0; i < sizeHyperparam; i++)
    if (sortedColNames(i) != _sortedColNames(i) || sortedRowNames(i) != _sortedRowNames(i))
      stop("Hyperparameter and the transition matrices states differ");
  
  for (int i = 0; i < sizeMatr; i++)
    for (int j = 0; j < sizeMatr; j++)
      if (!(hyperparam(i, j) >= 1.))  // also rejects NA and NaN
        stop("The hyperparameter elements must all be greater than or equal to 1");
 
  // Sort both matrices by state name so that row i of one corresponds to row i of the other.
  // Then, for each row, the log Dirichlet density is
  //   lgamma(sum_j a_ij) + sum_j [(a_ij - 1) * log(p_ij) - lgamma(a_ij)].
  transMatr = sortByDimNames(transMatr);
  hyperparam = sortByDimNames(hyperparam);
  NumericVector logProbVec;
  
  // log of the Dirichlet density of each row of the transition matrix, with the parameters of
  // the same row of the hyperparameter matrix a_i:
  //   log Gamma(sum_j a_ij) + sum_j [ (a_ij - 1) log p_ij - log Gamma(a_ij) ]
  for (int i = 0; i < sizeMatr; i++) {
    double logProb_i = 0., hyperparamRowSum = 0;
  
    for (int j = 0; j < sizeMatr; j++) {
      hyperparamRowSum += hyperparam(i, j);
      logProb_i += (hyperparam(i, j) - 1.) * log(transMatr(i, j)) - lgamma(hyperparam(i, j));
    }
    
    logProb_i += lgamma(hyperparamRowSum);
    logProbVec.push_back(logProb_i);
  }
  
  logProbVec.attr("names") = sortedColNames;

  return logProbVec;
}

// reverseReachable(): set of states from which any 'seed' state can be reached, found with a
// breadth-first search on the REVERSED graph (we walk backwards along the edges, using the list of
// predecessors of every state). Optionally one state ('excluded') is forbidden as an intermediate state.
// Compute reverse reachability from a set of seed states. When excluded >= 0,
// paths are not allowed to visit that state. Strict positivity is intentional:
// even an arbitrarily small positive transition changes reachability.
std::vector<bool> reverseReachable(
    const std::vector<std::vector<int>>& predecessors,
    const std::vector<int>& seeds,
    int excluded = -1) {
  const int n = static_cast<int>(predecessors.size());
  std::vector<bool> reachable(n, false);
  std::queue<int> pending;

  for (int seed : seeds) {
    if (seed != excluded && !reachable[seed]) {
      reachable[seed] = true;
      pending.push(seed);
    }
  }

  while (!pending.empty()) {
    const int current = pending.front();
    pending.pop();
    for (int predecessor : predecessors[current]) {
      if (predecessor != excluded && !reachable[predecessor]) {
        reachable[predecessor] = true;
        pending.push(predecessor);
      }
    }
  }
  return reachable;
}

// Format a residual for a warning: std::to_string() uses six decimals, which
// prints every residual below 1e-6 as "0.000000".
static std::string formatResidual(double value) {
  std::ostringstream out;
  out << std::scientific << std::setprecision(3) << value;
  return out.str();
}

// Numerical solvers available for the linear system that defines the hitting probabilities.
// The numbers must match the 'solver' argument used on the R side.
// Solver codes for the free-state system (I - Q) h = R. Kept in sync with
// the `solver` argument of hittingProbabilities() on the R side.
enum HittingSolver {
  HITTING_SOLVER_DIRECT = 0,
  HITTING_SOLVER_BICGSTAB = 1,
  HITTING_SOLVER_DOUBLING = 2
};

// Solver 'doubling' (see the description above): sums the Neumann series acc = R + Q R + Q^2 R + ...
// using repeated squaring of Q, and stops when the relative residual is below the tolerance.
// Doubled Neumann series for h = R + Q h: the original solver of this
// function, kept both as an explicit `solver` choice and as the fallback of
// the direct solver. Each step squares Q, so the number of series terms
// doubles per iteration, at the price of a dense O(m^3) product per step.
static arma::vec solveHittingDoubling(const arma::mat& Q, const arma::vec& R,
                                      double tol, int maxDoublings,
                                      bool& converged, double& relativeResidual) {
  arma::mat Qk = Q;
  arma::vec acc = R;
  relativeResidual = arma::datum::inf;
  converged = false;

  for (int it = 0; it < maxDoublings; ++it) {
    acc += Qk * acc;

    const arma::vec residual = R + Q * acc - acc;
    const double residualNorm = arma::max(arma::abs(residual));
    const double scale = std::max(arma::max(arma::abs(acc)),
                                  arma::max(arma::abs(R)));
    relativeResidual = (scale == 0.0)
      ? (residualNorm == 0.0 ? 0.0 : arma::datum::inf)
      : residualNorm / scale;

    if (relativeResidual <= tol) {
      converged = true;
      break;
    }
    Qk = Qk * Qk;
  }

  return acc;
}

// Solver 'bicgstab': an iterative method for large sparse linear systems. A short guide for
// readers new to it: starting from x = 0 it repeatedly improves x using the residual r = b - A x
// until the residual is small. Restarts are used when the method numerically breaks down.
// Unpreconditioned BiCGSTAB (van der Vorst, 1992) for the sparse system
// (I - Q) h = R. Every iteration costs two sparse matrix-vector products,
// i.e. O(nnz) rather than the O(m^3) of a dense doubling step, which is what
// makes it worthwhile on the large sparse chains of #203. The identity is
// used as preconditioner, as suggested in that report.
//
// BiCGSTAB can break down before converging: rho = (rHat, r) or (rHat, v)
// may vanish (Lanczos breakdown; it happens exactly on small chains such as
// the five-state example of the vignette), and omega may vanish when s is
// orthogonal to A s (stagnation). Stopping there would return a vector that
// is not the solution, so on a breakdown the iteration is restarted with the
// current residual as shadow vector, which makes rho = ||r||^2 > 0 again.
// When omega vanishes, the BiCG half step x + alpha p is kept before the
// restart, since its residual s is already known. `brokeDown` reports a
// breakdown that persists after `maxRestarts` restarts, so that the caller
// can switch to the direct solver instead of returning a wrong vector.
static arma::vec solveHittingBiCGSTAB(const arma::sp_mat& A, const arma::vec& b,
                                      double tol, int maxIter,
                                      bool& converged, double& relativeResidual,
                                      int& iterationsUsed, bool& brokeDown) {
  const arma::uword m = b.n_elem;
  arma::vec x(m, arma::fill::zeros);
  const double bNorm = arma::norm(b, 2);
  const int maxRestarts = 50;
  // relative threshold below which an inner product counts as a breakdown
  const double breakdownTol = 1e-14;

  converged = false;
  brokeDown = false;
  iterationsUsed = 0;

  if (bNorm == 0.0) {
    // The zero vector solves the system exactly.
    converged = true;
    relativeResidual = 0.0;
    return x;
  }

  // State of the iteration, in the usual notation of BiCGSTAB: r = residual b - A x,
  // rHat = fixed 'shadow' vector, p = search direction, v = A p; rhoOld, alpha, omega are
  // the scalars of the previous iteration.
  arma::vec r = b;              // b - A * 0
  arma::vec rHat = r;
  arma::vec v(m, arma::fill::zeros);
  arma::vec p(m, arma::fill::zeros);
  double rhoOld = 1.0, alpha = 1.0, omega = 1.0;
  int restarts = 0;
  relativeResidual = arma::norm(r, 2) / bNorm;

  // Restart from the current iterate: true residual as residual and as new
  // shadow vector. Returns false when the restart budget is exhausted.
  auto restart = [&]() -> bool {
    if (++restarts > maxRestarts) {
      brokeDown = true;
      return false;
    }
    r = b - A * x;
    rHat = r;
    p.zeros();
    v.zeros();
    rhoOld = alpha = omega = 1.0;
    return true;
  };

  for (int it = 1; it <= maxIter; ++it) {
    iterationsUsed = it;

    // Convergence test on the relative residual.
    const double rNorm = arma::norm(r, 2);
    if (rNorm / bNorm <= tol) {
      relativeResidual = rNorm / bNorm;
      converged = true;
      return x;
    }

    // First breakdown check: rho = (rHat, r) must not vanish.
    const double rho = arma::dot(rHat, r);
    if (!std::isfinite(rho) ||
        std::abs(rho) <= breakdownTol * arma::norm(rHat, 2) * rNorm) {
      if (!restart()) break;
      continue;
    }

    // New search direction and its image under A (first matrix-vector product).
    const double beta = (rho / rhoOld) * (alpha / omega);
    p = r + beta * (p - omega * v);
    v = A * p;

    // Second breakdown check: (rHat, v) must not vanish; then the step length alpha.
    const double rHatV = arma::dot(rHat, v);
    if (!std::isfinite(rHatV) ||
        std::abs(rHatV) <= breakdownTol * arma::norm(rHat, 2) * arma::norm(v, 2)) {
      if (!restart()) break;
      continue;
    }
    alpha = rho / rHatV;

    // s = residual after the BiCG half step x + alpha p; if it is already small, stop here.
    const arma::vec s = r - alpha * v;
    const double sNorm = arma::norm(s, 2);
    if (sNorm / bNorm <= tol) {
      x += alpha * p;
      relativeResidual = arma::norm(b - A * x, 2) / bNorm;
      converged = relativeResidual <= tol;
      if (converged) return x;
      if (!restart()) break;
      continue;
    }

    // Stabilizing step (second matrix-vector product): omega minimizes the norm of
    // s - omega * A s.
    const arma::vec t = A * s;
    const double tt = arma::dot(t, t);
    omega = (tt > 0.0 && std::isfinite(tt)) ? arma::dot(t, s) / tt : 0.0;
    if (!std::isfinite(omega) ||
        std::abs(omega) <= breakdownTol) {
      // stagnation: keep the BiCG half step, whose residual is s
      x += alpha * p;
      if (!restart()) break;
      continue;
    }

    // Update of the solution and of the residual.
    x += alpha * p + omega * s;
    r = s - omega * t;
    rhoOld = rho;
  }

  // Iteration limit reached: report the true residual of the last iterate.

  relativeResidual = arma::norm(b - A * x, 2) / bNorm;
  converged = relativeResidual <= tol;
  if (converged) brokeDown = false;
  return x;
}

// hittingProbabilitiesColumn(): fills column j of the matrix of hitting probabilities, i.e. the
// probability of ever reaching state j from each other state. Method:
//   1. states in a closed class have a known answer (1 inside j's class, 0 elsewhere);
//   2. for the remaining ('free', transient) states, h = R + Q h, i.e. (I - Q) h = R, where Q holds the
//      transitions among free states and R the one-step probability of ending in the known-1 states;
//   3. states that cannot reach j get exactly 0; states that cannot reach any bad closed class get 1.
// Compute the off-diagonal hitting probabilities for target j as the minimal
// non-negative solution h = R + Qh. Closed classes provide boundary values;
// graph checks identify values that are structurally zero or one. The
// remaining values solve the free-state system with the requested `solver`.
void hittingProbabilitiesColumn(
    const arma::mat& P,
    const std::vector<std::vector<int>>& predecessors,
    int j, int numStates,
    const LogicalVector& closedClass,
    const LogicalMatrix& communicating,
    arma::mat& hittingProbs,
    double tol, int maxIter,
    const CharacterVector& states,
    int solver) {
  // States from which j is reachable at all (a backward search from j in the jump graph).
  const std::vector<int> targetSeed(1, j);
  const std::vector<bool> canReachTarget =
    reverseReachable(predecessors, targetSeed);

  // Closed classes other than j's: once there, j can never be reached. States that cannot
  // reach any of them (without passing through j) hit j with probability exactly 1.
  std::vector<int> badClosedSeeds;
  badClosedSeeds.reserve(numStates);
  for (int k = 0; k < numStates; ++k) {
    if (closedClass(k) && !communicating(k, j))
      badClosedSeeds.push_back(k);
  }
  const std::vector<bool> canReachBadClosed =
    reverseReachable(predecessors, badClosedSeeds, j);

  // The 'free' states are those outside closed classes (and different from j): their hitting
  // probability is the unknown of the linear system.
  std::vector<int> freeIdx;
  freeIdx.reserve(numStates);
  for (int i = 0; i < numStates; ++i) {
    if (!closedClass(i) && i != j)
      freeIdx.push_back(i);
  }

  const int m = static_cast<int>(freeIdx.size());
  if (m > 0) {
    // Q = transitions among free states, R = one-step probability of landing in j or in
    // j's closed class; the system is (I - Q) h = R.
    arma::mat Q(m, m, arma::fill::zeros);
    arma::vec R(m, arma::fill::zeros);

    for (int a = 0; a < m; ++a) {
      const int i = freeIdx[a];
      double r = P(i, j);

      // States in the target's closed communicating class have boundary value 1.
      for (int k = 0; k < numStates; ++k) {
        if (k != j && closedClass(k) && communicating(k, j))
          r += P(i, k);
      }
      R(a) = r;

      for (int b = 0; b < m; ++b) {
        const int k = freeIdx[b];
        Q(a, b) = P(i, k);
      }
    }

    // The free states are transient by construction, so the spectral radius
    // of Q is below one and (I - Q) is invertible; the three solvers below
    // therefore target the same unique solution of (I - Q) h = R.
    arma::vec acc;
    double relativeResidual = arma::datum::inf;
    bool converged = false;
    const std::string stateName = std::string(states(j));

    if (solver == HITTING_SOLVER_DIRECT) {
      arma::mat A = -Q;
      A.diag() += 1.0;

      if (arma::solve(acc, A, R, arma::solve_opts::no_approx)) {
        converged = true;
        const double bScale = std::max(arma::norm(R, 2), 1.0);
        relativeResidual = arma::norm(R - A * acc, 2) / bScale;
      } else {
        // Numerically singular (I - Q): fall back to the doubled Neumann
        // series, whose clamping degrades gracefully, instead of returning
        // the failed solve.
        warning("hittingProbabilities(): the direct solve failed for target "
                "state \"" + stateName +
                "\" (nearly singular system); falling back to solver = "
                "\"doubling\".");
        acc = solveHittingDoubling(Q, R, tol, maxIter, converged,
                                   relativeResidual);
      }
    } else if (solver == HITTING_SOLVER_BICGSTAB) {
      arma::sp_mat A(-arma::sp_mat(Q));
      A.diag() += 1.0;

      int iterationsUsed = 0;
      bool brokeDown = false;
      acc = solveHittingBiCGSTAB(A, R, tol, maxIter, converged,
                                 relativeResidual, iterationsUsed, brokeDown);
      if (brokeDown) {
        // The iteration kept breaking down even after restarts: its iterate
        // is not a solution, so solve the system directly instead of
        // returning it.
        warning("hittingProbabilities(): BiCGSTAB broke down for target "
                "state \"" + stateName +
                "\"; falling back to solver = \"direct\".");
        arma::mat D = -Q;
        D.diag() += 1.0;
        if (arma::solve(acc, D, R, arma::solve_opts::no_approx)) {
          converged = true;
          const double bScale = std::max(arma::norm(R, 2), 1.0);
          relativeResidual = arma::norm(R - D * acc, 2) / bScale;
        } else {
          acc = solveHittingDoubling(Q, R, tol, maxIter, converged,
                                     relativeResidual);
        }
      }
    } else {
      acc = solveHittingDoubling(Q, R, tol, maxIter, converged,
                                 relativeResidual);
    }

    if (!converged) {
      warning("hittingProbabilities(): target state \"" + stateName +
              "\" did not fully converge (last relative residual = " +
              formatResidual(relativeResidual) +
              "); values may be imprecise.");
    }

    // Clamp rounding noise to [0, 1] and impose the structural zeros and ones found above.
    arma::vec h = arma::clamp(acc, 0.0, 1.0);
    for (int a = 0; a < m; ++a) {
      const int source = freeIdx[a];
      if (!canReachTarget[source])
        h(a) = 0.0;
      else if (!canReachBadClosed[source])
        h(a) = 1.0;
      hittingProbs(source, j) = h(a);
    }
  }

  // States in a closed class: probability 1 for j's own class, 0 for any other.
  for (int i = 0; i < numStates; ++i) {
    if (closedClass(i))
      hittingProbs(i, j) = communicating(i, j) ? 1.0 : 0.0;
  }
}

// hittingProbabilitiesImpl(): common implementation, called with the list of target states.
// Hitting probabilities towards the states in `targets` (0-based, distinct).
// Every column is computed independently of the others (column j only needs
// the jump chain and the closed classes), so restricting the targets gives
// exactly the corresponding columns of the full matrix at a fraction of the
// cost. Columns follow the order of `targets`; with `byrow = FALSE` the
// result is transposed, as for the full matrix.
NumericMatrix hittingProbabilitiesImpl(S4 object,
                                       const std::vector<int>& targets,
                                       int solver = HITTING_SOLVER_DIRECT,
                                       double tol = 1e-13,
                                       int maxIter = 200) {
  NumericMatrix transitionMatrix = object.slot("transitionMatrix");
  CharacterVector states = object.slot("states");
  bool byrow = object.slot("byrow");

  if (!byrow)
    transitionMatrix = transpose(transitionMatrix);

  const int numStates = transitionMatrix.nrow();
  arma::mat transitionProbs = as<arma::mat>(transitionMatrix);
  arma::mat hittingProbs(numStates, numStates, arma::fill::zeros);

  // Self-loops do not change whether a state is eventually reached, so we work on the 'jump chain':
  // the transition matrix with the diagonal removed and every row renormalised.
  // Off-diagonal hitting probabilities are invariant under removal of
  // self-loops. Build the embedded jump chain by summing off-diagonal mass
  // directly; 1 - P(i,i) is unsafe when P(i,i) rounds to one.
  arma::mat jumpProbs(numStates, numStates, arma::fill::zeros);
  for (int i = 0; i < numStates; ++i) {
    long double offDiagonalMass = 0.0L;
    for (int k = 0; k < numStates; ++k) {
      if (k != i)
        offDiagonalMass += static_cast<long double>(transitionProbs(i, k));
    }

    if (offDiagonalMass > 0.0L) {
      const double denominator = static_cast<double>(offDiagonalMass);
      for (int k = 0; k < numStates; ++k) {
        if (k != i)
          jumpProbs(i, k) = transitionProbs(i, k) / denominator;
      }
    }
  }

  // closedClass[i]: the communicating class of i is closed (recurrent);
  // communicating(i, j): i and j are in the same class.
  List commClasses = commClassesKernel(transitionMatrix);
  LogicalVector closedClass = commClasses["closed"];
  LogicalMatrix communicating = commClasses["classes"];

  // predecessors[j] = states that can move to j in one step (used by reverseReachable()).
  // Build reverse adjacency once, making each reachability pass O(V + E).
  std::vector<std::vector<int>> predecessors(numStates);
  for (int i = 0; i < numStates; ++i) {
    for (int j = 0; j < numStates; ++j) {
      if (jumpProbs(i, j) > 0.0)
        predecessors[j].push_back(i);
    }
  }

  // One column of the result for each requested target state, independent of the others.
  for (int j : targets) {
    if (j < 0 || j >= numStates)
      stop("hittingProbabilities(): target index out of range");
    hittingProbabilitiesColumn(jumpProbs, predecessors, j, numStates,
                               closedClass, communicating, hittingProbs, tol,
                               maxIter, states, solver);
  }

  // Preserve the package convention that diagonal entries are return
  // probabilities after at least one transition.
  for (int j : targets) {
    if (!closedClass(j)) {
      long double returnProbability =
        static_cast<long double>(transitionProbs(j, j));
      for (int k = 0; k < numStates; ++k) {
        if (k != j) {
          returnProbability +=
            static_cast<long double>(transitionProbs(j, k)) *
            static_cast<long double>(hittingProbs(k, j));
        }
      }
      hittingProbs(j, j) = std::max(
        0.0, std::min(1.0, static_cast<double>(returnProbability)));
    }
  }

  // Copy the requested columns into the result, with state names as dimnames.
  const int numTargets = static_cast<int>(targets.size());
  NumericMatrix result(numStates, numTargets);
  CharacterVector targetNames(numTargets);
  for (int t = 0; t < numTargets; ++t) {
    for (int i = 0; i < numStates; ++i)
      result(i, t) = hittingProbs(i, targets[t]);
    targetNames[t] = states[targets[t]];
  }
  colnames(result) = targetNames;
  rownames(result) = states;

  // Chains stored by columns get the result transposed, as for the full matrix.
  if (!byrow)
    result = transpose(result);

  return result;
}

// hittingProbabilities(): R-facing wrapper; it converts the 1-based indices coming from R into
// 0-based C++ indices.
// [[Rcpp::export(.hittingProbabilitiesRcpp)]]
NumericMatrix hittingProbabilities(S4 object, IntegerVector targets,
                                   int solver = 0, double tol = 1e-13,
                                   int maxIter = 200) {
  // `targets` holds 1-based state indices (validated in R)
  std::vector<int> idx(targets.size());
  for (R_xlen_t t = 0; t < targets.size(); ++t)
    idx[t] = targets[t] - 1;
  return hittingProbabilitiesImpl(object, idx, solver, tol, maxIter);
}



// canonicForm(): reorders the states so that the recurrent classes come first and the transient
// states last, which gives the canonical form of the transition matrix.
// method to convert into canonic form a markovchain object
// [[Rcpp::export(.canonicFormRcpp)]]
S4 canonicForm(S4 obj) {
  NumericMatrix transitions = obj.slot("transitionMatrix");
  bool byrow = obj.slot("byrow");
  int numRows = transitions.nrow();
  int numCols = transitions.ncol();
  NumericMatrix resultTransitions(numRows, numCols);
  CharacterVector states = obj.slot("states");
  unordered_map<string, int> stateToIndex;
  unordered_set<int> usedIndices;
  int currentIndex;
  List recClasses;
  S4 input("markovchain");
  S4 result("markovchain");
  vector<int> indexPermutation(numRows);
  
  if (!byrow) {
    input.slot("transitionMatrix") = transpose(transitions);
    input.slot("states") = states;
    input.slot("byrow") = true;
    transitions = transpose(transitions);
  } else {
    input = obj;
  }
  
  recClasses = recurrentClasses(input);
  
  // Build the new order of the states ('indexPermutation'): first the states of each recurrent class,
  // then all the remaining (transient) states.
  // Map each state to the index it has
  for (int i = 0; i < states.size(); ++i) {
    string state = (string) states[i];
    stateToIndex[state] = i;
  }
  
  int toFill = 0;
  for (CharacterVector recClass : recClasses) {
    for (auto state : recClass) {
      currentIndex = stateToIndex[(string) state];
      indexPermutation[toFill] = currentIndex;
      ++toFill;
      usedIndices.insert(currentIndex);
    }
  }
  
  for (int i = 0; i < states.size(); ++i) {
    if (usedIndices.count(i) == 0) {
      indexPermutation[toFill] = i;
      ++toFill;
    }
  }
  
  CharacterVector newStates(numRows);
  
  for (int i = 0; i < numRows; ++i) {
    int r = indexPermutation[i];
    newStates(i) = states(r);
    
    for (int j = 0; j < numCols; ++j) {
      int c = indexPermutation[j];
      resultTransitions(i, j) = transitions(r, c);
    }
  }
  
  rownames(resultTransitions) = newStates;
  colnames(resultTransitions) = newStates;
  
  if (!byrow)
    resultTransitions = transpose(resultTransitions);
  
  result.slot("transitionMatrix") = resultTransitions;
  result.slot("byrow") = byrow;
  result.slot("states") = newStates;
  result.slot("name") = input.slot("name");
  return result;
}


// lexicographicalSort(): sorts the ROWS of a matrix in lexicographic (dictionary) order, so that the
// steady states are always returned in the same, predictable order.
// Function to sort a matrix of vectors lexicographically
NumericMatrix lexicographicalSort(NumericMatrix m) {
  int numCols = m.ncol();
  int numRows = m.nrow();
  
  if (numRows > 0 && numCols > 0) {
    vector<vector<double>> x(numRows, vector<double>(numCols));
    
    for (int i = 0; i < numRows; ++i)
      for (int j = 0; j < numCols; ++j)
        x[i][j] = m(i,j);
    
    sort(x.begin(), x.end());
    
    NumericMatrix result(numRows, numCols);
    
    for (int i = 0; i < numRows; ++i)
      for (int j = 0; j < numCols; ++j)
        result(i, j) = x[i][j];
    
    colnames(result) = colnames(m);
    return result;
  } else {
    return m;
  }
}


// steadyStateErgodicMatrix(): stationary distribution w of an irreducible chain, i.e. the vector
// that satisfies w P = w and sum(w) = 1. It is obtained by solving the linear system (P' - I) w = 0
// together with the extra equation w_1 + ... + w_m = 1 (the last row of 'coeffs').
// This method computes the *unique* steady state that exists for an
// matrix has to be schocastic by rows
// ergodic (= irreducible) matrix
vec steadyStateErgodicMatrix(const mat& submatrix) {
  int nRows = submatrix.n_rows;
  int nCols = submatrix.n_cols;
  vec rightPart(nRows + 1, fill::zeros);
  vec result;
  mat coeffs(nRows + 1, nCols);
  
  // If P is Ergodic, the system (I - P)*w = 0 plus the equation 
  // w_1 + ... + w_m = 1 must have a soultion
  for (int i = 0; i < nRows; ++i) {
    for (int j = 0; j < nCols; ++j) {
      // transpose matrix in-place
      coeffs(i, j) = submatrix(j, i);
      
      if (i == j)
        coeffs(i, i) -= 1;
    }
  }
  
  for (int j = 0; j < nCols; ++j)
    coeffs(nRows, j) = 1;
  
  rightPart(nRows) = 1;
  
  if (!solve(result, coeffs, rightPart))
    stop("Failure computing eigen values / vectors for submatrix in steadyStateErgodicMatrix");
  
  return result;
}

// steadyStatesByRecurrentClasses(): one steady state for each recurrent class. For each class we
// extract its sub-matrix, compute its stationary distribution, and put it back in a vector of full length
// (zeros for all the states that are not in the class).
// Precondition: the matrix should be stochastic by rows
NumericMatrix steadyStatesByRecurrentClasses(S4 object) {
  List recClasses = recurrentClasses(object);
  int numRecClasses = recClasses.size();
  NumericMatrix transitionMatrix = object.slot("transitionMatrix");
  
  CharacterVector states = object.slot("states");
  int numCols = transitionMatrix.ncol();
  NumericMatrix steady(numRecClasses, numCols);
  unordered_map<string, int> stateToIndex;
  int steadyStateIndex = 0;
  
  // Map each state to the index it has
  for (int i = 0; i < states.size(); ++i) {
    string state = (string) states[i];
    stateToIndex[state] = i;
  }
  
  // For each recurrent class, there must be an steady state
  for (CharacterVector recurrentClass : recClasses) {
    int recClassSize = recurrentClass.size();
    mat subMatrix(recClassSize, recClassSize);
    
    // Fill the submatrix corresponding to the current steady class
    // Note that for that we have to subset the matrix with the indices
    // the states in the recurrent class ocuppied in the transition matrix
    for (int i = 0; i < recClassSize; ++i) {
      int r = stateToIndex[(string) recurrentClass[i]];
      
      for (int j = 0; j < recClassSize; ++j) {
        int c = stateToIndex[(string) recurrentClass[j]];
        subMatrix(i, j) = transitionMatrix(r, c);
      }
    }

    // Compute the steady states for the given submatrix
    vec steadyState = steadyStateErgodicMatrix(subMatrix);

    for (int i = 0; i < recClassSize; ++i) {
      int c = stateToIndex[(string) recurrentClass[i]];
      steady(steadyStateIndex, c) = steadyState(i);;
    }
    
    ++steadyStateIndex;
  }
  
  colnames(steady) = states;
  
  return steady;
}

// steadyStates(): R-facing function; it transposes column-stochastic chains, computes the steady
// states and transposes the result back.
// [[Rcpp::export(.steadyStatesRcpp)]]
NumericMatrix steadyStates(S4 obj) {
  NumericMatrix transitions = obj.slot("transitionMatrix");
  CharacterVector states = obj.slot("states");
  bool byrow = obj.slot("byrow");
  S4 object("markovchain");
  
  if (!byrow) {
    object.slot("transitionMatrix") = transpose(transitions);
    object.slot("states") = states;
    object.slot("byrow") = true;
  } else {
    object = obj;
  }
  
  // Compute steady states using recurrent classes (there is 
  // exactly one steady state associated with each recurrent class)
  NumericMatrix result = lexicographicalSort(steadyStatesByRecurrentClasses(object));
  
  if (!byrow)
    result = transpose(result);
  
  return result;
}


// This method is agnostic on whether the matrix is stochastic 
// by rows or by columns, we just need the diagonal
// [[Rcpp::export(.absorbingStatesRcpp)]]
CharacterVector absorbingStates(S4 obj) {
  NumericMatrix transitionMatrix = obj.slot("transitionMatrix");
  CharacterVector states = obj.slot("states");
  CharacterVector absorbing;
  int numStates = states.size();
  
  for (int i = 0; i < numStates; ++i)
    if (approxEqual(transitionMatrix(i, i), 1))
      absorbing.push_back(states(i));
    
  return absorbing;
}


// isIrreducible(): a chain is irreducible when all the states communicate, i.e. there is only one
// communicating class.
// [[Rcpp::export(.isIrreducibleRcpp)]]
bool isIrreducible(S4 obj) {
  List commClasses = communicatingClasses(obj);
  // The markov chain is irreducible iff has only a single communicating class
  return commClasses.size() == 1;
}


// isRegular(): a chain is regular when some power of P has only positive entries.
//
// A non-negative square matrix is primitive (some power is positive) if and only if it is
// irreducible and aperiodic (Horn and Johnson, Matrix Analysis, 2nd ed., Theorem 8.5.3 and
// Corollary 8.5.8), so regularity is decided from the communicating classes and the period,
// which depend only on the pattern of positive entries: O(m^2) work for a dense matrix.
// Until version 1.2.1 the function computed P^(m^2 - 2m + 2) in floating point (Theorem 8.5.9),
// which gives the same answer but costs about 2 log2(m) dense matrix products, and could in
// principle lose tiny positive entries to underflow.
// [[Rcpp::export(.isRegularRcpp)]]
bool isRegular(S4 obj) {
  if (!isIrreducible(obj))
    return false;
  NumericMatrix transitions = obj.slot("transitionMatrix");
  return periodKernel(transitions) == 1;
}


// computeMeanAbsorptionTimes(): expected number of steps to reach one of the 'absorbing' states, for
// every other state. Let Q be the sub-matrix of transitions among the non-absorbing states; the vector t of
// mean times solves (I - Q) t = 1.
NumericMatrix computeMeanAbsorptionTimes(mat& probs, CharacterVector& absorbing, 
                                         CharacterVector& states) {
  unordered_set<string> toErase;
  vector<uint> indicesToKeep;
  CharacterVector newNames;
  string current;
  
  for (auto state : absorbing)
    toErase.insert((string) state);
  
  // Compute the states which are not in absorbing
  // and subset the sub-probability matrix of those
  // states which are not considered absorbing, Q
  for (uint i = 0; i < states.size(); ++i) {
    current = (string) states(i);
    
    if (toErase.count(current) == 0) {
      indicesToKeep.push_back(i);
      newNames.push_back(current);
    }
  }
  
  int n = indicesToKeep.size();
  uvec indices(indicesToKeep);
  // Comppute N = 1 - Q
  mat coeffs = eye(n, n) - probs(indices, indices);
  vec rightPart = vec(n, fill::ones);
  mat meanTimes;
  
  // Mean absorbing times A are computed as N * A = 1,
  // where 1 is a column vector of 1s
  if (!solve(meanTimes, coeffs, rightPart))
    stop("Error solving system in meanAbsorptionTime");
  
  NumericMatrix result = wrap(meanTimes);
  rownames(result) = newNames;
  
  return result;
}


// meanAbsorptionTime(): mean number of steps before absorption into a recurrent class, for each
// transient state.
// [[Rcpp::export(.meanAbsorptionTimeRcpp)]]
NumericVector meanAbsorptionTime(S4 obj) {
  NumericMatrix transitions = obj.slot("transitionMatrix");
  CharacterVector states = obj.slot("states");
  bool byrow = obj.slot("byrow");
  
  if (!byrow)
    transitions = transpose(transitions);
  
  // Compute recurrent and transient states
  List commKernel = commClassesKernel(transitions);
  LogicalVector closed = commKernel["closed"];
  CharacterVector transient = computeTransientStates(states, closed);
  CharacterVector recurrent = computeRecurrentStates(states, closed);
  
  // Compute the mean absorption time for the transient states
  mat probs(transitions.begin(), transitions.nrow(), transitions.ncol(), true);
  NumericMatrix meanTimes = computeMeanAbsorptionTimes(probs, recurrent, states);
  NumericVector result;
  
  if (meanTimes.ncol() > 0) {
    result = meanTimes(_, 0);
    result.attr("names") = transient;
  }
  
  return result;
}

// absorptionProbabilities(): probability that, starting from a transient state, the chain ends in
// each recurrent state. With Q = transient->transient and R = transient->recurrent blocks of the
// canonical form, the answer is B = (I - Q)^-1 R.
// [[Rcpp::export(.absorptionProbabilitiesRcpp)]]
NumericMatrix absorptionProbabilities(S4 obj) {
  NumericMatrix transitions = obj.slot("transitionMatrix");
  CharacterVector states = obj.slot("states");
  string current;
  bool byrow = obj.slot("byrow");
  if (!byrow)
    transitions = transpose(transitions);
  
  unordered_map<string, uint> stateToIndex;
  
  // Map each state to the index it has
  for (int i = 0; i < states.size(); ++i) {
    current = (string) states[i];
    stateToIndex[current] = i;
  }
  
  List commKernel = commClassesKernel(transitions);
  LogicalVector closed = commKernel["closed"];
  CharacterVector transient = computeTransientStates(states, closed);
  CharacterVector recurrent = computeRecurrentStates(states, closed);
  
  vector<uint> transientIndxs, recurrentIndxs;
  
  // Compute the indexes of the matrix which correspond to transient and recurrent states
  for (auto state : transient) {
    current = (string) state;
    transientIndxs.push_back(stateToIndex[current]);
  }
  
  for (auto state : recurrent) {
    current = (string) state;
    recurrentIndxs.push_back(stateToIndex[current]);
  }
  
  int m = transitions.ncol();
  int n = transientIndxs.size();
  
  if (n == 0)
    stop("Markov chain does not have transient states, method not applicable");
  
  // Get the indices in arma::uvec s
  uvec transientIndices(transientIndxs);
  uvec recurrentIndices(recurrentIndxs);
  
  // Compute B = (I - Q)^{-1} R by solving (I - Q) B = R directly.
  mat probs(transitions.begin(), m, m, true);
  mat coeffs = eye(n, n) - probs(transientIndices, transientIndices);
  mat rhs = probs(transientIndices, recurrentIndices);
  mat meanProbs;

  if (!solve(meanProbs, coeffs, rhs))
    stop("Could not solve the absorption-probability system");
  NumericMatrix result = wrap(meanProbs);
  rownames(result) = transient;
  colnames(result) = recurrent;
  
  if (!byrow)
    result = transpose(result);
  
  return result;
}

// meanFirstPassageTime(): expected number of steps to go from a state to another one in an
// ergodic chain. With a 'destination' it uses the same linear system as for absorption times. Without
// it, it uses the fundamental matrix Z = (I - P + W)^-1 (W has the steady state in each row):
// m_ij = (Z_jj - Z_ij) / w_j.
// [[Rcpp::export(.meanFirstPassageTimeRcpp)]]
NumericMatrix meanFirstPassageTime(S4 obj, CharacterVector destination) {
  bool isErgodic = isIrreducible(obj);
  
  if (!isErgodic)
    stop("Markov chain needs to be ergodic (= irreducile) for this method to work");
  else {
    NumericMatrix transitions = obj.slot("transitionMatrix");
    mat probs(transitions.begin(), transitions.nrow(), transitions.ncol(), true);
    CharacterVector states = obj.slot("states");
    bool byrow = obj.slot("byrow");
    int numStates = states.size();
    NumericMatrix result;
    
    if (!byrow)
      probs = probs.t();
    
    if (destination.size() > 0) {
      result = computeMeanAbsorptionTimes(probs, destination, states);
      // This transpose is intentional to return a row always instead of a column
      result = transpose(result);
      return result;
    } else {
      result = NumericMatrix(numStates, numStates);
      vec steadyState = steadyStateErgodicMatrix(probs);
      mat toInvert(numStates, numStates);
      mat Z;
      
      // Compute inverse for (I - P + W), where P = probs,
      // and W = steadyState pasted row-wise
      for (int i = 0; i < numStates; ++i) {
        for (int j = 0; j < numStates; ++j) {
          toInvert(i, j) = -probs(i, j) + steadyState(j);
          
          if (i == j)
            toInvert(i, i) += 1;
        }
      }
      
      if (!inv(Z, toInvert))
        stop("Problem computing inverse of matrix inside meanFirstPassageTime");
      
      // Set the result matrix
      for (int j = 0; j < numStates; ++j) {
        double r_j = 1.0 / steadyState(j);
        
        for (int i = 0; i < numStates; ++i) {
          result(i, j) = (Z(j,j) - Z(i,j)) * r_j;
        }
      }
    
      colnames(result) = states;
      rownames(result) = states;
      
      if (!byrow)
        result = transpose(result);
      
      return result;
    }
  }
}

// meanRecurrenceTime(): expected number of steps to return to a recurrent state = 1 / steady-state
// probability of that state.
// [[Rcpp::export(.meanRecurrenceTimeRcpp)]]
NumericVector meanRecurrenceTime(S4 obj) {
  NumericMatrix steady = steadyStates(obj);
  bool byrow = obj.slot("byrow");
  
  if (!byrow)
    steady = transpose(steady);
    
  CharacterVector states = obj.slot("states");
  NumericVector result;
  CharacterVector recurrentStates;
  
  for (int i = 0; i < steady.nrow(); ++i) {
    for (int j = 0; j < steady.ncol(); ++j) {
      // This depends on our imlementation of the steady
      // states, but we have the guarantee that the entry
      // corresponding to a state in a recurrent class is
      // only going to be positive in one vector and the 
      // entries corresponding to transient states are
      // going to be zero
      if (!approxEqual(steady(i, j), 0)) {
        result.push_back(1.0 / steady(i, j));
        recurrentStates.push_back(states(j));
      }
    }
  }
  
  result.attr("names") = recurrentStates;
  
  return result;
}

// meanNumVisits(): expected number of visits to state j starting from state i, computed from the
// hitting probabilities f: E = f_ij / (1 - f_jj). The result is 0 if j cannot be reached from i and
// infinite if j is recurrent.
// [[Rcpp::export(.minNumVisitsRcpp)]]
NumericMatrix meanNumVisits(S4 obj) {
  CharacterVector states = obj.slot("states");
  std::vector<int> allTargets(states.size());
  for (int t = 0; t < static_cast<int>(allTargets.size()); ++t)
    allTargets[t] = t;
  NumericMatrix hitting = hittingProbabilitiesImpl(obj, allTargets);
  bool byrow = obj.slot("byrow");
  
  if (!byrow)
    hitting = transpose(hitting);
  
  int n = hitting.ncol();
  bool closeToOne;
  double inverse;
  NumericMatrix result(n, n);
  rownames(result) = states;
  colnames(result) = states;
  
  // Lets call the matrix of hitting probabilities as f
  // Then mean number of visits from i to j are given by 
  //            f_{ij} / (1 - f_{jj})
  // having care when f_{ij} -> mean num of visits is zero
  // and when f_{ij} > 0 and f_{jj} = 1 -> infinity mean
  //                                       num of visits
  for (int j = 0; j < n; ++j) {
    closeToOne = approxEqual(hitting(j, j), 1);
    
    if (!closeToOne)
      inverse = 1 / (1 - hitting(j, j));
        
    for (int i = 0; i < n; ++i) {
      if (hitting(i, j) == 0)
        result(i, j) = 0;
      else {
        if (closeToOne)
          result(i, j) = R_PosInf;
        else
          result(i, j) = hitting(i, j) * inverse; 
      }
    }
  }
  
  if (!byrow)
    result = transpose(result);
  
  return result;
}


// is_stochastically_monotone_cpp(): TRUE if, for every pair of consecutive rows, the cumulative sums
// satisfy cumsum(row i+1) <= cumsum(row i) in every column (up to a small tolerance), i.e. starting from
// a higher state never makes lower states more likely: the usual definition of a stochastically
// monotone chain.
// [[Rcpp::export(.is_stochastically_monotone_cpp)]]
bool is_stochastically_monotone_cpp(NumericMatrix P) {
  int n = P.nrow();
  int m = P.ncol();
  
  if (n <= 1) return true;
  
  double tol = 1e-10; 
  
  // compare the cumulative distribution functions of rows i and i + 1, column by column
  for (int i = 0; i < n - 1; ++i) {
    double cumsum_i = 0.0;
    double cumsum_next = 0.0;
    
    for (int j = 0; j < m; ++j) {
      cumsum_i += P(i, j);
      cumsum_next += P(i + 1, j);
      
      if (cumsum_next > cumsum_i + tol) {
        return false;
      }
    }
  }
  
  return true;
}

// is_lumpable_cpp(): checks the lumpability condition for a given partition of the states. The
// chain is (strongly) lumpable if, for each pair of blocks, all the states in the source block have the
// same total probability of moving into the destination block.
// [[Rcpp::export(.is_lumpable_cpp)]]
bool is_lumpable_cpp(NumericMatrix P, List partition, double tol = 1e-10) {
  int n = P.nrow();
  if (P.ncol() != n) stop("P must be a square transition matrix.");
  if (tol < 0.0) stop("tol must be non-negative.");

  // For every pair (source block ci, destination block cj), every state of ci must have the
  // same probability of jumping into cj: compare each one with the first state of the block.
  // (A block with a single state satisfies the condition trivially.)
  int k = partition.size();
  for (int cj = 0; cj < k; ++cj) {
    IntegerVector dest = partition[cj];
    for (int ci = 0; ci < k; ++ci) {
      IntegerVector src = partition[ci];
      if (src.size() <= 1) continue;

      double reference = NA_REAL;
      for (int a = 0; a < src.size(); ++a) {
        int row = src[a];
        if (row < 0 || row >= n) stop("partition contains an out-of-range row index.");

        double blockProb = 0.0;
        for (int b = 0; b < dest.size(); ++b) {
          int col = dest[b];
          if (col < 0 || col >= n) stop("partition contains an out-of-range column index.");
          blockProb += P(row, col);
        }

        if (a == 0) {
          reference = blockProb;
        } else if (std::abs(blockProb - reference) > tol) {
          return false;
        }
      }
    }
  }
  return true;
}

// lump_cpp(): builds the lumped (aggregated) transition matrix of a partition: the probability
// from block A to block B is the weighted average, over the states of A, of the probability of going to
// B (weights = e.g. the stationary distribution; equal weights if they are all zero). Rows are finally
// renormalised to remove floating-point drift.
// [[Rcpp::export(.lump_cpp)]]
NumericMatrix lump_cpp(NumericMatrix P, List partition, NumericVector weights) {
  int n = P.nrow();
  if (P.ncol() != n) stop("P must be a square transition matrix.");
  if (weights.size() != n) stop("weights length must match the number of states.");

  int k = partition.size();
  NumericMatrix P_lumped(k, k);

  for (int ci = 0; ci < k; ++ci) {
    IntegerVector src = partition[ci];
    if (src.size() == 0) stop("partition blocks must be non-empty.");

    double w_sum = 0.0;
    for (int a = 0; a < src.size(); ++a) {
      int row = src[a];
      if (row < 0 || row >= n) stop("partition contains an out-of-range row index.");
      if (weights[row] > 0.0) w_sum += weights[row];
    }

    for (int cj = 0; cj < k; ++cj) {
      IntegerVector dest = partition[cj];
      double block_sum = 0.0;

      for (int a = 0; a < src.size(); ++a) {
        int row = src[a];
        double row_to_block = 0.0;
        for (int b = 0; b < dest.size(); ++b) {
          int col = dest[b];
          if (col < 0 || col >= n) stop("partition contains an out-of-range column index.");
          row_to_block += P(row, col);
        }

        if (w_sum > 0.0 && weights[row] > 0.0) {
          block_sum += (weights[row] / w_sum) * row_to_block;
        } else if (w_sum <= 0.0) {
          block_sum += row_to_block / static_cast<double>(src.size());
        }
      }
      P_lumped(ci, cj) = block_sum;
    }
  }

  // Guard against tiny floating-point drift so rows sum to one.
  for (int i = 0; i < k; ++i) {
    double rsum = 0.0;
    for (int j = 0; j < k; ++j) rsum += P_lumped(i, j);
    if (rsum > 0.0) {
      for (int j = 0; j < k; ++j) P_lumped(i, j) /= rsum;
    }
  }

  return P_lumped;
}
