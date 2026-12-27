# markovchain

R package providing S4 classes, methods and functions to create, analyse, fit and simulate Markov chains:

- **Discrete time chains (DTMC)**: classification of states, stationary distributions, hitting and absorption, mixing diagnostics, maximum likelihood and Bayesian estimation, tests of the Markov property, homogeneity and order, bootstrap and delta method intervals, and state aggregation.
- **Continuous time chains (CTMC)**: simulation, transition probabilities, occupation times, absorption and rewards, phase-type distributions, sensitivity analysis, and maximum likelihood estimation from exact, censored or panel observations.
- **Higher-order and multivariate chains**, including mixture transition distribution (MTD) models.
- **Models**: queues, birth-death processes, random walks, chains built from a list of events, and (experimental) Markov decision processes.

## Install the current release from CRAN:

```r
install.packages('markovchain')
```

## Install the development version from GitHub:

```r
devtools::install_github('spedygiorgio/markovchain')
```

## A quick example

```r
library(markovchain)

# discrete time: tomorrow's weather given today's
weather <- new("markovchain", states = c("sunny", "rain"),
               transitionMatrix = matrix(c(0.8, 0.2,
                                           0.5, 0.5), nrow = 2, byrow = TRUE))
steadyStates(weather)

# continuous time: a machine that fails at rate 0.1 and is repaired at rate 2
machine <- new("ctmc", states = c("up", "down"),
               generator = matrix(c(-0.1, 0.1,
                                     2.0, -2.0), nrow = 2, byrow = TRUE))
steadyStates(machine)
probabilityatT(machine, t = 1, x0 = "up")
```

The vignettes, listed by `browseVignettes("markovchain")`, cover discrete time chains, continuous time chains, higher-order chains and worked examples checked against the literature.

<!-- badges: start -->
[![CRAN status](https://img.shields.io/cran/v/markovchain?label=CRAN)](https://CRAN.R-project.org/package=markovchain)
[![Downloads](https://cranlogs.r-pkg.org/badges/markovchain)](https://CRAN.R-project.org/package=markovchain)
[![R-CMD-check](https://github.com/spedygiorgio/markovchain/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/spedygiorgio/markovchain/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/spedygiorgio/markovchain/graph/badge.svg)](https://app.codecov.io/gh/spedygiorgio/markovchain)
<!-- badges: end -->

## License and citation

The package is distributed under the [MIT License](LICENSE), which permits commercial and non-commercial use, modification, distribution, and private use, provided the copyright notice and permission notice are retained in copies or substantial portions of the software.

If you use `markovchain` in published work, please cite the package as follows:

```r
citation("markovchain")
```

or in bibliography form:

```text
Spedicato, G. A. (2017). Discrete Time Markov Chains with R. The R Journal, 9(2), 84-104.
```

This citation is also provided in [inst/CITATION](inst/CITATION).
