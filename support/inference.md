# Interval performance for Markov chains

Run `Rscript inst/examples/inference.R` from the repository root after installing this branch. The script sets seed 271828 and writes inference.csv in the current directory. These results use R 4.4 on macOS arm64. Elapsed times depend on machine load.

## Design

Each row summarizes 200 datasets and nominal 95% intervals. Methods share each dataset and the same plug-in estimate. The percentile bootstrap uses 199 parametric refits per dataset where fitting succeeded. This is a small study, so modest coverage differences are inconclusive.

* Small and rare DTMCs start at 0. The first uses 15 steps with transition probabilities (0 to 1, 1 to 0) of (0.30, 0.40). The second uses 100 steps with (0.02, 0.25). Both target the first probability.
* The near-reducible DTMC starts at 0 with 300 steps and both switching probabilities 0.01. The target is the stationary probability of 1, equal to 0.5.
* Each CTMC dataset follows 30 independent subjects from S to absorbing A or B with rates 0.25 and 0.75. The competing risks scenario targets the probability of A (0.25) with follow-up through time 5. The censored scenario targets the total exit rate (1) through time 0.5. Jump times are exact. Follow-up in the final state contributes exposure.

## Results

Coverage and mean width use finite intervals only. MCSE is the binomial plug-in standard error with denominator n, the number of such intervals. Exact 95% binomial limits quantify simulation uncertainty even for observed coverage of 100%. Failure is the fraction of datasets without an interval. Draw failure averages discarded bootstrap fractions across successful fits. Bias and RMSE use all finite point estimates, including those with invalid transform domains. Time covers the entire method call per attempted dataset in milliseconds.

| Scenario | Interval | n | Coverage | MCSE | MC limits | Width | Bias | RMSE | ms | Failure | Draw failure |
|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| censored | bootstrap | 200 | 0.9300 | 0.0180 | 0.8853–0.9612 | 1.1621 | 0.0382 | 0.3073 | 50.3800 | 0.0000 | 0.0000 |
| censored | identity | 200 | 0.9400 | 0.0168 | 0.8975–0.9686 | 1.1620 | 0.0382 | 0.3073 | 1.9300 | 0.0000 | — |
| censored | log | 200 | 0.9400 | 0.0168 | 0.8975–0.9686 | 1.2263 | 0.0382 | 0.3073 | 1.7150 | 0.0000 | — |
| competing | bootstrap | 200 | 0.9500 | 0.0154 | 0.9100–0.9758 | 0.3036 | 0.0140 | 0.0797 | 64.2050 | 0.0000 | 0.0000 |
| competing | identity | 200 | 0.9500 | 0.0154 | 0.9100–0.9758 | 0.3099 | 0.0140 | 0.0797 | 2.0000 | 0.0000 | — |
| competing | logit | 200 | 0.9800 | 0.0099 | 0.9496–0.9945 | 0.3057 | 0.0140 | 0.0797 | 1.8800 | 0.0000 | — |
| near-reducible | bootstrap | 191 | 0.7592 | 0.0309 | 0.6921–0.8180 | 0.6860 | 0.0427 | 0.2917 | 25.8400 | 0.0450 | 0.0915 |
| near-reducible | identity | 191 | 0.6702 | 0.0340 | 0.5986–0.7363 | 0.7249 | 0.0427 | 0.2917 | 1.7250 | 0.0450 | — |
| near-reducible | logit | 163 | 0.9080 | 0.0226 | 0.8528–0.9476 | 0.6957 | 0.0427 | 0.2917 | 1.6400 | 0.1850 | — |
| rare | bootstrap | 172 | 0.9302 | 0.0194 | 0.8813–0.9634 | 0.0548 | 0.0044 | 0.0148 | 22.6200 | 0.1400 | 0.1596 |
| rare | identity | 172 | 1.0000 | 0.0000 | 0.9788–1.0000 | 0.0613 | 0.0044 | 0.0148 | 1.5950 | 0.1400 | — |
| rare | logit | 172 | 0.9360 | 0.0187 | 0.8885–0.9676 | 0.0808 | 0.0044 | 0.0148 | 1.6700 | 0.1400 | — |
| small | bootstrap | 200 | 0.9350 | 0.0174 | 0.8914–0.9649 | 0.5996 | 0.0145 | 0.1568 | 24.6950 | 0.0000 | 0.0436 |
| small | identity | 200 | 0.9150 | 0.0197 | 0.8674–0.9497 | 0.5716 | 0.0145 | 0.1568 | 1.4700 | 0.0000 | — |
| small | logit | 198 | 0.9949 | 0.0050 | 0.9722–0.9999 | 0.5355 | 0.0145 | 0.1568 | 1.7200 | 0.0100 | — |

The near-reducible case illustrates selection effects. Logit covered 148 of 163 usable intervals, identity covered 128 of 191, and bootstrap covered 145 of 191. Counting missing intervals as unsuccessful gives 74%, 64%, and 72.5% of all attempts, respectively. Rare-transition Wald coverage of 100% excludes 28 datasets. The fitted generator or transition matrix can assign zero probability to an unobserved event, preventing bootstrap recovery of that transition. Transformations require interior estimates. Neither approach resolves nonregular inference.

## Exact-path example

```r
library(markovchain)
paths <- list(list(c("S", "A"), c(0, 1), endTime = 3),
              list(c("S", "B"), c(0, 2), endTime = 3),
              list("S", 0, endTime = 3))
targets <- list(rate = function(m) -m@generator["S", "S"],
                risk = function(m) m@generator["S", "A"] / -m@generator["S", "S"])
d <- deltaMethodProperties(paths, targets, "ctmc", absorbing = c("A", "B"),
                           transform = c("log", "logit"))
confint(d)
vcov(d)
logLik(d)
AIC(d)
BIC(d)
d$diagnostics
b <- bootstrapProperties(paths, targets, model = "ctmc", absorbing = c("A", "B"),
                         nboot = 199, seed = 5)
b$failures
```

The likelihood conditions on initial states. Only use information criteria with comparable observations and identifiable regular models. The legacy list fits remain unchanged in class. Phase-type EM already reports a likelihood and nominal parameter count. General phase-type representations may be nonidentifiable, so no generic inverse-information covariance is assumed.
