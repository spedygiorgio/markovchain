# Delta method covariance benchmarks

From the repository root, install this branch into a library on the R search
path and run the commands below. Keep upstream commit `09f545e` available
locally for the full-function comparison. Requires R with package dependencies,
Git, and Python 3.9+ on macOS or Linux. No extra R packages are used.

```sh
R CMD INSTALL .
Rscript support/delta-equivalence.R
python3 support/delta-bench.py > results.csv
```

Each pair uses a fixed seed, integer counts, four outputs, and either all
eligible transitions or two cyclic outgoing edges per state. During the
kernel measurement both methods use the same random Jacobian. The full
measurement uses four transition or generator entries, so it includes fitting,
validation, numerical differentiation and object construction. It sources
the original function from Git and the current function from disk with the
same installed package helpers. It suppresses sampling-zero warnings only
during measurement. Each pair compares all 16 covariance entries with relative
tolerance 1e-9 or absolute tolerance 1e-12.

Times are medians of three wall-clock batches after a warm-up. The batch size
is 1 for full calls or large dense baselines, 10 for intermediate dense
baselines and 100 otherwise. Peak RSS comes from wait4 in a **separate fresh
process** running one call. It includes R startup, libraries and inputs.
Small differences in RSS are noisy. The CSV records milliseconds per call and
MiB per process. The scripts run sequentially. Avoid competing workloads.

## Covariance identity and cost

Write d for the number of statistics, p for the number of retained parameters,
and b for the largest retained origin block. Upstream creates a p by p
matrix using outer and nested ifelse for discrete time, or diag for continuous
time. Both feed a general matrix product followed by multiplication by the
transposed Jacobian. Only the d by d statistic covariance is returned.

For independent fully observed rates, multiply column j by
q_j / sqrt(N_j) = sqrt(N_j) / T_j and take the cross-product with the
transpose. This avoids squaring exposures. For a multinomial origin with
total n, retained probabilities u, derivatives B, mean m = B u and reference
mass r = 1 - sum(u), the contribution is

```
[B diag(u) B' - m m'] / n
  = [sum_j u_j (B_j - m)(B_j - m)' + r m m'] / n.
```

The omitted category has derivative zero in reduced coordinates. Its mass
cannot be discarded. The public fit retains all positive categories in
estimated rows, so it supplies exact zero reference mass. Structural zeros
have zero weight and fixed absorbing rows contribute nothing.

Dense propagation costs O(d p^2 + d^2 p) arithmetic and O(p^2) parameter
storage. Structured cross-products take O(d^2 p) arithmetic plus grouping.
Extra workspace excluding inputs and the returned covariance is O(d p)
for rates and O(p + d b + d^2) for multinomial blocks, including grouping
indices and transient cross-products. The full function still stores the
dense Jacobian, state matrices and output, and evaluates two perturbations
per positive free parameter. Sparse here describes the support of the chain.

## Measurements

R 4.4.3, macOS arm64, R BLAS. The raw values are in [delta-results.csv](delta-results.csv).
The separate equivalence script also checked 40 stationary-distribution fits
on randomly generated 3 to 7 state chains against 09f545e. Estimates and
Jacobian entries matched exactly. Maximum absolute differences were 1.74e-18
for covariance, 1.39e-17 for SEs and 1.12e-16 for interval endpoints (rounded
up). The entrywise acceptance bound was 1e-12 + 1e-9 times the absolute
baseline value.

Each pair below gives the dense baseline first and the structured method
second. Kernel rows isolate covariance propagation. Full rows include
finite differences, which dominate many cases. At 8 states the sparse DTMC
kernel was slower with grouping. At 24 states both sparse full calls were
slightly slower, and the dense CTMC full call had higher observed peak RSS.
These single-machine results cannot establish small performance differences.

| Scope | Model | Support | States | Parameters | Time (ms) | Peak RSS (MiB) |
|---|---|---|---:|---:|---:|---:|
| kernel | dtmc | dense | 8 | 64 | 0.30626 / 0.029552 | 78.2 / 81.91 |
| kernel | dtmc | dense | 20 | 400 | 8.631 / 0.0705 | 109.64 / 80.33 |
| kernel | dtmc | dense | 40 | 1600 | 158.35 / 0.18384 | 311.0 / 77.91 |
| kernel | dtmc | sparse | 8 | 16 | 0.027068 / 0.032761 | 82.05 / 85.45 |
| kernel | dtmc | sparse | 20 | 40 | 0.10081 / 0.058029 | 77.73 / 77.59 |
| kernel | dtmc | sparse | 40 | 80 | 0.4181 / 0.09938 | 82.61 / 84.75 |
| kernel | ctmc | dense | 8 | 56 | 0.0090408 / 0.0033402 | 82.36 / 68.72 |
| kernel | ctmc | dense | 20 | 380 | 0.2336 / 0.015602 | 83.45 / 63.06 |
| kernel | ctmc | dense | 40 | 1560 | 3.8049 / 0.059772 | 93.89 / 69.67 |
| kernel | ctmc | sparse | 8 | 16 | 0.0033998 / 0.0019002 | 82.81 / 68.72 |
| kernel | ctmc | sparse | 20 | 40 | 0.0059199 / 0.00283 | 75.23 / 63.09 |
| kernel | ctmc | sparse | 40 | 80 | 0.01533 / 0.0041795 | 83.09 / 68.84 |
| full | dtmc | dense | 8 | 64 | 17.392 / 16.729 | 284.69 / 280.05 |
| full | dtmc | dense | 16 | 256 | 108.48 / 111.97 | 344.45 / 337.92 |
| full | dtmc | dense | 24 | 576 | 376.49 / 362.9 | 414.09 / 389.86 |
| full | dtmc | sparse | 8 | 16 | 4.8211 / 4.5831 | 276.08 / 285.73 |
| full | dtmc | sparse | 16 | 32 | 12.534 / 12.851 | 276.31 / 268.92 |
| full | dtmc | sparse | 24 | 48 | 29.295 / 30.147 | 284.41 / 285.23 |
| full | ctmc | dense | 8 | 56 | 11.136 / 14.687 | 290.89 / 283.7 |
| full | ctmc | dense | 16 | 240 | 70.56 / 69.639 | 289.88 / 286.67 |
| full | ctmc | dense | 24 | 552 | 139.1 / 126.02 | 371.34 / 377.89 |
| full | ctmc | sparse | 8 | 16 | 3.6299 / 4.101 | 275.44 / 285.62 |
| full | ctmc | sparse | 16 | 32 | 6.8579 / 7.112 | 277.89 / 273.53 |
| full | ctmc | sparse | 24 | 48 | 10.86 / 10.981 | 281.12 / 257.8 |
