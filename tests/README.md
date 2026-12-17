# Tests

Numerical checks, run from the repository root.

```bash
Rscript sim/validate_lmm_bayes.R              # checks V1-V5 of the Bayes factor and of the stepwise procedure (supplementary Table S1)
Rscript sim/bench_full/88_nbhd_validation.R   # low-rank kernel updates against brute force
Rscript sim/bench_full/88b_quadrature_checks.R # number of quadrature nodes at the first step
Rscript examples/nbhd_example.R               # end-to-end run on a simulated region
```
