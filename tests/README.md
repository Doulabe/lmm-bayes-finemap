# Tests

Numerical checks, run from the repository root.

```bash
Rscript sim/validate_lmm_bayes.R              # Bayes-factor checks V1-V6 (appendix)
Rscript sim/bench_full/88_nbhd_validation.R   # low-rank kernel updates against brute force
Rscript examples/nbhd_example.R               # end-to-end run on a simulated region
```
