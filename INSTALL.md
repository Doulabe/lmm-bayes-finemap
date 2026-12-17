# Installation

## System requirements

- **R** ≥ 4.0  (tested on R 4.4 arm64 / x86_64)
- A C/C++ compiler (for the `Rcpp` dependency of some comparator
  packages); on macOS install Xcode command-line tools, on Linux any
  recent gcc/clang.
- Enough RAM for an `n × n` GRM eigendecomposition: ~8 GB suffices for
  $n \le 3{,}000$ used in the benchmark.

## R package dependencies

### Core (always required)

```r
install.packages("statmod")
```

- `statmod` — Gauss–Legendre quadrature nodes/weights.

### Tables and figures

```r
install.packages(c("dplyr", "data.table", "ggplot2"))
```

### External comparator methods (benchmark)

```r
install.packages(c("susieR", "rrBLUP", "BGLR", "hibayes"))
```

- `susieR` — Sum-of-Single-Effects credible-set comparator (Wang et al.,
  2020).
- `rrBLUP` — REML estimator used by the FaST-LMM-equivalent comparator
  and by the plug-in REML sensitivity evaluation of delta.
- `BGLR` — provides the BayesB comparator (`model = "BayesB"`).
- `hibayes` — provides the BayesR comparator (`ibrm(method = "BayesR")`).
- `data.table` — used by the table script `104_geuvadis_tables.R`.

All packages are on CRAN; no GitHub-only dependencies.

### Command-line tools

`bcftools` (with remote file access), `curl` and `awk` are needed only to build
the genotype inputs (`00b_prepare_1000g_panels.R`, `26_geuvadis_eqtl.R`,
`26c_geuvadis_yri_windows.R`).

## BLAS thread control (critical on macOS)

The framework uses `parallel::mclapply` for cross-replicate
parallelism with one thread per worker.  Accelerate (macOS) and
OpenBLAS (Linux) default to multi-threaded BLAS, which **collides
catastrophically** with `mclapply` and produces ~10–100× slowdowns
plus silent worker crashes.  **Always pin to one thread per worker
before launching any benchmark script**:

```bash
export OMP_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
```

These environment variables must be set in the shell that invokes
`Rscript`, not in the script itself.

## Quick verification

After installing dependencies, run the validation suite to confirm
the framework is operational:

```bash
Rscript sim/validate_lmm_bayes.R
```

The script runs five checks (V1–V5) and prints the values reported in
supplementary Table S1. Expected output: a difference below `1e-10` in V1,
`0 / 50` candidates with log BF > 3 in V3, and 11 exact recoveries out of 20
with a mean recall of 1 in V5. Total runtime $\sim 7$ minutes on a single CPU
core.

## Reproducing the manuscript benchmark

See [`REPRODUCE.md`](REPRODUCE.md), which gives the command of every table
and figure.

For a quick demo (reference cell, $B = 10$ replicates), use:

```bash
Rscript sim/bench_full/01_scaling_n.R --n 1000 --sg 0 --B 10
```

Output goes to `results/bench_full/01_scaling_n/`.

## Common issues

| Symptom | Cause | Fix |
|---|---|---|
| `Rscript` jobs hang at ~0% CPU | Accelerate BLAS thread contention | Set `OMP_NUM_THREADS=1` etc. (see above) |
| Silent failures, `K_hat = 0` everywhere | `requireNamespace("rrBLUP")` race in workers | Pre-load `rrBLUP` in parent process before `mclapply` (already done in `08b_fix_fastlmm_failures.R`) |
| `eigen()` errors at large $n$ | Insufficient RAM | Reduce `K_max` or use a machine with more RAM |
| `parse error` in `label_parsed` | Old ggplot2 (<3.4) | Update: `install.packages("ggplot2")` |
