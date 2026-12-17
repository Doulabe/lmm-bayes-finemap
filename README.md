# CBF-LMM: adaptive polygenic backgrounds for stepwise variable selection in linear mixed models

Code of the manuscript

> K. N. Doulabe and L. Lakhal-Chaieb, *Adaptive polygenic backgrounds for stepwise
> variable selection in linear mixed models*, 2026.

**CBF-LMM** is a stepwise procedure that refines a candidate region into a
short set of conditionally supported variants. At each step, the selected
variants enter as fixed effects and each candidate is assessed by a
closed-form conditional Bayes factor under a linear mixed model whose kernel
is specific to that candidate. The kernel is built from the regional markers
outside the LD neighbourhood (`r^2 >= t`, default `t = 0.25`) of the candidate
and of the selected variants, so that neither the tested variant nor its
proxies contribute to the background against which it is assessed.

- **Kernels**: one eigendecomposition of `X X'`, then a low-rank Woodbury
  update per excluded set.
- **Ranking**: conjugate Bayes factor with the variance-component ratio
  marginalised by Gauss-Legendre quadrature (`delta_eval = "marginal"`). The
  REML plug-in with the score statistic (`delta_eval = "reml"`,
  `rank_by = "score"`) is a sensitivity analysis.
- **Stopping**: profile-likelihood eBIC with both models fitted under the
  kernel of the enlarged model (`stop = "same"`). `stop = "path"`, each model
  under its own kernel, is a sensitivity analysis.
- **Screening**: the `top_c = 30` candidates with the largest conditional
  least-squares statistic are evaluated at each step.

The path-specific score is not a marginal posterior inclusion probability and
the selected set is not a credible set.

## Quick start

```r
source("R/CBF_LMM_exact.R"); source("R/CBF_LMM_nbhd.R")
# y: phenotype (length n); X: n x m matrix of standardized genotypes
fit <- CBF_LMM_stepwise_nbhd(y, X, thr = 0.25, top_c = 30L, K_max = 10L)
fit$indices
```

```bash
Rscript examples/nbhd_example.R      # simulated region, about a minute
```

## Paper-to-code mapping

| Paper | Code |
|---|---|
| CBF-LMM (primary) | `CBF_LMM_stepwise_nbhd()` in `R/CBF_LMM_nbhd.R` |
| REML plug-in and score ranking | same function, `delta_eval = "reml", rank_by = "score"` |
| Candidate-only background (comparator) | `CBF_LMM_stepwise_exact()` in `R/CBF_LMM_exact.R`, or `thr > 1, stop = "path"` |
| Fixed-kernel stepwise mixed model, with or without candidate exclusion, and least-squares forward selection (comparators) | `stepwise_baseline()` in `sim/bench_full/03_utils_fixed_kernel.R` |
| One-to-one LD-aware matching metric | `sim/bench_full/02_utils_matching.R` |

## Repository layout

```
R/
  LMM_core.R              Bayes-factor primitives and quadrature grid
  CBF_LMM_nbhd.R          leave-neighbourhood-out procedure (primary)
  CBF_LMM_exact.R         candidate-only background (comparator)
  LMM_stepwise_fast.R     batched stepwise engine used by the validation suite and 00_config.R
  LMM_reml_bf.R           REML plug-in evaluation used by that engine
examples/
  nbhd_example.R          primary procedure on a simulated region
  minimal_example.R       candidate-only background on a simulated region
data/                     sample and variant lists (no genotype, no expression)
sim/
  validate_lmm_bayes.R    numerical checks (supplementary Table S1)
  bench_full/             experiments and tables (below)
```

## Experiments

All scripts are run from the repository root and write to
`results/bench_full_exact/` (not tracked). [`REPRODUCE.md`](REPRODUCE.md) gives,
for every table and figure of the manuscript, the command that writes it and
the runs it depends on.

| Script (`sim/bench_full/`) | Content |
|---|---|
| `00_config.R` | simulation design, data generator and runners of the external comparators |
| `00b_prepare_1000g_panels.R` | builds the two 1000 Genomes panels |
| `26c_geuvadis_yri_windows.R` | extracts the Yoruba genotypes of the eight GEUVADIS windows |
| `90_controlled_nbhd.R`, `93_topk_nbhd.R` | controlled block-LD design and fixed-size ranking |
| `89_semisynth_nbhd.R` | 1000 Genomes semi-synthetic experiment (`--sens` for threshold and screening sensitivity) |
| `100_semisynth_t1_same.R` | stopping-rule ablation of the candidate-only background |
| `102_geuvadis_structured.R` | GEUVADIS windows (Europeans and Yoruba pooled) without background and with a regional background; the script also runs two other background regimes that the manuscript does not use |
| `103_geuvadis_dose.R` | strength of the regional background, paired across values |
| `108_geuvadis_dose_susieinf.R`, `108_run_susieinf.py` | SuSiE-inf on the replicates of `102_` and `103_` |
| `109_geuvadis_priors.R`, `109_run_susieinf_priors.py` | per-variant prior inclusion probabilities on the same replicates |
| `97_nbhd_tau_gamma.R` | slab variance and eBIC penalty on the reference cell |
| `98_corr_causals_nbhd.R` | causal variants sharing an LD block |
| `91_geuvadis_nbhd.R`, `96_geuvadis_nbhd_table.R` | GEUVADIS cis-eQTL application |
| `107_geuvadis_delta.R` | REML variance ratios at the eight loci |
| `110_geuvadis_tss_prior.R`, `111_geuvadis_tss_table.R` | application with a prior based on the distance to the TSS |
| `88_nbhd_validation.R` | validation of the low-rank kernel updates against brute force |
| `88b_quadrature_checks.R`, `46_delta_bounds.R`, `117_grid_check.R` | number of quadrature nodes and truncation of the prior on the variance ratio |
| `59_`, `59b_`, `59c_fixed_kernel_*.R` | fixed-kernel and least-squares comparators |
| `68_susie_decision_rules.R` | SuSiE read by credible-set lead and by PIP thresholds |
| `95_nbhd_tables.R`, `99_nbhd_tables_extra.R`, `106_mcmc_stability_table.R` | tables, written to `results/tables` or to `$CBF_TABLE_DIR` |
| `104_geuvadis_tables.R`, `112_geuvadis_priors_table.R` | tables of the GEUVADIS design, written next to their inputs |
| `105_nbhd_figures.R` | dose-response figure of the GEUVADIS design, written to `results/figures` |

The comparators that are not rerun by the scripts above are read from stored
results of the following scripts, on the same replicates.

| Script | Stored results |
|---|---|
| `01_`–`04_*.R`, `08_`, `08b_` | controlled design: SuSiE, BayesB, BayesR and the LMM scan |
| `30_exact_rerun.R`, `36_make_exact_tables.R`, `40_score_ablation_exact.R` | controlled design: candidate-only background, runtime |
| `10_`, `10b_`, `19_`, `32_topk_exact.R` | fixed-size ranking of the comparators |
| `42_semisynth_matching.R`, `matching_lib.R`, `45_correlated_causals.R` | 1000 Genomes panels and correlated causals: candidate-only background and external comparators |
| `80_semisynth_design_choices.R` | 1000 Genomes panels: fixed-kernel arms, least squares and SuSiE decision rules |
| `44_mcmc_stability.R`, `50_bayesr_long_controlled.R`, `51_bayesr_long_secondary.R`, `driver_bayesr2.sh` | BayesR at the long chain length, MCMC stability |
| `26_geuvadis_eqtl.R`, `26b_`, `34_geuvadis_exact.R`, `geuvadis_pos2rs.csv` | GEUVADIS data preparation, SuSiE credible sets, candidate-only background |

## Data

All inputs are public. No genotype or expression value is redistributed. The
folder `data/` ships the lists of samples and variants and the covariates that the
scripts read ([`data/README.md`](data/README.md)).

- **1000 Genomes panels** (`42_`, `51_`, `80_`, `89_`, `100_`). Two regional panels
  of the phase-3 EUR sample (`n = 503`, MAF >= 0.05, GRCh37), chromosome 1,
  50.0–51.5 Mb (`m = 1,493`) and chromosome 6, 44.0–45.0 Mb (`m = 2,143`).
  `00b_prepare_1000g_panels.R` builds them from the phase-3 VCF files. Each panel is
  an `.rds` list with `G` (n x m dosages 0/1/2), `R` (LD matrix) and `pos`. The
  environment variables `LOCUS_CHR1` and `LOCUS_CHR6` give their paths, with defaults
  `data/1000g/locus_chr1_1000g.rds` and `data/1000g/locus_chr6_1000g.rds`.
- **GEUVADIS** (`26_`, `91_`, `102_`, `103_`). Two files of ArrayExpress E-GEUV-1 are
  placed in `data/geuvadis/`, the expression levels
  (`GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz`) and the European list of best
  associations (`EUR373.gene.cis.FDR5.best.rs137.txt.gz`). `26_geuvadis_eqtl.R` writes
  the European genotypes of the eight cis windows to `data/geuvadis/loci/`, then
  `26c_geuvadis_yri_windows.R` writes the Yoruba genotypes of the same windows to
  `data/geuvadis/loci_yri/`.
  The application reported in the manuscript uses `CBF_GEU_PHENO=adjusted` for
  scripts `34_`, `59b_`, `91_`, `26b_` and `96_`: the expression is rank-based
  inverse normal transformed and residualized on sex and subpopulation, and the
  outputs are written with the suffix `_adj`.

## Installation

R >= 4.0 with the CRAN packages listed in [`INSTALL.md`](INSTALL.md)
(`susieR`, `rrBLUP`, `BGLR`, `hibayes`, `data.table` for the comparators and
tables). The method itself needs `statmod` only.

The results of the manuscript were obtained with R 4.4.3 and `susieR` 0.14.2,
`rrBLUP` 4.6.3, `BGLR` 1.1.4 and `hibayes` 3.1.0. SuSiE after LMM whitening
is run by `103_geuvadis_dose.R`, which whitens the outcome and the genotypes
by the kernel of the seven other windows before calling `susieR::susie`.
SuSiE-inf is run with the Python code of
<https://github.com/FinucaneLab/fine-mapping-inf> (release v1.2, SuSiE-inf
v1.4), as described in [`REPRODUCE.md`](REPRODUCE.md).

## Citation

```
@unpublished{Doulabe2026CBFLMM,
  author  = {Doulabe, Kossi N. and Lakhal-Chaieb, Lajmi},
  title   = {Adaptive polygenic backgrounds for stepwise variable
             selection in linear mixed models},
  note    = {Manuscript},
  year    = {2026}
}
```

## License

MIT, see [`LICENSE`](LICENSE).
