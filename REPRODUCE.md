# Reproducing the tables and the figure

This guide gives, for every table and figure of the manuscript, the command
that writes it and the runs it depends on. Table numbers are those of the
manuscript.

## Conventions

- Every command is run from the repository root.
- The run scripts write per-replicate `.rds` files and summary `.csv` files
  under `results/bench_full_exact/`. They are checkpointed per replicate and
  can be interrupted and restarted.
- The table scripts read these summaries only. They do not refit anything.
- `CBF_TABLE_DIR` sets the directory of the LaTeX tables written by scripts
  `95_`, `96_`, `99_` and `106_` (default `results/tables`). The other table
  scripts write next to their inputs, as listed below.
- `CBF_GEU_PHENO=adjusted` selects the phenotype of the application (rank-based
  inverse normal transform, then residuals on sex and subpopulation). Outputs
  then carry the suffix `_adj`.
- The genotype inputs are built once, as described in *Input data* below.
- `LOCUS_CHR1` and `LOCUS_CHR6` give the paths of the two 1000 Genomes panels
  (see *Data* in `README.md`).
- `--cores` is the number of parallel processes of a run script.

## Software

R 4.4.3 with `susieR` 0.14.2, `rrBLUP` 4.6.3, `BGLR` 1.1.4, `hibayes` 3.1.0,
`data.table` and `ggplot2`.

SuSiE-inf is not an R package. The results use the Python code of
<https://github.com/FinucaneLab/fine-mapping-inf>, release `fine-mapping-inf
v1.2` (SuSiE-inf v1.4, file `susieinf/susieinf.py`), with Python 3.9,
`numpy` 2.0.2 and `scipy` 1.13.1. Settings: `L = 10`, method of moments (the
default of the package), 95% credible sets with purity 0.5, one lead variant
(largest PIP) per credible set. In the commands below, `<susieinf>` is the
directory that contains `susieinf.py`.

## Input data

```bash
Rscript sim/bench_full/00b_prepare_1000g_panels.R      # 1000 Genomes panels, Tables 4, S3, S4, S6, S9 and S12
Rscript sim/bench_full/26_geuvadis_eqtl.R              # European genotypes of the eight windows, Tables 5 to 7
Rscript sim/bench_full/26c_geuvadis_yri_windows.R      # Yoruba genotypes of the same windows, Tables 5 and 6
```

The sample lists, the covariates and the lists of variants are in `data/`. The
two E-GEUV-1 files named in the *Data* section of `README.md` must be in
`data/geuvadis/` before the second command.

## Main text

| Table or figure | Written by | File |
|---|---|---|
| Table 1, summary of the methods | descriptive, no computation | |
| Table 2, simulation designs | descriptive. The designs are coded in `00_config.R`, `102_geuvadis_structured.R` and `103_geuvadis_dose.R` | |
| Table 3, controlled design | `95_nbhd_tables.R`, then `99_nbhd_tables_extra.R` | `tab_primary_aggregate.tex` |
| Table 4, exclusion rule and stopping convention | `99_nbhd_tables_extra.R`, console block *exclusion rule x stopping convention* | cell means and paired contrasts printed |
| Table 5, strength of the regional background | `104_geuvadis_tables.R` | `results/bench_full_exact/69_geuvadis_tables/tab_geuvadis_dose.tex` |
| Figure 1, dose-response | `105_nbhd_figures.R` | `results/figures/fig_geuvadis_dose.pdf` |
| Table 6, exact identification | `112_geuvadis_priors_table.R` | `results/bench_full_exact/70_geuvadis_priors/tab_geuvadis_exact.tex` |
| Table 7, GEUVADIS application | `96_geuvadis_nbhd_table.R` | `tab_geuvadis_eqtl.tex` |

### Table 3 (and Tables S2, S5, S8, S11, S12)

```bash
# stored campaign of the comparators (SuSiE, BayesB, BayesR, LMM scan, candidate-only background)
Rscript sim/bench_full/01_scaling_n.R
Rscript sim/bench_full/02_scaling_rho.R
Rscript sim/bench_full/03_arch.R
Rscript sim/bench_full/04_scaling_m.R
Rscript sim/bench_full/30_exact_rerun.R --cores 5
Rscript sim/bench_full/50_bayesr_long_controlled.R --cores 5
# fixed-kernel and least-squares arms, SuSiE decision rules
Rscript sim/bench_full/59_fixed_kernel_baselines.R
Rscript sim/bench_full/59c_fixed_kernel_axes.R --cores 6
Rscript sim/bench_full/68_susie_decision_rules.R --cores 6
# CBF-LMM on the same replicates
Rscript sim/bench_full/90_controlled_nbhd.R --cores 4 --max_n 1000            # 100 replicates per cell
Rscript sim/bench_full/90_controlled_nbhd.R --cores 2 --nrep 30                # adds the cells at n = 3000, 30 replicates
# tables
Rscript sim/bench_full/95_nbhd_tables.R
Rscript sim/bench_full/99_nbhd_tables_extra.R
```

Each dataset is regenerated from its seed and the causal set is checked
against the stored one before any fit, so that all methods of a table are
scored on the same replicates. At `n = 3000` every method is restricted to
the 30 replicates on which CBF-LMM ran.

### Table 4 (and Tables S3, S4, S6, S9)

```bash
export LOCUS_CHR1=data/1000g/locus_chr1_1000g.rds
export LOCUS_CHR6=data/1000g/locus_chr6_1000g.rds
Rscript sim/bench_full/42_semisynth_matching.R --cores 5 --B 200      # datasets, candidate-only background, external comparators
Rscript sim/bench_full/51_bayesr_long_secondary.R --cores 5           # BayesR at the long chain length
Rscript sim/bench_full/80_semisynth_design_choices.R --cores 2        # fixed-kernel arms, least squares, SuSiE rules
Rscript sim/bench_full/89_semisynth_nbhd.R --cores 4                  # CBF-LMM, primary
Rscript sim/bench_full/89_semisynth_nbhd.R --cores 4 --sens           # thresholds, screening size, own-kernel stopping
Rscript sim/bench_full/100_semisynth_t1_same.R --cores 4              # minimal exclusion under both stopping conventions
Rscript sim/bench_full/95_nbhd_tables.R
Rscript sim/bench_full/99_nbhd_tables_extra.R
```

The four cells of Table 4 are rows of `tab_sens_semisynth.tex`. The paired
contrasts and the interaction quoted in the text are printed by
`99_nbhd_tables_extra.R`.

### Table 5 and Figure 1

```bash
Rscript sim/bench_full/102_geuvadis_structured.R --cores 4 --B 30     # no background, 30 replicates per window
Rscript sim/bench_full/103_geuvadis_dose.R --cores 4 --B 25           # four background variances, 25 replicates per window
# SuSiE-inf on the same replicates
Rscript sim/bench_full/108_geuvadis_dose_susieinf.R export
python3 sim/bench_full/108_run_susieinf.py <susieinf> 4
Rscript sim/bench_full/108_geuvadis_dose_susieinf.R score
# table, paired differences, figure
Rscript sim/bench_full/104_geuvadis_tables.R
Rscript sim/bench_full/105_nbhd_figures.R
```

`103_geuvadis_dose.R` fits CBF-LMM, the candidate-only background, the
fixed-kernel arms, least squares, SuSiE and SuSiE after LMM whitening. The
seed of a replicate is `20261208 + 1000 b + 100000 w` for replicate `b` of
window `w`, and it is common to the four background variances. The
`export` step of script `108_` regenerates the phenotypes from these seeds,
checks the causal sets against the stored ones and writes the genotypes and
phenotypes read by the Python script. The SuSiE-inf row of Table 5 and its
paired differences are therefore computed on the replicates of the other
rows. The paired differences of the text are in
`results/bench_full_exact/69_geuvadis_tables/dose_paired.csv`, and the
differences by window at background variance 0.50, with the means obtained
when one window is removed, in `dose050_bylocus_paired.csv`.

### Table 6 (and Table S15)

```bash
Rscript sim/bench_full/108_geuvadis_dose_susieinf.R export            # if not already done
Rscript sim/bench_full/109_geuvadis_priors.R export
Rscript sim/bench_full/109_geuvadis_priors.R fit --cores 4
python3 sim/bench_full/109_run_susieinf_priors.py <susieinf> 4
Rscript sim/bench_full/109_geuvadis_priors.R score
Rscript sim/bench_full/112_geuvadis_priors_table.R
```

The prior scenarios are defined in the header of `109_geuvadis_priors.R`.
The prior probabilities of a replicate are drawn with the seed
`20261215 + 1000 b + 100000 w` and are common to the two background
variances. CBF-LMM ranks by `log BF + logit(pi_j)`. SuSiE and SuSiE-inf
receive the prior weights `pi_j / sum(pi)`. Table 6 is the uniform scenario
of the same output.

### Table 7 (and Table S16)

```bash
export CBF_GEU_PHENO=adjusted
Rscript sim/bench_full/26_geuvadis_eqtl.R                             # data preparation, eight loci
Rscript sim/bench_full/26b_geuvadis_susie_cs.R                        # SuSiE credible sets
Rscript sim/bench_full/34_geuvadis_exact.R                            # candidate-only background
Rscript sim/bench_full/59b_geuvadis_conditional_baselines.R           # fixed kernel and least squares
Rscript sim/bench_full/91_geuvadis_nbhd.R                             # CBF-LMM at t = 0.10, 0.25, 0.50
Rscript sim/bench_full/96_geuvadis_nbhd_table.R                       # Table 7
Rscript sim/bench_full/107_geuvadis_delta.R                           # REML variance ratios quoted in the text
Rscript sim/bench_full/110_geuvadis_tss_prior.R                       # prior based on the distance to the TSS
Rscript sim/bench_full/111_geuvadis_tss_table.R                       # Table S16
```

Table S16 is written to
`results/bench_full_exact/60_geuvadis_nbhd_adj/tab_geuvadis_tss.tex`.

## Supplementary material

| Table | Written by | File | Runs |
|---|---|---|---|
| S1, validation checks | console output of the scripts listed in *Table S1* below | typed | none |
| S2, controlled design by cell | `95_nbhd_tables.R`, then `99_nbhd_tables_extra.R` | `tab_controlled_by_cell.tex` | as Table 3 |
| S3, 1000 Genomes panels | `95_nbhd_tables.R` | `tab_primary_semisynth.tex` | as Table 4 |
| S4, results by panel | `99_nbhd_tables_extra.R` | `tab_semisynth_bylocus_primary.tex` | as Table 4 |
| S5, BayesB and BayesR, controlled design | `95_nbhd_tables.R`, then `99_nbhd_tables_extra.R` | `tab_mcmc_controlled.tex` | as Table 3 |
| S6, BayesB and BayesR, 1000 Genomes panels | `95_nbhd_tables.R` | `tab_mcmc_semisynth.tex` | as Table 4 |
| S7, causal variants in the same block | `99_nbhd_tables_extra.R` | `tab_correlated_causals.tex` | `45_correlated_causals.R --cores 5 --B 100`, then `98_corr_causals_nbhd.R --cores 3 --B 50` |
| S8, recall at a common list size | `99_nbhd_tables_extra.R` | `tab_primary_topk.tex` | `10_`, `10b_`, `19_`, `32_topk_exact.R --cores 5` (comparators), then `93_topk_nbhd.R --cores 4 --max_n 1000` and `93_topk_nbhd.R --cores 2 --nrep 30` (adds the cells at `n = 3000`, 30 replicates) |
| S9, sensitivity on the 1000 Genomes panels | `99_nbhd_tables_extra.R` | `tab_sens_semisynth.tex` | as Table 4 |
| S10, runtime | CBF-LMM row from the console line *pooled over the two regimes* of `99_nbhd_tables_extra.R`. Other rows from `36_make_exact_tables.R`, file `results/bench_full_exact/tables_exact/tab_primary_runtime.tex`, where the row named CBF-LMM is the candidate-only background | assembled | as Table 3 |
| S11, sensitivity on the reference configuration | `99_nbhd_tables_extra.R` | `tab_sens_reference.tex` | as Table 3, then `97_nbhd_tau_gamma.R --cores 4 --nrep 51` |
| S12, decision rules of SuSiE | `99_nbhd_tables_extra.R` | `tab_pip_thresholds.tex` | `68_susie_decision_rules.R`, `80_semisynth_design_choices.R` |
| S13, chain length of BayesB and BayesR | `106_mcmc_stability_table.R` | `tab_mcmc_stability.tex` | `44_mcmc_stability.R --cores 5 --B 10` |
| S14, prior scenarios | descriptive, coded in `109_geuvadis_priors.R` | | |
| S15, prior inclusion probabilities | `112_geuvadis_priors_table.R` | `results/bench_full_exact/70_geuvadis_priors/tab_geuvadis_priors.tex` | as Table 6 |
| S16, prior based on the distance to the TSS | `111_geuvadis_tss_table.R` | `results/bench_full_exact/60_geuvadis_nbhd_adj/tab_geuvadis_tss.tex` | as Table 7 |
| S17, software and settings of the comparators | descriptive | | |

Files without a directory are written to `CBF_TABLE_DIR`.

### Table S1

| Row | Script |
|---|---|
| closed form, global null, stepwise recovery | `sim/validate_lmm_bayes.R` (checks V1, V3 and V5) |
| quadrature at the first step, grid refinement | `88b_quadrature_checks.R` |
| quadrature on complete paths | `117_grid_check.R controlled --cores 4` |
| prior truncation | `46_delta_bounds.R --cores 4` |
| nesting, low-rank updates | `88_nbhd_validation.R` |

`117_grid_check.R geuvadis` compares the two grids on the 1,040 replicates of
the GEUVADIS design and needs the `export` step of script `108_`.
`117_grid_check.R loci` does the same at the eight loci and needs the
selections of script `91_`.

## Checking a set of tables

With the results in place, the tables of the controlled design, of the 1000
Genomes panels and of the application are rewritten in a few minutes.

```bash
export CBF_TABLE_DIR=results/tables
Rscript sim/bench_full/95_nbhd_tables.R
Rscript sim/bench_full/99_nbhd_tables_extra.R
Rscript sim/bench_full/106_mcmc_stability_table.R
CBF_GEU_PHENO=adjusted Rscript sim/bench_full/96_geuvadis_nbhd_table.R
Rscript sim/bench_full/104_geuvadis_tables.R
Rscript sim/bench_full/112_geuvadis_priors_table.R
CBF_GEU_PHENO=adjusted Rscript sim/bench_full/111_geuvadis_tss_table.R
Rscript sim/bench_full/105_nbhd_figures.R
```
