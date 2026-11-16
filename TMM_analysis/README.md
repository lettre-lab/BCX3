# TMM rare-variant aggregate replication (BCX3) — code

Site-specific file paths have been replaced by `/path/to/...` placeholders. No other part of the code
was changed.

## `STAAR_R/` — STAARpipeline R scripts (TMM)

These scripts are based on the STAARpipeline-Tutorial (https://github.com/li-lab-genetics/STAARpipeline-Tutorial).
Refer to the tutorial for the preparation steps (aGDS files, functional annotation, sparse GRM, `jobs_num.Rdata`)
and for how to run each script.

| Order | File | Content |
|---|---|---|
| 0 | `STAARpipeline_Pheno_Cov.r` | Merges the phenotype (`val_z`) with the covariate file (`cov`) and keeps participants aged > 19 years; writes `pheno_cov.txt`. |
| 1 | `STAARpipeline_Null_Model.r` | Fits the STAAR null model (`fit_nullmodel`, sparse GRM, `kins_cutoff = 0.05`). Arguments: phenotype file, sparse GRM, output path, output name, ID column. |
| 2 | `STAARpipeline_Individual_Analysis.r` | Single-variant analysis (array job). |
| 3 | `STAARpipeline_Gene_Centric_Coding.MAF.to.r` | Gene-centric coding analysis (array job). The MAF cutoff is given as the 12th argument (`MAF_max`; 0.001 for MAF < 0.1%) and passed to `rare_maf_cutoff`; genes with at least two rare variants (`rv_num_cutoff = 2`) are tested. |
| 3 | `STAARpipeline_Gene_Centric_Coding_Long_Masks.MAF.to.r` | Same as above for the large genes excluded from the main array jobs. |
| 4 | `STAARpipelineSummary_Individual_Analysis.r` | Summary of the single-variant analysis. |
| 4 | `STAARpipelineSummary_Gene_Centric_Coding.r` | Summary of the gene-centric coding analysis (pLoF, pLoF+D, missense, disruptive missense and synonymous masks). |

The usage example at the top of each script (commented out) lists its arguments in order.

Covariates: the `fit_nullmodel` formula in `STAARpipeline_Null_Model.r` uses the columns of the TMM covariate
file (`age`, `age2`, `sex`, `PC1`–`PC10`, `cohort_name`, `sequencer_name`, `BML0SLI1`). Edit the formula to match
the covariates of your own data.

| Placeholder | Content |
|---|---|
| `/path/to/STAAR` | STAARpipeline working directory (`Association/s0_prep` holds `agds_dir.Rdata`, `jobs_num.Rdata`, `Annotation_name_catalog.Rdata`, `sm.Rdata`) |
| `/path/to/STAARpipeline-Tutorial` | directory holding these R scripts |
| `/path/to/conda_env/STAARppl`, `/path/to/Rlib` | R environment / library with STAARpipeline |
| `/path/to/pheno.txt`, `/path/to/cov.txt`, `/path/to/pheno_cov.txt` | phenotype, covariate and merged files |

## `Rare_Variant_coding_UKBB_vs_TMM/plot_coding_UKBB_vs_TMM_STAARO.R`

Scatter plot of UKBB vs TMM STAAR-O P for coding aggregates and the replication level by trait. Required input
columns and output directories are listed at the top of the script.
