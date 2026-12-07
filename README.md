# Sparse SDR for Block-Missing Multimodal Data

Core R functions for sparse sufficient dimension reduction with block-missing predictors.

| File | Purpose |
| --- | --- |
| `estimation_helpers.R` | Creates response slices and estimates covariance matrices and matrices used to construct method-specific kernels. |
| `evaluation.R` | Measures subspace and loading recovery and computes nearest-neighbor prediction error. |
| `fitting.R` | Tunes and refits a method, and runs one simulation replication. |
| `phd_estimators.R` | Builds matrix pairs for PHD and residual-based PHD under different missing-data approaches. |
| `save_estimators.R` | Builds matrix pairs for SAVE under different missing-data approaches. |
| `sir_estimators.R` | Builds matrix pairs for SIR under block-missing data. |
| `sparse_dr_solver.R` | Implements [Li's (2007) penalized sparse dimension-reduction algorithm](https://doi.org/10.1093/biomet/asm044) using a method-specific matrix pair. |
| `tuning.R` | Searches estimator and penalty parameters using validation prediction error. |

The SIR, SAVE, and PHD estimator files include competing complete-case, available-case, and imputation-based approaches alongside the proposed shrinkage estimators.

The functions use the R packages [`glmnet`](https://cran.r-project.org/package=glmnet) and [`FNN`](https://cran.r-project.org/package=FNN); the soft-imputation estimators also use [`softImpute`](https://cran.r-project.org/package=softImpute).
