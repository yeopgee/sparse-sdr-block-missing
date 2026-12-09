# Sparse SDR for Block-Missing Multimodal Data

Core R functions for sparse sufficient dimension reduction with block-missing predictors.

| File | Purpose |
| --- | --- |
| `estimation_helpers.R` | Creates response slices and estimate matrices used to construct method-specific kernels. |
| `evaluation.R` | Measures subspace and loading recovery and computes nearest-neighbor prediction error used for tuning |
| `fitting.R` | Tunes and refits a method, and runs one simulation replication. |
| `phd_estimators.R` | Builds matrix pairs for y-based and residual-based PHD under different missing-data approaches. |
| `save_estimators.R` | Builds matrix pairs for SAVE under different missing-data approaches. |
| `sir_estimators.R` | Builds matrix pairs for SIR underdifferent missing-data approaches. |
| `sparse_dr_solver.R` | Implements a sparse dimension-reduction solver for method-specific matrix pairs. |
| `tuning.R` | Selects regularization and penalty parameters using validation prediction error. |

The SIR, SAVE, and PHD estimator files include competing complete-case, available-case, and imputation-based approaches alongside the proposed shrinkage estimators.

The functions use the R packages [`glmnet`](https://cran.r-project.org/package=glmnet) and [`FNN`](https://cran.r-project.org/package=FNN); the soft-imputation estimators also use [`softImpute`](https://cran.r-project.org/package=softImpute).
