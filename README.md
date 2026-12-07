# Sparse SDR for Block-Missing Multimodal Data

Core R functions for sparse sufficient dimension reduction with block-missing predictors.

| File | Purpose |
| --- | --- |
| `estimation_helpers.R` | Creates response slices and estimates covariance matrices and method-specific matrices. |
| `evaluation.R` | Measures subspace and loading recovery and computes nearest-neighbor prediction error. |
| `fitting.R` | Tunes and refits a method, and runs one simulation replication. |
| `phd_estimators.R` | Builds matrix pairs for PHD and residual-based PHD under different missing-data approaches. |
| `save_estimators.R` | Builds matrix pairs for SAVE under different missing-data approaches. |
| `sir_estimators.R` | Builds matrix pairs for SIR under different missing-data approaches. |
| `sparse_dr_solver.R` | Solves the penalized sparse dimension-reduction problem from a matrix pair. |
| `tuning.R` | Searches estimator and penalty parameters using validation prediction error. |

The functions use the R packages `glmnet` and `FNN`; the soft-imputation estimators also use `softImpute`.
