# tensorMCCA
Tensor-based Multiple Canonical Correlation Analysis

David Degras-Valabregue (UMass Boston), Yiming Shen (UMass Boston)

**Introduction and user guide: [yiming-s.github.io/tensorMCCA](https://yiming-s.github.io/tensorMCCA/)**<br>
Python version: [website](https://yiming-s.github.io/tensorMCCA-py/), [repository](https://github.com/Yiming-S/tensorMCCA-py)

`R` package for the multiple canonical correlation analysis (MCCA) of data tensors (multidimensional arrays) measured on the same individuals/objects. The goal is to find rank-1 tensors of canonical weights such that the sum of covariances or correlations between the associated canonical scores and across all pairs of datasets is maximal. Various scaling constraints and orthogonality constraints can be imposed on the canonical weights or scores during the optimization. The package implements several initialization methods (CCA, SVD, random) and optimization methods (block coordinate ascent, gradient-based with retraction by scaling, gradient-based with retraction by rotation). Permutation tests can be run to select the number of canonical components to retain. The package also features bootstrap methods, including basic-, percentile-, and normal bootstrap confidence intervals.   

**To install the `R` package:**
```
library(pak)
pak::pak("Yiming-S/tensorMCCA/tensorMCCA")
```
or, with the package `remotes`:
```
remotes::install_github("Yiming-S/tensorMCCA", subdir = "tensorMCCA")
```

**Example:**
```
library(tensorMCCA)

## Simulate three datasets measured on the same 50 individuals
## (a matrix, a 3-way array, and a 4-way array) that share 2 factors
set.seed(1)
sim <- simulate.factor.model.cov(n = 50, p = list(6, c(4, 5), c(3, 4, 5)), r = 2,
	score.cov = c(4, 2), noise.cov = 1)
x <- sim$x

## Tensor MCCA with two canonical components
fit <- mcca.cov(x, r = 2)
fit$objective   # sums of covariances between canonical scores
fit$v[[2, 1]]   # canonical weights of dataset 2, component 1 (one vector per mode)

## Permutation test for the number of canonical components
test <- permutation.test(x, fit, nperm = 99, parallel = FALSE)
test$pval.corrected

## Bootstrap confidence intervals for the canonical weights
boot <- mcca.boot(x, fit, target = "v", nboot = 100, parallel = FALSE)
ci <- mcca.boot.ci(boot, type = "percentile")
ci$v[[1, 1]]$percentile   # dataset 1, component 1
```
The documentation of all functions is available with `help(package = "tensorMCCA")`.

**Main functions:**

-  MCCA optimization: `mcca.cov`, `mcca.cor`
-  Initialization: `mcca.init.cca`, `mcca.init.svd`, `mcca.init.random` 
-  Permutation tests: `permutation.test`
-  Bootstrap confidence intervals: `mcca.boot`, `mcca.boot.ci`
-  Model simulation: `simulate.factor.model.cov`, `simulate.factor.model.cor`
