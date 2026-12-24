\name{mcca.boot}
\alias{mcca.boot}
\title{Bootstrap Multiple Canonical Correlation Analysis}
\description{
Calculate bootstrap distributions of canonical weights, canonical score
covariance or correlation matrices, and noise covariance or correlation matrices.
}
\usage{
mcca.boot(x, object,
    target = c("v", "score.cov", "noise.cov", "score.cor", "noise.cor"),
    resample = c("data", "residuals"), nboot = 100, parallel = TRUE,
    control = list())
}
\arguments{
  \item{x}{List of numeric data arrays with the same size in the last
    dimension, which indexes observations.}
  \item{object}{The result of fitting \code{\link{mcca.cor}} or
    \code{\link{mcca.cov}} to \code{x}.}
  \item{target}{Any nonempty subset of \code{"v"}, \code{"score.cov"},
    \code{"noise.cov"}, \code{"score.cor"}, and \code{"noise.cor"}.
    Partial matching is enabled.}
  \item{resample}{Use \code{"data"} to resample observations or
    \code{"residuals"} to resample residuals while retaining fitted values.}
  \item{nboot}{Positive integer number of bootstrap replications.}
  \item{parallel}{Whether to use a registered \pkg{foreach} parallel backend.
    If no backend is registered, computations run sequentially with a warning.}
  \item{control}{List of options. \code{.errorhandling} is \code{"stop"}
    (default), \code{"remove"}, or \code{"pass"}. The logical options
    \code{unbiased.score.cov} and \code{unbiased.noise.cov} select the
    covariance adjustments described in the Details and both default to
    \code{TRUE}.}
}
\details{
Each replication uses one common observation index vector across all datasets.
For residual resampling, the same index vector is applied to each residual
matrix and the resampled residuals are added to the retained fitted values.
Refits retain the original fit's options, including explicit initial weights
when these were supplied.

The signs of canonical weights are not identified: a fit is unchanged if,
for a given component, the signs are flipped in all datasets that are linked
by nonzero objective weights (in all datasets if the scaling constraints are
global). For each component and each such group of datasets, the sign of a
bootstrap replicate is chosen so that the inner product between its stacked
weight tensors and the original ones is nonnegative. With the default
objective weights, all datasets are linked and there is one common sign per
component. If the inner product is exactly zero, for example for a dataset
with zero canonical weights, the signs are left as fitted. The canonical
scores are changed accordingly before score covariances and correlations are
calculated. Components retain their fitted output order; this function does
not perform an additional component assignment.

With \code{unbiased.noise.cov = TRUE}, the noise covariance of a dataset is
its sample covariance minus the covariance of its signal part,
\eqn{L S L^T}{L S L'}, where the columns of \eqn{L} are the loadings of the
dataset (one per component) and \eqn{S} is the covariance matrix of the
factors. For fits from \code{\link{mcca.cov}}, the loadings are the canonical
weights and the factors are fitted to each dataset by least squares. For fits
from \code{\link{mcca.cor}}, the factors are the canonical scores and the
loadings are obtained by regressing each dataset on its scores. In both
cases, \eqn{S} is the average of the covariance matrices between the factors
of distinct datasets, which assumes that the noise is uncorrelated across
datasets. Datasets with zero canonical weights are left out of this average.
The result does not depend on the scale of the canonical weights, and it
is not guaranteed to be positive semidefinite in small samples. With
\code{unbiased.noise.cov = FALSE}, the covariance of the residuals of the
fit is used instead.

With \code{unbiased.score.cov = TRUE}, the covariance matrix of the global
scores is corrected for the noise in the block scores. The corrected matrix
may fail to be positive semidefinite, in which case the associated
correlations are not meaningful. They are reported as \code{NA} and a warning
identifies the samples concerned (original sample and bootstrap
replicates). See \code{\link{mcca.boot.ci}} for their treatment in
confidence intervals.

The error-handling option is supplied inside \code{control}. With
\code{"stop"}, the first failed replication raises an error. With
\code{"remove"}, failed replications are omitted, so the returned list can
be shorter than \code{nboot}, including empty when all replications fail.
With \code{"pass"}, error objects remain in the bootstrap list and are
not sign-aligned. Inspect or remove failed replications before constructing
confidence intervals.
}
\value{
A list with components:
\describe{
  \item{bootstrap}{The bootstrap estimates, subject to the selected error policy.}
  \item{original}{Corresponding estimates from the original fitted object.}
}
Estimate fields are \code{v}, \code{block.score.cov},
\code{global.score.cov}, \code{block.score.cor}, \code{global.score.cor},
\code{noise.cov}, and \code{noise.cor}, according to \code{target}.
Covariance fields store the lower triangle including its diagonal;
correlation fields store the strict lower triangle. Block score fields have
one column per fitted component; noise fields are lists indexed by dataset.
}
\seealso{\code{\link{mcca.boot.ci}}}
\examples{
set.seed(42)
n <- 40
signal <- rnorm(n)
x <- lapply(1:2, function(i)
    matrix(rnorm(3 * n), 3, n) + rep(signal, each = 3))
fit <- mcca.cov(x, init = "svd", maxit = 40)
boot <- mcca.boot(x, fit, target = c("v", "score.cov"),
                  nboot = 4, parallel = FALSE)
residual.boot <- mcca.boot(x, fit, target = "v", resample = "residuals",
                           nboot = 4, parallel = FALSE)
stopifnot(length(boot$bootstrap) == 4,
          length(residual.boot$bootstrap) == 4)
}
