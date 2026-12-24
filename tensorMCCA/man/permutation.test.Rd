\name{permutation.test}
\alias{permutation.test}

\title{
Permutation Test for Nonzero Canonical Components 
}

\description{
Test sequentially whether the canonical components of a fitted MCCA are associated with a nonzero objective value (sum of canonical covariances or correlations), by refitting the MCCA to data whose individuals are permuted independently in each dataset. 
}

\usage{
permutation.test(x, object, nperm = 100, parallel = TRUE)
}

\arguments{
\item{x}{Data: list of arrays. All arrays must have the same number of dimensions in their last mode (= individual or object). A numeric vector is treated as a dataset with a single feature.}

\item{object}{The result of a call to \code{\link{mcca.cor}} or \code{\link{mcca.cov}} on \code{x}.}

\item{nperm}{Number of random permutations to use for the test (positive integer).}

\item{parallel}{Should calculations be conducted in parallel? This requires a parallel backend registered for the package \pkg{foreach}, for example with \code{doParallel::registerDoParallel}. The number of workers is set when the backend is registered. If no backend is registered, calculations are conducted sequentially.}
}

\details{
The permutation tests are conducted sequentially over canonical components. 
To test the first component, the tensor data are each permuted separately in their common mode (the last). After that, mCCA is fitted to the permuted data using the same parameters as those in \code{object}, yielding a single set of canonical components. The corresponding objective value (sum of canonical covariances or correlations) is recorded. The process is repeated \code{nperm} times. 

To test the \eqn{l}th component (\eqn{l>1}), the tensor datasets are first deflated to remove the influence of previous canonical components in the fit. After that, each dataset is permuted independently in its last mode and one round of mCCA is conducted. The objective value is recorded and the process is repeated \code{nperm} times. 
 
For each component (\eqn{l=1,...,r}), the uncorrected p-value is calculated as \eqn{(1+b)/(1+B)}, where \eqn{B} is the number of permutations (\code{nperm}) and \eqn{b} is the number of permutations for which the (absolute) objective value is greater than or equal to the objective value for the original data. In other words, the original data are counted as one of the arrangements, so that p-values are never smaller than \eqn{1/(1+B)}. This leads to \eqn{r} p-values where \eqn{r} is the number of canonical components obtained in the original fit. 
The corrected p-values are obtained by taking the cumulative maximum of the uncorrected values. These values provide an admissible testing procedure (later components cannot be retained as significant if earlier ones have been rejected) and yield -in principle- accurate significance level. 

The \eqn{j}th permutation uses the random seed \eqn{j}. The results are thus reproducible and do not depend on the parallel backend. The state of the random number generator of the R session is left as it was before the call. 

For large datasets, it may be useful to first carry out the permutation test with a small number of permutations. This may help calibrate the number of canonical components to test with a larger number of permutations - and reduce computation time. 
}

\value{
A LIST with components: 
\describe{
\item{pval.corrected}{vector of corrected p-values for each fitted canonical component}
\item{pval.uncorrected}{vector of uncorrected p-values for each fitted canonical component} 
\item{objective}{vector of objective values for original mCCA fit (one per canonical component)}
\item{objective.perm}{matrix of objective values for all permutations and canonical  components}
}
}

\references{
Winkler et al (2020). Permutation inference for canonical correlation analysis. \doi{10.1016/j.neuroimage.2020.117065}	
}


\seealso{
\code{\link{mcca.cov}}, \code{\link{mcca.cor}}
}

\examples{
## Two datasets that share one signal 
set.seed(1)
n <- 30
signal <- rnorm(n)
x <- list(outer(c(1,1,0), signal) + matrix(rnorm(3 * n), 3, n), 
	outer(c(1,-1,1,0), signal) + matrix(rnorm(4 * n), 4, n))
fit <- mcca.cov(x, r = 2, init = "svd")

## Sequential calculations
test <- permutation.test(x, fit, nperm = 19, parallel = FALSE)
test$pval.uncorrected
test$pval.corrected

## Calculations with a registered backend of package 'foreach'
## (here a sequential backend; see package 'doParallel' for parallel ones)
library(foreach)
registerDoSEQ()
test2 <- permutation.test(x, fit, nperm = 19, parallel = TRUE)
all.equal(test$pval.uncorrected, test2$pval.uncorrected)
}
