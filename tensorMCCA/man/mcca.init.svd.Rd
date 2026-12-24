\name{mcca.init.svd}
\alias{mcca.init.svd}

\title{Initialize TMCCA Optimization by SVD}

\description{
This function calculates a starting point for TMCCA by: 
(i) matricizing and concatenating the datasets, 
(ii) calculating the leading singular vector of the concatenated data (or the leading eigenvector of the associated weighted covariance matrix if the objective weights do not factorize), 
and (iii) approximating the part of this vector associated with each dataset by a rank-1 tensor. 
}

\usage{
mcca.init.svd(x, w = NULL, objective = c("cov", "cor"), scope = c("block", 
    "global"), k = NULL, maxit = 100, tol = 1e-04) 
}

\arguments{
\item{x}{List of data arrays. All arrays must have the same value for their last dimension (= individual or object).}
\item{w}{Matrix of weights for pairs of datasets in objective function.}
\item{objective}{Maximize the sum of canonical covariances or correlations?}
\item{scope}{Apply scaling constraints to canonical weights separately for each dataset (\code{block}) or across datasets (\code{global})?}
\item{k}{Rank of truncated SVD to approximate each dataset. Default = \code{NULL} (full SVD).}
\item{maxit}{Maximum number of iterations in rank-1 tensor approximation.}
\item{tol}{Numerical tolerance in rank-1 tensor approximation.}

}

\details{
This initialization consists in first flattening the data tensors along their common mode (= last mode), then concatenating them in one large matrix, and finally obtain canonical tensors from successive rank-1 SVDs of the large matrix.}

\value{
A list of \eqn{m} sublists of canonical vectors, where \eqn{m} is the length of \code{x}. The number of vectors in each sublist equals the number of modes in the corresponding data array minus 1 (not counting the last mode which corresponds to individuals or objects). The lengths of these vectors are equal to the numbers of dimensions in the modes of the corresponding data array.}

\seealso{
\code{\link{mcca.init.cca}}, \code{\link{mcca.init.random}}
}

\examples{
## Three datasets measured on the same 30 individuals
set.seed(1)
x <- list(array(rnorm(180), c(2,3,30)), array(rnorm(240), c(4,2,30)), 
	matrix(rnorm(150), 5, 30))

## Starting point for covariance-based TMCCA: 
## one list of canonical vectors for each dataset 
v0 <- mcca.init.svd(x)
str(v0)
objective.cov(x, v0) 

## Use it to start the optimization 
fit <- mcca.cov(x, init = v0)
fit$objective # larger than at the starting point

## Starting point for correlation-based TMCCA
v0 <- mcca.init.svd(x, objective = "cor")
objective.cor(x, v0)
}
