\name{tensorMCCA-package}
\alias{tensorMCCA-package}
\alias{tensorMCCA}
\docType{package}
\title{
\packageTitle{tensorMCCA}
}

\description{
\packageDescription{tensorMCCA}
}

\details{
The DESCRIPTION file:
\packageDESCRIPTION{tensorMCCA}
\packageIndices{tensorMCCA}
}

\author{
\packageAuthor{tensorMCCA}

Maintainer: \packageMaintainer{tensorMCCA}
}


\seealso{
\code{\link{mcca.cov}}, \code{\link{mcca.cor}}, \code{\link{permutation.test}}, \code{\link{mcca.boot}}, \code{\link{mcca.boot.ci}}, \code{\link{simulate.factor.model.cov}}
}

\examples{
## Simulate three datasets measured on the same 50 individuals 
## (a matrix, a 3-way array, and a 4-way array) that share 2 factors
set.seed(1)
sim <- simulate.factor.model.cov(n = 50, p = list(6, c(4,5), c(3,4,5)), r = 2, 
	score.cov = c(4,2), noise.cov = 1)
x <- sim$x

## Tensor MCCA with two canonical components
fit <- mcca.cov(x, r = 2)
fit$objective # sums of covariances between canonical scores

## Canonical weights of the second dataset for the first component: 
## one vector for each mode of the dataset
fit$v[[2,1]]

## Canonical scores of the first 5 individuals for the first component
## (one column for each dataset)
fit$block.score[1:5,,1]

## Permutation test for the number of canonical components
test <- permutation.test(x, fit, nperm = 19, parallel = FALSE)
test$pval.corrected
}
