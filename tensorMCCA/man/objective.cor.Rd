\name{objective.cor}
\alias{objective.cor}
\alias{objective.cov}
\alias{objective.gradient}

\title{
Objective Functions of MCCA and Their Gradient
}

\description{
Calculate the weighted sum of correlations (\code{objective.cor}) or covariances (\code{objective.cov}) between canonical scores for given datasets, canonical weights, and objective weights. \code{objective.gradient} calculates the gradient of the sum of covariances with respect to the canonical weights.
}

\usage{
objective.cor(x, v, w = NULL)
objective.cov(x, v, w = NULL)
objective.gradient(x, v, w)
}

\arguments{
\item{x}{Data: list of arrays. All arrays must have the same number of dimensions in their last mode (= individual or object). A numeric vector is treated as a dataset with a single feature.}
\item{v}{Canonical weights: list with one element per dataset (single canonical component) or matrix of lists with one row per dataset and one column per canonical component. Each element is a list of vectors, one for each mode of the dataset except the last, whose outer product is a rank-1 tensor of canonical weights.}
\item{w}{Objective weights for pairs of datasets: single number or square matrix with as many rows and columns as there are datasets, i.e. \code{length(x)}. The entries must be nonnegative. If \code{NULL}, all pairs of distinct datasets have weight 1 and the diagonal weights are 0. This argument must be specified in \code{objective.gradient}.}
}

\details{
Let \eqn{m} be the number of datasets and \eqn{s_i^{(l)}}{s(i,l)} be the canonical scores of the \eqn{i}th dataset for the \eqn{l}th canonical component, that is, the inner products between its data tensors and its canonical weight tensor. 
The function \code{objective.cov} returns the sum over \eqn{l} and over \eqn{i,j=1,\ldots,m}{i,j=1,...,m} of \eqn{w_{ij} \mathrm{cov}(s_i^{(l)}, s_j^{(l)})}{w(i,j) cov(s(i,l),s(j,l))}, where covariances are calculated with the sample size as denominator. The function \code{objective.cor} returns the same sum with correlations in place of covariances. 

The scores are centered, so that the results do not change if a constant is added to a feature. A single number \code{w} is used for all pairs of datasets, including the pairs \eqn{(i,i)}. The matrix \code{w} need not be symmetric: the result is the same as with \code{(w + t(w)) / 2}. 

In \code{objective.cor}, datasets whose objective weights are all zero are ignored. If a dataset has constant canonical scores and appears in a pair with nonzero weight, the corresponding correlation is undefined and the function returns \code{NA} with a warning. 
}

\value{
\code{objective.cor}, \code{objective.cov}: the weighted sum of correlations or covariances between canonical scores (single number, added up over canonical components).

\code{objective.gradient}: the gradient of \code{objective.cov}, arranged like \code{v}. If \code{v} contains a single component, a list with one element per dataset, each element being a list of vectors (one per mode). If \code{v} is a matrix of lists with several columns, a matrix of lists with the same dimensions. 
}

\seealso{
\code{\link{mcca.cov}}, \code{\link{mcca.cor}}, \code{\link{canon.scores}}
}

\examples{
x <- list(array(runif(60), c(2,3,10)), array(runif(160), c(4,2,2,10)))
v <- mcca.init.random(x)
objective.cov(x, v)
objective.cor(x, v)

## Gradient of the sum of covariances
w <- 1 - diag(2)
grad <- objective.gradient(x, v, w)
str(grad)
}
