\name{scale.v}
\alias{scale.v}

\title{
Scale Canonical Tensors
}

\description{
Scale canonical tensors according to (unit) norm or variance constraints. 
}

\usage{
scale.v(v, type = c("norm", "var"), scope = c("block", "global"), 
	x = NULL, check.args = TRUE)
}

\arguments{
\item{v}{Canonical tensors: list with one element per dataset (single set of canonical tensors) or matrix of lists with one row per dataset and one column per canonical component. Each element is a list of vectors whose outer product is a rank-1 tensor. A single rank-1 tensor (list of vectors) is also accepted.}
\item{type}{Type of scaling constraints: unit norm (\code{norm}) or unit variance of the canonical scores (\code{var}).}
\item{scope}{Scope of the norm constraints: block-level (i.e. for each dataset) or global. Only used if \code{type = "norm"}.}
\item{x}{Data: list of arrays. All arrays must have the same number of dimensions in their last mode (= individual or object). Required if \code{type = "var"}.}
\item{check.args}{Check that \code{x} and \code{v} are compatible? Only used if \code{x} is specified.}
}

\details{
If \code{type = "norm"} and \code{scope = "block"}, each canonical vector is divided by its Euclidean norm, so that each canonical tensor has norm 1. 

If \code{type = "norm"} and \code{scope = "global"}, the canonical tensors of each canonical component are multiplied by a common factor, so that their squared norms are equal to 1 on average across datasets. 

If \code{type = "var"}, each canonical tensor is rescaled so that the associated canonical scores (see \code{\link{canon.scores}}) have variance 1, where the variance is calculated with the number of individuals as denominator. 

In the last two cases, the vectors that make up a canonical tensor are also balanced, that is, rescaled to have the same norm. 
Canonical tensors that are (numerically) zero, or whose canonical scores are constant if \code{type = "var"}, are set to zero. 
}

\value{
The rescaled canonical tensors, in the same format as \code{v}.
}

\seealso{
\code{\link{canon.scores}}, \code{\link{tnsr.rk1.nrm}}
}

\examples{
x <- list(matrix(runif(50), 5, 10), array(runif(60), c(2, 3, 10)))
v <- list(list(runif(5)), list(runif(2), runif(3)))

## Unit norm for each dataset
v1 <- scale.v(v)
tnsr.rk1.nrm(v1) 

## Unit norm on average across datasets
v2 <- scale.v(v, scope = "global")
mean(tnsr.rk1.nrm(v2)^2)

## Unit variance of the canonical scores
v3 <- scale.v(v, type = "var", x = x)
colMeans(canon.scores(x, v3)[,,1]^2)
}
