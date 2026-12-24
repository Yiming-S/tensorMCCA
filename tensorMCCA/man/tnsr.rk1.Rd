\name{tnsr.rk1}
\alias{tnsr.rk1}
\alias{tnsr3d.rk1}

\title{
Rank-1 Approximation of a Tensor
}

\description{
Approximate a tensor (vector, matrix, or higher-order array) by a rank-1 tensor, that is, by the outer product of one vector for each mode of the tensor. The function \code{tnsr3d.rk1} handles arrays with three dimensions. It is called by \code{tnsr.rk1} for these arrays. 
}

\usage{
tnsr.rk1(x, scale = FALSE, init = NULL, maxit = 100, tol = 1e-6)

tnsr3d.rk1(x, scale = FALSE, init = NULL, maxit = 100, tol = 1e-6)
}

\arguments{
\item{x}{Numeric vector, matrix, or array. In \code{tnsr3d.rk1}, an array with three dimensions.}
\item{scale}{Logical. If \code{FALSE} (default), the outer product of the returned vectors approximates \code{x} and these vectors have the same norm. If \code{TRUE}, each returned vector has norm 1: only the directions of the approximation are returned.}
\item{init}{Optional starting point for arrays with three dimensions or more: list of vectors, one for each mode of \code{x}. By default, the starting point is calculated from singular value decompositions of \code{x} (see \code{\link{hosvd}}).}
\item{maxit}{Maximum number of iterations. Only used for arrays with three dimensions or more.}
\item{tol}{Numerical tolerance for convergence. Only used for arrays with three dimensions or more.}
}

\details{
The result depends on the order of the tensor. 
\itemize{
\item Vector: the vector itself, divided by its norm if \code{scale = TRUE}. 
\item Matrix: the leading left and right singular vectors of \code{x}. Their outer product, multiplied by the largest singular value, is the best rank-1 approximation of \code{x} in the least squares sense. 
\item Array with three dimensions or more: the approximation is calculated by alternating least squares. The vector of each mode is updated in turn while the vectors of the other modes are fixed. The iterations stop when the squared norm of the approximation increases by a factor less than \code{1 + tol} or after \code{maxit} iterations. The result is a local optimum that may depend on the starting point. 
}

If \code{x} is zero, \code{tnsr.rk1} returns zero vectors. In this case, \code{tnsr3d.rk1} returns zero vectors if \code{scale = FALSE} and constant vectors with norm 1 if \code{scale = TRUE}. 
}

\value{
A list with one numeric vector for each mode of \code{x}, whose length is the size of the mode. Depending on the order of \code{x}, the vectors may be returned as matrices with one column: use \code{as.numeric} to convert them. 
}

\seealso{
\code{\link{hosvd}}, \code{\link{outer.prod}}, \code{\link{mcca.init.cca}}, \code{\link{mcca.init.svd}}
}

\examples{
## Matrix: the approximation is given by the leading singular vectors
set.seed(1)
x <- matrix(rnorm(12), 3, 4)
v <- lapply(tnsr.rk1(x), as.numeric)
approx <- outer.prod(v)
sqrt(sum(approx^2)) # norm of the approximation
svd(x)$d[1] # largest singular value of x

## Array with three dimensions that has rank 1
a <- outer.prod(list(1:2, c(1,-1,2), 1:4))
v <- tnsr.rk1(a)
all.equal(outer.prod(v), a) # TRUE

## Directions only: vectors with norm 1
v1 <- tnsr.rk1(a, scale = TRUE)
sapply(v1, function(vk) sum(vk^2)) # 1 1 1

## Array with four dimensions: rank-1 tensor plus noise
x4 <- outer.prod(list(1:2, 1:3, 1:4, 1:5)) + array(rnorm(120, sd = 0.1), 2:5)
v <- lapply(tnsr.rk1(x4), as.numeric)
sum((x4 - outer.prod(v))^2) / sum(x4^2) # relative error of the approximation
}
