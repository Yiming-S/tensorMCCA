\name{hosvd}
\alias{hosvd}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
Higher-Order Singular Value Decomposition
}
\description{
Full or sequentially truncated higher-order singular value decomposition (HOSVD) of a tensor.
}

\usage{
hosvd(x, r = NULL)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{x}{
Tensor (array). 
}
  \item{r}{
Multilinear rank. Can be specified as an integer vector or a single number. 
}
}

\details{
If \code{r} is not specified, a full-rank HOSVD (aka Tucker decomposition) is performed. In other cases, \code{r} is recycled to match the length of \code{dim(x)} as necessary and the (rank) components of this vector are adjusted to not exceed the corresponding dimension in \code{x}. 

The truncation is sequential: the modes are processed in their order in \code{x}. For each mode in turn, the current core tensor is unfolded along this mode and projected on its leading left singular vectors, which reduces its size in this mode. The factors of later modes are thus calculated from a core tensor that has already been truncated in the earlier modes. As a result, the truncated decomposition depends on the order of the modes (see the examples). It differs from the decomposition obtained by truncating the singular vectors of each unfolding of \code{x} separately. The full-rank decomposition does not depend on the order of the modes. 

If a rank exceeds the rank of the corresponding unfolding, the factor is completed with orthonormal columns and the core tensor contains zeros. A vector is decomposed as its Euclidean norm (core) times a unit vector (factor).

}

\value{
A LIST with components
\item{factors}{List of factors (singular vectors), one matrix with orthonormal columns for each mode. The \eqn{k}th matrix has \code{dim(x)[k]} rows and \code{r[k]} columns.}
\item{core}{Core tensor: array with dimensions \code{r}.}

The tensor \code{x}, or its approximation in the truncated case, is obtained as \code{tnsr.mat.prod(core, factors)}.
}



\seealso{
\code{\link{tnsr.mat.prod}}
}

\examples{
set.seed(2048)
x <- array(runif(24), 2:4)

## Full-rank HOSVD 
fullsvd <- hosvd(x)  

## Check that full-rank HOSVD exactly decomposes the tensor 
xx <- tnsr.mat.prod(fullsvd$core, fullsvd$factors)
identical(dim(x), dim(xx)) # TRUE
isTRUE(all.equal(x, xx)) # TRUE
range(x - xx) 

## Check orthogonality of factors
lapply(fullsvd$factors, crossprod)

## Truncated HOSVD 
hosvd(x, 1) # HOSVD of multilinear rank (1,1,1)
hosvd(x, c(1,2,2)) # HOSVD of multilinear rank (1,2,2)

## The truncated HOSVD depends on the order of the modes
a <- array(0, c(2,2,2))
a[1,1,1] <- 6
a[1,2,2] <- 4
a[2,2,1] <- 5
approx.norm <- function(x) {
	h <- hosvd(x, 1)
	sqrt(sum(tnsr.mat.prod(h$core, h$factors)^2))
}
approx.norm(a) # 6
approx.norm(aperm(a, c(2,1,3))) # 5

## Vector
h <- hosvd(c(3,4)) 
h$core # 5
tnsr.mat.prod(h$core, h$factors) # 3 4
}

