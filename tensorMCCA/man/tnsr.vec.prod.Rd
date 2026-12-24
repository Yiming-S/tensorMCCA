\name{tnsr.vec.prod}
\alias{tnsr.vec.prod}

\title{
Tensor-Vector Product
}

\description{
Multiply a tensor by one or several vectors in given modes/dimensions. Each of these modes is contracted, that is, summed over with the entries of the corresponding vector as weights. 
}

\usage{
tnsr.vec.prod(x, v, modes)
}

\arguments{
  \item{x}{
Tensor: numeric vector, matrix, or array. 
}
  \item{v}{
Single vector or list of vectors to multiply the tensor with.
}
\item{modes}{
Integer vector of modes in which to perform the tensor-vector multiplications. 
}
}

\details{
The argument \code{v} can be provided as a single vector or as a list containing one or several vectors. 
The argument \code{modes} should be of same length as \code{v}. It can be omitted if \code{v} contains one vector for each mode of \code{x}. In this case, the multiplications are performed in all modes, in their natural order. 

The lengths of the vectors in \code{v} should match the corresponding dimensions of \code{x}. That is, \code{dim(x)[modes[1]] == length(v[[1]])}, \code{dim(x)[modes[2]] == length(v[[2]])}, ... should all evaluate to \code{TRUE}. 

If \code{v} is an empty list, \code{x} is returned unchanged. 
}

\value{
The result of the multiplications, in which the modes in \code{modes} are removed:
\itemize{
\item a single number if \code{x} is multiplied in all its modes. This is the inner product between \code{x} and the rank-1 tensor specified by \code{v}; 
\item a vector if \code{x} is a matrix multiplied in one mode; 
\item an array with the dimensions of the remaining modes if \code{x} has three dimensions or more. If a single mode remains, the result is a matrix with one column. 
}
}

\seealso{
\code{\link{tnsr.mat.prod}}, \code{\link{outer.prod}}, \code{\link{canon.scores}}
}

\examples{
x <- array(1:24, dim = 2:4)

## Multiplication in one mode
y <- tnsr.vec.prod(x, c(1, -1, 2), 2)
dim(y) # 2 4
all.equal(y, x[,1,] - x[,2,] + 2 * x[,3,]) # TRUE

## Multiplication in two modes
y <- tnsr.vec.prod(x, list(c(1, 1), 1:4), c(1, 3))
dim(y) # 3 1

## Multiplication in all modes: inner product with a rank-1 tensor
v <- list(c(1, 1), c(1, -1, 2), 1:4)
tnsr.vec.prod(x, v)
sum(x * outer.prod(v)) # same value
}
