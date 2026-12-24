\name{check.arguments}
\alias{check.arguments}

\title{
Check Data and Starting Points for TMCCA
}

\description{
Check that the data, canonical weights, and objective weights passed to the functions of the package are valid and compatible with each other. This function is mostly meant for internal use. 
}

\usage{check.arguments(x, v = NULL, w = NULL, ...)}

\arguments{
  \item{x}{
Data: list of arrays. 
}
\item{v}{
Canonical vectors (optional): list of lists of vectors/matrices. 
}
\item{w}{Objective weight matrix.
	
}
\item{...}{Other arguments to check, passed by name: \code{r}, \code{objective}, \code{scope}, \code{optim}, \code{ortho}.}
}

\details{
The function checks that: 
\itemize{
\item \code{x} is a list of at least two numerical arrays without missing values, which have the same size (at least 2) in their last dimension. 
\item If specified, \code{v} is a list with one element (or one row) for each dataset. Each element must be a list of numerical vectors without missing values, one for each dimension of the dataset except the last, whose lengths match these dimensions. 
\item If specified, \code{w} is a single number or a square matrix with as many rows as there are datasets. Its entries must be nonnegative and at least one must be positive. 
\item If specified, \code{r} is positive. 
\item If \code{objective}, \code{optim}, and \code{r} are specified with \code{ortho} or \code{scope}, the optimization method is compatible with the orthogonality constraints: the gradient-based methods (\code{grad.scale}, \code{grad.rotate}) can only calculate several canonical components under blockwise orthogonality constraints on the canonical weights. 
}
}

\value{
The function invisibly returns NULL. It is used for its side-effect of producing an error message when the arguments are incorrectly specified. 
}

\seealso{
\code{\link{mcca.cov}}, \code{\link{mcca.cor}}
}

\examples{
x <- list(array(runif(60), c(2,3,10)), matrix(runif(40), 4, 10))
v <- list(list(runif(2), runif(3)), list(runif(4)))

## Valid arguments: no error
check.arguments(x, v, w = 1 - diag(2))

## Invalid objective weights and canonical weights
try(check.arguments(x, v, w = matrix(-1, 2, 2)))
try(check.arguments(x, list(list(runif(2)), list(runif(4)))))
}
