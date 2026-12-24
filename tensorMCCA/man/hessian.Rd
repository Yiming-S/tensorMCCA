\name{hessian}
\alias{hessian}

\title{
Hessian Matrix of Lagrange Function And Its Projection
}
\description{
Calculate the Hessian matrix of the Lagrange function for MCCA solutions. 
One Hessian matrix is calculated for each set of canonical weights. 
The projection of the Hessian matrix on the orthogonal of the gradients of the constraint functions is also provided to help determine whether a solution is locally optimal. 
}

\usage{
hessian(x, fit, grad = NULL)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
\item{x}{
List of data arrays. Each data array should have the same size in its last dimension. A numeric vector is treated as a dataset with a single feature.
}

\item{fit}{
Fitted MCCA object: the result of a call to \code{\link{mcca.cor}} or \code{\link{mcca.cov}}.
}

\item{grad}{
Object containing gradients and Lagrange multipliers associated with MCCA: 
the result of a call to \code{\link{kkt}}. }
}

\details{

If not provided, \code{grad} will be calculated inside the function via the call \code{kkt(x, fit)}.  

A necessary (second-order) condition for a MCCA solution \eqn{\hat{v}} to be a local maximizer is that for all vector \eqn{v} orthogonal to the gradients of the constraints at \eqn{\hat{v}}, \eqn{v^{T}Hv \le 0} where \eqn{H} is the Hessian of the objective function at \eqn{\hat{v}}. 

As in \code{\link{kkt}}, the objective function is half the objective value reported by \code{\link{mcca.cov}} and \code{\link{mcca.cor}}. 

If \eqn{v^{T}Hv < 0} for all such (nonzero) vector \eqn{v}, then \eqn{\hat{v}} is a local maximizer (sufficient condition). A convenient way to assess this condition is to 1) find an orthogonal basis of the orthogonal space of the gradient constraints (e.g. by QR decomposition) and collect it in a matrix \eqn{Q}, 2) multiply \eqn{H} left and right by \eqn{Q^T} and \eqn{Q}, and 3) check that \eqn{Q^T H Q} is negative definite (i.e. has negative eigenvalues).  


}
\value{
List with components
\item{H}{Hessian matrices (\eqn{P\times P \times r} array)}
\item{projH}{List of projected Hessian matrices (length \eqn{r}). The size of each matrix is the number of directions orthogonal to the gradients of the constraints. It is 0-by-0 if there is no such direction.}
}

\references{
Nocedal and Wright (2006). Numerical Optimization [Chapter 12]. 
}


\seealso{
\code{\link{kkt}}
}

\examples{
set.seed(1)
x <- list(array(rnorm(180), c(3,3,20)), array(rnorm(240), c(4,3,20)))
fit <- mcca.cov(x, r = 2, ortho = "weight", tol = 1e-10)
out <- hessian(x, fit)

## Second-order condition for the first component: 
## eigenvalues of the projected Hessian matrix (none should be positive) 
eigen(out$projH[[1]], symmetric = TRUE, only.values = TRUE)$values
}

