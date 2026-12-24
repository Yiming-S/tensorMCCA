\name{kkt}
\alias{kkt}

\title{
Solve Karush-Kuhn-Tucker (KKT) Equations for Tensor MCCA
}

\description{
Returns the gradients of the objective and constraint functions (scaling + orthogonality constraints) and the associated Lagrange multipliers and residuals of the 
the KKT equations for tensor MCCA.
}

\usage{
kkt(x, fit)
}

\arguments{
  \item{x}{
List of tensor/array datasets. A numeric vector is treated as a dataset with a single feature.
}
  \item{fit}{
Result of a call to \code{\link{mcca.cov}} or \code{\link{mcca.cor}} on \code{x}. 
}
}

\details{
The KKT equations are first-order necessary conditions for a solution to a constrained optimization problem to be locally optimal. 
	
The function attempts to solve the KKT equations of the MCCA problem whose objective, constraints, and solutions are in \code{fit}. For each set of canonical components, after the gradients of the objective and constraint functions have been calculated, the former are regressed against the latter by ordinary least squares (OLS). The regression coefficients are taken as Lagrange multipliers and the regression residuals are termed KKT residuals. 

The most important output for the user is probably the KKT residuals. Indeed, a first-order necessary condition for an MCCA solution to be locally optimal is that these residuals are close to zero (up to optimization error). The other way around, if the KKT residuals are not close to zero, then the solution found is certainly not a local optimizer. 

Other outputs of the function are the gradient of the objective function, the gradients of the constraint functions, and the associated Lagrange multipliers for each stage of optimization. The two latter quantities are necessary to calculate the Hessian of the Lagrange function and its projection (see function \code{\link{hessian}}).  

The objective function used here is half the objective value reported by \code{\link{mcca.cov}} and \code{\link{mcca.cor}}: each pair of distinct datasets is counted once instead of twice. Accordingly, \code{grad.objective} is half the gradient of the reported objective value. The Lagrange multipliers and the function \code{\link{hessian}} follow the same convention. This scaling does not change the KKT residuals being zero or not. 

Let \eqn{m} be the number of tensor datasets and \eqn{r} be the number of canonical components calculated in the MCCA. Let's also denote by \eqn{(p_{i1},\ldots,p_{id_i},n)} the dimensions of the \eqn{i}th dataset (\eqn{i=1,\ldots,m}). The MCCA objective is parameterized as a function of \eqn{v = (v_{11},\ldots, v_{1d_1},\ldots, v_{md_m})} of length \eqn{P=\sum_{i=1}^m \sum_{k=1}^{d_i} p_{ik}}. 


}

\value{
A list with components
\item{grad.objective}{Gradient of the objective function for each set of canonical components (\eqn{P\times r} matrix).}
\item{grad.constraints}{Gradients of the constraint functions for each set of canonical components. List of length \eqn{r} whose \eqn{l}th component is a matrix with \eqn{P} rows and \eqn{m(k+1)} columns, resp. \eqn{k+1} columns, if the constraints are block-specific, resp. global. Here \eqn{k} is the number of components that were calculated before the \eqn{l}th one and that it is orthogonal to. In general \eqn{k=l-1}, but components are returned by decreasing objective value, which can differ from the order in which they were calculated. The last \eqn{m} columns, resp. the last column, pertain to the scaling constraints. If the constraints are block-specific and orthogonality is imposed on canonical weights, the scaling constraints are instead preceded by one column for each previous component, dataset, and mode in which orthogonality is enforced.}
\item{multipliers}{List of Lagrange multipliers (length \eqn{r}), arranged in the same order as the columns of \code{grad.constraints}. Redundant constraints have a zero multiplier.}
\item{residuals}{KKT residuals (\eqn{P\times r} matrix).}

In the matrices \code{grad.objective} and \code{residuals}, the \eqn{l}th column corresponds to the \eqn{l}th stage of optimization/set of canonical components (\eqn{l=1,\ldots, r})

}

\references{
Degras, Chu, and Shen (2023). Multiple Canonical Correlation Analysis for Tensor Data. \emph{In progress.}

Nocedal and Wright (2006). Numerical Optimization [Chapter 12]. 
}

\seealso{
\code{\link{mcca.cov}}, \code{\link{mcca.cor}}, \code{\link{hessian}}
}

\examples{
set.seed(1)
x <- list(array(rnorm(180), c(3,3,20)), array(rnorm(240), c(4,3,20)))
fit <- mcca.cov(x, r = 2, ortho = "weight", tol = 1e-10)
out <- kkt(x, fit)

## The KKT residuals are close to zero 
max(abs(out$residuals)) 

## Lagrange multipliers for the second component 
out$multipliers[[2]]
}

