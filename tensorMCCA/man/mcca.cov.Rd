\name{mcca.cov}
\alias{mcca.cov}

\title{Multiple CCA: Maximize Sum of Covariances}

\description{Perform multiple CCA by maximizing sum of covariances between canonical scores.}

\usage{
mcca.cov(x, r = 1L, w = NULL, scope = c("block", "global"), 
    ortho = c("score", "weight"), optim = c("bca", "grad.scale", 
        "grad.rotate"), init = c("cca", "svd", "random"), maxit = 1000, 
    tol = 1e-06, sweep = c("cyclical", "random"), control = list(), 
    verbose = FALSE) 
}

\arguments{
\item{x}{list of data arrays. All arrays must have the same size in their last dimension (= common instances, cases, or subjects).}
\item{r}{number of sets of canonical components to calculate.}
\item{w}{matrix of weights in objective function. Can be specified as a single number or as a square matrix with numbers of rows and columns equal to the length of \code{x}.}
\item{scope}{character: should the norm constraints on canonical tensors apply to each individual dataset (\code{block}) or on average across datasets (\code{global})?}
\item{ortho}{character: type of orthogonality constraints for higher order canonical components.}
\item{optim}{character: optimization method.}
\item{init}{character (initialization method) or list of initial values for the canonical tensors.}
\item{maxit}{maximum number of algorithm iterations.}
\item{tol}{numerical tolerance for algorithm convergence.}
\item{sweep}{character: sweeping method in block optimization.}
\item{control}{optional list of additional arguments for the initialization (sublist \code{init}) and for the orthogonality constraints (sublist \code{ortho}). See the Details.}
\item{verbose}{display algorithm progress?}
}


\details{
The objective weights \code{w} can be specified as a single positive number (to be recycled) or as an \eqn{m}-by-\eqn{m} matrix, where \eqn{m} is the length of \code{x} (number of datasets). These weights must be nonnegative and have a positive sum. By default (\code{w=NULL}), \code{w} is set to a matrix with diagonal coefficients zero and off-diagonal coefficients equal to 1. A single number is used for all pairs of datasets, including the pairs made of a dataset and itself (diagonal coefficients). Within the function \code{mcca.cov}, \code{w} is made symmetric. It is not rescaled: multiplying \code{w} by a positive number multiplies the objective values by the same number.

For each data array, the number \code{r} of canonical components cannot exceed the number of cases, say \eqn{n}, or the number of elements in each image (the dataset containing \eqn{n} images). If needed, \code{r} will be reduced to meet these limits. 

The scaling constraint \code{scope} can take the value \code{block} (each canonical tensor must have norm equal to 1) or \code{global} (on average across datasets, the canonical tensors have squared norm equal to 1). (at each stage \eqn{1,...,r} of the MCCA). 

The orthogonality constraints \code{ortho} for estimating higher order canonical components (\eqn{2,...,r}) can apply either to canonical scores (\code{score}, defined as \eqn{m} data block-specific scores for each case if \code{scope=block} or as a single global score if \code{scope=global}) or to canonical tensors (\code{weight}). Depending on the type of constraints, they are enforced by deflating the data arrays/tensors, by imposing them explicitly in the optimization, or both. If \code{ortho=weight} and \code{scope=block}, the canonical tensors of a dataset are made orthogonal to each other in one or several of their modes, as specified in \code{control$ortho} (see below). 

The optimization method \code{optim} can be set to \code{bca}: block coordinate ascent, \code{grad.scale}: gradient-based with retraction by scaling, or 	\code{grad.rotate}: gradient-based with retraction by rotation.
	
The initialization method \code{init} can be set to \code{cca}: standard CCA between pairs of matricized datasets, \code{svd}: higher order SVD, or \code{random}: random starting point. Alternatively, \code{init} can be a list of length \eqn{m} (the number of datasets), with each component a sublist of vectors whose lengths match the dimensions of the corresponding dataset. For example, if \code{x[[1]]} is an array of dimensions 2-by-3-by-4-by-5, init[[1]] can be specified as a list of 3 numerical vectors of respective lengths 2, 3, and 4. The argument \code{init} can also be a matrix of lists, with the rows indicating datasets \eqn{i=1,...,m} and the columns indicating the optimization stage \eqn{l=1,...,r}. Refer to Degras et al. (2022) for details.

The optional argument \code{control} is a list that provides additional arguments for the optimization. This list can contain any of the named sublists \code{init}, \code{ortho}. 

The sublist \code{control$init} passes additional arguments to the selected initialization function: \code{k}, \code{optim}, \code{maxit}, \code{tol} for \code{\link{mcca.init.cca}} and \code{k}, \code{maxit}, \code{tol} for \code{\link{mcca.init.svd}} (see the help pages of these functions). 

The sublist \code{control$ortho} is used if \code{ortho=weight} and \code{scope=block}. It determines the modes in which the canonical tensors of a given dataset are orthogonal to each other. Its component \code{method} can be set to \code{cyclical} (default: one mode for each pair of canonical components, cycling through the modes of the dataset), \code{random} (one mode selected at random for each pair of components), \code{alldim} (all modes), or \code{maxdim} (the mode with largest dimension). Alternatively, its component \code{cnstr} can be set to a single integer or to a vector of integers, one per dataset, giving the mode in which all canonical tensors of a dataset are orthogonal to each other. If specified, \code{cnstr} takes precedence over \code{method}. For example, \code{control = list(ortho = list(method = "alldim"))} or \code{control = list(ortho = list(cnstr = 1))}. 
}

\value{
A LIST with components
\describe{
\item{\code{v}}{canonical tensors. Matrix of lists with \eqn{m} rows and \eqn{r} columns. \code{v[[i,l]]} is a list that contains the vectors whose outer product form the canonical tensor solution for the \eqn{i}th dataset at the \eqn{l}th stage of optimization.}
\item{\code{block.score}}{canonical scores: array of dimensions \eqn{n\times m\times r} (individuals x datasets x canonical components).}
\item{\code{global.score}}{Matrix or vector of average  canonical scores across datasets. Dimensions \eqn{n \times r} (individuals x canonical components).}
\item{\code{objective}}{objective value (weighted sum of covariances) for each canonical component (vector of length \code{r})}
\item{\code{iters}}{Number of algorithm iterations for each canonical component (length \code{r})}
\item{\code{call.args}}{List of the arguments of the call (all but \code{x}) and of related quantities such as the orthogonality constraints. It is used by the functions that take the fit as argument: \code{\link{permutation.test}}, \code{\link{mcca.boot}}, \code{\link{kkt}}, and \code{\link{hessian}}.}
}
}



\seealso{
\code{\link{mcca.cor}}, \code{\link{mcca.init.cca}}, \code{\link{mcca.init.svd}}, \code{\link{mcca.init.random}}
}

\examples{
## Simulate three tensor datasets measured on 100 cases with 4 common factors
m <- 3 
n <- 100 
r <- 4 
p <- list(10, c(5,10), c(6,8,10)) # data dimensions (without cases)
sim <- simulate.factor.model.cov(n, p, r, score.cov = r:1, noise.cov = .5, ortho.v = 1)
x <- sim$x

fit <- mcca.cov(x, r, verbose = TRUE)
}
