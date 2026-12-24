\name{mcca.init.random}
\alias{mcca.init.random}

\title{
Initialize Canonical Tensors Randomly
}

\description{
Generate random rank-1 tensors of given size under scaling constraints.}

\usage{
mcca.init.random(x, objective = c("cov", "cor"), scope = c("block", "global"))
}

\arguments{
\item{x}{list of data arrays. All arrays must have the same last dimension (= individual or object).}
\item{objective}{character indicating the objective function: sum of covariances (\code{cov}) or sum of correlations (\code{cor}).}
\item{scope}{Apply scaling constraints to canonical weights separately for each dataset (\code{block}) or across datasets (\code{global})? Only used if \code{objective = "cov"}.}
}

\details{
The canonical vectors are first generated from a uniform distribution on \eqn{[-1,1]}. The canonical tensors are then rescaled with \code{\link{scale.v}}: to have unit norm if \code{objective = "cov"} (for each dataset or on average across datasets, depending on \code{scope}), or to yield canonical scores with unit variance if \code{objective = "cor"}. 

The function generates a single set of canonical tensors. No orthogonality constraint is applied. 
}

\value{
A list of length \eqn{m}, the number of datasets in \code{x}. Each list component is itself a list of canonical vectors (as many as there are modes in the corresponding dataset, not counting the last mode which corresponds to replications). The canonical vectors have length equal to the numbers of dimensions in the modes of the corresponding dataset.}

\seealso{
\code{\link{mcca.init.cca}}, \code{\link{mcca.init.svd}}
}

\examples{
x <- list(array(runif(60), c(2,3,10)), array(runif(160), c(4,2,2,10)))
v <- mcca.init.random(x)
tnsr.rk1.nrm(v) # unit norms
}
