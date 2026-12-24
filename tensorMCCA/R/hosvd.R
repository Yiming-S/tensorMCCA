
hosvd <- function(x, r = NULL)
{
stopifnot(is.numeric(x))
if (length(dim(x)) <= 1) {
	p <- length(x) 
	r <- 1L
} else {
	p <- dim(x)
}
d <- length(p) 
if (is.null(r)) {
	r <- p 
} else {
	stopifnot(all(r > 0))
	r <- rep_len(as.integer(r), d)
	r <- pmin(r, p)
}

## Case of a vector: unit vector and Euclidean norm, 
## calculated without overflow or underflow
if (d == 1L) {
	s <- max(abs(x))
	if (s == 0) {
		u <- rep.int(1/sqrt(p), p)
		nrm <- 0
	} else {
		u <- as.numeric(x) / s
		nrm <- sqrt(sum(u^2))
		u <- u / nrm
		nrm <- nrm * s
	}
	return(list(factors = list(matrix(u, p, 1L)), core = array(nrm, 1L)))
}

## Sequentially truncated HOSVD: for each mode in turn, the core tensor 
## is projected on the leading left singular vectors of its unfolding
core <- x
u <- vector("list", d)

for (k in 1:d) {
	## Mode-k flattening
	if (k > 1) {
		perm <- 1:d
		perm[c(1,k)] <- perm[c(k,1)]
		core <- aperm(core, perm)
	}
	dimc <- dim(core)
	dim(core) <- c(p[k], prod(dimc[-1]))
	
	## Leading left singular vectors
	u[[k]] <- left.singular.vectors(core, r[k])
	
	## Project, reshape, and permute core
	core <- crossprod(u[[k]], core)
	dim(core) <- c(r[k], dimc[-1])
	if (k > 1) core <- aperm(core, perm)	
}	

list(factors = u, core = core)
	
}




#############################################
# Internal function to calculate the leading 
# left singular vectors of a matrix
#############################################

# Returns a matrix with 'k' orthonormal columns (k <= nrow(x)). If k exceeds 
# the rank of x, the extra columns complete the first ones to an orthonormal 
# set. The iterative algorithm of RSpectra is used for large matrices and 
# its result is checked; the LAPACK algorithm is used in all other cases. 

left.singular.vectors <- function(x, k)
{
p <- nrow(x)
s <- max(abs(x))
## Zero matrix: all orthonormal sets are solutions
if (s == 0) return(diag(1, p, k))
## Singular vectors do not depend on the scale of the matrix
x <- x / s 
u <- NULL
if (k < min(dim(x)) && min(dim(x)) >= 3) {
	u <- tryCatch({
		svdx <- svds(x, k, nu = k, nv = 0)
		o <- order(svdx$d, decreasing = TRUE)
		ux <- svdx$u[, o, drop = FALSE]
		valid <- all(is.finite(ux)) && all(is.finite(svdx$d)) && 
			max(abs(crossprod(ux) - diag(k))) < 1e-8 && 
			max(abs(sqrt(colSums(crossprod(x, ux)^2)) - svdx$d[o])) < 
				1e-8 * max(svdx$d)
		if (valid) ux else NULL
	}, error = function(e) NULL, warning = function(w) NULL)
}
if (is.null(u)) 
	u <- svd(x, nu = k, nv = 0)$u
u
}

