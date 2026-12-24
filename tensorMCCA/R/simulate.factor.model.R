#########################################
# Function to simulate canonical weights 
#########################################

simulate.v <- function(p, r, scale = 1,  
	ortho = c("cyclical", "random", "alldim", "maxdim", "none")) 
{
## Check input arguments
stopifnot(all(unlist(p) >= 1))
stopifnot(length(r) == 1 && r >= 0)
stopifnot(length(scale) %in% c(1, length(p)))
stopifnot(all(scale >= 0))

## Preprocess input arguments
if (!is.list(p)) p <- list(p)
p <- lapply(p, as.integer)
d <- sapply(p, length)
m <- length(p)
r <- as.integer(r)
if (r == 0) {
	r <- 1
	scale <- numeric(m)
}
seq2r <- if (r > 1) 2:r else NULL
if (r == 1) ortho == "none"
if (length(scale) < m) scale <- rep(scale, m)
ortho.mode <- NULL
if (is.numeric(ortho)) {
	if (!(length(ortho) %in% c(1, m)) || any(ortho != round(ortho)))
		stop("If numeric, 'ortho' must be a single integer or a vector of ", 
			"integers with one entry for each element of 'p'.")
	ortho <- rep_len(as.integer(ortho), m)
	invalid <- which(ortho < 1 | ortho > d)
	if (length(invalid) > 0)
		stop("Invalid mode in 'ortho' for dataset ", invalid[1], 
			": it must be an integer between 1 and ", d[invalid[1]], ".")
} else {
	ortho <- match.arg(ortho)
	if (ortho %in% c("cyclical", "random")) {
		x <- lapply(p, function(dims) array(0L, dim = c(dims, 1)))
		ortho.mode <- set.ortho.mode(x, r, method = ortho)
	}
}

## Error message
err <- paste("Orthogonality constraints cannot be accommodated.",
	"Consider using a different type of constraint in 'ortho'",
	"or setting a smaller value for 'r'.")

## Function to generate random vectors with unit norm 
randvec <- function(p, r = 1) {
	if (r == 1) {
		x <- runif(p,-1, 1)
		return(x / sqrt(sum(x^2)))
	}
	x <- matrix(runif(p * r,-1, 1), p, r)
	sweep(x, 2, sqrt(colSums(x^2)), "/")
}

## Output 
v <- vector("list", m * r)
dim(v) <- c(m, r)

## Main loop
for (i in 1:m) {
	if (scale[i] == 0) {
		v[i,] <- replicate(r, lapply(p[[i]], numeric), FALSE)
		next
	}
	if (!is.null(ortho.mode)) {
		v[[i,1]] <- lapply(p[[i]], randvec)
		for (l in seq2r) {
			for (k in 1:d[i]) {
				idx <- which(unlist(ortho.mode[i,1:(l-1),l]) == k)
				if (length(idx) == 0) {
					v[[i,l]][[k]] <- randvec(p[[i]][k])
				} else {
					vecs <- sapply(v[i,idx], "[[", k)
					qrvecs <- qr(vecs)
					if (qrvecs$rank == p[[i]][k]) stop(err)
					v[[i,l]][[k]] <- qr.Q(qrvecs, TRUE)[,qrvecs$rank + 1]
				}
			}	
		}		
	} else {
		kk <- if (is.numeric(ortho)) { 
			ortho[i] 
		} else if (ortho == "alldim") {
			1:d[i]
		} else if (ortho == "maxdim") {
			which.max(p[[i]])
		} else if (ortho == "none") {
			NULL
		}
		for (k in 1:d[i]) {
			vik <- matrix(randvec(p[[i]][k], r), ncol = r)
			if (k %in% kk) {
				if (r > p[[i]][k]) stop(err)
				vik <- qr.Q(qr(vik))
			}
			for (l in 1:r) v[[i,l]][[k]] <- vik[,l]			
		}
	} 
	
	## Rescale tensors if needed 
	if (scale[i] != 1) {
		for (l in 1:r) 
			v[[i,l]][[1]] <- v[[i,l]][[1]] * scale[i] 
	}
}
v
}


######################################
# Function to simulate factor model
# associated to covariance-based MCCA
######################################

# X(i,t) = sum(l=1:r) s(t,l) V(i,l) + E(i,t) with V(i,l) rank-1

simulate.factor.model.cov <- function(n, p, r, scale.v = 1, score.cov = NULL, 
	noise.cov = NULL, ortho.v = c("cyclical", "random", "alldim", "maxdim", "none"),
	center = TRUE)
{
## Data dimensions
d <- sapply(p, length)
m <- length(p)
pp <- sapply(p, prod)
stopifnot(r >= 0)
r <- as.integer(r)
if (is.character(ortho.v)) ortho.v <- match.arg(ortho.v)

## Eigenvalue decomposition of a covariance matrix, which must be symmetric
## and positive semidefinite up to rounding errors. Eigenvalues within 
## rounding errors of zero are set to zero.
eigen.cov <- function(S, name) {
	if (!is.numeric(S) || any(!is.finite(S)))
		stop("The covariance matrices in '", name, "' must be numeric ",
			"and finite.")
	if (max(abs(S - t(S))) > 1e-10 * max(abs(S)))
		stop("The covariance matrices in '", name, "' must be symmetric.")
	eig <- eigen(S, TRUE)
	eigtol <- 1e-10 * max(abs(eig$values))
	if (any(eig$values < -eigtol)) 
		stop("The covariance matrices in '", name, "' must be positive ", 
			"semidefinite.")
	eig$values[eig$values <= eigtol] <- 0
	eig
}

## Preprocess score covariance
if (is.null(score.cov)) score.cov <- 1
SIGMA <- score.cov
if (is.vector(SIGMA) && is.numeric(SIGMA)) {
	SIGMA <- rep_len(SIGMA, r)
	stopifnot(all(SIGMA >= 0))
} else if (is.list(SIGMA)) {
	SIGMA <- rep_len(SIGMA, r)
	for (l in seq_len(r)) {
		if (!is.matrix(SIGMA[[l]])) 
			SIGMA[[l]] <- as.matrix(SIGMA[[l]])
		stopifnot(all(dim(SIGMA[[l]]) == m))	
	}	
	SIGMA <- array(as.numeric(unlist(SIGMA)), c(m, m, r))
} else {
	## Matrix (single component) or array with one matrix per component
	if (is.matrix(SIGMA) && r == 1) dim(SIGMA) <- c(dim(SIGMA), 1L)
	if (!is.numeric(SIGMA) || !identical(dim(SIGMA), c(m, m, r)))
		stop("If 'score.cov' is an array, its dimensions must be ", 
			"(m,m,r) with m the length of 'p'.")
}

## Preprocess noise covariance
if (is.null(noise.cov)) noise.cov <- 1
PSI <- noise.cov
if (is.numeric(PSI)) {
	PSI <- rep_len(PSI, m)
} else if (is.list(PSI)) {
	stopifnot(length(PSI) == m)
	for (i in 1:m) {
		if (!is.matrix(PSI[[i]])) 
			PSI[[i]] <- as.matrix(PSI[[i]])
		stopifnot(all(dim(PSI[[i]]) == pp[i]))
	}	
}

## Outputs
x <- vector("list", m)
if (r == 0) {
	v <- vector("list", m)
	for (i in 1:m) v[[i]] <- lapply(p[[i]], numeric)
} else {
	v <- simulate.v(p, r, scale.v, ortho.v)
}
if (r == 0) {
	score <- array(0, c(n, m, 1))
} else if (is.vector(SIGMA)) {
	score <- sapply(sqrt(SIGMA), function(sig) rep(rnorm(n, 0, sig), m))
	dim(score) <- c(n, m, r)
} else {
	score <- array(0, dim = c(n, m, r))
	for (l in 1:r) {
		eig <- eigen.cov(matrix(SIGMA[,,l], m, m), "score.cov")
		k <- sum(eig$values > 0)
		if (k == 0) next
		score[,,l] <- matrix(rnorm(n*k), n, k) %*% 
			(t(eig$vectors[,1:k]) * sqrt(eig$values[1:k]))
	}
}

for (i in 1:m) {	
	## Simulate signal 
	signal <- 0 
	if (r > 0) {
		for (l in 1:r) {
			vil <- outer.prod.nodim(v[[i,l]])
			# vil <- Reduce(kronecker, rev(v[[i,l]]))
			signal <- signal + tcrossprod(vil, score[,i,l])
		}
		dim(signal) <- c(p[[i]], n)
	}	
	## Simulate noise
	if (is.numeric(PSI)) {
		noise <- rnorm(pp[i] * n, sd = sqrt(PSI[i]))	
	} else {		
		eig <- eigen.cov(PSI[[i]], "noise.cov")
		k <- sum(eig$values > 0)
		noise <- if (k == 0) {
			numeric(pp[i] * n) 
		} else { 
			sweep(eig$vectors[,1:k,drop=FALSE], 2, sqrt(eig$values[1:k]), "*") %*% 
			matrix(rnorm(n*k), k, n)
		}
	}
	dim(noise) <- c(p[[i]], n)		
	x[[i]] <- signal + noise
}

if (center) {
	for (i in 1:m) {
		xbar <- rowMeans(x[[i]], dims = d[i])
		x[[i]] <- sweep(x[[i]], 1:d[i], xbar)
	}
	sbar <- colMeans(score)
	score <- sweep(score, 2:3, sbar)
}

list(x = x, v = v, score = score)
}



#######################################
# Function to simulate factor model
# associated to correlation-based MCCA
#######################################

# X(i,t) = A(i) [sum(l=1:p(i)) (s(t,l) + e(i,t,l)) V(i,l)] 
# with A(i) square root covariance operator and V(i,l) rank-1
# var(s(t,l) + e(i,t,l)) = 1, s(t,l) = 0 for l > r
# The scores returned by the function are the coefficients s(t,l) + e(i,t,l) 
# of the tensors V(i,l), l = 1, ..., r. If these tensors are not orthonormal 
# (ortho.v = "none"), the scores differ from the inner products < X(i,t), V(i,l) >. 

simulate.factor.model.cor <- function(n, p, r, score.var, x.cov = NULL, 
	ortho.v = c("cyclical", "random", "alldim", "maxdim", "none"),
	center = TRUE)
{
## Data dimensions
d <- sapply(p, length)
m <- length(p)
pp <- sapply(p, prod)
stopifnot(r >= 0)
r <- as.integer(r)
r <- min(r, pp)
if (is.character(ortho.v)) ortho.v <- match.arg(ortho.v)

## Preprocess score variance
stopifnot(is.numeric(score.var))
stopifnot(all(score.var >= 0 & score.var <= 1))
score.var <- rep_len(score.var, r)
score.var <- sort(score.var, decreasing = TRUE)

## Preprocess data covariance
if (is.null(x.cov)) x.cov <- 1
if (is.numeric(x.cov)) {
	if (any(x.cov < 0)) 
		stop("If 'x.cov' is a numeric vector, its entries ",
			"represent variances and must be nonnegative.")
	x.cov <- rep_len(x.cov, m)
} else if (is.list(x.cov)) {
	err <- paste("If 'x.cov' is specified as a list, ",
		"it must have the same length as 'p' and contain ",
		"square matrices whose dimensions match 'p'.")
	if (length(x.cov) != m || !all(sapply(x.cov, is.matrix))) stop(err)
	for (i in 1:m) 
		if (!all(dim(x.cov[[i]]) == pp[i])) stop(err)
} else {
	stop("'x.cov' must be a numeric vector or a list of matrices.")
}

## Calculate square root covariance matrices (symmetric square roots)
if (is.list(x.cov)) {
	sqrt.x.cov <- vector("list", m)
	for (i in 1:m) {
		S <- x.cov[[i]]
		if (any(!is.finite(S)) || max(abs(S - t(S))) > 1e-10 * max(abs(S)))
			stop("The matrices in 'x.cov' must be finite and symmetric.")
		eig <- eigen(S, TRUE)
		if (any(eig$values < -1e-10 * max(abs(eig$values))))
			stop("The matrices in 'x.cov' must be positive semidefinite.")
		sqrt.x.cov[[i]] <- eig$vectors %*% 
			(sqrt(pmax(eig$values, 0)) * t(eig$vectors))
	}
}

## Generate factor loadings
if (r == 0) {
	v <- NULL
} else {
	v <- simulate.v(p, r, 1, ortho.v)
}

## Generate factors = scores
if (r > 0) {
	s <- sapply(sqrt(score.var), function(sig) rep(rnorm(n, 0, sig), m))
	e <- sapply(sqrt(1-score.var), function(sig) rnorm(m*n, 0, sig))
	score <- s + e
	dim(score) <- c(n,m,r)
} else {
	score <- NULL
}

## Generate data tensors
x <- vector("list", m)
for (i in 1:m) {	
	xx <- matrix(rnorm(n*pp[i]), pp[i], n)
	if (r > 0) {
		vi <- sapply(v[i,], outer.prod.nodim)
		vvi <- if (identical(ortho.v, "none")) qr.Q(qr(vi)) else vi
		xx <- xx - vvi %*% crossprod(vvi, xx)
		xx <- xx + tcrossprod(vi, score[,i,])
	}
	if (is.numeric(x.cov)) {
		x[[i]] <- sqrt(x.cov[i]) * xx
	} else if (is.list(x.cov)) {
		x[[i]] <- sqrt.x.cov[[i]] %*% xx
	}
	dim(x[[i]]) <- c(p[[i]], n)
}

## Center data and scores if needed
if (center) {
	for (i in 1:m) {
		xbar <- rowMeans(x[[i]], dims = d[i])
		x[[i]] <- sweep(x[[i]], 1:d[i], xbar)
	}
	if (r > 0) {
		sbar <- colMeans(score)
		score <- sweep(score, 2:3, sbar)
	}
}

list(x = x, v = v, score = score)
}

