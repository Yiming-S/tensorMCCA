#########################################
# Function to simulate canonical weights 
#########################################

# simulate.v <- function(p, r, ortho = TRUE) {
# if (any(unlist(p) < 1)) 
	# stop("The values in 'dims' must be positive integers.")
# stopifnot(r >= 0)
# if (!is.list(p)) p <- list(p)
# p <- lapply(p, as.integer)
# r <- as.integer(r)
# if (r == 1) ortho <- FALSE
# if (ortho && any(unlist(p) < r))
	# warning("The generated canonical weight tensors",
		# " are not orthogonal to each other in all modes.")
# d <- sapply(p, length)
# m <- length(p)
# v <- vector("list", m * max(1, r))
# dim(v) <- c(m, max(1, r))
# for (i in 1:m) {
	# if (r == 0) {
		# v[[i]] <- lapply(p[[i]], numeric)
		# next
	# } 
	# for (k in 1:d[i]) {
		# vik <- matrix(runif(p[[i]][k] * r,-1, 1), p[[i]][k], r)
		# vik <- if (ortho) { 
			# svd(vik)$u
		# } else {
			# sweep(vik, 2, sqrt(colSums(vik^2)), "/")
		# }
		# nik <- ncol(vik)
		# for (l in 1:r) 
			# v[[i,l]][[k]] <- vik[, min(l, nik)]
	# }
# }
# v
# }


################################
# Function to simulate all data
################################



# # simulate.factor.model <- function(dimx, r, sigma2, xi, 
	# scale = c("block", "global"), ortho = FALSE)
# {
# ## Data dimensions
# d <- sapply(dimx, length) - 1L
# m <- length(dimx)
# n <- sapply(dimx, tail, 1)
# if (any(n != n[1])) 
	# stop(paste("The last values of the components of",
	# "'dimx' must all be equal (= number of instances)."))
# n <- n[1]
# p <- mapply(head, dimx, d, SIMPLIFY = FALSE)
# pp <- sapply(p, prod)
# stopifnot(r >= 0)
# r0 <- r <- as.integer(r)
# sigma2 <- rep_len(sigma2, r)
# stopifnot(length(xi) == 1 || length(xi) == length(dimx))
# nxi <- length(xi)
# scale <- match.arg(scale)

# ## Outputs
# x <- vector("list", m)
# v <- if (scale == "block") {
	# simulate.v(p, r, ortho)
# } else if (ortho == FALSE) {
	# scale.v(simulate.v(p, r, FALSE), "norm", "global", 
		# check.args = FALSE)
# } else {
	# orthogonalize.global(simulate.v(p, r, FALSE))
# }
# if (r == 0) {
	# score <- numeric(n)
# } else {
	# score <- sapply(sqrt(sigma2), function(sig) rnorm(n, 0, sig))
	# # score <- sweep(score, 2, colMeans(score))
	# # score[is.nan(score)] <- 0 
# }

# for (i in 1:m) {	
	# ## Simulate signal 
	# signal <- 0 
	# if (r > 0) {
		# vi <- matrix(, pp[i], r)
		# for (l in 1:r) 
			# vi[,l] <- Reduce(kronecker, rev(v[[i,l]]))
		# signal <- tcrossprod(vi, score)
		# dim(signal) <- c(p[[i]], n)
	# }	
	# ## Simulate noise
	# if (is.numeric(xi)) {
		# noise <- rnorm(pp[i] * n, 
			# sd = sqrt(xi[min(i, nxi)]))	
	# } else {
		# if ((nxi == 1 && i == 1) || nxi > 1)
			# R <- chol(xi[[i]])
		# noise <- crossprod(R, matrix(rnorm(pp[i] * n), pp[i], n))
	# }
	# dim(noise) <- c(p[[i]], n)		
	# # noise <- noise - as.vector(rowMeans(noise, dims = d[i]))
	# x[[i]] <- signal + noise
# }

# list(x = x, v = v, score = score)
# }


########################################
# Simulate model (2) with block scores
# under independence assumption on block scores
########################################


# X_it = sum_(l=1:r) v_i^l s_it^l + e_it       (2)


# ASSUMPTIONS ON THE SCORES
# with s_it^l, l=1:r, independent for each (i,t)
# but correlation among the s_it, i=1:m (for each (l,t))


# Inputs
# dimx:			dimensions of data tensors (list of length m)
# r:			rank of data decomposition
# score.cov:	numeric vector of length r 
#				or array of score covariances (m x m x r) 
#				or list of r covariance matrices of size m x m
# noise.cov:	numeric vector of length m
#				or list of m covariance matrices of size prod(pp[i]) x prod(pp[i])
#				where pp[i] is the length of the vectorized X_it 


# simulate.factor.model <- function(dimx, r, score.cov, noise.cov, 
	# scale = c("block", "global"), ortho = FALSE)
# {
# ## Data dimensions
# d <- sapply(dimx, length) - 1L
# m <- length(dimx)
# n <- sapply(dimx, tail, 1)
# if (any(n != n[1])) 
	# stop(paste("The last values of the components of",
	# "'dimx' must all be equal (= number of instances)."))
# n <- n[1]
# p <- mapply(head, dimx, d, SIMPLIFY = FALSE)
# pp <- sapply(p, prod)
# stopifnot(r >= 0)
# r0 <- r <- as.integer(r)

# ## Preprocess score covariance
# SIGMA <- score.cov
# if (is.vector(SIGMA)) {
	# SIGMA <- rep_len(SIGMA, r)
	# stopifnot(all(SIGMA >= 0))
# } else if (is.list(SIGMA)) {
	# SIGMA <- rep_len(SIGMA, r)
	# for (l in 1:r)
		# stopifnot(identical(dim(SIGMA[[l]]), c(m,m)))
	# SIGMA <- array(unlist(SIGMA), c(m, m, r))
# }
# stopifnot(is.numeric(SIGMA) || identical(dim(SIGMA), c(m,m,r)))

# ## Preprocess noise covariance
# PSI <- noise.cov
# if (is.numeric(PSI)) {
	# PSI <- rep_len(PSI, r)
# } else if (is.list(PSI)) {
	# stopifnot(length(PSI) == r)
	# for (l in 1:r) 
		# stopifnot(identical(dim(PSI[[l]]), c(pp[l],pp[l])))
# }

# scale <- match.arg(scale)

# ## Outputs
# x <- vector("list", m)
# v <- if (scale == "block") {
	# simulate.v(p, r, ortho)
# } else if (ortho == FALSE) {
	# scale.v(simulate.v(p, r, FALSE), "norm", "global", 
		# check.args = FALSE)
# } else {
	# orthogonalize.global(simulate.v(p, r, FALSE))
# }
# if (r == 0) {
	# score <- NULL
# } else if (is.vector(SIGMA)) {
	# score <- sapply(sqrt(SIGMA), function(sig) rep(rnorm(n, 0, sig), m))
	# dim(score) <- c(n, m, r)
# } else {
	# score <- array(0, dim = c(n, m, r))
	# for (l in 1:r) {
		# eig <- eigen(SIGMA[,,l], TRUE)
		# stopifnot(all(eig$values >= -(1e-14)))
		# k <- sum(eig$values > 0)
		# if (k == 0) next
		# score[,,l] <- matrix(rnorm(n*k), n, k) %*% 
			# (t(eig$vectors[,1:k]) * sqrt(eig$values[1:k]))
	# }
# }

# for (i in 1:m) {	
	# ## Simulate signal 
	# signal <- 0 
	# if (r > 0) {
		# for (l in 1:r) {
			# vil <- Reduce(kronecker, rev(v[[i,l]]))
		# signal <- signal + tcrossprod(vil, score[,i,l])
		# }
		# dim(signal) <- c(p[[i]], n)
	# }	
	# ## Simulate noise
	# if (is.numeric(PSI)) {
		# noise <- rnorm(pp[i] * n, sd = sqrt(PSI[i]))	
	# } else {		
		# eig <- eigen(PSI[[i]], TRUE)
		# stopifnot(all(eig$values >= -(1e-14)))
		# k <- sum(eig$values > 0)
		# noise <- if (k == 0) {
			# numeric(pp[i] * n) } else {
			# matrix(rnorm(n*k), n, k) %*% 
				# (t(eig$vectors[,1:k]) * sqrt(eig$values[1:k]))
		# }
	# }
	# dim(noise) <- c(p[[i]], n)		
	# x[[i]] <- signal + noise
# }

# list(x = x, v = v, score = score)
# }




#####################################
# Function to globally orthogonalize 
# sets of rank-1 tensors
#####################################

# Given rank-1 tensors v(i,l), i = 1, ..., m, and l = 1, ..., r,
# such that for each i, v(i,1), ..., v(i,r) have same dimensions,
# find scaling factors a(i,l) such that the tensors u(i,l) = a(i,l) v(i,l)
# satisfy (1/m) sum(i=1:m) < u(i,k), u(i,l) > = 0 if k != l, = 1 if k = l.   


orthogonalize.global <- function(v)
{
m <- NROW(v)
r <- NCOL(v)
if (r > 1) {
	cp <- aperm(tnsr.rk1.cp(v), c(3, 1, 2))
	a <- matrix(, m, r)
	for (l in 1:r) {
		if (l == 1) {
			a[,1] <- 1 / sqrt(mean(cp[,1,1]))
		} else {
			b <- matrix(cp[,1:(l-1),l] * a[,1:(l-1)], m, l-1)
			qrb <- qr(b)
			if (qrb$rank == m) 
				stop("Cannot make component ", l, " orthogonal to the ", 
					"previous ones by rescaling: too few datasets.")
			# Coefficients orthogonal to the columns of b: among all solutions, 
			# take the one closest to (1,...,1), i.e. to the tensors as given
			nullb <- qr.Q(qrb, complete = TRUE)[, (qrb$rank+1):m, drop = FALSE]
			a[,l] <- nullb %*% colSums(nullb)
			if (sum(a[,l]^2) < 1e-14 * m) a[,l] <- nullb[,1]
			# Rescale to have average squared norm equal to 1
			a[,l] <- a[,l] / sqrt(mean(a[,l]^2 * cp[,l,l]))
		}
		for (i in 1:m) 
			v[[i,l]][[1]] <- a[i,l] * v[[i,l]][[1]]
	}
}
scale.v(v, "norm", "global", check.args = FALSE)
}




###########################
# Cosine distance function 
# between rank-1 tensors
###########################

cosine.dist <- function(v1, v2)
{
stopifnot(is.list(v1) && is.list(v2))
stopifnot(length(v1) == length(v2))
len <- length(v1)
out <- numeric(len)
nrmfun <- function(x) sqrt(sum(x^2))
cpfun <- function(x, y) sum(x * y)
if (!is.null(dim(v1)) && !is.null(dim(v2)) && !identical(dim(v1), dim(v2)))
	stop("'v1' and 'v2' must have the same dimensions (datasets x components).")
for (i in 1:len) {
	if (length(v1[[i]]) != length(v2[[i]]) || 
		any(sapply(v1[[i]], length) != sapply(v2[[i]], length)))
		stop("The rank-1 tensors in 'v1' and 'v2' must have the same dimensions.")
	nrm1 <- prod(sapply(v1[[i]], nrmfun))
	nrm2 <- prod(sapply(v2[[i]], nrmfun))
	## The distance is not defined if a tensor is zero
	if (nrm1 == 0 || nrm2 == 0) {
		out[i] <- NA
		next
	}
	cp12 <- prod(mapply(cpfun, v1[[i]], v2[[i]]))
	out[i] <- 1 - (cp12 / nrm1 / nrm2)
}
dim(out) <- dim(v1)
out
}



###########################
# Cosine distance function 
# between rank-1 tensors 
# taking sign into account
###########################

# For each component, the canonical tensors of all datasets change sign 
# together. The sign is decided from the datasets where both tensors are 
# nonzero. The same rule applies whether the tensors are given as a list 
# (single component) or as a matrix of lists (datasets x components).

cosine.dist.mod <- function(v1, v2)
{
distance <- cosine.dist(v1, v2)
shape <- dim(distance)
if (is.null(shape)) dim(distance) <- c(length(distance), 1L)
idx <- which(colMeans(distance, na.rm = TRUE) > 1)
if (length(idx) > 0) 
	distance[,idx] <- 2 - distance[,idx]
dim(distance) <- shape
distance
}


################################################
# Distance between (projectors associated with)
# spaces spanned by two sets of rank-1 tensors
################################################

space.dist <- function(v1, v2)
{
if (!is.matrix(v1)) dim(v1) <- c(length(v1), 1)
if (!is.matrix(v2)) dim(v2) <- c(length(v2), 1)
v1 <- scale.v(v1, check.args = FALSE)
v2 <- scale.v(v2, check.args = FALSE)
if (nrow(v1) != nrow(v2))
	stop("'v1' and 'v2' must have the same number of datasets.")
m <- nrow(v1)
distance <- numeric(m)
## The two sets of tensors can have different numbers of components
expand <- function(v, i) {
	out <- matrix(0, prod(sapply(v[[i,1]], length)), ncol(v))
	for (l in 1:ncol(v))
		out[,l] <- if (length(v[[i,l]]) == 1L) {
			v[[i,l]][[1]] } else Reduce(kronecker, rev(v[[i,l]]))
	out
}
for (i in 1:m) {
	v1i <- expand(v1, i)
	v2i <- expand(v2, i)
	if (nrow(v1i) != nrow(v2i))
		stop("The tensors in 'v1' and 'v2' must have the same dimensions.")
	qr1i <- qr(v1i)
	qr2i <- qr(v2i)
	rk1i <- qr1i$rank
	rk2i <- qr2i$rank
	# Only the first columns of the Q factors span the spaces of interest
	cp <- crossprod(qr.Q(qr1i)[, seq_len(rk1i), drop = FALSE], 
		qr.Q(qr2i)[, seq_len(rk2i), drop = FALSE])
	if (rk1i + rk2i == 0) next # two null spaces: zero distance
	# distance[i] <- sqrt(max(rk1i + rk2i - 2 * sum(cp^2), 0))
	distance[i] <- max(rk1i + rk2i - 2 * sum(cp^2), 0) / (rk1i + rk2i)
}
distance
}	



#################################
# Function to reshape output of 
# 'mgcca_array' of package RGCCA 	
#################################

reshape.mgcca <- function(v)
{
m <- length(v$a)
r <- ncol(v$a[[1]])
vout <- vector("list", m * r)
dim(vout) <- c(m, r)
for (i in 1:m) {
	is.null.b <- is.null(v$b[[i]])
	is.null.c <- is.null(v$c[[i]])
	for (l in 1:r) {
		vout[[i,l]] <- if (is.null.b) {
			list(v$a[[i]][,l])	
		} else if (is.null.c) {
			list(v$b[[i]][,l])
		} else {
			list(v$b[[i]][,l], v$c[[i]][,l])
		}	
	}
}
vout	
}



######################################
# Function to reshape output of 'ctd'  	
#####################################

reshape.ctd <- function(v)
{
m <- length(v)
r <- ncol(v[[1]][[1]])
vout <- vector("list", m * r)
dim(vout) <- c(m, r)
for (i in 1:m) {
	di <- length(v[[i]]) - 1L
	if (any(sapply(v[[i]][seq_len(di)], NCOL) != r))
		stop("All factors must have one column per component.")
	for (l in 1:r) {
		vout[[i,l]] <- if (r == 1L) {
			lapply(v[[i]][seq_len(di)], as.vector)
		} else {
			lapply(v[[i]][seq_len(di)], function(x) x[,l])
		}
	}
}
vout		
}



############################################
# Function to calculate the signal-to-noise 
# ratio in the factor model
############################################

# Numeric vectors and lists in 'score.cov' and 'noise.cov' are recycled as in 
# 'simulate.factor.model.cov'. A model without factors (empty 'score.cov') 
# has a ratio of zero. The variances are handled as mantissa x 2^exponent, 
# so that equivalent models with very different scales for the canonical 
# weights and the scores give the same ratio. 

SNR.fun <- function(v, score.cov, noise.cov)
{
if (!is.matrix(v)) 
	dim(v) <- c(length(v), 1L)
r <- ncol(v)
m <- nrow(v)
lenv <- sapply(v[,1], function(ll) prod(sapply(ll, length)))

## Number of components specified by the score covariance
array.cov <- (length(dim(score.cov)) == 3L)
ncov <- if (is.list(score.cov)) { length(score.cov) 
	} else if (array.cov) { dim(score.cov)[3] 
	} else if (is.matrix(score.cov)) { 1L 
	} else length(score.cov)
if (ncov == 0L) r <- 0L # model without factors

## Auxiliary functions: nonnegative number(s) as mantissa x 2^exponent,
## squared norm of a vector, and sum of numbers in this form
split2 <- function(x) {
	e <- numeric(length(x))
	pos <- which(x > 0)
	e[pos] <- floor(log2(x[pos]))
	list(m = x / 2^e, e = e)
}
sqnorm2 <- function(x) {
	s <- max(abs(x))
	if (s == 0) return(c(0, 0))
	e <- floor(log2(s))
	c(sum((x / 2^e)^2), 2 * e)
}
sum2 <- function(mant, expo) {
	pos <- which(mant > 0)
	if (length(pos) == 0) return(list(m = 0, e = 0))
	e <- max(expo[pos])
	list(m = sum(mant[pos] * 2^(expo[pos] - e)), e = e)
}

## Signal variance
signal.m <- signal.e <- matrix(0, m, r)
for (l in seq_len(r)) {
	idx <- (l - 1L) %% ncov + 1L
	score.var <- if (is.list(score.cov)) {
		diag(as.matrix(score.cov[[idx]]))
	} else if (array.cov) {
		diag(matrix(score.cov[,,idx], dim(score.cov)[1]))
	} else if (is.matrix(score.cov)) {
		diag(score.cov)
	} else {
		score.cov[idx]
	}
	score.var <- split2(rep_len(score.var, m))
	for (i in 1:m) {
		nrm <- sapply(v[[i,l]], sqnorm2)
		signal.m[i,l] <- prod(nrm[1,]) * score.var$m[i]
		signal.e[i,l] <- sum(nrm[2,]) + score.var$e[i]
	}
}
signal <- sum2(signal.m, signal.e)

## Noise variance
noise.var <- if (is.list(noise.cov)) {
	sapply(noise.cov[1:m], function(a) sum(diag(as.matrix(a))))
} else rep_len(noise.cov, m)
noise.var <- split2(noise.var)
if (!is.list(noise.cov)) noise.var$m <- noise.var$m * lenv
noise <- sum2(noise.var$m, noise.var$e)

## Ratio
e <- signal$e - noise$e
(signal$m / noise$m * 2^(e %/% 2)) * 2^(e - e %/% 2)
}


#####################################
# Function to best match estimated 
# canonical weights to true weights
#####################################


best.assign <- function(vhat, v)
{
stopifnot(identical(dim(vhat), dim(v)))
m <- nrow(v)
r <- ncol(v)
if (r == 1) return(1)
cp <- matrix(0, r, r)
for (k in 1:r) {
	for (l in 1:r) {
		cp[k,l] <- abs(sum(tnsr.rk1.cp(v[,k], vhat[,l])))
	}
}
as.integer(clue::solve_LSAP(cp, TRUE))
}