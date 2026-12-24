mcca.boot <- function(x, object, 
	target = c("v", "score.cov", "noise.cov", "score.cor", "noise.cor"),
	resample = c("data", "residuals"), nboot = 100, parallel = TRUE, 
	control = list())
{
## Determine bootstrap targets
lookup <- c("v", "score.cov", "noise.cov", "score.cor", "noise.cor")
target <- lookup[pmatch(target, lookup)]
if (length(target) == 0L || anyNA(target))
	stop("Please specify at least one valid bootstrap target.")
if (length(nboot) != 1L || !is.numeric(nboot) || is.complex(nboot) ||
	!is.finite(nboot) || nboot < 1 || nboot != floor(nboot))
	stop("'nboot' must be a positive integer.")

## Match other arguments
resample <- match.arg(resample)
.errorhandling <- match.arg(control[[".errorhandling"]],  
	c("stop", "remove", "pass"))
unbiased.score.cov <- as.logical(control[["unbiased.score.cov"]])
if (length(unbiased.score.cov) == 0) unbiased.score.cov <- TRUE
unbiased.noise.cov <- as.logical(control[["unbiased.noise.cov"]])
if (length(unbiased.noise.cov) == 0) unbiased.noise.cov <- TRUE

## Determine if bootstrap should be computed in parallel 
parallel.flag <- FALSE
if (parallel) {
	parallel.flag <- require(foreach) && getDoParRegistered()
	if (!parallel.flag) 
		warning("Executing the function sequentially. For parallel execution,", 
			"please load the package 'foreach' and register a backend, e.g.,",
			"'doParallel', before running 'mcca.boot'.")
}

## Numeric vectors are datasets with a single feature
for (i in seq_along(x)) {
	if (is.vector(x[[i]]) && !is.list(x[[i]])) 
		dim(x[[i]]) <- c(1L, length(x[[i]]))
}

## Data dimensions
m <- length(x)
dimx <- lapply(x, dim)
p <- lapply(dimx, function(dims) dims[-length(dims)])
n <- tail(dimx[[1]], 1) 
d <- sapply(p, length)

## Type of maximization in fitted object
r <- object$call.args$r
v <- object$v
if (is.null(dim(v))) dim(v) <- c(m, r)
call.args <- object$call.args
objective.type <- call.args$objective.type

## Prepare resampling in case of residual-based bootstrap
if (resample == "data") {
	xx <- x
} else { # resample == "residuals"
	resid <- calculate.residuals(x, object, matrix.out = TRUE)
	fitted <- lapply(1:m, function(i) as.numeric(x[[i]]) - resid[[i]])
	xx <- list(fitted = fitted, resid = resid, dimx = dimx)
}

## Perform bootstrap in parallel or sequentially 
if (parallel.flag) {
	boot.out <- foreach(b = seq_len(nboot), .errorhandling = .errorhandling) %dopar% {
			mcca.boot.single(xx, resample, target, call.args, 
				unbiased.score.cov, unbiased.noise.cov, v) 
	}
} else {
	boot.out <- vector("list", nboot)
	if (.errorhandling == "stop") {
		for (b in seq_len(nboot))
			boot.out[[b]] <- mcca.boot.single(xx, resample, target, call.args, 
				unbiased.score.cov, unbiased.noise.cov, v)
	} else {
		for (b in seq_len(nboot))
			boot.out[[b]] <- tryCatch(
				mcca.boot.single(xx, resample, target, call.args, 
					unbiased.score.cov, unbiased.noise.cov, v), 
				error = function(e) e)
	}
	if (.errorhandling == "remove") {
		error.flag <- sapply(boot.out, inherits, what = "error")
		if (any(error.flag)) boot.out <- boot.out[!error.flag]
	}
}

## Estimate inference targets from original data
mcca.out <- list()
if ("v" %in% target) mcca.out$v <- object$v
score.target <- NULL
if ("score.cov" %in% target) score.target <- "cov"
if ("score.cor" %in% target) score.target <- c(score.target, "cor")
if (!is.null(score.target)) 
	mcca.out <- c(mcca.out, calculate.score.cov(object, score.target, 
		unbiased.score.cov, matrix.out = FALSE))
noise.target <- NULL
if ("noise.cov" %in% target) noise.target <- "cov"
if ("noise.cor" %in% target) noise.target <- c(noise.target, "cor")
if (!is.null(noise.target)) 
	mcca.out <- c(mcca.out, calculate.noise.cov(x, object, type = noise.target, 
		unbiased.noise.cov, matrix.out = FALSE))

## Report the samples for which the corrected correlations between 
## global scores are not available
if ("score.cor" %in% target) {
	test <- function(obj) !inherits(obj, "error") && anyNA(obj$global.score.cor)
	na.orig <- test(mcca.out)
	na.boot <- which(vapply(boot.out, test, logical(1)))
	if (na.orig || length(na.boot) > 0) {
		msg <- c(if (na.orig) "the original sample", 
			if (length(na.boot) > 0) paste0(length(na.boot), " of ", 
				length(boot.out), " bootstrap replicates (", 
				paste(head(na.boot, 10), collapse = ", "), 
				if (length(na.boot) > 10) ", ...", ")"))
		warning("The corrected covariance matrix of the global scores ", 
			"is not positive semidefinite for ", paste(msg, collapse = " and "), 
			". The corresponding correlations are reported as NA. ", 
			"Uncorrected correlations can be obtained with ", 
			"'control = list(unbiased.score.cov = FALSE)'.")
	}
}

list(bootstrap = boot.out, original = mcca.out)
}


###################
# Helper functions
###################


calculate.score.cov <- function(object, type = c("cov", "cor"), 
	unbiased = TRUE, matrix.out = TRUE)
{
type <- intersect(type, c("cov", "cor")) 
if (length(type) == 0) 
	stop("Please specify 'type' as 'cov', 'cor', or both these values.")
out <- list()
block.score <- object$block.score
dims <- dim(block.score)
n <- dims[1]
m <- dims[2]
r <- dims[3]
global.score <- object$global.score
## Covariance matrix of the global scores corrected for the noise in the 
## block scores: average of the covariance matrices between the scores of 
## distinct datasets. This is equal to (m cov(global scores) - mean of the 
## covariance matrices of block scores) / (m - 1), without the loss of 
## accuracy of the subtraction when datasets have very different scales. 
cross.score.cov <- function() {
	out <- matrix(0, r, r)
	for (i in 1:m) {
		for (j in (1:m)[-i]) 
			out <- out + cov(matrix(block.score[,i,], n, r), 
				matrix(block.score[,j,], n, r))
	}
	(out + t(out)) / (2 * m * (m-1))
}
if ("cov" %in% type) {	
	block.score.cov <- 
		array(apply(block.score, 3, cov), dim = c(m, m, r))
	out$block.score.cov <- block.score.cov
	global.score.cov <- if (unbiased) {
		cross.score.cov() } else cov(global.score)
	out$global.score.cov <- global.score.cov
	if (!matrix.out) {
		idx <- which(lower.tri(matrix(0, m, m), TRUE))
		dim(out$block.score.cov) <- c(m^2, r)
		out$block.score.cov <- out$block.score.cov[idx,,drop = FALSE]
		idx <- which(lower.tri(matrix(0, r, r), TRUE))
		out$global.score.cov <- out$global.score.cov[idx]	
	}
}
if ("cor" %in% type) {
	if ("cov" %in% type) {
		out$block.score.cor <- 
			array(apply(block.score.cov, 3, cov2cor), dim = c(m, m, r))
		out$global.score.cor <- if (unbiased) {
			cov2cor.psd(global.score.cov) } else cov2cor(global.score.cov)
	} else {
		out$block.score.cor <- 
			array(apply(block.score, 3, cor), dim = c(m, m, r))
		out$global.score.cor <- if (unbiased) {
			cov2cor.psd(cross.score.cov()) } else cor(global.score)
	}
	if (!matrix.out) {
		idx <- which(lower.tri(matrix(0, m, m)))
		dim(out$block.score.cor) <- c(m^2, r)
		out$block.score.cor <- out$block.score.cor[idx,,drop = FALSE]
		idx <- which(lower.tri(matrix(0, r, r)))
		out$global.score.cor <- out$global.score.cor[idx]	
	}
}
out
}



# # calculate.score.cov.no.bias <- function(score)
# {
# stopifnot(length(dim(score)) == 3)
# n <- dim(score)[1]
# m <- dim(score)[2]
# r <- dim(score)[3]

# global.score.cov <- matrix(0, r, r)
# mask <- lower.tri(matrix(0, m, m))
# for (l1 in 1:r) {
	# for (l2 in 1:l1) {
		# cov12 <- cov(score[,,l1], score[,,l2])
		# global.score.cov[l1,l2] <- mean(cov12[mask]) 
		# global.score.cov[l2,l1] <- global.score.cov[l1,l2]
	# }
# }
# global.score.cov
# }




calculate.residuals <- function(x, object, matrix.out = FALSE)
{
m <- length(x)
dimx <- lapply(x, dim)
n <- tail(dimx[[1]], 1)
r <- object$call.args$r	
objective.type <- object$call.args$objective.type
scale.cnstr <- object$call.args$scope
ortho.type <- object$call.args$ortho.type
test <- ((objective.type == "cov") && (scale.cnstr == "block") && 
	(ortho.type == "weight"))
resid <- vector("list", m)
for (i in 1:m) { 
	resid[[i]] <- matrix(x[[i]], ncol = n)
	vi <- matrix(unlist(tnsr.rk1.expand(object$v[i,])), ncol = r) 
	if (test) {
		score <- matrix(object$block.score[,i,], n, r)
	} else {
		qr.vi <- qr(vi)
		vi <- qr.Q(qr.vi)[,seq_len(qr.vi$rank), drop = FALSE]
		score <- crossprod(resid[[i]], vi)
	}
	resid[[i]] <- resid[[i]]  - tcrossprod(vi, score)
	if (!matrix.out) dim(resid[[i]]) <- dimx[[i]]	
}
resid	
}





calculate.noise.cov <- function(x, object, type = c("cov", "cor"), 
	unbiased = TRUE, matrix.out = TRUE)
{
type <- intersect(type, c("cov", "cor")) 
if (length(type) == 0) 
	stop("Please specify 'type' as 'cov', 'cor', or both these values.")
out <- list()
m <- length(x)
n <- tail(dim(x[[1]]), 1)
r <- NCOL(object$v)
pp <- vapply(x, function(xx) length(xx) / n, numeric(1))
if (unbiased) {
	## The noise covariance of a dataset is its covariance minus that of its 
	## signal part. The latter is L S L^T with L the loadings of the dataset
	## and S the covariance matrix of the factors. Assuming that the noise is 
	## uncorrelated across datasets, S is estimated by averaging the 
	## covariances of estimated factors over all pairs of distinct datasets. 
	xmat <- loadings <- noise.cov <- vector("list", m)
	factors <- array(0, c(n, m, r))
	nonzero <- matrix(FALSE, m, r) 
	for (i in 1:m) {
		xmat[[i]] <- matrix(x[[i]], ncol = n)
		xmat[[i]] <- xmat[[i]] - rowMeans(xmat[[i]])
		vi <- matrix(unlist(tnsr.rk1.expand(object$v[i,])), ncol = r)
		nonzero[i,] <- (colSums(vi^2) > 0)
		if (object$call.args$objective.type == "cov") {
			## Model x(i,t) = sum(l=1:r) s(t,l) v(i,l) + e(i,t): the canonical 
			## weights are the loadings, the factors are fitted by least squares
			loadings[[i]] <- vi
			factors[,i,] <- crossprod(xmat[[i]], vi) %*% ginv(crossprod(vi))
		} else {
			## The canonical weights map the data to the factors (= scores),  
			## the loadings are obtained by regressing the data on the factors
			fi <- crossprod(xmat[[i]], vi)
			factors[,i,] <- fi
			loadings[[i]] <- (xmat[[i]] %*% fi) %*% ginv(crossprod(fi))
		}
	}
	factor.cov <- npairs <- matrix(0, r, r)
	for (i in 1:m) {
		for (j in (1:m)[-i]) {
			mask <- tcrossprod(nonzero[i,], nonzero[j,])
			factor.cov <- factor.cov + mask * cov(matrix(factors[,i,], n, r), 
				matrix(factors[,j,], n, r))
			npairs <- npairs + mask
		}
	}
	factor.cov <- factor.cov / pmax(npairs, 1)
	for (i in 1:m) 
		noise.cov[[i]] <- tcrossprod(xmat[[i]]) / (n-1) - 
			loadings[[i]] %*% tcrossprod(factor.cov, loadings[[i]])
	if ("cov" %in% type) 
		out$noise.cov <- noise.cov
	if ("cor" %in% type) 
		out$noise.cor <- lapply(noise.cov, cov2cor)
	rm(xmat, loadings, factors, noise.cov)
} else {
	resid <- calculate.residuals(x, object, matrix.out = TRUE)
	if ("cov" %in% type) 
		out$noise.cov <- lapply(resid, function(x) cov(t(x)))
	if ("cor" %in% type) 
		out$noise.cor <- lapply(resid, function(x) cor(t(x)))
	rm(resid)
}
if (!matrix.out) {
	for (i in 1:m) {
		if ("cov" %in% type) {
			idx <- which(lower.tri(matrix(0, pp[i], pp[i]), diag = TRUE))
			out$noise.cov[[i]] <- out$noise.cov[[i]][idx]	
		}
		if ("cor" %in% type) {
			idx <- which(lower.tri(matrix(0, pp[i], pp[i]), diag = FALSE))
			out$noise.cor[[i]] <- out$noise.cor[[i]][idx]	
		}
	}
}
out
}


mcca.boot.single <- function(x, resample, target, call.args, 
	unbiased.score.cov, unbiased.noise.cov, vref = NULL) {
	
## Data dimensions
if (resample == "data") {
	m <- length(x)
	dimx <- lapply(x, dim)
} else { # resample == "residuals"
	dimx <- x$dimx
	m <- length(dimx) 
}
n <- tail(dimx[[1]], 1) 
out <- list()

## Resample data
idx <- sample(n, n, replace = TRUE)
if (resample == "data") {
	xstar <- x
	p <- lapply(dimx, function(dims) dims[-length(dims)])
	for (i in 1:m) {
		dim(xstar[[i]]) <- c(prod(p[[i]]), n)
		xstar[[i]] <- xstar[[i]][,idx, drop = FALSE]
		dim(xstar[[i]]) <- dimx[[i]]
	}
} else { # resample == "residuals"
	xstar <- vector("list", m)
	for (i in 1:m) {
		xstar[[i]] <- x$fitted[[i]] + x$resid[[i]][,idx, drop = FALSE]
		dim(xstar[[i]]) <- dimx[[i]]
	}
}

# Restore explicit initial values, or retain the fitted named initializer.
initial <- if (!is.null(call.args$init.val)) call.args$init.val else call.args$init.method
# Run mCCA on bootstrapped data
result <- if (call.args$objective.type == "cor") {
	mcca.cor(xstar, r = call.args$r, w = call.args$w, ortho = call.args$ortho.type,
		optim = call.args$optim, init = initial, sweep = call.args$sweep,
		maxit = call.args$maxit, tol = call.args$tol, control = call.args$control)
} else {
	mcca.cov(xstar, r = call.args$r, w = call.args$w, scope = call.args$scope, 
		ortho = call.args$ortho.type, optim = call.args$optim, init = initial,
		sweep = call.args$sweep, maxit = call.args$maxit, tol = call.args$tol, 
		control = call.args$control)
}
if (NROW(result$v) != m || NCOL(result$v) != call.args$r)
	stop("Bootstrap fit did not return all requested components.")

## Align the signs of canonical weights and scores with the original fit
if (!is.null(vref)) result <- align.signs(result, vref)

## Add canonical weights to output
if ("v" %in% target) out$v <- result$v 

## Calculate covariance and/or correlation of scores
score.target <- NULL
if ("score.cov" %in% target) score.target <- "cov"
if ("score.cor" %in% target) score.target <- c(score.target, "cor")
if (!is.null(score.target)) 
	out <- c(out, calculate.score.cov(result, score.target, unbiased.score.cov,
		matrix.out = FALSE))

## Calculate covariance and/or correlation of residuals
noise.target <- NULL
if ("noise.cov" %in% target) noise.target <- "cov"
if ("noise.cor" %in% target) noise.target <- c(noise.target, "cor")
if (!is.null(noise.target)) 
	out <- c(out, calculate.noise.cov(xstar, result, noise.target, 
		unbiased.noise.cov, matrix.out = FALSE))

out
} 





####################################
# Function to align the signs of a 
# fit with reference canonical weights
####################################

# The objective and constraints of mCCA are unchanged if, for a given 
# component, the signs of the canonical weights are flipped in all datasets  
# linked by nonzero objective weights (all datasets if the scaling constraints 
# are global). For each component and each such group of datasets, the sign is 
# chosen so that the inner product between the canonical weight tensors and 
# the reference ones, added up over the group, is nonnegative. If this sum is
# zero (e.g. datasets with zero canonical weights), signs are left unchanged.
# The canonical scores are modified accordingly. 

align.signs <- function(object, vref)
{
v <- object$v
m <- NROW(v)
r <- NCOL(v)
if (is.null(dim(v))) dim(v) <- c(m, r)
if (is.null(dim(vref))) dim(vref) <- c(m, r)

## Groups of datasets that change sign together
w <- object$call.args$w
group <- rep(1L, m)
if (identical(object$call.args$scope, "block") && is.matrix(w)) {
	group <- 1:m
	linked <- (w + t(w) != 0)
	repeat {
		group.old <- group
		for (i in 1:m) 
			group[i] <- min(group[linked[i,] | (1:m) == i])
		if (identical(group, group.old)) break
	}
}

## Align signs
cpfun <- function(x, y) sum(x * y)
flip <- FALSE
for (l in 1:r) {
	cp <- numeric(m)
	for (i in 1:m) 
		cp[i] <- prod(mapply(cpfun, v[[i,l]], vref[[i,l]]))
	for (g in unique(group)) {
		idx <- which(group == g)
		if (sum(cp[idx]) >= 0) next
		flip <- TRUE
		for (i in idx) {
			v[[i,l]][[1]] <- -v[[i,l]][[1]]
			object$block.score[,i,l] <- -object$block.score[,i,l]
		}
	}
}
if (flip) {
	dim(v) <- dim(object$v)
	object$v <- v
	object$global.score[] <- apply(object$block.score, c(1,3), mean)
}
object
}




########################################
# Function to convert a corrected 
# covariance matrix to a correlation 
# matrix when this is meaningful
########################################

# A corrected (bias-adjusted) covariance matrix may fail to be positive 
# semidefinite. In this case, the associated "correlations" can be larger
# than 1 in absolute value and the result is reported as unavailable (NA).  

cov2cor.psd <- function(x, tol = 1e-8)
{
x <- as.matrix(x)
eigval <- eigen((x + t(x)) / 2, symmetric = TRUE, only.values = TRUE)$values
if (any(diag(x) <= 0) || min(eigval) < -tol * max(abs(eigval))) {
	x[] <- NA_real_
	return(x)
}
cov2cor(x)
}
