permutation.test <- function(x, object, nperm = 100, parallel = TRUE)
{
if (!is.numeric(nperm) || length(nperm) != 1L || !is.finite(nperm) || 
	nperm < 1 || nperm != floor(nperm))
	stop("'nperm' must be a positive integer.")

## The permutations use fixed seeds (one per permutation), which makes the 
## results the same for all parallel backends. Leave the state of the random 
## number generator of the caller as it is.  
if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
	rng.state <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
	on.exit(assign(".Random.seed", rng.state, envir = globalenv()))
} else {
	on.exit(if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
		rm(".Random.seed", envir = globalenv()))
}

## Numeric vectors are datasets with a single feature
for (i in seq_along(x)) {
	if (is.vector(x[[i]]) && !is.list(x[[i]])) 
		dim(x[[i]]) <- c(1L, length(x[[i]]))
}

## Prepare MCCA
test <- check.arguments(x)
dimx <- lapply(x, dimfun)
d <- sapply(dimx, length) - 1L
m <- length(x)
n <- tail(dimx[[1]], 1)
p <- mapply(head, x = dimx, d, SIMPLIFY = FALSE)
p[d == 0] <- 1

fields <- c("init.val", "objective.type", "ortho.type", 
	"ortho.cnstr", "r", "scope")
for (name in fields) 
	assign(name, object$call.args[[name]])
ortho <- ortho.type
if (ortho == "weight" && scope == "block") 
	ortho.mode <- ortho.cnstr
v0 <- init.val
if (!is.null(v0)) {
	if (is.vector(v0)) dim(v0) <- c(m,1)
	## Match the starting values with the returned order of the components
	comp.order <- object$call.args$comp.order
	if (is.null(comp.order)) comp.order <- 1:r
	v0 <- v0[, pmin(comp.order, ncol(v0)), drop = FALSE]
}
v <- object$v

## Center data
for(i in 1:m) {
    xbar <- if (d[i] == 0) { mean(x[[i]]) 
    	} else rowMeans(x[[i]], dims = d[i])
    if (any(abs(xbar) > 1e-16))
	    x[[i]] <- x[[i]] - as.vector(xbar)
}

## Rebuild orthogonality constraints on canonical scores. The constraints 
## saved in 'object' follow the order in which the components were calculated,
## which can differ from the order in which they were returned. 
if (r > 1 && ortho == "score") {
	ortho.cnstr <- vector("list", m * (r-1))
	dim(ortho.cnstr) <- c(m, r-1)
	for (l in 1:(r-1)) {
		for (i in 1:m) {
			score <- switch(scope, block = object$block.score[,i,l], 
				global = object$global.score[,l])
			ortho.cnstr[[i,l]] <- tnsr.vec.prod(x[[i]], score, d[i] + 1L)
		}
	}
	object$call.args$ortho.cnstr <- ortho.cnstr
}

## Build deflated datasets 
# Note: deflation is not strictly needed if orthogonality constraints
# are on weights: it's already explicitly enforced during optimization.
# However, it helps finding better starting points. 
if (r > 1) {
	xdfl <- vector("list", m * (r-1))
	dim(xdfl) <- c(m, r-1)
	for (l in 2:r) {
		if (ortho == "weight" && scope == "block") {
			ortho.cnstr <- set.ortho.mat(v = v[,1:(l-1)], 
				modes = ortho.mode[, 1:(l-1), l])
			xdfl[,l-1] <- mapply(tnsr.mat.prod, x = x, 
				mat = ortho.cnstr$mat, modes = ortho.cnstr$modes, 
				SIMPLIFY = FALSE) 
		} else if (ortho == "weight" && scope == "global") {
			xdfl[,l-1] <- deflate.x(x, scope = "global",
				ortho = v[,1:(l-1), drop=FALSE])
		} else if (ortho == "score" && scope == "block") {
			xdfl[,l-1] <- deflate.x(x, 
				ortho = ortho.cnstr[,1:(l-1), drop=FALSE])	
		} else if (ortho == "score" && scope == "global") {
			xdfl[,l-1] <- deflate.x(x, scope = "global",
				ortho = ortho.cnstr[,1:(l-1), drop=FALSE])			
		}
	}
}

## Enforce scaling and orthogonality constraints on 
## initial canonical weights if provided
if (!is.null(v0)) {
	scale.type <- switch(objective.type, cov = "norm", cor = "var")
	v0[,1] <- scale.v(v0[,1], scale.type, scope, x, FALSE)
	idx <- (1:ncol(v0))[-1]
	for (l in idx) {
		if (ortho == "weight" && scope == "block") {
			cnstr <- set.ortho.mat(v = v[,1:(l-1)], 
				modes = ortho.mode[, 1:(l-1), l])
			v0[,l] <- tnsr.rk1.mat.prod(v = v0[,l],
				mat = cnstr$mat, modes = cnstr$modes)
		} else if (scope == "block") {	
			for (i in 1:m) 
				v0[[i,l]] <- project.start(v0[[i,l]], 
					ortho.cnstr[i,1:(l-1),drop=FALSE])
		} # global constraints are enforced jointly by the optimization
		## Starting values removed by the orthogonality constraints 
		## are replaced by other ones that satisfy these constraints
		if (scope == "block") {
			for (i in 1:m) {
				if (any(unlist(v0[[i,l]]) != 0)) next
				pil <- sapply(v0[[i,l]], length)
				v0[[i,l]] <- if (ortho == "weight") {
					lapply(pil, function(len) rep(1, len)) 
				} else feasible.start(pil, ortho.cnstr[i,1:(l-1),drop=FALSE])
			}
		}
		v0[,l] <- scale.v(v0[,l], scale.type, scope, xdfl[,l-1], FALSE)
	}
	object$call.args$init.val <- v0
}


## MAIN LOOP
if (parallel && require(foreach) && getDoParRegistered()) {
	rhoperm <- foreach(j = 1:nperm, .combine = rbind) %dopar% {
		set.seed(j)
		rhopermj <- numeric(r) # canonical correlations
		for (l in 1:r) {
			xx <- if (l == 1) x else xdfl[,l-1]
			for (i in 1:m) {
				p <- head(dimfun(xx[[i]]), d[i])
				dim(xx[[i]]) <- c(prod(p), n)
				xx[[i]] <- xx[[i]][, sample(n)]
				dim(xx[[i]]) <- c(p, n)
			}
			rhopermj[l] <- mcca.perm(xx, object, l)
		}
		rhopermj
	}
	rhoperm <- matrix(rhoperm, nperm, r)
} else {
	rhoperm <- matrix(, nperm, r)
	for(j in 1:nperm) {
		set.seed(j)
		for (l in 1:r) {
			xx <- if (l == 1) x else xdfl[,l-1]
			for (i in 1:m) {
				p <- head(dimfun(xx[[i]]), d[i])
				dim(xx[[i]]) <- c(prod(p), n)
				xx[[i]] <- xx[[i]][, sample(n)]
				dim(xx[[i]]) <- c(p, n)
			}	
			rhoperm[j, l] <- mcca.perm(xx, object, l)
		}
	}
}

## p-values: the original data count as one of the (1 + nperm) arrangements 
## and ties (up to rounding errors) count as exceedances
threshold <- abs(object$objective) * (1 - 1e-10)
pval.uncorrected <- (1 + rowSums(t(abs(rhoperm)) >= threshold)) / (1 + nperm)
pval.corrected <- Reduce(max, pval.uncorrected, accumulate = TRUE)

list(pval.corrected = pval.corrected, 
	pval.uncorrected = pval.uncorrected,
	objective = object$objective, 
	objective.perm = rhoperm)
}






## Internal functions for the starting values of one dataset under 
## orthogonality constraints, given as a list matrix with one row ('ortho')

# Rank-1 tensor close to the rank-1 tensor 'v' (list of vectors) and 
# orthogonal to the tensors in 'ortho'. Zero vectors if there is none.  
project.start <- function(v, ortho)
{
p <- sapply(v, length)
out <- tryCatch(unlist(tnsr.rk1.ortho(list(v), ortho, 100L, 1e-6), FALSE), 
	error = function(e) NULL)
out <- lapply(out, as.numeric)
if (length(out) != length(p) || !all(is.finite(unlist(out))))
	out <- lapply(p, numeric)
out
}

# Nonzero rank-1 tensor of dimensions 'p' orthogonal to the tensors in
# 'ortho'. Zero vectors if no such tensor is found.
feasible.start <- function(p, ortho)
{
candidates <- list(lapply(p, function(len) rep(1, len)))
for (j in seq_len(prod(p))) {
	idx <- arrayInd(j, p)
	candidates[[j+1L]] <- lapply(seq_along(p), 
		function(k) replace(numeric(p[k]), idx[k], 1))
}
for (v in candidates) {
	v <- project.start(v, ortho)
	if (any(unlist(v) != 0)) return(v)
}
lapply(p, numeric)
}




mcca.perm <- function(x, object, l)
{
## Define variables with shorter names for easier handling
for (name in names(object$call.args))
	assign(name, object$call.args[[name]])
v <- object$v
scale.type <- switch(objective.type, cov = "norm", cor = "var")
ortho.cnstr <- if (l == 1) {
	NULL
} else if (ortho.type == "weight" && scope == "block") {
	NULL
} else if (ortho.type == "weight" && scope == "global") {
	v[, 1:(l-1), drop = FALSE]
} else {
	ortho.cnstr[, 1:(l-1), drop = FALSE]
}

## Initialize canonical weights
if (!is.null(init.val) && ncol(init.val) >= l) {
	v0 <- init.val[,l] 
	# Already satisfies scaling & orthogonality constraints
} else {
	mcca.init <- switch(init.method, 
		cca = mcca.init.cca, 
		svd = mcca.init.svd, 
		random = mcca.init.random)
	init.args$x <- x
	if (init.method %in% c("cca", "svd")) 
		init.args$w <- w
	v0 <- do.call(mcca.init, init.args)
	## Global constraints are enforced jointly by the optimization
	if (scope == "block")
		v0 <- tnsr.rk1.ortho(v0, ortho.cnstr, maxit = 100L, tol = 1e-6)
	## Scale initial solution
	v0 <- scale.v(v0, scale.type, scope, x, FALSE)
}


## Run TMCCA
out <- if (objective.type == "cov" && optim == "bca" && 
	scope == "block") {
	mcca.cov.bca.block(x = x, v = v0, w = w, ortho = ortho.cnstr, 
		sweep = sweep, maxit = maxit, tol = tol, verbose = FALSE)
} else if (objective.type == "cov" && optim == "bca" && 
	scope == "global") { 
	mcca.cov.bca.global(x = x, v = v0, w = w, ortho = ortho.cnstr, 
		sweep = sweep, maxit = maxit, tol = tol, verbose = FALSE)
} else if (objective.type == "cor" && optim == "bca") {
	mcca.cor.bca(x = x, v = v0, w = w, ortho = ortho.cnstr,
		sweep = sweep, maxit = maxit, tol = tol, verbose = FALSE)	
} else if (optim == "grad.scale") {
	mcca.gradient.scale(x = x, v = v0, w = w, scope = scope, 
		type = scale.type, maxit = maxit, tol = tol, verbose = FALSE)
} else if (optim == "grad.rotate") {  
	mcca.gradient.rotate(x = x, v = v0, w = w, 
		maxit = maxit, tol = tol, verbose = FALSE)
}	

out$objective

}


