###########################################
# Function to calculate gradients of 
# objective and constraint functions, 
# Lagrange multipliers, and KKT residuals 
##########################################

kkt <- function(x, fit)
{
## Numeric vectors are datasets with a single feature
for (i in seq_along(x)) {
	if (is.vector(x[[i]]) && !is.list(x[[i]])) 
		dim(x[[i]]) <- c(1L, length(x[[i]]))
}

## Check compatibility of arguments
test <- check.arguments(x, fit$v, fit$call.args$w)

## Extract relevant quantities
v <- fit$v
score <- fit$block.score
w <- fit$call.args$w
scope <- fit$call.args$scope
ortho <- fit$call.args$ortho.type
objective <- fit$call.args$objective.type

## Calculate data dimensions
m <- length(x)
dimx <- lapply(x, dimfun)
d <- sapply(dimx, length) - 1L 
p <- mapply(head, dimx, d, SIMPLIFY = FALSE)
p[d == 0] <- 1
n <- tail(dimx[[1]], 1L)
r <- NCOL(v)



## Auxiliary function for gradient calculation
gradfun <- function(x, y = NULL) {
if (is.null(y)) y <- x
d <- length(x)
if (d == 1) return(y[[1]])
cp <- numeric(d)
for (k in 1:d) cp[k] <- sum(x[[k]] * y[[k]])
out <- vector("list", d)
for (k in 1:d) out[[k]] <- prod(cp[-k]) * y[[k]]
unlist(out)	
}


## Auxiliary function for the gradients of blockwise orthogonality 
## constraints on canonical weights. For each previous component ll, 
## dataset i, and mode k on which orthogonality is enforced between 
## components ll and l, the constraint is < v(i,ll)[[k]], v(i,l)[[k]] > = 0. 
axisgradfun <- function(l) {
out <- NULL
for (ll in prev[[l]]) {
	for (i in 1:m) {
		for (k in fit$call.args$ortho.cnstr[[i,ll,l]]) {
			start <- cumsump[i] + sum(p[[i]][seq_len(k-1)])
			g <- numeric(pp)
			g[start + seq_len(p[[i]][k])] <- v[[i,ll]][[k]]
			out <- cbind(out, g, deparse.level = 0)
		}
	}
}
out
}


## Components subject to orthogonality constraints with each component: 
## those calculated before it. The components are returned by decreasing 
## objective value, which can differ from the order of calculation.  
comp.order <- fit$call.args$comp.order
if (is.null(comp.order)) comp.order <- 1:r
prev <- lapply(1:r, function(l) which(comp.order < comp.order[l]))


## Calculate gradients
sump <- sapply(p, sum)
cumsump <- cumsum(c(0, sump))
pp <- cumsump[m+1]
axis.cnstr <- (ortho == "weight" && scope == "block")
grad.obj <- matrix(0, pp, r)
grad.cnstr <- vector("list", r)
score <- score / n
if (ortho == "score" && scope == "global") 
	global.score <- fit$global.score / n
for (l in 1:r) {
	## Number of constraints (per dataset if scope is block). The last one 
	## is the scaling constraint. Mode-specific constraints are added later. 
	pl <- prev[[l]]
	np <- length(pl)
	nc <- if (axis.cnstr) 1L else np + 1L
	grad.cnstr[[l]] <- switch(scope, 
		block = matrix(0, pp, nc*m), 
		global = matrix(0, pp, nc))
	for (i in 1:m) {
		idxrow <- (cumsump[i]+1):cumsump[i+1]
		idxcol <- switch(scope, 
			block = seq(i, by = m, len = nc),
			global = 1:nc)
	
		## Gradient of objective function
		tvprod <- vector("list", d[i])
		scorei <- score[,,l] %*% w[,i] 
		for (k in 1:d[i]) {
			tvprod[[k]] <- tnsr.vec.prod(x = x[[i]], 
				v = v[[i,l]][-k], modes = (1:d[i])[-k])
			if (p[[i]][k] == 1) dim(tvprod[[k]]) <- c(1,n)
		}
		tvprod <- do.call(rbind, tvprod)
		dim(tvprod) <- c(sump[i], n)
		# tvprod <- tvprod - rowMeans(tvprod)
		grad.obj[idxrow,l] <- tvprod %*% scorei
		
		## Gradient of scaling constraint
		mat <- matrix(nrow = sump[i], ncol = nc)
		mat[,nc] <- if (objective == "cor") {
			tvprod %*% score[,i,l]	
		} else if (objective == "cov" && scope == "block") {
			unlist(v[[i,l]])
		} else {
			gradfun(v[[i,l]])
		}
			
		## Gradient of orthogonality constraints
		if (np > 0 && !axis.cnstr) {
			if (ortho == "weight") { # ortho == "weight" && scope == "global"
				for (ll in 1:np)
					mat[,ll] <- gradfun(v[[i,l]], v[[i,pl[ll]]])			
			} else if (ortho == "score" && scope == "block") {
				mat[,1:np] <- tvprod %*% score[,i,pl]
			} else { # ortho == "score" && scope == "global"
				mat[,1:np] <- tvprod %*% global.score[,pl] 
			}		
		}
		
		grad.cnstr[[l]][idxrow,idxcol] <- mat
	}
	if (np > 0 && axis.cnstr) 
		grad.cnstr[[l]] <- cbind(axisgradfun(l), grad.cnstr[[l]])
}

## Regress objective gradient against constraints gradients
coefs <- vector("list", r)
residuals <- matrix(0, pp, r)
for (l in 1:r) {
	qrl <- qr(grad.cnstr[[l]])
	coefs[[l]] <- qr.coef(qrl, grad.obj[,l])
	coefs[[l]][is.na(coefs[[l]])] <- 0 # redundant constraints
	if (scope == "block" && !axis.cnstr) 
		dim(coefs[[l]]) <- c(m, length(prev[[l]]) + 1L)
	residuals[,l] <- qr.resid(qrl, grad.obj[,l])
}


list(grad.objective = grad.obj, grad.constraints = grad.cnstr, 
	multipliers = coefs, residuals = residuals)	
}


