#######################################
# Main function to calculate Hessian 
# matrix of the Lagrange function
# and its projection on the orthogonal
# of the constraint gradients 
#######################################


hessian <- function(x, fit, grad = NULL)
{
## Numeric vectors are datasets with a single feature
for (i in seq_along(x)) {
	if (is.vector(x[[i]]) && !is.list(x[[i]])) 
		dim(x[[i]]) <- c(1L, length(x[[i]]))
}

## Constraint gradients and Lagrange multipliers 
if (is.null(grad)) grad <- kkt(x, fit)
lambda <- grad$multipliers
grad <- grad$grad.constraints
pp <- nrow(grad[[1]])

## Calculate Hessian matrices of Lagrange function
H <- hessian.internal(x, fit, lambda)		
		
## Project Hessian matrices on orthogonal of constraint gradients
r <- fit$call.args$r
projH <- vector("list", r)
for (l in 1:r) {
	## The constraint gradients are first scaled to unit norm, so that the 
	## number of independent constraints does not depend on the data units
	G <- grad[[l]]
	nrm <- sqrt(colSums(G^2))
	G <- sweep(G[, nrm > 0, drop = FALSE], 2, nrm[nrm > 0], "/")
	if (ncol(G) == 0) {
		U <- diag(pp)
	} else {
		svdl <- svd(G, nu = pp, nv = 0)
		rank <- sum(svdl$d > max(1e-14, svdl$d[1] * 1e-8))
		## Basis of the orthogonal space: no column if this space is null 
		keep <- if (rank < pp) (rank + 1L):pp else integer(0)
		U <- svdl$u[, keep, drop = FALSE]
	}
	projH[[l]] <- crossprod(U, H[,,l] %*% U)
}	

list(H = H, projH = projH)
}






#################################
# Internal function to calculate 
# Hessian of Lagrange function 
#################################


hessian.internal <- function(x, fit, lambda)
{
m <- length(x)
dimx <- lapply(x, dim)
p <- lapply(dimx, function(x) if (is.null(x)) 1 else x[-length(x)])
d <- sapply(p, length) 
n <- if (is.null(dimx[[1]])) length(x[[1]]) else tail(dimx[[1]], 1)
r <- fit$call.args$r

## Canonical weights + scores and objective weights
objective <- fit$call.args$objective.type
ortho <- fit$call.args$ortho.type
scope <- fit$call.args$scope
v <- fit$v
score <- fit$block.score / n
ortho.score.block <- (ortho == "score" && scope == "block")
ortho.score.global <- (ortho == "score" && scope == "global")
if (ortho.score.global) global.score <- fit$global.score / n
w <- fit$call.args$w

## Block indices for output matrices
cumsump <- cumsum(c(0, unlist(p)))
idxH <- vector("list", m)
count <- 0
for (i in 1:m) {
for (k in 1:d[i]) {
	count <- count + 1
	idxH[[i]][[k]] <- (cumsump[count]+1):cumsump[count+1]
}}
pp <- cumsump[count+1]

## Auxiliary function
cpfun <- function(x,y) sum(x*y)

## Components subject to orthogonality constraints with each component: 
## those calculated before it (same convention as in function 'kkt')
comp.order <- fit$call.args$comp.order
if (is.null(comp.order)) comp.order <- 1:r
prev <- lapply(1:r, function(l) which(comp.order < comp.order[l]))

## Build Hessian matrices
H <- array(0, c(pp, pp, r))
for (l in 1:r) {
	tvprod <- vector("list", m)
	
	## First pass
	for (i in 1:m) {
		modes <- 1:d[i]
		for (k in 1:d[i]) {
			tvprodk <- tnsr.vec.prod(x[[i]], v[[i,l]][-k], modes[-k])
			tvprodk <- matrix(tvprodk, ncol = n)
			tvprod[[i]][[k]] <- tvprodk - rowMeans(tvprodk) # center data
		}
	}
	
	## Second pass
	pl <- prev[[l]] # components with orthogonality constraints
	np <- length(pl)
	idxo <- seq_len(np) # associated Lagrange multipliers
	if (scope == "global") lam <- lambda[[l]]
	for (i in 1:m) {	
		vil <- v[[i,l]]
		if (objective == "cov") {
			## Inner products with components in pl (first columns) 
			## and with component l itself (last column) 
			cp <- mapply(cpfun, x = unlist(v[i,c(pl,l)], FALSE), y = vil)
			dim(cp) <- c(d[i], np + 1L) }
		if (scope == "block") {
			## Orthogonality constraints on canonical weights are linear in each 
			## dataset and mode so that only the scaling constraints matter 
			lam <- if (ortho == "score") { lambda[[l]][i,] 
				} else tail(as.vector(lambda[[l]]), m)[i]
		}
		lam.scale <- tail(lam, 1)
		# Right-multiplier vector for matrix terms x(i,t) x_(-(k,kk)) v(i,l)
		scorei <- score[,,l] %*% w[,i]
		if (objective == "cor")	
			scorei <- scorei - lam.scale * score[,i,l]
		if (ortho.score.block && np > 0)
			scorei <- scorei - matrix(score[,i,pl], n, np) %*% lam[idxo]
		if (ortho.score.global && np > 0)
			scorei <- scorei - matrix(global.score[,pl], n, np) %*% lam[idxo]
		scorei <- list(scorei)			
		for (j in 1:i) {
			# Multiplicative constant for matrix terms
			# x(i,t) x_(-k) v(i,l) (x(j,t) x_(-kk) v(j,l))^T
			test <- (objective == "cor" && i == j)
			cst <- (w[i,j] - ifelse(test, lam.scale, 0)) / n
			for (k in 1:d[i]) {
			for (kk in 1:d[j]) {
				idxrow <- idxH[[i]][[k]]
				idxcol <- idxH[[j]][[kk]]
				Acc <- 0
				if (cst != 0) { # obj + scale (cor)
					tcp <- tcrossprod(tvprod[[i]][[k]], tvprod[[j]][[kk]])
					Acc <- cst * tcp
				}
				if (i > j) {
					H[idxrow,idxcol,l] <- Acc
					next
				}
				if (k != kk) { # obj + scale (cor) + ortho (score)
					vs <- c(vil[-c(k,kk)], scorei)
					modes <- (1:(d[i]+1))[-c(k,kk)]
					tvprod2 <- tnsr.vec.prod(x[[i]], vs, modes)
					if (k > kk) tvprod2 <- t(tvprod2)
					Acc <- Acc + tvprod2	
				}
				if (k == kk && objective == "cov") { # scale (cov) 
						val <- prod(lam.scale, cp[-k,np+1L])
						Acc <- Acc - diag(val, p[[i]][k])
				} 
				if (k != kk && objective == "cov") { # scale (cov)
					val <- 2 * prod(lam.scale, cp[-c(k,kk),np+1L])
					Acc <- Acc - tcrossprod(val * vil[[k]], vil[[kk]])
				}
				if (k != kk && np > 0 && ortho == "weight" && 
					scope == "global") { # ortho (weight)
					for (ll in idxo) {
						val <- prod(lam[ll], cp[-c(k,kk),ll])
						Acc <- Acc - tcrossprod(
							val * v[[i,pl[ll]]][[k]], v[[i,pl[ll]]][[kk]])
					}
				}
				H[idxrow,idxcol,l] <- Acc
			}} # end k, kk loops			
			if (i > j) {
				idxrow <- unlist(idxH[[i]])
				idxcol <- unlist(idxH[[j]])
				H[idxcol,idxrow,l] <- t(H[idxrow,idxcol,l])	
			}	
		} # end j loop
	} # end i loop
} # end l loop

H
}



