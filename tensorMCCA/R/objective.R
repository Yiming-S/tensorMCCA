





###########################################
# Internal function to calculate objective
###########################################

# This function calculates the -weighted- sum of covariances.
# For speed, it does not check the dimensions of arguments. 
# To calculate the sum of correlations with this function, 
# the canonical vectors should be scaled beforehand to have 
# unit variance, e.g., with function 'scale.v'.

objective.internal <- function(x, v, w)
{
n <- tail(dim(x[[1]]), 1) 
score <- canon.scores(x, v)
r <- NCOL(v)
out <- numeric(r)
for (l in 1:r) 
	out[l] <- sum(w * crossprod(score[, , l])) / n
sum(out)
}




############################################
# Function to calculate sum of correlations
############################################


objective.cor <- function(x, v, w = NULL)
{
## Numeric vectors are datasets with a single feature
for (i in seq_along(x)) {
	if (is.vector(x[[i]]) && !is.list(x[[i]])) 
		dim(x[[i]]) <- c(1L, length(x[[i]]))
}
test <- check.arguments(x, v, w)
m <- length(x)
r <- NCOL(v)
if (is.null(w)) {
	w <- 1 - diag(m)
} else if (length(w) == 1) { 
	w <- matrix(w, m, m)
}

## Ignore datasets that do not contribute to the objective: 
## their scores may be constant and their correlations undefined
keep <- which(rowSums(w != 0) + colSums(w != 0) > 0)
score <- canon.scores(x, v)
out <- numeric(r)
for (l in 1:r) 
	out[l] <- sum(w[keep, keep] * cor(as.matrix(score[, keep, l])))
sum(out)
}




############################################
# Function to calculate sum of covariances
############################################


objective.cov <- function(x, v, w = NULL)
{
## Numeric vectors are datasets with a single feature
for (i in seq_along(x)) {
	if (is.vector(x[[i]]) && !is.list(x[[i]])) 
		dim(x[[i]]) <- c(1L, length(x[[i]]))
}
test <- check.arguments(x, v, w)
m <- length(x)
n <- tail(dim(x[[1]]), 1)
r <- NCOL(v)
if (is.null(w)) {
	w <- 1 - diag(m)
} else if (length(w) == 1) { 
	w <- matrix(w, m, m)
} else { 
	w <- (w + t(w)) / 2 
}
score <- canon.scores(x, v)
out <- numeric(r)
for (l in 1:r) 
	out[l] <- sum(w * cov(score[,,l])) * (n - 1) / n
sum(out)
}




###########################################
# Function to calculate objective gradient
###########################################


objective.gradient <- function(x, v, w)
{
## Numeric vectors are datasets with a single feature
for (i in seq_along(x)) {
	if (is.vector(x[[i]]) && !is.list(x[[i]])) 
		dim(x[[i]]) <- c(1L, length(x[[i]]))
}

## Several canonical components: one gradient per component, 
## arranged like the canonical weights
if (is.matrix(v) && ncol(v) > 1L) {
	grad <- v
	for (l in 1:ncol(v))
		grad[,l] <- objective.gradient(x, v[,l], w)
	return(grad)
}

dimx <- lapply(x, dim)
d <- sapply(dimx, length) - 1L
m <- length(x)
n <- tail(dimx[[1]], 1)
w <- if (length(w) == 1) matrix(w, m, m) else (w + t(w)) / 2

grad <- vector("list", m)
tvprod <- vector("list", m)
score <- matrix(0, n, m)
for (i in 1:m) {
	if (d[i] == 1L) {
		score[, i] <- crossprod(x[[i]], v[[i]][[1]])
		next
	}
	for (k in 1:d[i]) 
		tvprod[[i]][[k]] <- tnsr.vec.prod(x[[i]], 
			v[[i]][-k], (1:d[i])[-k])	
	score[, i] <- crossprod(tvprod[[i]][[k]], 
		v[[i]][[k]])
}
## Centering the scores is equivalent to centering the data
score <- sweep(score, 2, colMeans(score))

for (i in 1:m) {
	yy <- score %*% ((2/n) * w[, i])
	grad[[i]] <- if (d[i] == 1L) {
		list(x[[i]] %*% yy)
	} else {
		lapply(tvprod[[i]], "%*%", y = yy)
	}
	grad[[i]] <- lapply(grad[[i]], as.vector)
}
grad
# list(gradient = grad, score = score)
}



