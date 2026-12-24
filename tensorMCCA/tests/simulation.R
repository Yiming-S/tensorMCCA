library(tensorMCCA)

## Regression tests for 'simulate.factor.model.cov' and 
## 'simulate.factor.model.cor'
checks <- character()
failures <- character()
check <- function(name, code) {
    problem <- tryCatch({ force(code); NULL }, error = function(e) conditionMessage(e))
    checks <<- c(checks, name)
    if (is.null(problem)) {
        cat("PASS", name, "\n")
    } else {
        failures <<- c(failures, paste(name, problem, sep = ": "))
        cat("FAIL", name, ":", problem, "\n")
    }
}
equal <- function(a, b, tolerance = 1e-10)
    stopifnot(isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tolerance)))

check("noise specified by a covariance matrix", {
    n <- 50
    ## Covariance matrices of rank 1 and datasets with a single feature
    sim <- simulate.factor.model.cov(n, list(2, 1), 0, 
        noise.cov = list(diag(c(1, 0)), matrix(2)), center = FALSE)
    stopifnot(identical(dim(sim$x[[1]]), c(2L, 50L)), 
        identical(dim(sim$x[[2]]), c(1L, 50L)), all(sim$x[[1]][2, ] == 0), 
        var(sim$x[[1]][1, ]) > 0, var(sim$x[[2]][1, ]) > 0)
    ## Tensor data: features in rows and cases in columns after flattening 
    sigma <- crossprod(matrix(c(2, 0, 1, -1, 0, 1, 1, 3, 1, 0, 2, 0, -1, 1, 0, 1), 4))
    for (covariance in list(sigma, tcrossprod(c(1, 2, 0, -1)))) {
        set.seed(77)
        x <- simulate.factor.model.cov(n, list(c(2, 2)), 0, 
            noise.cov = list(covariance), center = FALSE)$x[[1]]
        set.seed(77)
        eig <- eigen(covariance, symmetric = TRUE)
        k <- sum(eig$values > 0)
        expected <- eig$vectors[, 1:k, drop = FALSE] %*% 
            (sqrt(eig$values[1:k]) * matrix(rnorm(n * k), k, n))
        stopifnot(identical(dim(x), c(2L, 2L, 50L)))
        equal(matrix(x, 4), expected)
    }
    ## The simulated noise has the required covariance 
    set.seed(1)
    x <- simulate.factor.model.cov(1e5, list(c(2, 2)), 0, noise.cov = list(sigma))$x[[1]]
    stopifnot(max(abs(cov(t(matrix(x, 4))) - sigma)) < 0.02 * max(abs(sigma)))
})

check("scores are the coefficients of the canonical weight tensors", {
    expand <- function(v) vapply(v, function(vl) 
        as.numeric(Reduce(function(a, b) outer(a, b), vl)), 
        numeric(prod(sapply(v[[1]], length))))
    for (ortho in c("none", "alldim")) {
        set.seed(17)
        sim <- simulate.factor.model.cor(8, list(2, 2), 2, c(0.9, 0.4), 
            x.cov = 1, ortho.v = ortho, center = FALSE)
        for (i in 1:2) 
            equal(sim$x[[i]], expand(sim$v[i, ]) %*% t(sim$score[, i, ]))
        set.seed(17)
        sim <- simulate.factor.model.cov(8, list(c(2, 3), 4), 2, score.cov = c(2, 1), 
            noise.cov = 0, ortho.v = ortho, center = FALSE)
        for (i in 1:2) 
            equal(matrix(sim$x[[i]], ncol = 8), 
                expand(sim$v[i, ]) %*% t(sim$score[, i, ]))
    }
})

cat(length(checks) - length(failures), "of", length(checks), 
    "simulation groups passed\n")
if (length(failures)) stop(paste(failures, collapse = "\n"), call. = FALSE)
