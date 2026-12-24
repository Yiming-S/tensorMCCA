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
        k <- sum(eig$values > 1e-10 * max(eig$values))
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

failure <- function(code) inherits(tryCatch(code, error = identity), "error")

check("covariance arguments are checked", {
    p <- as.list(rep(3L, 3))
    ## Positive semidefinite matrices of rank 1 at all scales
    for (s in c(1, 1e2, 1e4, 1e8, 1e-6)) {
        ones <- matrix(s, 3, 3)
        a <- simulate.factor.model.cov(12, p, 1, score.cov = list(ones), noise.cov = 0)
        b <- simulate.factor.model.cov(12, p, 1, score.cov = 0, 
            noise.cov = rep(list(ones), 3))
        stopifnot(all(is.finite(unlist(a$x))), all(is.finite(unlist(b$x))))
    }
    ## Negative eigenvalues and non-symmetric matrices
    negative <- diag(c(1, 1, -1e-6))
    skew <- diag(3)
    skew[1, 2] <- 9
    for (bad in list(negative, 1e6 * negative, skew, t(skew))) {
        stopifnot(failure(simulate.factor.model.cov(12, p, 1, score.cov = list(bad), 
                noise.cov = 0)), 
            failure(simulate.factor.model.cov(12, p, 1, noise.cov = rep(list(bad), 3))))
    }
    ## Arrays of score covariances must have dimensions (m,m,r)
    for (r in 1:2) {
        stopifnot(failure(simulate.factor.model.cov(12, p, r, 
                score.cov = array(2, c(1L, 1L, r)), noise.cov = 0)), 
            failure(simulate.factor.model.cov(12, p, r, 
                score.cov = array(diag(2), c(2L, 2L, r)), noise.cov = 0)))
        sim <- simulate.factor.model.cov(12, p, r, 
            score.cov = array(diag(3), c(3L, 3L, r)), noise.cov = 0)
        stopifnot(max(abs(sim$score[, 1, 1] - sim$score[, 2, 1])) > 0)
    }
    ## Model without factors: all empty specifications are equivalent
    p <- list(2L, c(2L, 2L))
    draw <- function(score.cov, center) {
        set.seed(5)
        simulate.factor.model.cov(12, p, 0, score.cov = score.cov, noise.cov = 1, 
            center = center)
    }
    for (center in c(FALSE, TRUE)) {
        base <- draw(NULL, center)
        stopifnot(identical(base, draw(list(), center)), 
            identical(base, draw(numeric(0), center)), 
            identical(base, draw(array(numeric(0), c(2L, 2L, 0L)), center)))
    }
})

check("canonical weights are simulated for all orthogonality options", {
    for (p in list(list(c(2, 3), c(2, 3)), list(4, 5), list(c(2, 3, 2)))) {
        for (ortho in list("none", "maxdim", "alldim", "cyclical", "random", 1L)) {
            v <- simulate.v(p, 1, ortho = ortho)
            stopifnot(identical(dim(v), c(length(p), 1L)))
            for (i in seq_along(p)) {
                stopifnot(all(sapply(v[[i, 1]], length) == p[[i]]))
                equal(prod(sapply(v[[i, 1]], function(a) sum(a^2))), 1)
            }
        }
    }
    ## Modes specified by their number must exist
    p <- list(c(4L, 3L))
    for (mode in list(0, 3L, 99L, 1.5, -1)) 
        stopifnot(failure(simulate.v(p, 2, ortho = mode)))
    for (mode in 1:2) {
        v <- simulate.v(p, 2, ortho = mode)
        stopifnot(abs(sum(v[[1, 1]][[mode]] * v[[1, 2]][[mode]])) < 1e-12)
    }
})

check("correlation model accepts all forms of data covariance", {
    p <- list(2L, c(2L, 3L))
    draw <- function(...) {
        set.seed(3)
        simulate.factor.model.cor(8, p, 1, 0.5, ...)
    }
    base <- draw()
    stopifnot(identical(dim(base$x[[2]]), c(2L, 3L, 8L)), 
        identical(base, draw(x.cov = 1)))
    equal(unlist(draw(x.cov = list(diag(2), diag(6)))$x), unlist(base$x))
    equal(unlist(draw(x.cov = list(4 * diag(2), diag(6)))$x[[1]]), 2 * unlist(base$x[[1]]))
    stopifnot(failure(draw(x.cov = list(diag(2), diag(3)))), 
        failure(draw(x.cov = list(matrix(c(1, 2, 0, 1), 2), diag(6)))), 
        failure(draw(x.cov = list(diag(c(1, -1)), diag(6)))))
    set.seed(1)
    covariance <- matrix(c(4, 1, 1, 2), 2)
    y <- simulate.factor.model.cor(2e4, list(2L, 2L), 0, 0, 
        x.cov = list(covariance, diag(2)))$x[[1]]
    stopifnot(max(abs(cov(t(y)) - covariance)) < 0.1)
    ## Model without factors
    for (center in c(TRUE, FALSE)) {
        sim <- simulate.factor.model.cor(8, p, 0, 0.5, center = center)
        stopifnot(identical(dim(sim$x[[2]]), c(2L, 3L, 8L)), is.null(sim$score))
    }
})

cat(length(checks) - length(failures), "of", length(checks), 
    "simulation groups passed\n")
if (length(failures)) stop(paste(failures, collapse = "\n"), call. = FALSE)
