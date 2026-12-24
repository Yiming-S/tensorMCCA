library(tensorMCCA)

## Regression tests for 'mcca.cov' with global constraints, for the 
## arguments checks, and for the constraints saved by the fitting functions.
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
equal <- function(a, b, tolerance = 1e-8)
    stopifnot(isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tolerance)))
expect.error <- function(code) 
    stopifnot(inherits(tryCatch(code, error = identity), "error"))
z <- c(-1, 1, -1, 1)

check("global fit recovers from small or zero starting values", {
    x <- list(rbind(z), rbind(z))
    for (b in c(1e-10, 0.1)) {
        fit <- mcca.cov(x, scope = "global", init = list(list(1), list(b)))
        equal(fit$objective, 2)
        equal(fit$objective, objective.cov(x, fit$v))
        equal(abs(unlist(fit$v)), c(1, 1))
    }
    ## Tensor blocks
    set.seed(5)
    x <- list(array(rnorm(120), c(2, 3, 20)), array(rnorm(120), c(3, 2, 20)), 
        matrix(rnorm(80), 4))
    start <- list(list(c(1, 1), c(1, 0, 1)), list(c(1, 2, 1), c(1, -1)), list(1:4))
    reference <- mcca.cov(x, scope = "global", init = start)
    for (s in c(1e-10, 1e-20, 0)) {
        tiny <- start
        tiny[[1]][[2]] <- s * tiny[[1]][[2]]
        fit <- mcca.cov(x, scope = "global", init = tiny)
        equal(fit$objective, reference$objective, 1e-6)
        equal(mean(tnsr.rk1.nrm(fit$v)^2), 1)
    }
})

check("global fit handles datasets without objective weights", {
    set.seed(7)
    x <- replicate(3, array(rnorm(160), c(2, 4, 20)), simplify = FALSE)
    ## The third dataset is not linked to the other ones
    w <- matrix(0, 3, 3)
    w[1, 2] <- w[2, 1] <- 1
    fit <- mcca.cov(x, w = w, scope = "global", init = "svd")
    pair <- mcca.cov(x[1:2], scope = "global", init = "svd")
    stopifnot(is.finite(fit$objective), all(unlist(fit$v[3, ]) == 0))
    equal(fit$objective, objective.cov(x, fit$v, w))
    equal(fit$objective, 1.5 * pair$objective, 1e-5)
    ## Two pairs of datasets that are not linked to each other
    x <- c(x, list(array(rnorm(160), c(2, 4, 20))))
    w <- matrix(0, 4, 4)
    w[1, 2] <- w[2, 1] <- w[3, 4] <- w[4, 3] <- 1
    fit <- mcca.cov(x, w = w, r = 2, scope = "global", ortho = "weight", init = "svd")
    stopifnot(all(is.finite(fit$objective)), all(fit$objective > 0))
    equal(fit$objective[1], objective.cov(x, fit$v[, 1], w))
})

check("global fit is optimal for vector data and any objective weights", {
    ## For vector data the maximum is m times the largest eigenvalue 
    ## of the weighted covariance matrix of the stacked datasets
    weights <- list(1 - diag(3), tcrossprod(c(0, 1, 2)), tcrossprod(c(.5, .3, .2)), 
        matrix(c(0, 1, 0, 1, 0, 0, 0, 0, 0), 3), matrix(c(1, 2, 0, 2, 0, 1, 0, 1, 3), 3))
    set.seed(11)
    x <- lapply(1:3, function(i) { a <- matrix(rnorm(80), 4); a - rowMeans(a) })
    covariance <- tcrossprod(do.call(rbind, x)) / 20
    for (w in weights) {
        for (s in c(1, 1e-6, 1e-10, 1e3)) {
            expected <- 3 * max(eigen(covariance * kronecker(w, matrix(1, 4, 4)), 
                symmetric = TRUE)$values)
            fit <- mcca.cov(x, w = s * w, scope = "global", init = "random")
            equal(fit$objective / s, expected, 1e-6)
        }
    }
    ## Separable weights 
    x <- list(rbind(3 * z), rbind(2 * z), rbind(z))
    for (s in c(1, 1e-10)) {
        fit <- mcca.cov(x, w = s * tcrossprod(c(.5, .3, .2)), scope = "global")
        equal(fit$objective / s, 7.95)
    }
    x <- list(rbind(2 * z), rbind(z))
    for (s in c(1, 1e-6, 1e-10)) {
        fit <- mcca.cov(x, w = s * (1 - diag(2)), scope = "global")
        equal(fit$objective / s, 4)
        equal(abs(unlist(fit$v)), c(1, 1))
    }
})

check("arguments specified by position are checked", {
    set.seed(1)
    x <- list(array(rnorm(60), c(2, 3, 10)), array(rnorm(60), c(2, 3, 10)))
    v <- list(list(c(1, 0), c(1, 0, 0)), list(c(0, 1), c(0, 1, 0)))
    stopifnot(is.null(check.arguments(x, v, 1 - diag(2))), 
        is.finite(objective.cov(x, v)), is.finite(objective.cor(x, v)))
    expect.error(check.arguments(x, 5))
    expect.error(objective.cov(x, v, matrix(-1, 2, 2)))
    expect.error(objective.cov(x, v, matrix(1, 3, 3)))
    bad <- v
    bad[[1]][[1]][1] <- NA
    expect.error(objective.cov(x, bad))
    bad <- v
    bad[[2]][[2]] <- c(1, 0)
    message <- tryCatch(objective.cov(x, bad), error = conditionMessage)
    stopifnot(grepl("v[[2,1]]", message, fixed = TRUE))
    ## Starting values for tensor datasets of the same order
    fit <- mcca.cov(x, init = v)
    stopifnot(is.finite(fit$objective))
})

check("saved constraints follow the returned order of the components", {
    set.seed(8)
    pairs <- list(c(1, 2), c(1, 3), c(2, 3))
    reordered <- 0
    for (rep in 1:12) {
        x <- replicate(2, array(rnorm(135), c(3, 3, 15)), simplify = FALSE)
        for (fun in list(mcca.cov, mcca.cor)) {
            fit <- fun(x, r = 3, ortho = "weight", init = "random")
            modes <- fit$call.args$ortho.cnstr
            reordered <- reordered + !identical(fit$call.args$comp.order, 1:3)
            stopifnot(identical(dim(modes), c(2L, 3L, 3L)), 
                all(diff(fit$objective) <= 0))
            for (i in 1:2) for (q in pairs) {
                k <- modes[[i, q[1], q[2]]]
                a <- fit$v[[i, q[1]]][[k]]
                b <- fit$v[[i, q[2]]][[k]]
                stopifnot(abs(sum(a * b)) <= 1e-6 * sqrt(sum(a^2) * sum(b^2)))
            }
        }
    }
    stopifnot(reordered > 0)
})

cat(length(checks) - length(failures), "of", length(checks), 
    "fitting groups passed\n")
if (length(failures)) stop(paste(failures, collapse = "\n"), call. = FALSE)
