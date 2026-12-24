library(tensorMCCA)

## Regression tests for 'objective.cor', 'objective.gradient', 'kkt', 
## 'hessian', and 'hosvd'. Deterministic data only.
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
z <- c(-1, 1, -1, 1)
u <- c(-1, -1, 1, 1)
## Centered finite differences of a function of the canonical weights 
finite.diff <- function(f, v, h = 1e-5) {
    flat <- unlist(v)
    vapply(seq_along(flat), function(k) {
        step <- replace(numeric(length(flat)), k, h)
        (f(relist(flat + step, v)) - f(relist(flat - step, v))) / (2 * h)
    }, numeric(1))
}

check("objective gradient ignores the feature means", {
    w <- 1 - diag(2)
    v <- list(list(1), list(1))
    x <- list(rbind(z), rbind(2 * z))
    shifted <- list(rbind(z + 10), rbind(2 * z + 20))
    equal(unlist(objective.gradient(x, v, w)), c(4, 4))
    equal(unlist(objective.gradient(shifted, v, w)), c(4, 4))
    ## Tensor block with nonzero feature means
    set.seed(1)
    x <- list(array(rnorm(60) + 5, c(2, 3, 10)), matrix(rnorm(40) - 3, 4))
    v <- list(list(rnorm(2), rnorm(3)), list(rnorm(4)))
    equal(unlist(objective.gradient(x, v, w)), 
        finite.diff(function(v) objective.cov(x, v, w), v), 1e-6)
})

check("objective gradient matches the objective for asymmetric weights", {
    x <- list(rbind(z), rbind(z))
    v <- list(list(1), list(1))
    w <- rbind(c(0, 2), c(0, 0))
    equal(unlist(objective.gradient(x, v, w)), c(2, 2))
    equal(unlist(objective.gradient(x, v, t(w))), c(2, 2))
    ## Asymmetric weights with nonzero diagonal
    set.seed(2)
    x <- list(array(rnorm(60), c(2, 3, 10)), matrix(rnorm(40), 4), matrix(rnorm(30), 3))
    v <- list(list(rnorm(2), rnorm(3)), list(rnorm(4)), list(rnorm(3)))
    w <- matrix(c(1, 0, 2, 3, .5, 0, 1, 4, 2), 3)
    equal(unlist(objective.gradient(x, v, w)), 
        finite.diff(function(v) objective.cov(x, v, w), v), 1e-6)
})

check("sum of correlations ignores datasets with zero weights", {
    x <- list(rbind(z), rbind(2 * z), matrix(0, 1, 4))
    v <- rep(list(list(1)), 3)
    w <- matrix(0, 3, 3)
    w[1, 2] <- w[2, 1] <- 1
    value <- withCallingHandlers(objective.cor(x, v, w), 
        warning = function(w) stop("unexpected warning: ", conditionMessage(w)))
    equal(value, 2)
    equal(objective.cor(x[1:2], v[1:2], w[1:2, 1:2]), 2)
    equal(objective.cor(x[1:2], v[1:2], 1), 4)
    ## An undefined correlation with nonzero weight is reported
    warned <- FALSE
    value <- withCallingHandlers(objective.cor(x, v, 1 - diag(3)), 
        warning = function(w) { warned <<- TRUE; invokeRestart("muffleWarning") })
    stopifnot(is.na(value), warned)
})

check("Hessian uses centered data", {
    x <- list(rbind(2 * z, u), rbind(2 * z, u / 2))
    shifted <- lapply(x, function(block) block + c(0, 10))
    for (blocks in list(x, shifted)) {
        fit <- mcca.cov(blocks)
        equal(fit$objective, 8)
        H <- hessian(blocks, fit)$projH[[1]]
        equal(sort(eigen(H, symmetric = TRUE)$values), c(-4.5, -3.5))
        ## Curvature along the feasible path through the solution
        curve <- function(t) {
            a <- c(cos(t / sqrt(2)), sin(t / sqrt(2)))
            objective.cov(blocks, list(list(a), list(a))) / 2
        }
        h <- 1e-4
        equal((curve(h) - 2 * curve(0) + curve(-h)) / h^2, -3.5, 1e-5)
    }
})

check("Hessian includes the mixed terms of the scaling constraints", {
    D <- array(0, c(2, 2, 4))
    D[1, 1, ] <- z
    for (s in c(0.5, 1, 2)) {
        x <- list(s * D, s * D)
        fit <- mcca.cov(x)
        g <- kkt(x, fit)
        H <- hessian(x, fit, g)$H[, , 1]
        v <- as.vector(fit$v)
        ## Rescaling the two vectors of a canonical tensor in opposite ways 
        ## does not change the tensor to first order
        flat <- c(v[[1]][[1]], -v[[1]][[2]], rep(0, 4))
        stopifnot(abs(drop(crossprod(flat, H %*% flat))) < 1e-8)
        if (s != 1) next
        ## Direction that changes the first vector of the first dataset
        normal <- c(-v[[1]][[1]][2], v[[1]][[1]][1], rep(0, 6))
        equal(drop(crossprod(normal, H %*% normal)), -1)
        ## Finite differences of the Lagrange function
        lagrange <- function(direction, h) {
            w <- relist(unlist(v) + h * direction, v)
            dim(w) <- c(2, 1)
            objective.cov(x, w, fit$call.args$w) / 2 - sum(g$multipliers[[1]] * 
                (vapply(w, function(vi) prod(sapply(vi, function(a) sum(a^2))), 1) - 1) / 2)
        }
        for (direction in list(flat, normal)) {
            h <- 1e-3
            fd <- (lagrange(direction, h) - 2 * lagrange(direction, 0) + 
                lagrange(direction, -h)) / h^2
            stopifnot(abs(fd - drop(crossprod(direction, H %*% direction))) < 1e-5)
        }
    }
})

check("blockwise weight constraints apply to the selected modes", {
    D <- array(0, c(2, 2, 4))
    D[1, 1, ] <- 5 * z
    D[2, 2, ] <- u
    D[1, 2, ] <- 2 * z * u
    x <- list(D, D)
    ## Orthogonality in all modes: two constraints per dataset 
    fit <- mcca.cov(x, r = 2, ortho = "weight", 
        control = list(ortho = list(method = "alldim")))
    g <- kkt(x, fit)
    G <- g$grad.constraints[[2]]
    stopifnot(ncol(G) == 6, length(g$multipliers[[2]]) == 6)
    expected <- matrix(0, 8, 4)
    for (i in 1:2) for (k in 1:2)
        expected[4 * (i-1) + 2 * (k-1) + 1:2, 2 * (i-1) + k] <- fit$v[[i, 1]][[k]]
    equal(G[, 1:4], expected)
    stopifnot(all(colSums(G[, 1:4]^2) > 0.5), max(abs(g$residuals)) < 1e-8)
    projected <- hessian(x, fit, g)$projH[[2]]
    stopifnot(max(eigen(projected, symmetric = TRUE)$values) < 1e-8)
    ## Orthogonality in the first mode only
    fit <- mcca.cov(x, r = 2, ortho = "weight", 
        control = list(ortho = list(cnstr = 1L)))
    G <- kkt(x, fit)$grad.constraints[[2]]
    stopifnot(ncol(G) == 4, all(G[c(3, 4, 7, 8), 1:2] == 0), 
        all(colSums(G[, 1:2]^2) > 0.5))
})

check("diagnostics run for all types of constraints", {
    set.seed(2)
    x <- replicate(2, array(rnorm(180), c(3, 3, 20)), simplify = FALSE)
    fits <- list(mcca.cov(x, r = 2), mcca.cov(x, r = 2, ortho = "weight"),
        mcca.cov(x, r = 2, scope = "global"), 
        mcca.cov(x, r = 2, scope = "global", ortho = "weight"),
        mcca.cor(x, r = 2), mcca.cor(x, r = 2, ortho = "weight"))
    for (fit in fits) {
        g <- kkt(x, fit)
        H <- hessian(x, fit, g)
        stopifnot(all(is.finite(g$residuals)), all(is.finite(H$H)), 
            all(is.finite(unlist(H$projH))), max(abs(H$H[,,2] - t(H$H[,,2]))) < 1e-8)
    }
})

check("diagnostics follow the order in which components were calculated", {
    ## Components are returned by decreasing objective value. A component is
    ## subject to orthogonality constraints with those calculated before it.
    set.seed(8)
    reordered <- 0
    for (rep in 1:6) {
        x <- replicate(2, array(rnorm(135), c(3, 3, 15)), simplify = FALSE)
        fits <- list(
            mcca.cov(x, r = 3, ortho = "weight", init = "random", tol = 1e-12), 
            mcca.cov(x, r = 3, scope = "global", ortho = "weight", 
                init = "random", tol = 1e-12), 
            mcca.cov(x, r = 3, scope = "global", ortho = "score", 
                init = "random", tol = 1e-12), 
            mcca.cor(x, r = 3, ortho = "weight", init = "random", tol = 1e-12))
        for (fit in fits) {
            order <- fit$call.args$comp.order
            reordered <- reordered + !identical(as.integer(order), 1:3)
            g <- kkt(x, fit)
            stopifnot(max(abs(g$residuals)) < 1e-4 * max(abs(g$grad.objective)), 
                all(is.finite(hessian(x, fit, g)$H)))
            ## One orthogonality constraint per earlier component, and per 
            ## dataset if the constraints are blockwise, plus scaling constraints
            nprev <- vapply(1:3, function(l) sum(order < order[l]), 1)
            per <- if (fit$call.args$scope == "block") 2 else 1
            stopifnot(sapply(g$grad.constraints, ncol) == per * (nprev + 1))
        }
    }
    stopifnot(reordered >= 3)
    ## Fits made before the order was saved are handled as before
    fit$call.args$comp.order <- NULL
    stopifnot(sapply(kkt(x, fit)$grad.constraints, ncol) == 2 * (1:3))
})

check("numeric vectors are datasets with a single feature", {
    for (vec in list(list(z + 2 * u, rbind(2 * z + u, u)), 
                     list(rbind(2 * z + u, u), z + 2 * u))) {
        mat <- lapply(vec, function(a) if (is.vector(a)) rbind(a) else a)
        fv <- mcca.cov(vec)
        fm <- mcca.cov(mat)
        w <- 1 - diag(2)
        equal(objective.cov(vec, fv$v), fv$objective)
        equal(objective.cov(vec, fv$v), objective.cov(mat, fm$v))
        equal(objective.cor(vec, fv$v), objective.cor(mat, fm$v))
        equal(unlist(objective.gradient(vec, fv$v, w)), 
            unlist(objective.gradient(mat, fm$v, w)))
        gv <- kkt(vec, fv)
        gm <- kkt(mat, fm)
        equal(gv$grad.objective, gm$grad.objective)
        equal(unlist(gv$multipliers), unlist(gm$multipliers))
        equal(gv$residuals, gm$residuals)
        hv <- hessian(vec, fv)
        hm <- hessian(mat, fm)
        equal(hv$H, hm$H)
        stopifnot(identical(dim(hv$projH[[1]]), dim(hm$projH[[1]])))
    }
})

check("objective gradient handles several components", {
    set.seed(1)
    x <- list(array(rnorm(60), c(2, 3, 10)), matrix(rnorm(40), 4))
    w <- matrix(c(1, 2, 2, .5), 2)
    for (r in 1:3) {
        v <- matrix(lapply(1:(2 * r), function(k) 
            if (k %% 2 == 1) list(rnorm(2), rnorm(3)) else list(rnorm(4))), 2, r)
        ## Derivatives of the objective (sum over components)
        expected <- finite.diff(function(q) { 
            dim(q) <- dim(v)
            objective.cov(x, q, w) }, v)
        if (r == 1) {
            g <- objective.gradient(x, v[, 1], w)
            stopifnot(is.null(dim(g)), length(g) == 2)
        } else {
            g <- objective.gradient(x, v, w)
            stopifnot(identical(dim(g), c(2L, r)))
        }
        equal(unlist(g), expected, 1e-6)
    }
})

check("projected Hessian has the dimension of the feasible directions", {
    ## No feasible direction: empty matrix
    for (m in 2:4) {
        x <- lapply(1:m, function(i) rbind(i * z))
        stopifnot(identical(dim(hessian(x, mcca.cov(x))$projH[[1]]), c(0L, 0L)))
    }
    x <- list(rbind(z, u), rbind(2 * z))
    stopifnot(identical(dim(hessian(x, mcca.cov(x))$projH[[1]]), c(1L, 1L)))
    ## The dimension does not depend on the units of the datasets
    for (m in 2:3) {
        for (s in c(1, 1e-6, 1e-9, 1e-11)) {
            x <- rep(list(rbind(z, u / 2)), m)
            x[[1]] <- s * x[[1]]
            if (m == 3) x[[2]] <- s * x[[2]]
            fit <- mcca.cor(x)
            stopifnot(nrow(hessian(x, fit)$projH[[1]]) == m)
        }
    }
})

check("truncated HOSVD of a matrix keeps the leading directions", {
    for (x in list(diag(c(-9, 5, 2, 1)), diag(c(9, 5, 2, 1)))) {
        for (ranks in list(c(1, 2), c(2, 1), c(1, 1))) {
            h <- hosvd(x, ranks)
            rebuilt <- tnsr.mat.prod(h$core, h$factors)
            equal(sum((x - rebuilt)^2), 30)
            stopifnot(identical(dim(as.matrix(h$core)), as.integer(ranks)),
                ncol(h$factors[[1]]) == ranks[1], ncol(h$factors[[2]]) == ranks[2])
            for (k in 1:2) equal(crossprod(h$factors[[k]]), diag(ranks[k]))
        }
    }
    ## Other matrix sizes
    set.seed(4)
    x <- matrix(rnorm(30), 5, 6)
    for (ranks in list(c(2, 3), c(5, 6), c(1, 1), c(4, 2))) {
        h <- hosvd(x, ranks)
        k <- min(ranks)
        d <- svd(x)$d
        equal(sum((x - tnsr.mat.prod(h$core, h$factors))^2), sum(d[-(1:k)]^2))
    }
})

check("HOSVD of vectors, unbalanced, low-rank, and zero tensors", {
    rebuild <- function(h) tnsr.mat.prod(h$core, h$factors)
    orthonormal <- function(h) all(sapply(h$factors, function(f) 
        max(abs(crossprod(f) - diag(ncol(f)))) < 1e-10))
    ## An unfolding with fewer columns than rows
    for (p in list(c(5, 2, 2), c(2, 9, 2))) {
        x <- array(seq_len(prod(p)), p)
        h <- hosvd(x)
        equal(rebuild(h), x)
        stopifnot(orthonormal(h), identical(dim(h$core), as.integer(p)))
    }
    ## Vectors: norm times unit vector, at all scales
    for (x in list(1:5, array(1:5, 5L), numeric(3), array(0, 3L))) {
        h <- hosvd(x)
        equal(rebuild(h), x)
        equal(sum(h$factors[[1]]^2), 1)
    }
    for (s in c(1, 2^550, 2^-600)) {
        h <- hosvd(s * c(5, 12))
        stopifnot(abs(h$core / s - 13) < 1e-10)
        equal(h$factors[[1]], c(5, 12) / 13)
    }
    ## Exact rank-1 matrices at small and large scales
    a <- outer(c(2, -1, 3), c(4, -2, 3, 1))
    for (s in c(1, 1e-10, -2^-35, 1e150)) {
        h <- hosvd(s * a, 1)
        stopifnot(max(abs(rebuild(h) / s - a)) < 1e-10)
    }
    ## More columns than the rank of the matrix 
    for (p in list(c(4, 5), c(5, 7))) {
        x <- matrix(0, p[1], p[2])
        x[1, 1] <- -3
        h <- hosvd(x, 2)
        equal(rebuild(h), x)
        stopifnot(orthonormal(h), all(sapply(h$factors, ncol) == 2))
    }
    ## Zero matrices and tensors
    for (p in list(c(3, 4), c(5, 4), c(3, 4, 5), c(6, 4, 5, 3))) {
        for (r in 1:2) {
            h <- hosvd(array(0, p), r)
            stopifnot(all(is.finite(unlist(h))), all(rebuild(h) == 0), 
                orthonormal(h), identical(dim(rebuild(h)), as.integer(p)))
        }
    }
    ## Sequential truncation depends on the order of the modes
    a <- array(0, c(2, 2, 2))
    a[1, 1, 1] <- 6
    a[1, 2, 2] <- 4
    a[2, 2, 1] <- 5
    equal(sqrt(sum(rebuild(hosvd(a, 1))^2)), 6)
    equal(sqrt(sum(rebuild(hosvd(aperm(a, c(2, 1, 3)), 1))^2)), 5)
})

cat(length(checks) - length(failures), "of", length(checks), 
    "diagnostic groups passed\n")
if (length(failures)) stop(paste(failures, collapse = "\n"), call. = FALSE)
