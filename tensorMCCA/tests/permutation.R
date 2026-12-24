library(tensorMCCA)

## Regression tests for 'permutation.test'. Deterministic data only.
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

check("p-values count the observed arrangement and its ties", {
    run <- function(values) {
        x <- rep(list(matrix(values, nrow = 1)), 2)
        permutation.test(x, mcca.cov(x), nperm = 10, parallel = FALSE)
    }
    ## Two observations: every arrangement ties the observed one
    ties <- run(c(-1, 1))
    equal(ties$pval.uncorrected, 1)
    equal(ties$pval.corrected, 1)
    ## Six observations: only the observed arrangement reaches its statistic
    below <- run(1:6)
    stopifnot(all(abs(below$objective.perm) < abs(below$objective)))
    equal(below$pval.uncorrected, 1/11)
    equal(below$pval.corrected, 1/11)
})

check("the number of permutations must be a positive integer", {
    x <- list(rbind(3 * z, u), rbind(3 * z, u))
    fit <- mcca.cov(x, init = "svd")
    for (bad in list(0, -1, 2.5, NA_real_, Inf, "a", c(1, 2), NULL)) {
        problem <- tryCatch(permutation.test(x, fit, nperm = bad, parallel = FALSE), 
            error = conditionMessage)
        stopifnot(is.character(problem), grepl("nperm", problem))
    }
    stopifnot(length(permutation.test(x, fit, nperm = 1, 
        parallel = FALSE)$pval.uncorrected) == 1)
})

check("numeric vectors are datasets with a single feature", {
    for (vec in list(list(z + 2 * u, rbind(2 * z + u, u)), 
                     list(rbind(2 * z + u, u), z + 2 * u))) {
        mat <- lapply(vec, function(a) if (is.vector(a)) rbind(a) else a)
        pv <- permutation.test(vec, mcca.cov(vec), nperm = 5, parallel = FALSE)
        pm <- permutation.test(mat, mcca.cov(mat), nperm = 5, parallel = FALSE)
        equal(pv$objective.perm, pm$objective.perm)
        equal(pv$pval.uncorrected, pm$pval.uncorrected)
    }
})

check("the random number generator of the caller is left unchanged", {
    x <- list(rbind(z, u), rbind(z, 2 * u))
    fit <- mcca.cov(x)
    set.seed(5)
    expected <- runif(3)
    set.seed(5)
    first <- permutation.test(x, fit, nperm = 4, parallel = FALSE)
    stopifnot(identical(runif(3), expected))
    ## The permutations do not depend on the seed of the caller
    set.seed(99)
    equal(permutation.test(x, fit, nperm = 4, parallel = FALSE)$objective.perm, 
        first$objective.perm)
    ## No seed is created if there was none
    rm(".Random.seed", envir = globalenv())
    invisible(permutation.test(x, fit, nperm = 2, parallel = FALSE))
    stopifnot(!exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    ## Data generated in a loop are different in each iteration
    first.value <- vapply(1:3, function(k) {
        data <- list(matrix(rnorm(8), 2), matrix(rnorm(8), 2))
        invisible(permutation.test(data, mcca.cov(data), nperm = 2, parallel = FALSE))
        data[[1]][1]
    }, numeric(1))
    stopifnot(length(unique(first.value)) == 3)
})

check("starting values removed by the constraints are replaced", {
    e1 <- c(1, 0)
    e2 <- c(0, 1)
    D <- array(0, c(2, 2, 4))
    D[1, 1, ] <- 3 * z
    D[2, 2, ] <- u
    x <- list(D, D)
    first <- rep(list(list(e1, e1)), 2)
    second <- rep(list(list(e2, e2)), 2)
    removed <- second
    removed[[1]] <- first[[1]] # direction of the first component
    for (w in list(1 - diag(2), 1)) {
        f <- mcca.cov(x, w = w, r = 2, init = cbind(first, removed))
        g <- mcca.cov(x, w = w, r = 2, init = cbind(first, second))
        equal(f$objective, g$objective)
        pf <- permutation.test(x, f, nperm = 5, parallel = FALSE)$objective.perm
        pg <- permutation.test(x, g, nperm = 5, parallel = FALSE)$objective.perm
        stopifnot(all(is.finite(pf)), identical(dim(pf), c(5L, 2L)))
        equal(pf, pg)
    }
    ## Same starting value for two components, random data
    set.seed(3)
    x <- replicate(2, array(rnorm(90), c(3, 3, 10)), simplify = FALSE)
    fit <- mcca.cov(x, r = 2, init = "svd")
    for (ortho in c("score", "weight")) {
        again <- mcca.cov(x, r = 2, ortho = ortho, init = cbind(fit$v[, 1], fit$v[, 1]))
        stat <- permutation.test(x, again, nperm = 3, parallel = FALSE)$objective.perm
        stopifnot(all(is.finite(stat)))
    }
})

check("serial and foreach runs give the same statistics and p-values", {
    suppressMessages(library(foreach))
    registerDoSEQ()
    x <- list(rbind(3 * z, u), rbind(3 * z, u))
    fit <- mcca.cov(x, r = 2, init = "svd")
    for (nperm in c(1, 6)) {
        serial <- permutation.test(x, fit, nperm, parallel = FALSE)
        looped <- permutation.test(x, fit, nperm, parallel = TRUE)
        stopifnot(identical(dim(looped$objective.perm), c(as.integer(nperm), 2L)))
        equal(looped$objective.perm, serial$objective.perm)
        equal(looped$pval.uncorrected, serial$pval.uncorrected)
        equal(looped$pval.corrected, serial$pval.corrected)
    }
})

check("constraints follow the returned order of the components", {
    strong <- 3 * z
    weak <- u
    x <- rep(list(rbind(strong, weak)), 2)
    start <- matrix(rep(list(list(c(1, 0)), list(c(0, 1))), each = 2), nrow = 2)
    fits <- list(mcca.cov(x, r = 2, init = start), 
        mcca.cov(x, r = 2, init = start[, 2:1]))
    stats <- lapply(fits, function(fit) {
        equal(fit$objective, c(18, 2))
        permutation.test(x, fit, nperm = 20, parallel = FALSE)$objective.perm[, 2]
    })
    ## Replay the permutations of the second component
    expected <- vapply(1:20, function(j) {
        set.seed(j)
        for (i in 1:2) sample(4)
        p1 <- sample(4)
        p2 <- sample(4)
        2 * abs(mean(weak[p1] * weak[p2]))
    }, numeric(1))
    equal(stats[[1]], expected)
    equal(stats[[2]], expected)
})

check("global orthogonality constraints are enforced jointly", {
    x <- list(rbind(z), rbind(z + u / 2))
    w <- matrix(c(2, 1, 1, 2), 2)
    fit <- mcca.cov(x, w = w, r = 2, scope = "global", ortho = "weight")
    stat <- permutation.test(x, fit, nperm = 10, parallel = FALSE)$objective.perm[, 2]
    stopifnot(all(is.finite(stat)), all(stat > 0))
    ## Replay the first permutation. With two scalar blocks, the direction 
    ## orthogonal to the first component is unique up to sign.  
    v1 <- unlist(fit$v[, 1])
    residual <- get("deflate.x", asNamespace("tensorMCCA"))(x, 
        fit$v[, 1, drop = FALSE], scope = "global")
    set.seed(1)
    for (i in 1:2) sample(4)
    shuffled <- lapply(residual, function(block) block[, sample(4), drop = FALSE])
    v2 <- sqrt(2 / sum(v1^2)) * c(-v1[2], v1[1])
    scores <- cbind(v2[1] * drop(shuffled[[1]]), v2[2] * drop(shuffled[[2]]))
    equal(stat[1], sum(w * crossprod(scores)) / 4)
    ## User-specified starting point 
    start <- matrix(list(list(1), list(1), list(1), list(-1)), 2)
    fit <- mcca.cov(x, w = w, r = 2, scope = "global", ortho = "weight", init = start)
    stat <- permutation.test(x, fit, nperm = 5, parallel = FALSE)$objective.perm[, 2]
    stopifnot(all(is.finite(stat)), all(stat > 0.5))
    ## Tensor blocks
    set.seed(3)
    x <- replicate(2, array(rnorm(48), c(2, 2, 12)), simplify = FALSE)
    for (ortho in c("weight", "score")) {
        fit <- mcca.cov(x, r = 3, scope = "global", ortho = ortho, init = "svd")
        stat <- permutation.test(x, fit, nperm = 3, parallel = FALSE)$objective.perm
        stopifnot(all(is.finite(stat)), all(stat > 0))
    }
})

check("refits use the objective weights of the original fit", {
    set.seed(6)
    x <- replicate(3, array(rnorm(48), c(2, 2, 12)), simplify = FALSE)
    w <- matrix(c(1, .1, 1, .1, 1, 2, 1, 2, 1), nrow = 3)
    for (init in c("svd", "cca")) {
        fit <- mcca.cov(x, w = w, init = init)
        reported <- permutation.test(x, fit, nperm = 1, 
            parallel = FALSE)$objective.perm[1, 1]
        set.seed(1)
        permuted <- lapply(x, function(block) block[, , sample.int(12)])
        equal(reported, mcca.cov(permuted, w = w, init = init)$objective)
    }
})

cat(length(checks) - length(failures), "of", length(checks), 
    "permutation test groups passed\n")
if (length(failures)) stop(paste(failures, collapse = "\n"), call. = FALSE)
