library(tensorMCCA)

## These tests use the installed package, base R, and deterministic data only.
ns <- asNamespace("tensorMCCA")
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
equal <- function(a, b, tolerance = 1e-11)
    stopifnot(isTRUE(all.equal(a, b, tolerance = tolerance, check.attributes = TRUE)))

## Local copies permit deterministic capture/failure injection without changing
## the installed namespace or the package's fitting algorithms.
local.bootstrap <- function() {
    e <- new.env(parent = ns)
    for (name in c("mcca.boot", "mcca.boot.single", "calculate.score.cov",
                   "calculate.noise.cov", "calculate.residuals", "align.signs")) {
        f <- get(name, envir = ns)
        environment(f) <- e
        assign(name, f, envir = e)
    }
    e
}
tensor.vector <- function(row) Reduce(kronecker, rev(row))
fixture <- function(r = 1L, m = 3L, n = 40L) {
    set.seed(2101)
    signal <- matrix(rnorm(3*n), 3, n)
    x <- lapply(seq_len(m), function(i) {
        a <- signal + matrix(rnorm(3*n, sd = 0.3), 3, n)
        a - rowMeans(a)
    })
    v <- matrix(vector("list", m*r), m, r)
    for (i in seq_len(m)) for (j in seq_len(r))
        v[[i,j]] <- list(diag(3)[,j])
    score <- array(0, c(n, m, r))
    for (i in seq_len(m)) for (j in seq_len(r))
        score[,i,j] <- as.vector(crossprod(v[[i,j]][[1]], x[[i]]))
    global <- matrix(apply(score, c(1, 3), mean), n, r)
    list(x = x, fit = list(v = v, block.score = score, global.score = global,
        call.args = list(objective.type = "cov", r = r, w = 1-diag(m),
            scope = "block", ortho.type = "weight", optim = "bca",
            init.method = "svd", init.val = NULL, sweep = "cyclical",
            maxit = 40, tol = 1e-6, control = list())))
}

check("single-component score covariance and correlation", {
    z <- fixture()
    f <- get("calculate.score.cov", ns)
    both <- f(z$fit, c("cov", "cor"), unbiased = TRUE)
    expected <- matrix(0, 1, 1)
    for (i in 1:3) for (j in 1:3) if (i != j)
        expected <- expected + cov(matrix(z$fit$block.score[,i,], 40, 1),
                                   matrix(z$fit$block.score[,j,], 40, 1))/6
    equal(both$global.score.cov, expected)
    equal(both$global.score.cor, matrix(1, 1, 1))
    only.cor <- f(z$fit, "cor", unbiased = TRUE)
    equal(only.cor$global.score.cor, matrix(1, 1, 1))
    stopifnot(identical(dim(f(z$fit, "cov", TRUE, FALSE)$block.score.cov), c(6L, 1L)),
              length(f(z$fit, "cor", TRUE, FALSE)$global.score.cor) == 0L)
})

check("multiple-component score covariance preserves cross terms", {
    z <- fixture(2L)
    f <- get("calculate.score.cov", ns)
    expected <- matrix(0, 2, 2)
    for (i in 1:3) for (j in 1:3) if (i != j)
        expected <- expected + cov(matrix(z$fit$block.score[,i,], 40, 2),
                                   matrix(z$fit$block.score[,j,], 40, 2))/6
    both <- f(z$fit, c("cov", "cor"), TRUE)
    equal(both$global.score.cov, expected)
    equal(f(z$fit, "cov", FALSE)$global.score.cov, cov(z$fit$global.score))
    equal(f(z$fit, "cor", FALSE)$global.score.cor, cor(z$fit$global.score))
})

check("noise covariance lower-triangle serialization", {
    z <- fixture(2L)
    ## Add noise to keep the estimates away from zero: differences of
    ## covariances can otherwise be negative in small samples.
    set.seed(7)
    z$x <- lapply(z$x, function(a) a + matrix(rnorm(length(a)), nrow(a)))
    f <- get("calculate.noise.cov", ns)
    full <- f(z$x, z$fit, c("cov", "cor"), TRUE, TRUE)
    saved <- f(z$x, z$fit, c("cov", "cor"), TRUE, FALSE)
    ## The loadings are the first two unit vectors, so the factors of a
    ## dataset are its first two features. Their covariance is averaged
    ## over the pairs of distinct datasets.
    signal <- matrix(0, 3, 3)
    for (i in 1:3) for (j in 1:3) if (i != j)
        signal[1:2,1:2] <- signal[1:2,1:2] +
            cov(t(z$x[[i]][1:2,]), t(z$x[[j]][1:2,])) / 6
    for (i in 1:3) {
        expected <- cov(t(z$x[[i]])) - signal
        stopifnot(all(eigen(expected, TRUE, TRUE)$values > 0))
        equal(full$noise.cov[[i]], expected)
        equal(saved$noise.cov[[i]], expected[lower.tri(expected, TRUE)])
        equal(saved$noise.cor[[i]], cov2cor(expected)[lower.tri(expected)])
    }
})

check("residual bootstrap uses scope and retains one-component matrices", {
    f <- get("calculate.residuals", ns)
    for (r in 1:2) {
        z <- fixture(r)
        got <- f(z$x, z$fit, TRUE)
        for (i in 1:3) {
            expected <- z$x[[i]]
            expected[seq_len(r),] <- 0
            equal(got[[i]], expected)
            equal(f(z$x, z$fit, FALSE)[[i]], expected)
        }
    }
})

check("residual projection removes the loading span only", {
    z <- fixture(2L)
    z$fit$call.args$scope <- "global"
    for (i in 1:3) z$fit$v[[i,2]] <- z$fit$v[[i,1]]
    got <- get("calculate.residuals", ns)(z$x, z$fit, TRUE)
    for (i in 1:3) {
        expected <- z$x[[i]]
        expected[1,] <- 0
        equal(got[[i]], expected)
    }
})

check("one shared resampling index and explicit initial values", {
    for (kind in c("cov", "cor")) for (r in 1:2) {
        z <- fixture(r)
        z$fit$call.args$objective.type <- kind
        z$fit$call.args$init.method <- NULL
        z$fit$call.args$init.val <- z$fit$v
        e <- local.bootstrap()
        captured <- NULL
        capture <- function(x, init, ...) { captured <<- list(x = x, init = init); z$fit }
        e$mcca.cov <- e$mcca.cor <- capture
        set.seed(411)
        indices <- sample(40, 40, replace = TRUE)
        set.seed(411)
        e$mcca.boot.single(z$x, "data", "v", z$fit$call.args, TRUE, TRUE)
        equal(captured$init, z$fit$v)
        for (i in 1:3) equal(captured$x[[i]], z$x[[i]][,indices, drop = FALSE])
    }
})

check("named initializer and residual index schedule stay unchanged", {
    z <- fixture(2L)
    for (method in c("svd", "random", "cca")) {
        z$fit$call.args$init.method <- method
        residual <- lapply(z$x, function(a) { a[1:2,] <- 0; a })
        fitted <- Map("-", z$x, residual)
        e <- local.bootstrap()
        captured <- NULL
        e$mcca.cov <- function(x, init, ...) { captured <<- list(x = x, init = init); z$fit }
        set.seed(915)
        indices <- sample(40, 40, replace = TRUE)
        set.seed(915)
        e$mcca.boot.single(list(fitted = fitted, resid = residual,
            dimx = lapply(z$x, dim)), "residuals", "v", z$fit$call.args, TRUE, TRUE)
        stopifnot(identical(captured$init, method))
        for (i in 1:3) equal(captured$x[[i]], fitted[[i]] + residual[[i]][,indices, drop = FALSE])
    }
})

check("common tensor sign uses amplitudes across datasets", {
    z <- fixture(2L)
    for (i in 1:3) z$fit$v[[i,1]][[1]] <- c(c(10, 1, 1)[i], 0, 0)
    candidate <- z$fit
    for (i in 2:3) candidate$v[[i,1]][[1]] <- -candidate$v[[i,1]][[1]]
    ## The unweighted cosine signs average to -1/3, but the true inner
    ## product in stacked weight space is 100 - 1 - 1 = 98 > 0.
    got <- get("align.signs", ns)(candidate, z$fit$v)
    equal(got$v, candidate$v)
    equal(got$block.score, candidate$block.score)
    equal(got$global.score, candidate$global.score)
})

check("sign alignment also applies to the canonical scores", {
    z <- fixture(2L)
    flipped <- z$fit
    for (i in 1:3) flipped$v[[i,1]][[1]] <- -flipped$v[[i,1]][[1]]
    flipped$block.score[,,1] <- -flipped$block.score[,,1]
    flipped$global.score[,1] <- -flipped$global.score[,1]
    got <- get("align.signs", ns)(flipped, z$fit$v)
    equal(got$v, z$fit$v)
    equal(got$block.score, z$fit$block.score)
    equal(got$global.score, z$fit$global.score)
    ## The score statistics of a replicate are calculated after alignment.
    e <- local.bootstrap()
    e$mcca.cov <- function(...) flipped
    stats <- get("calculate.score.cov", ns)
    for (unbiased in c(TRUE, FALSE)) {
        expected <- stats(z$fit, c("cov", "cor"), unbiased, FALSE)
        raw <- stats(flipped, c("cov", "cor"), unbiased, FALSE)
        stopifnot(abs(raw$global.score.cov[2] + expected$global.score.cov[2]) < 1e-12,
                  abs(expected$global.score.cov[2]) > 1e-6)
        for (target in list(c("v", "score.cov", "score.cor"), c("score.cov", "score.cor"))) {
            got <- e$mcca.boot.single(z$x, "data", target, z$fit$call.args,
                                      unbiased, TRUE, z$fit$v)
            for (name in names(expected)) equal(got[[name]], expected[[name]])
            if ("v" %in% target) equal(got$v, z$fit$v) else stopifnot(is.null(got$v))
        }
    }
})

check("datasets not linked by objective weights are aligned separately", {
    ## Two pairs of datasets: the sign of each pair is arbitrary.
    z <- fixture(2L, m = 4L)
    w <- matrix(0, 4, 4)
    w[1,2] <- w[2,1] <- w[3,4] <- w[4,3] <- 1
    z$fit$call.args$w <- w
    align <- get("align.signs", ns)
    flipped <- z$fit
    for (i in 3:4) flipped$v[[i,2]][[1]] <- -flipped$v[[i,2]][[1]]
    flipped$block.score[,3:4,2] <- -flipped$block.score[,3:4,2]
    flipped$global.score <- apply(flipped$block.score, c(1, 3), mean)
    got <- align(flipped, z$fit$v)
    equal(got$v, z$fit$v)
    equal(got$block.score, z$fit$block.score)
    equal(got$global.score, z$fit$global.score)
    ## Relative signs within a group of linked datasets are preserved.
    mixed <- z$fit
    mixed$v[[3,2]][[1]] <- -mixed$v[[3,2]][[1]]
    mixed$v[[4,2]][[1]] <- 3 * mixed$v[[4,2]][[1]]
    equal(align(mixed, z$fit$v)$v, mixed$v)
    ## With global constraints, all datasets change sign together.
    most <- z$fit
    for (i in 2:4) most$v[[i,2]][[1]] <- -most$v[[i,2]][[1]]
    stopifnot(identical(vapply(align(most, z$fit$v)$v[,2],
        function(vi) vi[[1]][2], 1), c(1, -1, 1, 1)))
    most$call.args$scope <- "global"
    stopifnot(identical(vapply(align(most, z$fit$v)$v[,2],
        function(vi) vi[[1]][2], 1), c(-1, 1, 1, 1)))

    signal <- 1:12
    other <- c(2, 1, 4, 3, 6, 5, 8, 7, 10, 9, 12, 11)
    x <- lapply(list(signal, 2 * signal, other, 2 * other), rbind)
    set.seed(14)
    fit <- mcca.cov(x, w = w, scope = "block", init = "random")
    reference <- unlist(fit$v)
    set.seed(55)
    boot <- mcca.boot(x, fit, target = c("v", "score.cov"), nboot = 16, parallel = FALSE)
    draws <- vapply(boot$bootstrap, function(draw) unlist(draw$v), numeric(4))
    equal(draws, matrix(reference, 4, 16))
    intervals <- mcca.boot.ci(boot, type = "percentile")$v
    for (i in 1:4) equal(as.numeric(intervals[[i]]$percentile), rep(reference[i], 2))
    ## Covariances between scores of linked datasets (entries [2,1] and [4,3]
    ## of the lower triangle) keep the sign of the original fit.
    for (draw in boot$bootstrap)
        stopifnot(all(draw$block.score.cov[c(2, 9), 1] > 0))
    ## Reordering the datasets does not change the result.
    perm <- c(3, 1, 4, 2)
    moved <- fit
    moved$v <- fit$v[perm,, drop = FALSE]
    moved$block.score <- fit$block.score[, perm,, drop = FALSE]
    moved$call.args$w <- w[perm, perm]
    set.seed(55)
    boot <- mcca.boot(x[perm], moved, target = "v", nboot = 16, parallel = FALSE)
    draws <- vapply(boot$bootstrap, function(draw) unlist(draw$v), numeric(4))
    equal(draws, matrix(reference[perm], 4, 16))
})

check("noise covariance removes the signal shared by the datasets", {
    f <- get("calculate.noise.cov", ns)
    noise <- function(x, fit) f(x, fit, "cov", TRUE, TRUE)$noise.cov
    a4 <- c(-1, 1, -1, 1)
    b4 <- c(-1, -1, 1, 1)
    ## Correlation-based fit: no noise for any scale of noiseless data.
    for (s in c(0.5, 1, 2, 4)) {
        x <- rep(list(rbind(s * a4)), 2)
        stopifnot(max(abs(unlist(noise(x, mcca.cor(x, init = "svd"))))) < 1e-12)
    }
    ## Rescaling the data by s multiplies the noise covariance by s^2.
    set.seed(1)
    x <- replicate(2, matrix(rnorm(90), 3), simplify = FALSE)
    x[[2]] <- x[[2]] + x[[1]]
    scaled <- lapply(x, "*", 3)
    equal(unlist(noise(scaled, mcca.cor(scaled, init = "svd"))),
          9 * unlist(noise(x, mcca.cor(x, init = "svd"))), 1e-8)
    ## Noise added to one dataset only.
    for (s in c(1, 2, 5)) {
        x <- list(rbind(b4), rbind(b4 + s * a4))
        equal(unlist(noise(x, mcca.cov(x, init = "svd"))), c(0, s^2 * 4/3))
    }
    ## Noiseless data whose scores are correlated across components.
    for (s in c(-0.5, 0, 0.5, 1)) {
        A <- array(0, c(2, 2, 4))
        A[1,1,] <- 3 * a4
        A[2,2,] <- b4 + s * a4
        x <- list(A, A)
        fit <- mcca.cov(x, r = 2, ortho = "weight",
                        control = list(ortho = list(method = "alldim")))
        stopifnot(max(abs(unlist(noise(x, fit)))) < 1e-10)
    }
    ## A dataset with zero canonical weights has no signal and does not
    ## enter the estimation of the factor covariance.
    z <- fixture(1L)
    expected <- noise(z$x[1:2], within(z$fit, {
        v <- v[1:2,, drop = FALSE]
        block.score <- block.score[, 1:2,, drop = FALSE] }))
    z$fit$v[[3,1]] <- list(numeric(3))
    got <- noise(z$x, z$fit)
    for (i in 1:2) equal(got[[i]], expected[[i]])
    equal(got[[3]], cov(t(z$x[[3]])))
})

check("corrected correlations of global scores can be unavailable", {
    x <- list(rbind(c(-2, -3, 1, 2, 1, 2), c(-2, -3, 0, 0, 2, 2)),
              rbind(c(3, 1, 1, 3, -2, 3), c(2, -1, -1, 1, -3, 3)))
    fit <- mcca.cov(x, r = 2, ortho = "weight", w = 1 + diag(2))
    f <- get("calculate.score.cov", ns)
    ## The corrected covariance matrix is indefinite for these data.
    stopifnot(det(f(fit, "cov", TRUE)$global.score.cov) < 0,
              all(is.na(f(fit, "cor", TRUE)$global.score.cor)),
              all(is.na(f(fit, c("cov", "cor"), TRUE)$global.score.cor)))
    equal(f(fit, "cor", FALSE, FALSE)$global.score.cor, 0.1733604, 1e-6)
    equal(f(fit, c("cov", "cor"), FALSE, FALSE)$global.score.cor, 0.1733604, 1e-6)
    warned <- character()
    set.seed(3)
    boot <- withCallingHandlers(
        mcca.boot(x, fit, target = "score.cor", nboot = 1, parallel = FALSE),
        warning = function(w) {
            warned <<- c(warned, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
    stopifnot(is.na(boot$original$global.score.cor),
              is.na(boot$bootstrap[[1]]$global.score.cor),
              length(warned) == 1L, grepl("original sample", warned),
              grepl("1 of 1 bootstrap", warned))
    ## Admissible corrected covariance: direct normalization, and the same
    ## result whether or not the covariance is requested.
    z <- fixture(2L)
    both <- f(z$fit, c("cov", "cor"), TRUE)
    equal(both$global.score.cor, cov2cor(both$global.score.cov))
    equal(f(z$fit, "cor", TRUE)$global.score.cor, both$global.score.cor)
})

check("numeric vectors are datasets with a single feature", {
    a <- c(-1, 1, -1, 1, 2, -2)
    b <- c(-1, -1, 1, 1, 0, 0)
    for (vec in list(list(a + 2 * b, rbind(2 * a + b, b)),
                     list(rbind(2 * a + b, b), a + 2 * b))) {
        mat <- lapply(vec, function(y) if (is.vector(y)) rbind(y) else y)
        fv <- mcca.cov(vec, init = "svd")
        fm <- mcca.cov(mat, init = "svd")
        for (resample in c("data", "residuals")) {
            set.seed(4)
            bv <- mcca.boot(vec, fv, c("v", "score.cov", "noise.cov"),
                            resample = resample, nboot = 3, parallel = FALSE)
            set.seed(4)
            bm <- mcca.boot(mat, fm, c("v", "score.cov", "noise.cov"),
                            resample = resample, nboot = 3, parallel = FALSE)
            equal(unlist(bv), unlist(bm))
        }
    }
})

check("corrected score covariance is accurate for datasets of different scales", {
    a <- c(-1, 1, -1, 1)
    b <- c(-1, -1, 1, 1)
    f <- get("calculate.score.cov", ns)
    for (copies in 1:2) {
        y <- rbind(3 * rep(a, copies), rep(b, copies))
        n <- ncol(y)
        truth <- diag(c(9, 1)) * n / (n-1)
        for (s in c(1, 2^30, 2^54, 2^60)) {
            x <- list(s * y, y)
            fit <- mcca.cov(x, r = 2, w = 1 - diag(2), ortho = "weight")
            stopifnot(max(abs(f(fit, "cov", TRUE)$global.score.cov / s - truth)) < 1e-6)
        }
    }
    ## Three datasets: average over pairs of distinct datasets
    x <- lapply(c(2^62, 1, 1), function(s) s * rbind(3 * a, b))
    fit <- mcca.cov(x, r = 2, ortho = "weight")
    expected <- matrix(0, 2, 2)
    for (i in 1:3) for (j in 1:3) if (i != j)
        expected <- expected + cov(fit$block.score[,i,], fit$block.score[,j,]) / 6
    equal(f(fit, "cov", TRUE)$global.score.cov, expected)
})

check("pass and remove preserve their error-handling contracts", {
    z <- fixture()
    for (policy in c("pass", "remove")) {
        e <- local.bootstrap()
        count <- 0L
        e$mcca.boot.single <- function(...) {
            count <<- count + 1L
            if (count %% 2L == 1L) stop("deterministic bootstrap failure")
            list(v = z$fit$v)
        }
        got <- e$mcca.boot(z$x, z$fit, "v", nboot = 3, parallel = FALSE,
                          control = list(.errorhandling = policy))
        stopifnot(count == 3L)
        if (policy == "pass") {
            stopifnot(length(got$bootstrap) == 3L,
                      inherits(got$bootstrap[[1]], "error"),
                      inherits(got$bootstrap[[3]], "error"))
            equal(got$bootstrap[[2]]$v, z$fit$v)
        } else {
            stopifnot(length(got$bootstrap) == 1L)
            equal(got$bootstrap[[1]]$v, z$fit$v)
        }
    }
    e <- local.bootstrap()
    e$mcca.boot.single <- function(...) stop("all fail")
    got <- e$mcca.boot(z$x, z$fit, "v", nboot = 2, parallel = FALSE,
                      control = list(.errorhandling = "remove"))
    stopifnot(length(got$bootstrap) == 0L)
})

check("invalid counts and targets are rejected before resampling", {
    z <- fixture()
    e <- local.bootstrap()
    draws <- 0L
    e$mcca.boot.single <- function(...) { draws <<- draws+1L; list(v = z$fit$v) }
    for (bad in list(0, -1, 1.5, NA_real_, Inf, numeric(), c(1, 2), 1i)) {
        err <- tryCatch(e$mcca.boot(z$x, z$fit, "v", nboot = bad, parallel = FALSE),
                        error = identity)
        stopifnot(inherits(err, "error"))
    }
    err <- tryCatch(e$mcca.boot(z$x, z$fit, "not-a-target", nboot = 1, parallel = FALSE),
                    error = identity)
    stopifnot(inherits(err, "error"), draws == 0L)
})

check("public covariance bootstrap supports both resampling modes", {
    z <- fixture()
    for (r in 1:2) for (initial in c("named", "explicit")) {
        fit <- mcca.cov(z$x, r = r, ortho = "weight", init = "svd", maxit = 40)
        if (initial == "explicit")
            fit <- mcca.cov(z$x, r = r, ortho = "weight", init = fit$v, maxit = 40)
        for (resample in c("data", "residuals")) {
            set.seed(722)
            boot <- mcca.boot(z$x, fit, resample = resample, nboot = 2, parallel = FALSE,
                control = list(unbiased.score.cov = FALSE, unbiased.noise.cov = FALSE))
            stopifnot(length(boot$bootstrap) == 2L,
                      identical(dim(boot$bootstrap[[1]]$v), c(3L, as.integer(r))),
                      identical(names(boot$original), names(boot$bootstrap[[1]])))
        }
    }
})

cat(length(checks)-length(failures), "of", length(checks), "bootstrap groups passed\n")
if (length(failures)) stop(paste(failures, collapse = "\n"), call. = FALSE)
