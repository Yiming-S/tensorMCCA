## Build the website (GitHub Pages, folder docs/).
##
##     Rscript site/build.R      (from the root of the repository)
##
## The two pages are written in site/introduction.html and site/guide.html.
## Every <r> block of the guide is run here and its real output is inserted, 
## and the figures are drawn from the same results. The package tensorMCCA 
## must be installed from this repository; pandoc is needed for the formulas. 

suppressMessages(library(tensorMCCA))
options(width = 76)
## The pages contain characters outside ASCII whatever the locale of the session
if (!l10n_info()[["UTF-8"]]) 
	for (loc in c("C.UTF-8", "en_US.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
stopifnot(l10n_info()[["UTF-8"]])
INK <- "#0E2238"; GROUND <- "#DCE5E9"; BLUE <- "#1A5296"; RED <- "#D64A2B"; GRAY <- "#8296A4"
REPO <- "https://github.com/Yiming-S/tensorMCCA"
PYTHON <- "https://yiming-s.github.io/tensorMCCA-py/"
SITE <- "https://yiming-s.github.io/tensorMCCA/"
read <- function(file) paste(readLines(file, encoding = "UTF-8", warn = FALSE), collapse = "\n")
write.page <- function(text, file) {
	stopifnot(validUTF8(text), !grepl("<[0-9a-f]{2}><[0-9a-f]{2}>", text)) # no escaped bytes
	con <- file(file, "wb"); on.exit(close(con))
	writeBin(charToRaw(enc2utf8(paste0(text, "\n"))), con)
}
escape <- function(s) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", s, fixed = TRUE), fixed = TRUE), fixed = TRUE)

## Replace every match of a pattern by the value of a function of the match
replace.all <- function(text, pattern, fun) {
	m <- gregexpr(pattern, text, perl = TRUE)
	regmatches(text, m) <- list(vapply(regmatches(text, m)[[1]], fun, ""))
	text
}

## ------------------------------------------------------------------ figures

device <- function(name, width, height) {
	svg(file.path("docs/figures", paste0(name, ".svg")), width, height, pointsize = 10, 
		family = "Helvetica Neue", bg = "transparent")
	par(col.axis = INK, col.lab = INK, fg = INK, lwd = 0.8, las = 1, tcl = -0.3, mgp = c(2, 0.5, 0))
}
sign.color <- function(z) ifelse(z >= 0, BLUE, RED)

figures <- list(
## Schematic: three arrays whose last dimension is the individuals, with one individual marked
layout = function(e) {
	device("layout", 7.2, 2.75); on.exit(dev.off())
	par(mai = rep(0, 4)); plot.new(); plot.window(c(0, 7.2), c(0, 2.75), xaxs = "i", yaxs = "i")
	box <- function(x, y, w, h, z) {
		o <- 0.5 * z; a <- x + 0.62 * w; b <- x + 0.68 * w
		rect(x, y, x + w, y + h, col = "white", border = INK, lwd = 1)
		rect(a, y, b, y + h, col = BLUE, border = NA)
		if (z == 0) return()
		polygon(c(x, x + w, x + w + o, x + o), c(y + h, y + h, y + h + o, y + h + o), col = "white", border = INK, lwd = 1)
		polygon(c(x + w, x + w + o, x + w + o, x + w), c(y, y + o, y + h + o, y + h), col = "white", border = INK, lwd = 1)
		polygon(c(a, b, b + o, a + o), c(y + h, y + h, y + h + o, y + h + o), col = BLUE, border = NA)
	}
	base <- 0.78; w <- 1.5; left <- c(0.45, 2.55, 4.85)
	box(left[1], base, w, 0.72, 0); box(left[2], base, w, 0.95, 0.85)
	for (k in 3:0) box(left[3] + 0.17 * k, base + 0.17 * k, w, 0.62, 0.5)
	arrows(left, base - 0.16, left + w, base - 0.16, length = 0.06, angle = 22)
	text(left + w / 2, base - 0.36, "100 individuals", cex = 0.95)
	text(left, base - 0.62, paste("dataset", 1:3), adj = c(0, 0.5), cex = 1.05)
	text(c(left[1] - 0.1, left[2] - 0.1, left[2] + 0.12, left[3] - 0.1, left[3] + 0.62, left[3] + 0.2), 
		base + c(0.36, 0.47, 1.24, 0.31, 1.52, 1.02), c("6", "8", "10", "5", "6", "4"), adj = c(1, 0.5))
},
objective = function(e) {
	v <- e$fit$objective; r <- length(v)
	device("objective", 7.2, 1.95); on.exit(dev.off())
	par(mar = c(0.4, 6.4, 0.4, 0.3))
	plot(NA, xlim = c(0, max(v) * 1.1), ylim = c(r + 0.6, 0.4), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
	rect(0, 1:r - 0.21, v, 1:r + 0.21, col = BLUE, border = NA); segments(0, 0.4, 0, r + 0.6)
	mtext(paste("component", 1:r), 2, 0.5, at = 1:r); text(v, 1:r, sprintf("%.2f", v), pos = 4, offset = 0.5)
},
ortho = function(e) {
	both <- list(e$fit, e$fit.w); col <- c(BLUE, RED); pch <- c(19, 18); cex <- c(1.35, 1.75); shift <- c(-0.13, 0.13)
	z <- lapply(both, function(f) cbind(sapply(1:3, function(i) abs(cor(f$block.score[, i, 1], f$block.score[, i, 2]))), 
		abs(tnsr.rk1.cp(f$v[, 1], f$v[, 2]))))
	device("ortho", 7.2, 2.35); on.exit(dev.off())
	par(mfrow = c(1, 2), mar = c(2.2, 4.6, 2, 0.8), oma = c(0, 0, 1.4, 0), cex = 1, xpd = NA)
	for (k in 1:2) {
		plot(NA, xlim = c(0, max(unlist(z)) * 1.12), ylim = c(3.5, 0.5), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
		axis(1); segments(0, 0.5, 0, 3.5); mtext(paste("dataset", 1:3), 2, 0.8, at = 1:3)
		mtext(c("correlation of the scores", "cosine between the weights")[k], 3, 0.5, adj = 0, cex = 1.05)
		for (o in 1:2) { segments(0, 1:3 + shift[o], z[[o]][, k], 1:3 + shift[o], col = col[o], lwd = 2)
			points(z[[o]][, k], 1:3 + shift[o], pch = pch[o], col = col[o], cex = cex[o]) }
	}
	par(fig = c(0, 1, 0, 1), oma = rep(0, 4), mar = rep(0, 4), new = TRUE); plot.new()
	legend("topleft", c('ortho = "score"', 'ortho = "weight"'), pch = pch, col = col, pt.cex = cex, horiz = TRUE, bty = "n", inset = c(0, -0.02), text.width = c(0.16, 0.16))
},
starts = function(e) {
	v <- e$starts; best <- max(v); top <- v > 0.999 * best; set.seed(1)
	device("starts", 7.2, 1.75); on.exit(dev.off())
	par(mar = c(3.2, 0.3, 0.2, 0.3))
	plot(v, runif(length(v), -0.3, 0.3), pch = 19, cex = 0.85, col = adjustcolor(BLUE, 0.55), xlim = c(0, best * 1.12), 
		ylim = c(-0.45, 0.8), axes = FALSE, xlab = "objective value", ylab = "", xaxs = "i", yaxs = "i")
	axis(1)
	text(best, 0.6, paste(sum(top), "of", length(v), "starts"))
	if (any(!top)) text(median(v[!top]), 0.6, paste(sum(!top), "starts"))
},
permutation = function(e) {
	test <- e$test; r <- length(test$objective); set.seed(0)
	device("permutation", 7.2, 2.7); on.exit(dev.off())
	par(mar = c(3.2, 6.4, 0.3, 0.3))
	plot(NA, xlim = c(0, max(test$objective) * 1.12), ylim = c(r + 0.5, 0.5), axes = FALSE, 
		xlab = "objective value", ylab = "", xaxs = "i", yaxs = "i")
	axis(1); mtext(paste("component", 1:r), 2, 0.5, at = 1:r)
	for (l in 1:r) {
		points(test$objective.perm[, l], l + runif(nrow(test$objective.perm), -0.2, 0.2), 
			pch = 19, cex = 0.45, col = adjustcolor(GRAY, 0.75))
		points(test$objective[l], l, pch = 21, cex = 1.7, bg = BLUE, col = "white", lwd = 1.8)
		text(test$objective[l], l, paste("p =", signif(test$pval.corrected[l], 3)), pos = 4, offset = 0.8, cex = 1.05)
	}
},
weights = function(e) {
	rows <- e$fit$v[[2, 1]][[1]]; cols <- e$fit$v[[2, 1]][[2]]
	a <- as.vector(outer(rows, cols)); n <- length(rows); m <- length(cols)
	cell <- 0.38; left <- 1.9; lim <- max(abs(rows), abs(cols))
	device("weights", 7.2, 4.1); on.exit(dev.off())
	par(mai = rep(0, 4)); plot.new(); plot.window(c(0, 7.2), c(0, 4.1), xaxs = "i", yaxs = "i")
	x <- left + (1:m - 0.5) * cell; y <- 0.12 + (n:1 - 0.5) * cell; y0 <- 0.12 + n * cell
	rect(left, 0.12, left + m * cell, y0, col = GROUND, border = NA)
	symbols(rep(x, each = n), rep(y, m), circles = cell * 0.49 * sqrt(abs(a) / max(abs(a))), 
		bg = sign.color(a), fg = NA, inches = FALSE, add = TRUE)
	ty <- y0 + 0.41; h <- 0.31 / lim
	rect(x - 0.31 * cell, ty, x + 0.31 * cell, ty + cols * h, col = sign.color(cols), border = NA)
	segments(left, ty, left + m * cell, ty)
	tx <- left - 0.1 - 0.375; h <- 0.375 / lim
	rect(tx, y - 0.31 * cell, tx + rows * h, y + 0.31 * cell, col = sign.color(rows), border = NA)
	segments(tx, 0.12, tx, y0)
	text(left - 1, 0.12 + n * cell / 2, "rows", adj = c(1, 0.5), cex = 1.05)
	text(left + m * cell + 0.15, ty, "columns", adj = c(0, 0.5), cex = 1.05)
},
scores = function(e) {
	s <- e$fit$block.score[, , 1]; lim <- ceiling(max(abs(s)))
	device("scores", 7.2, 2.55); on.exit(dev.off())
	par(mfrow = c(1, 3), mar = c(3.2, 3.4, 1.6, 0.6), pty = "s", cex = 1, bty = "l")
	for (ij in list(c(1, 2), c(1, 3), c(2, 3))) {
		plot(s[, ij[1]], s[, ij[2]], pch = 21, bg = BLUE, col = "white", cex = 0.8, lwd = 0.5, 
			xlim = c(-lim, lim), ylim = c(-lim, lim), xlab = paste("dataset", ij[1]), ylab = paste("dataset", ij[2]))
		mtext(sprintf("r = %.2f", cor(s[, ij[1]], s[, ij[2]])), 3, 0.3, adj = 0)
	}
},
intervals = function(e) {
	b <- e$ci$v[[1, 1]]$percentile; v <- e$fit$v[[1, 1]][[1]]; p <- length(v)
	device("intervals", 7.2, 2.6); on.exit(dev.off())
	par(mar = c(3.2, 5.4, 0.3, 0.3))
	plot(NA, xlim = range(b, 0) + c(-0.05, 0.05), ylim = c(p + 0.5, 0.5), axes = FALSE, xlab = "weight", ylab = "", yaxs = "i")
	axis(1); mtext(paste("variable", 1:p), 2, 0.5, at = 1:p); abline(v = 0)
	zero <- b[, 1] <= 0 & b[, 2] >= 0; col <- ifelse(zero, GRAY, BLUE)
	segments(b[, 1], 1:p, b[, 2], 1:p, col = col, lwd = 3, lend = 1)
	points(v, 1:p, pch = 21, cex = 1.4, bg = col, col = "white", lwd = 1.8)
})

## --------------------------------------------------------------------- text

tex <- function(formula, display) {
	input <- if (display) paste0("\\[", formula, "\\]") else paste0("$", formula, "$")
	file <- tempfile(); on.exit(unlink(file))
	system2("pandoc", c("-f", "latex", "-t", "html", "--mathml", "-o", file), input = input)
	out <- read(file)
	out <- regmatches(out, regexpr("(?s)<math.*</math>", out, perl = TRUE))
	gsub("(?s)<annotation.*?</annotation>", "", out, perl = TRUE)
}

highlight <- function(code) {
	code <- escape(code)
	code <- gsub('("[^"\n]*")', '<span class="s">\\1</span>', code, perl = TRUE)
	code <- gsub("\\b(function|for|in|if|else)\\b(?=[ (])", '<span class="k">\\1</span>', code, perl = TRUE)
	gsub("(#[^\n]*)", '<span class="c">\\1</span>', code, perl = TRUE)
}

nav <- function(current) {
	item <- function(page, label, name) 
		sprintf('<a href="%s"%s>%s</a>', page, if (name == current) " aria-current=page" else "", label)
	paste0('<nav aria-label="Pages"><a class="name" href="./">tensorMCCA</a>', item("./", "Introduction", "introduction"), 
		item("guide.html", "Guide", "guide"), sprintf('<a href="%s%s">Python version</a><a href="%s">GitHub</a></nav>', 
		PYTHON, if (current == "guide") "guide.html" else "", REPO))
}

expand <- function(text) {
	text <- replace.all(text, "\\{\\{nav:\\w+\\}\\}", function(m) nav(gsub("\\{\\{nav:|\\}\\}", "", m)))
	text <- replace.all(text, "\\{\\{m:.*?\\}\\}(?!\\})", function(m) tex(substr(m, 5, nchar(m) - 2), FALSE))
	replace.all(text, "\\{\\{M:.*?\\}\\}(?!\\})", function(m) tex(substr(m, 5, nchar(m) - 2), TRUE))
}

## Address of a file with a mark of its content, so that browsers do not show an old copy
versioned <- function(file) paste0(file, "?v=", substr(tools::md5sum(file.path("docs", file)), 1, 8))

page <- function(file, title, description, body, scripts) paste0('<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>', title, '</title>
<meta name="description" content="', description, '">
<meta name="author" content="David Degras-Valabregue, Yiming Shen">
<meta property="og:type" content="website">
<meta property="og:title" content="', title, '">
<meta property="og:description" content="', description, '">
<meta property="og:url" content="', SITE, file, '">
<meta property="og:image" content="', SITE, 'share.png">
<meta property="og:image:width" content="1200">
<meta property="og:image:height" content="630">
<meta property="og:image:alt" content="tensorMCCA, by David Degras-Valabregue and Yiming Shen">
<meta name="twitter:card" content="summary_large_image">
<link rel="preload" href="fonts/heros-bold.woff2" as="font" type="font/woff2" crossorigin>
<link rel="icon" href="data:image/svg+xml,%3Csvg xmlns=\'http://www.w3.org/2000/svg\' viewBox=\'0 0 32 32\'%3E%3Crect width=\'32\' height=\'32\' fill=\'%23DCE5E9\'/%3E%3Cg fill=\'%231A5296\'%3E%3Ccircle cx=\'9.5\' cy=\'9.5\' r=\'6.5\'/%3E%3Ccircle cx=\'22.5\' cy=\'22.5\' r=\'6.5\'/%3E%3C/g%3E%3Cg fill=\'%23D64A2B\'%3E%3Ccircle cx=\'22.5\' cy=\'9.5\' r=\'4.5\'/%3E%3Ccircle cx=\'9.5\' cy=\'22.5\' r=\'4.5\'/%3E%3C/g%3E%3C/svg%3E">
<link rel="stylesheet" href="', versioned("style.css"), '">
</head>
<body>
', body, '
<footer class="wrap"><div>', if (!grepl('class="by"', body, fixed = TRUE)) # the cover of the introduction already names the authors
	'<span>David Degras-Valabregue and Yiming Shen, UMass Boston</span>', '<span>GPL-3</span><a href="', PYTHON, '">Python version</a><a href="', REPO, '">Source code</a></div></footer>
', paste0('<script src="', versioned(scripts), '"></script>', collapse = "\n"), '
</body>
</html>')

## Weights and scores of three simulated datasets, fitted by mcca.cov, for the cover
cover.data <- function() {
	set.seed(3)
	r <- seq(-1, 1, length.out = 18); c. <- seq(0, 1, length.out = 28); d <- seq(0, 1, length.out = 13)
	true <- list(
		list(cos(1.1 * pi * (r - 0.15))), 
		list(sin(1.25 * pi * (r + 0.1)) * (1 - 0.35 * r^2), sin(pi * (0.2 + 2.2 * c.)) * (0.6 + 0.4 * c.)), 
		list(cos(2.1 * pi * (r + 0.1)), sin(pi * (0.15 + 1.5 * d)), c(1, 0.62, -0.5)))
	s <- rnorm(80)
	x <- lapply(true, function(v) { a <- outer.prod(v); a <- a / sqrt(sum(a^2)); p <- if (is.null(dim(a))) length(a) else dim(a)
		array(outer(as.vector(a), 5 * (s + 0.25 * rnorm(80))) + 0.45 * rnorm(prod(p) * 80), c(p, 80)) })
	fit <- mcca.cov(x, r = 1)
	vec <- function(z) paste0("[", paste(round(z / max(abs(z)), 3), collapse = ","), "]")
	v <- sapply(1:3, function(i) paste0("[", paste(sapply(fit$v[[i, 1]], vec), collapse = ","), "]"))
	raw <- fit$block.score[, , 1]; score <- apply(raw, 2, function(z) z / max(abs(z)))
	## the individual shown first, its data in the second dataset, and its score
	k <- which.max(apply(score, 1, min)); xk <- x[[2]][, , k] - rowMeans(x[[2]], dims = 2)
	stopifnot(all.equal(sum(xk * outer.prod(fit$v[[2, 1]])), raw[k, 2])); score <- round(score, 3)
	paste0('{"v":[', paste(v, collapse = ","), '],"s":[', paste(apply(score, 1, function(z) 
		paste0("[", paste(z, collapse = ","), "]")), collapse = ","), '],"k":', k - 1, ',"x":[', 
		paste(apply(round(xk / max(abs(xk)), 2), 1, function(z) paste0("[", paste(z, collapse = ","), "]")), collapse = ","), '],"z":', round(raw[k, 2], 2), "}")
}

build.guide <- function(text) {
	e <- new.env(parent = globalenv())
	box <- function(code, out = "") paste0('<div class="code"><button class="copy" type="button">Copy</button><pre>', code, "</pre>", 
		if (nzchar(out)) paste0('<pre class="out">', escape(out), "</pre>"), "</div>")
	run <- function(m) {
		code <- gsub("^\n|\n$", "", sub("(?s)^<r>(.*)</r>$", "\\1", m, perl = TRUE))
		out <- capture.output(for (expr in parse(text = code, keep.source = FALSE)) {
			value <- withVisible(eval(expr, e))
			if (value$visible) print(value$value)
		})
		box(highlight(code), paste(out, collapse = "\n"))
	}
	figure <- function(m) {
		p <- regmatches(m, regexec('(?s)<fig name="(\\w+)" alt="([^"]*)">(.*)</fig>', m, perl = TRUE))[[1]]
		figures[[p[2]]](e)
		if (p[2] == "intervals") {
			b <- e$ci$v[[1, 1]]$percentile; zero <- sum(b[, 1] <= 0 & b[, 2] >= 0)
			barely <- which(apply(abs(b), 1, min) < 0.01)
			p[4] <- sub("{{intervals}}", if (zero == 0) paste0("All six exclude zero", if (length(barely) > 0) 
				paste0(", variable ", paste(barely, collapse = " and "), " only just"), ".") else "Black: the interval excludes zero. Gray: it does not.", p[4], fixed = TRUE)
		}
		sprintf('<figure><div><img src="figures/%s.svg" alt="%s"></div><figcaption>%s</figcaption></figure>', p[2], p[3], p[4])
	}
	text <- replace.all(text, "(?s)<r>.*?</r>|<fig .*?</fig>", function(m) if (startsWith(m, "<r>")) run(m) else figure(m))
	text <- replace.all(text, "(?s)<sh>.*?</sh>", function(m) box(gsub("</?sh>", "", m)))
	heads <- regmatches(text, gregexpr('<section id="\\w+"><h2>.*?</h2>', text, perl = TRUE))[[1]]
	toc <- sub('<section id="(\\w+)"><h2>(.*?)</h2>', '<li><a href="#\\1">\\2</a></li>', heads, perl = TRUE)
	sub("<nav-toc></nav-toc>", paste0('<nav aria-label="Contents" style="display:block;padding:0;font:inherit"><ol>', 
		paste(toc, collapse = ""), "</ol></nav>"), text, fixed = TRUE)
}

dir.create("docs/figures", recursive = TRUE, showWarnings = FALSE)
introduction <- sub("{{field}}", cover.data(), expand(read("site/introduction.html")), fixed = TRUE)
guide <- build.guide(expand(read("site/guide.html")))
write.page(page("", "tensorMCCA", "Multiple canonical correlation analysis for tensor data, in R.", introduction, c("field.js", "works.js")), "docs/index.html")
write.page(page("guide.html", "Guide | tensorMCCA", "How to use tensorMCCA: arrange the data, fit, choose the number of components, read the weights, get confidence intervals.", 
	guide, "guide.js"), "docs/guide.html")
cat("built index.html, guide.html and", length(figures), "figures\n")
