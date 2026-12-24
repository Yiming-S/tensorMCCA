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
INK <- "#141414"; GROUND <- "#F2C230"; GRAY <- "#A9A9A2"
REPO <- "https://github.com/Yiming-S/tensorMCCA"
PYTHON <- "https://yiming-s.github.io/tensorMCCA-py/"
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
sign.color <- function(z) ifelse(z >= 0, INK, "white")

figures <- list(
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
		points(test$objective[l], l, pch = 21, cex = 1.7, bg = INK, col = "white", lwd = 1.8)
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
	rect(x - 0.31 * cell, ty, x + 0.31 * cell, ty + cols * h, col = sign.color(cols), border = INK, lwd = 1)
	segments(left, ty, left + m * cell, ty)
	tx <- left - 0.1 - 0.375; h <- 0.375 / lim
	rect(tx, y - 0.31 * cell, tx + rows * h, y + 0.31 * cell, col = sign.color(rows), border = INK, lwd = 1)
	segments(tx, 0.12, tx, y0)
	text(left - 1, 0.12 + n * cell / 2, "rows", adj = c(1, 0.5), cex = 1.05)
	text(left + m * cell + 0.15, ty, "columns", adj = c(0, 0.5), cex = 1.05)
},
scores = function(e) {
	s <- e$fit$block.score[, , 1]; lim <- ceiling(max(abs(s)))
	device("scores", 7.2, 2.55); on.exit(dev.off())
	par(mfrow = c(1, 3), mar = c(3.2, 3.4, 1.6, 0.6), pty = "s", cex = 1, bty = "l")
	for (ij in list(c(1, 2), c(1, 3), c(2, 3))) {
		plot(s[, ij[1]], s[, ij[2]], pch = 21, bg = INK, col = "white", cex = 0.8, lwd = 0.5, 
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
	zero <- b[, 1] <= 0 & b[, 2] >= 0; col <- ifelse(zero, GRAY, INK)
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

page <- function(title, description, body, script) paste0('<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>', title, '</title>
<meta name="description" content="', description, '">
<meta name="author" content="David Degras-Valabregue, Yiming Shen">
<link rel="icon" href="data:image/svg+xml,%3Csvg xmlns=\'http://www.w3.org/2000/svg\' viewBox=\'0 0 32 32\'%3E%3Crect width=\'32\' height=\'32\' fill=\'%23F2C230\'/%3E%3Ccircle cx=\'10\' cy=\'10\' r=\'6\'/%3E%3Ccircle cx=\'23\' cy=\'23\' r=\'6\'/%3E%3Ccircle cx=\'23\' cy=\'10\' r=\'4\' fill=\'%23fff\'/%3E%3Ccircle cx=\'10\' cy=\'23\' r=\'4\' fill=\'%23fff\'/%3E%3C/svg%3E">
<link rel="stylesheet" href="style.css">
</head>
<body>
', body, '
<footer class="wrap"><div><span>David Degras-Valabregue and Yiming Shen, UMass Boston</span><span>GPL-3</span><a href="', PYTHON, '">Python version</a><a href="', REPO, '">Source code</a></div></footer>
<script src="', script, '"></script>
</body>
</html>')

## Rank-1 weights fitted to simulated data, for the pattern of the introduction
hero.examples <- function() {
	r <- seq(-1, 1, length.out = 25); c. <- seq(0, 1, length.out = 28)
	true <- list(
		list(cos(2.3 * pi * (r + 0.12)) * exp(-0.5 * r^2), sin(2 * pi * (0.6 * c. + 1.5 * c.^2)) * (0.45 + 0.55 * sin(pi * c.))), 
		list(sin(1.25 * pi * (r + 0.1)) * (1 - 0.35 * r^2), sin(pi * (0.25 + 1.6 * c.))), 
		list(exp(-6 * (r + 0.25)^2) - 0.75 * exp(-14 * (r - 0.55)^2), sin(9 * pi * c.) * exp(-2.2 * c.)))
	set.seed(4); s <- rnorm(120)
	x <- lapply(true, function(v) { a <- outer.prod(v)
		outer(a / sqrt(sum(a^2)), 5 * (s + 0.3 * rnorm(120))) + array(0.5 * rnorm(25 * 28 * 120), c(25, 28, 120)) })
	fit <- mcca.cov(x, r = 1)
	json <- sapply(1:3, function(i) { v <- lapply(fit$v[[i, 1]], function(z) paste(round(z / max(abs(z)), 3), collapse = ","))
		sprintf('{"u":[%s],"w":[%s]}', v[[1]], v[[2]]) })
	paste0("[", paste(json, collapse = ","), "]")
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
introduction <- sub("{{field}}", hero.examples(), expand(read("site/introduction.html")), fixed = TRUE)
guide <- build.guide(expand(read("site/guide.html")))
write.page(page("tensorMCCA", "Multiple canonical correlation analysis for tensor data, in R.", introduction, "field.js"), "docs/index.html")
write.page(page("Guide | tensorMCCA", "How to use tensorMCCA: arrange the data, fit, choose the number of components, read the weights, get confidence intervals.", 
	guide, "guide.js"), "docs/guide.html")
cat("built index.html, guide.html and", length(figures), "figures\n")
