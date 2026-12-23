# Fixes in 1.3.1: covariate labels, `exclude`, group order, and method = "elnet" with one covariate or
# a negative estimate.

make_label_data <- function(nms) {
	set.seed(1)
	n <- 400
	a <- rnorm(n); b <- rnorm(n); cc <- rnorm(n)
	treat <- rbinom(n, 1, plogis(0.4 * a - 0.3 * b - 0.4))
	Y <- a + b + rnorm(n)
	setNames(data.frame(treat, a, b, cc, Y), c("treat", nms, "Y"))
}

test_that("covariates named like the internal names keep their own labels", {
	dat <- make_label_data(c("X2", "X3", "X4"))
	fit <- hbal(Treat = "treat", X = c("X2", "X3"), Y = "Y",
				data = dat[, c("treat", "X2", "X3", "Y")], print.level = -1)
	expect_identical(rownames(fit$bal.tab), c("X2", "X3"))
	expect_identical(colnames(fit$mat), c("X2.1", "X3.2"))
	expect_identical(names(fit$term.penalty), c("X2.1", "X3.2"))

	fit2 <- hbal(Treat = "treat", X = c("X2", "X3"), Y = "Y",
				 data = dat[, c("treat", "X2", "X3", "Y")],
				 expand.degree = 2, print.level = -1)
	expect_identical(rownames(fit2$bal.tab),
					 c("X2", "X3", "X2.X2", "X3.X3", "X2.X3"))
	expect_equal(unname(fit2$mat[, "X2.X3.5"]), dat$X2 * dat$X3)
})

test_that("labels are cut to five characters, and a dot in a name is kept", {
	dat <- make_label_data(c("a.b", "longname", "z"))
	fit <- hbal(Treat = "treat", X = c("a.b", "longname"), Y = "Y", data = dat,
				expand.degree = 2, print.level = -1)
	expect_identical(rownames(fit$bal.tab),
					 c("a.b", "longn", "a.b.a.b", "longn.longn", "a.b.longn"))
})

test_that("expanding a single covariate names its squared term", {
	dat <- make_label_data(c("aa", "bb", "cc"))
	fit <- hbal(Treat = "treat", X = c("aa", "bb", "cc"), Y = "Y", data = dat,
				expand.degree = 2, X.expand = "cc", print.level = -1)
	expect_identical(rownames(fit$bal.tab), c("aa", "bb", "cc", "cc.cc"))
	expect_equal(unname(fit$mat[, "cc.cc.4"]), dat$cc^2)
	# The unnamed column became ".4" and broke the regression formula.
	expect_equal(dim(att(fit, method = "lm_robust")), c(1L, 7L))
	expect_equal(dim(att(fit, method = "lm_lin")), c(1L, 7L))
})

test_that("exclude follows the names in X", {
	terms <- function(nms, exclude, ...) {
		fit <- hbal(Treat = "treat", X = nms, Y = "Y", data = make_label_data(nms),
					expand.degree = 2, exclude = exclude, print.level = -1, ...)
		rownames(fit$bal.tab)
	}
	expect_false("aa.bb" %in% terms(c("aa", "bb", "cc"), list(c("bb", "aa"))))
	# Names that look like the internal ones, in another order: only X2.X3 goes.
	expect_identical(terms(c("X2", "X3", "X1"), list(c("X2", "X3"))),
					 c("X2", "X3", "X1", "X2.X2", "X3.X3", "X1.X1", "X2.X1", "X3.X1"))
	expect_warning(kept <- terms(c("aa", "bb", "cc"), list(c("aa", "zz"), "bb")),
				   "ignored: aa x zz, bb")
	expect_length(kept, 9)
	expect_warning(terms(c("aa", "bb", "cc"), list(c("aa", "aa", "bb"))), "ignored")
	# A factor must be read by its labels, not by its codes.
	expect_false("bb.cc" %in% terms(c("aa", "bb", "cc"), list(factor(c("bb", "cc")))))
})

test_that("excluding X1 does not touch X10", {
	set.seed(4)
	n <- 500
	dat <- as.data.frame(matrix(rnorm(n * 10), n, dimnames = list(NULL, paste0("v", 1:10))))
	dat$treat <- rbinom(n, 1, plogis(0.4 * dat$v1 - 0.8))
	dat$Y <- dat$v1 + rnorm(n)
	fit <- hbal(Treat = "treat", X = paste0("v", 1:10), Y = "Y", data = dat,
				expand.degree = 2, exclude = list(c("v1", "v2")),
				group.alpha = c(0, 100, 100), print.level = -1)
	expect_length(rownames(fit$bal.tab), 64)
	expect_false("v1.v2" %in% rownames(fit$bal.tab))
	expect_true("v2.v10" %in% rownames(fit$bal.tab))
})

test_that("groups keep the column order when a degree-3 term is dropped", {
	dat <- make_label_data(c("aa", "bb", "z"))
	set.seed(2)
	dat$z <- 1 + rbinom(nrow(dat), 1, 0.5) # z^2 is collinear with z
	pen <- c(0, 1, 2, 3, 4, 5)
	fit <- suppressMessages(hbal(Treat = "treat", X = c("aa", "bb", "z"), Y = "Y",
		data = dat, expand.degree = 3, group.alpha = pen, print.level = -1))
	expect_identical(names(fit$grouping),
		c("linear", "two-way", "squared", "three-way", "squared*linear", "cubic"))
	expect_equal(unname(fit$grouping), c(3, 3, 2, 1, 4, 2))
	pen_of <- setNames(fit$term.penalty, rownames(fit$bal.tab))
	expect_equal(unname(pen_of[c("z", "aa.z", "bb.bb", "aa.bb.z", "aa.aa.z", "bb.bb.bb")]), pen)
})

test_that("elnet works with one covariate", {
	dat <- make_label_data(c("aa", "bb", "cc"))
	fit <- hbal(Treat = "treat", X = "aa", Y = "Y", data = dat,
				print.level = -1)
	set.seed(1)
	out <- att(fit, method = "elnet")
	expect_equal(dim(out), c(1L, 7L))
	expect_true(all(is.finite(unlist(out))))
	# aa is exactly balanced, so an outcome model linear in aa cannot move the
	# estimate away from the weighted difference in means.
	expect_equal(out$Estimate, att(fit, dr = FALSE)$Estimate, tolerance = 1e-3)
	# Two fits, each with an intercept and one slope; the padding is not counted.
	expect_equal(out$DF, nrow(dat) - 4)
})

test_that("elnet's p-value is two-sided and does not depend on the sign", {
	dat <- make_label_data(c("aa", "bb", "cc"))
	dat$neg <- -dat$Y
	p <- lapply(c("Y", "neg"), function(y) {
		fit <- hbal(Treat = "treat", X = c("aa", "bb"), Y = y, data = dat,
					print.level = -1)
		set.seed(1)
		att(fit, method = "elnet")
	})
	expect_equal(p[[1]]$Estimate, -p[[2]]$Estimate, tolerance = 1e-6)
	for (o in p) {
		expect_equal(o[["Pr(>|t|)"]],
					 2 * stats::pt(-abs(o[["t value"]]), o[["DF"]]))
	}
	expect_equal(p[[1]][["Pr(>|t|)"]], p[[2]][["Pr(>|t|)"]], tolerance = 1e-6)
})
