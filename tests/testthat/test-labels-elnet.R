# Fixes in 1.3.1: covariate labels, and method = "elnet" with one covariate or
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
