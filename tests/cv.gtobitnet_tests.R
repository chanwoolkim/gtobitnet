#Tests for the cv.gtobitnet function
library(gtobitnet)

clamp = function(x, lo, hi) pmin(pmax(x, lo), hi)
has_error = function(expr) inherits(tryCatch(expr, error = function(e) e), "error")

set.seed(2022)
n = 300
p = 8
x = vapply(1:p, function(i) rnorm(n, mean = 1, sd = 1.5), FUN.VALUE = numeric(n) )
ystar = as.vector(0.4 + x%*%c(0.2, -0.15, 0.1, rep(0, p - 3)) + rnorm(n, 0, 0.5))
y1 = pmax(ystar, 0)
y2 = clamp(ystar, 0, 1)

check_cv = function(cv, measure){
    stopifnot(class(cv) == "cv.gtobitnet", cv$type.measure == measure)
    nl = length(cv$lambda1)
    stopifnot(length(cv$cvm) == nl, length(cv$cvsd) == nl, all(is.finite(cv$cvm)), all(cv$cvsd >= 0))
    stopifnot(cv$lambda1.min %in% cv$lambda1, cv$lambda1.1se %in% cv$lambda1, cv$lambda1.1se >= cv$lambda1.min)
    stopifnot(cv$lambda1.min == cv$lambda1[which.min(cv$cvm)])
    invisible(TRUE)
}

#---- Each loss, with two-sided and one-sided censoring ----
for(measure in c("mse", "deviance", "mae")){
    check_cv(cv.gtobitnet(x = x, y = y2, left = 0, right = 1, nfolds = 5, type.measure = measure), measure)
    check_cv(cv.gtobitnet(x = x, y = y1, nfolds = 5, type.measure = measure), measure)
}

#User-provided lambda1, and arguments passed on to gtobitnet
cv = cv.gtobitnet(x = x, y = y2, left = 0, right = 1, lambda1 = c(0.2, 0.1, 0.05), lambda2 = 0.1, nfolds = 5)
check_cv(cv, "mse")
stopifnot(cv$lambda1 == c(0.2, 0.1, 0.05), cv$lambda2 == 0.1)
check_cv(cv.gtobitnet(x = x, y = y2, left = 0, right = 1, pf1 = c(0, 0, rep(1, p - 2)), early.stop = FALSE, nfolds = 5), "mse")

#Works when x is a data frame and when x has a constant column
check_cv(cv.gtobitnet(x = data.frame(x), y = y2, left = 0, right = 1, nfolds = 5), "mse")
check_cv(cv.gtobitnet(x = cbind(1, x), y = y2, left = 0, right = 1, nfolds = 5), "mse")

#Same seed, same result
set.seed(1); cv_a = cv.gtobitnet(x = x, y = y2, left = 0, right = 1, nfolds = 5)
set.seed(1); cv_b = cv.gtobitnet(x = x, y = y2, left = 0, right = 1, nfolds = 5)
stopifnot(identical(cv_a$cvm, cv_b$cvm))

#With a strong signal, the selected model predicts better than the null model
stopifnot(min(cv_a$cvm) < cv_a$cvm[1])

#Responses beyond the bounds are scored at the bounds: same result as with a clamped response
set.seed(1); cv_raw = suppressWarnings(cv.gtobitnet(x = x, y = ystar, left = 0, right = 1, nfolds = 5))
stopifnot(all.equal(cv_raw$cvm, cv_a$cvm), cv_raw$lambda1.min == cv_a$lambda1.min)
set.seed(1); cv_raw = suppressWarnings(cv.gtobitnet(x = x, y = ystar, left = 0, right = 1, nfolds = 5, type.measure = "mae"))
set.seed(1); cv_cl = cv.gtobitnet(x = x, y = y2, left = 0, right = 1, nfolds = 5, type.measure = "mae")
stopifnot(all.equal(cv_raw$cvm, cv_cl$cvm))

#---- Folds are stratified by censoring status and partition the sample ----
status = gtobitnet:::censor_status(y2, 0, 1)
stopifnot(all(table(status) > 10))
folds = gtobitnet:::censor_folds(status, 5)
stopifnot(length(folds) == 5, identical(sort(unlist(folds)), 1:n))
counts = vapply(folds, function(f) tabulate(status[f] + 1, 3), numeric(3))
stopifnot(all(apply(counts, 1, function(v) max(v) - min(v)) < 5))

#A censoring group smaller than the number of folds
status_small = c(rep(0L, 50), rep(1L, 20), rep(2L, 3))
folds = gtobitnet:::censor_folds(status_small, 10)
stopifnot(identical(sort(unlist(folds)), 1:73))

#---- User-provided folds ----
foldid = rep(1:4, length.out = n)
cv_f = cv.gtobitnet(x = x, y = y2, left = 0, right = 1, foldid = foldid)
check_cv(cv_f, "mse")
#The result does not depend on the random number stream, and matches a direct computation
set.seed(99); cv_f2 = cv.gtobitnet(x = x, y = y2, left = 0, right = 1, foldid = foldid)
stopifnot(identical(cv_f$cvm, cv_f2$cvm))
err = vapply(1:4, function(k){
    fit = gtobitnet(x = x[foldid != k, ], y = y2[foldid != k], left = 0, right = 1, lambda1 = cv_f$lambda1, early.stop = FALSE)
    colMeans((y2[foldid == k] - predict(fit, newx = x[foldid == k, ]))^2)
}, numeric(length(cv_f$lambda1)))
stopifnot(all.equal(cv_f$cvm, rowMeans(err)))
#With every row duplicated, default folds put copies on both sides of the split and understate
#the error of the least-penalized model; folds that keep the copies together do not
set.seed(7)
xs = x[1:60, ]; ys = y2[1:60]
xd = rbind(xs, xs); yd = c(ys, ys)
cv_leak = cv.gtobitnet(x = xd, y = yd, left = 0, right = 1, nfolds = 5, lambda1 = c(0.5, 1e-4))
cv_group = cv.gtobitnet(x = xd, y = yd, left = 0, right = 1, foldid = rep(rep(1:5, length.out = 60), 2), lambda1 = c(0.5, 1e-4))
stopifnot(cv_leak$cvm[2] < cv_group$cvm[2])
stopifnot(has_error(cv.gtobitnet(x = x, y = y2, left = 0, right = 1, foldid = rep(1, n))))
stopifnot(has_error(cv.gtobitnet(x = x, y = y2, left = 0, right = 1, foldid = 1:5)))

#---- Argument checks ----
stopifnot(has_error(cv.gtobitnet(x = x, y = y2, left = 0, right = 1, nfolds = 1)))
stopifnot(has_error(cv.gtobitnet(x = x, y = y2, left = 0, right = 1, nfolds = n + 1)))
stopifnot(has_error(cv.gtobitnet(x = x, y = y2, left = 0, right = 1, type.measure = "auc")))

#---- Plot method ----
pdf(NULL)
plot(cv_a)
invisible(dev.off())
