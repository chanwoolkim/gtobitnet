#Tests for the cv.gtobitscad function
library(gtobitnet)

clamp = function(x, lo, hi) pmin(pmax(x, lo), hi)
has_error = function(expr) inherits(tryCatch(expr, error = function(e) e), "error")

set.seed(2022)
n = 300
p = 6
x = matrix(rnorm(n*p), n, p)
ystar = as.vector(0.5 + x%*%c(0.6, -0.5, 0.4, rep(0, p - 3)) + rnorm(n, 0, 0.4))
y1 = pmax(ystar, 0)
y2 = clamp(ystar, 0, 1)

check_cv = function(cv, measure){
    stopifnot(class(cv) == "cv.gtobitscad", cv$type.measure == measure)
    nl = length(cv$lambda)
    stopifnot(length(cv$cvm) == nl, length(cv$cvsd) == nl, all(is.finite(cv$cvm)), all(cv$cvsd >= 0))
    stopifnot(cv$lambda.min %in% cv$lambda, cv$lambda.1se %in% cv$lambda, cv$lambda.1se >= cv$lambda.min)
    invisible(TRUE)
}

#Each loss, with two-sided and one-sided censoring
for(measure in c("mse", "deviance", "mae")){
    check_cv(cv.gtobitscad(x = x, y = y2, left = 0, right = 1, nfolds = 5, nlambda = 20, type.measure = measure), measure)
    check_cv(cv.gtobitscad(x = x, y = y1, nfolds = 5, nlambda = 20, type.measure = measure), measure)
}

#User-provided lambda and tuning parameters
cv = cv.gtobitscad(x = x, y = y2, left = 0, right = 1, a = 3.7, iter = 4, lambda = c(0.2, 0.1, 0.05), nfolds = 5)
check_cv(cv, "mse")
stopifnot(cv$lambda == c(0.2, 0.1, 0.05))

#Data frame and constant column
check_cv(cv.gtobitscad(x = data.frame(x), y = y2, left = 0, right = 1, lambda = c(0.2, 0.1), nfolds = 5), "mse")
check_cv(cv.gtobitscad(x = cbind(1, x), y = y2, left = 0, right = 1, lambda = c(0.2, 0.1), nfolds = 5), "mse")

#Same seed, same result; the selected model beats the null model
set.seed(1); cv_a = cv.gtobitscad(x = x, y = y2, left = 0, right = 1, nfolds = 5, nlambda = 20)
set.seed(1); cv_b = cv.gtobitscad(x = x, y = y2, left = 0, right = 1, nfolds = 5, nlambda = 20)
stopifnot(identical(cv_a$cvm, cv_b$cvm), min(cv_a$cvm) < cv_a$cvm[1])

#User-provided folds
cv_f = cv.gtobitscad(x = x, y = y2, left = 0, right = 1, foldid = rep(1:4, length.out = n), nlambda = 20)
check_cv(cv_f, "mse")

#Argument checks
stopifnot(has_error(cv.gtobitscad(x = x, y = y2, left = 0, right = 1, nfolds = 1)))

#Plot method
pdf(NULL)
plot(cv_a)
invisible(dev.off())
