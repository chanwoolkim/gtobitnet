#Tests for the gtobitscad function
library(gtobitnet)

clamp = function(x, lo, hi) pmin(pmax(x, lo), hi)
has_error = function(expr) inherits(tryCatch(expr, error = function(e) e), "error")

set.seed(2022)
n = 1000
p = 8
x = matrix(rnorm(n*p), n, p)
colnames(x) = paste0("x", 1:p)
ystar = as.vector(0.5 + x%*%c(0.6, -0.5, 0.4, rep(0, p - 3)) + rnorm(n, 0, 0.4))
y1 = pmax(ystar, 0)
y2 = clamp(ystar, 0, 1)

#---- Structure of the fitted object, with one-sided and two-sided censoring ----
ts1 = gtobitscad(x = x, y = y1)
ts2 = gtobitscad(x = x, y = y2, left = 0, right = 1, early.stop = FALSE)
for(ts in list(ts1, ts2)){
    nl = length(ts$lambda)
    stopifnot(class(ts) == "gtobitscad", dim(ts$beta) == c(p, nl), rownames(ts$beta) == colnames(x))
    stopifnot(length(ts$sigma) == nl, all(ts$sigma > 0), all(is.finite(ts$b0)), all(is.finite(ts$dev)))
}
stopifnot(ts1$left == 0, ts1$right == Inf, ts2$left == 0, ts2$right == 1, length(ts2$lambda) == 100)

#User-provided lambda, other tuning parameters, data frame, constant column
ts = gtobitscad(x = x, y = y2, left = 0, right = 1, a = 3.7, iter = 4, lambda = c(0.2, 0.1))
stopifnot(ts$lambda == c(0.2, 0.1), ncol(ts$beta) == 2)
ts_df = gtobitscad(x = data.frame(x), y = y2, left = 0, right = 1, lambda = c(0.2, 0.1))
ts_m = gtobitscad(x = x, y = y2, left = 0, right = 1, lambda = c(0.2, 0.1))
stopifnot(all.equal(unname(ts_df$beta), unname(ts_m$beta)))
ts_const = gtobitscad(x = cbind(1, x), y = y2, left = 0, right = 1, lambda = c(0.2, 0.1))
stopifnot(all(ts_const$beta[1, ] == 0), all.equal(unname(ts_const$beta[-1, ]), unname(ts_m$beta)))

#---- Oracle property: with strong signals and a moderate lambda, the SCAD fit is the
#unpenalized Tobit fit on the true support ----
for(bounds in list(c(0, Inf), c(0, 1))){
    y = if(is.finite(bounds[2])) y2 else y1
    ts = gtobitscad(x = x, y = y, left = bounds[1], right = bounds[2], lambda = 0.1, eps = 1e-12)
    oracle = gtobitnet(x = x[, 1:3], y = y, left = bounds[1], right = bounds[2], lambda1 = 0, eps = 1e-12)
    stopifnot(all(ts$beta[4:p, 1] == 0))
    stopifnot(max(abs(ts$beta[1:3, 1] - oracle$beta[, 1])) < 1e-4, abs(ts$sigma - oracle$sigma) < 1e-4, abs(ts$b0 - oracle$b0) < 1e-4)
}

#At a lambda large enough that the lasso sets every coefficient to zero, so does SCAD
lmax = gtobitnet(x = x, y = y2, left = 0, right = 1)$lambda1[1]
stopifnot(all(abs(gtobitscad(x = x, y = y2, left = 0, right = 1, lambda = 1.01*lmax)$beta) < 1e-8))

#---- Argument checks ----
stopifnot(has_error(gtobitscad(x = x, y = y2, left = 1, right = 0)))
stopifnot(has_error(gtobitscad(x = x, y = y2, left = 0, right = 1, a = 2)))
stopifnot(has_error(gtobitscad(x = x, y = y2, left = 0, right = 1, iter = 1)))

#---- Plot method ----
pdf(NULL)
plot(ts2, label = TRUE)
invisible(dev.off())
