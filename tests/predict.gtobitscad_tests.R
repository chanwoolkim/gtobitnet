#Tests for the predict.gtobitscad function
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
newx = matrix(rnorm(50*p), 50, p)

#---- Two-sided censoring ----
ts = gtobitscad(x = x, y = y2, left = 0, right = 1)
nl = length(ts$lambda)
index = newx%*%ts$beta + matrix(ts$b0, nrow = 50, ncol = nl, byrow = TRUE)
stopifnot(all.equal(predict(ts, newx = newx, type = "uncensored"), index))
stopifnot(all.equal(predict(ts, newx = newx), pmin(pmax(index, 0), 1)))
res = predict(ts, newx = newx, type = "response")
s = ts$sigma[nl]
a = (0 - index[, nl])/s
b = (1 - index[, nl])/s
stopifnot(all.equal(res[, nl], (1 - pnorm(b)) + index[, nl]*(pnorm(b) - pnorm(a)) + s*(dnorm(a) - dnorm(b))))
stopifnot(dim(predict(ts, newx = newx[1, ])) == c(1, nl))

#Refitting at new lambda values
pr = predict(ts, newx = newx, lambda = c(0.2, 0.1))
direct = predict(gtobitscad(x = x, y = y2, left = 0, right = 1, lambda = c(0.2, 0.1)), newx = newx)
stopifnot(dim(pr) == c(50, 2), all.equal(pr, direct))

#---- One-sided censoring ----
ts = gtobitscad(x = x, y = y1)
nl = length(ts$lambda)
index = newx%*%ts$beta + matrix(ts$b0, nrow = 50, ncol = nl, byrow = TRUE)
stopifnot(all.equal(predict(ts, newx = newx), pmax(index, 0)))
z = index[, nl]/ts$sigma[nl]
stopifnot(all.equal(predict(ts, newx = newx, type = "response")[, nl], index[, nl]*pnorm(z) + ts$sigma[nl]*dnorm(z)))

#---- Argument checks ----
stopifnot(has_error(predict(ts)))
stopifnot(has_error(predict(ts, newx = newx[, -1])))
