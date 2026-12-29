#Tests for the predict.gtobitnet function
library(gtobitnet)

clamp = function(x, lo, hi) pmin(pmax(x, lo), hi)
has_error = function(expr) inherits(tryCatch(expr, error = function(e) e), "error")

set.seed(2022)
n = 300
p = 6
x = vapply(1:p, function(i) rnorm(n, mean = 1, sd = 1.5), FUN.VALUE = numeric(n) )
ystar = as.vector(0.4 + x%*%c(0.2, -0.15, 0.1, rep(0, p - 3)) + rnorm(n, 0, 0.5))
y1 = pmax(ystar, 0)
y2 = clamp(ystar, 0, 1)
newx = vapply(1:p, function(i) rnorm(50, mean = 1, sd = 1.5), FUN.VALUE = numeric(50) )

#---- Two-sided censoring ----
tn = gtobitnet(x = x, y = y2, left = 0, right = 1, early.stop = FALSE)
nl = length(tn$lambda1)
index = newx%*%tn$beta + matrix(tn$b0, nrow = 50, ncol = nl, byrow = TRUE)

unc = predict(tn, newx = newx, type = "uncensored")
cen = predict(tn, newx = newx)
res = predict(tn, newx = newx, type = "response")
stopifnot(dim(unc) == c(50, nl), dim(cen) == c(50, nl), dim(res) == c(50, nl))
stopifnot(all.equal(unc, index))
stopifnot(all.equal(cen, pmin(pmax(index, 0), 1)), min(cen) >= 0, max(cen) <= 1)
stopifnot(any(unc < 0), any(unc > 1))
stopifnot(all(res > 0), all(res < 1))

#The response prediction is the mean of the censored outcome: compare with the formula and with simulation
l = 60
s = tn$sigma[l]
a = (0 - index[, l])/s
b = (1 - index[, l])/s
formula_mean = (1 - pnorm(b)) + index[, l]*(pnorm(b) - pnorm(a)) + s*(dnorm(a) - dnorm(b))
stopifnot(all.equal(res[, l], formula_mean))
sim_mean = vapply(1:5, function(i) mean(clamp(index[i, l] + s*rnorm(2e5), 0, 1)), numeric(1))
stopifnot(max(abs(res[1:5, l] - sim_mean)) < 5e-3)

#A single row of new data
stopifnot(dim(predict(tn, newx = newx[1, ])) == c(1, nl))

#Refitting at new lambda1 values
pr = predict(tn, newx = newx, lambda1 = c(0.1, 0.05, 0.01))
direct = predict(gtobitnet(x = x, y = y2, left = 0, right = 1, lambda1 = c(0.1, 0.05, 0.01)), newx = newx)
stopifnot(dim(pr) == c(50, 3), all.equal(pr, direct))

#The refit works when predict is called from inside a function
f = function(){
    xx = x[1:200, ]
    yy = y2[1:200]
    fit = gtobitnet(x = xx, y = yy, left = 0, right = 1)
    predict(fit, newx = newx, lambda1 = 0.05, type = "response")
}
stopifnot(dim(f()) == c(50, 1))

#---- One-sided censoring ----
tn = gtobitnet(x = x, y = y1, left = 0)
nl = length(tn$lambda1)
index = newx%*%tn$beta + matrix(tn$b0, nrow = 50, ncol = nl, byrow = TRUE)
stopifnot(all.equal(predict(tn, newx = newx), pmax(index, 0)))
res = predict(tn, newx = newx, type = "response")
l = nl
z = index[, l]/tn$sigma[l]
stopifnot(all.equal(res[, l], index[, l]*pnorm(z) + tn$sigma[l]*dnorm(z)))
stopifnot(all(res >= predict(tn, newx = newx)))

#Left bound away from 0
tn = gtobitnet(x = x, y = pmax(ystar, 0.3), left = 0.3)
stopifnot(min(predict(tn, newx = newx)) >= 0.3, all(predict(tn, newx = newx, type = "response") > 0.3))

#---- Argument checks ----
stopifnot(has_error(predict(tn)))
stopifnot(has_error(predict(tn, newx = newx[, -1])))
stopifnot(has_error(predict(tn, newx = newx, type = "mean")))
