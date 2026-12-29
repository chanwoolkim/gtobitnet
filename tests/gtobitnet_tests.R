#Tests for the gtobitnet function
library(gtobitnet)

clamp = function(x, lo, hi) pmin(pmax(x, lo), hi)
has_error = function(expr) inherits(tryCatch(expr, error = function(e) e), "error")
n_warnings = function(expr){
    k = 0
    withCallingHandlers(expr, warning = function(w){ k <<- k + 1; invokeRestart("muffleWarning") })
    k
}

#Derivative of the negative log likelihood of each observation with respect to its
#linear index (in units of sigma), written independently of the package code
score_index = function(x, y, left, right, b0, beta, sigma){
    g = 1/sigma
    r = as.vector(g*(b0 + x%*%beta - left))
    out = -(g*(y - left) - r)
    lc = y <= left
    rc = y >= right
    out[lc] = exp(dnorm(-r[lc], log = TRUE) - pnorm(-r[lc], log.p = TRUE))
    z = r[rc] - g*(right - left)
    out[rc] = -exp(dnorm(z, log = TRUE) - pnorm(z, log.p = TRUE))
    out
}

#Largest violation of the optimality conditions on the scale of the standardized predictors
kkt_violation = function(x, y, left, right, fit, l, pf1 = rep(1, ncol(x)), pf2 = rep(1, ncol(x))){
    xs = scale(x)
    d = score_index(x, y, left, right, fit$b0[l], fit$beta[, l], fit$sigma[l])
    grad = colMeans(xs*d)
    delta = fit$beta[, l]*attr(xs, "scaled:scale")/fit$sigma[l]
    l1 = fit$lambda1[l]*pf1
    l2 = fit$lambda2*pf2
    active = delta != 0
    max(abs(mean(d)),
        abs(grad[active] + l2[active]*delta[active] + l1[active]*sign(delta[active])),
        pmax(abs(grad[!active]) - l1[!active], 0))
}

#Unpenalized Tobit maximum likelihood estimates from a general-purpose optimizer
tobit_mle = function(x, y, left, right){
    negll = function(par){
        mu = par[1] + x%*%par[2:(ncol(x) + 1)]
        s = exp(par[ncol(x) + 2])
        ll = dnorm(y, mu, s, log = TRUE)
        ll[y <= left] = pnorm((left - mu[y <= left])/s, log.p = TRUE)
        ll[y >= right] = pnorm((right - mu[y >= right])/s, lower.tail = FALSE, log.p = TRUE)
        -sum(ll)
    }
    start = c(coef(lm(y ~ x)), log(sd(y)))
    o = optim(start, negll, method = "BFGS", control = list(reltol = 1e-15, maxit = 5000))
    c(o$par[1:(ncol(x) + 1)], exp(o$par[ncol(x) + 2]))
}

set.seed(2022)
n = 400
p = 8
x = vapply(1:p, function(i) rnorm(n, mean = 1, sd = 1.5), FUN.VALUE = numeric(n) )
colnames(x) = paste0("x", 1:p)
ystar = as.vector(0.4 + x%*%c(0.2, -0.15, 0.1, rep(0, p - 3)) + rnorm(n, 0, 0.5))
y1 = pmax(ystar, 0)          #left censored at 0
y2 = clamp(ystar, 0, 1)      #censored at 0 and 1

#---- Structure of the fitted object ----
#One-sided censoring is the default (right = Inf)
tn = gtobitnet(x = x, y = y1, lambda1 = 0.05)
stopifnot(class(tn) == "gtobitnet")
stopifnot(all(c("call", "sigma", "b0", "beta", "c", "left", "right", "lambda1", "lambda2", "dev", "nulldev", "converged") %in% names(tn)))
stopifnot(length(tn$sigma) == 1, tn$sigma > 0, is.finite(tn$b0), all(is.finite(tn$beta)))
stopifnot(dim(tn$beta) == c(p, 1), rownames(tn$beta) == colnames(x))
stopifnot(tn$lambda1 == 0.05, tn$lambda2 == 0, tn$left == 0, tn$right == Inf, tn$c == 0, tn$converged)

#Two-sided censoring, with an automatically generated lambda1 path
tn = gtobitnet(x = x, y = y2, left = 0, right = 1, early.stop = FALSE)
stopifnot(length(tn$lambda1) == 100, all(diff(tn$lambda1) < 0), ncol(tn$beta) == 100)
stopifnot(tn$left == 0, tn$right == 1, all(tn$converged), all(tn$sigma > 0))
stopifnot(all(diff(tn$dev) < 1e-6), all(tn$dev <= tn$nulldev + 1e-6))

#Works when x is a data frame, and when x has a constant column
tn_df = gtobitnet(x = data.frame(x), y = y2, right = 1, lambda1 = 0.05)
tn_m = gtobitnet(x = x, y = y2, right = 1, lambda1 = 0.05)
stopifnot(all.equal(unname(tn_df$beta), unname(tn_m$beta)))
tn_const = gtobitnet(x = cbind(1, x), y = y2, right = 1, lambda1 = 0.05)
stopifnot(tn_const$beta[1, 1] == 0, all.equal(unname(tn_const$beta[-1, , drop = FALSE]), unname(tn_m$beta)))

#---- Argument checks ----
stopifnot(has_error(gtobitnet(x = x, y = y2, left = 1, right = 0)))
stopifnot(has_error(gtobitnet(x = x, y = y2, left = 0, right = 0)))
stopifnot(has_error(gtobitnet(x = x, y = y2, left = -Inf, right = 1)))
stopifnot(has_error(gtobitnet(x = x, y = y2, right = NA_real_)))
stopifnot(has_error(gtobitnet(x = x, y = y2, right = 1, pf1 = rep(-1, p))))
stopifnot(has_error(gtobitnet(x = x[, 1, drop = FALSE], y = y2, right = 1)))
stopifnot(has_error(gtobitnet(x = x, y = y2[-1], right = 1)))
#No observation strictly between the bounds: sigma is not identified
stopifnot(has_error(gtobitnet(x = x, y = as.numeric(ystar > 0.4), left = 0, right = 1)))
#Observations beyond the bounds are treated as censored, with a warning
stopifnot(n_warnings(gtobitnet(x = x, y = ystar, left = 0, right = 1, lambda1 = 0.05)) == 1)
stopifnot(all.equal(suppressWarnings(gtobitnet(x = x, y = ystar, left = 0, right = 1, lambda1 = 0.05))$beta, tn_m$beta))
stopifnot(n_warnings(gtobitnet(x = x, y = y2, left = 0, right = 1, lambda1 = 0.05)) == 0)

#---- Without a penalty, the fit is the Tobit maximum likelihood estimate ----
check_mle = function(y, left, right, standardize = TRUE, tol = 1e-4){
    tn = gtobitnet(x = x, y = y, left = left, right = right, lambda1 = 0, eps = 1e-14, standardize = standardize)
    stopifnot(tn$converged)
    est = c(tn$b0, tn$beta, tn$sigma)
    ref = tobit_mle(x, y, left, right)
    stopifnot(max(abs(est - ref)) < tol)
    if(requireNamespace("AER", quietly = TRUE)){
        m = AER::tobit(y ~ x, left = left, right = right)
        stopifnot(max(abs(est - c(coef(m), m$scale))) < 1e-5)
    }
    invisible(TRUE)
}
check_mle(y1, 0, Inf)
check_mle(y2, 0, 1)
check_mle(y2, 0, 1, standardize = FALSE)
check_mle(clamp(3*ystar + 2, 2.5, 4), 2.5, 4)           #bounds away from 0
check_mle(clamp(ystar, 0.3, 0.5), 0.3, 0.5)             #heavy censoring on both sides
check_mle(clamp(100*ystar, 0, 100), 0, 100, tol = 1e-2) #response on a different scale

#The default tolerance is close to the tight one
tn_def = gtobitnet(x = x, y = y2, right = 1, lambda1 = 0)
tn_tight = gtobitnet(x = x, y = y2, right = 1, lambda1 = 0, eps = 1e-14)
stopifnot(max(abs(tn_def$beta - tn_tight$beta)) < 1e-3, abs(tn_def$sigma - tn_tight$sigma) < 1e-3)

#Response far from the left bound relative to sigma: the fit must still reach the optimum.
#With almost no censoring the estimates are those of least squares.
set.seed(5)
yfar = clamp(500 + as.vector(x%*%c(0.5, -0.3, rep(0, p - 2))) + rnorm(n), 0, 1000)
tn_far = gtobitnet(x = x, y = yfar, left = 0, right = 1000, lambda1 = 0)
ols = lm(yfar ~ x)
stopifnot(tn_far$converged, max(abs(c(tn_far$b0, tn_far$beta) - coef(ols))) < 1e-3)
stopifnot(abs(tn_far$sigma - sqrt(mean(resid(ols)^2))) < 1e-3)

#---- With a penalty, the optimality (KKT) conditions hold ----
tn = gtobitnet(x = x, y = y2, left = 0, right = 1, early.stop = FALSE, eps = 1e-14)
stopifnot(all(tn$converged))
stopifnot(max(vapply(c(1, 25, 50, 75, 100), function(l) kkt_violation(x, y2, 0, 1, tn, l), numeric(1))) < 1e-6)

#One-sided censoring
tn = gtobitnet(x = x, y = y1, early.stop = FALSE, eps = 1e-14)
stopifnot(max(vapply(c(1, 50, 100), function(l) kkt_violation(x, y1, 0, Inf, tn, l), numeric(1))) < 1e-6)

#Elastic net with unequal penalty factors, some of them zero
pf1 = c(0, 0, rep(1, p - 4), 2, 0.5)
pf2 = seq(0.5, 2, length.out = p)
tn = gtobitnet(x = x, y = y2, left = 0, right = 1, lambda1 = c(0.1, 0.02), lambda2 = 0.1, pf1 = pf1, pf2 = pf2, eps = 1e-14)
stopifnot(max(vapply(1:2, function(l) kkt_violation(x, y2, 0, 1, tn, l, pf1, pf2), numeric(1))) < 1e-6)
stopifnot(all(tn$beta[1:2, ] != 0))   #unpenalized predictors stay in the model

#---- The lambda1 path starts where the first penalized coefficient enters ----
is_zero = function(b) all(abs(b) < 1e-8)
tn = gtobitnet(x = x, y = y2, left = 0, right = 1, eps = 1e-14)
stopifnot(is_zero(tn$beta[, 1]))
stopifnot(!is_zero(gtobitnet(x = x, y = y2, left = 0, right = 1, lambda1 = 0.9*tn$lambda1[1], eps = 1e-14)$beta))
stopifnot(all.equal(min(tn$lambda1)/max(tn$lambda1), 0.01) || length(tn$lambda1) < 100)

#With unpenalized predictors, the path is computed from the model that includes them
pf1 = c(0, 0, rep(1, p - 2))
tn = gtobitnet(x = x, y = y2, left = 0, right = 1, pf1 = pf1, eps = 1e-14)
stopifnot(is_zero(tn$beta[-(1:2), 1]), all(tn$beta[1:2, 1] != 0))
tn9 = gtobitnet(x = x, y = y2, left = 0, right = 1, pf1 = pf1, lambda1 = 0.9*tn$lambda1[1], eps = 1e-14)
stopifnot(!is_zero(tn9$beta[-(1:2), 1]))
#Scaling the penalty factors scales the path
tn_half = gtobitnet(x = x, y = y2, left = 0, right = 1, pf1 = pf1/2, eps = 1e-14)
stopifnot(all.equal(tn_half$lambda1[1], 2*tn$lambda1[1], tolerance = 1e-6))

#Nothing penalized: a single unpenalized fit
tn0 = gtobitnet(x = x, y = y2, left = 0, right = 1, pf1 = rep(0, p))
stopifnot(length(tn0$lambda1) == 1, tn0$lambda1 == 0)
stopifnot(max(abs(c(tn0$b0, tn0$beta, tn0$sigma) - tobit_mle(x, y2, 0, 1))) < 1e-3)

#---- A fit at a single lambda1 agrees with the same lambda1 on the path ----
tn = gtobitnet(x = x, y = y2, left = 0, right = 1, early.stop = FALSE, eps = 1e-12)
tn1 = gtobitnet(x = x, y = y2, left = 0, right = 1, lambda1 = tn$lambda1[60], eps = 1e-12)
stopifnot(max(abs(tn$beta[, 60] - tn1$beta[, 1])) < 1e-5, abs(tn$sigma[60] - tn1$sigma) < 1e-5)

#---- A warning is issued when the algorithm stops before converging ----
stopifnot(n_warnings(gtobitnet(x = x, y = y2, left = 0, right = 1, lambda1 = 0, eps = 1e-14, maxit = 2)) >= 1)

#---- Plot method ----
pdf(NULL)
plot(gtobitnet(x = x, y = y2, left = 0, right = 1), label = TRUE)
invisible(dev.off())
