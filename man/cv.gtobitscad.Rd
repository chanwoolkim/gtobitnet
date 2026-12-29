\name{cv.gtobitscad}
\alias{cv.gtobitscad}
\title{Cross-validation for gtobitscad}
\description{
  Performs k-fold cross-validation for the \code{lambda} penalty parameter for \code{gtobitscad}.
}
\usage{
cv.gtobitscad(x, y, left = 0, right = Inf, a = 3, iter = 3, nlambda = 100, 
  lambda.factor = ifelse(n/2 < nvars, 0.1, 0.05), lambda = NULL, 
  nfolds = 10, foldid = NULL, early.stop = TRUE,
  type.measure = c("mse", "deviance", "mae"), ...)
}
\arguments{
  \item{x}{numeric predictor matrix with \code{n} rows and \code{nvars} columns, where each row corresponds to an observation and each column corresponds to a predictor}
  \item{y}{numeric response vector}
  \item{left}{left-censoring value for the response: observations with \code{y <= left} are treated as left censored. Must be finite. Default is 0.}
  \item{right}{right-censoring value for the response: observations with \code{y >= right} are treated as right censored. Default is \code{Inf}, for no right censoring (the standard Tobit model).}
  \item{a}{the tuning parameter for the SCAD penalty. Default is 3.}
  \item{iter}{the number of iterations for the LLA algorithm. Default is 3.}
  \item{nlambda}{if \code{lambda} is not provided, this is the number of \eqn{\lambda} values used for the solution path. Default is 100.}
  \item{lambda.factor}{if \code{lambda} is not provided, this is the factor multiplied by \eqn{\lambda_{\max} }{\lambdamax}, the largest \eqn{\lambda} value in the automatically generated sequence for the solution path, to get \eqn{\lambda_{\min}}{\lambdamin}, the smallest \eqn{\lambda} value for the solution path. Default is 0.1 if \code{n/2 < nvars} and 0.05 otherwise.}
  \item{lambda}{vector of values for the SCAD penalty parameter \eqn{\lambda}. If this is not provided, then a \eqn{\lambda} path is automatically generated based on the values of \code{nlambda} and \code{lambda.factor}.}
  \item{nfolds}{number of folds. Default is 10.}
  \item{foldid}{optional vector with one fold label per observation. If provided, it defines the folds and \code{nfolds} is ignored. Use it to keep related observations in the same fold, for example the copies of an observation in a bootstrap sample.}
  \item{early.stop}{allow \code{gtobitscad} to stop early in the \code{lambda} sequence if the decrease in the deviance between \code{lambda} values is negligible. Default is \code{TRUE}.}
  \item{type.measure}{loss function to use for cross-validation. The default is \code{type.measure = "mse"}. The other two options are \code{type.measure = "deviance"}, the Tobit deviance, and \code{type.measure = "mae"}, the mean absolute error.}
  \item{...}{additional arguments for \code{gtobitscad}}
}
\value{
  An object of class \dQuote{\code{cv.gtobitscad}}
 \item{call}{function call}
 \item{cvm}{cross-validation error, in the units of \code{type.measure}, averaged over folds - a vector of length \code{length(lambda)}}
 \item{cvsd}{estimate of the standard error of \code{cvm} - a vector of length \code{length(lambda)}}
 \item{lambda}{user-provided or automatically generated \code{lambda} path}
 \item{lambda.min}{the value of \code{lambda} that gives the minimum \code{cvm}}
 \item{lambda.1se}{the largest value of \code{lambda} such that \code{cvm} is within 1 standard error of the minimum.}
 \item{type.measure}{user-provided \code{type.measure} argument}
}

\details{
  Folds are created using stratified sampling so that the proportions of left-censored, right-censored and uncensored observations in each fold are roughly the same.

  With \code{type.measure = "mse"} or \code{"mae"}, held-out responses are compared with the \code{"censored"} predictions (the linear index clipped to the bounds; see \code{\link{predict.gtobitscad}}), which do not depend on \eqn{\sigma}. Held-out responses beyond the bounds are scored at the bounds. With \code{type.measure = "deviance"}, the held-out Tobit log likelihood is used, which evaluates both the coefficients and \eqn{\sigma}.

  Cross-validation assumes that the held-out observations are independent of the ones used to fit. If the data contain repeated copies of the same observation (as a bootstrap sample does), the default folds place copies on both sides, which makes larger models look better than they are; pass \code{foldid} to keep the copies together.
}

\author{
Tate Jacobson\cr
Maintainer: Tate Jacobson <jaco2583@umn.edu>
}

\seealso{\code{\link{gtobitscad}}, \code{\link{predict.gtobitscad}}}

\examples{
n <- 100
p <- 10
x <- vapply(1:p, function(i) rnorm(n, mean = 1, sd = 1.5), FUN.VALUE = numeric(n) )
y <- 3 + x\%*\%c(5, 1, 2, 0.5, 0.1, rep(0, p - 5)) + rnorm(n,0,1)
y <- pmax(y, 0)

#With a user-provided lambda1
cv.tscad1 <- cv.gtobitscad(x = x, y = y, lambda = seq(0.1, 0.9, by = 0.1))

#With lambda1 automatically generated
cv.tscad2 <- cv.gtobitscad(x = x, y = y)
}
