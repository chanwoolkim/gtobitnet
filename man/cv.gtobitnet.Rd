\name{cv.gtobitnet}
\alias{cv.gtobitnet}
\title{Cross-validation for gtobitnet}
\description{
  Performs k-fold cross-validation for the \code{lambda1} penalty parameter for \code{gtobitnet}.
}
\usage{
cv.gtobitnet(x, y, left = 0, right = Inf, lambda1 = NULL, nfolds = 10, foldid = NULL,
  early.stop = TRUE, 
  type.measure = c("mse", "deviance", "mae"), ...)
}

\arguments{
  \item{x}{numeric predictor matrix with \code{n} rows and \code{nvars} columns, where each row corresponds to an observation and each column corresponds to a predictor}
  \item{y}{numeric response vector}
  \item{left}{left-censoring value for the response: observations with \code{y <= left} are treated as left censored. Must be finite. Default is 0.}
  \item{right}{right-censoring value for the response: observations with \code{y >= right} are treated as right censored. Default is \code{Inf}, for no right censoring (the standard Tobit model).}
  \item{lambda1}{vector of values for the lasso penalty parameter \eqn{\lambda_1}{\lambda1}. If this is not provided, then a \eqn{\lambda_1}{\lambda1} path is automatically generated based on the values of \code{nlambda} and \code{lambda.factor}}
  \item{nfolds}{number of folds. Default is 10.}
  \item{foldid}{optional vector with one fold label per observation. If provided, it defines the folds and \code{nfolds} is ignored. Use it to keep related observations in the same fold, for example the copies of an observation in a bootstrap sample.}
  \item{early.stop}{allow \code{gtobitnet} to stop early in the \code{lambda1} sequence if the decrease in the deviance between \code{lambda1} values is negligible. Default is \code{TRUE}.}
  \item{type.measure}{loss function to use for cross-validation. The default is \code{type.measure = "mse"}. The other two options are \code{type.measure = "deviance"}, the Tobit deviance, and \code{type.measure = "mae"}, the mean absolute error.}
  \item{...}{additional arguments for \code{gtobitnet}}
}

\value{
  An object of class \dQuote{\code{cv.gtobitnet}}
 \item{call}{function call}
 \item{cvm}{cross-validation error, in the units of \code{type.measure}, averaged over folds - a vector of length \code{length(lambda1)}}
 \item{cvsd}{estimate of the standard error of \code{cvm} - a vector of length \code{length(lambda1)}}
 \item{lambda1}{user-provided or automatically generated \code{lambda1} path}
 \item{lambda2}{user-provided \code{lambda2} value}
 \item{lambda1.min}{the value of \code{lambda1} that gives the minimum \code{cvm}}
 \item{lambda1.1se}{the largest value of \code{lambda1} such that \code{cvm} is within 1 standard error of the minimum}
 \item{type.measure}{user-provided \code{type.measure} argument}
}

\details{
  Folds are created using stratified sampling so that the proportions of left-censored, right-censored and uncensored observations in each fold are roughly the same.

  With \code{type.measure = "mse"} or \code{"mae"}, held-out responses are compared with the \code{"censored"} predictions (the linear index clipped to the bounds; see \code{\link{predict.gtobitnet}}), which do not depend on \eqn{\sigma}. Held-out responses beyond the bounds are scored at the bounds. With \code{type.measure = "deviance"}, the held-out Tobit log likelihood is used, which evaluates both the coefficients and \eqn{\sigma}.

  Cross-validation assumes that the held-out observations are independent of the ones used to fit. If the data contain repeated copies of the same observation (as a bootstrap sample does), the default folds place copies on both sides, which makes larger models look better than they are; pass \code{foldid} to keep the copies together.
}

\author{
Tate Jacobson\cr
Maintainer: Tate Jacobson <jaco2583@umn.edu>
}

\seealso{\code{\link{gtobitnet}}, \code{\link{predict.gtobitnet}}}

\examples{
n <- 100
p <- 10
x <- vapply(1:p, function(i) rnorm(n, mean = 1, sd = 1.5), FUN.VALUE = numeric(n) )
y <- 3 + x\%*\%c(5, 1, 2, 0.5, 0.1, rep(0, p - 5)) + rnorm(n,0,1)
y <- pmax(y, 0)

#With a user-provided lambda1
cv.tnet1 <- cv.gtobitnet(x = x, y = y, lambda1 = seq(0.1, 0.9, by = 0.1))

#With lambda1 automatically generated
cv.tnet2 <- cv.gtobitnet(x = x, y = y)

#Two-sided censoring: a response observed on [0, 1]
y2 <- 0.4 + x\%*\%c(0.3, -0.2, 0.1, rep(0, p - 3)) + rnorm(n, 0, 0.5)
y2 <- pmin(pmax(y2, 0), 1)
cv.tnet3 <- cv.gtobitnet(x = x, y = y2, left = 0, right = 1, type.measure = "deviance")
}
