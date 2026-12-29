\name{predict.gtobitnet}
\alias{predict.gtobitnet}
\title{Make predictions with a gtobitnet object}

\description{
  This function makes predictions from a fitted \code{gtobitnet} object.
}

\usage{
  \method{predict}{gtobitnet}(object, newx, lambda1 = NULL, type = c("censored", "uncensored", "response"), ...)
}

\arguments{
  \item{object}{fitted \code{gtobitnet} object}
  \item{newx}{matrix of new predictor values at which to make predictions}
  \item{lambda1}{value(s) of the penalty parameter \code{lambda1} at which to make predictions. Default is the sequence used to fit the \code{gtobitnet} object. If provided, the model is refit by re-evaluating the original call, so the data used in that call must still be available.}
  \item{type}{the type of prediction to be returned. \code{"uncensored"} is the linear index \eqn{x'\beta}, the mean of the latent response. \code{"censored"} (the default) is the linear index clipped to \code{[left, right]}, which is the conditional median of the response. \code{"response"} is the conditional mean of the censored response, \eqn{E[y | x]}, which also depends on \eqn{\sigma}.}
  \item{...}{additional arguments to update the fitted \code{gtobitnet} object.}
}

\value{
  Predicted values from the \code{gtobitnet} object evaluated at \code{newx}.  A matrix with \code{nrow(newx)} rows and \code{length(lambda1)} columns.
}

\author{
Tate Jacobson\cr
Maintainer: Tate Jacobson <jaco2583@umn.edu>
}

\seealso{ \code{\link{gtobitnet}}, \code{\link{cv.gtobitnet}} }
\examples{
n <- 100
p <- 10
x <- vapply(1:p, function(i) rnorm(n, mean = 1, sd = 1.5), FUN.VALUE = numeric(n) )
y <- 3 + x\%*\%c(5, 1, 2, 0.5, 0.1, rep(0, p - 5)) + rnorm(n,0,1)
y <- pmax(y, 0)

tnet <- gtobitnet(x = x, y = y)

#Make predictions with lambda1 path from fitted gtobitnet object
newx <- vapply(1:p, function(i) rnorm(n, mean = 1, sd = 1.5), FUN.VALUE = numeric(n) )
predict(tnet, newx = newx)

#Make predictions with a new lambda1 path
predict(tnet, newx = newx, lambda1 = c(0.1, 0.25, 0.5))

#Expected value of the censored response
predict(tnet, newx = newx, type = "response")
}
