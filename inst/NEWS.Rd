\name{NEWS}
\title{Penalized Tobit Regression News}
\encoding{UTF-8}

\section{gtobitnet version 1.1.0}{
    \itemize{
        \item \code{right = Inf} (the default) now works, giving the standard left-censored Tobit model. Previously a finite \code{right} was required.
        \item The automatically generated \code{lambda1} path accounts for the penalty factors: it starts at the smallest value at which every penalized coefficient is zero, computed from the model with the unpenalized predictors (\code{pf1 = 0}).
        \item Each cycle of the algorithm now also updates sigma holding beta fixed. Previously the algorithm could stop well short of the optimum, without a warning, when the response was far from the left bound relative to sigma.
        \item Fits report whether they converged (\code{converged}), and a warning is issued when \code{maxit} is reached.
        \item \code{predict} gains \code{type = "response"}, the conditional mean of the censored response, and no longer fails when \code{lambda1} is provided.
        \item \code{gtobitscad} and \code{cv.gtobitscad} take \code{left} and \code{right} and support two-sided censoring.
        \item An error is raised when no observation lies strictly between the bounds, and a warning when observations lie beyond them.
        \item In cross-validation with \code{type.measure = "mse"} or \code{"mae"}, held-out responses beyond the bounds are scored at the bounds. Previously they were compared with predictions that never leave the bounds, which inflated the cross-validation error.
        \item \code{cv.gtobitnet} and \code{cv.gtobitscad} gain \code{foldid}, to supply the folds (for example to keep the copies of an observation in a bootstrap sample together).
        \item Help pages and tests cover two-sided censoring.
    }
}

\section{gtobitnet version 1.0.0}{
    \itemize{
        \item This is the first version of the gtobitnet package.
    }
}
