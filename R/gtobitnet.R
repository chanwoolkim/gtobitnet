#Censoring status: 0 = uncensored, 1 = left censored, 2 = right censored
censor_status = function(y, left, right){
    status = integer(length(y))
    status[y <= left] = 1L
    status[y >= right] = 2L
    status
}

#left is a finite scalar; right is a scalar greater than left (Inf for no right censoring)
check_bounds = function(left, right){
    if(!is.numeric(left) | length(left) != 1 || !is.finite(left)) stop("left must be a finite scalar")
    if(!is.numeric(right) | length(right) != 1 || is.na(right)) stop("right must be a scalar (Inf for no right censoring)")
    if(right <= left) stop("right must be greater than left")
}

#The response must have uncensored observations, and values beyond the bounds are flagged
check_response = function(y, left, right){
    status = censor_status(y, left, right)
    if(!any(status == 0)) stop("y has no observations strictly between left and right, so sigma is not identified")
    n_out = sum(y < left | y > right)
    if(n_out > 0) warning(n_out, " observations of y lie outside [left, right] and are treated as censored at the bounds")
    status
}

#Split observations into folds, keeping the shares of uncensored, left-censored and right-censored observations roughly equal across folds
censor_folds = function(status, nfolds){
    left_over = lapply(0:2, function(s) which(status == s))
    nperfold = vapply(left_over, function(g) floor(length(g)/nfolds), numeric(1))
    foldlist = vector("list", nfolds)
    for(i in 1:nfolds){
        for(k in 1:3){
            g = left_over[[k]]
            fold = if(i < nfolds) g[sample.int(length(g), nperfold[k])] else g
            left_over[[k]] = setdiff(g, fold)
            foldlist[[i]] = c(foldlist[[i]], fold)
        }
    }
    foldlist
}

#Folds for cross-validation: stratified by censoring status, or from user-provided fold labels
cv_folds = function(status, nfolds, foldid){
    if(is.null(foldid)) return(censor_folds(status, nfolds))
    n = length(status)
    if(length(foldid) != n || anyNA(foldid)) stop("foldid must have one non-missing entry per observation")
    foldlist = unname(split(seq_len(n), foldid))
    if(length(foldlist) < 2) stop("foldid must define at least 2 folds")
    foldlist
}

gtobitnet = function(x, y, left = 0, right = Inf, nlambda = 100, lambda.factor = ifelse(n/2 < nvars, 0.05, 0.01), 
                    lambda1 = NULL, lambda2 = 0, pf1 = rep(1, nvars), pf2 = rep(1, nvars), eps = 1e-7, 
                    standardize = TRUE, maxit = 1e6, early.stop = TRUE){
    this.call = match.call()
    
    n = nrow(x)
    nvars = ncol(x)
    varnames = colnames(x)
      
    #x is numeric, a matrix, and has finite entries
    if( any( c(is.null(nvars), nvars <= 1) ) ) stop("x must be a matrix with 2 or more columns")
    if(!is.matrix(x)) x <- as.matrix(x)
    if(!is.matrix(x)) stop("x must be a matrix")
    if(!is.numeric(x) | !all(is.finite(x))) stop("x must be a design matrix with only finite, numeric entries")
    
    #pf1 and pf2 are numeric vectors with one non-negative entry per column of x
    if(!is.vector(pf1)) pf1 <- as.vector(pf1)
    if(!is.vector(pf1)) stop("pf1 must be a vector")
    if(!is.vector(pf2)) pf2 <- as.vector(pf2)
    if(!is.vector(pf2)) stop("pf2 must be a vector")
    stopifnot( length(pf1) == nvars, length(pf2) == nvars, is.numeric(pf1), is.numeric(pf2))
    if(!all(is.finite(pf1)) | !all(pf1 >= 0) | !all(is.finite(pf2)) | !all(pf2 >= 0)) stop("pf1 and pf2 must have only non-negative, finite entries")
    
    #Check that no column of x has colsd = 0
    x_check = scale(x)
    constant_cols <- attributes(x_check)$'scaled:scale' == 0
    if( any(constant_cols) ) {
        #Remove constant columns from x
        x = x[, !constant_cols, drop = FALSE]
        x_check = x_check[, !constant_cols, drop = FALSE]
        
        #Remove penalty factors corresponding to removed columns
        pf1 = pf1[!constant_cols]
        pf2 = pf2[!constant_cols]
    }
    p = ncol(x)
    if(p == 0) stop("every column of x is constant")
    
    #y is numeric, a vector, and has finite entries and nrow(x) = length(y)
    if(!is.vector(y)) y <- as.vector(y)
    if(!is.vector(y)) stop("y must be a vector")
    if(length(y) != n) stop("the number of observations in y is not equal to the number of rows in x")
    if(!is.numeric(y) | !all(is.finite(y))) stop("y must be a vector with only finite, numeric entries")
    
    check_bounds(left, right)
    
    #lambda1 and lambda2 are numeric, positive, and finite
    if(!is.null(lambda1)){
        if(!is.vector(lambda1)) lambda1 <- as.vector(lambda1)
        if(!is.vector(lambda1)) stop("lambda1 must be a vector if it is not set to NULL")
        if(!is.numeric(lambda1) | !all(lambda1 >= 0) | !all( is.finite(lambda1) )) stop("lambda1 must be a vector with only non-negative, finite numeric entries if it is not set to NULL")
    }
    if(!is.numeric(lambda2) | !(lambda2 >= 0) | !( is.finite(lambda2) ) | length(lambda2) != 1 ) stop("lambda2 must be a single non-negative, finite number")
    
    #lambda.factor is numeric, scalar, and < 1
    if(!is.numeric(lambda.factor) | length(lambda.factor) != 1 | !(lambda.factor < 1) | !(lambda.factor > 0) ) stop("lambda.factor must be a scalar between 0 and 1")
    
    #If lambda1 = NULL, nlambda > 2. nlambda must be a positive integer
    if(is.null(lambda1)){
        if(!is.numeric(nlambda) | nlambda != round(nlambda) | !(nlambda > 2) | !( is.finite(nlambda) ) | length(nlambda) != 1 ) stop("nlambda must be a single integer greater than 2")
    }
    
    #eps is numeric, positive, and finite
    if(!is.numeric(eps) | !(eps > 0) | !( is.finite(eps) ) | length(eps) != 1 ) stop("eps must be a single positive, finite number")
    
    #standardize is boolean
    stopifnot( is.logical(standardize), length(standardize) == 1 )
    
    #maxit must be a positive integer
    if(!is.numeric(maxit) | maxit != round(maxit) | !(maxit > 0) | !( is.finite(maxit) ) | length(maxit) != 1 ) stop("maxit must be a single positive integer")
    
    #early.stop is boolean
    stopifnot( is.logical(early.stop), length(early.stop) == 1 )
    
    #Censoring status, and the response and right bound shifted so that left = 0
    status = check_response(y, left, right)
    y_int = y - left
    right_int = right - left
    
    n_notconv = 0
    n_nokkt = 0
    
    #Intercept-only model (for the null deviance)
    mod_int = gtobitnet_innerC(xin = matrix(0, 0, 0), yin = y, cin = left, uin = right, lambda1 = 0, lambda2 = 0, pf1 = numeric(0), pf2 = numeric(0), delta_init = numeric(0), eps = eps, standardize = F, maxit = maxit)
    if(!mod_int$converged) n_notconv = n_notconv + 1
    null_dev = -2*sum( logL2(y = y_int, status = status, r = rep(mod_int$d0, n), gamma = mod_int$gamma, right = right_int) )
    
    #Null model for the lambda1 path: the intercept and the predictors with no lasso penalty (pf1 = 0).
    #Every other coefficient is zero once lambda1 is large enough.
    unpen = (pf1 == 0)
    delta_null = rep(0, p)
    if(any(unpen)){
        mod_null = gtobitnet_innerC(xin = x[, unpen, drop = FALSE], yin = y, cin = left, uin = right, lambda1 = 0, lambda2 = lambda2, pf1 = rep(0, sum(unpen)), pf2 = pf2[unpen],
                                    delta_init = rep(0, sum(unpen)), delta_0_init = mod_int$d0, gamma_init = mod_int$gamma, eps = eps, standardize = standardize, maxit = maxit)
        if(!mod_null$converged) n_notconv = n_notconv + 1
        delta_null[unpen] = mod_null$delta
        r_null = as.vector( x[, unpen, drop = FALSE]%*%(mod_null$beta*mod_null$gamma) + (mod_null$b0 - left)*mod_null$gamma )
    } else {
        mod_null = mod_int
        r_null = rep(mod_int$d0, n)
    }
    gamma_null = mod_null$gamma
    
    #Set lambda1 solution path if not provided
    if(is.null(lambda1)){
        if(all(unpen)){
            #Nothing is penalized: a single unpenalized fit
            lambda1 = 0
        } else {
            if(!standardize) x_check = x
            
            #Smallest lambda1 at which every penalized coefficient is zero
            d_null = LprimeC2(xj = rep(1, n), y = y_int, status = status, r = r_null, gamma = gamma_null, right = right_int)
            grad_null = abs( as.vector( crossprod(x_check[, !unpen, drop = FALSE], d_null) )/n )
            l1max = max( grad_null/pf1[!unpen] )
            
            if(l1max > 0){
                l1min = l1max*lambda.factor
                llseq = seq(log(l1max), log(l1min), length.out = nlambda)
                lambda1 = exp(llseq)
            } else {
                lambda1 = 0
            }
        }
    }
    nlambda = length(lambda1)
    
    #Start from the null model
    delta_0_init = mod_null$d0
    delta_init = delta_null
    gamma_init = gamma_null
    
    gamma_vec = rep(0, nlambda)
    b0_vec = rep(0, nlambda)
    beta_mat = matrix(0, nrow = p, ncol = nlambda)
    conv_vec = rep(FALSE, nlambda)
    dev = rep(0, nlambda)
    
    #Fit sequence of gtobitnets along lambda1 path
    for(l in 1:nlambda){
        l1 = lambda1[l]
        tn = gtobitnet_innerC(xin = x, yin = y, cin = left, uin = right, lambda1 = l1, lambda2 = lambda2, pf1 = pf1, pf2 = pf2,
                            delta_0_init = delta_0_init, delta_init = delta_init, gamma_init = gamma_init,
                            eps = eps, standardize = standardize, maxit = maxit)
        if(!tn$converged) n_notconv = n_notconv + 1
        if(!tn$KKT) n_nokkt = n_nokkt + 1
        conv_vec[l] = tn$converged & tn$KKT
        gamma_vec[l] = tn$gamma
        b0_vec[l] = tn$b0
        beta_mat[,l] = tn$beta
        
        #Compute deviance
        delta_pred = matrix(tn$beta*tn$gamma, nrow = p, ncol = 1)
        r_temp = x%*%delta_pred + rep((tn$b0 - left)*tn$gamma, n)
        dev[l] = -2*sum( logL2(y = y_int, status = status, r = r_temp, gamma = tn$gamma, right = right_int) )

        #Stop early if the deviance is barely changing
        if(early.stop == T & l > 2){
            if( abs( (dev[l] - dev[l-1])/null_dev ) <= 1e-5 ){
                nlambda = l
                break
            }
        }
        
        #Set previous solution as new inits (Note: tn$d0 and tn$delta are in the scale of the standardized predictors if standardize == T)
        delta_0_init = tn$d0
        delta_init = tn$delta
        gamma_init = tn$gamma
    }
    
    if(n_notconv > 0) warning("The algorithm did not converge within maxit iterations for ", n_notconv, " fit(s). Try increasing maxit.")
    if(n_nokkt > 0) warning("KKT conditions not satisfied for ", n_nokkt, " value(s) of lambda1. Try decreasing eps or increasing maxit.")
    
    #Put in rows of 0s for betas corresponding to the constant columns
    beta_final = matrix(0, nrow = nvars, ncol = nlambda)
    beta_final[!constant_cols, ] = beta_mat[, 1:nlambda, drop = F]
    rownames(beta_final) = varnames
    
    return(structure( list(
                call = this.call,
                sigma = 1/gamma_vec[1:nlambda],
                b0 = b0_vec[1:nlambda],
                beta = beta_final,
                c = left,
                left = left,
                right = right,
                lambda1 = lambda1[1:nlambda], 
                lambda2 = lambda2,
                dev = dev[1:nlambda],
                nulldev = null_dev,
                converged = conv_vec[1:nlambda]
                ), class = "gtobitnet"))
}

#Predictions from a linear index (n x nlambda matrix) and one sigma per column.
#"uncensored": the linear index, the mean of the latent response
#"censored": the linear index clipped to [left, right] (the conditional median of the response)
#"response": the conditional mean of the censored response
tobit_predict = function(r, sigma, left, right, type){
    if(type == "censored"){
        r = pmax(pmin(r, right), left)
    } else if(type == "response"){
        s = matrix(sigma, nrow = nrow(r), ncol = ncol(r), byrow = TRUE)
        a = (left - r)/s
        out = left*pnorm(a) + r*(1 - pnorm(a)) + s*dnorm(a)
        if(is.finite(right)){
            b = (right - r)/s
            out = left*pnorm(a) + right*pnorm(b, lower.tail = FALSE) + r*(pnorm(b) - pnorm(a)) + s*(dnorm(a) - dnorm(b))
        }
        r = out
    }
    r
}

predict.gtobitnet = function(object, newx, lambda1 = NULL, type = c("censored", "uncensored", "response"), ...){
    type = match.arg(type)
    
    if(missing(newx)) stop("Missing a value for newx")
    #newx is numeric, a matrix, and has finite entries
    if(is.vector(newx)){
      newx = matrix(newx, nrow = 1, ncol = length(newx))
    } else if(!is.matrix(newx)){ 
      newx = as.matrix(newx)
    }
    if(!is.matrix(newx)) stop("newx must be a matrix")
    if(!is.numeric(newx) | !all(is.finite(newx))) stop("newx must be a design matrix with only finite, numeric entries")

    n = nrow(newx)
    p = ncol(newx)
    
    if(p != nrow(object$beta)) stop("newx must have the same number of columns as the matrix x used to fit the model")
    
    #Refit at new lambda1 values: the original call is re-evaluated where predict was called
    if(!is.null(lambda1)){
        refit = object$call
        refit$lambda1 = lambda1
        extras = list(...)
        for(nm in names(extras)) refit[[nm]] = extras[[nm]]
        object = eval(refit, parent.frame())
    }
    
    left = if(is.null(object$left)) object$c else object$left
    right = if(is.null(object$right)) Inf else object$right

    beta_0 = matrix(object$b0, nrow = 1, ncol = length(object$lambda1))
    
    r = newx%*%object$beta + matrix(1, nrow = n, ncol = 1)%*%beta_0
    
    return( tobit_predict(r, object$sigma, left, right, type) )
}

cv.gtobitnet = function(x, y, left = 0, right = Inf, lambda1 = NULL, nfolds = 10, foldid = NULL, early.stop = TRUE, type.measure = c("mse", "deviance", "mae"), ...){
    type.measure = match.arg(type.measure)
    this.call = match.call()
    n = nrow(x)
    p = ncol(x)
    
    if( any( c(is.null(p), p <= 1) ) ) stop("x must be a matrix with 2 or more columns")
    if(!is.matrix(x)) x <- as.matrix(x)
    
    #nfolds must be an integer between 2 and n (other argument checks covered by gtobitnet)
    if(!is.numeric(nfolds) | nfolds != round(nfolds) | !(nfolds >= 2) | !(nfolds <= n) | !( is.finite(nfolds) ) | length(nfolds) != 1 ) stop("nfolds must be a single positive integer between 2 and the number of observations")
    
    tn_init = gtobitnet(x = x, y = y, left = left, right = right, lambda1 = lambda1, early.stop = early.stop, ...)
    lambda1 = tn_init$lambda1
    nlambda = length(lambda1)
    
    #Fold assignments: stratified by censoring status unless foldid is provided
    status = censor_status(y, left, right)
    foldlist = cv_folds(status, nfolds, foldid)
    nfolds = length(foldlist)
    
    err_mat = matrix(0, nrow = nfolds, ncol = nlambda)
    
    for(i in 1:nfolds){
        fold = foldlist[[i]]
        fold_size = length(fold)
        x_fold = x[fold, , drop = FALSE]
        #Held-out responses beyond the bounds are scored at the bounds, as they are treated in the fit
        y_fold = pmin(pmax(y[fold], left), right)
        
        #Values of y beyond the bounds were already flagged by the fit on the full sample
        tn = withCallingHandlers(
            gtobitnet(x = x[-fold, , drop = FALSE], y = y[-fold], left = left, right = right, lambda1 = lambda1, early.stop = F, ...),
            warning = function(w) if(grepl("outside \\[left, right\\]", conditionMessage(w))) invokeRestart("muffleWarning"))
        
        if(type.measure == "mse"){
            preds = predict(tn, newx = x_fold, type = "censored") #n x nlambda
            err_mat[i,] = colMeans( (matrix(y_fold, nrow = fold_size, ncol = nlambda) - preds)^2 )
        } else if(type.measure == "mae"){
            preds = predict(tn, newx = x_fold, type = "censored") #n x nlambda
            err_mat[i,] = colMeans( abs(matrix(y_fold, nrow = fold_size, ncol = nlambda) - preds) )
        } else if(type.measure == "deviance"){
            delta_pred = tn$beta/rep(tn$sigma, each = nrow(tn$beta))
            r_temp = x_fold%*%delta_pred + matrix( rep((tn$b0 - left)/tn$sigma, each = fold_size), nrow = fold_size, ncol = nlambda)
            err_mat[i,] = vapply(1:nlambda, function(j) -2*sum(logL2(y = y_fold - left, status = status[fold], r = r_temp[,j], gamma = 1/tn$sigma[j], right = right - left)), numeric(1) ) 
        }
    }
    
    cvm = colMeans(err_mat) 
    cvvar = colMeans(err_mat*err_mat) - cvm^2 
    cvsd = sqrt(cvvar/nfolds)
    lambda1.min = lambda1[which.min(cvm)]
    lambda1.1se = max(lambda1[ cvm < min(cvm) + cvsd[which.min(cvm)] ])
    
    return(structure(list(
        call = this.call,
        cvm = cvm,
        cvsd = cvsd,
        lambda1 = lambda1,
        lambda2 = tn_init$lambda2,
        lambda1.min = lambda1.min,
        lambda1.1se = lambda1.1se,
        type.measure = type.measure
        ), class = "cv.gtobitnet"))
}

plot.cv.gtobitnet = function(x, ...){
    if(x$type.measure == "mse"){ ylabel = "Mean-Squared Error" }
    else if(x$type.measure == "mae"){ ylabel = "Mean Absolute Error" }
    else if(x$type.measure == "deviance"){ ylabel = "Deviance" }
    plot(x = log(x$lambda1), y = x$cvm, pch = 21, col = "red", bg = "red",
         xlab = expression( log(lambda [1]) ), ylab = ylabel, ...)
    arrows(log(x$lambda1), x$cvm-x$cvsd, log(x$lambda1), x$cvm+x$cvsd, 
           length=0.05, angle=90, code=3, col = "gray")
    abline(v = log(x$lambda1.min), lty = "dotted")
    abline(v = log(x$lambda1.1se), lty = "dotted")
}

plot.gtobitnet = function(x, label = FALSE, ...){
    stopifnot( is.logical(label), length(label) == 1 )
    
    matplot(x = log(x$lambda1), y = t(x$beta), 
            xlab = expression( log(lambda[1]) ), ylab = "Coefficients",
            type = "l", lty = 1, ...)
    if(label == T){
        lmax = log(x$lambda1[length(x$lambda1)])
        coefmax = x$beta[,length(x$lambda1)]
        text(x = lmax, y = coefmax, labels = 1:length(coefmax), adj = c(2,0.5), cex = 0.5 )
    }
}
