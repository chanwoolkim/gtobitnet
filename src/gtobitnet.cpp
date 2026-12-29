#include <Rcpp.h>
#include <algorithm>
#include <cmath>
using namespace Rcpp;

// Observation status: 0 = uncensored, 1 = left censored at 0, 2 = right censored at 'right'
// (the response is shifted so that the left bound is 0)

static inline double normalCDF(double x){
    return (std::erfc(-x/std::sqrt(2.0))/2);
}

static inline double normalPDF(double x){
	static const double inv_sqrt_2pi = 0.3989422804014327;
	return(inv_sqrt_2pi * std::exp(-0.5 * x * x));
}

// Inverse Mills ratio phi(x)/Phi(x)
static inline double g(double x){
	if(x < -37){
		return -x;
	}
	return normalPDF(x)/normalCDF(x);
}

// Derivative of g: g'(x) = -g(x)(x + g(x)), which lies in (-1, 0)
static inline double gprime(double x){
	double gx = g(x);
	return -gx*(x + gx);
}

// Derivative of the negative log likelihood of one observation with respect to its linear index r
static inline double dloss(int status, double y, double r, double gamma, double right){
	if(status == 0){
		return -(gamma*y - r);
	}else if(status == 1){
		return g(-r);
	}
	return -g(r - gamma*right);
}

//[[Rcpp::export]]
NumericVector LprimeC2(NumericVector xj, NumericVector y, IntegerVector status, NumericVector r, double gamma, double right){
	int n = y.size();
	NumericVector out(n);
	for(int i = 0; i < n; i++){
		out[i] = dloss(status[i], y[i], r[i], gamma, right)*xj[i];
	}
	return out;
}

//[[Rcpp::export]]
NumericVector logL2(NumericVector y, IntegerVector status, NumericVector r, double gamma, double right){
	int n = y.size();
	NumericVector out(n);
	for(int i = 0; i < n; i++){
		if(status[i] == 0){
			double t = gamma*y[i] - r[i];
			out[i] = std::log(gamma) - 0.5*t*t;
		}else if(status[i] == 1){
			out[i] = R::pnorm(-r[i], 0.0, 1.0, 1, 1);
		}else{
			out[i] = R::pnorm(r[i] - gamma*right, 0.0, 1.0, 1, 1);
		}
	}
	return out;
}

// Maximize a concave function of one positive variable by Newton's method,
// with bisection whenever a Newton step leaves the bracket on the root of the gradient.
// gh(t, grad, hess) returns the first and second derivatives at t.
template <typename F>
static double newton_max_pos(double t, F gh, int max_iter = 100, double tol = 1e-12){
	double lo = 0.0;
	double hi = R_PosInf;
	for(int it = 0; it < max_iter; it++){
		double grad = 0.0, hess = 0.0;
		gh(t, grad, hess);
		if(!R_finite(grad) || grad == 0.0) break;
		if(grad > 0){ lo = t; } else { hi = t; }

		double t_new = R_NaN;
		if(R_finite(hess) && hess < 0) t_new = t - grad/hess;
		if(!(t_new > lo && t_new < hi)){
			t_new = R_finite(hi) ? 0.5*(lo + hi) : 2.0*t;
		}
		double step = std::abs(t_new - t);
		t = t_new;
		if(step < tol*t) break;
	}
	return t;
}

static inline double soft(double z, double t){
	double sgn = (z > 0) - (z < 0);
	return std::max(0.0, std::abs(z) - t)*sgn;
}

static List standardizeC(NumericMatrix x){
	int p = x.ncol();
	NumericVector colmeans(p);
	NumericVector colsds(p);

	for(int j = 0; j < p; j++){
		colmeans(j) = mean( x(_,j) );
		x(_,j) = x(_,j) - colmeans(j);
		colsds(j) = sd( x(_,j) );
		x(_,j) = x(_,j)/colsds(j);
	}

	return List::create(
	Named("colmeans") = colmeans,
	Named("colsds") = colsds
	);
}

// Penalized two-sided Tobit for one value of lambda1, in Olsen's parameterization
// (delta = beta/sigma, gamma = 1/sigma). cin is the left bound (finite) and uin the
// right bound (Inf for no right censoring).
//[[Rcpp::export]]
List gtobitnet_innerC(NumericMatrix xin, NumericVector yin, NumericVector cin, NumericVector uin, double lambda1, double lambda2, NumericVector pf1, NumericVector pf2, NumericVector delta_init, double delta_0_init = 0, double gamma_init = 1, double eps = 1e-7, bool standardize = true, double maxit = 1e6){
	NumericMatrix x = clone(xin);
	int n = yin.size();
	int p = x.ncol();

	double left = cin(0);
	double right = uin(0);
	bool has_right = R_finite(right);
	double right_internal = has_right ? right - left : 0.0;  // only used for right-censored observations

	// Status vector and response shifted so that the left bound is 0
	IntegerVector status(n);
	NumericVector y(n);
	std::vector<int> idx_unc, idx_left, idx_right;
	for(int i = 0; i < n; i++){
		if(yin[i] <= left){
			status[i] = 1;
			y[i] = 0.0;
			idx_left.push_back(i);
		}else if(has_right && yin[i] >= right){
			status[i] = 2;
			y[i] = right_internal;
			idx_right.push_back(i);
		}else{
			status[i] = 0;
			y[i] = yin[i] - left;
			idx_unc.push_back(i);
		}
	}
	double n_unc = idx_unc.size();

	NumericVector colmeans(p);
	NumericVector colsds(p);
	if(p != 0 && standardize){
		List xL = standardizeC(x);
		colmeans = xL["colmeans"];
		colsds = xL["colsds"];
	}
	if(p == 0) standardize = false;

	// delta_0, delta and gamma are passed in so that the outer loop can use warm starts
	double delta_0_current = delta_0_init;
	NumericVector delta_current = clone(delta_init);
	double gamma_current = gamma_init;
	if(!(gamma_current > 0) || !R_finite(gamma_current)) gamma_current = 1.0;

	// Linear index, kept up to date throughout
	std::vector<double> r(n, delta_0_current);
	for(int j = 0; j < p; j++){
		if(delta_current(j) != 0){
			for(int i = 0; i < n; i++) r[i] += delta_current(j)*x(i,j);
		}
	}

	// Majorization constants: the second derivative of the loss in r is at most 1
	std::vector<double> M(p, 1.0);
	if(!standardize){
		for(int j = 0; j < p; j++){
			double s = 0.0;
			for(int i = 0; i < n; i++) s += x(i,j)*x(i,j);
			M[j] = s/n;
		}
	}
	std::vector<double> updateDenom(p), updatet(p);
	for(int j = 0; j < p; j++){
		updateDenom[j] = 1/( M[j] + lambda2*pf2(j) );
		updatet[j] = lambda1*pf1(j);
	}

	// Sum of squares of the uncensored responses (constant)
	double Syy = 0.0;
	for(size_t k = 0; k < idx_unc.size(); k++){ int i = idx_unc[k]; Syy += y[i]*y[i]; }

	std::vector<bool> active(p, true), active_saved(p, true);
	bool full_loop_check = false;
	bool converged = false;
	double iter = 0;

	for(double k_outer = 0 ; k_outer < maxit ; k_outer++){
		iter = k_outer + 1;
		double max_change2 = 0.0;

		// Update delta_0
		double s0 = 0.0;
		for(int i = 0; i < n; i++) s0 += dloss(status[i], y[i], r[i], gamma_current, right_internal);
		double delta_0_step = -s0/n;
		delta_0_current += delta_0_step;
		for(int i = 0; i < n; i++) r[i] += delta_0_step;
		max_change2 = std::max(max_change2, delta_0_step*delta_0_step);

		// Update delta, one coordinate at a time
		for(int j = 0; j < p; j++){
			if(!active[j]) continue;

			double sj = 0.0;
			for(int i = 0; i < n; i++) sj += dloss(status[i], y[i], r[i], gamma_current, right_internal)*x(i,j);

			double z = M[j]*delta_current(j) - sj/n;
			double delta_new = soft(z, updatet[j])*updateDenom[j];
			double step = delta_new - delta_current(j);

			if(step != 0){
				delta_current(j) = delta_new;
				for(int i = 0; i < n; i++) r[i] += step*x(i,j);
				max_change2 = std::max(max_change2, step*step);
			}else if(delta_new == 0){
				active[j] = false;
			}
		}

		// Update gamma: exact maximization of the log likelihood in gamma given delta
		double gamma_old = gamma_current;
		{
			double Syr = 0.0;
			for(size_t k = 0; k < idx_unc.size(); k++){ int i = idx_unc[k]; Syr += y[i]*r[i]; }
			auto gh = [&](double gam, double &grad, double &hess){
				grad = n_unc/gam - gam*Syy + Syr;
				hess = -n_unc/(gam*gam) - Syy;
				for(size_t k = 0; k < idx_right.size(); k++){
					double zi = r[idx_right[k]] - gam*right_internal;
					grad += -right_internal*g(zi);
					hess += right_internal*right_internal*gprime(zi);
				}
			};
			gamma_current = newton_max_pos(gamma_current, gh);
		}

		// Rescale (delta_0, delta, gamma) by a common factor t: this is the update of sigma
		// holding beta fixed. Without it, coordinate descent zigzags between gamma and delta
		// whenever the response is far from the left bound relative to sigma.
		{
			double A = 0.0;
			for(size_t k = 0; k < idx_unc.size(); k++){ int i = idx_unc[k]; double u = gamma_current*y[i] - r[i]; A += u*u; }
			double P1 = 0.0, P2 = 0.0, delta_max = std::abs(delta_0_current);
			for(int j = 0; j < p; j++){
				double dj = delta_current(j);
				P1 += updatet[j]*std::abs(dj);
				P2 += lambda2*pf2(j)*dj*dj;
				delta_max = std::max(delta_max, std::abs(dj));
			}
			auto gh = [&](double t, double &grad, double &hess){
				grad = n_unc/t - A*t - n*(P1 + t*P2);
				hess = -n_unc/(t*t) - A - n*P2;
				for(size_t k = 0; k < idx_left.size(); k++){
					double ri = r[idx_left[k]];
					grad += -ri*g(-t*ri);
					hess += ri*ri*gprime(-t*ri);
				}
				for(size_t k = 0; k < idx_right.size(); k++){
					double zi = r[idx_right[k]] - gamma_current*right_internal;
					grad += zi*g(t*zi);
					hess += zi*zi*gprime(t*zi);
				}
			};
			double t = newton_max_pos(1.0, gh);
			if(t != 1.0 && t > 0 && R_finite(t)){
				delta_0_current *= t;
				for(int j = 0; j < p; j++) delta_current(j) *= t;
				gamma_current *= t;
				for(int i = 0; i < n; i++) r[i] *= t;
				double ch = (t - 1.0)*std::max(1.0, delta_max);
				max_change2 = std::max(max_change2, ch*ch);
			}
		}
		double gamma_change = gamma_current/gamma_old - 1.0;
		max_change2 = std::max(max_change2, gamma_change*gamma_change);

		// Convergence: once the active-set updates are small, run through all coefficients
		// again and stop if the active set is unchanged
		if( max_change2 < eps || full_loop_check ){
			if( !full_loop_check ){
				active_saved = active;
				std::fill(active.begin(), active.end(), true);
				full_loop_check = true;
			} else {
				if( active == active_saved && max_change2 < eps ){
					converged = true;
					break;
				}
				full_loop_check = false;
			}
		}
	}

	// KKT conditions at the solution
	double kkt_tol = 1e-3;
	bool KKT = true;
	{
		std::vector<double> d(n);
		double s0 = 0.0;
		for(int i = 0; i < n; i++){
			d[i] = dloss(status[i], y[i], r[i], gamma_current, right_internal);
			s0 += d[i];
		}
		if(!(std::abs(s0/n) < kkt_tol)) KKT = false;

		// Score in gamma, scaled by gamma
		double sg = 0.0;
		for(size_t k = 0; k < idx_unc.size(); k++){ int i = idx_unc[k]; sg += 1.0 - gamma_current*y[i]*(gamma_current*y[i] - r[i]); }
		for(size_t k = 0; k < idx_right.size(); k++){ int i = idx_right[k]; sg += -gamma_current*right_internal*g(r[i] - gamma_current*right_internal); }
		if(!(std::abs(sg/n) < kkt_tol)) KKT = false;

		for(int j = 0; j < p && KKT; j++){
			double sj = 0.0;
			for(int i = 0; i < n; i++) sj += d[i]*x(i,j);
			sj /= n;
			double dj = delta_current(j);
			double l1 = pf1(j)*lambda1, l2 = pf2(j)*lambda2;
			if(dj > 0){
				if(!(std::abs(sj + l2*dj + l1) < kkt_tol)) KKT = false;
			}else if(dj < 0){
				if(!(std::abs(sj + l2*dj - l1) < kkt_tol)) KKT = false;
			}else{
				if(!(std::abs(sj) < l1 + kkt_tol)) KKT = false;
			}
		}
	}

	// beta and sigma on the original scale of the predictors (d0 and delta are returned on the
	// standardized scale because they are only used for warm starts)
	NumericVector beta(p);
	double beta0 = delta_0_current/gamma_current;
	for(int j = 0; j < p; j++){
		beta(j) = delta_current(j)/gamma_current;
	}
	if(standardize){
		for(int j = 0; j < p; j++){
			beta(j) = beta(j)/colsds(j);
		}
		beta0 -= sum(beta*colmeans);
	}
	beta0 += left;

	return List::create(
	Named("d0") = delta_0_current,
	Named("delta") = delta_current,
	Named("gamma") = gamma_current,
	Named("b0") = beta0,
	Named("beta") = beta,
	Named("sigma") = 1/gamma_current,
	Named("KKT") = KKT,
	Named("converged") = converged,
	Named("iter") = iter
	);
}
