#include "GPR.h"

#include <cmath>
#include <cctype>
#include <limits>
#include <stdexcept>
#include <algorithm>
#include <numeric>
#include <iostream>
#include <thread>
#include <exception>
#include <mutex>
#include <tuple>

using namespace std;

GPKernel gpr_kernel_from_string(const string& s)
{
	string c;
	for (char ch : s)
	{
		if (ch == ' ' || ch == '-' || ch == '_' || ch == '/')
			continue;
		c.push_back((char)tolower((unsigned char)ch));
	}
	if (c == "squaredexponential" || c == "gaussian" || c == "se" || c == "sqexp" || c == "rbf")
		return GPKernel::SquaredExponential;
	if (c == "exponential" || c == "exp" || c == "matern12")
		return GPKernel::Exponential;
	if (c == "matern32")
		return GPKernel::Matern32;
	if (c == "matern52")
		return GPKernel::Matern52;
	throw runtime_error("gpr_kernel_from_string(): unrecognized kernel '" + s +
		"' (expected one of: squared_exponential, exponential, matern32, matern52)");
}

string gpr_kernel_to_string(GPKernel k)
{
	switch (k)
	{
	case GPKernel::SquaredExponential: return "squared_exponential";
	case GPKernel::Exponential: return "exponential";
	case GPKernel::Matern32: return "matern32";
	case GPKernel::Matern52: return "matern52";
	}
	return "squared_exponential";
}

double GPutils::dbl_eps()
{
	return numeric_limits<double>::epsilon();
}

double GPutils::gamma_p(double a, double x)
	{
		if (x <= 0.0)
			return 0.0;
		double gln = lgamma(a);
		if (x < a + 1.0)
		{
			double ap = a;
			double sum = 1.0 / a;
			double del = sum;
			for (int n = 0; n < 1000; n++)
			{
				ap += 1.0;
				del *= x / ap;
				sum += del;
				if (fabs(del) < fabs(sum) * 1.0e-15)
					break;
			}
			return sum * exp(-x + a * log(x) - gln);
		}
		else
		{
			double tiny = 1.0e-300;
			double b = x + 1.0 - a;
			double c = 1.0 / tiny;
			double dd = 1.0 / b;
			double h = dd;
			for (int i = 1; i <= 1000; i++)
			{
				double an = -i * (i - a);
				b += 2.0;
				dd = an * dd + b;
				if (fabs(dd) < tiny) dd = tiny;
				c = b + an / c;
				if (fabs(c) < tiny) c = tiny;
				dd = 1.0 / dd;
				double del = dd * c;
				h *= del;
				if (fabs(del - 1.0) < 1.0e-15)
					break;
			}
			double q = exp(-x + a * log(x) - gln) * h;
			return 1.0 - q;
		}
	}

double GPutils::gamma_logpdf_rate(double x, double a, double b)
	{
		if (x <= 0.0 || a <= 0.0 || b <= 0.0)
			return 0.0;
		return (a - 1.0) * log(x) - b * x + a * log(b) - lgamma(a);
	}

double GPutils::quantile(vector<double> v, double q)
	{
		if (v.empty())
			return 0.0;
		sort(v.begin(), v.end());
		if (v.size() == 1)
			return v[0];
		double pos = q * (double)(v.size() - 1);
		int lo = (int)floor(pos);
		int hi = (int)ceil(pos);
		double frac = pos - (double)lo;
		return v[lo] * (1.0 - frac) + v[hi] * frac;
	}

double GPutils::brent_fmin(double ax, double bx, const function<double(double)>& f, double tol)
{
	const double golden = (3.0 - sqrt(5.0)) * 0.5;
	const double eps = sqrt(dbl_eps());
	double tol3 = tol / 3.0;

	double a = ax, b = bx;
	double x = a + golden * (b - a);
	double v = x, w = x;
	double fx = f(x);
	double fv = fx, fw = fx;
	double dstep = 0.0, e = 0.0;

	for (int iter = 0; iter < 1000; iter++)
	{
		double xm = (a + b) * 0.5;
		double tol1 = eps * fabs(x) + tol3;
		double t2 = tol1 * 2.0;
		if (fabs(x - xm) <= t2 - (b - a) * 0.5)
			break;

		bool use_golden = true;
		if (fabs(e) > tol1)
		{
			double r = (x - w) * (fx - fv);
			double q = (x - v) * (fx - fw);
			double p = (x - v) * q - (x - w) * r;
			q = (q - r) * 2.0;
			if (q > 0.0)
				p = -p;
			else
				q = -q;
			r = e;
			e = dstep;
			if (!((fabs(p) >= fabs(q * 0.5 * r)) || (p <= q * (a - x)) || (p >= q * (b - x))))
			{
				use_golden = false;
				dstep = p / q;
				double u = x + dstep;
				if ((u - a < t2) || (b - u < t2))
					dstep = copysign(tol1, xm - x);
			}
		}
		if (use_golden)
		{
			e = (x < xm) ? (b - x) : (a - x);
			dstep = golden * e;
		}

		double u = x + ((fabs(dstep) < tol1) ? copysign(tol1, dstep) : dstep);
		double fu = f(u);

		if (fu <= fx)
		{
			if (u < x) b = x; else a = x;
			v = w; w = x; x = u;
			fv = fw; fw = fx; fx = fu;
		}
		else
		{
			if (u < x) a = u; else b = u;
			if (fu <= fw || w == x)
			{
				v = w; w = u;
				fv = fw; fw = fu;
			}
			else if (fu <= fv || v == x || v == w)
			{
				v = u; fv = fu;
			}
		}
	}
	return x;
}

Eigen::MatrixXd GPutils::distance(const Eigen::MatrixXd& X1, const Eigen::MatrixXd& X2)
	{
		Eigen::VectorXd n1 = X1.rowwise().squaredNorm();
		Eigen::VectorXd n2 = X2.rowwise().squaredNorm();
		Eigen::MatrixXd D = (-2.0 * (X1 * X2.transpose()));
		D.colwise() += n1;
		D.rowwise() += n2.transpose();
		return D.cwiseMax(0.0);
	}

Eigen::MatrixXd GPutils::covar(const Eigen::MatrixXd& X1, const Eigen::MatrixXd& X2, double d, GPKernel kernel)
	{
		// distance() returns SQUARED euclidean distances
		Eigen::ArrayXXd Dsq = distance(X1, X2).array();
		switch (kernel)
		{
		case GPKernel::SquaredExponential:
			// k = exp(-r^2 / d)
			return (-Dsq / d).exp().matrix();
		case GPKernel::Exponential:
		{
			// k = exp(-r / d)
			Eigen::ArrayXXd r = Dsq.max(0.0).sqrt();
			return (-r / d).exp().matrix();
		}
		case GPKernel::Matern32:
		{
			// k = (1 + sqrt(3) r / d) exp(-sqrt(3) r / d)
			const double sqrt3 = sqrt(3.0);
			Eigen::ArrayXXd a = (sqrt3 / d) * Dsq.max(0.0).sqrt();
			return ((1.0 + a) * (-a).exp()).matrix();
		}
		case GPKernel::Matern52:
		{
			// k = (1 + sqrt(5) r / d + 5 r^2 / (3 d^2)) exp(-sqrt(5) r / d)
			const double sqrt5 = sqrt(5.0);
			Eigen::ArrayXXd a = (sqrt5 / d) * Dsq.max(0.0).sqrt();
			return ((1.0 + a + (5.0 / (3.0 * d * d)) * Dsq) * (-a).exp()).matrix();
		}
		}
		return (-Dsq / d).exp().matrix();
	}

Eigen::MatrixXd GPutils::covar_symm(const Eigen::MatrixXd& X, double d, double g, GPKernel kernel)
{
	Eigen::MatrixXd K = covar(X, X, d, kernel);
	for (int i = 0; i < K.rows(); i++)
		K(i, i) += g;
	return K;
}

void GPutils::diff_covar_symm(const Eigen::MatrixXd& X, double d, GPKernel kernel, Eigen::MatrixXd& dK, Eigen::MatrixXd& d2K)
{
	int n = (int)X.rows();
	double d2 = d * d;
	Eigen::ArrayXXd Dsq = distance(X, X).array().max(0.0);
	Eigen::ArrayXXd D = Dsq.sqrt();
	dK.resize(n, n);
	d2K.resize(n, n);
	for (int i = 0; i < n; i++)
	{
		for (int j = 0; j < n; j++)
		{
			if (i == j)
			{
				dK(i, j) = 0.0;
				d2K(i, j) = 0.0;
				continue;
			}
			double dsq = Dsq(i, j);
			double dist = D(i, j);
			double dk = 0.0, d2k = 0.0;
			switch (kernel)
			{
			case GPKernel::SquaredExponential:
			{
				double exp_term = exp(-dsq / d);
				dk = dsq * exp_term / d2;
				d2k = dk * (dsq - 2.0 * d) / d2;
				break;
			}
			case GPKernel::Exponential:
			{
				double exp_term = exp(-dist / d);
				dk = dist * exp_term / d2;
				d2k = dk * (dist - 2.0 * d) / d2;
				break;
			}
			case GPKernel::Matern32:
			{
				const double sqrt3 = sqrt(3.0);
				double sqrt3_D_d = sqrt3 * dist / d;
				double exp_term = exp(-sqrt3_D_d);
				dk = 3.0 * dsq * exp_term / (d * d * d);
				d2k = 3.0 * dsq * exp_term * (sqrt3_D_d - 3.0) / (d * d * d * d);
				break;
			}
			case GPKernel::Matern52:
			{
				const double sqrt5 = sqrt(5.0);
				double sqrt5_D_d = sqrt5 * dist / d;
				double D2_d2 = dsq / d2;
				double exp_term = exp(-sqrt5_D_d);
				dk = 5.0 * dsq * (1.0 + sqrt5_D_d) * exp_term / (3.0 * d * d * d);
				d2k = 5.0 * dsq * exp_term / (3.0 * d2 * d2)
					* (5.0 * D2_d2 - 3.0 * (1.0 + sqrt5_D_d));
				break;
			}
			}
			dK(i, j) = dk;
			d2K(i, j) = d2k;
		}
	}
}

Eigen::VectorXd GPutils::dk_dx(const Eigen::RowVectorXd& xref, const Eigen::MatrixXd& X,
	int dim, double d, GPKernel kernel)
{
	// derivative of the covariance vector k(xref, X) w.r.t. coordinate
	// 'dim' of the single reference point xref
	int n = (int)X.rows();
	Eigen::MatrixXd xr = xref;
	Eigen::ArrayXd Dsq = distance(xr, X).row(0).transpose().array().max(0.0);
	Eigen::ArrayXd D = Dsq.sqrt();
	Eigen::ArrayXd xdiff = (Eigen::ArrayXd::Constant(n, xref(dim)) - X.col(dim).array());
	Eigen::ArrayXd dk(n);
	switch (kernel)
	{
	case GPKernel::SquaredExponential:
	{
		Eigen::ArrayXd k = (-Dsq / d).exp();
		dk = -2.0 * k * xdiff / d;
		break;
	}
	case GPKernel::Exponential:
	{
		Eigen::ArrayXd k = (-D / d).exp();
		Eigen::ArrayXd Dsafe = D.max(dbl_eps());
		dk = -k * xdiff / (d * Dsafe);
		break;
	}
	case GPKernel::Matern32:
	{
		const double sqrt3 = sqrt(3.0);
		Eigen::ArrayXd a = (sqrt3 / d) * D;
		dk = -3.0 * xdiff * (-a).exp() / (d * d);
		break;
	}
	case GPKernel::Matern52:
	{
		const double sqrt5 = sqrt(5.0);
		Eigen::ArrayXd a = (sqrt5 / d) * D;
		dk = -5.0 * xdiff * (1.0 + a) * (-a).exp() / (3.0 * d * d);
		break;
	}
	default:
	{
		Eigen::ArrayXd k = (-Dsq / d).exp();
		dk = -2.0 * k * xdiff / d;
		break;
	}
	}
	return dk.matrix();
}

double GPutils::gamma_quantile(double a, double p)
{
	if (p <= 0.0)
		return 0.0;
	if (p >= 1.0)
		return a + 10.0 * sqrt(a) + 100.0;
	double lo = 0.0;
	double hi = a + 10.0 * sqrt(a) + 100.0;
	for (int k = 0; k < 100 && gamma_p(a, hi) < p; k++)
		hi *= 2.0;
	double mid = 0.5 * (lo + hi);
	for (int it = 0; it < 200; it++)
	{
		mid = 0.5 * (lo + hi);
		double val = gamma_p(a, mid);
		if (fabs(val - p) < 1.0e-12)
			break;
		if (val < p)
			lo = mid;
		else
			hi = mid;
	}
	return mid;
}

GPPrior GPutils::darg(double d_start, const Eigen::MatrixXd& X, GPKernel kernel, int samp_size,
	double d_min, double d_max)
{
	GPPrior p;
	Eigen::MatrixXd Xs = X;
	if (X.rows() > samp_size)
	{
		//every k-th row rather than the first samp_size rows, so ordered designs (grids,
		//sorted samples) still give the full spread of distances
		Xs.resize(samp_size, X.cols());
		double stride = (double)X.rows() / (double)samp_size;
		for (int i = 0; i < samp_size; i++)
			Xs.row(i) = X.row((int)(i * stride));
	}
	Eigen::MatrixXd D = distance(Xs, Xs);
	//distance() gives squared distances, which is what d scales for the squared exponential
	//kernel (exp(-r^2/d)).  the other kernels scale plain distance (exp(-r/d)), so the start,
	//bounds and prior for d have to come from r, not r^2
	if (kernel != GPKernel::SquaredExponential)
		D = D.cwiseSqrt();
	vector<double> dvals;
	double dmin = numeric_limits<double>::max();
	double dmax = 0.0;
	for (int i = 0; i < D.rows(); i++)
		for (int j = i + 1; j < D.cols(); j++)
		{
			double val = D(i, j);
			if (val > 0.0)
			{
				dvals.push_back(val);
				dmin = min(dmin, val);
				dmax = max(dmax, val);
			}
		}
	if (dvals.empty())
	{
		dmin = sqrt(dbl_eps());
		dmax = 1.0;
	}

	if (d_start > 0.0)
	{
		p.start = d_start;
		p.min = d_start;
		p.max = d_start;
		p.mle = false;
		p.ab0 = 0.0;
		p.ab1 = 0.0;
		return p;
	}

	p.mle = true;
	p.start = quantile(dvals, 0.1);
	p.max = dmax;
	p.min = dmin / 2.0;
	if (p.min < sqrt(dbl_eps()))
		p.min = sqrt(dbl_eps());
	//bounds given by the caller replace the ones from the design
	if (d_min > 0.0)
		p.min = d_min;
	if (d_max > 0.0)
		p.max = d_max;
	if (p.min >= p.max)
	{
		stringstream ss;
		ss << "GPutils::darg(): the lower bound for the lengthscale (" << p.min
			<< ") is not below the upper bound (" << p.max << ")";
		throw runtime_error(ss.str());
	}
	if (p.start < p.min)
		p.start = p.min;
	if (p.start > p.max)
		p.start = p.max;
	p.ab0 = 1.5;
	p.ab1 = gamma_quantile(p.ab0, 0.95) / (p.max > 0.0 ? p.max : 1.0);
	return p;
}

GPPrior GPutils::garg(double g_start, const Eigen::VectorXd& Z)
{
	GPPrior p;
	double mean = Z.mean();
	vector<double> r2s(Z.size());
	for (int i = 0; i < Z.size(); i++)
		r2s[i] = (Z[i] - mean) * (Z[i] - mean);

	if (g_start > 0.0)
	{
		p.start = g_start;
		p.min = sqrt(dbl_eps());
		p.max = g_start;
		p.mle = false;
		p.ab0 = 0.0;
		p.ab1 = 0.0;
		return p;
	}

	p.mle = true;
	p.start = quantile(r2s, 0.025);
	if (p.start <= 0.0)
		p.start = sqrt(dbl_eps());
	p.min = sqrt(dbl_eps());
	p.max = *max_element(r2s.begin(), r2s.end());
	if (p.max <= p.min)
		p.max = p.min * 100.0 + 1.0;
	p.ab0 = 1.5;
	double s2max = mean;
	double rmean = 0.0;
	for (double v : r2s) rmean += v;
	rmean /= (double)r2s.size();
	s2max = rmean > 0.0 ? rmean : 1.0;
	p.ab1 = gamma_quantile(p.ab0, 0.95) / s2max;
	return p;
}

vector<int> GPutils::closest_indices(int start, const Eigen::RowVectorXd& xref, const Eigen::MatrixXd& X, int close, bool sorted_flag)
{
	int n = (int)X.rows();
	Eigen::MatrixXd xr = xref;
	Eigen::MatrixXd D = distance(X, xr);
	vector<int> idx(n);
	iota(idx.begin(), idx.end(), 0);

	int keep = min(close, n);
	if (n > close)
	{
		partial_sort(idx.begin(), idx.begin() + keep, idx.end(),
			[&](int a, int b) { return D(a, 0) < D(b, 0); });
		idx.resize(keep);
	}

	if (sorted_flag)
	{
		sort(idx.begin(), idx.end(), [&](int a, int b) { return D(a, 0) < D(b, 0); });
	}
	else if (start < (int)idx.size())
	{
		nth_element(idx.begin(), idx.begin() + start, idx.end(),
			[&](int a, int b) { return D(a, 0) < D(b, 0); });
	}
	return idx;
}

Eigen::VectorXd GPutils::alc(const GP& gp, const Eigen::MatrixXd& Xcand, const Eigen::RowVectorXd& xref)
{
	const Eigen::MatrixXd& X = gp.get_X();
	const Eigen::MatrixXd& Ki = gp.get_Ki();
	double d = gp.get_d();
	double g = gp.get_g();
	double phi = gp.get_phi();
	GPKernel kernel = gp.get_kernel();
	int n = (int)X.rows();
	int ncand = (int)Xcand.rows();
	double df = (double)n;

	Eigen::MatrixXd xr = xref;
	Eigen::MatrixXd kref = covar(xr, X, d, kernel);
	Eigen::RowVectorXd kvec = kref.row(0);

	Eigen::MatrixXd kx = covar(X, Xcand, d, kernel);
	Eigen::MatrixXd kxy = covar(Xcand, xr, d, kernel);
	Eigen::MatrixXd gvec = kx.transpose() * Ki;
	Eigen::VectorXd mui(ncand);
	for (int c = 0; c < ncand; c++)
	{
		double dot = kx.col(c).dot(gvec.row(c).transpose());
		mui[c] = 1.0 + g - dot;
	}

	Eigen::VectorXd scores = Eigen::VectorXd::Constant(ncand, -numeric_limits<double>::infinity());
	//only the ranking of the scores matters, and n/(n-2) is negative (n=1) or infinite (n=2)
	//for a tiny design, which would flip or flatten the ranking
	double dfrat = (df > 2.0) ? df / (df - 2.0) : 1.0;
	for (int c = 0; c < ncand; c++)
	{
		if (mui[c] <= dbl_eps())
				continue;
		Eigen::RowVectorXd gc = -gvec.row(c) / mui[c];
		double dotp = gc.dot(kvec);
		double kxyc = kxy(c, 0);
		double ktKikx = dotp * dotp * mui[c] + 2.0 * dotp * kxyc + (kxyc * kxyc) / mui[c];
		double zphi = phi * ktKikx;
		double ts2 = zphi / df;
		scores[c] = ts2 * dfrat;
	}
	return scores;
}

void GPutils::optimize_parameters(GP& gp, const GPPrior& dp, const GPPrior& gp_, int verb)
{
	double dab[2] = { dp.ab0, dp.ab1 };
	double gab[2] = { gp_.ab0, gp_.ab1 };
	if (dp.mle && gp_.mle)
	{
		if (!gp.has_dK())
			gp.new_dK();
		gp.jmle(dp.min, dp.max, gp_.min, gp_.max, dab, gab, verb);
	}
	else if (dp.mle)
	{
		if (!gp.has_dK())
			gp.new_dK();
		gp.mle(true, dp.min, dp.max, dab, verb);
	}
	else if (gp_.mle)
		gp.mle(false, gp_.min, gp_.max, gab, verb);
}

void GP::build(const Eigen::MatrixXd& X_, const Eigen::VectorXd& Z_, double d_, double g_, GPKernel kernel_)
{
	X = X_;
	Z = Z_;
	d = d_;
	g = g_;
	kernel = kernel_;
	has_dK_ = false;
	dK.resize(0, 0);
	d2K.resize(0, 0);
	dK_d = -1.0;
	refresh();
}

void GP::refresh()
{
	int n = (int)X.rows();
	if (n == 0)
		throw runtime_error("GP::refresh(): empty design");
	K = GPutils::covar_symm(X, d, g, kernel);
	Eigen::LLT<Eigen::MatrixXd> llt(K);
	if (llt.info() != Eigen::Success)
		throw runtime_error("GP::refresh(): covariance not positive definite");
	Eigen::MatrixXd L = llt.matrixL();
	ldetK = 2.0 * L.diagonal().array().log().sum();
	//the likelihood only needs the cholesky - the explicit inverse is most of the cost and
	//brent never uses it
	if (!lik_only)
		Ki = llt.solve(Eigen::MatrixXd::Identity(n, n));
	KiZ = llt.solve(Z);
	phi = Z.dot(KiZ);
	if (phi <= 0.0)
		phi = numeric_limits<double>::min();
	if (has_dK_ && (dK_d != d))
		refresh_dK();
}

void GP::refresh_dK()
{
	GPutils::diff_covar_symm(X, d, kernel, dK, d2K);
	dK_d = d;
}

void GP::new_dK()
{
	if (has_dK_)
		return;
	refresh_dK();
	has_dK_ = true;
}

void GP::delete_dK()
{
	has_dK_ = false;
	dK.resize(0, 0);
	d2K.resize(0, 0);
}

void GP::update_params(double d_, double g_)
{
	d = d_;
	g = g_;
	refresh();
}

void GP::add_point(const Eigen::RowVectorXd& x, double z)
{
	//add one design point by updating Ki, phi and log det K directly (block inverse) instead
	//of a fresh cholesky.  K itself is not kept up to date - the next refresh rebuilds it
	int n = (int)X.rows();
	Eigen::MatrixXd xm = x;
	Eigen::VectorXd kstar = GPutils::covar(X, xm, d, kernel).col(0);
	Eigen::VectorXd Kik = Ki * kstar;
	double mu = 1.0 + g - kstar.dot(Kik);
	if (mu <= 0.0)
	{
		//numerically singular - fall back to a full rebuild, which throws if K really isn't pd
		Eigen::MatrixXd Xn = x;
		Eigen::VectorXd Zn(1);
		Zn[0] = z;
		update(Xn, Zn);
		return;
	}
	Eigen::VectorXd gv = -Kik / mu;
	Eigen::MatrixXd Kin(n + 1, n + 1);
	Kin.topLeftCorner(n, n) = Ki + mu * gv * gv.transpose();
	Kin.col(n).head(n) = gv;
	Kin.row(n).head(n) = gv.transpose();
	Kin(n, n) = 1.0 / mu;
	Ki.swap(Kin);
	X.conservativeResize(n + 1, Eigen::NoChange);
	X.row(n) = x;
	Z.conservativeResize(n + 1);
	Z[n] = z;
	KiZ = Ki * Z;
	phi = Z.dot(KiZ);
	if (phi <= 0.0)
		phi = numeric_limits<double>::min();
	ldetK += log(mu);
	K.resize(0, 0);
	if (has_dK_)
		delete_dK();
	dK_d = -1.0;
}

void GP::update(const Eigen::MatrixXd& X_new, const Eigen::VectorXd& Z_new)
{
	Eigen::MatrixXd Xn(X.rows() + X_new.rows(), X.cols());
	Xn << X, X_new;
	Eigen::VectorXd Zn(Z.size() + Z_new.size());
	Zn << Z, Z_new;
	X = Xn;
	Z = Zn;
	dK_d = -1.0;
	refresh();
}

double GP::log_likelihood(const double* dab, const double* gab) const
{
	int n = (int)X.rows();
	double llik = -0.5 * ((double)n * log(0.5 * phi) + ldetK);
	if (d > 0.0 && dab != nullptr && dab[0] > 0.0 && dab[1] > 0.0)
		llik += GPutils::gamma_logpdf_rate(d, dab[0], dab[1]);
	if (g > 0.0 && gab != nullptr && gab[0] > 0.0 && gab[1] > 0.0)
		llik += GPutils::gamma_logpdf_rate(g, gab[0], gab[1]);
	return llik;
}

pair<double, double> GP::derivatives(bool lengthscale, const double* ab) const
{
	if (lengthscale && !has_dK_)
		throw runtime_error("GP::derivatives(): derivative matrices not initialized");
	int n = (int)X.rows();
	double th = lengthscale ? d : g;

	double dlp = 0.0, d2lp = 0.0;
	if (ab != nullptr && ab[0] > 0.0 && ab[1] > 0.0)
	{
		dlp = (ab[0] - 1.0) / th - ab[1];
		d2lp = -(ab[0] - 1.0) / (th * th);
	}

	double dllik = dlp;
	double d2llik = d2lp;

	if (!lengthscale)
	{
		//nugget: dK/dg is the identity and d2K/dg2 is zero (laGP's dllikGP_nug)
		double tr_Ki = Ki.trace();
		double tr_KiKi = Ki.squaredNorm(); //Ki is symmetric, so trace(Ki Ki) = sum of squares
		Eigen::VectorXd KiKiZ = Ki * KiZ;
		dllik -= 0.5 * tr_Ki;
		d2llik += 0.5 * tr_KiKi;
		d2llik -= (double)n * KiZ.dot(KiKiZ) / phi;
		double phirat = KiZ.squaredNorm() / phi;
		d2llik += 0.5 * (double)n * phirat * phirat;
		dllik += 0.5 * (double)n * phirat;
		return { dllik, d2llik };
	}

	//Ki, dK and d2K are symmetric, so trace(A B) is the elementwise sum of A and B, and only one
	//n x n product (A = Ki dK) is needed
	Eigen::MatrixXd A = Ki * dK;
	double tr_KidK = (Ki.array() * dK.array()).sum();
	double tr_Kid2K = (Ki.array() * d2K.array()).sum();
	double tr_AA = (A.array() * A.transpose().array()).sum();
	dllik -= 0.5 * tr_KidK;
	d2llik -= 0.5 * (tr_Kid2K - tr_AA);

	//(2 dK Ki dK - d2K) KiZ, as matrix-vector products
	Eigen::VectorXd v1 = dK * KiZ;
	Eigen::VectorXd KiZtwo = 2.0 * (dK * (Ki * v1)) - d2K * KiZ;
	d2llik -= 0.5 * (double)n * KiZ.dot(KiZtwo) / phi;

	double phirat = KiZ.dot(v1) / phi;
	d2llik += 0.5 * (double)n * phirat * phirat;
	dllik += 0.5 * (double)n * phirat;

	return { dllik, d2llik };
}

double GP::optimize(bool lengthscale, double tmin, double tmax, const double* ab, int verb)
{
	if (tmin >= tmax)
		return lengthscale ? d : g;

	const double* dab = lengthscale ? ab : nullptr;
	const double* gab = lengthscale ? nullptr : ab;

	double lo = tmin, hi = tmax;
	double th = lengthscale ? d : g;
	double tnew = th;
	for (int outer = 0; outer < 100; outer++)
	{
		auto objective = [&](double xval) -> double {
			try
			{
				lik_only = true;
				if (lengthscale)
					update_params(xval, g);
				else
					update_params(d, xval);
				lik_only = false;
				return -log_likelihood(dab, gab);
			}
			catch (...)
			{
				lik_only = false;
				return numeric_limits<double>::max();
			}
		};
		tnew = GPutils::brent_fmin(lo, hi, objective, GPutils::dbl_eps());
		if (lo < tnew && tnew < hi)
			break;
		if (tnew <= lo)
			lo *= 2.0;
		else
			hi *= 0.5;
		if (lo >= hi)
			break;
	}
	if (lengthscale)
		update_params(tnew, g);
	else
		update_params(d, tnew);
	if (verb > 0)
		cout << "    gpr opt: " << (lengthscale ? "d=" : "g=") << tnew
			<< " llik=" << log_likelihood(dab, gab) << endl;
	return tnew;
}

double GP::mle(bool lengthscale, double tmin, double tmax, const double* ab, int verb, int* n_its)
{
	if (n_its != nullptr)
		*n_its = 0;
	if (tmin >= tmax)
		return lengthscale ? d : g;

	const double* dab = lengthscale ? ab : nullptr;
	const double* gab = lengthscale ? nullptr : ab;

	double th = lengthscale ? d : g;
	if (!lengthscale && fabs(th - tmin) < GPutils::dbl_eps())
		return th;

	int its = 0;
	bool restored_dK = false;
	double llik_init = log_likelihood(dab, gab);
	double llik_new = -numeric_limits<double>::infinity();
	bool goto_mledone = false;

	while (true)
	{
		while (true)
		{
			llik_new = -numeric_limits<double>::infinity();
			while (true)
			{
				double dllik, d2llik;
				if (lengthscale)
				{
					if (!has_dK_)
						throw runtime_error("GP::mle(): dK required for lengthscale Newton MLE");
					tie(dllik, d2llik) = derivatives(true, dab);
				}
				else
					tie(dllik, d2llik) = derivatives(false, gab);

				if (fabs(dllik) < GPutils::dbl_eps())
				{
					if (its == 0)
					{
						if (n_its != nullptr)
							*n_its = its;
						return th;
					}
					break;
				}

				double rat = dllik / d2llik;
				double adj = 1.0;
				its++;
				bool wrong_way = (dllik < 0.0 && rat < 0.0) || (dllik > 0.0 && rat > 0.0);
				double tnew = th;
				if (wrong_way)
				{
					if (has_dK_ && !restored_dK)
					{
						delete_dK();
						restored_dK = true;
					}
					th = optimize(lengthscale, tmin, tmax, ab, verb);
					goto_mledone = true;
					break;
				}
				else
					tnew = th - adj * rat;

				while ((tnew <= tmin || tnew >= tmax) && adj > GPutils::dbl_eps())
				{
					adj *= 0.5;
					tnew = th - adj * rat;
				}
				if (tnew <= tmin || tnew >= tmax)
				{
					if (has_dK_ && !restored_dK)
					{
						delete_dK();
						restored_dK = true;
					}
					th = optimize(lengthscale, tmin, tmax, ab, verb);
					goto_mledone = true;
					break;
				}

				if (lengthscale)
					update_params(tnew, g);
				else
					update_params(d, tnew);

				//relative step test - an absolute machine-eps step is rarely reached once newton
				//is at the answer, so it used to run to the iteration limit
				if (fabs(tnew - th) < sqrt(GPutils::dbl_eps()) * max(1.0, fabs(th)))
					break;
				th = tnew;

				if (its >= 100)
				{
					if (verb > 0)
						cout << "    gpr mle warning: Newton max iterations" << endl;
					if (n_its != nullptr)
						*n_its = its;
					if (restored_dK)
						new_dK();
					return lengthscale ? d : g;
				}
			}

			if (goto_mledone)
				break;

			llik_new = log_likelihood(dab, gab);
			if (llik_new < llik_init - GPutils::dbl_eps())
			{
				if (verb > 0)
					cout << "    gpr mle llik_new = " << llik_new << endl;
				llik_new = -numeric_limits<double>::infinity();
				if (has_dK_ && !restored_dK)
				{
					delete_dK();
					restored_dK = true;
				}
				th = optimize(lengthscale, tmin, tmax, ab, verb);
				goto_mledone = true;
				break;
			}
			else
				break;
		}

		if (goto_mledone)
			break;
		break;
	}

	if (!isfinite(llik_new))
		llik_new = log_likelihood(dab, gab);

	if (restored_dK)
		new_dK();

	if (verb > 0)
		cout << "    gpr mle " << (lengthscale ? "d=" : "g=") << (lengthscale ? d : g)
			<< " llik=" << llik_new << " its=" << its << endl;
	if (n_its != nullptr)
		*n_its = its;
	return lengthscale ? d : g;
}

void GP::jmle(double dmin, double dmax, double gmin, double gmax,
	const double* dab, const double* gab, int verb)
{
	for (int i = 0; i < 100; i++)
	{
		int dit = 0, git = 0;
		mle(true, dmin, dmax, dab, verb, &dit);
		mle(false, gmin, gmax, gab, verb, &git);
		if (dit <= 1 && git <= 1)
			break;
	}
}

void GP::predict_lite(const Eigen::MatrixXd& Xref, Eigen::VectorXd& mean, Eigen::VectorXd& s2,
	Eigen::MatrixXd* dmean, Eigen::MatrixXd* ds2) const
{
	int n = (int)X.rows();
	int m = (int)X.cols();
	int nref = (int)Xref.rows();
	Eigen::MatrixXd k = GPutils::covar(Xref, X, d, kernel);
	Eigen::MatrixXd ktKi = k * Ki;
	Eigen::VectorXd ktKik = (ktKi.array() * k.array()).rowwise().sum();
	mean = ktKi * Z;
	double df = (double)n;
	double phidf = phi / df;
	s2.resize(nref);
	for (int i = 0; i < nref; i++)
	{
		double var = phidf * (1.0 + g - ktKik[i]);
		if (var < 0.0)
			var = 0.0;
		s2[i] = var;
	}

	// optional analytic gradients of the predictive mean and variance with
	// respect to the prediction-point coordinates:
	//   d(mean)/dx_j = (dk/dx_j) . (Ki Z)
	//   d(s2)/dx_j   = -2 phidf (dk/dx_j) . (Ki k_i)
	if (dmean != nullptr || ds2 != nullptr)
	{
		if (dmean != nullptr)
			dmean->setZero(nref, m);
		if (ds2 != nullptr)
			ds2->setZero(nref, m);
		for (int i = 0; i < nref; i++)
		{
			Eigen::RowVectorXd xr_i = Xref.row(i);
			Eigen::VectorXd ktKi_i = ktKi.row(i).transpose();
			for (int j = 0; j < m; j++)
			{
				Eigen::VectorXd dkv = GPutils::dk_dx(xr_i, X, j, d, kernel);
				if (dmean != nullptr)
					(*dmean)(i, j) = dkv.dot(KiZ);
				if (ds2 != nullptr)
					(*ds2)(i, j) = -2.0 * phidf * dkv.dot(ktKi_i);
			}
		}
	}
}

void GPR::full_gp_predict(const Eigen::MatrixXd& Xtrain, const Eigen::VectorXd& Ztrain,
	const Eigen::MatrixXd& Xref, double d_in, double g_in, int verb,
	Eigen::VectorXd& mean, Eigen::VectorXd& s2,
	double& d_used, double& g_used,
	Eigen::MatrixXd* dmean, Eigen::MatrixXd* ds2)
{
	GPPrior dp = GPutils::darg(d_in, Xtrain, kernel);
	GPPrior gp_ = GPutils::garg(g_in, Ztrain);

	GP gp;
	gp.build(Xtrain, Ztrain, dp.start, gp_.start, kernel);
	GPutils::optimize_parameters(gp, dp, gp_, verb);
	gp.predict_lite(Xref, mean, s2, dmean, ds2);
	d_used = gp.get_d();
	g_used = gp.get_g();
}

void GPR::local_gp_predict(const Eigen::MatrixXd& Xtrain, const Eigen::VectorXd& Ztrain,
	const Eigen::MatrixXd& Xref, int start, int end, const string& method,
	double d_in, double g_in, int verb,
	Eigen::VectorXd& mean, Eigen::VectorXd& s2, int num_threads,
	Eigen::MatrixXd* dmean, Eigen::MatrixXd* ds2)
{
	int n = (int)Xtrain.rows();
	int nref = (int)Xref.rows();
	int n_dim = (int)Xtrain.cols();
	mean.resize(nref);
	s2.resize(nref);
	if (dmean != nullptr)
		dmean->setZero(nref, n_dim);
	if (ds2 != nullptr)
		ds2->setZero(nref, n_dim);

	string m = method;
	transform(m.begin(), m.end(), m.begin(), ::tolower);
	bool is_nn = (m == "nn");

	if (end > n) end = n;
	//start >= end means no alc steps - the local design is just the end nearest points
	if (start > end) start = end;
	if (start < 1) start = 1;

	int close = min(1000 + end, n);

	GPPrior dp = GPutils::darg(d_in, Xtrain, kernel);
	GPPrior gp_ = GPutils::garg(g_in, Ztrain);

	auto predict_row = [&](int r)
	{
		Eigen::RowVectorXd xref = Xref.row(r);
		vector<int> idx = GPutils::closest_indices(start, xref, Xtrain, close, is_nn);

		GP gp;
		if (is_nn)
		{
			vector<int> sel(idx.begin(), idx.begin() + min(end, (int)idx.size()));
			Eigen::MatrixXd Xl(sel.size(), Xtrain.cols());
			Eigen::VectorXd Zl(sel.size());
			for (size_t i = 0; i < sel.size(); i++)
			{
				Xl.row(i) = Xtrain.row(sel[i]);
				Zl[i] = Ztrain[sel[i]];
			}
			gp.build(Xl, Zl, dp.start, gp_.start, kernel);
		}
		else
		{
			vector<int> cand(idx.begin() + start, idx.end());
			Eigen::MatrixXd Xinit(start, Xtrain.cols());
			Eigen::VectorXd Zinit(start);
			for (int i = 0; i < start; i++)
			{
				Xinit.row(i) = Xtrain.row(idx[i]);
				Zinit[i] = Ztrain[idx[i]];
			}
			gp.build(Xinit, Zinit, dp.start, gp_.start, kernel);

			//grow the design one point at a time by alc.  rather than recomputing the covariance
			//between every candidate and the design (and its product with Ki) at each step, keep
			//them and extend them by one column per added point, as laGP does
			int nc = (int)cand.size();
			int mdim = (int)Xtrain.cols();
			Eigen::MatrixXd Xc(nc, mdim);
			for (int c = 0; c < nc; c++)
				Xc.row(c) = Xtrain.row(cand[c]);
			double dd = gp.get_d();
			double gg = gp.get_g();
			Eigen::MatrixXd xr0 = xref;
			Eigen::MatrixXd kx(nc, end), G(nc, end); //k(cand, design) and k(cand, design) Ki
			kx.leftCols(start) = GPutils::covar(Xc, Xinit, dd, kernel);
			G.leftCols(start) = kx.leftCols(start) * gp.get_Ki();
			//k(cand, design) Ki k(design, cand), per candidate
			Eigen::VectorXd q = (G.leftCols(start).array() * kx.leftCols(start).array()).rowwise().sum();
			Eigen::VectorXd kxy = GPutils::covar(Xc, xr0, dd, kernel).col(0);
			Eigen::VectorXd kvec(end);
			kvec.head(start) = GPutils::covar(xr0, Xinit, dd, kernel).row(0).transpose();
			int nl = start;
			for (int i = start; (i < end) && (nc > 0); i++)
			{
				double df = (double)nl;
				double phi = gp.get_phi();
				//see alc(): only the ranking matters and n/(n-2) misbehaves for n <= 2
				double dfrat = (df > 2.0) ? df / (df - 2.0) : 1.0;
				int w = -1;
				double best = -numeric_limits<double>::infinity();
				for (int c = 0; c < nc; c++)
				{
					double mui = 1.0 + gg - q[c];
					if (mui <= GPutils::dbl_eps())
						continue;
					double dotp = -G.row(c).head(nl).dot(kvec.head(nl)) / mui;
					double kxyc = kxy[c];
					double sc = phi * (dotp * dotp * mui + 2.0 * dotp * kxyc + kxyc * kxyc / mui) / df * dfrat;
					if ((w < 0) || (sc > best))
					{
						best = sc;
						w = c;
					}
				}
				if (w < 0)
					w = 0;
				//rank-one update of the kept candidate quantities for the chosen point
				double mu = 1.0 + gg - q[w];
				Eigen::VectorXd kstar = kx.row(w).head(nl).transpose();
				Eigen::VectorXd ggv = -G.row(w).head(nl).transpose() / mu;
				Eigen::MatrixXd xs = Xc.row(w);
				Eigen::VectorXd kcs = GPutils::covar(Xc.topRows(nc), xs, dd, kernel).col(0);
				Eigen::VectorXd a = -(G.topLeftCorner(nc, nl) * kstar) / mu;
				Eigen::ArrayXd coef = a.array() * mu + kcs.array();
				G.topLeftCorner(nc, nl).noalias() += coef.matrix() * ggv.transpose();
				G.col(nl).head(nc) = a.array() + kcs.array() / mu;
				q.head(nc).array() += mu * a.array().square() + 2.0 * kcs.array() * a.array() + kcs.array().square() / mu;
				kx.col(nl).head(nc) = kcs;
				kvec[nl] = GPutils::covar(xr0, xs, dd, kernel)(0, 0);
				gp.add_point(Xc.row(w), Ztrain[cand[w]]);
				nl++;
				//drop the chosen candidate by moving the last one into its slot
				int last = nc - 1;
				Xc.row(w) = Xc.row(last);
				kx.row(w) = kx.row(last);
				G.row(w) = G.row(last);
				q[w] = q[last];
				kxy[w] = kxy[last];
				cand[w] = cand[last];
				nc--;
			}
		}

		GPutils::optimize_parameters(gp, dp, gp_, verb - 1);

		Eigen::VectorXd m1, s1;
		Eigen::MatrixXd xr = xref;
		Eigen::MatrixXd dm1, ds1;
		gp.predict_lite(xr, m1, s1,
			dmean != nullptr ? &dm1 : nullptr,
			ds2 != nullptr ? &ds1 : nullptr);
		mean[r] = m1[0];
		s2[r] = s1[0];
		if (dmean != nullptr)
			dmean->row(r) = dm1.row(0);
		if (ds2 != nullptr)
			ds2->row(r) = ds1.row(0);
	};

	if (num_threads < 2 || nref < 2)
	{
		for (int r = 0; r < nref; r++)
			predict_row(r);
		return;
	}

	//one eigen thread per worker.  eigen keeps this in a process-wide setting, so put it back
	//afterwards or later eigen work in the same process (an ies solve, say) stays single threaded
	int eigen_threads = Eigen::nbThreads();
	Eigen::setNbThreads(1);
	int nthreads = min(num_threads, nref);
	vector<thread> threads;
	vector<exception_ptr> eptrs(nthreads, nullptr);
	int next_row = 0;
	mutex next_lock;

	auto queue_work = [&](int tid)
	{
		try
		{
			while (true)
			{
				int r;
				{
					lock_guard<mutex> guard(next_lock);
					if (next_row >= nref)
						break;
					r = next_row;
					next_row++;
				}
				predict_row(r);
			}
		}
		catch (...)
		{
			eptrs[tid] = current_exception();
		}
	};

	for (int t = 0; t < nthreads; t++)
		threads.push_back(thread(queue_work, t));
	for (int t = 0; t < nthreads; t++)
		threads[t].join();
	Eigen::setNbThreads(eigen_threads);
	for (int t = 0; t < nthreads; t++)
		if (eptrs[t])
			rethrow_exception(eptrs[t]);
}

GPSepPrior gpr_sep_prior_from_string(const string& s)
{
	string c;
	for (char ch : s)
	{
		if (ch == ' ' || ch == '-' || ch == '_')
			continue;
		c.push_back((char)tolower((unsigned char)ch));
	}
	if (c == "none" || c == "bounds" || c == "boundsonly")
		return GPSepPrior::None;
	if (c == "gamma")
		return GPSepPrior::Gamma;
	if (c == "shrink")
		return GPSepPrior::Shrink;
	throw runtime_error("gpr_sep_prior_from_string(): unrecognized prior '" + s +
		"' (expected one of: none, gamma, shrink)");
}

string gpr_sep_prior_to_string(GPSepPrior p)
{
	switch (p)
	{
	case GPSepPrior::None: return "none";
	case GPSepPrior::Gamma: return "gamma";
	case GPSepPrior::Shrink: return "shrink";
	}
	return "gamma";
}

Eigen::MatrixXd GPSep::expand(const Eigen::MatrixXd& Xin) const
{
	int n = (int)Xin.rows();
	Eigen::MatrixXd out = Eigen::MatrixXd::Zero(n, (int)col_input.size());
	int c = 0;
	for (int j = 0; j < m; j++)
	{
		if (!is_cat[j])
		{
			out.col(c) = Xin.col(j);
			c++;
			continue;
		}
		//one column per level seen in the design, plus one for any other value.  with
		//1/sqrt(2) in the column of its level, the squared distance between two points is
		//exactly 1 if their levels differ and 0 if they dont.  two values that were not in
		//the design count as the same level as each other
		const vector<double>& lv = levels[j];
		int k = (int)lv.size();
		const double w = 1.0 / sqrt(2.0);
		for (int i = 0; i < n; i++)
		{
			int idx = k;
			for (int l = 0; l < k; l++)
				if (Xin(i, j) == lv[l])
				{
					idx = l;
					break;
				}
			out(i, c + idx) = w;
		}
		c += k + 1;
	}
	return out;
}

Eigen::VectorXd GPSep::col_scale(const Eigen::VectorXd& dvec) const
{
	//what each column of the expanded design is multiplied by so that the d = 1 kernel on the
	//result is the per-input kernel: 1/sqrt(d_j) for the squared exponential (d_j scales
	//squared distance), 1/d_j for the others
	Eigen::VectorXd sc((int)col_input.size());
	for (int c = 0; c < sc.size(); c++)
	{
		double dj = dvec[col_input[c]];
		sc[c] = (kernel == GPKernel::SquaredExponential) ? 1.0 / sqrt(dj) : 1.0 / dj;
	}
	return sc;
}

double GPSep::objective(const Eigen::VectorXd& logd, Eigen::VectorXd* grad)
{
	if (logd.size() != m)
		throw runtime_error("GPSep::objective(): expected " + to_string(m) + " log lengthscales");
	Eigen::VectorXd dv = logd.array().exp().matrix();
	Eigen::VectorXd sc = col_scale(dv);
	Eigen::MatrixXd Xs = E * sc.asDiagonal();
	gp.build(Xs, Z, 1.0, g_cur, kernel);
	fit.n_eval++;

	double pen = gp.log_likelihood(nullptr, gab);
	Eigen::VectorXd gl = Eigen::VectorXd::Zero(m); //gradient of the penalized log likelihood
	if (opts.prior == GPSepPrior::Gamma && dab[0] > 0.0 && dab[1] > 0.0)
	{
		for (int j = 0; j < m; j++)
		{
			pen += GPutils::gamma_logpdf_rate(dv[j], dab[0], dab[1]);
			gl[j] += (dab[0] - 1.0) - dab[1] * dv[j];
		}
	}
	else if (opts.prior == GPSepPrior::Shrink && opts.shrink > 0.0)
	{
		for (int j = 0; j < m; j++)
		{
			double dev = logd[j] - logd_iso;
			pen -= 0.5 * opts.shrink * dev * dev;
			gl[j] -= opts.shrink * dev;
		}
	}

	if (grad != nullptr)
	{
		//d(llik)/d(log d_j) = sum over pairs of W * dK/d(log d_j), with
		//W = 0.5 (n/phi KiZ KiZ' - Ki).  in the scaled coordinates every kernel has
		//dK/d(log d_j) = G * (scaled gap in input j)^2, where G is K itself for the squared
		//exponential and -k'(r)/r for the others
		int n = (int)Xs.rows();
		const Eigen::MatrixXd& Ki = gp.get_Ki();
		const Eigen::VectorXd& a = gp.get_KiZ();
		Eigen::MatrixXd W = (0.5 * (double)n / gp.get_phi()) * (a * a.transpose()) - 0.5 * Ki;
		Eigen::ArrayXXd Dsq = GPutils::distance(Xs, Xs).array().max(0.0);
		Eigen::ArrayXXd G;
		switch (kernel)
		{
		case GPKernel::SquaredExponential:
			G = (-Dsq).exp();
			break;
		case GPKernel::Exponential:
		{
			Eigen::ArrayXXd r = Dsq.sqrt();
			//points on top of each other have no gap in any input, so they add nothing
			G = (r > 0.0).select((-r).exp() / r.max(numeric_limits<double>::min()), 0.0);
			break;
		}
		case GPKernel::Matern32:
		{
			Eigen::ArrayXXd r = Dsq.sqrt();
			G = 3.0 * (-sqrt(3.0) * r).exp();
			break;
		}
		case GPKernel::Matern52:
		{
			Eigen::ArrayXXd r = Dsq.sqrt();
			G = (5.0 / 3.0) * (1.0 + sqrt(5.0) * r) * (-sqrt(5.0) * r).exp();
			break;
		}
		}
		//a point has no gap to itself, so the diagonal adds nothing - but round-off leaves a
		//tiny distance there, which the exponential kernel's 1/r turns into a huge number
		G.matrix().diagonal().setZero();
		Eigen::MatrixXd H = (W.array() * G).matrix();
		//sum_ik H_ik (x_i - x_k)^2 for one column x is 2 (sum_i h_i x_i^2 - x' H x), h = H 1
		Eigen::VectorXd h = H.rowwise().sum();
		Eigen::MatrixXd HX = H * Xs;
		Eigen::VectorXd q = 2.0 * (Xs.array().square().matrix().transpose() * h
			- (Xs.array() * HX.array()).colwise().sum().matrix().transpose());
		for (int c = 0; c < q.size(); c++)
			gl[col_input[c]] += q[c];
		*grad = -gl;
	}
	return -pen;
}

bool GPSep::search(const Eigen::VectorXd& lo, const Eigen::VectorXd& hi, int& n_iter)
{
	//bounded quasi-newton (bfgs) search on the log lengthscales, from the current d.
	//minimizes objective().  returns whether it stopped because it converged
	n_iter = 0;
	Eigen::VectorXd t = d.array().log().matrix().cwiseMax(lo).cwiseMin(hi);
	Eigen::VectorXd g;
	double f = objective(t, &g);
	Eigen::MatrixXd Hinv = Eigen::MatrixXd::Identity(m, m);
	bool hinv_is_identity = true;
	bool converged = false;
	int n_small = 0;
	for (int it = 0; it < opts.max_iter; it++)
	{
		//a lengthscale sitting on a bound that the search wants to push further out is held
		vector<char> held(m, 0);
		Eigen::VectorXd pg = g;
		for (int j = 0; j < m; j++)
			if ((t[j] <= lo[j] && g[j] > 0.0) || (t[j] >= hi[j] && g[j] < 0.0))
			{
				held[j] = 1;
				pg[j] = 0.0;
			}
		if (pg.cwiseAbs().maxCoeff() < 1.0e-6 * (1.0 + fabs(f)))
		{
			converged = true;
			break;
		}
		Eigen::VectorXd p = -(Hinv * pg);
		for (int j = 0; j < m; j++)
			if (held[j])
				p[j] = 0.0;
		if (p.dot(pg) >= 0.0)
		{
			Hinv = Eigen::MatrixXd::Identity(m, m);
			hinv_is_identity = true;
			p = -pg;
		}

		//backtracking line search.  the first step along the plain gradient is kept to at
		//most one unit in log space
		double step = hinv_is_identity ? min(1.0, 1.0 / pg.norm()) : 1.0;
		Eigen::VectorXd tn, gn;
		double fn = numeric_limits<double>::infinity();
		bool ok = false;
		for (int ls = 0; ls < 30; ls++)
		{
			tn = (t + step * p).cwiseMax(lo).cwiseMin(hi);
			try
			{
				fn = objective(tn, &gn);
			}
			catch (...)
			{
				//the covariance was not positive definite there - shorten the step
				fn = numeric_limits<double>::infinity();
			}
			if (isfinite(fn) && fn <= f + 1.0e-4 * g.dot(tn - t))
			{
				ok = true;
				break;
			}
			step *= 0.5;
		}
		n_iter++;
		if (!ok)
		{
			if (!hinv_is_identity)
			{
				Hinv = Eigen::MatrixXd::Identity(m, m);
				hinv_is_identity = true;
				continue;
			}
			//no downhill step left even along the gradient
			break;
		}

		Eigen::VectorXd s = tn - t;
		Eigen::VectorXd y = gn - g;
		double sy = s.dot(y);
		if (sy > 1.0e-10 * s.norm() * y.norm())
		{
			if (hinv_is_identity)
				Hinv *= sy / y.dot(y);
			double rho = 1.0 / sy;
			Eigen::VectorXd Hy = Hinv * y;
			Hinv += (rho * (1.0 + rho * y.dot(Hy))) * (s * s.transpose())
				- rho * (Hy * s.transpose() + s * Hy.transpose());
			hinv_is_identity = false;
		}
		double df = f - fn;
		t = tn;
		g = gn;
		f = fn;
		if (opts.verb > 0)
			cout << "    gpr sep search: it=" << n_iter << " pen llik=" << -f << " step=" << step << endl;
		if (df < 1.0e-9 * (1.0 + fabs(f)))
		{
			n_small++;
			if (n_small >= 2)
			{
				converged = true;
				break;
			}
		}
		else
			n_small = 0;
	}
	//leave the GP built at the result (a refused trial step may have been the last build)
	d = t.array().exp().matrix();
	objective(t, nullptr);
	return converged;
}

void GPSep::build(const Eigen::MatrixXd& X_, const Eigen::VectorXd& Z_, GPKernel kernel_,
	const Eigen::VectorXd& d_in, double g_in, const vector<int>& categorical,
	const GPSepOptions& opts_, const Eigen::VectorXd& d_start)
{
	if (X_.rows() == 0 || X_.cols() == 0)
		throw runtime_error("GPSep::build(): empty design");
	if (Z_.size() != X_.rows())
		throw runtime_error("GPSep::build(): the design has " + to_string(X_.rows()) +
			" points but there are " + to_string(Z_.size()) + " responses");
	m = (int)X_.cols();
	kernel = kernel_;
	opts = opts_;
	Z = Z_;
	fit = GPSepFit();
	if (!categorical.empty() && (int)categorical.size() != m)
		throw runtime_error("GPSep::build(): expected one category flag per input (" + to_string(m) +
			"), got " + to_string(categorical.size()));
	if (d_in.size() > 0 && d_in.size() != m)
		throw runtime_error("GPSep::build(): expected one lengthscale per input (" + to_string(m) +
			"), got " + to_string(d_in.size()));
	if (d_start.size() > 0 && d_start.size() != m)
		throw runtime_error("GPSep::build(): expected one starting lengthscale per input (" + to_string(m) +
			"), got " + to_string(d_start.size()));
	for (int j = 0; j < d_in.size(); j++)
		if (!(d_in[j] > 0.0) || !isfinite(d_in[j]))
			throw runtime_error("GPSep::build(): fixed lengthscales must all be > 0");
	for (int j = 0; j < d_start.size(); j++)
		if (!(d_start[j] > 0.0) || !isfinite(d_start[j]))
			throw runtime_error("GPSep::build(): starting lengthscales must all be > 0");

	is_cat.assign(m, 0);
	levels.assign(m, vector<double>());
	col_input.clear();
	for (int j = 0; j < m; j++)
	{
		if (!categorical.empty() && categorical[j] != 0)
		{
			is_cat[j] = 1;
			vector<double> lv(X_.col(j).data(), X_.col(j).data() + X_.rows());
			sort(lv.begin(), lv.end());
			lv.erase(unique(lv.begin(), lv.end()), lv.end());
			levels[j] = lv;
			for (size_t l = 0; l < lv.size() + 1; l++)
				col_input.push_back(j);
		}
		else
			col_input.push_back(j);
	}
	E = expand(X_);

	GPPrior gprior = GPutils::garg(g_in, Z);
	gab[0] = gprior.ab0;
	gab[1] = gprior.ab1;
	g_cur = gprior.start;
	dab[0] = 0.0;
	dab[1] = 0.0;
	logd_iso = 0.0;

	if (d_in.size() > 0)
	{
		//lengthscales given: build there, and estimate the nugget if asked
		d = d_in;
		objective(d.array().log().matrix(), nullptr);
		if (gprior.mle)
		{
			gp.mle(false, gprior.min, gprior.max, gab, opts.verb);
			g_cur = gp.get_g();
		}
		fit.llik = gp.log_likelihood(nullptr, nullptr);
		fit.pen_llik = gp.log_likelihood(nullptr, gab);
		return;
	}

	//the single lengthscale fit: where the search starts, what the shrink prior pulls toward,
	//and the fit to compare the result with
	fit.estimated = true;
	GPPrior dp = GPutils::darg(0.0, E, kernel);
	{
		GP iso;
		iso.build(E, Z, dp.start, gprior.start, kernel);
		GPutils::optimize_parameters(iso, dp, gprior, opts.verb);
		fit.d_iso = iso.get_d();
		fit.g_iso = iso.get_g();
		fit.llik_iso = iso.log_likelihood(nullptr, nullptr);
	}
	g_cur = fit.g_iso;

	//bounds.  the upper one is wider than the single lengthscale gets (ten times, in units
	//of length), so an input that does not matter can be switched off
	double wide = (kernel == GPKernel::SquaredExponential) ? 100.0 : 10.0;
	fit.d_min = (opts.d_min > 0.0) ? opts.d_min : dp.min;
	fit.d_max = (opts.d_max > 0.0) ? opts.d_max : dp.max * wide;
	if (fit.d_min >= fit.d_max)
		throw runtime_error("GPSep::build(): the lower lengthscale bound must be below the upper one");
	Eigen::VectorXd lo = Eigen::VectorXd::Constant(m, log(fit.d_min));
	Eigen::VectorXd hi = Eigen::VectorXd::Constant(m, log(fit.d_max));

	if (opts.prior == GPSepPrior::Gamma)
	{
		dab[0] = dp.ab0;
		dab[1] = dp.ab1;
	}
	logd_iso = log(min(max(fit.d_iso, fit.d_min), fit.d_max));

	if (d_start.size() > 0)
		d = d_start;
	else
		d = Eigen::VectorXd::Constant(m, exp(logd_iso));

	//lengthscales and nugget take turns until neither moves
	for (int outer = 0; outer < 20; outer++)
	{
		int n_it = 0, git = 0;
		fit.converged = search(lo, hi, n_it);
		fit.n_iter += n_it;
		if (!gprior.mle)
			break;
		gp.mle(false, gprior.min, gprior.max, gab, opts.verb, &git);
		g_cur = gp.get_g();
		if (n_it <= 1 && git <= 1)
			break;
	}

	Eigen::VectorXd logd = d.array().log().matrix();
	fit.pen_llik = -objective(logd, nullptr);
	fit.llik = gp.log_likelihood(nullptr, nullptr);
	for (int j = 0; j < m; j++)
	{
		if (logd[j] <= lo[j] + 1.0e-8)
			fit.n_at_min++;
		if (logd[j] >= hi[j] - 1.0e-8)
			fit.n_at_max++;
	}
	if (opts.verb > 0)
		cout << "    gpr sep fit: llik=" << fit.llik << " (single lengthscale " << fit.llik_iso << ") g="
			<< g_cur << " its=" << fit.n_iter << " evals=" << fit.n_eval << endl;
}

void GPSep::predict(const Eigen::MatrixXd& Xref, Eigen::VectorXd& mean, Eigen::VectorXd& s2,
	Eigen::MatrixXd* dmean, Eigen::MatrixXd* ds2) const
{
	if (Xref.cols() != m)
		throw runtime_error("GPSep::predict(): prediction points have " + to_string(Xref.cols()) +
			" inputs but the GP was fitted on " + to_string(m));
	Eigen::VectorXd sc = col_scale(d);
	Eigen::MatrixXd Xs = expand(Xref) * sc.asDiagonal();
	if (dmean == nullptr && ds2 == nullptr)
	{
		gp.predict_lite(Xs, mean, s2);
		return;
	}
	//the GP gives gradients with respect to the scaled columns; one more factor of the
	//column scale gives them with respect to the inputs as given
	Eigen::MatrixXd dm, ds;
	gp.predict_lite(Xs, mean, s2, (dmean != nullptr) ? &dm : nullptr, (ds2 != nullptr) ? &ds : nullptr);
	int nref = (int)Xref.rows();
	if (dmean != nullptr)
		dmean->setZero(nref, m);
	if (ds2 != nullptr)
		ds2->setZero(nref, m);
	for (int c = 0; c < (int)col_input.size(); c++)
	{
		int j = col_input[c];
		if (is_cat[j])
			continue;
		if (dmean != nullptr)
			dmean->col(j) = dm.col(c) * sc[c];
		if (ds2 != nullptr)
			ds2->col(j) = ds.col(c) * sc[c];
	}
}
