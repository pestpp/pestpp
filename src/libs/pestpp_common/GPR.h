#ifndef GPR_H_
#define GPR_H_

/*
	Gaussian Process Regression (GPR) utilities for the PEST++ suite.

	This is a C++/Eigen port of the core math in the laGPy library
	(the python port of the laGP R package).  It provides:
		- selectable isotropic covariance kernels: squared-exponential
		  (default), exponential, Matern 3/2 and Matern 5/2
		- a full Gaussian Process with predictive mean and variance
		- maximum-likelihood estimation of the lengthscale (and optionally the
		  nugget) using Newton's method with Brent fallback, matching laGPy
		- a local approximate GP (laGP) using nearest-neighbour and Active
		  Learning Cohn (ALC) greedy design selection
		- optional analytic gradients of the predictive mean and variance with
		  respect to the prediction-point coordinates
		- a full GP with one lengthscale per input and optional category inputs
		  (GPSep, at the bottom)

	The implementation is intentionally self contained and depends only on
	Eigen and the C++ standard library so that it can be reused by any tool in
	the suite.  no tool uses it yet - it is reached through the C API
	(pestpp_gp_* in pestpp-api.h) and the python bindings.

	what the lengthscale d means depends on the kernel (r is the distance
	between two points):
		squared exponential: k = exp(-r^2 / d), so d is a SQUARED lengthscale
		exponential:         k = exp(-r / d)
		matern 3/2, 5/2:     k(r / d), so d is a plain lengthscale
	the bounds and prior used when d is estimated follow the same units.
*/

#include <vector>
#include <string>
#include <functional>
#include <utility>
#include <Eigen/Dense>

using namespace std;

enum class GPKernel
{
	SquaredExponential,
	Exponential,
	Matern32,
	Matern52
};

GPKernel gpr_kernel_from_string(const string& s);
string gpr_kernel_to_string(GPKernel k);

// prior/initialization information for a GP hyper-parameter
struct GPPrior
{
	double start = 1.0; // initial value
	double min = 1.0e-6; // lower bound for optimization
	double max = 1.0e+6; // upper bound for optimization
	bool mle = false;    // whether to estimate by maximum likelihood
	double ab0 = 0.0;    // gamma prior shape (0 => no prior)
	double ab1 = 0.0;    // gamma prior rate  (0 => no prior)
};

// single Gaussian Process model (internal building block)
class GP
{
public:
	GP() {}

	// (re)build the GP from a design X (n x m) and response Z (n) using
	// lengthscale d and nugget g and the requested covariance kernel
	void build(const Eigen::MatrixXd& X_, const Eigen::VectorXd& Z_, double d_, double g_,
		GPKernel kernel_ = GPKernel::SquaredExponential);

	// update the hyper-parameters and refresh all derived quantities
	void update_params(double d_, double g_);

	// append new design point(s) and refresh
	void update(const Eigen::MatrixXd& X_new, const Eigen::VectorXd& Z_new);

	// append one design point with a block-inverse update of Ki rather than a fresh
	// cholesky (used by the local GP design)
	void add_point(const Eigen::RowVectorXd& x, double z);

	// log-likelihood (proportional), optionally including gamma priors on
	// the lengthscale (dab) and/or nugget (gab); pass nullptr to skip a prior
	double log_likelihood(const double* dab, const double* gab) const;

	// estimate a single hyper-parameter by maximizing the (penalized)
	// log-likelihood with Newton's method (Brent fallback)
	// lengthscale=true optimizes d, otherwise g.  returns the optimized value;
	// if n_its is non-null it receives the number of Newton/Brent iterations.
	double mle(bool lengthscale, double tmin, double tmax, const double* ab, int verb, int* n_its = nullptr);

	// joint (coordinate-wise) MLE of lengthscale and nugget
	void jmle(double dmin, double dmax, double gmin, double gmax, const double* dab, const double* gab, int verb);

	// allocate / clear covariance derivative matrices used by Newton MLE
	void new_dK();
	void delete_dK();
	bool has_dK() const { return has_dK_; }

	// predictive mean and variance (Student-t predictive, "lite" diagonal
	// only version) at the rows of Xref.  if dmean and/or ds2 are non-null they
	// are filled (nref x m) with the analytic gradients of the predictive mean
	// and variance with respect to the prediction-point coordinates.
	void predict_lite(const Eigen::MatrixXd& Xref, Eigen::VectorXd& mean, Eigen::VectorXd& s2,
		Eigen::MatrixXd* dmean = nullptr, Eigen::MatrixXd* ds2 = nullptr) const;

	int get_n() const { return (int)X.rows(); }
	int get_m() const { return (int)X.cols(); }
	double get_d() const { return d; }
	double get_g() const { return g; }
	double get_phi() const { return phi; }
	GPKernel get_kernel() const { return kernel; }
	const Eigen::MatrixXd& get_X() const { return X; }
	const Eigen::MatrixXd& get_Ki() const { return Ki; }
	const Eigen::VectorXd& get_KiZ() const { return KiZ; }

private:
	void refresh();
	void refresh_dK();
	std::pair<double, double> derivatives(bool lengthscale, const double* ab) const;
	double optimize(bool lengthscale, double tmin, double tmax, const double* ab, int verb);

	GPKernel kernel = GPKernel::SquaredExponential;
	Eigen::MatrixXd X; // design (n x m)
	Eigen::VectorXd Z; // response (n)
	Eigen::MatrixXd K;  // covariance (n x n)
	Eigen::MatrixXd Ki; // inverse covariance
	Eigen::VectorXd KiZ;
	Eigen::MatrixXd dK;  // dK/dd (optional, for Newton MLE)
	Eigen::MatrixXd d2K; // d2K/dd2 (optional)
	bool has_dK_ = false;
	double dK_d = -1.0; // the d that dK/d2K were built for - they only depend on d and the design
	bool lik_only = false; // refresh() skips the explicit inverse (likelihood-only evaluations)
	double ldetK = 0.0;
	double phi = 0.0;
	double d = 1.0;
	double g = 1.0e-4;
};

// internal math/helpers for GP and GPR (not used outside this module)
class GPutils
{
public:
	static double dbl_eps();

	static Eigen::MatrixXd distance(const Eigen::MatrixXd& X1, const Eigen::MatrixXd& X2);
	static Eigen::MatrixXd covar(const Eigen::MatrixXd& X1, const Eigen::MatrixXd& X2, double d, GPKernel kernel = GPKernel::SquaredExponential);
	static Eigen::MatrixXd covar_symm(const Eigen::MatrixXd& X, double d, double g, GPKernel kernel = GPKernel::SquaredExponential);

	// first and second derivatives of the symmetric covariance matrix w.r.t. the lengthscale d
	static void diff_covar_symm(const Eigen::MatrixXd& X, double d, GPKernel kernel, Eigen::MatrixXd& dK, Eigen::MatrixXd& d2K);

	// derivative of the covariance vector k(xref, X) with respect to input
	// dimension 'dim' of the (single) reference point xref; returns a length-n vector
	static Eigen::VectorXd dk_dx(const Eigen::RowVectorXd& xref, const Eigen::MatrixXd& X, int dim, double d, GPKernel kernel);

	// start, bounds and prior for d, in the units of the kernel (squared distance for the
	// squared exponential kernel, distance for the others)
	// d_min and d_max > 0 replace the bounds taken from the design's pairwise distances; the
	// gamma prior is set from the upper bound in use, as in laGP
	static GPPrior darg(double d_start, const Eigen::MatrixXd& X, GPKernel kernel, int samp_size = 1000,
		double d_min = 0.0, double d_max = 0.0);
	static GPPrior garg(double g_start, const Eigen::VectorXd& Z);

	static vector<int> closest_indices(int start, const Eigen::RowVectorXd& xref, const Eigen::MatrixXd& X, int close, bool sorted_flag);
	static Eigen::VectorXd alc(const GP& gp, const Eigen::MatrixXd& Xcand, const Eigen::RowVectorXd& xref);
	static void optimize_parameters(GP& gp, const GPPrior& dp, const GPPrior& gp_, int verb);

	static double gamma_logpdf_rate(double x, double a, double b);
	static double brent_fmin(double ax, double bx, const function<double(double)>& f, double tol);

private:
	static double gamma_p(double a, double x);
	static double quantile(vector<double> v, double q);
	static double gamma_quantile(double a, double p);
};

class GPR
{
public:
	GPR() {}
	explicit GPR(GPKernel _kernel) : kernel(_kernel) {}

	void set_kernel(GPKernel _kernel) { kernel = _kernel; }
	GPKernel get_kernel() const { return kernel; }

	// Full GP regression: build a GP on all of (Xtrain, Ztrain), optimize the
	// requested hyper-parameters and predict the mean/variance at the rows of
	// Xref.  d_in<=0 => estimate lengthscale; g_in<=0 => estimate nugget.
	// If dmean and/or ds2 are non-null they are filled (nref x m) with the
	// analytic gradients of the prediction with respect to the input coordinates.
	void full_gp_predict(const Eigen::MatrixXd& Xtrain, const Eigen::VectorXd& Ztrain,
		const Eigen::MatrixXd& Xref, double d_in, double g_in, int verb, Eigen::VectorXd& mean, Eigen::VectorXd& s2,
		double& d_used, double& g_used, Eigen::MatrixXd* dmean = nullptr, Eigen::MatrixXd* ds2 = nullptr);

	// Local approximate GP regression (laGP): for each reference row build a
	// local sub-design of size 'end' (starting from the 'start' nearest
	// neighbours and greedily adding points by 'method'), optimize the
	// hyper-parameters on that sub-design and predict.
	// Each reference row is independent; num_threads > 1 enables a dynamic
	// work queue over prediction rows (num_threads < 2 => serial).
	// If dmean and/or ds2 are non-null they are filled (nref x m) with the
	// analytic gradients of the prediction with respect to the input coordinates.
	void local_gp_predict(const Eigen::MatrixXd& Xtrain, const Eigen::VectorXd& Ztrain,
		const Eigen::MatrixXd& Xref, int start, int end, const string& method, double d_in, double g_in, int verb,
		Eigen::VectorXd& mean, Eigen::VectorXd& s2, int num_threads = 1, Eigen::MatrixXd* dmean = nullptr, Eigen::MatrixXd* ds2 = nullptr);

private:
	GPKernel kernel = GPKernel::SquaredExponential;
};

// how the per-input lengthscales are held back when they are estimated
enum class GPSepPrior
{
	None,   // bounds only
	Gamma,  // the same gamma prior the single lengthscale gets, on every lengthscale
	Shrink  // pull the log of every lengthscale toward the log of the single lengthscale fit
};

GPSepPrior gpr_sep_prior_from_string(const string& s);
string gpr_sep_prior_to_string(GPSepPrior p);

// settings for estimating per-input lengthscales
struct GPSepOptions
{
	GPSepPrior prior = GPSepPrior::Shrink;
	double shrink = 1.0;  // strength of the pull for GPSepPrior::Shrink (0 is no pull)
	double d_min = 0.0;   // lower bound for every lengthscale; <= 0 means take it from the design
	double d_max = 0.0;   // upper bound for every lengthscale; <= 0 means take it from the design
	int max_iter = 200;   // search iterations per pass
	int verb = 0;
};

// what the fit did - for judging how stable it was
struct GPSepFit
{
	bool estimated = false; // false when the lengthscales were given
	bool converged = false;
	int n_iter = 0;         // search iterations, all passes
	int n_eval = 0;         // likelihood evaluations, all passes
	double d_iso = 0.0;     // the single lengthscale fit the search starts from
	double g_iso = 0.0;
	double llik_iso = 0.0;  // log likelihood of the single lengthscale fit (no prior)
	double llik = 0.0;      // log likelihood of the result (no prior)
	double pen_llik = 0.0;  // the same with the prior - what the search maximized
	double d_min = 0.0;     // the bounds used
	double d_max = 0.0;
	int n_at_min = 0;       // how many lengthscales finished on a bound
	int n_at_max = 0;
};

/*
	a full GP with one lengthscale per input (laGP's "separable" GP), and optional
	category inputs.

	each input column is divided by its lengthscale and the single-lengthscale GP above
	is used on the result with d = 1, so the kernels, the prediction and the nugget
	estimate are the same code.  the lengthscales keep the units of the kernel:
		squared exponential: k = exp(-sum_j (x_j - x'_j)^2 / d_j)
		the others:          k(r), r = sqrt(sum_j ((x_j - x'_j) / d_j)^2)
	so with every d_j equal this is exactly the single-lengthscale GP.

	a category input counts as 0 if two points have the same value and 1 if they
	dont, whatever the values are.  for a 0/1 input that is what the plain distance
	already does, so the flag only matters for inputs with more than two levels.

	the lengthscales are estimated by a bounded quasi-newton search on log(d_j),
	starting from the single-lengthscale fit, taking turns with the nugget.
*/
class GPSep
{
public:
	GPSep() {}

	// d_in: empty means estimate; otherwise one value per input, all > 0, held fixed.
	// g_in <= 0 means estimate the nugget.
	// categorical: empty, or one flag per input (non zero marks a category input).
	// d_start: empty, or one value per input to start the search from instead of the
	// single-lengthscale fit.
	void build(const Eigen::MatrixXd& X_, const Eigen::VectorXd& Z_, GPKernel kernel_,
		const Eigen::VectorXd& d_in, double g_in, const vector<int>& categorical,
		const GPSepOptions& opts, const Eigen::VectorXd& d_start = Eigen::VectorXd());

	// same outputs as GP::predict_lite().  the gradients are with respect to the inputs
	// as given (not the scaled ones); they are zero for a category input.
	void predict(const Eigen::MatrixXd& Xref, Eigen::VectorXd& mean, Eigen::VectorXd& s2,
		Eigen::MatrixXd* dmean = nullptr, Eigen::MatrixXd* ds2 = nullptr) const;

	// the negative of the penalized log likelihood at log lengthscales logd and the current
	// nugget, and its gradient with respect to logd.  rebuilds the GP at logd.  public so
	// the gradient can be checked.
	double objective(const Eigen::VectorXd& logd, Eigen::VectorXd* grad);

	int get_n() const { return gp.get_n(); }
	int get_m() const { return m; }
	GPKernel get_kernel() const { return kernel; }
	const Eigen::VectorXd& get_d() const { return d; }
	double get_g() const { return gp.get_g(); }
	double get_phi() const { return gp.get_phi(); }
	const GPSepFit& get_fit() const { return fit; }

private:
	Eigen::MatrixXd expand(const Eigen::MatrixXd& Xin) const;
	Eigen::VectorXd col_scale(const Eigen::VectorXd& dvec) const;
	bool search(const Eigen::VectorXd& lo, const Eigen::VectorXd& hi, int& n_iter);

	GP gp;                 // on the scaled design, d = 1
	GPKernel kernel = GPKernel::SquaredExponential;
	int m = 0;             // inputs as given
	Eigen::VectorXd d;     // one lengthscale per input
	Eigen::MatrixXd E;     // design with category inputs spread over one column per level
	Eigen::VectorXd Z;
	vector<int> col_input; // which input each column of E came from
	vector<int> is_cat;    // per input
	vector<vector<double>> levels; // per input, the values seen in the design (category inputs)
	GPSepOptions opts;
	GPSepFit fit;
	double g_cur = 1.0e-4;
	double gab[2] = { 0.0, 0.0 };  // gamma prior on the nugget (0 is none)
	double dab[2] = { 0.0, 0.0 };  // gamma prior on each lengthscale
	double logd_iso = 0.0;         // shrink target
};

#endif // GPR_H_
