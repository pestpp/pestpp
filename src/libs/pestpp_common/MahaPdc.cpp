#include <algorithm>
#include <numeric>
#include <limits>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include "MahaPdc.h"

using namespace std;


//copy the listed columns of m
static Eigen::MatrixXd maha_cols(const Eigen::MatrixXd& m, const vector<int>& idx)
{
	Eigen::MatrixXd s(m.rows(), idx.size());
	for (int i = 0; i < idx.size(); i++)
		s.col(i) = m.col(idx[i]);
	return s;
}


//copy the listed entries of v
static Eigen::VectorXd maha_elems(const Eigen::VectorXd& v, const vector<int>& idx)
{
	Eigen::VectorXd s(idx.size());
	for (int i = 0; i < idx.size(); i++)
		s[i] = v[idx[i]];
	return s;
}


//the cutoff the data's smallest distance is held against
static double maha_cutoff(const Eigen::VectorXd& ref_min_d2, double sigma_dist)
{
	if (sigma_dist <= 0.0)
		return ref_min_d2.maxCoeff();
	double mn = ref_min_d2.mean();
	double sd = sqrt((ref_min_d2.array() - mn).square().sum() / double(ref_min_d2.size() - 1));
	return mn + (sigma_dist * sd);
}


//C = S S^T / dof + I for one group, with S the centered sim anomalies already scaled by
//the noise std (so the noise part is I and every group is in noise units).  held as a
//thin svd of S/sqrt(dof) = U diag(sv) V^T, so C^-1 = (I - U U^T) + U diag(lam) U^T with
//lam = 1/(1+sv^2).  every quadratic form is then a sum of non-negative pieces - nothing
//big is subtracted from something big, so a noise std tiny next to the prior spread
//can't lose the digits.  S is n x N
class MahaFactor
{
public:
	MahaFactor(const Eigen::MatrixXd& S, double dof)
	{
		Eigen::BDCSVD<Eigen::MatrixXd> svd(S / sqrt(dof), Eigen::ComputeThinU | Eigen::ComputeThinV);
		Eigen::VectorXd sv = svd.singularValues();
		//directions with singular values at round off of the largest (the centering
		//direction, or a rank short of N-1) are not in the ensemble span
		double tol = 0.0;
		if (sv.size() > 0)
			tol = sv[0] * numeric_limits<double>::epsilon() * double(max(S.rows(), S.cols()));
		int m = 0;
		while ((m < sv.size()) && (sv[m] > tol))
			m++;
		U = svd.matrixU().leftCols(m);
		V = svd.matrixV().leftCols(m);
		lam = (1.0 + sv.head(m).array().square()).inverse().matrix();
	}

	//the part of each column of A in the span (U^T A) and the part outside it
	void split(const Eigen::MatrixXd& A, Eigen::MatrixXd& ua, Eigen::MatrixXd& perp) const
	{
		ua = U.transpose() * A;
		perp = A - (U * ua);
	}

	//a_i^T C^-1 a_i for each column of A, from its split
	Eigen::VectorXd quad(const Eigen::MatrixXd& ua, const Eigen::MatrixXd& perp) const
	{
		return perp.colwise().squaredNorm().transpose() + (ua.array().square().matrix().transpose() * lam);
	}

	//A^T C^-1 B, from the splits
	Eigen::MatrixXd cross(const Eigen::MatrixXd& ua, const Eigen::MatrixXd& perpa,
		const Eigen::MatrixXd& ub, const Eigen::MatrixXd& perpb) const
	{
		return (perpa.transpose() * perpb) + (ua.transpose() * lam.asDiagonal() * ub);
	}

	//a_k^T C^-1 b_k for each column pair k, from the splits
	Eigen::VectorXd paired(const Eigen::MatrixXd& ua, const Eigen::MatrixXd& perpa,
		const Eigen::MatrixXd& ub, const Eigen::MatrixXd& perpb) const
	{
		return perpa.cwiseProduct(perpb).colwise().sum().transpose() +
			(ua.cwiseProduct(ub).transpose() * lam);
	}

	//C^-1 a, from its split
	Eigen::VectorXd apply(const Eigen::VectorXd& ua, const Eigen::VectorXd& perp) const
	{
		return perp + (U * lam.cwiseProduct(ua));
	}

	//diagonal of C^-1
	Eigen::VectorXd inv_diag() const
	{
		Eigen::VectorXd outside = (1.0 - U.rowwise().squaredNorm().array()).cwiseMax(0.0).matrix();
		return outside + (U.array().square().matrix() * lam);
	}

	//for the leave-one-out downdate of realization k, 1 - g c_k^T C^-1 c_k with
	//g = N/((N-1)(N-2)) and dof = N-2.  c_k = sqrt(N-2) U diag(sv) v_k, which works out to
	//N/(N-1) (h_k + sum_i v_ki^2 lam_i), h_k = 1 - 1/N - |v_k|^2 (zero when the ensemble
	//has full rank N-1).  both terms are non-negative, so no cancellation
	Eigen::VectorXd loo_den(int N) const
	{
		Eigen::VectorXd vn = V.rowwise().squaredNorm();
		Eigen::VectorXd h = ((1.0 - (1.0 / double(N))) - vn.array()).cwiseMax(0.0).matrix();
		return (double(N) / double(N - 1)) * (h + (V.array().square().matrix() * lam));
	}

private:
	Eigen::MatrixXd U;
	Eigen::MatrixXd V;
	Eigen::VectorXd lam;
};


void maha_group_distances(const Eigen::MatrixXd& sim, const Eigen::MatrixXd& noisy,
	const Eigen::VectorXd& obsval, const Eigen::VectorXd& noise_var,
	Eigen::VectorXd& data_d2, Eigen::VectorXd& ref_min_d2, Eigen::VectorXd& z,
	bool do_ref, bool do_z)
{
	int N = (int)sim.rows();
	int n = (int)sim.cols();
	if ((noisy.rows() != N) || (noisy.cols() != n) || (obsval.size() != n) || (noise_var.size() != n))
		throw runtime_error("maha_group_distances() error: sim, noisy, obsval and noise_var sizes disagree");
	if (n == 0)
		throw runtime_error("maha_group_distances() error: no obs");
	if (N < 3)
		throw runtime_error("maha_group_distances() error: need at least 3 realizations");
	for (int i = 0; i < n; i++)
		if (!(noise_var[i] > 0.0))
			throw runtime_error("maha_group_distances() error: noise variance must be positive");
	if (!(sim.allFinite() && noisy.allFinite() && obsval.allFinite()))
		throw runtime_error("maha_group_distances() error: nan/inf in sim, noisy or obsval");

	//column form: obs down the rows, realizations across.  everything is centered on the
	//sim mean and divided by the noise std, so the distances are in noise units.  the
	//distances don't change with that scaling, only the round off does
	Eigen::VectorXd wt = noise_var.cwiseSqrt().cwiseInverse();
	Eigen::MatrixXd S = sim.transpose();
	Eigen::VectorXd sbar = S.rowwise().mean();
	S.colwise() -= sbar;
	S = wt.asDiagonal() * S;
	//the noise realization j carries is e_j = d_j - obsval, so the data residual
	//d_j - s_j = obsval - (s_j - e_j).  Y holds (s_j - e_j), centered.  the observed
	//value itself carries a measurement error too, so pseudo-data k gets one of its
	//own: P holds (s_k + e_k), centered
	Eigen::MatrixXd E = noisy.transpose();
	E.colwise() -= obsval;
	E = wt.asDiagonal() * E;
	Eigen::MatrixXd Y = S - E;
	Eigen::VectorXd d = wt.cwiseProduct(obsval - sbar);

	//data distances against the whole ensemble: C = S S^T / (N-1) + I
	MahaFactor cf(S, double(N - 1));
	Eigen::MatrixXd res = (-Y).colwise() + d;
	Eigen::MatrixXd ures, pres;
	cf.split(res, ures, pres);
	data_d2 = cf.quad(ures, pres);

	if (do_z)
	{
		//leave-one-out z at the realization nearest the data:
		//z_i = (C^-1 r)_i / sqrt((C^-1)_ii), the same in noise units as in obs units
		int jn = 0;
		data_d2.minCoeff(&jn);
		Eigen::VectorXd cdiag = cf.inv_diag();
		for (int i = 0; i < n; i++)
			if (!(cdiag[i] > 0.0))
				throw runtime_error("maha_group_distances() error: non-positive diagonal of the inverse");
		Eigen::VectorXd cres = cf.apply(ures.col(jn), pres.col(jn));
		z = cres.array() / cdiag.array().sqrt();
	}

	if (do_ref)
	{
		//pseudo-data k against realization j: residual (s_k + e_k) - (s_j - e_j), with
		//realization k left out of the covariance.  with A = S S^T, leaving k out gives
		//C_-k = A/(N-2) - g c_k c_k^T, g = N/((N-1)(N-2)), c_k the centered column k.
		//so take B = A/(N-2) + I once and each k as a sherman-morrison downdate:
		//q_-k(r) = q_B(r) + g (c_k^T B^-1 r)^2 / den_k
		Eigen::MatrixXd P = S + E;
		MahaFactor bf(S, double(N - 2));
		Eigen::MatrixXd us, ps, uy, py, up, pp;
		bf.split(S, us, ps);
		bf.split(Y, uy, py);
		bf.split(P, up, pp);
		Eigen::VectorXd qY = bf.quad(uy, py);
		Eigen::VectorXd qP = bf.quad(up, pp);
		Eigen::VectorXd hS = bf.paired(us, ps, up, pp);
		Eigen::MatrixXd GP = bf.cross(up, pp, uy, py);
		Eigen::MatrixXd GS = bf.cross(us, ps, uy, py);
		Eigen::VectorXd den = bf.loo_den(N);
		double g = double(N) / (double(N - 1) * double(N - 2));
		//a k whose downdate is still at round off is left out of the reference, rather
		//than stopping the check
		vector<double> kept;
		double q, w, d2, mn;
		for (int k = 0; k < N; k++)
		{
			if (!(den[k] > 0.0))
				continue;
			mn = numeric_limits<double>::max();
			for (int j = 0; j < N; j++)
			{
				if (j == k)
					continue;
				q = qP[k] + qY[j] - (2.0 * GP(k, j));
				w = hS[k] - GS(k, j);
				d2 = q + (g * w * w / den[k]);
				if (d2 < mn)
					mn = d2;
			}
			if (isfinite(mn))
				kept.push_back(mn);
		}
		if (kept.size() < 3)
			throw runtime_error("maha_group_distances() error: fewer than 3 usable leave-one-out reference values");
		ref_min_d2 = Eigen::Map<Eigen::VectorXd>(kept.data(), kept.size());
	}
}


MahaGroupResult maha_group_pdc(const Eigen::MatrixXd& sim, const Eigen::MatrixXd& noisy,
	const Eigen::VectorXd& obsval, const Eigen::VectorXd& noise_var, double sigma_dist,
	int min_reals)
{
	MahaGroupResult r;
	r.nobs = (int)sim.cols();
	r.nreals = (int)sim.rows();
	if (r.nobs == 0)
	{
		r.skipped = true;
		r.note = "no equality non-zero weighted obs";
		return r;
	}
	if (r.nreals < max(min_reals, 3))
	{
		r.skipped = true;
		r.note = "too few realizations";
		return r;
	}
	Eigen::VectorXd z;
	maha_group_distances(sim, noisy, obsval, noise_var, r.data_d2, r.ref_min_d2, z, true, false);
	r.data_min_d2 = r.data_d2.minCoeff(&r.nearest_real);
	r.data_mean_d2 = r.data_d2.mean();
	r.ref_mean = r.ref_min_d2.mean();
	r.ref_std = sqrt((r.ref_min_d2.array() - r.ref_mean).square().sum() / double(r.nreals - 1));
	r.ref_max = r.ref_min_d2.maxCoeff();
	r.cutoff = maha_cutoff(r.ref_min_d2, sigma_dist);
	r.flagged = r.data_min_d2 > r.cutoff;
	if (!r.flagged)
		return r;

	//greedy removal: largest |z| first, doubling the number taken per step.  if a step
	//throws, the group stays flagged with what was named so far
	vector<int> active(r.nobs);
	iota(active.begin(), active.end(), 0);
	Eigen::VectorXd dd, rr;
	bool cur_flag = true;
	int step = 0;
	try
	{
		maha_group_distances(sim, noisy, obsval, noise_var, dd, rr, z, false, true);
		while (true)
		{
			int nrem = max(1, (int)r.conflict_idx.size());
			nrem = min(nrem, (int)active.size());
			vector<int> order(active.size());
			iota(order.begin(), order.end(), 0);
			partial_sort(order.begin(), order.begin() + nrem, order.end(),
				[&z](int a, int b) { return abs(z[a]) > abs(z[b]); });
			vector<bool> take(active.size(), false);
			for (int i = 0; i < nrem; i++)
			{
				take[order[i]] = true;
				r.conflict_idx.push_back(active[order[i]]);
				r.conflict_z.push_back(z[order[i]]);
				r.conflict_step.push_back(step);
			}
			vector<int> keep;
			for (int i = 0; i < active.size(); i++)
				if (!take[i])
					keep.push_back(active[i]);
			active = keep;
			step++;
			if (active.size() == 0)
			{
				cur_flag = false;
				break;
			}
			maha_group_distances(maha_cols(sim, active), maha_cols(noisy, active), maha_elems(obsval, active),
				maha_elems(noise_var, active), dd, rr, z, true, true);
			cur_flag = dd.minCoeff() > maha_cutoff(rr, sigma_dist);
			if (!cur_flag)
				break;
		}
	}
	catch (exception& e)
	{
		cur_flag = true;
		r.note = string("naming stopped early: ") + e.what();
	}
	r.resolved = !cur_flag;
	return r;
}


vector<MahaGroupResult> maha_pdc_by_group(const Eigen::MatrixXd& sim, const Eigen::MatrixXd& noisy,
	const Eigen::VectorXd& obsval, const Eigen::VectorXd& noise_var,
	const vector<string>& group_names, const vector<vector<int>>& group_idxs,
	double sigma_dist, int min_reals)
{
	int ng = (int)group_names.size();
	if (group_idxs.size() != ng)
		throw runtime_error("maha_pdc_by_group() error: group_names and group_idxs sizes disagree");
	if ((noisy.rows() != sim.rows()) || (noisy.cols() != sim.cols()) || (obsval.size() != sim.cols()) || (noise_var.size() != sim.cols()))
		throw runtime_error("maha_pdc_by_group() error: sim, noisy, obsval and noise_var sizes disagree");
	vector<MahaGroupResult> results;
	for (int ig = 0; ig < ng; ig++)
	{
		const vector<int>& idx = group_idxs[ig];
		//a group the check can't do is skipped and says why, rather than stopping the run
		MahaGroupResult r;
		try
		{
			r = maha_group_pdc(maha_cols(sim, idx), maha_cols(noisy, idx), maha_elems(obsval, idx),
				maha_elems(noise_var, idx), sigma_dist, min_reals);
		}
		catch (exception& e)
		{
			r = MahaGroupResult();
			r.nobs = (int)idx.size();
			r.nreals = (int)sim.rows();
			r.skipped = true;
			r.failed = true;
			r.note = e.what();
		}
		r.group = group_names[ig];
		results.push_back(r);
	}
	return results;
}
