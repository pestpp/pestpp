#ifndef MAHAPDC_H_
#define MAHAPDC_H_

#include <string>
#include <vector>
#include <Eigen/Dense>

using namespace std;

/* Prior-data conflict by obs group, using mahalanobis distances.

For each obs group (equality, non-zero weighted obs only), the yardstick is
C = (spread of the simulated outputs over all realizations) + R, where R is the
diagonal noise variance.  Every realization gets its own distance:

    D2_j = r_j^T C^-1 r_j,   r_j = d_j - s_j

where d_j is the noisy obs realization paired with realization j (the same pairing
phi uses) and s_j is its simulated outputs.  The smallest D2_j says how close the
nearest prior realization gets to the data.

The reference for "how small should the smallest distance be" comes from the
ensemble itself: each realization k is treated as pseudo-data (s_k + e_k, its
simulated outputs plus its own noise, standing in for the measurement error the
observed values carry) and its smallest distance to the other realizations
(s_j - e_j, the same pairing as the data) is found.  So the noisy obs have to
carry real noise - the caller does not do the check with ies_no_noise.  k is left
out of the covariance when doing
this - otherwise s_k sits inside the ensemble span and always looks closer than
real data can.  Leaving k out is a rank-one change, so it is done exactly with
sherman-morrison off one extra svd rather than N refactors.

The group is in conflict when the data's smallest distance is larger than every
reference value (sigma_dist <= 0, the same "outside the whole range" meaning as the
min/max pdc check) or larger than mean + sigma_dist * std of the reference values
(sigma_dist > 0, the same meaning as the mean +/- k std pdc check).

Obs in a flagged group are named by greedy removal: take the realization nearest
the data, compute each obs' leave-one-out z (how surprising that obs is given the
other obs in the group), move the largest |z| obs to the conflict list, and check
the group again.  The number removed per step doubles (1,2,4,...) so a group where
everything is in conflict takes log2(nobs) steps, not nobs steps.

Everything is first divided by the noise std, so C becomes (scaled spread) + I and
every group is in noise units.  C is then held as a thin svd of the scaled
deviations (U, sv, V), so C^-1 = (I - U U^T) + U diag(1/(1+sv^2)) U^T and every
distance, and the leave-one-out downdate, is a sum of non-negative pieces.  That
keeps the digits when the noise std is tiny next to the prior spread, where
factoring C (or the woodbury N x N system) lost them.  The cost is one thin svd of
the n x N deviations per group, about the same as either factor.
*/

//the distances for one set of obs.  sim and noisy are nreals x nobs with rows paired
//by realization, obsval and noise_var are nobs long.  ref_min_d2 is left empty when
//do_ref is false; z is only filled when do_z is true and is evaluated at the
//realization nearest the data
void maha_group_distances(const Eigen::MatrixXd& sim, const Eigen::MatrixXd& noisy,
	const Eigen::VectorXd& obsval, const Eigen::VectorXd& noise_var,
	Eigen::VectorXd& data_d2, Eigen::VectorXd& ref_min_d2, Eigen::VectorXd& z,
	bool do_ref = true, bool do_z = false);

class MahaGroupResult
{
public:
	string group;
	int nobs = 0;
	int nreals = 0;
	bool skipped = false;
	//true when the group was skipped because the check itself threw
	bool failed = false;
	//why the group was skipped, or why naming stopped early
	string note;
	//per realization distances of the data, whole group
	Eigen::VectorXd data_d2;
	double data_min_d2 = 0.0;
	double data_mean_d2 = 0.0;
	int nearest_real = -1;
	//per pseudo-data realization smallest distance, whole group
	Eigen::VectorXd ref_min_d2;
	double ref_mean = 0.0;
	double ref_std = 0.0;
	double ref_max = 0.0;
	double cutoff = 0.0;
	bool flagged = false;
	//conflicted obs as indices into the group's columns, in removal order, with the z
	//each had when it was removed and the step it was removed at
	vector<int> conflict_idx;
	vector<double> conflict_z;
	vector<int> conflict_step;
	//true when the group is no longer flagged after the removals
	bool resolved = true;
};

//the whole check for one group: distances, flag, and greedy removal when flagged
MahaGroupResult maha_group_pdc(const Eigen::MatrixXd& sim, const Eigen::MatrixXd& noisy,
	const Eigen::VectorXd& obsval, const Eigen::VectorXd& noise_var, double sigma_dist,
	int min_reals = 4);

//every group, in the order of group_names.  sim and noisy are nreals x (all obs),
//group_idxs are column indices into them
vector<MahaGroupResult> maha_pdc_by_group(const Eigen::MatrixXd& sim, const Eigen::MatrixXd& noisy,
	const Eigen::VectorXd& obsval, const Eigen::VectorXd& noise_var,
	const vector<string>& group_names, const vector<vector<int>>& group_idxs,
	double sigma_dist, int min_reals = 4);

#endif /* MAHAPDC_H_ */
