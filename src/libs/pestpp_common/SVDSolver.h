/*


	This file is part of PEST++.

	PEST++ is free software: you can redistribute it and/or modify
	it under the terms of the GNU General Public License as published by
	the Free Software Foundation, either version 3 of the License, or
	(at your option) any later version.

	PEST++ is distributed in the hope that it will be useful,
	but WITHOUT ANY WARRANTY; without even the implied warranty of
	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
	GNU General Public License for more details.

	You should have received a copy of the GNU General Public License
	along with PEST++.  If not, see<http://www.gnu.org/licenses/>.
*/
#ifndef SVDSOLVER_H_
#define SVDSOLVER_H_
#include <map>
#include <set>
#include <iomanip>
#include <Eigen/Dense>
#include "Transformable.h"
#include "ParamTransformSeq.h"
#include "Jacobian.h"
#include "pest_data_structs.h"
#include "ModelRunPP.h"
#include "TerminationController.h"
#include "RunManagerAbstract.h"
#include "OutputFileWriter.h"
#include "RestartController.h"
#include "PerformanceLog.h"
#include "covariance.h"


class FileManager;
class ModelRun;
class QSqrtMatrix;
class PriorInformation;
class DynamicRegularization;
class SVDPackage;


class MuPoint
{
public:
	double mu;
	PhiComponets phi_comp;
	double target_phi_meas;
	void set(double _mu, const PhiComponets &_phi_comp);
	double f() const;
	double error_frac();
	double error_percent();
	void print(ostream &os);
	void write(ostream &os);
	bool operator< (const MuPoint &rhs) const;

};


class SVDSolver
{
public:
	enum class MAT_INV{ Q12J, JTQJ };
protected:
	//enum class LimitType {NONE, LBND, UBND, REL, FACT};
	//enum class MarquardtMatrix {IDENT, JTQJ, PRIOR};
public:
	SVDSolver(Pest& _pest_scenario, FileManager& _file_manager, ObjectiveFunc* _obj_func,
		const ParamTransformSeq& _par_transform, Jacobian& _jacobian,
		OutputFileWriter& _output_file_writer,
		PerformanceLog* _performance_log, Covariance& _parcov, std::mt19937* _rand_gen_ptr, const string& description = string("base parameter solution"),
		bool _phiredswh_flag = false, bool _splitswh_flag = false, bool _save_next_jacobian = true);

	virtual ModelRun compute_jacobian(RunManagerAbstract &run_manager, TerminationController &termination_ctl, ModelRun &cur_run, bool restart_runs = false);
	virtual ModelRun solve(RunManagerAbstract &run_manager, TerminationController &termination_ctl, int max_iter, ModelRun &cur_run,
		ModelRun &optimum_run, RestartController &restart_controller, bool calc_first_jacobian = true);
	virtual ModelRun iteration_reuse_jac(RunManagerAbstract &run_manager, TerminationController &termination_ctl, ModelRun &base_run, bool rerun_base = true, const std::string &jco_filename = "",const std::string &res_filename="");
	virtual bool iteration_jac(RunManagerAbstract &run_manager, TerminationController &termination_ctl, ModelRun &base_run, bool calc_init_obs = false, bool restart_runs = false);
	// The three stages iteration_jac() is built from, in call order. Public so a caller can own
	// the Jacobian batch - queue it, run it however it likes, harvest it - the same way the API
	// already owns the ensemble batches. iteration_jac() is now just their composition, so
	// there is one code path rather than an in-tree one and an API one that drift apart.
	int  jacobian_prepare(RunManagerAbstract &run_manager, ModelRun &base_run, bool calc_init_obs = false, bool restart_runs = false);
	void jacobian_run(RunManagerAbstract &run_manager);
	bool jacobian_process(RunManagerAbstract &run_manager, TerminationController &termination_ctl, ModelRun &base_run);
	virtual ModelRun iteration_upgrd(RunManagerAbstract &run_manager, TerminationController &termination_ctl, ModelRun &base_run, bool restart_runs = false);
	virtual void set_svd_package(PestppOptions::SVD_PACK _svd_pack);
	bool get_phiredswh_flag() const { return phiredswh_flag;}
	void set_phiredswh_flag(bool _phiredswh_flag) { phiredswh_flag = _phiredswh_flag;}
	bool get_splitswh_flag() const { return splitswh_flag; }
	void set_splitswh_flag(bool _splitswh_flag) { splitswh_flag = _splitswh_flag; }
	virtual ParameterGroupInfo get_parameter_group_info() const { return *par_group_info_ptr; }
	Jacobian & get_jacobian() {return jacobian; }
	bool local_iteration_terminatated()const { return terminate_local_iteration; }
	virtual ~SVDSolver(void);
	virtual string get_solver_type() const { return svd_solver_type_name; }

	/** The upgraded parameters a given lambda would produce, WITHOUT running anything.
	 *
	 * "Give me a lambda, get an upgrade" - the query the lambda loop makes internally, exposed
	 * so a caller can make it directly. Uses the CURRENT Jacobian and the residuals of
	 * `base_run`, so it requires a Jacobian to have been filled.
	 *
	 * Returns parameters in CTL space, bound- and change-limited exactly as the solver's own
	 * candidates are - `limit_type` reports which limit bit, if any. This is deliberately the
	 * limited upgrade rather than the raw one from calc_lambda_upgrade_vec_JtQJ(): the raw
	 * vector can sit outside the bounds and is not something a caller could run.
	 *
	 * DOES NOT adjust the regularization weight. iteration_upgrd() calls dynamic_weight_adj()
	 * before its candidates when ++reg_use_dynamic is on; doing that here would mean a query
	 * silently re-weighted the problem for everything afterwards. So with dynamic
	 * regularization the answer is "the upgrade at the CURRENT weight", which is what the
	 * solver would produce only if it were not about to re-weight. Identical either way when
	 * dynamic regularization is off, which is the common case.
	 */
	Parameters compute_upgrade(double lambda, ModelRun& base_run, Pest::LimitType& limit_type);

	/// The measurement phi the previous call to dynamic_weight_adj() started from, and the
	/// reduction ratio it actually achieved. -1 until the second call.
	///
	/// FRACPHIM's demand is otherwise OPEN-LOOP: it asks for the same fractional cut every
	/// iteration no matter what the last one managed. Once phi plateaus above phimlim the
	/// target becomes permanently unreachable and the weight is the only lever left, so it
	/// collapses toward wfmin and the regularization objective is destroyed. Remembering what
	/// was actually achievable is what closes that loop.
	double prev_meas_phi = -1.0;
	double last_phi_ratio = -1.0;

	void calc_lambda_upgrade_vec_JtQJ(const Jacobian& jacobian, const QSqrtMatrix& Q_sqrt, const DynamicRegularization& regul,
		const Eigen::VectorXd& Residuals, const vector<string>& obs_name_vec,
		const Parameters& active_base_ctl_pars, const Parameters& freeze_active_ctl_pars,
		double lambda, Parameters& active_ctl_upgrade_pars, Parameters& upgrade_active_ctl_del_pars,
		Parameters& grad_active_ctl_del_pars);

protected:
	class Upgrade {
	public:
		Eigen::VectorXd uvec;
		double norm;
		vector<string> par_name_vec;
		Parameters frozen_numeric_pars;
	};
	std::mt19937* rand_gen_ptr;
	Covariance& parcov;
	Pest &pest_scenario;
	const static string svd_solver_type_name;
	SVDPackage *svd_package;
	//MarquardtMatrix mar_mat;
	const string description;
	const ControlInfo *ctl_info;
	ObjectiveFunc *obj_func;
	const ParameterInfo *ctl_par_info_ptr;
	const ParameterGroupInfo *par_group_info_ptr;
	ParamTransformSeq par_transform;
	const Observations *observations_ptr;
	const ObservationInfo *obs_info_ptr;
	const PriorInformation *prior_info_ptr;
	DynamicRegularization *regul_scheme_ptr;
	FileManager &file_manager;
	Jacobian &jacobian;
	bool phiredswh_flag;
	bool splitswh_flag;
	bool save_next_jacobian;
	double best_lambda;
	OutputFileWriter &output_file_writer;
	PerformanceLog *performance_log;
	bool terminate_local_iteration;
	//control file prior info weights, filled on the first irls pass so every later pass
	//reweights from the same starting point
	map<string, double> irls_w0;
	void irls_reweight(ostream &os, const ModelRun &run, int global_iter_num);
		
	virtual Parameters limit_parameters_freeze_all_ip(const Parameters &init_active_ctl_pars,
		Parameters &upgrade_active_ctl_pars, const Parameters &frozen_active_ctl_pars = Parameters());
	virtual const string &get_description(){return description;}
	virtual void iteration_update_and_report(ostream &os, const ModelRun &base_run, ModelRun &upgrade, TerminationController &termination_ctl, RunManagerAbstract &run_manager);
	void param_change_stats(double p_old, double p_new, bool &have_fac, double &fac_change, bool &have_rel,
		double &rel_change);
	// solve from test_upgrade_to_find_freeze_pars(), reusable by calc_upgrade_vec() when the test froze nothing new
	struct UpgradeCache
	{
		Parameters upgrade;
		Parameters grad;
		bool valid = false;
	};
	// lambda-independent pieces of the upgrade solve, reused across lambdas with the same non-frozen pars
	struct LambdaSolveCache
	{
		bool active = false;
		vector<string> par_names;
		Eigen::SparseMatrix<double> S; // DIAG scaling matrix
		Eigen::VectorXd Sigma; // IDENT SVD of JtQJ
		Eigen::VectorXd Sigma_trunc;
		Eigen::SparseMatrix<double> U;
		Eigen::SparseMatrix<double> Vt;
	};
	LambdaSolveCache lambda_solve_cache;
	void calc_upgrade_vec(double i_lambda, Parameters &frozen_ctl_pars, QSqrtMatrix &Q_sqrt, const DynamicRegularization &regul,
		Eigen::VectorXd &residuals_vec, vector<string> &obs_names_vec, const Parameters &base_run_ctl_pars,
		Parameters &new_ctl_pars, Pest::LimitType &limit_type, const UpgradeCache *cache = nullptr);
	void test_upgrade_to_find_freeze_pars(double i_lambda, Parameters &frozen_ctl_pars, QSqrtMatrix &Q_sqrt, const DynamicRegularization &regul,
		Eigen::VectorXd &residuals_vec, vector<string> &obs_names_vec, const Parameters &base_run_ctl_pars,
		Parameters &new_ctl_pars, UpgradeCache *cache = nullptr);
	
	
	Eigen::VectorXd calc_residual_corrections(const Jacobian &jacobian, const Parameters &del_numeric_pars,
							   const vector<string> obs_name_vec);
	void dynamic_weight_adj(const ModelRun &base_run, const Jacobian &jacobian, QSqrtMatrix &Q_sqrt,
		const Eigen::VectorXd &Residuals, const vector<string> &obs_name_vec,
		const Parameters &base_active_ctl_pars, const Parameters &freeze_active_ctl_pars);
	bool par_heading_out_bnd(double org_par, double new_par, double lower_bnd, double upper_bnd);
	void save_frozen_pars(std::ostream &fout, const Parameters &frozen_pars, int id);
	Parameters read_frozen_pars(std::istream &fin, int id);
	PhiComponets phi_estimate(const ModelRun &base_run, const Jacobian &jacobian, QSqrtMatrix &Q_sqrt, const DynamicRegularization &regul,
		const Eigen::VectorXd &residuals_vec, const vector<string> &obs_names_vec,
		const Parameters &base_run_active_ctl_par, const Parameters &freeze_active_ctl_pars,
		DynamicRegularization &tmp_regul_scheme, bool scale_upgrade = false);
	int clamp_model_pars_to_bounds(Parameters &model_pars);
	int check_bnd_par(Parameters &new_freeze_active_ctl_pars, const Parameters &current_active_ctl_pars, 
		const Parameters &new_upgrade_active_ctl_pars, 
		const Parameters &new_grad_active_ctl_pars = Parameters(),
		bool include_bound=false, bool clamp=false);
};

#endif /* SVDSOLVER_H_ */
