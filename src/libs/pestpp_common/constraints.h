#ifndef CONSTRAINTS_H_
#define CONSTRAINTS_H_

#include <string>
#include <sstream>
#include <vector>
#include <random>
#include<Eigen/Sparse>
#include <limits>
#include "Pest.h"
#include "logger.h"
#include "FileManager.h"
#include "OutputFileWriter.h"
#include "RunManagerAbstract.h"
#include "Transformable.h"
#include "covariance.h"
#include "Jacobian_1to1.h"
#include "Ensemble.h"

using namespace std;

const string NESTED_STACK_NAME_SEP = "||";

// smallest stack that can support a risk quantile in get_stack_shifted_chance_constraints().
// a population member whose stack falls below this after run failures is dropped from the
// chance calcs rather than carried forward into an error
const int MIN_STACK_REALS = 3;

class OptObjFunc
{
public:
	OptObjFunc(Pest& _pest_scenario, FileManager* _file_mgr_ptr, PerformanceLog& _pfm);
	void initialize(vector<string> _constraint_names, vector<string> _dv_names);
	double get_obj_func_value(Parameters& pars, Observations& obs);
	void report();
	void update_coef_map_from_jacobian(Jacobian& jco);

	string get_obj_sense() { return obj_sense;  }
	bool get_use_obs_obj() { return use_obj_obs; }
	map<string, double> get_obj_func_coef_map() { return obj_func_coef_map;  }


private:
	Pest& pest_scenario;
	FileManager* file_mgr_ptr;
	PerformanceLog& pfm;

	string obj_func_str;
	string obj_obs;
	string obj_sense;
	bool use_obj_obs;
	map<string, double> obj_func_coef_map;
	vector<string> constraint_names;
	vector<string> dv_names;

	void throw_optobjfunc_error(string message);
};

class Constraints
{
	

public:
	enum ConstraintSense { less_than, greater_than, equal_to, undefined };
	enum ConstraintType { deter, pi, fosm, stack };
	Constraints(Pest& _pest_scenario, FileManager* _file_mgr_ptr, OutputFileWriter& _of_wr, PerformanceLog& _pfm);
	void initialize(vector<string>& ctl_ord_dec_var_names, double _dbl_max);

	void presolve_report(int iter, Parameters& current_pars, Observations& current_obs);
	void stack_summary(int iter, Observations& shifted_obs, bool echo = false, string header = string(), string member = string());
	void presolve_chance_report(int iter, Observations& current_obs, bool echo=false, string header = string(), string member = string());
	void presolve_chance_report(int iter, Observations& current_obs, ObservationEnsemble* ensemble_oe, double risk_val, bool echo = false, string header = string());
	void postsolve_obs_constraints_report(Observations& old_obs, Observations& new_obs, string tag, int iter,
		map<string, string> status_map=map<string,string>(), map<string, double> price_map=map<string,double>());
	void postsolve_pi_constraints_report(Parameters& old_pars, Parameters& new_pars, int iter,
		map<string, string> status_map = map<string, string>(), map<string, double> price_map = map<string, double>());
	void initial_report();
	
	void mou_report(int iter, Parameters& current_pars, Observations& current_obs, const vector<string>& obs_obj_names,
		const vector<string>& pi_obj_names, bool echo=true);

	void mou_report(int iter, ParameterEnsemble& pe, ObservationEnsemble& oe, const vector<string>& obs_obj_names,
		const vector<string>& pi_obj_names, bool echo = true);

	void sqp_report(int iter, Parameters& current_pars, Observations& current_obs, bool echo = true, string tag = "");

	//queue up chance related runs
	void add_runs(int iter, Parameters& current_pars, Observations& current_obs, RunManagerAbstract* run_mgr_ptr);

	//keep_existing_stacks: the stacks of members that already have one are kept and the new ones are
	//added to them (opt_chance_points = pareto).  otherwise the new stacks replace what was there
	void add_runs(int iter, ParameterEnsemble& current_pe, Observations& current_obs, RunManagerAbstract* run_mgr_ptr, bool keep_existing_stacks = false);
	//the members that have a stack of their own
	vector<string> get_stacked_member_names();
	//drop the stacks of members that aren't in member_names
	void keep_only_member_stacks(const set<string>& member_names);
	//record a stacked member's own (unshifted) run, for members whose stack is run after they were
	void set_stack_member_sim(const string& member_name, Observations& sim, const vector<string>& obs_obj_names);

	//queue up chance related runs at several points in dev var space
	//void add_runs_at_multiple_points(RunManagerAbstract* run_mgr_ptr, ParameterEnsemble& pe, vector<string> only_reals = vector<string>());

	//shift the constraint columns of an obs ensemble in place, potentially accounting for multiple-point dec var evals
	//void risk_shift_obs_en_ip(ObservationEnsemble& oe);
	
	//get the (risk-shifted) distance to constraints (upper and lower bounds)
	pair<vector<double>,vector<double>> get_constraint_bound_vectors(Parameters& current_pars, Observations &current_obs, bool use_stack_anomalies);
	
	//setters
	void set_jco(Jacobian_1to1& _jco) { jco = _jco; }

	//get fosm-based parameter names
	vector<string> get_fosm_par_names();

	//process chance-related runs
	void process_runs(RunManagerAbstract* run_mgr_ptr,int iter);

	void write_res_files(Observations& constraints_sim, Parameters& pars_and_dec_vars, string tag, int iter);
	
	PriorInformation get_pi_constraints() { return constraints_pi; }

	//get maps of obs and pi constraints that are not satisfied - the value is the distance to constraint RHS
	map<string, double> get_unsatified_pi_constraints(Parameters& par_and_dec_vars, double tol=0.0);
	map<string, double> get_unsatified_obs_constraints_vs_shifted(Observations& constraints_sim, Observations& shifted_constraints, double tol, bool include_weight);
	map<string, double> get_unsatified_obs_constraints(Observations& constraints_sim, double tol=0.0, bool do_shift = true, bool include_weight = false);
	map<string, double> get_constraint_map(Parameters& par_and_dec_vars, Observations& constraints_sim, bool do_shift);
	pair<Mat, bool> get_working_set_constraint_matrix(Parameters& par_and_dec_vars, Observations& constraints_sim, const Jacobian_1to1& jco, bool do_shift, const Eigen::VectorXd* lagrange_mults = nullptr, double working_set_tol = 0.15);
	pair<Mat, bool> get_working_set_constraint_matrix(Parameters& par_and_dec_vars, Observations& constraints_sim, ParameterEnsemble& dv, ObservationEnsemble& oe, bool do_shift, const Eigen::VectorXd* lagrange_mults = nullptr, vector<string> curr_ws = vector<string>(), double working_set_tol = 0.15);

	pair<vector<string>, bool> reduce_working_set(vector<string>& working_set, const Eigen::VectorXd& lagrange_mults);

	map<string, map<string, double>> get_ensemble_violations_map(ParameterEnsemble& pe, ObservationEnsemble& oe, double tol = 0.0, bool include_weight = true, ObservationEnsemble* shift_ensemble_oe = nullptr, double risk_val = 0.5);

	//get the number of non-zero Prior info constraint elements
	int get_num_nz_pi_constraint_elements();
	
	//update the chance offset calcs - doesn't make runs, mostly for FOSM calcs
	void update_chance_offsets();
	
	//get the max scale constraint change against upgrade_obs - used for convergence testing
	double get_max_constraint_change(Observations& current_obs, Observations& upgrade_obs);
	
	//the chance-related flags are now derived live from the options so a runtime change to
	//opt_risk/opt_use_robust/opt_std_weights/opt_*_stack propagates instead of being latched at
	//initialize() (the old cached use_chance stayed false forever if opt_risk started at 0.5).
	bool get_std_weights() const { return pest_scenario.get_pestpp_options().get_opt_std_weights(); }
	//ROBUST optimization (pestpp-sqp only): each decision-variable realization is paired with
	//its own uncertain parameter realization and the ensemble is optimized as it stands. No
	//risk shifting happens at all, which is why it switches the whole chance machinery off
	//below rather than selecting a different flavour of it.
	bool get_use_robust() const { return pest_scenario.get_pestpp_options().get_opt_use_robust(); }
	double get_risk() const
	{
		double r = pest_scenario.get_pestpp_options().get_opt_risk();
		return std::min(0.999, std::max(0.001, r));   // clamp to a practical range (was done in place)
	}
	//a robust run never shifts, so use_chance is false for it however opt_risk is set. That
	//single fact is what lets every downstream "shift or not" branch stay as it is: shifting
	//is already conditional on use_chance, and should_update_chance() already returns false
	//when it is off, so no stack or fosm runs get queued either.
	bool get_use_chance() const { return (!get_use_robust()) && (get_risk() != 0.5); }
	bool get_use_fosm() const
	{
		if (get_use_robust()) return false;
		const PestppOptions& o = pest_scenario.get_pestpp_options();
		bool has_stacks = (o.get_opt_stack_size() > 0) || (!o.get_opt_stack_size_file().empty()) || (!o.get_opt_par_stack().empty()) || (!o.get_opt_obs_stack().empty());
		return !((!get_std_weights()) && has_stacks);
	}

	/** The run manager ids belonging to the chance-constraint stack runs.
	 *
	 * The stack runs are queued into the SAME run manager batch as whatever the caller is
	 * running - the response matrix, in pestpp-opt's case - so afterwards
	 * get_failed_run_ids() hands back both kinds mixed together with no way to tell them
	 * apart. A caller that wants to act on ITS OWN failures has to subtract these first.
	 *
	 * Empty when no stack runs were added, so subtracting it is always safe.
	 */
	set<int> get_stack_run_ids() const;

	//get the dimensions
	int num_obs_constraints() { return ctl_ord_obs_constraint_names.size(); }
	int num_pi_constraints() { return ctl_ord_pi_constraint_names.size(); }
	int num_constraints() { return num_obs_constraints() + num_pi_constraints(); }
	int num_adj_pars() { return adj_par_names.size(); }
	int num_nz_obs() { return nz_obs_names.size(); }

	//get some names
	vector<string> get_obs_constraint_names() { return ctl_ord_obs_constraint_names; }
	vector<string> get_nz_obs_names() { return nz_obs_names; }
	vector<string> get_pi_constraint_names() { return ctl_ord_pi_constraint_names; }
	vector<string> get_adj_par_names() { return adj_par_names; }
	vector<string> get_constraint_names() { vector<string> names = ctl_ord_obs_constraint_names; names.insert(names.end(), ctl_ord_pi_constraint_names.begin(), ctl_ord_pi_constraint_names.end()); return names; }

	//decide whether it is time to update the chance constraints
	bool should_update_chance(int iter);

	//workout a constraints sense
	static pair<ConstraintSense, string> get_sense_from_group_name(const string& name);
	map<string, string> get_constraint_sense() { return constraint_sense_name; }
	//get risk-shifted simulated constraint values using current_constraints_sim_ptr
	//Observations get_stack_shifted_chance_constraints();
	//get risk-shifted simulated constraint values using _constraints_sim arg
	Observations get_chance_shifted_constraints(Observations& _constraints_sim);
	Observations get_chance_shifted_constraints(Observations& _constraints_sim, double _risk, bool use_stack_anomalies=true);
	Observations get_chance_shifted_constraints(Observations& current_obs, ObservationEnsemble& ensemble_oe, double _risk);

	ObservationEnsemble get_chance_shifted_constraints(ParameterEnsemble& pe, ObservationEnsemble& oe, int gen, string risk_obj = string(), string opt_member=string(),
		const vector<string>& obs_obj_names = vector<string>());

	double get_sum_of_violations(Parameters& pars, Observations& obs);
	vector<double> get_sum_of_violations(ParameterEnsemble& pe, ObservationEnsemble& oe);

	pair<Eigen::VectorXd, Eigen::VectorXd> get_obs_resid_constraint_vectors(Parameters& _current_ctl_dv_vals, Observations& _constraints_sim, vector<string>& cnames);

	vector<string> get_working_set_ineq_names(vector<string>& cnames);

	string mou_population_observation_constraint_summary(int iter, ObservationEnsemble& oe, string tag, const vector<string>& obs_obj_names);

	//the chance stacks. All three are EMPTY unless this is a stack-based chance run: a FOSM run
	//(get_use_fosm()) never fills them, and a run with get_use_chance() false never draws them at
	//all. So empty means "this run does not work that way", not "not yet computed" - callers that
	//want to tell those apart have to ask get_use_chance()/get_use_fosm() first.
	//stack_pe is the parameter stack that gets run; stack_oe holds its results, one row per stack
	//realization, and is what the risk shift is computed from.
	ParameterEnsemble* get_stack_pe_ptr() { return &stack_pe; }
	ObservationEnsemble* get_stack_oe_ptr() { return &stack_oe; }
	//the nested stack, only filled when chance points are evaluated at more than one location
	ParameterEnsemble* get_nested_pe_ptr() { return &nested_pe; }
	//per-point stacks, keyed by the dec-var point (a population member name for mou) they were
	//evaluated at. Empty when the single stack above is used for every point.
	map<string, ObservationEnsemble>* get_stack_oe_map_ptr() { return &stack_oe_map; }

private:
	Pest& pest_scenario;
	PerformanceLog& pfm;
	std::mt19937 rand_gen;
	FileManager* file_mgr_ptr;
	OutputFileWriter& of_wr;
	int stack_size;   // starts at opt_stack_size, then re-set to the loaded stack's row count
	bool stack_runs_processed;
	bool keep_existing_stacks;   // set by add_runs(): dont clear the member stacks when the new ones are processed
	double dbl_max;
    map<int,bool> chance_schedule;
	//opt_stack_size as a file: generation and stack size.  full_stack_pe is the whole stack
	map<int, int> stack_size_schedule;
	ParameterEnsemble full_stack_pe;


	Covariance obscov;
	Covariance parcov;
	Jacobian_1to1 jco;
	
	ParameterEnsemble stack_pe, nested_pe;
	ObservationEnsemble stack_oe;
	
	map<string, ObservationEnsemble> stack_oe_map;
	map<string, Parameters> stack_pe_map;
	//each stacked member's own (unshifted) run, recorded when the member is chance-shifted.  used
	//to place stacked members in constraint/objective space when sharing stacks with members
	//that aren't in the stack
	map<string, Observations> stack_member_sim_map;
	Parameters stack_member_dv_pars(const Parameters& pars);
	Observations stack_member_out_sim(const Observations& sim, const vector<string>& obs_obj_names);
	//members whose stacks have runs flagged by check_stack_outliers(), with the names of the flagged
	//stack runs.  used to warn when those stacks are shared with members that aren't in the stack
	map<string, set<string>> stack_outlier_members;
	//the sharing warning is printed once after each stack check, not every generation
	bool stack_outlier_share_reported = false;

	Observations get_stack_shifted_chance_constraints(Observations& current_obs, ObservationEnsemble& _stack_oe, double _risk, bool full_obs, bool use_stack_anomalies);

	PriorInformation* null_prior = new PriorInformation();
	PriorInformation constraints_pi;

	map<string, ConstraintSense> constraint_sense_map;
	map<string, string> constraint_sense_name;
	map<string, double> prior_const_var;
	map<string, double> post_const_var;
	map<string, double> prior_constraint_offset;
	map<string, double> prior_constraint_stdev;
	map<string, double> post_constraint_offset;
	//with a stack for each member (opt_chance_points = all): the stack stdev and the shift each
	//member got the last time it was risk-shifted, by member then constraint, for the summary table
	map<string, map<string, pair<double, double>>> member_chance_info;
	map<string, double> post_constraint_stdev;

	map<string, int> stack_pe_run_map;
	
	map<string, map<string, int>> population_stack_pe_run_map;

	vector<string> dec_var_names;
	vector<string> nz_obs_names;
	vector<string> adj_par_names;
	vector<string> ctl_ord_obs_constraint_names;
	vector<string> ctl_ord_pi_constraint_names;

	Observations constraints_obs;
	//Observations* current_constraints_sim_ptr;
	Observations initial_constraints_sim;
	//Parameters* current_pars_and_dec_vars_ptr;
	pair<vector<double>, vector<double>> current_bounds;

	//get the (risk-shifted) residual (distance) vector between constraints RHS and sim arg
	vector<double> get_constraint_residual_vec(Observations& sim);

	map<string, int> add_stack_runs(int iter, ParameterEnsemble& current_pe, Parameters& current_pars, 
		Observations& current_obs, RunManagerAbstract* run_mgr_ptr);

	//error handlers
	void throw_constraints_error(string message, bool should_throw = true);
	//split a nested stack row name "<stack real>||<member>"; throws on a malformed name
	pair<string, string> split_nested_stack_name(const string& n, const string& which);
	void throw_constraints_error(string message, const vector<string>& messages, bool should_throw = true);
	void throw_constraints_error(string message, const set<string>& messages, bool should_throw = true);

	//get the risk-shift value
	double get_probit(double _risk);
	double get_probit();
	double ErfInv2(double x);

	//write residual file
	void write_res_file(Observations& constraints, Parameters& pars_and_dec_vars, string tag, int iter, bool include_chance);

	void process_stack_runs(RunManagerAbstract* run_mgr_ptr, int iter);
	pair<vector<int>,ObservationEnsemble> process_stack_runs(string real_name, int iter, map<string, int> _stack_pe_run_map, 
		RunManagerAbstract* run_mgr_ptr, bool drop_fails=true, bool debug_fail=false);

	void nested_stack_stdev_summary(map<string, ObservationEnsemble>& _stack_oe_map);
	void check_stack_outliers(map<string, ObservationEnsemble>& _stack_oe_map, int iter);

	void save_oe_stack(int iter, string real_name, ObservationEnsemble& _stack_oe);
	void save_pe_stack(int iter, string real_name, ParameterEnsemble& _stack_pe);

	ObservationEnsemble get_stack_mean(map<string, ObservationEnsemble>& _stack_oe_map);

	pair<vector<string>,vector<string>> get_working_set(Parameters& par_and_dec_vars, Observations& constraints_sim, bool do_shift, double working_set_tol);

    void augment_constraint_mat_with_pi(Mat& mat, vector<string>& pi_names);

    void initialize_chance_schedule(ofstream& frec);
	void initialize_stack_size_schedule(ofstream& frec);
	int get_scheduled_stack_size(int iter);

	pair<Eigen::MatrixXd, Eigen::VectorXd> compute_constraint_aware_covariance(ParameterEnsemble& dv, ObservationEnsemble& oe,	const vector<string>& working_set_constraints, const Eigen::MatrixXd& objective_cov);
	Eigen::VectorXd compute_constraint_weights(ObservationEnsemble& oe, const vector<string>& working_set_constraints, int n_reals);

};
#endif
