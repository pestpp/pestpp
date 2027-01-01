#ifndef MOEA_H_
#define MOEA_H_

#include <unordered_map>
#include <random>
#include <vector>
#include <utility>
#include <iostream>
#include <fstream>
#include <string>
#include "FileManager.h"
#include "ObjectiveFunc.h"
#include "OutputFileWriter.h"
#include "PerformanceLog.h"
#include "Ensemble.h"
#include "constraints.h"
#include "EnsembleMethodUtils.h"
#include "RedSVD-h.h"


const string POP_SUM_TAG = "pareto.summary.csv";
const string ARC_SUM_TAG = "pareto.archive.summary.csv";
const string ARC_TRIM_SUM_TAG = "pareto.trimmed.archive.summary.csv";
const string RISK_NAME = "_RISK_";
const string DE_F_NAME = "_DE_F_";
const string CR_NAME = "_CR_";
const string MR_NAME = "_MR_";
const double CROWDING_EXTREME = 1.0e+30;
const double FLOAT_EPSILON = 1.0e-10;
enum MouGenType { DE, SBX, PM, PSO, SMP };
enum MouEnvType { NSGA, SPEA, NSGA_PPD }; //added NSGA_PPD for probabilistic Pareto dominance

enum MouMateType { RANDOM, TOURNAMENT };

class ParetoObjectives
{
public:
	ParetoObjectives(Pest& _pest_scenario, FileManager& _file_manager, 
		PerformanceLog* _performance_log);

	pair<vector<string>, vector<string>> get_nsga2_pareto_dominance(int generation, ObservationEnsemble& op, 
		ParameterEnsemble& dp, Constraints* constraints_ptr=nullptr, bool ppd=false, bool report=true, string sum_tag=string());
	
	map<string, map<string, double>> get_members(ObservationEnsemble& op, ParameterEnsemble& dp) { return get_member_struct(op, dp); };
	void set_ppd_beta() { ppd_beta = pest_scenario.get_pestpp_options().get_mou_ppd_beta(); }
	void set_prob_pareto(bool ppd) { prob_pareto = ppd; }

	//this must be called at least once before the diversity metrixs can be called...
	void set_pointers(vector<string>& _obj_names, vector<string>& _obs_obj_names, vector<string>& _obs_obj_sd_names, vector<string>& _pi_obj_names,
                      vector<string>& _pi_obj_sd_names, map<string, double>& _obj_dir_mult,map<string,string>& _ppd_obj_to_sd)
	{
		obj_names_ptr = &_obj_names;
		obs_obj_names_ptr = &_obs_obj_names; 
		obs_obj_sd_names_ptr = &_obs_obj_sd_names;
		pi_obj_names_ptr = &_pi_obj_names; 
		pi_obj_sd_names_ptr = &_pi_obj_sd_names;
		obj_dir_mult_ptr = &_obj_dir_mult;
		prep_pareto_summary_file(POP_SUM_TAG);
		prep_pareto_summary_file(ARC_SUM_TAG);
		prep_pareto_summary_file(ARC_TRIM_SUM_TAG);
        ppd_obj_to_sd_ptr = &_ppd_obj_to_sd;
	}
	
	void update(ObservationEnsemble& oe, ParameterEnsemble& dp, Constraints* constraints_ptr = nullptr);

	bool compare_two(string& first,string& second, MouEnvType envtyp);

	map<string, double> get_spea2_fitness(int generation, ObservationEnsemble& op, ParameterEnsemble& dp, 
		Constraints* constraints_ptr = nullptr, bool report = true, string sum_tag = string());
	map<string, double> get_spea2_kth_nn_crowding_distance(ObservationEnsemble& oe, ParameterEnsemble& dp);
	 
	void get_spea2_archive_names_to_keep(int num_members, vector<string>& keep, const ObservationEnsemble& op, const ParameterEnsemble& dp);

	void prep_pareto_summary_file(string summary_tag);
	void write_pareto_summary(string& sum_tag, int generation, ObservationEnsemble& op, ParameterEnsemble& dp, 
		Constraints* constr_ptr=nullptr);

	//sort specific members
	map<string, double> get_cuboid_crowding_distance(vector<string>& members);
	map<string, double> get_cluster_crowding_fitness(vector<string>& members);
	map<string, double> get_mopso_fitness(vector<string> members, ObservationEnsemble& op, ParameterEnsemble& dp);


	set<string> get_duplicates() { return duplicates;  }

	int get_num_feasible(){ return feas_member_struct.size();}
	//the infeasible members of the last update() and the size of their violation
	map<string, double> get_infeas() { return infeas; }
	//true if first dominates second and they are not the same
	bool dominates(const map<string, double>& first, const map<string, double>& second)
	{
		return first_dominates_second(first, second) && !first_equals_second(first, second);
	}

private:
	
	Pest& pest_scenario;
	FileManager& file_manager;
	PerformanceLog* performance_log;
	//vector<string> obj_names;
	vector<string> sort_members_by_crowding_distance(int front, vector<string>& members, map<string, double>& crowd_map, map<string, map<string, double>>& _member_struct);
	bool first_dominates_second(const map<string, double>& first, const map<string, double>& second);
	map<string, map<string, double>> get_member_struct(ObservationEnsemble& oe, ParameterEnsemble& dp);
	void drop_duplicates(map<string, map<string, double>>& _member_struct);
	
	bool first_equals_second(const map<string, double>& first, const map<string, double>& second);

	map<int, vector<string>> sort_members_by_dominance_into_fronts(map<string, map<string, double>>& _member_struct);
	map<string, double> get_mopso_fitness(vector<string> members, map<string, map<string, double>>& _member_struct);
	pair<map<string, double>, map<string, double>> get_spea2_fitness(map<string, map<string, double>>& _member_struct);

	void fill_domination_containers(map<string, map<string, double>>& _member_struct, map<string,
		vector<string>>&solutions_dominated_map, map<string, int>& num_dominating_map, bool dup_as_dom=false);

	bool compare_two_nsga(string& first, string& second);
	bool compare_two_spea(string& first, string& second);

	//sort all members in member struct
	//map<string, double> get_cuboid_crowding_distance();
	map<string, double> get_cuboid_crowding_distance(map<string, map<string, double>>& _member_struct);
	map<string, double> get_cuboid_crowding_distance(vector<string>& members, map<string, map<string, double>>& _member_struct);

	map<string, double> get_spea2_kth_nn_crowding_distance(map<string, map<string, double>>& _member_struct);
	map<string, double> get_spea2_kth_nn_crowding_distance(vector<string>& members, map<string, map<string, double>>& _member_struct);	
	map<string, double> get_cuboid_crowding_distance(ObservationEnsemble& oe, ParameterEnsemble& dp);

	vector<double> get_euclidean_distance(map<string, double> first, map<string, double> second);
	map<string, double> get_cluster_crowding_fitness(vector<string>& members, map<string, map<string, double>>& _member_struct);

	map<string, map<string, double>> member_struct;
	vector<string>* obj_names_ptr;
	vector<string>* obs_obj_names_ptr;
	vector<string>* obs_obj_sd_names_ptr;
	vector<string>* pi_obj_names_ptr;
	vector<string>* pi_obj_sd_names_ptr;
	map<string, double>* obj_dir_mult_ptr;
    map<string,string>* ppd_obj_to_sd_ptr;
	set<string> duplicates;

	map<string, map<string, double>> feas_member_struct;
	map<int, vector<string>> front_map;
	map<string, double> crowd_map, fitness_map,  min_sd, nn_map;
	map<string, int> member_front_map;
	map<string, double> member_cvar;
	map<string, double> infeas;
	vector<string> infeas_ordered;
	map<string, double> spea2_constrained_fitness_map;
	map<string, double> spea2_unconstrained_fitness_map;
	

	//PPD-related stuff
	//sd of an objective for a member, zero for objectives without one (prior info, _risk_)
	double get_obj_sd(const map<string, double>& member, const string& obj_name) const;
	double dominance_probability(const map<string, double>& first, const map<string, double>& second);
	double dominance_prob_adhoc(map<string, double>& first, map<string, double>& second);
	//set by the callers before a sort.  given values here so that update() called on its own
	//does not sort by whatever was in memory (it went down the ppd path on linux)
	bool prob_pareto = false, ppd_sort = false;
	double ppd_beta = 0.5;
	vector<double> ppd_range;

	//normal pdf/cdf for the PPD dominance probability
	double std_norm_df(double x, double mu, double sd, bool cumdf);
	map<string, map<string, double>> fit_lookup;
	int iter = 0;
};


/**
 * @brief State carried across the phases of one generation.
 *
 * generate_generation() fills new_dp and sizes new_op; run_generation() fills new_op;
 * evaluate_generation() consumes both and decides who survives. Holding them here is what
 * lets the phases be called separately - and lets a caller add or remove members between
 * them, since everything downstream keys off member names rather than positions.
 */
struct GenerationContext
{
	GenerationContext(Pest* _pest_scenario, std::mt19937* _rand_gen)
		: new_dp(_pest_scenario, _rand_gen), new_op(_pest_scenario, _rand_gen) {}
	GenerationContext(const GenerationContext&) = delete;
	GenerationContext& operator=(const GenerationContext&) = delete;

	ParameterEnsemble new_dp;    ///< the candidate population
	ObservationEnsemble new_op;  ///< their model results
	vector<string> keep;         ///< members surviving environmental selection
};

class MOEA
{

public:
	
	static mt19937_64 rand_engine;
	MOEA(Pest &_pest_scenario, FileManager &_file_manager, OutputFileWriter &_output_file_writer,
		PerformanceLog *_performance_log, RunManagerAbstract* _run_mgr_ptr);
	void initialize();
	/// initialize(), split so a caller can own the initial population evaluation - and so
	/// replace the drawn population with its own. Returns the number of runs to service, 0
	/// when a restart file supplied the results. See the C ABI's pestpp_initialize_prepare().
	int  initialize_prepare();
	/// queue the initial population, AFTER any caller changes to it
	map<string, int> queue_initial_population();
	/// process them, chance-aware - the generic ensemble process is not
	vector<int> process_initial_population();
	void initialize_finish();
    void iterate_to_solution();
	/// One generation: the loop body of iterate_to_solution(), including advancing the
	/// generation counter. Available on its own so a caller driving its own loop - the C ABI -
	/// runs the same steps in the same order rather than an approximation of them.
	void solve_generation();
	void finalize();
	//mou_archive_stack_eval: run the stack at every archive member that doesnt have one and
	//re-sort the archive with each member shifted by its own stack
	void archive_stack_eval();

	// One generation, as separately callable phases: generate -> run -> evaluate -> report.
	// iterate_to_solution() is the in-tree composition of exactly these calls.
	/// Advance the generation counter, which solve_generation() does before the phases run.
	/// A caller driving the phases has to do it too - and BEFORE generating, because the
	/// number is not cosmetic: it names the .N. population files and is read by the reporting
	/// and chance machinery.
	void advance_generation() { iter++; }
	/// The scheduled population size for a generation, holding the last scheduled value for
	/// anything past the end of the schedule. See the definition for why that matters.
	int get_scheduled_population_size(int generation);
	// queue -> (drive the run manager) -> process. run_population() is the in-tree
	// composition; the halves let a caller run its own run_slice() loop in between, which is
	// what a deferred generation does.
	map<string, int> queue_population(ParameterEnsemble& _dp, bool allow_chance);
	vector<int> process_population(ParameterEnsemble& _dp, ObservationEnsemble& _op, bool allow_chance, map<string, int>& real_run_ids);
	void generate_generation(GenerationContext& ctx);
	void run_generation(GenerationContext& ctx);
	void evaluate_generation(GenerationContext& ctx);
	void report_generation(GenerationContext& ctx);

	// ---- called by the shipped loop, so it must be public ------------------------
	// scripts/check_public_surface.py enforces that iterate_* uses only public
	// methods: the guarantee is that an API caller can write any loop the tool can.
	template<typename T, typename A>
	void message(int level, const string& _message, vector<T, A> _extras, bool echo = true);
	void message(int level, const string& _message);
	template<typename T>
	void message(int level, const string& _message, T extra);
	void save_populations(ParameterEnsemble& _dp, ObservationEnsemble& _op, string tag = string(), bool force_save=false);

	/// Pointer accessors for the live populations, matching EnsembleMethod::get_pe_ptr()/
	/// get_oe_ptr(). dp holds the decision variables, op their model results. Returned by
	/// pointer rather than by value because a copy of a population is exactly what an API
	/// caller reading or writing it does not want.
	ParameterEnsemble* get_dp_ptr() { return &dp; }
	ObservationEnsemble* get_op_ptr() { return &op; }
	/// the chance machinery - risk, stacks, and the constraint bookkeeping behind them.
	Constraints* get_constraints_ptr() { return &constraints; }
	ParameterEnsemble* get_dp_archive_ptr() { return &dp_archive; }
	ObservationEnsemble* get_op_archive_ptr() { return &op_archive; }

	/// The generator a GenerationContext must be built with, so a caller driving its own
	/// generation loop draws from the same stream iterate_to_solution() would - otherwise
	/// the run is not reproducible from the seed.
	std::mt19937* get_rand_gen_ptr() { return &rand_gen; }

	typedef pair<vector<string>, vector<string>> DomPair;
protected:
	// Derived live from the options so they can be swapped between generations - each was a
	// member cached during initialize().  Protected rather than private only so the selftest
	// harness can subclass and assert they track a post-initialize() option change; this is
	// not part of the intended public surface.
	MouEnvType get_envtype();
	MouMateType get_mattype();
	vector<MouGenType> get_gen_types();
	bool get_risk_obj() const { return pest_scenario.get_pestpp_options().get_mou_risk_obj(); }
	//protected so the selftest can check the sbx children directly
	void get_sbx_child_values(const double& p1, const double& p2, const double& lbnd, 
		const double& ubnd, const double& eta, double& rnd, double& c1, double& c2);
private:
	double epsilon = 1.0e-15;
	Pest& pest_scenario;
	set<string> pp_args;
	vector<string> act_obs_names, act_par_names;
	int iter, warn_min_members, error_min_members;
	int member_count;
	string population_dv_file, population_obs_restart_file;
	string dv_pop_file_tag = "dv_pop";
	string pi_pop_file_tag = "pi_pop";
	string obs_pop_file_tag = "obs_pop";
	string lineage_tag = "lineage.csv";
	//The lineage file is one row per new member, and every generator writes to it - but they
	//have different numbers of parents: simplex 1, pm 1, sbx 2, pso 1 (padded), de 4. They
	//used to write exactly as many fields as they had parents against a fixed 4-name header,
	//so the file was RAGGED: a de row carried five values under four names, which shifts every
	//column by one when read with a header, and df["child"] silently returns parent_1.
	//write_lineage() pads instead, so a row is always CHILD + MAX_LINEAGE_PARENTS fields.
	static const int MAX_LINEAGE_PARENTS = 4;
	void write_lineage(std::ofstream& lin, const string& child, const vector<string>& parents);

	//---- robust optimization (opt_use_robust) ----------------------------------------------
	//Each new member is paired with ONE realization of the uncertain parameters, drawn at
	//random from a stack. Robust optimization and chance constraints are neighbouring
	//approaches to optimization under uncertainty and both consume the same stack, but they
	//use it differently: a chance run evaluates a member against the whole stack and shifts
	//the constraints by a risk quantile, while a robust run evaluates it against its one
	//realization and shifts nothing.
	//
	//The pairing rides the per-realization FixedParInfo side channel rather than becoming
	//columns of dp. That is deliberate: as dp columns the generators would CROSS AND MUTATE
	//the parameter realizations, blending two parents' draws into an arithmetic average that
	//is a draw from nothing - silently, while the record still claimed each member carried a
	//genuine realization.
	ParameterEnsemble unc_stack;                 ///< the uncertain-parameter stack, MODEL space
	vector<string> unc_names;                    ///< adjustable pars that are NOT decision vars
	vector<string> unc_stack_real_names;         ///< stack realization names, for the record
	string parreal_tag = "par_real.csv";         ///< which realization each member drew
	bool use_robust = false;
	//its OWN stream, so which realization a member draws does not depend on how many random
	//numbers the generators happened to consume first - otherwise changing the generator mix
	//silently changes the pairing, and the pairing is the experiment
	std::mt19937 robust_rand_gen;
	void initialize_unc_stack();
	void assign_par_reals(ParameterEnsemble& _pop);
	chancePoints chancepoints;
	FileManager &file_manager; 
	std::mt19937 rand_gen;
	vector<string> obj_names, obs_obj_names, pi_obj_names, obs_obj_sd_names, pi_obj_sd_names;
	vector<string> dv_names;
    map<string,string> ppd_obj_to_sd;
	map<string, double> obj_dir_mult;
	int n_adaptive_dvs;
	map<string, map<string, double>> previous_obj_summary, previous_dv_summary;
	// still a member: flipping it also has to re-push state into `objectives` (set_ppd_beta)
	bool prob_pareto = false; //probabilistic pareto dominance
	bool ppd_sort;
	int restart_iter_offset;
	map<int,int> population_schedule;
	// pso inertia/cognitive/social ranges and the bound handling are read live at point of use
	double curr_omega;
	map<string, double> pso_vmax;

	ParetoObjectives objectives;
	Constraints constraints;
	const ParameterInfo *ctl_par_info_ptr;
	const ParameterGroupInfo *par_group_info_ptr;
	ParamTransformSeq par_transform;
	OutputFileWriter &output_file_writer;
	PerformanceLog *performance_log;
	RunManagerAbstract* run_mgr_ptr;
	const ObservationInfo *obs_info_ptr;

	/// set between initialize_prepare() and initialize_finish(): the tool is half-initialized
	/// and the caller owns the initial population's runs
	bool init_needs_finish = false;
	/// true when a population was actually evaluated, false on the restart path
	bool init_ran_population = false;
	/// the initial population's queued runs, empty when a restart supplied the results
	map<string, int> init_real_run_ids;
	ParameterEnsemble dp, dp_archive;
	ObservationEnsemble op, op_archive;
	//with chance constraints, op holds the current population's risk-shifted values; this is
	//the same population before shifting, so parents can be shifted again together with the
	//children against the current stacks
	ObservationEnsemble op_unshifted;

	map<string,Eigen::VectorXd> par_sim_map, obs_sim_map, pso_velocity_map;
	//fixed par values for every member in the multi-gen maps, laid out like FixedParInfo
	//(par name -> member name -> value) so they go straight back into a rebuilt population
	map<string, map<string, double>> fixed_sim_map;

	ParameterEnsemble pso_velocity, pso_pbest_dp;
	ObservationEnsemble pso_pbest_op;

	void update_sim_maps(ParameterEnsemble& _dp, ObservationEnsemble& _op);
	void fill_populations_from_maps(ParameterEnsemble& new_dp, ObservationEnsemble& new_op );

	void update_archive_nsga(ObservationEnsemble& _op, ParameterEnsemble& _dp);
	void update_archive_spea(ObservationEnsemble& _op, ParameterEnsemble& _dp);

	void throw_moea_error(const string& message);


	void sanity_checks();
	vector<int> run_population(ParameterEnsemble& _dp, ObservationEnsemble& _op, bool allow_chance);

	void queue_chance_runs(ParameterEnsemble& _dp);
	//opt_chance_points = pareto: which members get a stack
	vector<string> get_space_filling_members(ParameterEnsemble& _dp, int num_members);
	vector<string> get_pareto_chance_members(int num_members);
	//opt_num_chance_points: generation and number of members to run the stack at
	map<int, int> num_chance_points_schedule;
	void initialize_num_chance_points();
	int get_num_chance_points(int gen);
	ObservationEnsemble get_chance_shifted_op(ParameterEnsemble& _dp, ObservationEnsemble& _op, string& opt_member);

	void initialize_pso();
    ParameterEnsemble get_initial_pso_velocities(int num_members);
    void update_pso_velocity_map(ParameterEnsemble& _pso_velocity);
    void initialize_population_schedule();
	bool initialize_dv_population();
	void initialize_obs_restart_population();

	/**
	 * @brief Members violating a nominated 'drop_violations' observation, by name.
	 *
	 * mou had no drop_violations at all - the nomination, the test and the drop all lived on
	 * EnsembleMethod, so a mou user with a hard constraint had no way to say "this member is
	 * not worth keeping". Same criterion as ies/da, same shared evaluator.
	 */
	vector<string> get_violating_members(ObservationEnsemble& _op);
	/// Drop them from both populations, sparing 'base' the way drop_bad_reals() does, and
	/// never emptying the population.
	void drop_violating_members(ParameterEnsemble& _dp, ObservationEnsemble& _op);

	/// Shared with ies/da so the two cannot disagree about what "violating" means.
	ViolationDetector viol_detector;
	vector<string> violation_obs;

	ParameterEnsemble generate_population();

	ParameterEnsemble generate_diffevol_population(int num_members, ParameterEnsemble& _dp);
	ParameterEnsemble generate_sbx_population(int num_members, ParameterEnsemble& _dp);
	ParameterEnsemble generate_pm_population(int num_members, ParameterEnsemble& _dp);
	ParameterEnsemble generate_pso_population(int num_members, ParameterEnsemble& _dp);
	ParameterEnsemble simplex_cceua_kn(ParameterEnsemble s, int k, int optbounds);																																		
    ParameterEnsemble generate_simplex_population(int num_members, ParameterEnsemble& _dp, ObservationEnsemble& _op);

    ParameterEnsemble generate_empcov_population(int num_members, ParameterEnsemble& _dp, ObservationEnsemble& _op);
	pair<ParameterEnsemble, ParameterEnsemble> get_updated_pso_velocity(ParameterEnsemble& _dp, vector<string>& gbest_solutions);

	vector<string> get_pso_gbest_solutions(int num_reals, ParameterEnsemble& _dp, ObservationEnsemble& _op);
	void update_pso_pbest(ParameterEnsemble& _dp, ObservationEnsemble& _op);

	map<string, string> current_pso_lineage_map, current_empcov_lineage_map;

	vector<int> selection(int num_to_select, ParameterEnsemble& _dp, MouMateType matetype);

	string get_new_member_name(string tag = string());

	Ensemble save_pi_constraints(ParameterEnsemble &_dp, vector<string> &pinames);
	void gauss_mutation_ip(ParameterEnsemble& _dp);
	pair<Eigen::VectorXd, Eigen::VectorXd> sbx(double probability, double eta_m, int idx1, int idx2);
	pair<Eigen::VectorXd, Eigen::VectorXd> sbx_new(double crossover_probability, double di, Eigen::VectorXd& parent1,
		Eigen::VectorXd parent2, vector<string>& _dv_names, Parameters& lbnd, Parameters& ubnd);
	Eigen::VectorXd hybrid_pm(Eigen::VectorXd& parent1, double mutation_probability, double disrupt_probabilty, 
		vector<string>& _dv_names, Parameters& lbnd, Parameters& ubnd);
	pair<double, double> get_betas(double v1, double v2, double distribution_index);


	pair<Parameters, Observations> get_optimal_solution(ParameterEnsemble& _dp, ObservationEnsemble& _oe, string& opt_member_name);

	map<string, map<string, double>> obj_func_report(ParameterEnsemble& _dp, ObservationEnsemble& _oe);
	map<string, map<string, double>> get_obj_func_summary_stats(ParameterEnsemble& _dp, ObservationEnsemble& _op);
	map<string, map<string, double>> obj_func_change_report(map<string, map<string, double>>& current_obj_summary);
    map<string, map<string, double>> decvar_report(ParameterEnsemble& _dp);
    map<string, map<string, double>> decvar_change_report(map<string, map<string, double>>& current_dv_summary);


	int get_max_len_obj_name();
	bool should_use_multigen();


};

#endif //MOEA_H_
