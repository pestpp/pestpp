#ifndef ENSEMBLE_H_
#define ENSEMBLE_H_

#include <map>
#include <memory>
#include <string_view>
#include <unordered_map>
#include <random>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <mutex>
#include "FileManager.h"
#include "ObjectiveFunc.h"
#include "OutputFileWriter.h"
#include "PerformanceLog.h"
#include "RunStorage.h"
#include "covariance.h"
#include "RunManagerAbstract.h"
#include "PerformanceLog.h"


const string BASE_REAL_NAME = "BASE";
const string MEDIAN_CENTER_ON_NAME = "_MEDIAN_";
const string MEAN_REAL_NAME = "MEAN";

/**
 * @brief Lifetime token that outstanding EnsembleViews hold a weak_ptr onto.
 *
 * An EnsembleView borrows the raw `reals` buffer, so it must be able to tell when the
 * ensemble it came from has gone away or been replaced wholesale. Making that a member
 * with these copy/move semantics means Ensemble's *implicit* assignment operators do the
 * invalidating for free - there is no hand-written operator= to keep in sync, and a future
 * member cannot break it by forgetting.
 *
 * Reallocation of `reals` by an ordinary mutator is caught separately, by the view
 * re-checking the buffer address and dimensions; that needs no bookkeeping at the ~28 sites
 * that reassign or resize `reals`, which is the part most likely to rot.
 */
struct EnsembleViewGuard
{
	std::shared_ptr<int> token = std::make_shared<int>(0);

	EnsembleViewGuard() = default;
	// a copy is a different ensemble with different storage, so it starts with a fresh token
	// rather than sharing one - a view must never silently follow a copy
	EnsembleViewGuard(const EnsembleViewGuard&) : token(std::make_shared<int>(0)) {}
	EnsembleViewGuard& operator=(const EnsembleViewGuard& o) { if (this != &o) token = std::make_shared<int>(0); return *this; }
	EnsembleViewGuard(EnsembleViewGuard&& o) noexcept : token(std::make_shared<int>(0)) { o.token.reset(); }

	/// Expire every outstanding view. Needed only where the whole matrix is swapped for a
	/// same-shaped one: Eigen reuses the buffer there, so the address/dimension check that
	/// covers every other mutator cannot see it.
	void invalidate() { token = std::make_shared<int>(0); }
	EnsembleViewGuard& operator=(EnsembleViewGuard&& o) noexcept
	{
		token = std::make_shared<int>(0);
		o.token.reset();   // views onto the moved-from corpse are dead
		return *this;
	}
};

/**
 * @brief The variable (column) names of an ensemble, shared between copies.
 *
 * with millions of observations the name list (and the name->column lookup built from it)
 * is much bigger than the numbers in a small ensemble like a lambda-test ensemble. copying
 * an ensemble used to copy both. now copies point at the same names and the same lookup,
 * and an ensemble only gets its own copy when its names are changed (through mut(),
 * assignment, clear() or push_back()).
 *
 * the lookup is built the first time something asks for it and always matches the names -
 * there is no way for it to go stale. its keys point into the names, so the names in a
 * shared list are never changed in place once the lookup exists.
 */
class SharedNames
{
public:
	SharedNames() : p(std::make_shared<Data>()) {}
	SharedNames(const vector<string>& v) : p(std::make_shared<Data>(v)) {}
	SharedNames(vector<string>&& v) : p(std::make_shared<Data>(std::move(v))) {}
	// copies (and moves, which fall back to these) share the names. a move must not leave
	// the old ensemble with no names at all
	SharedNames(const SharedNames&) = default;
	SharedNames& operator=(const SharedNames&) = default;
	// v can be this list's own names (e.g. e.reorder({}, e.get_var_names())) - nothing to do then
	SharedNames& operator=(const vector<string>& v) { if (&v != &p->names) p = std::make_shared<Data>(v); return *this; }
	SharedNames& operator=(vector<string>&& v) { p = std::make_shared<Data>(std::move(v)); return *this; }

	operator const vector<string>&() const { return p->names; }
	const vector<string>& get() const { return p->names; }
	size_t size() const { return p->names.size(); }
	bool empty() const { return p->names.empty(); }
	const string& operator[](size_t i) const { return p->names[i]; }
	const string& at(size_t i) const { return p->names.at(i); }
	vector<string>::const_iterator begin() const { return p->names.begin(); }
	vector<string>::const_iterator end() const { return p->names.end(); }

	// in place when nobody else shares the names, like clearing a plain vector
	void clear() { if (p.use_count() == 1) { p->names.clear(); p->lookup.reset(); } else p = std::make_shared<Data>(); }
	void push_back(const string& s) { mut().push_back(s); }
	/// the names to change in place - copied first if another ensemble shares them
	vector<string>& mut();

	/// column of name, or -1 if it isn't one of the names. builds the lookup if needed
	int find(const string& name) const;
	/// true if the lookup has already been built (so find() costs nothing extra)
	bool has_lookup() const;
	/// build the lookup now if it hasn't been
	void build_lookup() const;
	/// the lookup as an ordinary map, for code that wants its own copy
	map<string, int> to_map() const;
	/// true if this and other are the same shared list
	bool same_as(const SharedNames& other) const { return p == other.p; }

private:
	struct Data
	{
		Data() {}
		Data(const vector<string>& v) : names(v) {}
		Data(vector<string>&& v) : names(std::move(v)) {}
		vector<string> names;
		std::unique_ptr<std::unordered_map<std::string_view, int>> lookup;
		std::mutex lookup_lock;
	};
	std::shared_ptr<Data> p;
	const std::unordered_map<std::string_view, int>& get_lookup() const;
};

class Ensemble
{
public:
	Ensemble(Pest* _pest_scenario, std::mt19937* _rand_gen_ptr);
	Ensemble(Pest* _pest_scenario);
	Ensemble(){ ; }

	void to_csv(string file_name);
	void to_csv_by_reals(ofstream& csv, bool write_header = true);
	void to_csv_by_vars(ofstream& csv, bool write_header = true);
	void to_binary(string file_name, bool transposed=false);
    void to_dense(string file_name);
	void from_eigen_mat(Eigen::MatrixXd mat, const vector<string> &_real_names, const vector<string> &_var_names);
	pair<int, int> shape() { return pair<int, int>(reals.rows(), reals.cols()); }
	void throw_ensemble_error(string message);
	void throw_ensemble_error(string message,vector<string> vec);
	// a reference, not a copy - with millions of obs a copy is about 1 GB. it stays good until
	// this ensemble's names change, so take a copy (vector<string> x = ...) if you need to keep
	// it past something that changes them
	const vector<string>& get_var_names() const { return var_names.get(); }
	/// the shared name list itself, so another ensemble can share it instead of copying
	const SharedNames& get_shared_var_names() const { return var_names; }
	/// column of var_name, or -1 if not found
	int get_var_index(const string& var_name) const { return var_names.find(var_name); }
	const vector<string> get_real_names() const { return real_names; }

	const vector<string> get_real_names(vector<int> &indices);

	void extend_cols(Eigen::MatrixXd &_reals, const vector<string> &_var_names);
	void add_2_cols_ip(Ensemble &other);
	void add_2_cols_ip(const vector<string> &_var_names, const Eigen::MatrixXd &mat);
	void add_2_row_ip(const string& real_name,const Eigen::VectorXd& row_vec);

	Ensemble zeros_like(int nrow=-1);

	void broadcast_vec2mat(const vector<string>& other_var_names, const Eigen::MatrixXd& mat);

	void replace_col_vals(const vector<string>& other_var_names, const Eigen::MatrixXd& mat);

	vector<string> get_generic_real_names(int num_reals);

	void reserve(vector<string> _real_names, vector<string> _var_names);
	/// same, but shares the names with whatever ensemble they came from instead of copying
	void reserve(const vector<string>& _real_names, const SharedNames& _var_names);
	void replace_col(string var_name, Eigen::VectorXd & vec, bool update_map=true);
	Eigen::VectorXd get_real_vector(int ireal);
	Eigen::VectorXd get_real_vector(const string &real_name);
	Eigen::VectorXd get_var_vector(const string& var_name);
	void update_real_ip(const string &rname, Eigen::VectorXd &real);
	Eigen::MatrixXd get_eigen(const vector<string>& row_names, const vector<string>& col_names, bool update_vmap=true);
	const Eigen::MatrixXd get_eigen() const { return reals; }
	const Eigen::MatrixXd* get_eigen_ptr() const { return &reals; }
	Eigen::MatrixXd* get_eigen_ptr_4_mod() { return &reals; }
    map<string,double> get_real_map(string real_name,bool forgive=false);

	void set_eigen(Eigen::MatrixXd _reals);
	void reset_org_real_names() { org_real_names = real_names; }

	Eigen::MatrixXd get_eigen_anomalies(string on_real="");
	Eigen::MatrixXd get_eigen_anomalies(const vector<string> &_real_names, const vector<string> &_var_names, string on_real="");


	vector<double> get_mean_stl_var_vector();
	void fill_moment_maps(map<string, double>& mean_map, map<string, double>& std_map);
	void append_other_rows(Ensemble &other,bool reset_org_real_names=false);
	void append_other_rows(const vector<string>& _real_names, Eigen::MatrixXd& _reals);
	void append(string real_name, const Transformable &trans);
    void append(string real_name, const Eigen::VectorXd& vec);
	void replace(int idx, const Transformable &trans, string real_name="");

	Covariance get_diagonal_cov_matrix();
	pair<Covariance,Covariance> get_empirical_cov_matrices(FileManager* file_manager_ptr);
	void reorder(const vector<string> &_real_names, const vector<string> &_var_names, bool update_org_real_names=false);
	void drop_rows(const vector<int> &row_idxs, bool update_org_real_names=false);
	void drop_rows(const vector<string> &drop_names, bool update_org_real_names=false);
	void drop_cols(const vector<string>& drop_names);
	void keep_rows(const vector<int> &row_idxs);
	void keep_rows(const vector<string> &keep_names);
	

	Pest* get_pest_scenario_ptr() { return pest_scenario_ptr; }
	void set_pest_scenario_ptr(Pest *_pest_scenario) { pest_scenario_ptr = _pest_scenario;}
	void set_real_names(vector<string> &_real_names, bool update_org_names=false);
	void check_for_dups();
	void check_for_normal(string context="");

	void draw(int num_reals, Covariance cov, Transformable &tran, const vector<string> &draw_names, const map<string,vector<string>> &grouper, PerformanceLog *plog, int level);
	void update_var_map();
	~Ensemble();
	void set_rand_gen(std::mt19937* _rand_gen_ptr) { rand_gen_ptr = _rand_gen_ptr; }
	std::mt19937* get_rand_gen_ptr() { return rand_gen_ptr; }
	map<string, int> get_var_map() { return var_names.to_map(); }
	map<string, int> get_real_map();

	bool try_align_other_rows(PerformanceLog* performance_log, Ensemble& other);

	/// Token an EnsembleView weak_ptr's onto, to detect this ensemble being destroyed or
	/// replaced. See EnsembleView.h for the borrowed-window handle itself.
	std::weak_ptr<int> get_view_guard() const { return view_guard.token; }

protected:
	std::mt19937* rand_gen_ptr;
	Pest* pest_scenario_ptr;
	Eigen::MatrixXd reals;
	EnsembleViewGuard view_guard;
	SharedNames var_names;
	vector<string> real_names;	
	vector<string> org_real_names;
	void read_csv_by_reals(int num_reals,ifstream &csv, map<string,int> &header_info, map<string,int> &index_info);
	void read_csv_by_vars(int num_reals, ifstream &csv, map<string, int> &header_info, map<string, int> &index_info);
	map<string,int> from_binary_old(string file_name, vector<string> &names,  bool transposed);
	map<string, int> from_binary(string file_name, vector<string> &names, bool transposed);
	pair<map<string, int>, map<string, int>> prepare_csv(const vector<string> &names, ifstream &csv, bool forgive);
	
};

class FixedParInfo
{
public:
	FixedParInfo(vector<string> _fixed_names);
	FixedParInfo() { initialized=false; }
	void set_fixed_names(vector<string>& _fixed_names) { fixed_names = _fixed_names; initialize(); }
	// adds names not already held, keeping every value already held for the others
	void add_fixed_names(const vector<string>& _fixed_names);
	bool get_fixed_value(const string& pname, const string& rname, double& value);
	map<string, double> get_par_fixed_values(const string& pname);
	vector<double> get_real_fixed_values(const string& rname, vector<string>& pnames);
	map<string, double> get_real_fixed_values(const string& rname);
	void add_realization(string rname, Eigen::VectorXd& rvals, vector<string>& pnames);
    void add_realization(string rname, map<string, double>& rvals);
	void keep_realizations(const vector<string>& keep);
	void update_realizations(const vector<string>& other_var_names, const vector<string>& other_real_names, const Eigen::MatrixXd& other_mat);
	void add_realizations(map<string,map<string,double>>& other_fixed_info);
	void update_par_values(const map<string, double>& pval_map);
	void clear() { fixed_info.clear(); fixed_names.clear(); }
	void fill_fixed(map<string, double>& fixed_map, vector<string>& rnames);
	int get_map_size() {return fixed_info.size();}
	vector<string> get_real_names();
    vector<string> get_fixed_names() {return fixed_names;}
    map<string,map<string,double>> get_fixed_info_map() {return fixed_info;}


private:
	bool initialized;
	vector<string> fixed_names;
	map<string, map<string, double>> fixed_info;
	void initialize();
};

/**
 * @brief A complete, CTL-space copy of a ParameterEnsemble - what to_csv() writes.
 *
 * The zero-copy EnsembleView hands back the *raw* matrix: whatever transform space the
 * ensemble happens to be in (usually NUM during a solve, i.e. log/offset/scaled), holding
 * only the adjustable parameters. That is the right thing for a caller who wants the numbers
 * the algorithm is actually working on, and it is free.
 *
 * This is the other half: back-transformed to CTL and with fixed and tied parameters merged
 * back in, in control-file order. It costs a copy and a transform per realization, which is
 * unavoidable - the values simply do not exist in that form anywhere in memory.
 */
struct ParameterSnapshot
{
	Eigen::MatrixXd values;      ///< n_reals x n_ctl_pars, CTL space
	vector<string> row_names;    ///< realization names, in the order to_csv writes them
	vector<string> col_names;    ///< every control-file parameter, in control-file order
};

class ParameterEnsemble : public Ensemble
{

public:
	//appends rows AND their per-realization fixed values. The base-class append_other_rows()
	//lives on Ensemble and cannot see the side channel, so appending through it silently
	//reverts every appended realization to control values - which is what the mou Pareto
	//archive was doing to its members' paired parameters.
	void append_rows_with_fixed(ParameterEnsemble& other, const vector<string>& rnames);
	void carry_fixed_from(ParameterEnsemble& other, const vector<string>& rnames);

	enum transStatus { CTL, NUM, MODEL };
	ParameterEnsemble(Pest *_pest_scenario_ptr, std::mt19937* rand_gen_ptr);
	ParameterEnsemble(Pest *_pest_scenario_ptr, std::mt19937* rand_gen_ptr, Eigen::MatrixXd _reals, vector<string> _real_names, vector<string> _var_names);
	ParameterEnsemble(Pest* _pest_scenario);
	ParameterEnsemble() { ; }
	ParameterEnsemble zeros_like(int nrows = -1);


	void set_zeros();
	void from_csv(string file_name, bool forgive = false);	
	void from_binary(string file_name, bool forgive = false);

	void from_eigen_mat(Eigen::MatrixXd mat, const vector<string> &_real_names, const vector<string> &_var_names,
		transStatus _tstat = transStatus::NUM);
	map<string,double>  enforce_bounds(PerformanceLog* plog, bool shrink);
	map<string,double> enforce_change_limits_and_bounds(PerformanceLog* plog, ParameterEnsemble& other);
	void to_csv(string file_name);
	void to_csv_by_reals(ofstream &csv, bool write_header=true);

	/// A complete CTL-space copy including fixed and tied parameters - the same values
	/// to_csv() writes, which is why to_csv_by_reals() is built on this. Use an EnsembleView
	/// instead when the raw (usually NUM-space, adjustable-only) numbers are what is wanted;
	/// consult get_trans_status() to know which space that view is in.
	ParameterSnapshot get_ctl_snapshot();

	/// Push a CTL-space snapshot back into the ensemble - the inverse of get_ctl_snapshot().
	/// Realizations and parameters are matched by name, so column or row order in the
	/// snapshot does not matter; the snapshot must cover every realization and every
	/// adjustable and fixed parameter this ensemble currently holds. Tied parameters are
	/// ignored because they are derived from their parents, not stored.
	void set_from_ctl_snapshot(const ParameterSnapshot& snap);
	void to_csv_by_vars(ofstream &csv, bool write_header=true);
	//Pest* get_pest_scenario_ptr() { return &pest_scenario; }
	transStatus get_trans_status() const { return tstat; }
	void set_trans_status(transStatus _tstat) { tstat = _tstat; }
	void set_pest_scenario_ptr(Pest* _pest_scenario) { pest_scenario_ptr = _pest_scenario; par_transform = _pest_scenario->get_base_par_tran_seq(); }
	const ParamTransformSeq& get_par_transform() const { return par_transform; }
	void transform_ip(transStatus to_tstat);
	void set_pest_scenario(Pest *_pest_scenario);
	// keyed by realization NAME, not position, so a caller can add, drop or reorder
	// realizations between queueing the runs and processing them
	map<string,int> add_runs(RunManagerAbstract *run_mgr_ptr,const vector<int> &real_idxs=vector<int>(),
	        int da_cycle=NetPackage::NULL_DA_CYCLE, string additional_tag="");
	void set_fixed_names();
	void draw_uniform(int num_reals, vector<string> par_names, PerformanceLog* plog, int level, ofstream& frec);
	map<string,double> draw(int num_reals, Parameters par, Covariance &cov, PerformanceLog *plog, int level, ofstream& frec);
	Covariance get_diagonal_cov_matrix();
	void to_binary_ordered(string filename);
	void to_binary_unordered(string filename);
	void to_binary(string filename);
	void to_dense(string filename);
	void to_dense_unordered(string filename);
	void to_dense_ordered(string filename);
	void clear_fixed_map() { pfinfo.clear(); }
	void replace_col_vals_and_fixed(const vector<string>& other_var_names, const Eigen::MatrixXd& mat);
	FixedParInfo& get_fixed_info() { return pfinfo; }
	void set_fixed_info(FixedParInfo _pfinfo) { pfinfo = _pfinfo; }
	void keep_rows(const vector<int>& keep, bool update_fixed_map = false);
	void keep_rows(const vector<string>& keep, bool update_fixed_map = false);

private:
	ParamTransformSeq par_transform;
	transStatus tstat;
	void save_fixed(vector<string>& fixed_names);
	void fill_fixed(const map<string, int> &header_info, vector<string>& fixed_names);
	void fill_missing_from_ctl(const map<string, int> &header_info, vector<string>& fixed_names);
	void replace_fixed(string real_name,Parameters &pars,bool to_model=false);
	//true when every transformation acts on one parameter at a time (log, scale, offset, fixed,
	//no tied pars), so a row can be moved between spaces column by column instead of through
	//a name-keyed map of every parameter
	bool per_par_transforms();
	void prep_par_ensemble_after_read(map<string,int>& header_info);
	FixedParInfo pfinfo;
};

class ObservationEnsemble : public Ensemble
{
public:
	ObservationEnsemble(Pest *_pest_scenario_ptr, std::mt19937* rand_gen_ptr);
	ObservationEnsemble(Pest *_pest_scenario_ptr, std::mt19937* rand_gen_ptr, Eigen::MatrixXd _reals, vector<string> _real_names, vector<string> _var_names);
	ObservationEnsemble(Pest* _pest_scenario);
	ObservationEnsemble() { ; }
	void to_binary(string filename) { Ensemble::to_binary(filename, true); }
    void to_dense(string filename) { Ensemble::to_dense(filename); }

	void update_from_obs(int row_idx, Observations &obs);
	void update_from_obs(string real_name, Observations &obs);
	void from_csv(string file_name);
	void from_eigen_mat(Eigen::MatrixXd mat, const vector<string> &_real_names, const vector<string> &_var_names);
	void from_binary(string file_name);
	// Takes the name-keyed map from add_runs(). Only the INPUT needs to be by name: it has to
	// survive the caller adding, dropping or reordering realizations between queueing the runs
	// and processing them. The returned failed-run positions are resolved here, against the
	// membership as it stands now, so they stay valid for the caller's drop_rows() calls.
	//
	// par_real_names is the parameter ensemble's realization names in current order. It is
	// needed because real_run_ids is keyed by PAR realization name while this is the OBS
	// ensemble, and the two name sets are allowed to differ - pest++ pairs par and obs
	// realizations by position, not by name (see drop_bad_reals()). Pass empty when the two
	// name sets are known to match.
	// `abandoned_idxs`, when given, receives the subset of the returned indices whose runs were
	// CANCELLED rather than having failed. Both lose their realization and both appear in the
	// return value - the distinction is for the message, because "4 runs failed" sends a user
	// looking for a model problem that preemption deliberately caused.
	vector<int> update_from_runs(map<string,int> &real_run_ids, RunManagerAbstract *run_mgr_ptr,
		const vector<string>& par_real_names=vector<string>(),
		vector<int>* abandoned_idxs=nullptr);
	vector<int> update_from_runs(map<string,int>& real_run_ids, RunManagerAbstract* run_mgr_ptr, ParameterEnsemble& run_mgr_pe,
		const vector<string>& par_real_names=vector<string>(),
		vector<int>* abandoned_idxs=nullptr);

	// Maps queued runs onto the rows they belong to now. key_names is the realization names in
	// current row order; n_rows bounds it to the receiving ensemble. Returns (row, run_id) in
	// ascending row order, skipping any run whose realization is gone. Static and free of run
	// manager state so the mapping can be exercised on its own.
	static vector<pair<int,int>> resolve_run_positions(const map<string,int>& real_run_ids,
		const vector<string>& key_names, int n_rows);

	void draw(int num_reals, Covariance &cov, PerformanceLog *plog, int level, ofstream& frec);
	void initialize_without_noise(int num_reals);
	// clamp realizations to the 'lower_bound' / 'upper_bound' columns of the external obs data.
	// names limits which columns are clamped (empty == all).  report lists every bounded obs
	// and its bounds; a summary of what was clamped is always written when anything was.
	// returns the number of values clamped.
	int enforce_obs_bounds(ofstream& frec, bool report, const vector<string>& names=vector<string>());
};



class DrawThread
{
public:

	DrawThread(PerformanceLog *_performance_log, Covariance &_cov,Eigen::MatrixXd *_draws_ptr,
		vector<string> &_group_keys, const map<string,vector<string>> &_grouper);
	
	void work(int thread_id, int num_reals, int ies_verbose, map<string, int> idx_map, map<string, double> std_map);


private:
    //int num_real, ies_verbose;
	Eigen::MatrixXd *draws_ptr;
	PerformanceLog* performance_log;
	Covariance cov;
	//Eigen::MatrixXd draws;
	vector<string> group_keys;
	//map<string, int> idx_map;
	map<string, vector<string>> grouper;
	//map<string, double> std_map;
	mutex cov_lock, draw_lock, key_lock, pfm_lock;
};


#endif
