#ifndef MODEL_INTERFACE_H_
#define MODEL_INTERFACE_H_

#include <vector>
#include <atomic>
#include <memory>
#include <string>
#include <unordered_set>
#include <mutex>
#include "Transformable.h"
#include "utilities.h"

using namespace std;

class TemplateFile {
public:
	static vector<int> find_all_marker_indices(const string& line, const string& marker);
	TemplateFile(string _tpl_filename, bool _fill_zeros=false, bool _force_decimal=false): tpl_filename(_tpl_filename),line_num(0),
	fill_zeros(_fill_zeros),force_decimal(_force_decimal){ ; }
	unordered_set<string> parse_and_check();
	Parameters write_input_file(const string& input_filename, Parameters& pars);
	void throw_tpl_error(const string& message, int lnum=0, bool warn=false);
	void set_fill_zeros(bool _flag) { fill_zeros = _flag; }
	void set_force_decimal(bool _flag) {force_decimal = _flag;}
	string get_tpl_filename() { return tpl_filename; }
private:
	int line_num;
	string marker;
	string tpl_filename;
	vector<pair<string, pair<int, int>>> parse_tpl_line(const string& line);
	string cast_to_fixed_len_string(int size, double value, string& name);
	string read_line(ifstream& f_tpl);
	void prep_tpl_file_for_reading(ifstream& f_tpl);
	unordered_set<string> get_names(ifstream& f);
	bool fill_zeros;
	bool force_decimal;
	
};

class ThreadedTemplateProcess {
public:
	ThreadedTemplateProcess(vector<string> _tplfile_vec, vector<string> _inpfile_vec, bool _fill, bool _force_decimal) :
		tplfile_vec(_tplfile_vec), inpfile_vec(_inpfile_vec), fill(_fill), force_decimal(_force_decimal) {;};
	void work(int tid, vector<int>& tpl_idx, Parameters pars, Parameters& pro_pars);
private:
	vector<string> tplfile_vec;
	vector<string> inpfile_vec;
	bool fill;
	bool force_decimal;
	mutex par_lock, idx_lock;
};

class ThreadedInstructionProcess {
public:
	ThreadedInstructionProcess(vector<string> _insfile_vec, vector<string> _outfile_vec) :
		insfile_vec(_insfile_vec), outfile_vec(_outfile_vec){;};
	void work(int tid, vector<int>& ins_idx, Observations& obs, string additional_ins_delims);
private:
	vector<string> insfile_vec;
	vector<string> outfile_vec;
	mutex obs_lock, idx_lock;
};


class InstructionFile {
	
public:
	InstructionFile(string _ins_filename, string _additional_delimiters="");
	unordered_set<string> parse_and_check();
	Observations read_output_file(const string& output_filename);
	/**
	 * @brief Read what can be read. Never throws.
	 *
	 * The forgiving twin of read_output_file(), for asking a run that is STILL GOING what it
	 * has so far (see docs/api_part1/panther_preemption.md). The strict version is unchanged
	 * and must stay that way: a run that genuinely finishes still has to fail loudly on a
	 * malformed output file.
	 *
	 * Why this could not be done by catching read_output_file()'s exception: the strict
	 * version built its observations in a LOCAL and returned by value, so everything read
	 * before the failure died with the stack frame. Catching it higher up would have caught
	 * an exception and no data. The parse now writes into a caller-owned Observations, which
	 * is the whole trick - what was read survives the throw.
	 *
	 * @param obs      observations successfully read; absent means not read
	 * @param missing  names this instruction file covers that are NOT in obs
	 * @param problems what went wrong, in words, rather than thrown
	 */
	void try_read_output_file(const string& output_filename, Observations& obs,
		vector<string>& missing, vector<string>& problems);
	void set_additional_delimiters(string delims) { additional_delimiters = delims; }

	/**
	 * @brief What the three obs instructions do when they turn a token into a double.
	 *
	 * PROTOTYPE. Static and public so it can be tested on its own rather than only through an
	 * instruction file - this is the one place a model's output becomes a number, so it wants
	 * hammering directly.
	 *
	 * Two things it does that a bare stod() does not:
	 *
	 * 1. The FORTRAN fall-back. `Ew.d`/`ESw.d` drop the 'E' once the exponent needs three
	 *    digits, so a model writes `0.3000000-309` or `3.0000000-310`, and 'D' exponents are
	 *    still common in older code. Both are rejected by stod(). This is only ever tried
	 *    AFTER a straight parse has failed, so nothing that reads correctly today changes.
	 *    It is deliberately narrow - see the .cpp - because the failure mode of a loose
	 *    fall-back is inventing a plausible number out of something that is not one.
	 *
	 * 2. Underflow rounds to zero instead of being refused. A subnormal carries so few
	 *    significant bits that it is noise, and a model that produced one is telling us its
	 *    answer is zero. Overflow, inf and nan are still refused: those are not small, they
	 *    are wrong.
	 *
	 * strtod() rather than stod() underneath on purpose: stod() throws out_of_range on
	 * underflow, which destroys the value before we can decide it is a zero.
	 *
	 * @param token  the string lifted out of the output file
	 * @param value  the number, on success
	 * @param why    on failure, what was wrong, for the caller's error message
	 * @return true if token is a number we are willing to use
	 */
	static bool try_parse_double(const string& token, double& value, string& why);

private:
	/// The parse, writing into a caller-owned Observations so a throw does not destroy what
	/// was read. Both public readers are thin wrappers over this.
	void read_output_file(const string& output_filename, Observations& obs);
	/// Stage the newline-terminated prefix of a file for a tolerant read; "" if none yet.
	string write_complete_lines_to_temp(const string& output_filename);
	int ins_line_num, out_line_num;
	char marker;
	string ins_filename, last_out_line, last_ins_line;
	vector<pair<char, char>> obs_tags;
	pair<string, double> execute_fixed(const string& token, string& line, ifstream& f_out);
	pair<string, double> execute_semi(const string& token, string& line, ifstream& f_out);
	pair<string, double> execute_free(const string& token, string& line, ifstream& f_out, const string& next_marker="");
	void execute_tab(const string& token, string& line, ifstream& f_out);
	void execute_primary(const string& token, string& line, ifstream& f_out);
	bool execute_secondary(const string& token, string& line, ifstream& f_out,bool all_markers_so_far);
	void execute_whitespace(const string& token, string& line, ifstream& f_out);
	void execute_line_advance(const string& token, string& line, ifstream& f_out);
	void prep_ins_file_for_reading(ifstream& f_ins);
	string read_ins_line(ifstream& f_ins);
	string read_out_line(ifstream& f_out);
	void throw_ins_error(const string& message, int ins_lnum = 0, int out_lnum=0, bool warn = false);
	string parse_obs_name_from_token(const string& token);
	vector<string> tokenize_ins_line(const string& line);
	pair<string, pair<int, int>> parse_obs_instruction(const string& token, const string& close_tag);
	string additional_delimiters;
	
	void tokenize(const std::string& str, vector<string>& tokens, const std::string& delimiters, const bool trimEmpty=true, int mx_tokens=-1);
	

};


class ModelInterface{
public:
	ModelInterface() { ; }
	//ModelInterface(Pest* _pest_scenario_ptr) { pest_scenario_ptr = _pest_scenario_ptr; }
	ModelInterface(vector<string> _tplfile_vec, vector<string> _inpfile_vec, vector<string>
		_insfile_vec, vector<string> _outfile_vec, vector<string> _comline_vec);
	void throw_mio_error(string base_message);
	/**
	 * @brief Are the output files on disk this run's, rather than the previous run's?
	 *
	 * False from the moment a run is accepted until remove_existing() has cleared the old
	 * files. A partial read taken in that window returns the PREVIOUS realization's results -
	 * complete, well-formed and belonging to somebody else - which is how mid-run screening
	 * abandoned a run that did not violate anything.
	 *
	 * Atomic because the run thread sets it and the agent's message loop reads it.
	 */
	bool outputs_are_current() const { return outputs_cleared && outputs_cleared->load(); }
	/// Call when a run is ACCEPTED, before the run thread starts, so the window is closed from
	/// the first instant rather than from whenever the thread happens to be scheduled.
	void mark_outputs_stale() { if (outputs_cleared) outputs_cleared->store(false); }

	void run(Parameters* pars, Observations* obs);
	void run(pest_utils::thread_flag* terminate, pest_utils::thread_flag* finished,
		exception_ptr& eptr,
		Parameters* par, Observations* obs);
	void check_io_access();
	void check_tplins(const vector<string> &par_names, const vector<string> &obs_names);
	void set_additional_ins_delimiters(string delims) { additional_ins_delimiters = delims; }
	void set_fill_tpl_zeros(bool _flag) { fill_tpl_zeros = _flag; }
	void set_tpl_force_decimal(bool _flag) {tpl_force_decimal = _flag;}
	void set_num_threads(int _num_threads) { num_threads = _num_threads; }
	void set_sleep_ms(int _sleep_ms){sleep_ms = _sleep_ms;}
    void set_should_echo(bool _should_echo){should_echo=_should_echo;}

private:
	/// see outputs_are_current(): false until this run's remove_existing() has run.
	/// Held by shared_ptr because a bare std::atomic would delete this class's copy
	/// assignment, and the agent reassigns its ModelInterface wholesale when a da cycle
	/// swaps the model definition.
	std::shared_ptr<std::atomic<bool>> outputs_cleared = std::make_shared<std::atomic<bool>>(false);
	int num_threads;
	int sleep_ms;
	//Pest* pest_scenario_ptr;
	vector<TemplateFile> templatefiles;
	vector<InstructionFile> instructionfiles;
	vector<string> insfile_vec; 
	vector<string> inpfile_vec; 
	vector<string> outfile_vec; 
	vector<string> tplfile_vec; 
	vector<string> comline_vec; 
	bool fill_tpl_zeros;
	bool tpl_force_decimal;
	string additional_ins_delimiters;
    bool should_echo;

	void write_input_files(Parameters *pars_ptr);
	void read_output_files(Observations *obs_ptr);
public:
	/**
	 * @brief Read whatever the output files hold RIGHT NOW. Never throws.
	 *
	 * The model-interface half of partial results (docs/api_part1/panther_preemption.md): for
	 * asking a run that is still going what it has, without disturbing it and without the
	 * strict reader's all-or-nothing contract.
	 *
	 * Every observation the instruction files cover appears in `obs`. Ones that could not be
	 * read carry Transformable::no_data AND are named in `missing`. Both are needed: filling
	 * with zero would be indefensible - zero is a plausible simulated value and a caller
	 * computing phi against it gets a confident wrong answer - but a sentinel alone makes a
	 * caller scan for magic numbers to ask "how much of this run do I actually have?".
	 *
	 * Deliberately SERIAL, unlike read_output_files(). This runs once per preemption request
	 * rather than once per model run, so thread-parallelism buys nothing measurable and would
	 * add a concurrency surface to the one path whose whole job is to be unfailing.
	 *
	 * @param missing   observations that could not be read, by name
	 * @param problems  what went wrong, in words
	 */
	void try_read_output_files(Observations *obs_ptr, vector<string>& missing,
		vector<string>& problems);
private:
	void remove_existing();
	void scrub_filename_ip(string& fname);

};

#endif /* MODEL_INTERFACE_H_ */

