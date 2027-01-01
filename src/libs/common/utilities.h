#ifndef UTILITIES_H_
#define UTILITIES_H_

/* @file
 @brief Utility Functions

 This file contains a variety of utility functions for string and numeric operations.
*/

#include <string>
#include <stdexcept>
//#include <sstream>
#include <vector>
#include <map>
#include <set>
#include <mutex>
#include <exception>
#include "pest_error.h"
#include "Transformable.h"
#include "network_package.h"
#include <thread>
#include <chrono>
#include <Eigen/Dense>
#include <Eigen/Sparse>


const string QUIT_FILENAME = "pest.stp";

//printing functions
std::ostream& operator<< (std::ostream &os, const std::set<std::string> val);
std::ostream& operator<< (std::ostream &os, const std::vector<std::string> val);
void print(std::set<std::string> val, std::ostream &os, int indent=0);

namespace pest_utils
{

	enum CASE_CONV{NO_CONV, TO_UPPER, TO_LOWER};

	double get_duration_sec(std::chrono::system_clock::time_point start_time);

   /* @brief Sign of a number

   Returns the sign of a val (-1, 1 or 0).
  */
	inline int sign(double val)
	{
		if (val > 0) return 1;
		if (val < 0) return -1;
		return 0;
	}


	vector<string> tokenize_w_quotes(const std::string& input);

	/* @brief Splits a string and returns the sub-strings.

	String str is split into sub-strings using the characters specified
	in delimiters and the sub-strings are are returned in the tokens container.
	If trimEmpty is specified as true, empty records are removed from
	tokens before it is returned
	*/
	template < class ContainerT >
	void tokenize(const std::string& str, ContainerT& tokens,
		const std::string& delimiters=" \t\n\r", const bool trimEmpty=true);


	/* @brief Convert a string to another type.

	String s is converted to the type of the return variable x.  If extra
	characters are left over after the conversion and failIfLeftoverChars is set
	to true, a PestConversionError exception is thrown
	*/
	template<typename T>
	inline void convert_ip(string const &s, T& x, bool failIfLeftoverChars = true)
	{
		istringstream i(s);
		char c;
		if (!(i >> x) || (failIfLeftoverChars && i.get(c))) {
			throw PestConversionError(s);
		}
	}

	/* @brief Convert a string to another type.

	String s is converted to the type T.  If extra
	characters are left over after the conversion and failIfLeftoverChars is set
	to true, a PestConversionError exception is thrown.

	The tepmplatized return type must be included in the function call.  The following example shows
	how to call this function to convert a string to an integer
	convert_cp<int>("10")
	*/
	template<typename T>
	inline T convert_cp(std::string const& s,
		bool failIfLeftoverChars = true)
	{
		T x;
		convert_ip(s, x, failIfLeftoverChars);
		return x;
	}

	void strip_nonascii_ip(string &s);
	/* @brief Strip leading and/or trailing characters from a string

		The characters contained in argument delimiters are stripped from
		string s.  op can be specified as "front", "back" or "both" to control
		whether the characters are stripped from the beginning, end or both sides
		of string s.
	*/



	std::string& strip_ip(string &s, const string &op="both",
		const string &delimiters=" \t\n\r");

	/* @brief Strip leading and/or trailing characters from a string

		The characters contained in argument delimiters are stripped from
		string s and the updated string is returned without modifying s.  op can be specified as "front", "back" or "both" to control
		whether the characters are stripped from the beginning, end or both sides
		of string s.
	*/
	string strip_cp(const string &s, const string &op="both",
		const string &delimiters=" \t\n\r");

	/* @brief Convert all the characters in a string to upper case

		All characters in string s are converted to upper case
	*/
	void upper_ip(string &s);

	/* @brief Convert all the characters in a string to upper case

		All characters in string s are converted to upper case and returned as
		a new string without modifying the original string
	*/
	string upper_cp(const string &s);

		/* @brief Convert all the characters in a string to upper case.

		All characters in string s are converted to lower case.
	*/
	string upper(char *);

	void lower_ip(string &s);

	/* @brief Convert all the characters in a string to lower case.

		All characters in string s are converted to lower case and returned as
		a new string without modifying the original string.
	*/
	string lower_cp(const string &s);

	/* @brief Return the base filename (filename without the "." extension).
	*/
	string get_base_filename(const string &s);

	/* @brief Converts a C++ string to a FORTRAN character array.

		Converts string "in" to a FORTRAN character array of length "length".
	*/
	void string_to_fortran_char(string in, char out[], int length, CASE_CONV conv_type=NO_CONV);

	vector<char> string_as_fortran_char_ptr(string in, int length);


	string get_filename_without_ext(const string &filename);
	/* @brief Given a combined path and filename return just the filename.

		Given path the combined path and filename complete_path, return just the filename.
	*/
	string get_filename_ext(const string &filename);

	string get_filename(const string &complete_path);

	/* @brief Given a combined path and filename return just the pathname.

		Given path the combined path and filename complete_path, return just the pathname.
	*/
	string get_pathname(const string &complete_path);


	template <class keyType, class dataType>
	vector<keyType> get_map_keys(const map<keyType,dataType> &my_map);

class String2CharPtr
{
public:
	String2CharPtr(const std::string &str);
	char *get_char_ptr();
	~String2CharPtr() {}
private:
	std::vector<char> my_str;
};


class StringvecFortranCharArray
{
public:
	StringvecFortranCharArray(const vector<string> in, int length, CASE_CONV conv_type=NO_CONV );
	char *get_prt();
	~StringvecFortranCharArray();
private:
	char *fort_array;

};

template <class type>
class CompareItemInSet
{
	public:
		CompareItemInSet(const std::set<type> &_set_ref) : set_ref(_set_ref){};
		bool operator()(const type &item) {return set_ref.count(item) > 0;}
		~CompareItemInSet(){}
	private:
		const std::set<type> &set_ref;
};



void copyfile(const string &from_file, const string &to_file);

std::string fortran_str_2_string(char *fstr, int str_len);

std::vector<std::string> fortran_str_array_2_vec(char *fstr, int str_len, int fstr_len);

void read_par(ifstream &fin, Parameters &pars);

void read_res(string &res_filename, Observations &obs);

bool check_exist_in(std::string filename);

bool check_exist_out(std::string filename);

void try_clean_up_run_storage_files(const string& case_name);

map<string, string> parse_plusplus_line(const string& line);

//template <class dataType>
//void read_twocol_ascii_to_map(std::map<std::string, dataType> &result,std::string filename, int header_lines=0, int data_col=1);

map<string, double> read_twocol_ascii_to_map(std::string filename, int header_lines = 0, int data_col = 1);

map<string,map<string, double>> read_csv_to_nested_map(string filename, vector<string>& index);

vector<string> read_onecol_ascii_to_vector(std::string filename);

bool parse_string_arg_to_bool(string arg);

class thread_flag
{
public:

	thread_flag(bool _flag);
	bool set(bool _flag);
	bool get();

private:
	bool flag;
	std::mutex m;

};

/** Run ONE shell command to completion on whichever OS this is.
 *
 * The single system-call site: everything that spawns a model process goes through here, so
 * the platform difference is written down once. It is not incidental. Windows puts the child
 * in a JOB OBJECT with JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE; posix starts it in its own process
 * group and signals the NEGATED pid. Both exist so GRANDCHILDREN die too - a forward-run
 * command is usually a script that launches the real model, so killing only the direct child
 * leaves the model running, holding the working directory and writing output files that the
 * next run will read as its own.
 *
 * @param terminate  polled between sleeps; null means "cannot be cancelled"
 * @param should_echo  narrate the command, pid and exit code to stdout
 * @param sleep_ms  poll interval while waiting
 * @return true if the command ran to completion, false if `terminate` cancelled it
 * @throws std::runtime_error / PestError on a failed start, a non-zero exit, or a failed kill
 */
bool run_command(const std::string& cmd_string,
	thread_flag* terminate = nullptr, bool should_echo = true, int sleep_ms = 10);

/** Report an error that stops the program: on the screen, and appended to the rec file when one
 * is known.  A run whose screen output is not kept (agents started by a script, a scheduler)
 * still records in the rec file why it stopped.
 *
 * @param rec_filename the rec file to append to; empty if it is not known yet
 * @param what the error message; empty for an error with no message
 */
void report_fatal_error(const std::string& rec_filename, const std::string& what);

/** Run a sequence of shell commands to completion, honouring a cooperative cancel flag.
 *
 * The OS-specific half of "call the forward model", lifted out of ModelInterface::run() so the
 * other places that spawn model processes do not each carry their own copy - RunManagerExternal
 * already had a near-duplicate, and the two had drifted.
 *
 * Stops at the first cancelled command rather than starting the rest: the commands are a
 * pipeline, so running step 3 after step 2 was killed would feed it half-written inputs.
 *
 * @param terminate  polled between sleeps; null means "cannot be cancelled"
 * @param should_echo  whether to narrate commands, pids and exit codes to stdout
 * @param sleep_ms  poll interval while waiting on a command
 * @return true if every command ran to completion, false if `terminate` stopped it early - in
 *         which case there are NO results to read, and the caller must not read any
 * @throws std::runtime_error / PestError on a failed start, a non-zero exit, or a failed kill
 */
bool run_commands(const std::vector<std::string>& comline_vec,
	thread_flag* terminate = nullptr, bool should_echo = true, int sleep_ms = 10);

/** the tail end of a file, mashed into one printable line of at most `max_chars`.
 *
 * this is for reporting what a long running model is up to without having to capture its
 * stdout. a file instead of a pipe because the reader and the writer are on different threads -
 * the agent's message loop answers a request while the run thread is going - and with a file
 * you dont need a shared buffer or a lock to make that safe.
 *
 * three things in here are why this is a function instead of four lines at the call site:
 *
 *  - seeking into the middle of a file lands you mid-line, and half a line looks like garbage,
 *    so we throw away the partial line at the front
 *  - newlines turn into " | " and non-printables turn into spaces, because NetPackage::reset()
 *    drops anything outside 32-126 rather than replacing it. if you dont do this, two lines
 *    show up welded together into one word
 *  - if it is too long we cut from the front and keep the newest part, which is the whole point
 *
 * @return the tail, or an empty string if the file is missing, empty, cant be read, or is one
 *         line longer than the read window. never throws - everybody calling this is just
 *         reporting something extra and shouldnt fail because of it
 */
std::string read_file_tail(const std::string& filename, int max_chars);


//class thread_exceptions
//{
//public:
//
//	thread_exceptions() {}
//	void add(std::exception_ptr ex_ptr);
//	void rethrow();
//	int size(){ return shared_exception_vec.size(); }
//	string what();
//private:
//	std::vector<std::exception_ptr> shared_exception_vec;
//	std::mutex m;
//
//};

//class thread_RAII
//{
//	thread& t;
//public:
//	thread_RAII(thread& th) :t(th)
//	{
//	}
//
//	~thread_RAII()
//	{
//		if (t.joinable())
//		{
//			t.join();
//		}
//	}
//
//private:
//	// copy constructor
//	thread_RAII(const thread_RAII& thr);
//
//	// copy-assignment operator
//	thread_RAII& operator=(const thread_RAII& thr);
//};
//

void read_binary_matrix_header(const string& filename, int& tmp1, int& tmp2, int& tmp3);
void read_binary_matrix_header(ifstream& in, int& tmp1, int& tmp2, int& tmp3);
vector<string> read_dense_binary_remaining_row_names(ifstream& in,const vector<string>& col_names);
vector<string> read_dense_binary_col_names(ifstream& in,int n_col);
bool is_dense_binary_matrix(int tmp1, int tmp2, int tmp3);
bool read_dense_binary_records(ifstream& in,int n_records, int n_col,vector<string>& row_names, vector<vector<double>>& rec_vecs);
void read_dense_binary(const string& filename, vector<string>& row_names, vector<string>& col_names, Eigen::MatrixXd& matrix);
bool read_binary(const string &filename, vector<string> &row_names, vector<string> &col_names, Eigen::SparseMatrix<double> &matrix);

bool read_binary(const string &filename, vector<string> &row_names, vector<string> &col_names, Eigen::MatrixXd &matrix);

void prep_save_dense_binary(ofstream& out,const vector<string>& col_names);
void save_dense_binary(ofstream& out,const vector<string>& row_names,Eigen::MatrixXd& data);
void save_dense_binary(ofstream& out,const string& row_name,Eigen::VectorXd& data);
void save_binary(const string &filename, const vector<string> &row_names, const vector<string> &col_names, const Eigen::SparseMatrix<double> &matrix);
void save_binary_extfmt(const string &filename,const  vector<string> &row_names, const vector<string> &col_names, const Eigen::SparseMatrix<double> &matrix);
void save_binary_orgfmt(const string &filename, const vector<string> &row_names, const vector<string> &col_names, const Eigen::SparseMatrix<double> &matrix);

class ExternalCtlFile
{
public:
	ExternalCtlFile(const string& _line, bool _cast=true);
	string get_filename() { return filename;  }
	vector<string> get_col_names() { return col_names; }
	vector<int> get_row_order() { return row_order; }
	set<string> get_col_set() { return set<string>(col_names.begin(), col_names.end()); }
	set<int> get_row_set() { return set<int>(row_order.begin(), row_order.end()); }

	map<string, string> get_row_map(int idx, vector<string> include_cols=vector<string>());
	map<string, string> get_row_map(string key, string col_name, vector<string> include_cols=vector<string>());
	vector<string> get_row_vector(int idx, vector<string> include_cols = vector<string>());
	vector<string> get_row_vector(string key, string col_name, vector<string> include_cols = vector<string>());
	vector<string> get_col_string_vector(string col_name);
	void set_index_col_name(string& _col_name);
	void set_data_value(const string& row_name, const string& col_name, const string& value, bool forgive=false);
	string get_index_col_name() { return index_col_name; }
	template<typename t>
	inline void fill_col_vector(string col_name, vector<t> &col_vector);
	void read_file(ofstream& f_rec);
	void keep_cols(set<string>& keep_cols);
	void clear() { for (auto& c : col_data) c.clear(); }
	/// only store these columns when read_file() runs (names any case). the other columns are
	/// still listed in the col names but read back as empty. empty set (default) stores all
	void set_read_cols(const set<string>& cols);
	
private:
	bool cast;
	//ofstream& f_rec;
	string line, filename, index_col_name;
	string delim,missing_val;
	vector<string> col_names;
	// the key of each row (its line number in the file, less one), in file order
	vector<int> row_order;
	void parse_control_record();
	// the values, one list per column in the same order as col_names, one entry per row in
	// row_order order. a column that wasn't kept is an empty list and reads back as ""
	vector<vector<string>> col_data;
	set<string> read_cols;
	// position of row key idx in row_order, -1 if not there
	int row_pos(int idx) const;
	// position of col in col_names, -1 if not there
	int col_pos(const string& col) const;
	const string& cell(int pos, int icol) const;
	void throw_externalctrlfile_error(const string message);
	bool isduplicated(string col_name);
	int get_row_idx(string key, string col_name);
};


template<typename t>
inline void ExternalCtlFile::fill_col_vector(string col_name, vector<t>& col_vector)
{
	/*stringstream ss;
	set<string> cnames = get_col_set();
	if (cnames.find(col_name) == cnames.end())
		throw_externalctrlfile_error("get_col_vector() error: col_name '" + col_name + "' not in col_names");
	t tval;
	string sval;
	for (auto ro : row_order)
	{*/
	stringstream ss;
	string sval;
	t tval;
	vector<string> s_col_vector = get_col_string_vector(col_name);
	for (int i = 0; i < s_col_vector.size(); i++)
	{
		sval = s_col_vector[i];
		if (sval == missing_val)
		{
			ss.str("");
			ss << "fill_col_vector() error: missing value in row " << row_order[i] << " and column '" + col_name + "'";
			throw_externalctrlfile_error(ss.str());
		}
		convert_ip(sval, tval);
		col_vector.push_back(tval);
	}
}



string get_time_string();
string get_time_string_short();
bool cmp_pair(pair<string,double>& first, pair<string,double>& second);

/** what is in 'pest.stp', or 0 if there is nothing to do.
 *
 * the values that mean something, and who cares about them:
 *
 *   1, 2  stop - every tool does this
 *   3     pause - not implemented, gets reported and treated as 0
 *   4     stop, run manager has handed control back (caller removes the file)
 *   5     panther master only: ask every running agent for partial results
 *   6 N   panther master only: kill run id N and give up on it
 *
 * 5 and 6 are commands to a master that is already running, not requests to stop, so every
 * other tool just ignores them - all the existing call sites check for 1, 2 and 4 by name, so
 * anything else falls right through. the master deletes the file once it acts on it, which is
 * what keeps a one-off command from firing over and over on every pass of the scheduling loop.
 *
 * note the check in each tool's main() at startup is stricter on purpose - it wont start if the
 * file has anything non-zero in it, since a file left over from a previous run isnt a command
 * to this one.
 */
int quit_file_found();

/** same thing, plus whatever else was on the line.
 *
 * `args` gets the rest of the whitespace-separated tokens, unparsed. right now only 6 uses one
 * (the run id to give up on), but the line was always getting tokenized anyway - we just threw
 * the extra values away - so reading them doesnt change the file format at all.
 *
 * @param args cleared, then filled with tokens 1..n from the first line
 */
int quit_file_found(std::vector<std::string>& args);

bool try_remove_quit_file();




class CmdLine {

public:
	enum class RunManagerType { SERIAL, PANTHER_MASTER, PANTHER_WORKER, GENIE, EXTERNAL };
	CmdLine(int argc, char* argv[]);
	string ctl_file_name;
	string panther_host_name;
	string org_cmdline_str;
	string panther_port;
	string opersys;
	string cwd;
	bool jac_restart;
	bool restart;
	/// set when -v/--version was asked for. The version has already been printed and no
	/// other member is populated; the caller should just stop. This is a flag rather than a
	/// throw because asking for the version is not an error - and it used to be an exit(0)
	/// buried in library code, which is fatal to an embedding process.
	bool version_requested = false;
	RunManagerType runmanagertype;

	/// true when the command line is just `-v` or `--version`.  when it is, the version
	/// number and nothing else has been written to stdout, so `pestpp-ies --version` can be
	/// captured by a script.  each main() calls this before it prints its banner and returns
	/// 0 if it answers true - that ordering is the whole point, the constructor is too late.
	static bool version_only(int argc, char* argv[]);

	void startup_report(ostream& s,string start_string);
private:
	void throw_cmdline_error(string message);

};




}  // end namespace pest_utils
#endif /* UTILITIES_H_ */
