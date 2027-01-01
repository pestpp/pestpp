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
/**
 * @file RunManagerPanther.cpp
 * @brief Implementation of RunManagerPanther.
 */


#include "network_wrapper.h"
#include "RunManagerPanther.h"
#include <chrono>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <vector>
#include <string>
#include <list>
#include <iterator>
#include <cassert>
#include <cstring>
#include <map>
#include <deque>
#include <utility>
#include <algorithm>
#include <cmath>
#include "network_wrapper.h"
#include "network_package.h"
#include "Transformable.h"
#include "utilities.h"
#include "Serialization.h"


using namespace std;
using namespace pest_utils;

/** The value of a "key:value" token in an agent's free-form info text, or empty if it is absent.
 *
 * Empty is an ordinary answer, not an error: an agent built before these were added sends none
 * of them, and it still has to connect and work.
 */
static string extract_info_token(const string& info_txt, const string& key)
{
	const string want = key + ":";
	size_t pos = info_txt.find(want);
	if (pos == string::npos)
		return "";
	// only a token START counts. without this, looking for "mem_total_mb" would also match the
	// tail of some future "host_mem_total_mb" and read the wrong number
	if ((pos != 0) && (info_txt[pos - 1] != ' ') && (info_txt[pos - 1] != '\t'))
		return "";
	const size_t beg = pos + want.size();
	const size_t end = info_txt.find_first_of(" \t", beg);
	return info_txt.substr(beg, (end == string::npos) ? string::npos : end - beg);
}

const int RunManagerPanther::BACKLOG = 1000;
const int RunManagerPanther::N_PINGS_UNRESPONSIVE = 3;
const int RunManagerPanther::MAX_PING_INTERVAL_SECS = 120;				// Ping each agent at least once every 2 minutes
const int RunManagerPanther::MAX_CONCURRENT_RUNS_LOWER_LIMIT = 1;
const int RunManagerPanther::IDLE_THREAD_SIGNAL_TIMEOUT_SECS = 10;  // Allow up to 10s for the run_idle_async() thread to acknowledge signals (pause idling, terminate)
const double RunManagerPanther::MIN_AVGRUNMINS_FOR_KILL = 0.01; //minimum avg runtime to try to kill and/or resched runs
//const int RunManagerPanther::MILLISECONDS_BETWEEN_ECHOS = 10;
//const int RunManagerPanther::TIMEOUT_MILLISECONDS = 10;

/**
 * @brief Agent info rec.
 *
 * @param _socket_fd Description.
 *
 * @return Description.
 */
AgentInfoRec::AgentInfoRec(int _socket_fd)
{
	socket_fd = _socket_fd;
	name_info_vec = w_getnameinfo_vec(_socket_fd);
	run_id = UNKNOWN_ID;
	group_id = UNKNOWN_ID;
	state = AgentInfoRec::State::NEW;
	work_dir = "";
	linpack_time = std::chrono::hours(-500);
	run_time = std::chrono::hours(-500);
	start_time = std::chrono::system_clock::now();
	last_ping_time = std::chrono::system_clock::now();
	ping = false;
	failed_pings = 0;
	failed_runs = 0;
	state_strings = vector<string>({ "NEW", "CWD_REQ", "CWD_RCV", "NAMES_SENT", "LINPACK_REQ", "LINPACK_RCV", "WAITING", "ACTIVE",
	"KILLED", "KILLED_FAILED", "COMPLETE", "QUARANTINED" });
	state = State::NEW;

}

/**
 * @brief Overloaded operator  operator.
 *
 * @return Description.
 */
bool AgentInfoRec::CompareTimes::operator() (const AgentInfoRec &a, const AgentInfoRec &b)
{
	bool ret = false;
	if (a.run_time > std::chrono::milliseconds(0) && b.run_time > std::chrono::milliseconds(0))
	{
		ret = (a.run_time < b.run_time);
	}
	else if (a.linpack_time > std::chrono::milliseconds(0) && b.linpack_time > std::chrono::milliseconds(0))
	{
		ret = (a.linpack_time < b.linpack_time);
	}
	return ret;
}


/**
 * @brief Get socket fd.
 *
 * @return Description.
 */
int AgentInfoRec::get_socket_fd() const
{
	return socket_fd;
}

/**
 * @brief Set socket fd.
 *
 * @param _socket_fd Description.
 */
void AgentInfoRec::set_socket_fd(int _socket_fd)
{
	socket_fd = _socket_fd;
}

/**
 * @brief Get hostname.
 *
 * @return Description.
 */
string AgentInfoRec::get_hostname()const
{
	return name_info_vec[0];
}

/**
 * @brief Get port.
 *
 * @return Description.
 */
string AgentInfoRec::get_port()const
{
	return name_info_vec[1];
}

/**
 * @brief Get socket name.
 *
 * @return Description.
 */
string AgentInfoRec::get_socket_name()const
{
	return name_info_vec[0] + ":" + name_info_vec[1];
}

/**
 * @brief Get run id.
 *
 * @return Description.
 */
int AgentInfoRec::get_run_id() const
{
	return run_id;
}

/**
 * @brief Set run id.
 *
 * @param _run_id Description.
 */
void AgentInfoRec::set_run_id(int _run_id)
{
	run_id = _run_id;
}

/**
 * @brief Get group id.
 *
 * @return Description.
 */
int AgentInfoRec::get_group_id() const
{
	return group_id;
}

/**
 * @brief Set group id.
 *
 * @param _group_id Description.
 */
void AgentInfoRec::set_group_id(int _group_id)
{
	group_id = _group_id;
}

/**
 * @brief Get state.
 *
 * @return Description.
 */
AgentInfoRec::State AgentInfoRec::get_state() const
{
	return state;
}

/**
 * @brief Set state.
 *
 * @param _state Description.
 */
void AgentInfoRec::set_state(const State &_state)
{
	if (_state == AgentInfoRec::State::ACTIVE)
	{
		throw PestError("AgentInfo::set_state: run_id and group_id must be supplied when state it set to active");
	}
	state = _state;
}

/**
 * @brief Set state.
 *
 * @param _state Description.
 * @param _run_id Description.
 * @param _group_id Description.
 */
void AgentInfoRec::set_state(const State &_state, int _run_id, int _group_id)
{
	state = _state;
	run_id = _run_id;
	group_id = _group_id;
}

/**
 * @brief Set work dir.
 *
 * @param _work_dir Description.
 */
void AgentInfoRec::set_work_dir(const std::string &_work_dir)
{
	work_dir = _work_dir;
}

/**
 * @brief Get work dir.
 *
 * @return Description.
 */
string AgentInfoRec::get_work_dir() const
{
	return work_dir;
}

/**
 * @brief Start timer.
 */
void AgentInfoRec::start_timer()
{
	start_time = std::chrono::system_clock::now();
}

/**
 * @brief End run.
 */
void AgentInfoRec::end_run()
{
	auto dt = std::chrono::system_clock::now() - start_time;
	if (run_time > std::chrono::hours(0))
	{
		run_time = run_time + dt;
		run_time /= 2;
	}
	else
	{
		run_time = dt;
	}
}

/**
 * @brief End linpack.
 */
void AgentInfoRec::end_linpack()
{
	linpack_time = std::chrono::system_clock::now() - start_time;
}

/**
 * @brief Get duration sec.
 *
 * @return Description.
 */
double AgentInfoRec::get_duration_sec() const
{
	chrono::system_clock::duration dt = chrono::system_clock::now() - start_time;
	return (double)std::chrono::duration_cast<std::chrono::milliseconds>(dt).count() / 1000.0;
}

/**
 * @brief Get duration minute.
 *
 * @return Description.
 */
double AgentInfoRec::get_duration_minute() const
{
	return get_duration_sec() / 60.0;
}

/**
 * @brief Get runtime sec.
 *
 * @return Description.
 */
double AgentInfoRec::get_runtime_sec() const
{
	return(double)std::chrono::duration_cast<std::chrono::milliseconds>(run_time).count() / 1000.0;
}

/**
 * @brief Get runtime minute.
 *
 * @return Description.
 */
double AgentInfoRec::get_runtime_minute() const
{
	double run_minutes = std::chrono::duration_cast<std::chrono::milliseconds>(run_time).count() / 60000.0;
	return run_minutes;
}

/**
 * @brief Get runtime.
 *
 * @return Description.
 */
double AgentInfoRec::get_runtime() const
{
	return double(run_time.count());
}

/**
 * @brief Get linpack time.
 *
 * @return Description.
 */
double AgentInfoRec::get_linpack_time() const
{
	return double(linpack_time.count());
}


/**
 * @brief Reset failed pings.
 */
void AgentInfoRec::reset_failed_pings()
{
	failed_pings = 0;
}

/**
 * @brief Add failed ping.
 *
 * @return Description.
 */
int AgentInfoRec::add_failed_ping()
{
	failed_pings++;
	return failed_pings;
}

/**
 * @brief Add failed run.
 *
 * @return Description.
 */
int AgentInfoRec::add_failed_run()
{
	failed_runs++;
	return failed_runs;
}

/**
 * @brief Set ping.
 *
 * @param val Description.
 */
void AgentInfoRec::set_ping(bool val)
{
	ping = val;
	//a success response
	if (!val) reset_failed_pings();
	//sending a request
	else reset_last_ping_time();
}

/**
 * @brief Get ping.
 *
 * @return Description.
 */
bool AgentInfoRec::get_ping() const
{
	return ping;
}

/**
 * @brief Get failed pings.
 *
 * @return Description.
 */
int AgentInfoRec::get_failed_pings() const
{
	return failed_pings;
}

/**
 * @brief Reset last ping time.
 */
void AgentInfoRec::reset_last_ping_time()
{
	last_ping_time = chrono::system_clock::now();
}

/**
 * @brief Seconds since last ping time.
 *
 * @return Description.
 */
int AgentInfoRec::seconds_since_last_ping_time() const
{
	return chrono::duration_cast<std::chrono::seconds>
		(chrono::system_clock::now() - last_ping_time).count();
}


RunManagerPanther::RunManagerPanther(const string& stor_filename, const string& _port, ofstream& _f_rmr, int _max_n_failure,
	double _overdue_reched_fac, double _overdue_giveup_fac, double _overdue_giveup_minutes, bool _should_echo, const vector<string>& par_names,
	const vector<string>& obs_names,int _timeout_milliseconds,int _echo_interval_milliseconds, bool _persistent_workers,
	int _min_ping_interval_secs)

	: RunManagerAbstract(vector<string>(), vector<string>(), vector<string>(),
		vector<string>(), vector<string>(), stor_filename, _max_n_failure),
	overdue_reched_fac(_overdue_reched_fac), overdue_giveup_fac(_overdue_giveup_fac),
	port(_port), f_rmr(_f_rmr), n_no_ops(0), overdue_giveup_minutes(_overdue_giveup_minutes),
	terminate_idle_thread(false), currently_idle(true), idling(false), idle_thread_finished(false),
	idle_thread(nullptr), should_echo(_should_echo),nftx(0),timeout_milliseconds(_timeout_milliseconds),
    echo_interval_milliseconds(_echo_interval_milliseconds),persistent_workers(_persistent_workers)
	,min_ping_interval_secs(_min_ping_interval_secs)
{

	const char * t =
    "\n\n:~-._                                                 _.-~:\n"
    ": :.~^o._        ________---------________        _.o^~.:.:\n"
    " : ::.`?88booo~~~.::::::::...::::::::::::..~~oood88P'.::.:\n"
    " :  ::: `?88P .:::....         ........:::::. ?88P' :::. :\n"
    "  :  :::. `? .::.            . ...........:::. P' .:::. :\n"
    "   :  :::   ... ..  ...       .. .::::......::.   :::. :\n"
    "   `  :' .... ..  .:::::.     . ..:::::::....:::.  `: .'\n"
    "    :..    ____:::::::::.  . . ....:::::::::____  ... :\n"
    "   :... `:~    ^~-:::::..  .........:::::-~^    ~::.::::\n"
    "   `.::. `\\   (8)  \\b:::..::.:.:::::::d/  (8)   /'.::::'\n"
    "    ::::.  ~-._v    |b.::::::::::::::d|    v_.-~..:::::\n"
    "    `.:::::... ~~^?888b..:::::::::::d888P^~...::::::::'\n"
    "     `.::::::::::....~~~ .:::::::::~~~:::::::::::::::'\n"
    "      `..:::::::::::   .   ....::::    ::::::::::::,'\n"
    "        `. .:::::::    .      .::::.    ::::::::'.'\n"
    "          `._ .:::    .        :::::.    :::::_.'\n"
    "             `-. :    .        :::::      :,-'\n"
    "                :.   :___     .:::___   .::\n"
    "      ..--~~~~--:+::. ~~^?b..:::dP^~~.::++:--~~~~--..\n"
    "        ___....--`+:::.    `~8~'    .:::+'--....___\n"
    "      ~~   __..---`_=:: ___gd8bg___ :==_'---..__   ~~\n"
    "       -~~~  _.--~~`-.~~~~~~~~~~~~~~~,-' ~~--._ ~~~-\n\n";
             



	cout << t << endl;
	cout << "               starting PANTHER master..." << endl << endl;
	max_concurrent_runs = max(MAX_CONCURRENT_RUNS_LOWER_LIMIT, _max_n_failure);
	w_init();
	std::pair<int, string> status;
	struct addrinfo hints;
	struct addrinfo* servinfo;
	memset(&hints, 0, sizeof hints);
	//Use this for IPv4 and IPv6
	//hints.ai_family = AF_UNSPEC;
	//Use this just for IPv4;
	hints.ai_family = AF_INET;
	hints.ai_socktype = SOCK_STREAM;
	hints.ai_flags = AI_PASSIVE;

	status = w_getaddrinfo(NULL, port.c_str(), &hints, &servinfo);
	if (status.first != 0)
	{
		cout << "ERROR: getaddrinfo returned non-zero: " << status.second << endl;
		throw(PestError("ERROR: getaddrinfo returned non-zero: " + status.second));
	}

	w_print_servinfo(servinfo, cout);
	cout << endl;
	//make socket, bind and listen
	addrinfo* connect_addr = w_bind_first_avl(servinfo, listener);
	if (connect_addr == nullptr)
	{
		stringstream err_str;
		err_str << "Error: port \"" << port << "\n is busy.  Can not bind port" << endl;
		throw(PestError(err_str.str()));
	}
	else {

	}
	w_listen(listener, BACKLOG);
	f_rmr << endl;
	cout << "PANTHER master listening on socket: " << w_get_addrinfo_string(connect_addr) << endl;
	f_rmr << "PANTHER master listening on socket:" << w_get_addrinfo_string(connect_addr) << endl;
	//free servinfo
	freeaddrinfo(servinfo);
	fdmax = listener;
	FD_ZERO(&master);
	FD_SET(listener, &master);
	par_names_to_check_worker = par_names;
	obs_names_to_check_worker = obs_names;
	mgr_type = RUN_MGR_TYPE::PANTHER;
}

/**
 * @brief Get n concurrent.
 *
 * @param run_id Description.
 *
 * @return Description.
 */
int RunManagerPanther::get_n_concurrent(int run_id)
{
	auto range_pair = active_runid_to_iterset_map.equal_range(run_id);
	int n = 0;
	for (auto &i = range_pair.first; i != range_pair.second; ++i)
	{
		if (i->second->get_state() == AgentInfoRec::State::ACTIVE)
		{
			++n;
		}
	}
	return n;
}

/**
 * @brief Get active run iter.
 *
 * @param socket Description.
 *
 * @return Description.
 */
list<AgentInfoRec>::iterator RunManagerPanther::get_active_run_iter(int socket)
{
	auto iter = socket_to_iter_map.find(socket);

	if (iter != socket_to_iter_map.end())
	{
		return socket_to_iter_map.find(socket)->second;
	}
	else
	{
		return agent_info_set.end();
	}
}


/**
 * @brief Initialize.
 *
 * @param model_pars Description.
 * @param obs Description.
 * @param _filename Description.
 */
void RunManagerPanther::initialize(const Parameters &model_pars, const Observations &obs, const string &_filename)
{
	RunManagerAbstract::initialize(model_pars, obs, _filename);
	cur_group_id = NetPackage::get_new_group_id();
	reset_host_screen();
	
}

/**
 * @brief Initialize restart.
 *
 * @param _filename Description.
 */
void RunManagerPanther::initialize_restart(const std::string &_filename)
{
	// the base class also opens the failed runs file (and the all runs file)
	RunManagerAbstract::initialize_restart(_filename);
	free_memory();
	vector<int> waiting_run_id_vec = get_outstanding_run_ids();
	for (int &id : waiting_run_id_vec)
	{
		waiting_runs.push_back(id);
	}
}

/**
 * @brief Reinitialize.
 *
 * @param _filename Description.
 */
void RunManagerPanther::reinitialize(const std::string &_filename)
{
	free_memory();
	RunManagerAbstract::reinitialize(_filename);
	cur_group_id = NetPackage::get_new_group_id();
}

/**
 * @brief Free memory.
 */
void  RunManagerPanther::free_memory()
{
	waiting_runs.clear();
	model_runs_done = 0;
	failure_map.clear();
	active_runid_to_iterset_map.clear();
	// Cancellations are per BATCH, because run ids are. They restart from zero every time a
	// batch is set up, so a set that is only ever inserted into means a run cancelled in one
	// batch condemns whichever unrelated realization inherits its number later - silently, and
	// without ever being cancelled itself. That is how 'base' vanished from an ies iteration:
	// it took a run id that a violating realization had been given, and abandoned, an
	// iteration earlier.
	user_cancelled_runs.clear();
	partial_info_map.clear();
	reset_host_screen();
}

/**
 * @brief Start the host screen afresh for a new batch.
 *
 * Per batch, like the run ids its tallies are keyed by. A host quarantined in one batch gets a
 * fresh hearing in the next - failure rates move with the parameters, and a host taken out early
 * in a long run otherwise sat idle for every iteration after it. A host that really is broken is
 * screened out again within a few runs, and those runs are forgiven when it is.
 *
 * Agents that were idle when quarantined go straight back to WAITING. One still on a run keeps
 * its QUARANTINED state until the result comes in, and its READY then finds the host clear.
 */
void RunManagerPanther::reset_host_screen()
{
	run_fail_hosts.clear();
	host_attempt_count.clear();
	if (quarantined_hosts.empty())
		return;
	int n_back = 0;
	for (auto& a : agent_info_set)
	{
		if ((a.get_state() == AgentInfoRec::State::QUARANTINED) && (a.get_run_id() == AgentInfoRec::UNKNOWN_ID))
		{
			a.set_state(AgentInfoRec::State::WAITING);
			n_back++;
		}
	}
	stringstream ss;
	ss << quarantined_hosts.size() << " quarantined host(s) cleared for the new batch, " << n_back
	   << " agent(s) back in service";
	report(ss.str(), true);
	quarantined_hosts.clear();
}

/**
 * @brief Add run.
 *
 * @param model_pars Description.
 * @param info_txt Description.
 * @param info_value Description.
 *
 * @return Description.
 */
int RunManagerPanther::add_run(const Parameters &model_pars, const string &info_txt, double info_value)
{
	int run_id = file_stor.add_run(model_pars, info_txt, info_value);
	waiting_runs.push_back(run_id);
	return run_id;
}

/**
 * @brief Add run.
 *
 * @param model_pars Description.
 * @param info_txt Description.
 * @param info_value Description.
 *
 * @return Description.
 */
int RunManagerPanther::add_run(const std::vector<double> &model_pars, const string &info_txt, double info_value)
{
	int run_id = file_stor.add_run(model_pars, info_txt, info_value);
	waiting_runs.push_back(run_id);
	return run_id;
}

/**
 * @brief Add run.
 *
 * @param model_pars Description.
 * @param info_txt Description.
 * @param info_value Description.
 *
 * @return Description.
 */
int RunManagerPanther::add_run(const Eigen::VectorXd &model_pars, const string &info_txt, double info_value)
{
	int run_id = file_stor.add_run(model_pars, info_txt, info_value);
	waiting_runs.push_back(run_id);
	return run_id;
}

/**
 * @brief Update run.
 *
 * @param run_id Description.
 * @param pars Description.
 * @param obs Description.
 */
void RunManagerPanther::update_run(int run_id, const Parameters &pars, const Observations &obs)
{

	file_stor.update_run(run_id, pars, obs);
	// erase any waiting runs with this id
	for (auto it_run = waiting_runs.begin(); it_run != waiting_runs.end();)
	{
		if (*it_run == run_id)
		{
			it_run = waiting_runs.erase(it_run);
		}
		else
		{
			++it_run;
		}
	}
	// kill any active runs with this id
	kill_runs(run_id, false, "run not required");
}

/**
 * @brief Run.
 */
void RunManagerPanther::run()
{
	run_until(RUN_UNTIL_COND::NORMAL);
}

/**
 * @brief Run until.
 *
 * @param condition Description.
 * @param max_no_ops Description.
 * @param max_time_sec Description.
 *
 * @return Description.
 */
/**
 * @brief Start a batch: reset the per-batch counters and get the workers ready.
 *
 * Split out of run_until() so a caller can drive the batch itself - begin_batch(),
 * then run_slice() in slices with queries and cancels in between, then end_batch().
 * run_until() is now just the in-tree composition of those three.
 */
void RunManagerPanther::begin_batch()
{
	stringstream message;
	NetPackage net_pack;

	// Pause idle pinging thread. While it is parked, every message is handled on the thread
	// that called in - which is what makes the partial-results path single-threaded.
	pause_idle();
	batch_open = true;
	// a STOP_BATCH from the observer ends the batch it was given in.  left set, the next
	// batch's scheduling loop broke before listening, so through the api run_slice() never
	// read an agent result and the batch loop spun forever
	progress_stop_requested = false;
	stringstream ss;
	model_runs_done = 0;
	model_runs_failed = 0;
	// partial results describe runs that were in flight; a new batch has none
	partial_info_map.clear();
	model_runs_timed_out = 0;
	bytes_transferred = 0;
	files_transferred = 0;
	failure_map.clear();
	active_runid_to_iterset_map.clear();
	open_file_trans_streams.clear();
	open_file_socket_map.clear();
	int num_runs = waiting_runs.size();
	cout << "    running model " << num_runs << " times" << endl;
	f_rmr << "running model " << num_runs << " times" << endl;
	cout << "    starting at " << pest_utils::get_time_string() << endl;
	if (agent_info_set.size() == 0) // first entry is the listener, agent appears after this
	{
		cout << endl << "    waiting for agents to appear..." << endl << endl;
		//f_rmr << endl << "    waiting for agents to appear..." << endl << endl;
		report("waiting for agents to appear", false);
	}
	else
	{
		for (auto &si : agent_info_set)
			si.reset_runtime();
		ss.str("");
		ss << "    " << agent_info_set.size() << " agents ready";
		report(ss.str(), false);
		cout << ss.str() << endl << endl;
		
	}
	cout << endl;
	f_rmr << endl;
	if (should_echo)
	{
		cout << "PANTHER progress" << endl;
		cout << "   avg = average model run time in minutes" << endl;
		cout << "   runs(C = completed | F = failed | T = timed out)" << endl;
		cout << "   agents(R = running | W = waiting | U = unavailable)" << endl;
		cout << "--------------------------------------------------------------------------------" << endl;
	}
	else
	{
		cout << "'panther_echo' is 'false', running in silent mode - see rmr file for details" << endl;
	}

	batch_start_time = std::chrono::system_clock::now();
    last_echo_time = std::chrono::system_clock::now();
}

/**
 * @brief Run the scheduling loop until the given condition trips or the batch finishes.
 *
 * This is the body of the old run_until() loop, unchanged. Nothing here resets batch
 * state, so it is safe to call repeatedly - which is what makes run_slice() work.
 */
/* pest.stp values that tell a running master to do something. see the header for what they are.
 *
 * kept separate from the 1/2/4 stop handling on purpose - those mean "quit" and every tool acts
 * on them. these two mean "do something to the batch you are running right now", so they belong
 * to the master and nobody else should have to know they exist.
 */
void RunManagerPanther::process_quit_file_commands()
{
	vector<string> args;
	int q = 0;
	try
	{
		q = pest_utils::quit_file_found(args);
	}
	catch (...)
	{
		return;
	}
	if ((q != 5) && (q != 6))
		return;

	stringstream ss;
	try
	{
		if (q == 5)
		{
			// empty vector means every active run. request_partial_results() skips agents that
			// are too old to understand the message instead of sending to them - see the
			// comment there. asking one would kill the run we are asking about.
			int n = request_partial_results(vector<int>());
			ss.str("");
			ss << "'pest.stp' with '5' found: requested partial results from " << n
			   << " running agent(s)";
			if (n == 0)
				ss << " (nothing was running, or no connected agent supports partial results)";
			report(ss.str(), true);
		}
		else
		{
			// 6 N - you have to give a run id. a 6 with nothing after it is a mistake worth
			// saying out loud instead of guessing
			if (args.size() == 0)
			{
				report("'pest.stp' with '6' found but no run id followed it - expected "
					"'6 <run_id>' to kill and abandon a run; ignoring", true);
			}
			else
			{
				int run_id = -1;
				bool ok = true;
				try
				{
					pest_utils::convert_ip(args[0], run_id);
				}
				catch (...)
				{
					ok = false;
				}
				if ((!ok) || (run_id < 0))
				{
					ss.str("");
					ss << "'pest.stp' with '6' found but '" << args[0]
					   << "' is not a valid run id; ignoring";
					report(ss.str(), true);
				}
				else
				{
					int n = cancel_run(run_id);
					ss.str("");
					ss << "'pest.stp' with '6 " << run_id << "' found: ";
					if (n > 0)
						ss << "killed and abandoned run " << run_id;
					else
						ss << "run " << run_id << " was not executing, so nothing was killed - "
						   << "it is still marked abandoned and will not be requeued";
					report(ss.str(), true);
				}
			}
		}
	}
	catch (const exception& e)
	{
		report(string("error processing 'pest.stp' command (run continues): ") + e.what(), true);
	}
	catch (...)
	{
		report("unknown error processing 'pest.stp' command (run continues)", true);
	}

	// one-off, so delete the file whether or not the command actually did anything. the loop
	// below checks every pass, so leaving it there would re-fire the command several times a
	// second.
	if (!pest_utils::try_remove_quit_file())
		report("error removing 'pest.stp' after acting on it - the command may repeat", true);
}

RunManagerAbstract::RUN_UNTIL_COND RunManagerPanther::run_scheduling_loop(RUN_UNTIL_COND condition, int max_no_ops, double max_time_sec)
{
	RUN_UNTIL_COND terminate_reason = RUN_UNTIL_COND::NORMAL;
	stringstream ss;
	NetPackage net_pack;
	std::chrono::system_clock::time_point start_time = std::chrono::system_clock::now();
	while (!all_runs_complete() && terminate_reason == RUN_UNTIL_COND::NORMAL)
	{
        int q = pest_utils::quit_file_found();
        if ((q == 1) || (q == 2) || (q == 4))
        {
            cout << "'pest.stp' found" << endl;
            kill_all_active_runs();

        }
        // 5 and 6 are commands to this master, not requests to stop. handled here because this
        // is the loop that is running while runs are out, which is the only time they mean
        // anything
        else if ((q == 5) || (q == 6))
        {
            process_quit_file_commands();
        }
		echo();
		// one place for both entry points: run_slice() and the composed run() both come
		// through this loop, and it is the calling thread - see notify_progress()
		{
			PantherRunTimeStats st = get_run_time_stats();
			RunProgress p;
			p.n_total = st.n_completed + st.n_failed + st.n_timed_out + st.n_queued + st.n_running;
			p.n_completed = st.n_completed;
			p.n_failed = st.n_failed;
			p.n_timed_out = st.n_timed_out;
			p.n_running = st.n_running;
			p.elapsed_sec = get_duration_sec(start_time);
			notify_progress(p);
		}
		if (progress_stop_requested)
		{
			terminate_reason = RUN_UNTIL_COND::NO_OPS;
			break;
		}
		// ask the workers what they have, on the cadence the user set. Sent from HERE, so the
		// replies land in this same loop on this same thread.
		if (partial_poll_due())
			request_partial_results(vector<int>());
		init_agents();
		//schedule runs on available nodes
		schedule_runs();
		echo();
		// get and process incoming messages
		if (!listen())
		{
			++n_no_ops;
		}
		else
		{
			n_no_ops = 0;
		}
        echo();
		if (ping())
		{
			n_no_ops = 0;
		}
        echo();
		if ((condition == RUN_UNTIL_COND::NO_OPS || condition == RUN_UNTIL_COND::NO_OPS_OR_TIME) && n_no_ops >= max_no_ops)
		{
			terminate_reason = RUN_UNTIL_COND::NO_OPS;
		}

		if ((condition == RUN_UNTIL_COND::TIME || condition == RUN_UNTIL_COND::NO_OPS_OR_TIME) && get_duration_sec(start_time) >= max_time_sec)
		{
			terminate_reason = RUN_UNTIL_COND::TIME;
		}

	}
	return terminate_reason;
}

/**
 * @brief Finish a batch: drain outstanding file transfers, report, and release workers.
 */
void RunManagerPanther::end_batch(RUN_UNTIL_COND terminate_reason)
{
	// cleared FIRST: anything arriving from here on is a late reply about a run that is no
	// longer executing, and must not be acted on
	batch_open = false;
	stringstream ss;
	stringstream message;
	NetPackage net_pack;
	std::chrono::system_clock::time_point start_time = batch_start_time;
    w_sleep(get_current_sleep_timeout_milliseconds(timeout_milliseconds));
	n_no_ops = 0;
    while (true)
    {
        if (!listen())
        {
            ++n_no_ops;
        }
        else
        {
            n_no_ops = 0;
        }

        cout << get_time_string_short() << " remaining file transfers: " << open_file_trans_streams.size() << "\r" << flush;
        if (ping())
        {
            n_no_ops = 0;
        }
        if (agent_info_set.size() == 0)
        {
            ss.str("");
            ss << "lost comms with all agents, closing all remaining open file transfers";
            report(ss.str(),true);
            for (auto& m : open_file_socket_map) {
                string fname = m.second;
                pair<map<string, ofstream *>::iterator, bool> ret = open_file_trans_streams.insert(
                        pair<string, ofstream *>(fname, new ofstream));
                ofstream &out = *ret.first->second;
                int64_t file_size = out.tellp();
                out.flush();
                out.close();
                open_file_trans_streams.erase(ret.first);
                ss.str("");
                ss << "closed master_file:" << fname << " for file transfer, transferred bytes:" << file_size;
                report(ss.str(), false);
                files_transferred += 1;

            }
            open_file_socket_map.clear();

        }
        if (open_file_trans_streams.size() == 0)
        {
            if (!listen())
                break;
        }
        int q = pest_utils::quit_file_found();
        if ((q == 1) || (q == 2) || (q == 4))
        {
            cout << "'pest.stp' found" << endl;
            kill_all_active_runs();
            ss.str("");
            ss << "'pest.stp' found, closing all remaining open file transfers";
            report(ss.str(),true);
            for (auto& m : open_file_socket_map) {
                string fname = m.second;
                pair<map<string, ofstream *>::iterator, bool> ret = open_file_trans_streams.insert(
                        pair<string, ofstream *>(fname, new ofstream));
                ofstream &out = *ret.first->second;
                int64_t file_size = out.tellp();
                out.flush();
                out.close();
                open_file_trans_streams.erase(ret.first);
                ss.str("");
                ss << "closed master_file:" << fname << " for file transfer, transferred bytes:" << file_size;
                report(ss.str(), false);
                files_transferred += 1;

            }

        }


    }

    if (terminate_reason == RUN_UNTIL_COND::NORMAL)
	{
		echo();
		total_runs += model_runs_done;
		//kill any remaining active runs
		kill_all_active_runs();
		echo();
		cout << endl << endl;
		message.str("");
		message << "   " << model_runs_done << " runs complete :  " << get_num_failed_runs() << " runs failed" << endl;
		double duration = pest_utils::get_duration_sec(start_time) / 60.0;
		message << "   " << setprecision(3) << get_global_runtime_minute() << " avg run time (min) : ";
		message << setprecision(3) << duration << " run mgr time (min)" << endl;
		message << "   " << agent_info_set.size() << " agents connected" << endl;
		if (bytes_transferred > 0)
        {

            message << "   " << files_transferred << " files transferred" << endl;
            message << "   " << bytes_transferred << " bytes transferred" << endl;

        }
		
		cout << message.str() << endl << endl;
		f_rmr << endl << "---------------------" << endl << message.str() << endl;

		//Removed because it was preventing the restart from functioning properly
		//if (model_runs_done == 0)
		//	throw PestError("no runs completed successfully");

		set<int> fids = get_failed_run_ids();
		if (fids.size() > 0)
		{
			f_rmr << "  failed run_ids and (attempts):";
			for (auto fid : fids)
				f_rmr << " " << fid << "(" << failure_map.count(fid) << ")";
		}
		f_rmr << endl << endl;

		// what the host screening did this batch - always says something, so its absence never
		// has to be read as either "nothing misbehaved" or "the check never ran"
		report_quarantine_summary();
			

		if (init_sim.size() == 0)
		{
			vector<double> pars;
			int status = file_stor.get_run(0, pars, init_sim);
		}
	}





    // Resume idle pinging thread

    if (!persistent_workers) {
        stringstream ss;

        std::list<list<AgentInfoRec>::iterator> free_agent_list = get_free_agent_list();
        list<AgentInfoRec>::iterator it_agent, iter_e;
        for (int i=0;i<free_agent_list.size();i++) {
            for (it_agent = agent_info_set.begin(), iter_e = agent_info_set.end();
                 it_agent != iter_e; ++it_agent) {
                AgentInfoRec::State state = it_agent->get_state();
                if (state == AgentInfoRec::State::WAITING) {
                    ss.str("");
                    ss << "using non-persistent agents, closed connection to agent: " << it_agent->get_socket_name()
                       << ", number of agents: " << socket_to_iter_map.size();
                    close_agent(it_agent);


                    report(ss.str(), false);
                    break;
                }
            }
        }
    }
    resume_idle();

}

/**
 * @brief One batch, composed from begin_batch()/run_scheduling_loop()/end_batch().
 */
RunManagerAbstract::RUN_UNTIL_COND RunManagerPanther::run_until(RUN_UNTIL_COND condition, int max_no_ops, double max_time_sec)
{
	begin_batch();
	RUN_UNTIL_COND terminate_reason = run_scheduling_loop(condition, max_no_ops, max_time_sec);
	end_batch(terminate_reason);
	return terminate_reason;
}

/**
 * @brief Ping.
 *
 * @param terminate Description.
 *
 * @return Description.
 */
bool RunManagerPanther::ping(pest_utils::thread_flag* terminate/* = nullptr*/)
{
	vector<int> keys;
	for (auto& i : socket_to_iter_map)
		keys.push_back(i.first);
	bool ping_sent = false;
	//for (auto i : socket_to_iter_map)
	for (auto k : keys)
	{
		if (terminate && terminate->get())
		{
			break;
		}
		if (socket_to_iter_map.find(k) != socket_to_iter_map.end()) {
			if (ping(k))
			{
				ping_sent = true;
			}
		}
	}
	return ping_sent;
}

/**
 * @brief Run idle async.
 */
void RunManagerPanther::run_idle_async()
{
	try
	{
		// Initialise idle thread state flags
		idle_thread_finished.set(false);
		idling.set(false);

		// Continue to accept new connections and ping agents while the manager is alive and not processing any runs
		while (!terminate_idle_thread.get())
		{
			// Don't do anything unless the run manager is currently idle (in between calls to run())
			if(!currently_idle.get())
			{
				idling.set(false);

				// Sleep 1s to avoid spinlock
				w_sleep(get_current_sleep_timeout_milliseconds(timeout_milliseconds));
				continue;
			}

			// Confirm that the thread has started idling
			idling.set(true);

			// Initialise any new agents
			init_agents(&terminate_idle_thread);

			if(terminate_idle_thread.get())
			{
				break;
			}

			// Receive any waiting data from agents
			listen(&terminate_idle_thread, true);

			if(terminate_idle_thread.get())
			{
				break;
			}

			// Ping agents periodically to ensure connections are not dropped
			ping(&terminate_idle_thread);
		}
	}
	catch(...)
	{
		try
		{
			idle_thread_finished.set(true);
			idling.set(false);
		}
		catch(...)
		{
			// Don't hide original exception if something goes wrong with flag lock and set
		}

		throw;
	}

	idle_thread_finished.set(true);
	idling.set(false);
}

/**
 * @brief Start run idle async.
 */
void RunManagerPanther::start_run_idle_async()
{
	if(idle_thread)
	{
		return;
	}

	// Initialise idle thread flags
	idling.set(false);
	idle_thread_finished.set(false);
	terminate_idle_thread.set(false);
	currently_idle.set(true);

	// Start thread
	idle_thread = new thread(&RunManagerPanther::run_idle_async, this);
	//idle_thread_raii = new pest_utils::thread_RAII(*idle_thread);

	report("Started idle ping thread.", false);
}

/**
 * @brief End run idle async.
 */
void RunManagerPanther::end_run_idle_async()
{
	if(!idle_thread)
	{
		return;
	}

	// Signal thread to terminate
	terminate_idle_thread.set(true);

	// Wait for termination
	bool timed_out = false;
	std::chrono::system_clock::time_point start_time = std::chrono::system_clock::now();
	while (!idle_thread_finished.get())
	{
		// Give up if we've spent too much time waiting already
		auto wait_time = std::chrono::system_clock::now() - start_time;
		if (wait_time > std::chrono::seconds(IDLE_THREAD_SIGNAL_TIMEOUT_SECS))
		{
			timed_out = true;
			break;
		}
		
		// Sleep to avoid spinlock
		w_sleep(get_current_sleep_timeout_milliseconds(timeout_milliseconds));
	}

	report("Stopped idle ping thread, as Panther manager is shutting down.", false);
	if(timed_out)
	{
		report("Warning: timed out waiting for acknowledgement of signal from idle thread.", false);
	}

    idle_thread->join();
	// Clean up
	//delete idle_thread_raii;
	//delete idle_thread;
	//idle_thread_raii = nullptr;
	idle_thread = nullptr;
}

/**
 * @brief Pause idle.
 */
void RunManagerPanther::pause_idle(bool report_it)
{
	if(!idle_thread)
	{
		return;
	}

	// Signal thread to stop idle pings
	currently_idle.set(false);

	// Wait for the signal to be acknowledged
	bool timed_out = false;
	auto start_time = std::chrono::system_clock::now();
	while (idling.get() && !idle_thread_finished.get())
	{
		// Give up if we've spent too much time waiting already
		auto waited = std::chrono::system_clock::now() - start_time;
		if (waited > std::chrono::seconds(IDLE_THREAD_SIGNAL_TIMEOUT_SECS))
		{
			timed_out = true;
			break;
		}
		
		// Sleep to avoid spinlock
		w_sleep(get_current_sleep_timeout_milliseconds(timeout_milliseconds));
	}

	if (report_it)
		report("Panther idle ping thread paused prior to scheduling runs.", false);
	if(timed_out)
	{
		report("Warning: timed out waiting for acknowledgement of signal from idle thread.", false);
	}
    //delete idle_thread;
}

/**
 * @brief Resume idle.
 */
void RunManagerPanther::resume_idle(bool report_it)
{
	// Start up the thread if it has not already been started
	start_run_idle_async();

	// Signal thread to continue idle pings
	currently_idle.set(true);

	// Don't bother waiting for acknowledgement here, as none of the management code relies on it; we can happily go off and do other processing while the thread gets around to resuming idle pings
	if (report_it)
		report("Panther idle ping thread resumed.", false);
}

/**
 * @brief Get current sleep timeout milliseconds.
 *
 * @param org_timeout_milliseconds Description.
 *
 * @return Description.
 */
int RunManagerPanther::get_current_sleep_timeout_milliseconds(const int org_timeout_milliseconds)
{
    double avg = get_global_runtime_minute() / 1000.0;
    if (org_timeout_milliseconds > 0)
    {
        return org_timeout_milliseconds;
    }
    double timeout;
    if (avg == 0.0) {
        timeout = 500;
    }
    else {
        timeout = avg / 0.1;
        timeout = max<double>(timeout, 10);
        timeout = min<double>(timeout, 500);
    }

    //cout << timeout;
    return static_cast<int>(std::round(timeout));
}

/**
 * @brief Ping.
 *
 * @param i_sock Description.
 *
 * @return Description.
 */
bool RunManagerPanther::ping(int i_sock)
{
	bool ping_sent = false;
	list<AgentInfoRec>::iterator agent_info_iter = socket_to_iter_map.at(i_sock);
	AgentInfoRec::State state = agent_info_iter->get_state();
	if (!pingable_state(state))
	{
		return ping_sent;
	}

	string sock_hostname = agent_info_iter->get_hostname();
	//check if it is time to ping again...
	double duration = (double)agent_info_iter->seconds_since_last_ping_time();
	double ping_time = min(double(MAX_PING_INTERVAL_SECS), max(double(min_ping_interval_secs), agent_info_iter->get_runtime_sec()));
	if (duration >= ping_time)
	{
		// listen() clears the ping flag when anything comes in from the agent, so if it is
		// still set the agent has said nothing since the last ping: a missed ping
		if (agent_info_iter->get_ping())
		{
			int fails = agent_info_iter->add_failed_ping();
			report("failed to receive ping response from agent: " + sock_hostname + "$" + agent_info_iter->get_work_dir(), false);
			if (fails >= max_missed_pings)
			{
				ping_sent = true;
				report("max missed pings in a row from agent:" + sock_hostname + "$" + agent_info_iter->get_work_dir() + "  -> terminating", true);
				close_agent(i_sock);
				return ping_sent;
			}
		}
		ping_sent = true;
		const char* data = "\0";

		NetPackage net_pack(NetPackage::PackType::PING, 0, 0, "");
		pair<int,string> err = net_pack.send(i_sock, data, 0, session_for(i_sock));
		
		if (err.first <= 0)
		{
			int fails = agent_info_iter->add_failed_ping();
			report("failed to send ping request to agent:" + sock_hostname + "$" + agent_info_iter->get_work_dir() + ": " + err.second, false);
			if (fails >= max_missed_pings)
			{
				report("max failed ping sends in a row to agent:" + sock_hostname + "$" + agent_info_iter->get_work_dir() + "  -> terminating", true);
				close_agent(i_sock);
				return ping_sent;
			}
		}
		else agent_info_iter->set_ping(true);
		if (min_ping_interval_secs < 60) {
			report("ping sent to agent:" + sock_hostname + "$" + agent_info_iter->get_work_dir(), false);
		}

#ifdef _DEBUG
		report("ping sent to agent:" + sock_hostname + "$" + agent_info_iter->get_work_dir(), false);
#endif
	}
	return ping_sent;
}


/**
 * @brief Listen.
 *
 * @param terminate Description.
 *
 * @return Description.
 */
bool RunManagerPanther::listen(pest_utils::thread_flag* terminate/* = nullptr*/, bool on_idle_thread/* = false*/)
{
	bool got_message = false;
	struct sockaddr_storage remote_addr;
	fd_set read_fds; // temp file descriptor list for select()
	socklen_t addr_len;
	timeval tv;
	tv.tv_sec = 0;
	tv.tv_usec = 250;
	read_fds = master; // copy it
	if (w_select(fdmax+1, &read_fds, NULL, NULL, &tv) == -1)
	{
		// there are no agents available.  W need to keep listening until at least one appears
		got_message = true;
		return got_message;
	}
	// run through the existing connections looking for data to read
	for (int i = 0; i <= fdmax; i++)
	{
		// Stop early if we're requested to terminate
	 	if(terminate && terminate->get())
	 	{
	 		break;
	 	}

		if (FD_ISSET(i, &read_fds)) { // we got one!!
			got_message = true;
			if (i == listener)  // handle new connections
			{
				int newfd;
				addr_len = sizeof remote_addr;
				newfd = w_accept(listener,(struct sockaddr *)&remote_addr, &addr_len);
				if (newfd == -1) {}
				else
				{
					// panther_recv_timeout_secs: a host that dies part way through a message
					// cannot stop the master
					w_set_recv_timeout(newfd, recv_timeout_secs);
					if (hmac_on)
					{
						// with panther_secret set, an agent only gets a record once it has proved it
						// holds the secret. the opening message goes out now and the reply is read
						// below as it arrives - waiting for it here would stop the whole master
						start_handshake(newfd);
					}
					else
					{
						add_agent(newfd);
					}
				}
			}
			else if (pending_handshakes.find(i) != pending_handshakes.end())
			{
				continue_handshake(i);
			}
			else  // handle data from a client
			{
				//set the ping flag since the slave sent something back
				list<AgentInfoRec>::iterator iter = socket_to_iter_map.at(i);
				iter->set_ping(false);
				// a bad message from one agent costs that agent, not the run. the checks in
				// NetPackage and Serialization throw rather than read past the end, and this
				// is where that lands: drop the agent (its run goes back in the queue) and
				// carry on with the rest
				try
				{
					process_message(i, on_idle_thread);
				}
				catch (const exception& e)
				{
					handle_message_error(i, e.what());
				}
				catch (...)
				{
					handle_message_error(i, "unknown error");
				}
			} // END handle data from client
		} // END got new incoming connection
	} // END looping through file descriptors
	expire_handshakes();
	return got_message;
}

void RunManagerPanther::start_handshake(int sock)
{
	string peer = w_getnameinfo_string(sock);
	if (pending_handshakes.size() >= max_pending_handshakes)
	{
		stringstream ss;
		ss << "agent rejected from " << peer << ": already " << pending_handshakes.size()
			<< " connections part way through the hmac handshake";
		report(ss.str(), true);
		w_close(sock);
		return;
	}
	PendingHandshake ph;
	ph.start = chrono::steady_clock::now();
	ph.peer = peer;
	vector<uint8_t> hello = panther_auth::master_hello(ph.hs);
	int64_t len = int64_t(hello.size());
	int n = w_sendall(sock, reinterpret_cast<int8_t*>(hello.data()), &len);
	if ((n <= 0) || (len != int64_t(hello.size())))
	{
		report("agent rejected from " + peer + ": could not send the hmac handshake to the agent", true);
		w_close(sock);
		return;
	}
	pending_handshakes[sock] = ph;
	FD_SET(sock, &master);
	if (sock > fdmax)
		fdmax = sock;
}

void RunManagerPanther::continue_handshake(int sock)
{
	PendingHandshake& ph = pending_handshakes.at(sock);
	// select says there is something to read, so this does not wait. never more than the
	// reply still needs, so nothing after it is taken by mistake
	uint8_t buf[128];
	size_t want = min(sizeof(buf), panther_auth::master_reply_needed(ph.hs));
	int k = w_recv(sock, reinterpret_cast<int8_t*>(buf), int64_t(want), 0);
	if (k <= 0)
	{
		reject_handshake(sock, panther_auth::master_incomplete_reply_msg(ph.hs, k == 0 ? "closed" : "error"));
		return;
	}
	panther_auth::Session sess;
	vector<uint8_t> out;
	string why;
	int res = panther_auth::master_take_reply(ph.hs, buf, size_t(k), hmac_base_key, sess, out, why);
	if (res == 0)
		return;
	bool sent = true;
	if (!out.empty())
	{
		int64_t len = int64_t(out.size());
		int n = w_sendall(sock, reinterpret_cast<int8_t*>(out.data()), &len);
		sent = (n > 0) && (len == int64_t(out.size()));
	}
	if (res < 0)
	{
		reject_handshake(sock, why);
		return;
	}
	if (!sent)
	{
		reject_handshake(sock, "could not send the hmac handshake confirmation to the agent");
		return;
	}
	string peer = ph.peer;
	pending_handshakes.erase(sock);
	list<AgentInfoRec>::iterator it = add_agent(sock);
	it->get_session() = sess;
	report("hmac handshake ok with agent: " + peer, false);
}

void RunManagerPanther::expire_handshakes()
{
	if (pending_handshakes.empty())
		return;
	auto now = chrono::steady_clock::now();
	vector<int> expired;
	for (auto& p : pending_handshakes)
	{
		long long ms = chrono::duration_cast<chrono::milliseconds>(now - p.second.start).count();
		if (ms > handshake_timeout_ms)
			expired.push_back(p.first);
	}
	for (int sock : expired)
		reject_handshake(sock, panther_auth::master_incomplete_reply_msg(pending_handshakes.at(sock).hs, "timeout"));
}

void RunManagerPanther::reject_handshake(int sock, const string& why)
{
	auto it = pending_handshakes.find(sock);
	string peer = (it != pending_handshakes.end()) ? it->second.peer : w_getnameinfo_string(sock);
	report("agent rejected from " + peer + ": " + why, true);
	if (it != pending_handshakes.end())
		pending_handshakes.erase(it);
	FD_CLR(sock, &master);
	w_close(sock);
}

/**
 * @brief Close agents.
 */
void RunManagerPanther::close_agents()
{
	/*for (int i = 0; i <= fdmax; i++)
	{
		list<SlaveInfoRec>::iterator slave_info_iter = socket_to_iter_map.at(i);
		if (slave_info_iter != slave_info_set.end())
			close_slave(slave_info_iter);
	}*/
	// connections still part way through the handshake are not agents yet - just close them
	vector<int> pending;
	for (auto& p : pending_handshakes)
		pending.push_back(p.first);
	for (int sock : pending)
	{
		FD_CLR(sock, &master);
		w_close(sock);
	}
	pending_handshakes.clear();
	int tries = 0;
	int max_tries = 1e6;
	while (socket_to_iter_map.size() > 0)
	{
		listen();
		vector<int> sock_nums;
		for (auto &si : socket_to_iter_map)
			sock_nums.push_back(si.first);
		for (auto si : sock_nums)
			close_agent(si);

		w_sleep(get_current_sleep_timeout_milliseconds(timeout_milliseconds));
		tries++;
		if (tries >= max_tries) {
			cout << "error closing agents, max attempts exceeded...continuing" << endl;
			break;
		}
	}
}

/**
 * @brief Close agent.
 *
 * @param i_sock Description.
 */
void RunManagerPanther::close_agent(int i_sock)
{
	list<AgentInfoRec>::iterator agent_info_iter = socket_to_iter_map.at(i_sock);
	close_agent(agent_info_iter);
}

/**
 * @brief Close agent.
 *
 * @param agent_info_iter Description.
 */
void RunManagerPanther::close_agent(list<AgentInfoRec>::iterator agent_info_iter)
{
	int i_sock = agent_info_iter->get_socket_fd();
	int run_id = agent_info_iter->get_run_id();
	AgentInfoRec::State state = agent_info_iter->get_state();

	string socket_name = agent_info_iter->get_socket_name();
	w_close(i_sock); // bye!
	FD_CLR(i_sock, &master); // remove from master set
	// remove run from active_runid_to_iterset_map
	unschedule_run(agent_info_iter);

	// check if this run needs to be returned to the waiting queue
	int n_concurr = get_n_concurrent(run_id);
	if (run_id != AgentInfoRec::UNKNOWN_ID &&  agent_info_iter->get_state() == AgentInfoRec::State::ACTIVE && n_concurr == 0)
	{
		waiting_runs.push_front(run_id);
	}

	agent_info_set.erase(agent_info_iter);
	socket_to_iter_map.erase(i_sock);
	if (auto sock_it = open_file_socket_map.find(i_sock); sock_it != open_file_socket_map.end())
    {
	    string fname = sock_it->second;

		pair<map<string ,ofstream*>::iterator, bool> ret = open_file_trans_streams.insert(pair<string,ofstream*>(fname,new ofstream));
		auto it = open_file_trans_streams.find(fname);
		/*ofstream& out = *ret.first->second;
        int64_t file_size = out.tellp();
        out.flush();
        out.close();*/
		//open_file_trans_streams.erase(ret.first);
		int64_t file_size = it->second->tellp();
		it->second->flush();
		it->second->close();
		delete it->second;
		open_file_trans_streams.erase(it);
        stringstream ss;
        ss.str("");
        ss << "lost comms with agent, closed file:" << fname << " bytes:" << file_size << "  transferred";

        report(ss.str(),false);
        files_transferred += 1;
        open_file_socket_map.erase(i_sock);
    }


	stringstream ss;
	ss << "closed connection to agent: " << socket_name << ", number of agents: " << socket_to_iter_map.size();
	report(ss.str(), false);
}


/**
 * @brief Schedule runs.
 */
/**
 * @brief Quarantine any host that is an outlier source of run failures.
 *
 * The test is a failure RATE against the rest of the hosts still in service, not a share of the
 * failures by agent count. Agents are not equal - a host with fast cpus does more runs per agent,
 * so it also meets more of the model's own failures, and judging it by agent count condemned the
 * fastest host for being fast (and then the next one, on the runs it was handed back):
 *
 *     rate(h)     = fails(h) / attempts(h)
 *     rest        = the same over every other host in service
 *     expected(h) = attempts(h) * rest
 *     offending   = fails(h) > expected(h) + delta  AND  z > 3.5
 *
 * z is the two-proportion z score of rate(h) against rest. The delta keeps a handful of
 * failures from tripping it, and z keeps it from tripping on scatter: the check runs on every
 * scheduling pass, so a cushion of a few failures alone is crossed by chance once the counts are
 * in the tens. 0 disables the check outright.
 *
 * Only failures that can be pinned on one host count. A run that failed on two different hosts
 * is the model failing at those parameter values, not either host - which is exactly what a
 * quarantined host's forgiven runs do when they are re-run somewhere else.
 *
 * At most one host per call, the worst, so the next comparison is made without it. Hosts already
 * quarantined are out of it entirely, whatever state their agents are passing through.
 */
vector<RunManagerPanther::QuarantineVerdict> RunManagerPanther::decide_quarantine(
	const vector<QuarantineAgentView>& agents, const map<string, int>& host_attempts,
	const map<int, map<string, int>>& run_fail_hosts, const set<string>& quarantined,
	int max_failed_run_delta)
{
	vector<QuarantineVerdict> verdicts;
	if (max_failed_run_delta <= 0)
		return verdicts;
	double z_crit = 3.5;

	// hosts in service. an agent on a quarantined host is out whatever its own state says - one
	// finishing the run it was on passes through COMPLETE, and counting it put the host back on
	// trial as a one-agent host
	map<string, int> agents_per_host;
	for (auto& a : agents)
	{
		if ((a.state == AgentInfoRec::State::QUARANTINED) || (quarantined.find(a.host) != quarantined.end()))
			continue;
		agents_per_host[a.host]++;
	}
	if (agents_per_host.size() < 2)
		return verdicts;

	map<string, int> host_fails;
	for (auto& rf : run_fail_hosts)
	{
		if (rf.second.size() != 1)
			continue;
		host_fails[rf.second.begin()->first] += rf.second.begin()->second;
	}

	auto get = [](const map<string, int>& m, const string& k)
	{
		auto it = m.find(k);
		return (it == m.end()) ? 0 : it->second;
	};
	double tot_attempts = 0.0, tot_fails = 0.0;
	for (auto& ah : agents_per_host)
	{
		tot_attempts += get(host_attempts, ah.first);
		tot_fails += get(host_fails, ah.first);
	}

	QuarantineVerdict worst;
	bool found = false;
	for (auto& ah : agents_per_host)
	{
		double n_h = get(host_attempts, ah.first);
		double f_h = min((double)get(host_fails, ah.first), n_h);
		if ((n_h <= 0.0) || (f_h <= 0.0))
			continue;
		double n_r = tot_attempts - n_h;
		double f_r = tot_fails - get(host_fails, ah.first);
		// nothing finished anywhere else yet - nothing to compare against
		if (n_r <= 0.0)
			continue;
		double rate_r = f_r / n_r;
		double expected = n_h * rate_r;
		if (f_h <= expected + (double)max_failed_run_delta)
			continue;
		double p = (f_h + f_r) / (n_h + n_r);
		double se = sqrt(p * (1.0 - p) * ((1.0 / n_h) + (1.0 / n_r)));
		if (se <= 0.0)
			continue;
		double z = ((f_h / n_h) - rate_r) / se;
		if (z < z_crit)
			continue;
		if ((!found) || (z > worst.z))
		{
			worst.host = ah.first;
			worst.fails = (int)f_h;
			worst.attempts = (int)n_h;
			worst.expected = expected;
			worst.z = z;
			found = true;
		}
	}
	if (found)
		verdicts.push_back(worst);
	return verdicts;
}

bool RunManagerPanther::pingable_state(AgentInfoRec::State state)
{
	// quarantined agents too: they are kept connected so the next batch can put them back to
	// work, and left unpinged every one of them gave up on its no-ping timeout and exited
	return (state == AgentInfoRec::State::WAITING) || (state == AgentInfoRec::State::ACTIVE)
		|| (state == AgentInfoRec::State::KILLED) || (state == AgentInfoRec::State::KILLED_FAILED)
		|| (state == AgentInfoRec::State::QUARANTINED);
}

void RunManagerPanther::quarantine_offending_hosts()
{
	if (max_failed_run_delta <= 0)
		return;

	vector<QuarantineAgentView> views;
	for (auto it = agent_info_set.begin(); it != agent_info_set.end(); ++it)
		views.push_back({ it->get_hostname(), it->get_state() });
	set<string> quarantined;
	for (auto& qh : quarantined_hosts)
		quarantined.insert(qh.first);
	vector<QuarantineVerdict> verdicts = decide_quarantine(views, host_attempt_count, run_fail_hosts,
		quarantined, max_failed_run_delta);

	for (auto& v : verdicts)
	{
		const string& host = v.host;
		stringstream ss;
		ss << "host:" << host << " quarantined - " << v.fails << " of " << v.attempts
		   << " runs failed against an expected " << setprecision(3) << v.expected
		   << " at the other hosts' rate (z " << setprecision(3) << v.z
		   << "), exceeding panther_agent_max_failed_run_delta of " << max_failed_run_delta;
		report(ss.str(), true);

		// take every agent on it out of service, and gather what failed there
		set<int> to_requeue;
		int n_quar = 0;
		for (auto it = agent_info_set.begin(); it != agent_info_set.end(); ++it)
		{
			if ((it->get_hostname() != host) ||
			    (it->get_state() == AgentInfoRec::State::QUARANTINED))
				continue;
			// an active run on a quarantined agent goes back in the queue too - it is running
			// on a host we have just decided not to trust
			int rid = it->get_run_id();
			if ((rid != AgentInfoRec::UNKNOWN_ID) &&
			    (it->get_state() == AgentInfoRec::State::ACTIVE))
			{
				unschedule_run(it);
				to_requeue.insert(rid);
			}
			for (auto frid : it->get_failed_run_ids())
			{
				// a run that also failed on another host is the model's failure, not this
				// host's - it keeps its strikes, or max_run_fail stops meaning anything
				auto rf = run_fail_hosts.find(frid);
				if ((rf != run_fail_hosts.end()) && (rf->second.size() > 1))
					continue;
				to_requeue.insert(frid);
			}
			// an agent that was mid-run keeps its run id until the result comes back; an idle
			// one is marked idle, which is what lets the next batch put it back to work
			if (it->get_state() == AgentInfoRec::State::ACTIVE)
				it->set_state(AgentInfoRec::State::QUARANTINED, it->get_run_id(), it->get_group_id());
			else
				it->set_state(AgentInfoRec::State::QUARANTINED, AgentInfoRec::UNKNOWN_ID, AgentInfoRec::UNKNOWN_ID);
			n_quar++;
		}

		// forgive the failures. these runs are only marked failed because of where they ran, so
		// letting them keep those strikes would have max_n_failure condemn them for the host's
		// sins - and the whole point of quarantining is that we no longer believe the host
		int n_requeued = 0;
		for (auto rid : to_requeue)
		{
			if (run_finished(rid))
				continue;
			if (user_cancelled_runs.find(rid) != user_cancelled_runs.end())
				continue;
			failure_map.erase(rid);
			if (find(waiting_runs.begin(), waiting_runs.end(), rid) == waiting_runs.end())
			{
				waiting_runs.push_front(rid);
				n_requeued++;
			}
		}

		stringstream qs;
		qs << "  " << n_quar << " agent(s) on " << host << " moved to QUARANTINED, "
		   << n_requeued << " run(s) requeued with their failures forgiven";
		report(qs.str(), true);

		stringstream why;
		why << v.fails << " failures vs expected " << setprecision(3) << v.expected
		    << ", " << n_quar << " agents, " << n_requeued << " runs requeued";
		quarantined_hosts[host] = why.str();
	}
}

/**
 * @brief End-of-batch summary of quarantined hosts.
 *
 * Always says something, including when nothing was quarantined - silence would leave a user
 * unable to tell "no host misbehaved" from "the check never ran".
 */
void RunManagerPanther::report_quarantine_summary()
{
	stringstream ss;
	if (max_failed_run_delta <= 0)
	{
		report("host failure screening disabled (panther_agent_max_failed_run_delta = 0)", false);
		return;
	}
	if (quarantined_hosts.empty())
	{
		report("no hosts quarantined for excess run failures", false);
		return;
	}
	ss << quarantined_hosts.size() << " host(s) quarantined for excess run failures:";
	report(ss.str(), true);
	for (auto& qh : quarantined_hosts)
	{
		ss.str("");
		ss << "   " << qh.first << ": " << qh.second;
		report(ss.str(), true);
	}
}

void RunManagerPanther::schedule_runs()
{
	NetPackage net_pack;

	// before handing out work, decide whether any host has earned being taken out of service.
	// done HERE rather than in update_run_failed(): that runs while process_message() holds an
	// agent iterator, and this walks and mutates the same container
	quarantine_offending_hosts();

	std::list<list<AgentInfoRec>::iterator> free_agent_list = get_free_agent_list();
	int n_responsive_agents = get_n_responsive_agents();
	//first try to schedule waiting runs
	for (auto it_run = waiting_runs.begin(); !free_agent_list.empty() && it_run != waiting_runs.end();)
	{
		// a run the caller gave up on must not be restarted here
		if (user_cancelled_runs.find(*it_run) != user_cancelled_runs.end())
		{
			it_run = waiting_runs.erase(it_run);
			continue;
		}
		int success = schedule_run(*it_run, free_agent_list, n_responsive_agents);
		if (success >= 0)
		{
			it_run = waiting_runs.erase(it_run);
		}
		else
		{
			++it_run;
		}
	}

	//check for overdue runs when nothing arrived this pass, and in any case about once a
	//second: in a busy batch quiet passes are rare and the hard bound would be late
	auto now = std::chrono::steady_clock::now();
	bool clock_due = (now - last_overdue_check) >= std::chrono::seconds(1);
	if ((n_no_ops > 0) || clock_due)
	{
		last_overdue_check = now;
		try
		{
			double duration, avg_runtime;
			double global_avg_runtime = get_global_runtime_minute();
			bool should_schedule = false;
			int q = pest_utils::quit_file_found();
			bool quit_requested = ((q == 1) || (q == 2) || (q == 4));

			list<AgentInfoRec>::iterator it_agent, iter_e;
			for (it_agent = agent_info_set.begin(), iter_e = agent_info_set.end();
				it_agent != iter_e; ++it_agent)
			{
				AgentInfoRec::State state = it_agent->get_state();
				if (state == AgentInfoRec::State::ACTIVE)
				{
					should_schedule = false;
					int run_id = it_agent->get_run_id();
					int act_sock_id = it_agent->get_socket_fd();
					int n_concur = get_n_concurrent(run_id);

					duration = it_agent->get_duration_minute();
					avg_runtime = it_agent->get_runtime_minute();
					if (avg_runtime <= 0) avg_runtime = global_avg_runtime;
					if (avg_runtime <= 0) avg_runtime = 1.0E+300;
					OverdueDecision decision = decide_overdue(duration, avg_runtime, (int)failure_map.count(run_id), n_concur,
						!free_agent_list.empty(), overdue_giveup_minutes, overdue_giveup_fac, overdue_reched_fac,
						max_n_failure, max_concurrent_runs, MIN_AVGRUNMINS_FOR_KILL, quit_requested);
					stringstream ss;
					ss << "overdue. duration:" << duration << ", avg:" << avg_runtime << " (" << decision.why << ")";
					if (decision.action == OverdueAction::KILL_ALL)
					{
						//the last attempt max_run_fail allows: every copy of this run dies and the run fails
						record_timed_out(run_id);
						kill_runs(run_id, true, ss.str());
						should_schedule = false;
						model_runs_timed_out += max(1, n_concur);
					}
					else if (decision.action == OverdueAction::KILL_COPY)
					{
						//this copy dies, counted as a failure; the run goes back on the queue unless
						//another copy of it is still running
						record_timed_out(run_id);
						kill_run(it_agent, ss.str());
						update_run_failed(run_id, it_agent->get_socket_fd());
						should_schedule = true;
						model_runs_timed_out += 1;
					}
					else if (decision.action == OverdueAction::RESCHEDULE)
					{
						should_schedule = true;
					}

					if ((!free_agent_list.empty()) && should_schedule)
					{
						string host_name = it_agent->get_hostname();
						stringstream ss;
						ss << "rescheduling overdue run " << run_id << " (" << duration << "|" <<
							avg_runtime << " minutes) on: " << host_name << "$" <<
							it_agent->get_work_dir();
						report(ss.str(), false);
						int success = schedule_run(run_id, free_agent_list, n_responsive_agents);
						n_concur = get_n_concurrent(run_id);
						if (success >= 0)
						{
							stringstream ss;
							ss << " run_id:" << run_id << " concurrent:" << n_concur;
							report(ss.str(), false);
						}
						else
						{
							stringstream ss;
							ss << "failed to schedule concurrent run for run id:" << run_id;
							report(ss.str(), false);
						}
					}
					n_concur = get_n_concurrent(run_id);
					if (n_concur == 0 && should_schedule)
					{
						waiting_runs.push_front(run_id);
					}
				}
			}
		}
		catch (exception &e)
		{
			cout << "exception trying to find overdue runs: " << endl << e.what() << endl;
		}
	}
    if ((!persistent_workers) && (waiting_runs.size() < free_agent_list.size()))
    {
        stringstream ss;
        free_agent_list = get_free_agent_list();
        int num_to_close = free_agent_list.size() - waiting_runs.size();
        list<AgentInfoRec>::iterator it_agent, iter_e;

        int closed = 0;

        for (int i=0;i<num_to_close;i++)
        {
            for (it_agent = agent_info_set.begin(), iter_e = agent_info_set.end();
                 it_agent != iter_e; ++it_agent) {
                AgentInfoRec::State state = it_agent->get_state();
                if (state == AgentInfoRec::State::WAITING) {
                    ss.str("");
                    ss << "using non-persistent agents, closed connection to agent: " << it_agent->get_socket_name()
                       << ", number of agents: " << socket_to_iter_map.size();
                    close_agent(it_agent);
                    closed++;


                    report(ss.str(), false);
                    break;
                }
            }
        }

    }
}

/**
 * @brief Schedule run.
 *
 * @param run_id Description.
 * @param free_agent_list Description.
 * @param n_responsive_agents Description.
 *
 * @return Description.
 */
int RunManagerPanther::schedule_run(int run_id, std::list<list<AgentInfoRec>::iterator> &free_agent_list, int n_responsive_agents)
{
	int scheduled = -1;
	auto it_agent = free_agent_list.end(); // iterator to current socket
	int n_concurrent = get_n_concurrent(run_id);

	if (run_finished(run_id))
	{
		// run already completed on different node.  Do nothing
		scheduled = 0;
	}
	else if (failure_map.count(run_id) >= max_n_failure)
	{
		//if this run has already failed the max number of times, do nothing
		scheduled = 0;
	}
	else if (failure_map.count(run_id) == 0)// || failure_map.count(run_id) >= slave_fd.size())
	{
		// schedule a run on a slave
		it_agent = free_agent_list.begin();
		scheduled = -1;
	}
	else if (failure_map.count(run_id) + n_concurrent >= n_responsive_agents)
	{
		// enough enough slaves to make all failed runs on different slaves
		// schedule a run on a slave
		it_agent = free_agent_list.begin();
		scheduled = -1;
	}
	else if (failure_map.count(run_id) > 0)
	{
		for (it_agent = free_agent_list.begin(); it_agent != free_agent_list.end(); ++it_agent)
		{
			int socket_fd = (*it_agent)->get_socket_fd();
			auto fail_iter_pair = failure_map.equal_range(run_id);

			auto i = fail_iter_pair.first;
			for (i = fail_iter_pair.first;
				i != fail_iter_pair.second && i->second != socket_fd;
				++i) {
			}
			if (i == fail_iter_pair.second)  // This is slave has not previously failed on this run
			{
				// This run has not previously failed on this slave
				// Schedule run on it_sock
				break;
			}
		}
	}
	if (it_agent != free_agent_list.end())
	{
		int socket_fd = (*it_agent)->get_socket_fd();
		vector<char> data = file_stor.get_serial_pars(run_id);
		string info_txt;
		double info_val;
		int rstat;
		file_stor.get_info(run_id, rstat, info_txt, info_val);
		string host_name = (*it_agent)->get_hostname();

		//  info_txt = "sending run to " + host_name + ":" + (*it_agent)->get_work_dir() + " at " + pest_utils::get_time_string();
		NetPackage net_pack(NetPackage::PackType::START_RUN, cur_group_id, run_id, info_txt);
		pair<int,string> err = net_pack.send(socket_fd, &data[0], data.size(), session_for(socket_fd));
		if (err.first > 0)
		{
			(*it_agent)->set_state(AgentInfoRec::State::ACTIVE, run_id, cur_group_id);
			//report("changed agent " + host_name + ":" + (*it_agent)->get_work_dir() + " to 'active'",false);
			//start run timer
			(*it_agent)->start_timer();
			//reset the last ping time so we don't ping immediately after run is started
			(*it_agent)->reset_last_ping_time();
			active_runid_to_iterset_map.insert(make_pair(run_id, *it_agent));
			stringstream ss;
			ss << "Sending run_id:" << run_id << " to:" << host_name << "$" << (*it_agent)->get_work_dir() <<
				" group_id:" << cur_group_id << " " << info_txt << " concurrent:" << get_n_concurrent(run_id) << ")";
			report(ss.str(), false);
			free_agent_list.erase(it_agent);
			scheduled = 1;
		}
		else
		{
			stringstream ss;
			ss << "error sending run_id:" << run_id << " to:" << host_name << "$" << (*it_agent)->get_work_dir() + " error:" + err.second;
			report(ss.str(), false);
		}
	}
	return scheduled;  // 1 = run scheduled; -1 failed to schedule run; 0 run not needed
}


/**
 * @brief Echo.
 */
void RunManagerPanther::echo()
{
	if (!should_echo)
		return;
    std::chrono::system_clock::time_point now = chrono::system_clock::now();
    if (chrono::duration_cast<std::chrono::milliseconds> ( now- last_echo_time).count() < echo_interval_milliseconds)
        return;
    last_echo_time = now;
	map<string, int> stats_map = get_agent_stats();
	cout << get_time_string_short() << " mn:" << setw(5) << setprecision(2) << left << get_global_runtime_minute()  << " runs("
	     << "C" << setw(5) << left << model_runs_done
		<< "|F" << setw(5) << left << model_runs_failed
		<< "|T" << setw(5) << left << model_runs_timed_out << ") agents("
		<< "R" << setw(4) << left << stats_map["run"]
		<< "|W" << setw(4) << left << stats_map["wait"]
		<< "|U" << setw(4) << left << stats_map["unavailable"] << ") " << setw(3) << left << open_file_trans_streams.size() << "\r" << flush;
}

/**
 * @brief Report.
 *
 * @param message Description.
 * @param to_cout Description.
 */
void RunManagerPanther::report(std::string message,bool to_cout)
{
	string t_str = pest_utils::get_time_string();
	f_rmr << t_str << "->" << message << endl;
	if (to_cout) cout << endl << t_str << "->" << message << endl;
}

/**
 * @brief Process message.
 *
 * @param i_sock Description.
 */
void RunManagerPanther::process_message(int i_sock, bool on_idle_thread/* = false*/)
{
	NetPackage net_pack;
	pair<int,string>  err;
	list<AgentInfoRec>::iterator agent_info_iter = socket_to_iter_map.at(i_sock);

	string host_name = agent_info_iter->get_hostname();
	string port_name = agent_info_iter->get_port();
	string socket_name = agent_info_iter->get_socket_name();
	err = net_pack.recv(i_sock, session_for(i_sock), max_recv_bytes());
	if( err.first <=0) // error or lost connection
	{
		if (err.first  == -2) {
			report("received corrupt message from agent:" + host_name + "$" + agent_info_iter->get_work_dir() + " error:" + err.second, false);
		}
		else if (err.first < 0) {
			string why = "receive failed from agent:" + host_name + "$" + agent_info_iter->get_work_dir() + " error:" + err.second;
			if (recv_timeout_secs > 0)
				why += " (or nothing more arrived for panther_recv_timeout_secs = " + to_string(recv_timeout_secs) + " s)";
			report(why, false);
		}
		else {
			report("lost connection to agent:" + host_name + "$" + agent_info_iter->get_work_dir() + " error:" + err.second, false);
		}
		close_agent(i_sock);
	}
	else if (net_pack.get_type() == NetPackage::PackType::TERMINATE)
	{
		report("agent exiting:" + host_name + "$" + agent_info_iter->get_work_dir() + " " + net_pack.get_info_txt(), false);
		close_agent(i_sock);
	}
	else if (net_pack.get_type() == NetPackage::PackType::CORRUPT_MESG)
	{
		report("agent reporting corrupt message:" + host_name + "$" + agent_info_iter->get_work_dir() + " " + net_pack.get_info_txt(), false);
		close_agent(i_sock);
	}
	else if (net_pack.get_type() == NetPackage::PackType::RUNDIR)
	{
		bool good_work_dir = NetPackage::check_string(net_pack.get_data(), 0, net_pack.get_data().size());
		if (good_work_dir)
		{
			string work_dir = NetPackage::extract_string(net_pack.get_data(), 0, net_pack.get_data().size());
			stringstream ss;
			ss << "initializing new agent connection from:" << agent_info_iter->get_hostname() << "$" << work_dir << " socket:" << socket_name << " number of agents:" << socket_to_iter_map.size();
			report(ss.str(), false);
			agent_info_iter->set_work_dir(work_dir);
			agent_info_iter->set_state(AgentInfoRec::State::CWD_RCV);
		}
		else
		{
			report("received corrupt run directory from agent:" + host_name + " - terminating agent", false);
			close_agent(i_sock);
		}
	}
	else if (net_pack.get_type() == NetPackage::PackType::LINPACK)
	{
		agent_info_iter->end_linpack();
		agent_info_iter->set_state(AgentInfoRec::State::LINPACK_RCV);
		// the handshake is the earliest we can learn this, and it has to be learned here: the
		// next thing that happens to this agent is being given a run
		if (NetPackage::advertises_partial(net_pack.get_info_txt()))
			agent_info_iter->set_supports_partial(true);
		stringstream ss;
		ss << "new agent ready:" << agent_info_iter->get_hostname() << "$" << agent_info_iter->get_work_dir() << " socket:" << agent_info_iter->get_socket_name() ;
		// what the agent says its own machine has. it has to come from the agent - the master
		// cannot see the memory or the disk of a machine it is not on - and the linpack
		// handshake is the first chance to ask, before the agent is given any work.
		//
		// written as key:value tokens, one word each, because that is what pyemu's
		// parse_rmr_file reads: it takes every token containing a colon, splits on the first
		// one, and turns the left side into a column. a space anywhere in a value would break
		// the pair in two, and a second colon would truncate the value.
		//
		// an older agent sends none of this and simply leaves the fields out, which the parser
		// reports as missing rather than as an error.
		// the agent's whole info text goes through, the same as the run outcome messages below
		// do. this used to name the tokens it wanted in a fixed list, which meant a token added
		// on the agent side was sent and then silently dropped here until someone remembered to
		// add it in two places - which is exactly what happened to agent_mem_mb.
		//
		// nothing else needs to be filtered out: the capability tag carries no colon, so
		// parse_rmr_file ignores it, and anything a future agent adds arrives for free.
		const string agent_info = net_pack.get_info_txt();
		if (agent_info.size() > 0)
		{
			ss << " " << agent_info;
		}
		report(ss.str(), false);
	}
	else if (net_pack.get_type() == NetPackage::PackType::READY)
	{
		// ready message received from agent. an agent on a quarantined host keeps saying it is
		// ready, and taking it at its word here is what undid the quarantine - back to WAITING,
		// picks up more runs, fails them, and the host gets screened out all over again. one
		// batch quarantined the same host three times over two agents.
		//
		// checked against the host rather than the agent's own state on purpose: a run finishing
		// or being killed sets that state to COMPLETE or KILLED first, so a check for QUARANTINED
		// would miss it. quarantined_hosts is keyed by host and is never cleared, so it holds.
		//
		// this only decides what the agent is allowed to do NEXT. anything it already finished
		// was stored when the result arrived, and results are taken from any agent regardless of
		// its state - a run that succeeded on a bad host is still a good run.
		if (quarantined_hosts.find(agent_info_iter->get_hostname()) == quarantined_hosts.end())
			agent_info_iter->set_state(AgentInfoRec::State::WAITING);
		else
			agent_info_iter->set_state(AgentInfoRec::State::QUARANTINED, AgentInfoRec::UNKNOWN_ID, AgentInfoRec::UNKNOWN_ID);
		// an agent that can answer REQ_PARTIAL says so here. An older one never does, and
		// that is what keeps us from sending it a message its in-run loop would treat as
		// corrupt and kill the run over.
		// also checked at LINPACK above, which is where a fresh agent is picked up; this
		// covers an agent that reconnects and goes straight back to work
		if (NetPackage::advertises_partial(net_pack.get_info_txt()))
			agent_info_iter->set_supports_partial(true);
	}

	else if (ignore_run_report_on_idle_thread(net_pack.get_type(), on_idle_thread))
	{
		// a run that was killed (overdue) or given up can still finish, and its report can land
		// here between batches. storing it would read and write run storage from this thread
		// while the caller reads results back from the same file stream on the main thread -
		// that race is what threw "get_run_status_native() stream not good"
		stringstream ss;
		ss << " run_id:" << net_pack.get_run_id() << " " << net_pack.type_name() << " from:" << host_name << "$"
			<< agent_info_iter->get_work_dir() << " arrived between batches - ignoring";
		report(ss.str(), false);
		// still free the agent's slot (in memory only, same as a kill report) so it isn't seen
		// as busy when the next batch starts
		auto it = get_active_run_iter(i_sock);
		unschedule_run(it);
	}
	else if ( (net_pack.get_type() == NetPackage::PackType::RUN_FINISHED
		|| net_pack.get_type() == NetPackage::PackType::RUN_FAILED
		|| net_pack.get_type() == NetPackage::PackType::RUN_KILLED
		|| net_pack.get_type() == NetPackage::PackType::PARTIAL_OBS)
			&& net_pack.get_group_id() != cur_group_id)
	{
		// this is an old run that did not finish on time
		// just ignore it
		int run_id = net_pack.get_run_id();
		int group_id = net_pack.get_group_id();
		stringstream ss;
		ss << " run_id:" << run_id << " received from unexpected group_id:" << group_id << " should be group: " << cur_group_id;
		ss << " from:" << agent_info_iter->get_hostname() << "$" << agent_info_iter->get_work_dir() << "...ignoring";
		report(ss.str(), false);
		//throw PestError(ss.str());
	}
	else if ((net_pack.get_type() == NetPackage::PackType::RUN_FINISHED
		|| net_pack.get_type() == NetPackage::PackType::RUN_FAILED
		|| net_pack.get_type() == NetPackage::PackType::PARTIAL_OBS)
		&& !accept_run_report(agent_info_iter, net_pack))
	{
		// about a run this agent was never sent - already reported, nothing else to do
	}
	else if (net_pack.get_type() == NetPackage::PackType::RUN_FINISHED)
	{
		int run_id = net_pack.get_run_id();
		int group_id = net_pack.get_group_id();

		//check if this run already completed on another node
		if (run_finished(run_id))
		{
			stringstream ss;
			ss << "Previously completed run_id:" << run_id << " finished on:" << host_name << "$" << agent_info_iter->get_work_dir() <<
				"  run time:" << agent_info_iter->get_runtime_minute() << " min group_id:" << group_id <<
				" " << net_pack.get_info_txt() << " concurrent:" << get_n_concurrent(run_id);
			report(ss.str(), false);
		}
		else
		{
			// keep track of model run time
			agent_info_iter->end_run();
			stringstream ss;
			ss << " run_id:" << run_id << " received from:" << host_name << "$" << agent_info_iter->get_work_dir() <<
				"  run_time:" << agent_info_iter->get_runtime_minute() << "  avg_run_time:" << get_global_runtime_minute() << " group_id:" << group_id <<
				" " << net_pack.get_info_txt() << " concurrent:" << get_n_concurrent(run_id);
			report(ss.str(), false);
			process_model_run(i_sock, net_pack);
			ss.str("");
			ss << "run " << run_id << " processed";
			report(ss.str(), false);
		}



	}
	else if (net_pack.get_type() == NetPackage::PackType::PARTIAL_OBS)
	{
		int run_id = net_pack.get_run_id();
		// A late reply, arriving after the batch ended. Ignore it: the run it describes is no
		// longer executing, and process_message() may be running on the IDLE THREAD here -
		// writing run storage from it would race the caller.
		if (!batch_open)
		{
			stringstream lss;
			lss << " run_id:" << run_id << " partial results arrived after the batch ended - "
			    << "ignoring";
			report(lss.str(), false);
			return;
		}
		// a run that finished while the request was in flight: the real result has already
		// been stored and marked complete, and a partial write over it would be a downgrade
		if (!run_finished(run_id))
		{
			try
			{
				Parameters pars;
				Observations obs;
				double run_time = 0;
				Serialization::unserialize(net_pack.get_data(), pars, get_par_name_vec(), obs,
					get_obs_name_vec(), run_time);
				file_stor.update_run_partial(run_id, obs);
				int n_real = 0;
				vector<double> ovals = obs.get_data_vec(get_obs_name_vec());
				for (size_t i = 0; i < ovals.size(); i++)
					if (ovals[i] != Transformable::no_data)
						n_real++;
				PartialInfo pi;
				pi.n_reported = n_real;
				pi.n_total = (int)ovals.size();
				partial_info_map[run_id] = pi;
				stringstream ss;
				ss << " run_id:" << run_id << " partial results from:" << host_name << "$"
				   << agent_info_iter->get_work_dir() << " " << n_real << " of " << pi.n_total
				   << " observations";
				// whatever the model last said, if the agent was given a
				// ++panther_worker_status_file to read. the counts above tell you how much of
				// the output file the agent could read - this tells you what the model is
				// doing, which is what anybody watching a slow run actually wants to know.
				// empty if the agent doesnt have the option set, or is an older agent.
				string status_txt = net_pack.get_info_txt();
				if (!status_txt.empty())
					ss << " " << status_txt;
				report(ss.str(), false);

				// hand it to the tool's predicate. Only the names actually READ are offered
				// as valid - the rest carry the no-data sentinel, and judging those would
				// condemn almost every run on the first reply.
				// screening_enabled(), NOT merely screener_fn: it also carries screen_active,
				// and a reply can outlive the window it was asked in.
				//
				// Requests are asynchronous. set_screening_active(false) stops new ones going
				// out - screen_poll_due() checks the same predicate - but a PARTIAL_OBS asked
				// for just BEFORE lambda testing began can land in the middle of it, and
				// gating only on screener_fn here acted on it. That is the precise case the
				// suspension exists to prevent: cancel a run mid-comparison and a different
				// lambda wins. Whether a late reply lands inside the window is a matter of
				// machine timing, which is why this passed locally and failed on CI.
				//
				// An exempt run is not offered to the predicate either. Gating on the VERDICT
				// would also be correct, but it would let a tool log "abandoning base" and
				// then not do it; the exemption is easier to trust with one observable place.
				if (screening_enabled() && (n_real > 0) && is_screen_exempt(run_id))
				{
					stringstream xss;
					xss << " run_id:" << run_id << " is exempt from screening and will not be "
					    << "abandoned however badly it violates";
					report(xss.str(), false);
				}
				else if (screening_enabled() && (n_real > 0))
				{
					set<string> valid;
					const vector<string>& _onames = get_obs_name_vec();
					for (size_t vi = 0; vi < _onames.size(); vi++)
						if (ovals[vi] != Transformable::no_data)
							valid.insert(_onames[vi]);
					RunVerdict verdict = RunVerdict::KEEP;
					try
					{
						verdict = screener_fn(run_id, obs, valid);
					}
					catch (...)
					{
						// a screener must never be able to take down a batch
						verdict = RunVerdict::KEEP;
					}
					if (verdict == RunVerdict::ABANDON)
					{
						stringstream ass;
						ass << " run_id:" << run_id << " abandoned mid-run: its partial "
						    << "results already violate a nominated observation";
						report(ass.str(), false);
						// cancel_runs(), NOT kill_run(): cancelling clears the waiting queue
						// too, so the run is not simply rescheduled somewhere else - which
						// would cost more than not screening at all
						cancel_runs(vector<int>{run_id});
					}
				}
			}
			catch (const exception& e)
			{
				// partial results are advisory - a bad one costs the report, not the batch
				stringstream ss;
				ss << " run_id:" << run_id << " unusable partial results: " << e.what();
				report(ss.str(), false);
			}
		}
	}
	else if (net_pack.get_type() == NetPackage::PackType::RUN_FAILED)
	{
		int run_id = net_pack.get_run_id();
		int group_id = net_pack.get_group_id();
		int n_concur = get_n_concurrent(run_id);
		stringstream ss;

		if (!run_finished(run_id))
		{
			ss << " run_id:" << run_id << " failed on agent:" << host_name << "$" << agent_info_iter->get_work_dir() << " group_id:" <<
			group_id << " " << net_pack.get_info_txt() << " concurrent:" << n_concur;
			string netpack_message = net_pack.get_info_txt();
			if (netpack_message.size() > 0)
			{
				ss << " worker_message:" << netpack_message;
			}
			report(ss.str(), false);
			model_runs_failed++;
			update_run_failed(run_id, i_sock);
			auto it = get_active_run_iter(i_sock);
			unschedule_run(it);
			n_concur = get_n_concurrent(run_id);
			if (n_concur == 0 && (failure_map.count(run_id) < max_n_failure))
			{
				//put model run back into the waiting queue
				waiting_runs.push_front(run_id);
			}
		}
	}
	else if (net_pack.get_type() == NetPackage::PackType::DEBUG_FAIL_FREEZE)
	{
		stringstream ss;
		ss << "Frozen agent:" << host_name << "$" << agent_info_iter->get_work_dir() << " is frozen because of panther_debug_freeze_on_fail = true...";
		report(ss.str(), true);
		ss.str("");
		ss <<"closing connection to frozen agent:" << host_name << "$" << agent_info_iter->get_work_dir() << ", note: the agent will continue in a frozen state";
		report(ss.str(), true);
        close_agent(agent_info_iter);

	}
	else if (net_pack.get_type() == NetPackage::PackType::RUN_KILLED)
	{
		int run_id = net_pack.get_run_id();
		int group_id = net_pack.get_group_id();
		int n_concur = get_n_concurrent(run_id);
		auto it = get_active_run_iter(i_sock);
		unschedule_run(it);
		stringstream ss;
		ss << " run_id:" << run_id << " killed on agent:" << host_name << "$" << agent_info_iter->get_work_dir()
		<< " " << net_pack.get_info_txt() << " concurrent:" << n_concur;
		report(ss.str(), false);
	}
	else if (net_pack.get_type() == NetPackage::PackType::PING)
	{
		if (min_ping_interval_secs != 60) {
			report("ping received from agent:" + host_name + "$" + agent_info_iter->get_work_dir(), false);
		}
#ifdef _DEBUG
		report("ping received from agent:" + host_name + "$" + agent_info_iter->get_work_dir(), false);
#endif
	}
	else if (net_pack.get_type() == NetPackage::PackType::IO_ERROR)
	{
		//string err(net_pack.get_data().begin(),net_pack.get_data().end());
		report("error in model IO files on agent:" + host_name + "$" + agent_info_iter->get_work_dir() + " socket:" + net_pack.get_info_txt() + " - terminating agent. ", true);
		close_agent(i_sock);
	}
	else if (net_pack.get_type() == NetPackage::PackType::START_FILE_WRKR2MSTR) {
        stringstream ss;
        ss.str("");
        pair<string, string> fnames = get_recv_filenames(net_pack, host_name,agent_info_iter->get_work_dir());
        if ((fnames.first.size() == 0) || (fnames.second.size() == 0)) {
            //do something here
        } 
		else {
            if (open_file_trans_streams.find(fnames.second) != open_file_trans_streams.end()) {
                ss.str("");
                ss << "file transfer error from agent:" << host_name << "$" << agent_info_iter->get_work_dir() << " agent_file:" << fnames.first << " master_file:" << fnames.second
                   << " - already open, can't reopen, something is wrong";
                report(ss.str(), true);
            } else {
                pair<map<string, ofstream *>::iterator, bool> ret = open_file_trans_streams.insert(
                        pair<string, ofstream *>(fnames.second, new ofstream));
                ofstream &out = *ret.first->second;
                out.open(fnames.second.c_str(), ios::binary);
                if (out.bad())
                {
                    ss.str("");
                    ss << " error opening master_file:" << fnames.second << " for writing" << endl;
                    report(ss.str(),true);
                }
                ss.str("");
                string agent_dir = host_name + "$" + agent_info_iter->get_work_dir();
                if (agent_dir.find(" ") != string::npos)
                {
                    agent_dir = "\"" + agent_dir + "\"";
                }

                ss << "file transfer request from agent:" << agent_dir;
                ss << " from agent_file:" << fnames.first << " to master_file:" << fnames.second << " " << net_pack.get_info_txt();

                report(ss.str(),false);
                open_file_socket_map.insert(make_pair(i_sock,fnames.second));
            }
        }
    }

    else if (net_pack.get_type() == NetPackage::PackType::CONT_FILE_WRKR2MSTR)
    {
        stringstream ss;
        ss.str("");
        pair<string,string> fnames = get_recv_filenames(net_pack, host_name,agent_info_iter->get_work_dir());
        if ((fnames.first.size() == 0) || (fnames.second.size() == 0))
        {
            //do something here
        }
        else
        {
            if (open_file_trans_streams.find(fnames.second) == open_file_trans_streams.end())
            {
                ss << "file transfer error from agent:" << host_name << "$" << agent_info_iter->get_work_dir() << " requesting agent_file:" << fnames.first << " to master_file:" << fnames.second << " - not open yet, can't continue transfer, something is wrong";
                report(ss.str(),true);
            }
            else
            {
                //pair<map<string ,ofstream*>::iterator, bool> ret = open_file_trans_streams.insert(pair<string,ofstream*>(fnames.second,new ofstream));
                //ofstream& out = *ret.first->second;
                ofstream& out = *open_file_trans_streams.at(fnames.second);
                vector<int8_t> ibuf = net_pack.get_data();
                //cout << reinterpret_cast<char*>(ibuf.data()) << endl;
				if (out.bad())
				{
					ss.str("");
					ss << " error writing to master_file:" << fnames.second ;
					report(ss.str(), true);
				}
                out.write(reinterpret_cast<char*>(ibuf.data()),ibuf.size());
				if (out.bad())
				{
					ss.str("");
					ss << " error writing to master_file:" << fnames.second;
					report(ss.str(), true);
				}
                out.flush();
                bytes_transferred += ibuf.size();
                ss.str("");
                
				int64_t file_size = out.tellp();
                string agent_dir = host_name + "$" + agent_info_iter->get_work_dir();
                if (agent_dir.find(" ") != string::npos)
                {
                    agent_dir = "\"" + agent_dir + "\"";
                }
				ss << " agent:" << agent_dir << " transferred bytes:" << ibuf.size() << " to master_file:" << fnames.second << " total_bytes: " << file_size;
				report(ss.str(), false);

            }
        }
    }

    else if (net_pack.get_type() == NetPackage::PackType::FINISH_FILE_WRKR2MSTR)
    {
        stringstream ss;
        ss.str("");
        pair<string,string> fnames = get_recv_filenames(net_pack, host_name,agent_info_iter->get_work_dir());
        if ((fnames.first.size() == 0) || (fnames.second.size() == 0))
        {
            //do something here
        }
        else
        {
            if (open_file_trans_streams.find(fnames.second) == open_file_trans_streams.end())
            {
                string agent_dir = host_name + "$" + agent_info_iter->get_work_dir();
                if (agent_dir.find(" ") != string::npos)
                {
                    agent_dir = "\"" + agent_dir + "\"";
                }
                ss << "file transfer error from agent:" << agent_dir << " agent_file:" << fnames.first << "' master_file:" << fnames.second << " - not open yet, can't close, something is wrong";
                report(ss.str(),true);
            }
            else
            {
                //pair<map<string ,ofstream*>::iterator, bool> ret = open_file_trans_streams.insert(pair<string,ofstream*>(fnames.second,new ofstream));
                //ofstream& out = *ret.first->second;
                ofstream& out = *open_file_trans_streams.at(fnames.second);
                int64_t file_size = out.tellp();
                out.flush();
                out.close();
                delete open_file_trans_streams.at(fnames.second);
                open_file_trans_streams.erase(fnames.second);
                string agent_dir = host_name + "$" + agent_info_iter->get_work_dir();
                if (agent_dir.find(" ") != string::npos)
                {
                    agent_dir = "\"" + agent_dir + "\"";
                }
                ss.str("");
                ss << "closed master_file:" << fnames.second << " for file transfer of agent_file:" << fnames.first;
                ss << " from agent:" << agent_dir << " transferred bytes:" << file_size;
                report(ss.str(),false);
                files_transferred += 1;
                open_file_socket_map.erase(i_sock);
            }
        }
    }


    else
	{
		report("received unsupported message from agent:" , false);
		net_pack.print_header(f_rmr);
		//save results from model run
	}
}

/**
 * @brief Get recv filenames.
 *
 * @param net_pack Description.
 * @param hostname Description.
 * @param working_dir Description.
 *
 * @return Description.
 */
pair<string,string> RunManagerPanther::get_recv_filenames(NetPackage& net_pack, string hostname, string working_dir)
{
    //sanitize hostname and working_dir
    replace(hostname.begin(),hostname.end(),'/','-');
    replace(hostname.begin(),hostname.end(),'\\','-');
    replace(hostname.begin(),hostname.end(),'.','-');
    replace(hostname.begin(),hostname.end(),'(','-');
    replace(hostname.begin(),hostname.end(),')','-');
    replace(hostname.begin(),hostname.end(),':','-');
    replace(hostname.begin(),hostname.end(),' ','-');
    replace(hostname.begin(),hostname.end(),'\t','-');

    replace(working_dir.begin(),working_dir.end(),'/','-');
    replace(working_dir.begin(),working_dir.end(),'\\','-');
    replace(working_dir.begin(),working_dir.end(),'.','-');
    replace(working_dir.begin(),working_dir.end(),'(','-');
    replace(working_dir.begin(),working_dir.end(),')','-');
    replace(working_dir.begin(),working_dir.end(),':','-');
    replace(working_dir.begin(),working_dir.end(),' ','-');
    replace(working_dir.begin(),working_dir.end(),'\t','-');
    stringstream ss;
    ss.str("");
    ss << "hostname=" << hostname;
    ss << ".agentdir=" << working_dir;
    string info_txt = net_pack.get_info_txt();
    vector<string> tokens;
    tokenize(info_txt,tokens);

    ss << ".runid=" << net_pack.get_run_id() << ".groupid=" << net_pack.get_group_id();
    string agent_filename_token = "";
    string agent_filename = "";
    string master_filename = "";
    string new_master_filename = "";
    for (auto& token : tokens) {
        if (token.find("agent_filename:") != string::npos)
            agent_filename_token = token;
        else
            ss << "." << token;
    }
    if (agent_filename_token.size() == 0)
    {
        ss.str("");
        ss << "generic_ftx_" << nftx << ".dat";
        master_filename = ss.str();
        ss.str("");
        ss << "WARNING: could not find 'agent_filename' tag in net_pack info txt: '" << info_txt;
        ss << " from agent:" << hostname << "$" << working_dir << " -  unable form file transfer names";
        report (ss.str(), true);
        new_master_filename = master_filename;
    }
    else {
        ss << "." << agent_filename_token;
        tokens.clear();
        tokenize(agent_filename_token, tokens, ":");
        if (tokens.size() != 2) {
            report("WARNING: invalid 'agent_filename' token found:"+agent_filename_token,true);
            agent_filename = tokens[1];
            master_filename = ss.str();

        }
        else {
            agent_filename = tokens[1];
            master_filename = ss.str();
        }
        ss.str("");
        ss << "ftx_" << nftx << "." << agent_filename;
        new_master_filename = ss.str();
		
    }
	replace(master_filename.begin(), master_filename.end(), ':', '=');
    replace(new_master_filename.begin(),new_master_filename.end(),'/','-');
    replace(new_master_filename.begin(),new_master_filename.end(),'\\','-');
    replace(new_master_filename.begin(),new_master_filename.end(),'(','-');
    replace(new_master_filename.begin(),new_master_filename.end(),')','-');
    replace(new_master_filename.begin(),new_master_filename.end(),':','-');
    replace(new_master_filename.begin(),new_master_filename.end(),' ','-');
    replace(new_master_filename.begin(),new_master_filename.end(),'\t','-');

    // try_emplace tells us whether it went in, so no second lookup to find out
    if (org_new_master_fxt_map.try_emplace(master_filename, new_master_filename).second)
    {
        nftx++;
    }
    else
    {
        new_master_filename = org_new_master_fxt_map.at(master_filename);
    }
    ss.str("");
    ss << " org_master_file:" << master_filename << " new master_file:" << new_master_filename;
    report(ss.str(),false);
    if (new_master_filename.size() > 255)
    {
        ss.str("");
        ss << "WARNING: master_filename:" << new_master_filename << " size > 255" << endl;
        report(ss.str(),true);
    }


    return make_pair(agent_filename,new_master_filename);
}


/**
 * @brief Process model run.
 *
 * @param sock_id Description.
 * @param net_pack Description.
 *
 * @return Description.
 */
bool RunManagerPanther::get_partial_info(int run_id, int& n_reported, int& n_total) const
{
	map<int, PartialInfo>::const_iterator it = partial_info_map.find(run_id);
	if (it == partial_info_map.end())
		return false;
	n_reported = it->second.n_reported;
	n_total = it->second.n_total;
	return true;
}

int RunManagerPanther::request_partial_results(const vector<int>& run_ids)
{
	// nothing is executing, so there is nothing to ask about - and a reply would arrive
	// outside the batch and be ignored anyway
	if (!batch_open)
		return 0;
	set<int> want(run_ids.begin(), run_ids.end());
	int n_sent = 0, n_skipped = 0;
	for (auto& agent : agent_info_set)
	{
		if (agent.get_state() != AgentInfoRec::State::ACTIVE)
			continue;
		int run_id = agent.get_run_id();
		if ((want.size() > 0) && (want.find(run_id) == want.end()))
			continue;
		if (!agent.get_supports_partial())
		{
			// NOT merely unsupported: this agent would treat the message as corrupt and kill
			// the run. Skipping it is the difference between no answer and lost work.
			n_skipped++;
			continue;
		}
		NetPackage net_pack(NetPackage::PackType::REQ_PARTIAL, cur_group_id, run_id, "");
		char data = '\0';
		pair<int, string> err = net_pack.send(agent.get_socket_fd(), &data, sizeof(data), session_for(agent.get_socket_fd()));
		if (err.first == 1)
			n_sent++;
		else
		{
			stringstream ss;
			ss << " error requesting partial results for run_id:" << run_id << " : "
			   << err.second;
			report(ss.str(), false);
		}
	}
	if (n_skipped > 0)
	{
		stringstream ss;
		ss << " skipped " << n_skipped << " agent(s) that cannot report partial results";
		report(ss.str(), false);
	}
	return n_sent;
}

int64_t RunManagerPanther::max_recv_bytes()
{
	// a RUN_FINISHED or PARTIAL_OBS carries 8 bytes per par and per obs plus 8 for the run
	// time, and is the biggest thing an agent sends. files come in FILE_TRANS_BUF_SIZE pieces.
	// header: size + type + group + run id + description
	int64_t header_sz = sizeof(int64_t) + sizeof(uint32_t) + sizeof(int64_t) + sizeof(int64_t) + NetPackage::DESC_LEN;
	int64_t n_vals = int64_t(get_par_name_vec().size()) + int64_t(get_obs_name_vec().size());
	int64_t need = int64_t(sizeof(double)) * (n_vals + 1);
	int64_t cap = need + need / 2;
	int64_t floor_sz = 4 * int64_t(NetPackage::FILE_TRANS_BUF_SIZE);
	if (cap < floor_sz)
		cap = floor_sz;
	return cap + header_sz;
}

bool RunManagerPanther::accept_run_report(list<AgentInfoRec>::iterator agent_info_iter, NetPackage& net_pack)
{
	// an agent only ever reports on the run it was sent: the run id is set on its record when
	// the run goes out and stays there through kill and finish, until the next run is sent.
	// its file transfers and READY come after the result on the same connection, so they
	// can't overtake it
	int64_t run_id = net_pack.get_run_id();
	int sent_id = agent_info_iter->get_run_id();
	RunReportAction action = decide_run_report(run_id, sent_id, hmac_on);
	if (action == RunReportAction::USE)
		return true;
	stringstream ss;
	ss << " run_id:" << run_id << " " << net_pack.type_name() << " from agent:" << agent_info_iter->get_hostname()
		<< "$" << agent_info_iter->get_work_dir() << " but that agent was sent run_id:";
	if (sent_id == AgentInfoRec::UNKNOWN_ID)
		ss << "none";
	else
		ss << sent_id;
	if (action == RunReportAction::REPORT_AND_IGNORE)
		ss << " - ignoring it";
	else
		ss << " - using it anyway since panther_secret is not set";
	report(ss.str(), false);
	return action == RunReportAction::REPORT_AND_USE;
}

bool RunManagerPanther::ignore_run_report_on_idle_thread(NetPackage::PackType type, bool on_idle_thread)
{
	// only the reports that read or write run storage when acted on. a kill report only touches
	// the in-memory schedule, and late partial results have their own between-batch rule
	if (!on_idle_thread)
		return false;
	return (type == NetPackage::PackType::RUN_FINISHED) || (type == NetPackage::PackType::RUN_FAILED);
}

RunManagerPanther::RunReportAction RunManagerPanther::decide_run_report(int64_t reported_run_id, int sent_run_id, bool hmac_on)
{
	// UNKNOWN_ID on the record means nothing was sent, which never matches a real run id
	if ((sent_run_id != AgentInfoRec::UNKNOWN_ID) && (reported_run_id == int64_t(sent_run_id)))
		return RunReportAction::USE;
	// without a secret anyone can connect anyway, so ignoring adds little there - say so
	// and carry on as before
	return hmac_on ? RunReportAction::REPORT_AND_IGNORE : RunReportAction::REPORT_AND_USE;
}

void RunManagerPanther::handle_message_error(int i_sock, const string& what)
{
	stringstream ss;
	ss << "error handling a message from agent";
	auto it = socket_to_iter_map.find(i_sock);
	if (it != socket_to_iter_map.end())
		ss << ":" << it->second->get_hostname() << "$" << it->second->get_work_dir();
	ss << " - " << what << " - dropping this agent, any run it had goes back in the queue";
	report(ss.str(), true);
	// process_message may have closed it already before the error
	if (it != socket_to_iter_map.end())
		close_agent(i_sock);
}

bool RunManagerPanther::process_model_run(int sock_id, NetPackage &net_pack)
{
	list<AgentInfoRec>::iterator agent_info_iter = socket_to_iter_map.at(sock_id);
	bool use_run = false;
	int run_id = net_pack.get_run_id();

	//check if another instance of this model run has already completed
	if (!run_finished(run_id))
	{
		Parameters pars;
		Observations obs;
		double run_time = 0;
		Serialization::unserialize(net_pack.get_data(), pars, get_par_name_vec(), obs, get_obs_name_vec(), run_time);
		file_stor.update_run(run_id, pars, obs);
		record_all_run(run_id);
		agent_info_iter->set_state(AgentInfoRec::State::COMPLETE);
		//slave_info_iter->set_state(SlaveInfoRec::State::WAITING);
		use_run = true;
		model_runs_done++;
		agent_info_iter->add_completed_run_id(run_id);
		host_attempt_count[agent_info_iter->get_hostname()]++;

	}
	else
	{
		stringstream ss;
		ss << " run_id:" << run_id << " already finished";
		report(ss.str(), false);
	}
	// remove currently completed run from the active list
	auto it = get_active_run_iter(sock_id);
	unschedule_run(it);
	kill_runs(run_id, false, "completed on alternative node");
	return use_run;
}

/**
 * @brief Kill run.
 *
 * @param agent_info_iter Description.
 * @param reason Description.
 */
void RunManagerPanther::kill_run(list<AgentInfoRec>::iterator agent_info_iter, const string &reason)
{
	int socket_id = agent_info_iter->get_socket_fd();
	AgentInfoRec::State state = agent_info_iter->get_state();
	unschedule_run(agent_info_iter);
	if (socket_id && (state == AgentInfoRec::State::ACTIVE || state == AgentInfoRec::State::KILLED_FAILED))
	{
		int run_id = agent_info_iter->get_run_id();
		agent_info_iter->set_state(AgentInfoRec::State::KILLED);
		//schedule run to be killed
		string host_name = agent_info_iter->get_hostname();
		stringstream ss;
		ss << "sending kill request. reason:" << reason << " run_id:" << run_id;
		ss<< ",  num_previous_fails:" << failure_map.count(run_id) << " agent:" << host_name << "$" << agent_info_iter->get_work_dir();
		report(ss.str(), false);
		NetPackage net_pack(NetPackage::PackType::REQ_KILL, 0, 0, "");
		char data = '\0';
		pair<int,string> err = net_pack.send(socket_id, &data, sizeof(data), session_for(socket_id));
		if (err.first == 1)
		{
			agent_info_iter->set_state(AgentInfoRec::State::KILLED);
		}
		else
		{
			report("error sending kill request to agent:" + host_name + "$" +
				agent_info_iter->get_work_dir() + " error:" + err.second, true);
			agent_info_iter->set_state(AgentInfoRec::State::KILLED_FAILED);
		}
	}
}


/**
 * @brief Kill runs.
 *
 * @param run_id Description.
 * @param update_failure_map Description.
 * @param reason Description.
 */
void RunManagerPanther::kill_runs(int run_id, bool update_failure_map, const string &reason)
{
	auto range_pair = active_runid_to_iterset_map.equal_range(run_id);
	//runs with this id are not needed so kill them
	list<list<AgentInfoRec>::iterator> kill_list;

	for (auto b = range_pair.first; b != range_pair.second; ++b)
	{
		list<AgentInfoRec>::iterator agent_info_iter = (*b).second;
		kill_list.push_back(agent_info_iter);
	}
	for (auto &iter : kill_list)
	{
		kill_run(iter, reason);
		if (update_failure_map) update_run_failed(run_id, iter->get_socket_fd());
	}
}


/**
 * @brief Kill all active runs.
 */
void RunManagerPanther::kill_all_active_runs()
{
	list<list<AgentInfoRec>::iterator> iter_list;
	list<AgentInfoRec>::iterator iter_b, iter_e;
	bool active_runs = true;
	for (int n_tries = 0; active_runs && n_tries < 100; ++n_tries)
	{
		init_agents();
		active_runs = false;
		for (iter_b = agent_info_set.begin(), iter_e = agent_info_set.end();
			iter_b != iter_e; ++iter_b)
		{
			int socket_id = iter_b->get_socket_fd();
			AgentInfoRec::State state = iter_b->get_state();
			if (socket_id && (state == AgentInfoRec::State::ACTIVE || state == AgentInfoRec::State::KILLED_FAILED))
			{
				active_runs = true;
				kill_run(iter_b, "completed run group");
			}
		}
		listen();
	}
}

/**
 * @brief Init agents.
 *
 * @param terminate Description.
 */
 void RunManagerPanther::init_agents(pest_utils::thread_flag* terminate/* = nullptr*/)
 {
	 for (auto &i_agent : agent_info_set)
	 {
	 	// Stop early if we're requested to terminate
	 	if(terminate && terminate->get())
	 	{
	 		break;
	 	}

		int i_sock = i_agent.get_socket_fd();
		AgentInfoRec::State cur_state = i_agent.get_state();
		if (cur_state == AgentInfoRec::State::NEW)
		{
			NetPackage net_pack(NetPackage::PackType::REQ_RUNDIR, 0, 0, "");
			char data = '\0';
			pair<int,string> err = net_pack.send(i_sock, &data, sizeof(data), session_for(i_sock));
			if (err.first > 0)
			{
				i_agent.set_state(AgentInfoRec::State::CWD_REQ);
			}
		}
		else if (cur_state == AgentInfoRec::State::CWD_RCV)
		{
			// send parameter and observation names
			NetPackage net_pack(NetPackage::PackType::PAR_NAMES, 0, 0, "");
			vector<int8_t> data;
			vector<string> tmp_vec;
			// send parameter names
			if (par_names_to_check_worker.size() > 0)
				tmp_vec = par_names_to_check_worker;
			else
				tmp_vec = file_stor.get_par_name_vec();
			data = Serialization::serialize(tmp_vec);
			pair<int,string> err_par = net_pack.send(i_sock, &data[0], data.size(), session_for(i_sock));
			
			//send observation names
			net_pack = NetPackage(NetPackage::PackType::OBS_NAMES, 0, 0, "");
			// send parameter names
			if (obs_names_to_check_worker.size() > 0)
				tmp_vec = obs_names_to_check_worker;
			else
				tmp_vec = file_stor.get_obs_name_vec();
			data = Serialization::serialize(tmp_vec);
			pair<int,string> err_obs = net_pack.send(i_sock, &data[0], data.size(), session_for(i_sock));

			if (err_par.first > 0 && err_obs.first > 0)
			{
				i_agent.set_state(AgentInfoRec::State::NAMES_SENT);
			}
			else if (err_par.first <= 0)
			{
				report("Error sending par names to agent:" + i_agent.get_hostname() + "$" + i_agent.get_work_dir() + " error:" + err_par.second,false);
			}
			else if (err_obs.first <= 0)
			{
				report("Error sending obs names to agent:" + i_agent.get_hostname() + "$" + i_agent.get_work_dir() + " error:" + err_obs.second, false);
			}
		}
		else if (cur_state == AgentInfoRec::State::NAMES_SENT)
		{
			NetPackage net_pack(NetPackage::PackType::REQ_LINPACK, 0, 0, "");
			char data = '\0';
			pair<int,string> err = net_pack.send(i_sock, &data, sizeof(data), session_for(i_sock));
			if (err.first  > 0)
			{
				i_agent.set_state(AgentInfoRec::State::LINPACK_REQ);
				i_agent.start_timer();
			}
			else
			{
				report("error sending linpack request to agent:" + i_agent.get_hostname() + "$" + i_agent.get_work_dir() + " error:" + err.second,false);
			}
		}
		else if (cur_state == AgentInfoRec::State::LINPACK_RCV)
		{
			i_agent.set_state(AgentInfoRec::State::WAITING);
		}
		/*else if (cur_state == AgentInfoRec::State::COMPLETE)
		{
			i_agent.set_state(AgentInfoRec::State::WAITING);
		}*/
	}
 }

/**
 * @brief Get overdue runs over kill threshold.
 *
 * @param run_id Description.
 *
 * @return Description.
 */
RunManagerPanther::OverdueDecision RunManagerPanther::decide_overdue(double duration_min, double avg_min,
	int n_failures, int n_concurrent, bool agent_free, double giveup_minutes, double giveup_fac,
	double resched_fac, int max_n_failure, int max_concurrent, double min_avg_for_fac, bool quit_requested)
{
	OverdueDecision d;
	bool have_avg = (avg_min > min_avg_for_fac);
	bool over_minutes = (duration_min > giveup_minutes);
	bool over_fac = have_avg && (duration_min > avg_min * giveup_fac);
	if (quit_requested || over_minutes || over_fac)
	{
		d.why = quit_requested ? "quit file" : (over_minutes ? "giveup_minutes" : "giveup_fac");
		//this copy dies and that is one failure of the run.  if max_run_fail allows no more
		//attempts, the run is done; otherwise it goes back on the queue
		d.action = (n_failures + 1 >= max_n_failure) ? OverdueAction::KILL_ALL : OverdueAction::KILL_COPY;
		return d;
	}
	if (have_avg && (duration_min > avg_min * resched_fac) && agent_free && (n_concurrent < max_concurrent))
	{
		d.why = "resched_fac";
		d.action = OverdueAction::RESCHEDULE;
	}
	return d;
}


 vector<int> RunManagerPanther::get_overdue_runs_over_kill_threshold(int run_id)
 {
	 vector<int> sock_id_vec;
	 auto range_pair = active_runid_to_iterset_map.equal_range(run_id);


	 bool just_quit = false;
     int q = pest_utils::quit_file_found();
     if ((q == 1) || (q == 2) || (q == 4)) {
	     just_quit = true;
     }

	 double duration;
	 for (auto &i = range_pair.first; i != range_pair.second; ++i)
	 {
		 if (i->second->get_state() == AgentInfoRec::State::ACTIVE)
		 {
			 double avg_runtime = i->second->get_runtime_minute();
			 if (avg_runtime <= 0) avg_runtime = get_global_runtime_minute();;
			 if (avg_runtime <= 0) avg_runtime = 1.0E+10;
			 duration = i->second->get_duration_minute();
			 if ((just_quit) || (duration > overdue_giveup_minutes) ||
                     ((duration >= avg_runtime*overdue_giveup_fac) &&
                     (avg_runtime > MIN_AVGRUNMINS_FOR_KILL)))
			 {
				 sock_id_vec.push_back(i->second->get_socket_fd());
			 }
		 }
	 }
	 return sock_id_vec;
 }

/**
 * @brief All runs complete.
 *
 * @return Description.
 */
 bool RunManagerPanther::all_runs_complete()
 {
     int q = pest_utils::quit_file_found();
     if ((q == 1) || (q == 2) || (q == 4))
    {

        kill_all_active_runs();
        for (auto run_id : waiting_runs)
        {
            RunManagerAbstract::update_run_failed(run_id);
        }
        waiting_runs.clear();
        cout << endl << "'pest.stp' found, all remaining runs marked as fails. " << endl << endl;
        return true;
    }
	 // check for run in the waitng queue
	 if (!waiting_runs.empty())
	 {
		 return false;
	 }
	 // check for active runs
	 for (auto it_active = active_runid_to_iterset_map.begin(); it_active != active_runid_to_iterset_map.end(); ++it_active)
	 {
		 if (it_active->second->get_state() == AgentInfoRec::State::ACTIVE)
		 {
			 return false;
		 }
	 }
	 return true;
 }


/**
 * @brief Add agent.
 *
 * @param sock_id Description.
 *
 * @return Description.
 */
void RunManagerPanther::set_recv_timeout_secs(int secs)
{
	ScopedIdlePause idle_guard(*this);
	recv_timeout_secs = max(0, secs);
	for (auto& i : socket_to_iter_map)
		w_set_recv_timeout(i.first, recv_timeout_secs);
	for (auto& i : pending_handshakes)
		w_set_recv_timeout(i.first, recv_timeout_secs);
}

void RunManagerPanther::set_panther_secret(const string& secret)
{
	if (secret.empty())
	{
		hmac_on = false;
		return;
	}
	hmac_base_key = panther_auth::derive_base_key(secret);
	hmac_on = true;
	report("panther_secret set: every message to and from agents is hmac signed; agents without the same secret are rejected", true);
}

panther_auth::Session* RunManagerPanther::session_for(int sock)
{
	if (!hmac_on)
		return nullptr;
	auto it = socket_to_iter_map.find(sock);
	if (it == socket_to_iter_map.end())
		return &no_session;
	return &(it->second->get_session());
}

 list<AgentInfoRec>::iterator RunManagerPanther::add_agent(int sock_id)
 {
	 stringstream ss;
	 ss << "new connection from:" << w_getnameinfo_string(sock_id);
	 report(ss.str(), false);
	 FD_SET(sock_id, &master); // add to master set
	 if (sock_id > fdmax) { // keep track of the max
		 fdmax = sock_id;
	 }

	 //list<SlaveInfoRec>::iterator
	agent_info_set.push_back(AgentInfoRec(sock_id));
	list<AgentInfoRec>::iterator iter = std::prev(agent_info_set.end());
	socket_to_iter_map[sock_id] = iter;
	return iter;
 }

/**
 * @brief Get global runtime minute.
 *
 * @return Description.
 */
 double RunManagerPanther::get_global_runtime_minute() const
 {
	 double global_runtime = 0;
	 double temp = 0;
	 int count = 0;
	 for (auto &si : agent_info_set)
	 {
		 temp = si.get_runtime_minute();
		 if (temp > 0)
		 {
			 count++;
			 global_runtime += temp;
		 }
	 }
	 if (count == 0)
		 return 0.0;
	 return global_runtime / (double)count;
 }

/**
 * @brief Unschedule run.
 *
 * @param agent_info_iter Description.
 */
 void RunManagerPanther::unschedule_run(list<AgentInfoRec>::iterator agent_info_iter)
 {
	 int run_id = agent_info_iter->get_run_id();
	 auto range_pair = active_runid_to_iterset_map.equal_range(run_id);

	 for (auto iter = range_pair.first; iter != range_pair.second;)
	 {
		 if (iter->second == agent_info_iter)
		 {
			 iter = active_runid_to_iterset_map.erase(iter);
			 return;
		 }
		 else
		 {
			 ++iter;
		 }
	 }
 }

/**
 * @brief Get free agent list.
 *
 * @return Description.
 */
 list<list<AgentInfoRec>::iterator> RunManagerPanther::get_free_agent_list()
 {
	 list<list<AgentInfoRec>::iterator> iter_list;
	 list<AgentInfoRec>::iterator iter_b, iter_e;
	 stringstream ss;
	 for (iter_b = agent_info_set.begin(), iter_e = agent_info_set.end();
		 iter_b != iter_e; ++iter_b)
	 {
		 AgentInfoRec::State cur_state = iter_b->get_state();
		 /*ss.str("");
		 ss << iter_b->get_hostname() << ":" << iter_b->get_work_dir() << "," << iter_b->state_strings[static_cast<int>(cur_state)];
		 report(ss.str(), false);*/
		 
		 if (cur_state == AgentInfoRec::State::WAITING)
		 {
			 iter_list.push_back(iter_b);
		 }
	 }
	 return iter_list;
 }

/**
 * @brief Get agent stats.
 *
 * @return Description.
 */
 map<string, int> RunManagerPanther::get_agent_stats()
 {
	 map<string, int> stats_map;
	 list<AgentInfoRec>::iterator iter_b, iter_e;
	 int n_active = 0;
	 int n_waiting = 0;
	 int n_unavailable = 0;
	 for (iter_b = agent_info_set.begin(), iter_e = agent_info_set.end();
		 iter_b != iter_e; ++iter_b)
	 {
		 AgentInfoRec::State cur_state = iter_b->get_state();
		 if (cur_state == AgentInfoRec::State::WAITING)
		 {
			 ++n_waiting;
		 }
		 else if (cur_state == AgentInfoRec::State::ACTIVE)
		 {
			 ++n_active;
		 }
		 else
		 {
			 ++n_unavailable;
		 }
	 }
	 stats_map["wait"] = n_waiting;
	 stats_map["run"] = n_active;
	 stats_map["unavailable"] = n_unavailable;
	 stats_map["total"] = agent_info_set.size();
	 return stats_map;
 }

/**
 * @brief Get n unique failures.
 *
 * @return Description.
 */
 int RunManagerPanther::get_n_unique_failures()
 {
	 set<int> run_id_set;
	 for (const auto &i_fail : failure_map)
	 {
		 run_id_set.insert(i_fail.first);
	 }
	 return run_id_set.size();
 }

/**
 * @brief Get n responsive agents.
 *
 * @return Description.
 */
 int RunManagerPanther::get_n_responsive_agents()
 {
	 int n = 0;
	 for (const auto &i : agent_info_set)
	 {
		 if (i.get_failed_pings() < N_PINGS_UNRESPONSIVE) ++n;
	 }
	 return n;
 }


/**
 * @brief Update run failed.
 *
 * @param run_id Description.
 * @param socket_fd Description.
 */
 void RunManagerPanther::update_run_failed(int run_id, int socket_fd)
 {
	 RunManagerAbstract::update_run_failed(run_id);
	 failure_map.insert(make_pair(run_id, socket_fd));
	 list<AgentInfoRec>::iterator agent_info_iter = socket_to_iter_map.at(socket_fd);
	 agent_info_iter->add_failed_run();
	 agent_info_iter->add_failed_run_id(run_id);

	 // Tally by HOST, not by agent. Counted HERE because this is the one funnel every failure
	 // path goes through - the RUN_FAILED packet, the overdue kill, and kill_runs() all end up
	 // in this function, so nothing has to be remembered at each of those sites.
	 //
	 // Reported on every failure so the record file shows the running total at the moment it
	 // happened. A host quietly eating runs - bad node, full disk, missing model exe - reads as
	 // scattered single failures across several agents until they are added together.
	 const string host = agent_info_iter->get_hostname();
	 int n_host_fails = ++host_failure_count[host];
	 run_fail_hosts[run_id][host]++;
	 host_attempt_count[host]++;
	 stringstream hss;
	 hss << "run_id:" << run_id << " failed on host:" << host << " - " << n_host_fails
	     << (n_host_fails == 1 ? " failure" : " failures") << " on this host so far";
	 report(hss.str(), false);
 }

/**
 * @brief Update run failed.
 *
 * @param run_id Description.
 */
 void RunManagerPanther::update_run_failed(int run_id)
 {
	 // must call void RunManagerPANTHER::update_run_failed(int run_id, int socket_fd) instead
	 throw(PestError("Error: Unsupported function call  RunManagerPANTHER::update_run_failed(int run_id)"  ));
 }

/**
 * @brief Destructor for .
 */
RunManagerPanther::~RunManagerPanther(void)
{
	// Shut down idle agent management thread
	end_run_idle_async();

	//close sockets and cleanup
	int err;
	err = w_close(listener);
	FD_CLR(listener, &master);
	// this is needed to ensure that the first slave closes properly
	w_sleep(get_current_sleep_timeout_milliseconds(timeout_milliseconds));
	for (int i = 0; i <= fdmax; i++)
	{
		if (FD_ISSET(i, &master))
		{
			NetPackage netpack(NetPackage::PackType::TERMINATE, 0, 0,"");
			char data = '\0';
			netpack.send(i, &data, 0, session_for(i));
			err = w_close(i);
			FD_CLR(i, &master);
		}
	}
	w_cleanup();
    delete idle_thread;

}

RunManagerYAMRCondor::RunManagerYAMRCondor(const std::string & stor_filename,
	const std::string & port, std::ofstream & _f_rmr, int _max_n_failure,
	double overdue_reched_fac, double overdue_giveup_fac, double overdue_giveup_minutes, string _condor_submit_file): RunManagerPanther(stor_filename,
		port,_f_rmr,_max_n_failure,overdue_reched_fac,overdue_giveup_fac, overdue_giveup_minutes)
{
	submit_file = _condor_submit_file;
	parse_submit_file();
}

/**
 * @brief Run.
 */
void RunManagerYAMRCondor::run()
{
	int cluster = submit();
	cout << " on condor cluster " << cluster << endl;
	RunManagerPanther::run();
	cleanup(cluster);

}

/**
 * @brief Write submit file.
 */
void RunManagerYAMRCondor::write_submit_file()
{
	ofstream f_out("temp.sub");
	if (!f_out.good())
		throw runtime_error("error opening temp.sub for writing");
	for (auto &line : submit_lines)
		f_out << line << endl;
	int n_q = min(max_condor_queue, get_n_waiting_runs());
	cout << "queueing "  << n_q << " agents " ;
	f_out << "queue " << n_q << endl;

}

/**
 * @brief Get cluster.
 *
 * @return Description.
 */
int RunManagerYAMRCondor::get_cluster()
{
	string line, lower_line;
	int cluster = -999;
	string tag = "submitted to cluster";
	vector<string> tokens;

	//first check for err from condor_submit
	vector<string> err_lines;
	ifstream f_err("cs_temp.stderr");
	if (f_err.good())
	{
		while (getline(f_err, line))
		{
			err_lines.push_back(line);
		}

		if (err_lines.size() > 0)
		{
			stringstream ss;
			for (auto &l : err_lines)
				ss << l << endl;
			throw runtime_error("condor_submit issued error: " + ss.str());
		}
	}
	f_err.close();

	ifstream f_in("cs_temp.stdout");
	if (!f_in.good())
		throw runtime_error("error opening cs_temp.stdout to read cluster info from condor_submit");
	double temp;
	while (getline(f_in, line))
	{
		if (line.find(tag) != string::npos)
		{
			pest_utils::tokenize(pest_utils::strip_cp(line), tokens);
			try
			{
				pest_utils::convert_ip(tokens[tokens.size() - 1], temp);
				cluster = int(temp);
			}
			catch (exception &e)
			{
				throw runtime_error("error parsing '" + tokens[tokens.size() - 1] + "' to int on line: " + line);
			}
			break;
		}
	}
	f_in.close();
	if (cluster == -999)
	{
		throw runtime_error("cluster number not found in cs_temp.stdout");
	}
	return cluster;
}

/**
 * @brief Submit.
 *
 * @return Description.
 */
int RunManagerYAMRCondor::submit()
{
	write_submit_file();
	stringstream ss;
	system("condor_submit temp.sub 1>cs_temp.stdout 2>cs_temp.stderr");
	return get_cluster();
}

/**
 * @brief Cleanup.
 *
 * @param cluster Description.
 */
void RunManagerYAMRCondor::cleanup(int cluster)
{
	RunManagerPanther::close_agents();
	stringstream ss;
	ss << "condor_rm " << cluster << " 1>cr_temp.stdout 2>cr_temp.stderr";
	system(ss.str().c_str());
	w_sleep(1000);
	ss.str(string());
	ss << "condor_rm " << cluster << " -forcex 1>cr_temp.stdout 2>cr_temp.stderr";
	w_sleep(1000);
	system(ss.str().c_str());
	RunManagerPanther::close_agents();
	cout << "   all agents freed " << endl << endl;
}

/**
 * @brief Parse submit file.
 */
void RunManagerYAMRCondor::parse_submit_file()
{
	ifstream f_in(submit_file);
	if (!f_in.good())
		throw runtime_error("error opening submit file '" + submit_file + "' for reading");
	string line,lower_line,q_line;
	string q_tag = "queue";
	vector<string> tokens;
	while (getline(f_in, line))
	{
		pest_utils::strip_ip(line);
		//check if this line starts with 'queue'
		lower_line = pest_utils::lower_cp(line);
		if (lower_line.compare(0, q_tag.size(), q_tag) == 0)
		{
			q_line = line;
			pest_utils::tokenize(line, tokens);
		}
		else
			submit_lines.push_back(line);
	}
	f_in.close();
	if (tokens.size() == 0)
		throw runtime_error("'queue' line not found in submit file " + submit_file);
	else
	{
		try
		{
			if (tokens.size() < 2)
				throw runtime_error("no count found on line '" + q_line + "'");
			pest_utils::convert_ip(tokens[1], max_condor_queue);
		}
		catch (exception &e)
		{
			throw runtime_error("error converting 'queue' count from line '" + q_line + "' in submit file " + submit_file + " to int: " + e.what());
		}
	}
}

/**
 * @brief Run the scheduling loop for one time slice.
 *
 * The master is never blocked on a model run - the models execute on the workers and this
 * loop only polls sockets - so returning between slices costs nothing and gives the caller
 * a lock-free window to inspect state or cancel runs.
 */
RunManagerAbstract::RUN_SLICE_STATUS RunManagerPanther::run_slice(double max_seconds)
{
	run_scheduling_loop(RUN_UNTIL_COND::TIME, 0, max_seconds);
	return all_runs_complete() ? RUN_SLICE_STATUS::ALL_DONE : RUN_SLICE_STATUS::RUNNING;
}

/**
 * @brief Note that a run was killed for exceeding the overdue threshold.
 *
 * Records it against the batch and against every worker currently holding it, so a caller
 * can see which workers are running slow rather than just that something timed out.
 * Must be called before the kill, while the run is still scheduled.
 */
void RunManagerPanther::record_timed_out(int run_id)
{
	timed_out_runs.insert(run_id);
	auto range = active_runid_to_iterset_map.equal_range(run_id);
	for (auto i = range.first; i != range.second; ++i)
		i->second->add_timed_out_run_id(run_id);
}

/**
 * @brief Aggregate timings and counts for the batch in flight.
 */
PantherRunTimeStats RunManagerPanther::get_run_time_stats()
{
	PantherRunTimeStats stats;
	stats.global_avg_run_sec = get_global_runtime_minute() * 60.0;
	stats.n_completed = model_runs_done;
	stats.n_failed = model_runs_failed;
	stats.n_timed_out = model_runs_timed_out;
	stats.n_queued = (int)waiting_runs.size();

	set<int> running;
	for (auto& i : active_runid_to_iterset_map)
		running.insert(i.first);
	stats.n_running = (int)running.size();

	for (auto& agent : agent_info_set)
	{
		AgentInfoRec::State s = agent.get_state();
		if (s == AgentInfoRec::State::WAITING)
			stats.n_workers_waiting++;
		else if (s == AgentInfoRec::State::ACTIVE)
			stats.n_workers_active++;
		else
			stats.n_workers_unavailable++;
	}
	stats.n_workers_total = (int)agent_info_set.size();
	return stats;
}

/**
 * @brief State of the runs asked for.
 *
 * Current state wins over history: a run that timed out once and has been rescheduled
 * reports RUNNING, not TIMED_OUT.
 */
vector<PantherRunState> RunManagerPanther::get_run_states(const vector<int>& run_ids)
{
	vector<PantherRunState> states;
	set<int> queued(waiting_runs.begin(), waiting_runs.end());

	for (int run_id : run_ids)
	{
		PantherRunState st;
		st.run_id = run_id;
		st.n_failures = (int)failure_map.count(run_id);
		// partial results, if a worker has reported any for this run
		map<int, PartialInfo>::const_iterator pit = partial_info_map.find(run_id);
		if (pit != partial_info_map.end())
		{
			st.has_partial = true;
			st.n_obs_reported = pit->second.n_reported;
			st.n_obs_total = pit->second.n_total;
		}
		st.n_concurrent = get_n_concurrent(run_id);

		auto range = active_runid_to_iterset_map.equal_range(run_id);
		bool is_running = (range.first != range.second);
		if (is_running)
		{
			// report the first worker holding it; n_concurrent says how many there are
			auto agent = range.first->second;
			st.host = agent->get_hostname();
			st.work_dir = agent->get_work_dir();
			st.agent_socket = agent->get_socket_fd();
			st.elapsed_sec = agent->get_duration_sec();
		}

		if (is_running)
			st.status = PantherRunStatus::RUNNING;
		else if (queued.find(run_id) != queued.end())
			st.status = PantherRunStatus::QUEUED;
		else if (user_cancelled_runs.find(run_id) != user_cancelled_runs.end())
			st.status = PantherRunStatus::CANCELLED;
		else if (run_finished(run_id))
			st.status = PantherRunStatus::COMPLETED;
		else if (timed_out_runs.find(run_id) != timed_out_runs.end())
			st.status = PantherRunStatus::TIMED_OUT;
		else if (st.n_failures > 0)
			st.status = PantherRunStatus::FAILED;
		else
			st.status = PantherRunStatus::QUEUED;

		states.push_back(st);
	}
	return states;
}

/**
 * @brief State of every run in this batch.
 */
vector<PantherRunState> RunManagerPanther::get_run_states()
{
	vector<int> all_ids;
	int n = get_nruns();
	for (int i = 0; i < n; i++)
		all_ids.push_back(i);
	return get_run_states(all_ids);
}

/**
 * @brief State and per-session history of every connected worker.
 */
vector<PantherWorkerState> RunManagerPanther::get_worker_states()
{
	// Reads agent_info_set, which the idle thread adds to and erases from between batches.
	// Cheap to be right about: a reader that loses this race walks an erased list node.
	ScopedIdlePause idle_guard(*this);
	vector<PantherWorkerState> states;
	for (auto& agent : agent_info_set)
	{
		PantherWorkerState ws;
		ws.socket_fd = agent.get_socket_fd();
		ws.hostname = agent.get_hostname();
		ws.port = agent.get_port();
		ws.work_dir = agent.get_work_dir();
		int state_idx = (int)agent.get_state();
		if ((state_idx >= 0) && (state_idx < (int)agent.state_strings.size()))
			ws.state = agent.state_strings[state_idx];
		ws.current_run_id = agent.get_run_id();
		ws.current_elapsed_sec = (agent.get_state() == AgentInfoRec::State::ACTIVE) ? agent.get_duration_sec() : 0.0;
		ws.avg_runtime_sec = agent.get_runtime_sec();
		ws.linpack_sec = agent.get_linpack_time();
		ws.n_failed_pings = agent.get_failed_pings();
		ws.completed_runs = agent.get_completed_run_ids();
		ws.failed_runs = agent.get_failed_run_ids();
		ws.timed_out_runs = agent.get_timed_out_run_ids();
		states.push_back(ws);
	}
	return states;
}

/**
 * @brief Give up on runs that are in flight or still queued.
 *
 * Kills them on whatever workers hold them and remembers them, so schedule_runs() will not
 * put them back in the queue - without that the scheduler would simply restart them on the
 * next slice. Returns how many run_ids were acted on.
 */
int RunManagerPanther::cancel_runs(const vector<int>& run_ids)
{
	// kill_runs() reaches into the agent containers, so this needs the same handshake as
	// release_workers(). Note the guard is deliberately a no-op when the caller IS the idle
	// thread: listen() -> process_message() -> cancel_runs() is a real path (mid-run screening
	// abandons a run from there), and pausing from inside the idle thread would stall it.
	ScopedIdlePause idle_guard(*this);
	int n_cancelled = 0;
	for (int run_id : run_ids)
	{
		if (run_finished(run_id))
			continue;   // nothing to give up on
		user_cancelled_runs.insert(run_id);

		// drop it from the queue if it has not been dispatched yet
		for (auto it = waiting_runs.begin(); it != waiting_runs.end(); )
		{
			if (*it == run_id)
				it = waiting_runs.erase(it);
			else
				++it;
		}
		// and kill any worker currently running it
		if (active_runid_to_iterset_map.count(run_id) > 0)
			kill_runs(run_id, false, "cancelled by caller");

		stringstream ss;
		ss << " run_id:" << run_id << " cancelled by caller";
		report(ss.str(), false);
		n_cancelled++;
	}
	return n_cancelled;
}

int RunManagerPanther::release_workers(const vector<int>& worker_idxs)
{
	// Park the idle thread: this closes sockets and erases agents, which is exactly what
	// run_idle_async() is doing between batches. See ScopedIdlePause.
	ScopedIdlePause idle_guard(*this);

	// Resolve every index to a socket BEFORE releasing anything. close_agent() erases from
	// agent_info_set, so positional indices resolved as we go would slide onto the wrong
	// worker the moment the first one is released.
	vector<int> socks;
	if (worker_idxs.empty())
	{
		for (auto& agent : agent_info_set)
			socks.push_back(agent.get_socket_fd());
	}
	else
	{
		vector<int> ordered;   // same ordering get_worker_states() reports
		for (auto& agent : agent_info_set)
			ordered.push_back(agent.get_socket_fd());
		set<int> seen;
		for (int idx : worker_idxs)
		{
			if ((idx < 0) || (idx >= (int)ordered.size()))
				continue;      // out of range is skipped, not fatal: the caller learns from the count
			if (!seen.insert(idx).second)
				continue;      // the same index twice must not release two different workers
			socks.push_back(ordered[idx]);
		}
	}

	int n_released = 0;
	for (int i_sock : socks)
	{
		auto sock_iter = socket_to_iter_map.find(i_sock);
		if (sock_iter == socket_to_iter_map.end())
			continue;
		list<AgentInfoRec>::iterator agent_info_iter = sock_iter->second;
		int run_id = agent_info_iter->get_run_id();
		bool was_running = (agent_info_iter->get_state() == AgentInfoRec::State::ACTIVE);

		stringstream ss;
		ss << "releasing agent: " << agent_info_iter->get_hostname() << ":"
			<< agent_info_iter->get_port();
		if (was_running)
			ss << ", rescheduling its run_id:" << run_id;
		report(ss.str(), false);

		// Ask the agent to stop rather than just dropping the socket. An agent started with
		// panther_agent_restart_on_error treats a vanished master as an error and RECONNECTS
		// (PantherAgent::terminate_or_restart), so a bare close would hand back a worker that
		// immediately comes home again. TERMINATE is honoured both while idle and mid-run, and
		// mid-run it also stops the model thread instead of orphaning it.
		try
		{
			NetPackage netpack(NetPackage::PackType::TERMINATE, 0, 0, "");
			char data = '\0';
			netpack.send(i_sock, &data, 0, session_for(i_sock));
		}
		catch (...)
		{
			// A worker that has already gone away still counts as released - the point is that
			// it is no longer ours, and close_agent() below reschedules its run either way.
		}

		// close_agent() puts an ACTIVE run back on the FRONT of waiting_runs and records no
		// failure against it, which is exactly what release means: the machine goes, the work
		// does not.
		close_agent(i_sock);
		n_released++;
	}
	return n_released;
}
