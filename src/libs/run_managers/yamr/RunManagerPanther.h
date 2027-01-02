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
#ifndef RUNMANAGERPANTHER_H
#define RUNMANAGERPANTHER_H
#include "network_wrapper.h"
#include <string>
#include <set>
#include <map>
#include <deque>
#include <unordered_map>
#include <chrono>
#include <list>
#include <thread>
#include <algorithm>
#include "network_package.h"
#include "RunManagerAbstract.h"
#include "RunStorage.h"
#include "utilities.h"

class AgentInfoRec {
public:
	static const int UNKNOWN_ID = -9999;
	/// QUARANTINED: connected, pinged, reported - but never handed work again. Set when the
	/// agent's HOST is judged an outlier source of failures. Deliberately not a disconnect:
	/// closing the socket makes the agent reconnect and re-offend, and reads to a user like a
	/// network fault rather than a decision the master made.
	enum class State { NEW, CWD_REQ, CWD_RCV, NAMES_SENT, LINPACK_REQ, LINPACK_RCV, WAITING, ACTIVE, KILLED, KILLED_FAILED, COMPLETE, QUARANTINED};
	AgentInfoRec(int _socket_fd);
	std::vector<std::string> state_strings;
	int get_socket_fd() const;
	string get_hostname()const;
	string get_port()const;
	string get_socket_name()const;
	void set_socket_fd(int _socket_fd);
	int get_run_id() const;
	void set_run_id(int _run_id);
	/**
	 * @brief Whether this agent understands REQ_PARTIAL.
	 *
	 * Gated, and it has to be. An agent that does not recognise a message DURING A RUN does
	 * not ignore it - PantherAgent's in-run loop treats an unknown type as CORRUPT_MESG and
	 * terminates the run it is executing. So sending REQ_PARTIAL to an older agent would not
	 * "degrade to no partial results", it would KILL the run we were asking about.
	 *
	 * Announced by the agent in the free-text field of its READY message, which older masters
	 * already ignore and older agents simply never fill in - so a mixed fleet is safe in both
	 * directions without changing the handshake.
	 */
	bool get_supports_partial() const { return supports_partial; }
	void set_supports_partial(bool _flag) { supports_partial = _flag; }
	int get_group_id() const;
	void set_group_id(int _group_id);
	State get_state() const;
	void set_state(const State &_state);
	void set_state(const State &_state, int run_id, int group_id);
	void set_work_dir(const std::string & wkd);
	std::string get_work_dir() const;
	void start_timer();
	void end_run();
	void end_linpack();
	double get_runtime() const;
	double get_duration_sec() const;
	double get_duration_minute() const;
	double get_runtime_sec() const;
	double get_runtime_minute() const;
	double get_linpack_time() const;
	int add_failed_ping();
	int add_failed_run();
	int get_failed_runs() const { return failed_runs; }
	void set_ping(bool val);
	bool get_ping() const;
	int get_failed_pings() const;
	void reset_failed_pings();
	void reset_last_ping_time();
	void reset_runtime() { run_time = std::chrono::system_clock::duration::zero(); }
	int seconds_since_last_ping_time() const;

	// per-worker run history. failed_runs above is only a count; these record *which* runs
	// this worker finished, lost or ran past the overdue threshold, so a caller can tell a
	// consistently bad worker from an unlucky one
	void add_completed_run_id(int _run_id) { completed_run_ids.push_back(_run_id); }
	void add_failed_run_id(int _run_id) { failed_run_ids.push_back(_run_id); }
	void add_timed_out_run_id(int _run_id) { timed_out_run_ids.push_back(_run_id); }
	const std::vector<int>& get_completed_run_ids() const { return completed_run_ids; }
	const std::vector<int>& get_failed_run_ids() const { return failed_run_ids; }
	const std::vector<int>& get_timed_out_run_ids() const { return timed_out_run_ids; }

	~AgentInfoRec(){}
	/// this connection's hmac signing state - only used when panther_secret is set
	panther_auth::Session& get_session() { return session; }
private:
	panther_auth::Session session;
	bool supports_partial = false;
	int socket_fd;
	int run_id;
	int group_id;
	bool ping;
	int failed_pings;
	int failed_runs;
	std::vector<int> completed_run_ids;
	std::vector<int> failed_run_ids;
	std::vector<int> timed_out_run_ids;
	State state;
	std::chrono::system_clock::duration linpack_time;
	std::chrono::system_clock::duration run_time;
	std::chrono::system_clock::time_point start_time;
	std::chrono::system_clock::time_point last_ping_time;
	std::string work_dir;
	std::vector<string> name_info_vec;
public:
	class CompareTimes
	{
	public:
		CompareTimes() {}
		bool operator() (const AgentInfoRec &a, const AgentInfoRec &b);
	};
};


/// What a run is doing right now. TIMED_OUT means it ran past the overdue threshold and was
/// killed by the master; CANCELLED means a caller gave up on it via cancel_runs().
enum class PantherRunStatus { QUEUED, RUNNING, COMPLETED, FAILED, TIMED_OUT, CANCELLED };

/// A point-in-time view of one model run.
struct PantherRunState
{
	int run_id = -1;
	PantherRunStatus status = PantherRunStatus::QUEUED;
	std::string host;          ///< worker currently running it; empty unless RUNNING
	std::string work_dir;      ///< that worker's working directory
	int agent_socket = -1;     ///< -1 unless RUNNING
	double elapsed_sec = 0.0;  ///< how long it has been running on that worker
	int n_concurrent = 0;      ///< workers currently running this same run_id
	int n_failures = 0;        ///< failures accrued against this run_id so far
	/// Partial results reported by a worker for a run that is STILL GOING. Deliberately live
	/// state rather than a run-storage status: it is only meaningful while the process that
	/// produced it is running, and it correctly disappears on restart.
	bool has_partial = false;
	int n_obs_reported = 0;    ///< how many observations are real
	int n_obs_total = 0;       ///< out of how many
};

/// A point-in-time view of one worker, including what it has done so far this session.
struct PantherWorkerState
{
	int socket_fd = -1;
	std::string hostname, port, work_dir;
	std::string state;              ///< AgentInfoRec::State as text
	int current_run_id = -1;        ///< -1 when idle
	double current_elapsed_sec = 0.0;
	double avg_runtime_sec = 0.0;   ///< this worker's own average, not the global one
	double linpack_sec = 0.0;       ///< benchmark result, a rough speed proxy
	int n_failed_pings = 0;
	std::vector<int> completed_runs, failed_runs, timed_out_runs;
};

/// Aggregate timing and counts for the batch in flight.
struct PantherRunTimeStats
{
	double global_avg_run_sec = 0.0;
	int n_completed = 0, n_failed = 0, n_timed_out = 0;
	int n_queued = 0, n_running = 0;
	int n_workers_total = 0, n_workers_active = 0, n_workers_waiting = 0, n_workers_unavailable = 0;
};

class RunManagerPanther : public RunManagerAbstract
{
public:
	/* what to do about one copy of a run that an agent is working on, decided from the
	numbers alone so the rule can be table-tested without sockets.

	the giveup bound is per copy and unconditional: a copy past overdue_giveup_minutes, or past
	overdue_giveup_fac times the average once there is an average worth using, is killed whether
	or not other agents are idle.  that kill is one failure of the run; if it is the last failure
	max_run_fail allows, every copy of the run is killed and the run fails, otherwise the run is
	requeued.  the precautionary duplicate (overdue_resched_fac) only happens with an agent free,
	fewer copies than the concurrency limit, and an average above the floor.  before this the
	giveup kill needed an empty free-agent list (or max_run_fail 1), and with idle agents and a
	fast model a hung run held the batch for ever. */
	enum class OverdueAction { NONE, RESCHEDULE, KILL_COPY, KILL_ALL };
	struct OverdueDecision
	{
		OverdueAction action = OverdueAction::NONE;
		std::string why;
	};
	static OverdueDecision decide_overdue(double duration_min, double avg_min, int n_failures, int n_concurrent,
		bool agent_free, double giveup_minutes, double giveup_fac, double resched_fac, int max_n_failure,
		int max_concurrent, double min_avg_for_fac, bool quit_requested);

	/** the host screen, pulled out of quarantine_offending_hosts() so it can be tested without
	sockets.  agents is every connected agent's host and state, host_attempts is the runs each
	host has finished or failed, run_fail_hosts is, for each failed run, the hosts it failed on
	and how often, and quarantined is the hosts already out of service.  returns the hosts to
	quarantine now; empty when none. */
	struct QuarantineAgentView
	{
		std::string host;
		AgentInfoRec::State state;
	};
	struct QuarantineVerdict
	{
		std::string host;
		int fails = 0;
		int attempts = 0;
		double expected = 0.0;
		double z = 0.0;
	};
	static std::vector<QuarantineVerdict> decide_quarantine(const std::vector<QuarantineAgentView>& agents,
		const std::map<std::string, int>& host_attempts,
		const std::map<int, std::map<std::string, int>>& run_fail_hosts,
		const std::set<std::string>& quarantined, int max_failed_run_delta);
	/// whether an agent in this state gets pinged
	static bool pingable_state(AgentInfoRec::State state);
	/// what to do with a RUN_FINISHED, RUN_FAILED or PARTIAL_OBS, given the run id in it and
	/// the run id on the sending agent's record. a match is used. a mismatch is reported, and
	/// then ignored with panther_secret set or used as before without it
	enum class RunReportAction { USE, REPORT_AND_USE, REPORT_AND_IGNORE };
	static RunReportAction decide_run_report(int64_t reported_run_id, int sent_run_id, bool hmac_on);
	//a finished or failed report handled on the idle thread (between batches) is ignored: acting
	//on it reads and writes run storage, which shares one file stream with the caller reading
	//results back on the main thread. the run it describes was already settled for its batch
	static bool ignore_run_report_on_idle_thread(NetPackage::PackType type, bool on_idle_thread);

	RunManagerPanther(const std::string &stor_filename, const std::string &port, std::ofstream &_f_rmr, int _max_n_failure,
		double overdue_reched_fac, double overdue_giveup_fac, double overdue_giveup_minutes, bool _should_echo = true, const vector<string>& par_names=vector<string>(),
		const vector<string>& obs_names=vector<string>(),int _timeout_milliseconds=10,int _echo_interval_milliseconds=10,
		bool _persistent_workers=true, int _min_ping_internal_secs=60);

	/** @brief Live setters for the overdue-run policy.
	 *
	 * All three are consulted inside the scheduling loop every pass (see the duration tests in
	 * RunManagerPanther.cpp), so changing one mid-batch changes what the master does with the
	 * runs still in flight. That is the point: "this batch is dragging, give up sooner" is a
	 * decision you can only make once you can see it dragging.
	 *
	 * NOT touched here: max_concurrent_runs, which the constructor derives from the initial
	 * max_n_failure. Re-deriving it on a later change would silently resize the batch, which
	 * is not what a caller adjusting a retry limit is asking for.
	 */
	void set_overdue_resched_fac(double val) { overdue_reched_fac = val; }
	void set_overdue_giveup_fac(double val) { overdue_giveup_fac = val; }
	void set_overdue_giveup_minutes(double val) { overdue_giveup_minutes = val; }
	double get_overdue_resched_fac() const { return overdue_reched_fac; }
	double get_overdue_giveup_fac() const { return overdue_giveup_fac; }
	double get_overdue_giveup_minutes() const { return overdue_giveup_minutes; }

	virtual void initialize(const Parameters &model_pars, const Observations &obs, const std::string &_filename = std::string(""));
	virtual void initialize_restart(const std::string &_filename);
	virtual void reinitialize(const std::string &_filename = std::string(""));
	virtual void free_memory();
	virtual int add_run(const Parameters &model_pars, const std::string &info_txt="", double info_value=RunStorage::no_data);
	virtual int add_run(const std::vector<double> &model_pars, const std::string &info_txt="", double info_valuee=RunStorage::no_data);
	virtual int add_run(const Eigen::VectorXd &model_pars, const std::string &info_txt="", double info_valuee=RunStorage::no_data);
	virtual void update_run(int run_id, const Parameters &pars, const Observations &obs);
	virtual void run();
	virtual RunManagerAbstract::RUN_UNTIL_COND run_until(RUN_UNTIL_COND condition, int n_nops = 0, double sec = 0.0);
	~RunManagerPanther(void);
	int get_n_waiting_runs() { return waiting_runs.size(); }
	void close_agents();
	map<string, int> get_agent_stats();

	// ---- cooperative control surface -------------------------------------------------
	// The master never blocks on a model run - run() is a select() loop and the models
	// execute on the workers - so a caller can drive the batch in slices and query or
	// cancel in between, on the same thread and without locks.

	/// Start a batch: reset per-batch counters and get the workers ready. Call once before
	/// slicing. run_until() calls this for you.
	virtual void begin_batch();

	/// Run the scheduling loop for one slice, then hand control back so the caller can
	/// query, cancel or adjust. ALL_DONE means the batch is finished.
	virtual RUN_SLICE_STATUS run_slice(double max_seconds = 0.05);

	/// Finish a batch: drain outstanding file transfers, report, release workers.
	virtual void end_batch(RUN_UNTIL_COND terminate_reason = RUN_UNTIL_COND::NORMAL);

	/// Aggregate timings and counts for the batch in flight.
	PantherRunTimeStats get_run_time_stats();

	/// State of every run in this batch, or just the ones asked for.
	std::vector<PantherRunState> get_run_states();
	std::vector<PantherRunState> get_run_states(const std::vector<int>& run_ids);

	/// State and per-session history of every connected worker.
	std::vector<PantherWorkerState> get_worker_states();

	/// Give up on runs mid-flight. Kills them on whatever workers hold them and marks them
	/// so the scheduler will not put them back in the queue. Returns how many were killed.
	int cancel_runs(const std::vector<int>& run_ids);
	int cancel_run(int run_id) { return cancel_runs(std::vector<int>{ run_id }); }
	const std::set<int>& get_cancelled_run_ids() const { return user_cancelled_runs; }
	bool run_was_abandoned(int run_id) const override
	{ return user_cancelled_runs.find(run_id) != user_cancelled_runs.end(); }

	/// Hand workers back so their compute can go elsewhere. Indices address the same ordering
	/// get_worker_states() returns; an EMPTY vector means every connected worker. Returns how
	/// many were actually released.
	///
	/// A BUSY worker is released too, and its run goes back to the FRONT of the queue for
	/// another worker to pick up. The run is NOT failed, NOT cancelled, and nothing is charged
	/// against max_n_failure - releasing a worker is a statement about the machine, not a
	/// judgement on the run it happened to be holding. Contrast cancel_runs(), which is the
	/// judgement on the run and deliberately keeps it from being requeued.
	///
	/// Release is only meaningful while a batch is in flight; between batches there is nothing
	/// running to reschedule, but idle workers are still released.
	int release_workers(const std::vector<int>& worker_idxs);
	int release_worker(int worker_idx) { return release_workers(std::vector<int>{ worker_idx }); }

private:
	std::string port;
	static const int BACKLOG;
	static const int N_PINGS_UNRESPONSIVE;
	//static const int MIN_PING_INTERVAL_SECS;
	static const int MAX_PING_INTERVAL_SECS;
	static const int MAX_CONCURRENT_RUNS_LOWER_LIMIT;
	static const int IDLE_THREAD_SIGNAL_TIMEOUT_SECS;
    static const double MIN_AVGRUNMINS_FOR_KILL;
    //static const int MILLISECONDS_BETWEEN_ECHOS;
    //static const int TIMEOUT_MILLISECONDS;
    int echo_interval_milliseconds;
    int timeout_milliseconds;
	int min_ping_interval_secs;
	double overdue_reched_fac;
	double overdue_giveup_fac;
	double overdue_giveup_minutes;
	int max_concurrent_runs;
	int n_no_ops;  //number of consecutive times tcp/ip has looked for slave communciations and not found any
	int listener;
	int fdmax;
	int model_runs_done;
	int model_runs_failed;
	int model_runs_timed_out;
	long long bytes_transferred;
	int files_transferred;
	bool should_echo;
    std::chrono::system_clock::time_point last_echo_time;
	int nftx;
	fd_set master; // master file descriptor list
	list<AgentInfoRec> agent_info_set;
	map<int, list<AgentInfoRec>::iterator> socket_to_iter_map;
	multimap<int, list<AgentInfoRec>::iterator> active_runid_to_iterset_map;
	std::deque<int> waiting_runs;
	std::unordered_multimap<int, int> failure_map;
	/// Run failures per HOST, summed across every agent on it. Several agents normally share a
	/// machine, so a host that is failing everything looks like a handful of unrelated agent
	/// failures until they are added up - which is the point of counting by hostname rather
	/// than by agent or socket. Keyed by AgentInfoRec::get_hostname().
	std::unordered_map<std::string, int> host_failure_count;
	/// for each failed run, the hosts it failed on and how many times - what the host screen
	/// judges from
	std::map<int, std::map<std::string, int>> run_fail_hosts;
	/// runs finished or failed per host - the screen's denominator
	std::map<std::string, int> host_attempt_count;
	/// Hosts taken out of service this batch, and why - kept for the end-of-batch summary.
	std::map<std::string, std::string> quarantined_hosts;
	/// Failure delta before a host is judged an outlier; 0 disables the check entirely.
	int max_failed_run_delta = 0;
	std::set<int> user_cancelled_runs;   ///< runs a caller gave up on; never rescheduled
	std::set<int> timed_out_runs;        ///< runs killed for running past the overdue threshold
	std::chrono::system_clock::time_point batch_start_time;
	/// Live partial-result bookkeeping, by run_id. Lives here rather than in run storage
	/// because it describes a process that is still running - see update_run_partial().
	struct PartialInfo { int n_reported = 0; int n_total = 0; };
	std::map<int, PartialInfo> partial_info_map;
	RUN_UNTIL_COND run_scheduling_loop(RUN_UNTIL_COND condition, int max_no_ops, double max_time_sec);
public:
	/**
	 * @brief Ask the workers running these runs to report what they have so far.
	 *
	 * Asynchronous and advisory: the requests are sent and this returns. A worker answers when
	 * it can, or never - nothing blocks and no run is interrupted. Poll get_run_states() for
	 * has_partial.
	 *
	 * Only sent to agents that advertised support (AgentInfoRec::get_supports_partial()).
	 * That gate is not politeness: an older agent's in-run loop treats an unknown message as
	 * CORRUPT_MESG and terminates the run, so asking it would destroy the work we are asking
	 * about. Returns how many requests were actually sent.
	 */
	int request_partial_results(const std::vector<int>& run_ids) override;
	bool get_partial_info(int run_id, int& n_reported, int& n_total) const override;
private:
	/** handle the pest.stp values that are commands to a master that is already running, rather
	 * than requests to stop: 5 (ask every running agent for partial results) and 6 N (kill run N
	 * and give up on it). everything else, including the stop values, gets left alone for the
	 * callers that already deal with them.
	 *
	 * deletes the file once it acts. these are one-off commands and the scheduling loop checks
	 * every pass, so if we left the file there it would re-request partials several times a
	 * second for the rest of the batch, or keep re-killing a run we already gave up on.
	 *
	 * never throws - a bad command shouldnt take down a run that is otherwise fine.
	 */
	void process_quit_file_commands();

	void record_timed_out(int run_id);
	pest_utils::thread_flag terminate_idle_thread;
	pest_utils::thread_flag currently_idle;
	pest_utils::thread_flag idling;
	pest_utils::thread_flag idle_thread_finished;
	thread* idle_thread;
	map<string,ofstream*> open_file_trans_streams;
	map<int,string> open_file_socket_map;
	//pest_utils::thread_RAII* idle_thread_raii;
    bool persistent_workers;

	int schedule_run(int run_id, std::list<list<AgentInfoRec>::iterator> &free_agent_list, int n_responsive_agents);
	void unschedule_run(list<AgentInfoRec>::iterator agent_info_iter);
	void kill_run(list<AgentInfoRec>::iterator agent_info_iter, const std::string &reason="UNKNOWN");
	void kill_runs(int run_id, bool update_failure_map, const std::string &reason = "UNKNOWN");
	void kill_all_active_runs();
	void close_agent(int i_sock);
	void close_agent(list<AgentInfoRec>::iterator agent_info_iter);

	void run_idle_async();
	void start_run_idle_async();
	void end_run_idle_async();
	/// report_it=false for the short pauses taken by query/control calls: those can be polled
	/// in a loop, and a line per pause would bury the .rmr file in noise.
	void pause_idle(bool report_it = true);
	void resume_idle(bool report_it = true);

	/// Parks the idle thread for as long as this object lives.
	///
	/// BETWEEN batches run_idle_async() owns agent_info_set, socket_to_iter_map and
	/// active_runid_to_iterset_map - it calls init_agents(), listen() and ping(), and ping()
	/// closes agents outright. Nothing locks those containers; the only coordination in this
	/// class is the currently_idle/idling handshake, so anything that reads or writes them from
	/// another thread has to take it. Getting it wrong aborts the process rather than failing:
	/// the throw lands on the idle thread, whose handler rethrows, and an exception leaving a
	/// std::thread entry point is std::terminate().
	///
	/// Three cases where it must NOT pause, all of them silent bugs if missed:
	///   - no idle thread exists, so resuming would START one that was never meant to run;
	///   - the caller IS the idle thread (listen() -> process_message() -> cancel_runs()), so
	///     waiting for `idling` to clear would wait on a flag only this thread can clear;
	///   - the thread is already parked because a batch is in flight, so resuming would restart
	///     pings mid-schedule.
	class ScopedIdlePause
	{
	public:
		explicit ScopedIdlePause(RunManagerPanther& _rm) : rm(_rm), paused(false)
		{
			if ((rm.idle_thread != nullptr)
				&& (rm.idle_thread->get_id() != std::this_thread::get_id())
				&& rm.currently_idle.get())
			{
				rm.pause_idle(false);
				paused = true;
			}
		}
		~ScopedIdlePause() { if (paused) rm.resume_idle(false); }
		ScopedIdlePause(const ScopedIdlePause&) = delete;
		ScopedIdlePause& operator=(const ScopedIdlePause&) = delete;
	private:
		RunManagerPanther& rm;
		bool paused;
	};
    int get_current_sleep_timeout_milliseconds(const int org_timeout_milliseconds);

    std::ofstream &f_rmr;
	//on_idle_thread: true only when called from run_idle_async(), between batches, while the
	//caller may be reading run storage on the main thread
	bool listen(pest_utils::thread_flag* terminate = nullptr, bool on_idle_thread = false);
	bool process_model_run(int sock_id, NetPackage &net_pack);
	void process_message(int i, bool on_idle_thread = false);
	void schedule_runs();
	void init_agents(pest_utils::thread_flag* terminate = nullptr);
	list<AgentInfoRec>::iterator add_agent(int sock_id);
	//void erase_agent(int sock_id);
	bool ping(int i_sock);
	bool ping(pest_utils::thread_flag* terminate = nullptr);
	/// Judge whether any host is an outlier source of failures and quarantine it. Called from
	/// the scheduling loop, NOT from update_run_failed() - that runs while the caller holds an
	/// agent iterator, and quarantining walks the same container.
	void quarantine_offending_hosts();
	/// The end-of-batch summary of what was quarantined, or a line saying nothing was.
	void report_quarantine_summary();
	/// clear the host screen's tallies and quarantines at the start of a batch
	void reset_host_screen();
	void report(std::string message,bool to_cout);

public:
	/// Run failures per host, summed across every agent on that host. Empty until something
	/// fails. PANTHER only - the serial and external managers have no hosts to attribute to.
	const std::unordered_map<std::string, int>& get_host_failure_count() const
	{ return host_failure_count; }

	/// Hosts quarantined this run, mapped to the reason. Empty when none.
	const std::map<std::string, std::string>& get_quarantined_hosts() const
	{ return quarantined_hosts; }

	void set_max_failed_run_delta(int d) { max_failed_run_delta = d; }

	/// turns on hmac signing of every message (see panther_auth.h). an empty secret leaves it
	/// off. must be called before any agent connects - i.e. right after construction. throws
	/// if the secret is too short
	void set_panther_secret(const std::string& secret);
	bool get_hmac_on() const { return hmac_on; }

	/// panther_recv_timeout_secs: how long the master waits for the rest of a message an
	/// agent has started sending.  an agent whose host dies part way through a message
	/// leaves no closed connection behind, and without this the master waits for ever in
	/// recv() and the whole batch stops.  0 turns it off.  applied to every agent socket,
	/// including ones already connected
	void set_recv_timeout_secs(int secs);
	int get_recv_timeout_secs() const { return recv_timeout_secs; }

	/// panther_max_missed_pings: how many pings in a row an agent can leave unanswered before
	/// it is dropped and its run goes back in the queue.  a live agent answers pings even
	/// while its model runs, so this only catches a frozen or unreachable agent
	void set_max_missed_pings(int n) { max_missed_pings = std::max(1, n); }
	int get_max_missed_pings() const { return max_missed_pings; }

private:
	bool hmac_on = false;
	int recv_timeout_secs = 120;
	int max_missed_pings = 10;
	panther_auth::Key hmac_base_key{};
	// handed out for a socket with no agent record while signing is on: it is never active,
	// so NetPackage refuses the send rather than fall back to an unsigned message
	panther_auth::Session no_session;
	/// the session to sign with for this socket: nullptr when signing is off
	panther_auth::Session* session_for(int sock);
	/// the biggest message the master will take from an agent: 1.5x a full set of par and
	/// obs values plus the run time, plus the header, never less than a few file-transfer
	/// pieces. worked out each time since the names can change (da cycles)
	int64_t max_recv_bytes();
	/// true if a RUN_FINISHED, RUN_FAILED or PARTIAL_OBS is about the run this agent was
	/// sent. on a mismatch, writes it to the rmr file, then: panther_secret set - false, the
	/// message is ignored; no secret - true, the message is used as before
	bool accept_run_report(list<AgentInfoRec>::iterator agent_info_iter, NetPackage& net_pack);
	/// with panther_secret set, a new connection waits here until it has proved it holds the
	/// secret. the reply is read in the normal message loop as it arrives, so a connection
	/// that says nothing (a port scanner, say) only holds up itself, never the master
	struct PendingHandshake
	{
		panther_auth::MasterHandshake hs;
		std::chrono::steady_clock::time_point start;
		std::string peer;
	};
	std::map<int, PendingHandshake> pending_handshakes;
	/// how long a new connection gets to finish the handshake
	int handshake_timeout_ms = 10000;
	/// at most this many handshakes at once; past it new connections are turned away
	/// straight off, so a flood of connections can't use up the master's sockets
	size_t max_pending_handshakes = 100;
	void start_handshake(int sock);
	void continue_handshake(int sock);
	/// turns away any handshake that has run past handshake_timeout_ms
	void expire_handshakes();
	void reject_handshake(int sock, const std::string& why);
	/// process_message() threw on a message from this socket: report it and drop the agent
	/// (if process_message hasn't already) so its run goes back in the queue
	void handle_message_error(int i_sock, const std::string& what);
	
	/*string get_time_string();
	string get_time_string_short();*/
	void echo();
	vector<int> get_overdue_runs_over_kill_threshold(int run_id);
	//the overdue check used to run only on passes with no traffic; in a busy batch those are
	//rare, so it also runs on a clock
	std::chrono::steady_clock::time_point last_overdue_check;
	bool all_runs_complete();
	list<AgentInfoRec>::iterator get_active_run_iter(int socket);
	std::list<std::list<AgentInfoRec>::iterator> get_free_agent_list();
	double get_global_runtime_minute() const;
	int get_n_concurrent(int run_id);
	int get_n_unique_failures();
	int get_n_responsive_agents();
	virtual void update_run_failed(int run_id, int socket_fd);
	virtual void update_run_failed(int run_id);
	vector<string> par_names_to_check_worker;
	vector<string> obs_names_to_check_worker;
    pair<string,string> get_recv_filenames(NetPackage& net_pack, string host_name, string working_dir);
    map<string,string> org_new_master_fxt_map;
};

class RunManagerYAMRCondor : public RunManagerPanther
{
public:
	RunManagerYAMRCondor(const std::string &stor_filename, const std::string &port, std::ofstream &_f_rmr, int _max_n_failure,
		double overdue_reched_fac, double overdue_giveup_fac, double overdue_giveup_minutes, string _condor_submit_file);
	virtual void run();

private:
	int max_condor_queue;
	vector<string> submit_lines;
	void parse_submit_file();
	int get_cluster();
	string submit_file;
	void write_submit_file();
	int submit();
	void cleanup(int cluster);

};

#endif /* RUNMANAGERPANTHER_H */
