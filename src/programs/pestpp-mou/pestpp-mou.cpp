/**
 * @file pestpp-mou.cpp
 * @brief Implementation of pestpp-mou.
 */
// pestpp-mou.cpp : Defines the entry point for the console application.
// 

#include "RunManagerPanther.h" //needs to be first because it includes winsock2.h
//#include <vld.h> // Memory Leak Detection using "Visual Leak Detector"
#include <iostream>
#include <iomanip>
#include <fstream>
#include <algorithm>
#include "config_os.h"
#include "Pest.h"
#include "Transformable.h"
#include "Transformation.h"
#include "ParamTransformSeq.h"
#include "utilities.h"
#include "pest_error.h"
#include "ModelRunPP.h"
#include "FileManager.h"
#include "RunManagerSerial.h"
#include "OutputFileWriter.h"
#include "PantherAgent.h"
#include "Serialization.h"
#include "system_variables.h"
#include "pest_error.h"
#include "RestartController.h"
#include "PerformanceLog.h"
#include "debug.h"
#include "logger.h"
#include "Ensemble.h"
#include "MOEA.h"
#include "RunManagerExternal.h"


using namespace std;
using namespace pest_utils;


/**
 * @brief Main.
 *
 * @param argc Description.
 * @param argv Description.
 *
 * @return Description.
 */
int main(int argc, char* argv[])
{
	//the rec file, once it is known, so an error that stops the run is written there too
	string fatal_rec_file;
#ifndef _DEBUG
	try
	{
#endif
		//-v / --version: the version number alone on stdout, before any banner
		if (CmdLine::version_only(argc, argv))
			return 0;
		string version = PESTPP_VERSION;
		cout << endl << endl;
		cout << "             pestpp-mou: multi-objective optimization under uncertainty" << endl << endl;
		cout << "                   by the PEST++ development team" << endl;
		cout << endl;
        auto start = chrono::steady_clock::now();
        string start_string = get_time_string();
		CmdLine cmdline(argc, argv);
		// -v/--version has already printed the version; nothing else is set up
		if (cmdline.version_requested)
			return 0;

        if (quit_file_found())
        {
            cerr << "'pest.stp' found, please remove this file " << endl;
            return 1;
        }

		FileManager file_manager;
		string filename = cmdline.ctl_file_name;

		string pathname = ".";
		file_manager.initialize_path(get_filename_without_ext(filename), pathname);
		//jwhite - something weird is happening with the machine is busy and an existing
		//rns file is really large. so let's remove it explicitly and wait a few seconds before continuing...
		string rns_file = file_manager.build_filename("rns");
		int flag = remove(rns_file.c_str());

		if (cmdline.runmanagertype == CmdLine::RunManagerType::GENIE)
		{
			cerr << "genie run manager ('/g') not supported by pestpp-mou, please use panther instead" << endl;
			exit(1);
		}
		
		if (cmdline.runmanagertype == CmdLine::RunManagerType::PANTHER_WORKER)
		{
			// This is a PANTHER worker, start PEST++ as a PANTHER worker
			
			try
			{

				ofstream frec("panther_worker.rec");
				if (frec.bad())
					throw runtime_error("error opening 'panther_worker.rec'");
				cmdline.startup_report(frec,start_string);
				cmdline.startup_report(cout,start_string);
				PANTHERAgent yam_agent(frec);
				string ctl_file = "";
				try {
					
					// process traditional PEST control file
					ctl_file = file_manager.build_filename("pst");
					yam_agent.process_ctl_file(ctl_file);
					
				}
				catch (PestError e)
				{
                    frec << "Error processing control file: " << ctl_file << endl << endl;
                    frec << e.what() << endl << endl;
					cerr << "Error processing control file: " << ctl_file << endl << endl;
					cerr << e.what() << endl << endl;
					throw(e);
				}
				catch (...)
				{
					cerr << "Error processing control file" << endl;
					throw runtime_error("error processing control file");
				}

				yam_agent.start(cmdline.panther_host_name,cmdline.panther_port);

			}
			catch (PestError &perr)
			{
				cerr << perr.what();
				throw(perr);
			}
			
			cout << endl << "Work Done..." << endl;
			exit(0);
		}

		RestartController restart_ctl;

		//process restart and reuse jacobian directives

		bool restart_flag = false;
		bool save_restart_rec_header = true;

		debug_initialize(file_manager.build_filename("dbg"));

		if (cmdline.jac_restart)
		{
			throw runtime_error("/j option not supported by pestpp-mou");
		}
		else if (cmdline.restart)

		{
			throw runtime_error("/r option not supported by pestpp-mou");
		}
		else
		{
			restart_ctl.get_restart_option() = RestartController::RestartOption::NONE;
			file_manager.open_default_files();
		}

		ofstream &fout_rec = file_manager.rec_ofstream();
		fatal_rec_file = file_manager.build_filename("rec", true);
		PerformanceLog performance_log(file_manager.open_ofile_ext("log"));


		fout_rec << "              pestpp-mou: multi-objective optimization under uncertainty" << endl;
		fout_rec << "                         by the PEST++ development team" << endl << endl << endl;
		fout_rec << endl;
		cmdline.startup_report(cout,start_string);
		cmdline.startup_report(fout_rec,start_string);

		// create pest run and process control file to initialize it
		Pest pest_scenario;
		try {
			performance_log.log_event("starting to process control file");
			pest_scenario.process_ctl_file(file_manager.open_ifile_ext("pst"), file_manager.build_filename("pst"),fout_rec);
			file_manager.close_file("pst");
			performance_log.log_event("finished processing control file");
		}
		catch (exception &e)
		{
			cerr << "Error processing control file: " << filename << endl << endl;
			cerr << e.what() << endl << endl;
			fout_rec << "Error processing control file: " << filename << endl << endl;
			fout_rec << e.what() << endl << endl;

			throw(e);
		}
		pest_scenario.check_inputs(fout_rec);
		
		//Initialize OutputFileWriter to handle IO of supplementary files (.par, .par, .svd)
		//bool save_eign = pest_scenario.get_svd_info().eigwrite > 0;
		pest_scenario.get_pestpp_options_ptr()->set_iter_summary_flag(false);
		OutputFileWriter output_file_writer(file_manager, pest_scenario, restart_flag);
		output_file_writer.scenario_report(fout_rec,false);
		//output_file_writer.scenario_io_report(fout_rec);
		//ZAK: define mou scenario 
		if (pest_scenario.get_pestpp_options().get_ies_verbose_level() > 1)
		{
			output_file_writer.scenario_pargroup_report(fout_rec);
			output_file_writer.scenario_par_report(fout_rec);
			output_file_writer.scenario_obs_report(fout_rec);
		}

		pest_scenario.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::MOU, fout_rec);
		if (pest_scenario.get_pestpp_options().get_debug_parse_only())
		{
			cout << endl << endl << "DEBUG_PARSE_ONLY is true, exiting..." << endl << endl;
			exit(0);
		}

		RunManagerAbstract *run_manager_ptr;



		if (cmdline.runmanagertype == CmdLine::RunManagerType::PANTHER_MASTER)

		{
			if (pest_scenario.get_control_info().noptmax == 0)
			{
				cout << endl << endl << "WARNING: 'noptmax' = 0 but using parallel run mgr.  This prob isn't what you want to happen..." << endl << endl;
			}

			const ModelExecInfo &exi = pest_scenario.get_model_exec_info();
			run_manager_ptr = new RunManagerPanther(
				rns_file, cmdline.panther_port,

				file_manager.open_ofile_ext("rmr"),
				pest_scenario.get_pestpp_options().get_max_run_fail(),
				pest_scenario.get_pestpp_options().get_overdue_reched_fac(),
				pest_scenario.get_pestpp_options().get_overdue_giveup_fac(),
				pest_scenario.get_pestpp_options().get_overdue_giveup_minutes(),
				pest_scenario.get_pestpp_options().get_panther_echo(),
                vector<string>{}, vector<string>{},
                pest_scenario.get_pestpp_options().get_panther_timeout_milliseconds(),
                pest_scenario.get_pestpp_options().get_panther_echo_interval_milliseconds(),
                pest_scenario.get_pestpp_options().get_panther_persistent_workers(),
				pest_scenario.get_pestpp_options().get_panther_ping_interval_secs());
			// hmac signing of panther messages - a no-op when panther_secret is not set
			dynamic_cast<RunManagerPanther*>(run_manager_ptr)->set_panther_secret(pest_scenario.get_pestpp_options().get_panther_secret());
			dynamic_cast<RunManagerPanther*>(run_manager_ptr)->set_recv_timeout_secs(pest_scenario.get_pestpp_options().get_panther_recv_timeout_secs());
			dynamic_cast<RunManagerPanther*>(run_manager_ptr)->set_max_missed_pings(pest_scenario.get_pestpp_options().get_panther_max_missed_pings());
			// host failure screening is a master-side policy, so it is set here rather than threaded
			// through the constructor's already long parameter list
			dynamic_cast<RunManagerPanther*>(run_manager_ptr)->set_max_failed_run_delta(
			    pest_scenario.get_pestpp_options().get_panther_agent_max_failed_run_delta());
		}

		else if (cmdline.runmanagertype == CmdLine::RunManagerType::EXTERNAL)
		{
			const ModelExecInfo &exi = pest_scenario.get_model_exec_info();
			run_manager_ptr = new RunManagerExternal(exi.comline_vec,
			exi.tplfile_vec, exi.inpfile_vec,
		   exi.insfile_vec, exi.outfile_vec,
			rns_file);
		}
		else
		{
			performance_log.log_event("starting basic model IO error checking");
			cout << "checking model IO files...";
			pest_scenario.check_io(fout_rec);
			//pest_scenario.check_par_obs();
			performance_log.log_event("finished basic model IO error checking");
			cout << "done" << endl;
			const ModelExecInfo &exi = pest_scenario.get_model_exec_info();
			run_manager_ptr = new RunManagerSerial(exi.comline_vec,
				exi.tplfile_vec, exi.inpfile_vec, exi.insfile_vec, exi.outfile_vec,
				file_manager.build_filename("rns"), pathname,
				pest_scenario.get_pestpp_options().get_max_run_fail(),
				pest_scenario.get_pestpp_options().get_fill_tpl_zeros(),
				pest_scenario.get_pestpp_options().get_additional_ins_delimiters(),
				pest_scenario.get_pestpp_options().get_num_tpl_ins_threads(),
				pest_scenario.get_pestpp_options().get_tpl_force_decimal());
		}


		run_manager_ptr->set_save_all_runs(pest_scenario.get_pestpp_options().get_save_all_runs());

		const ParamTransformSeq &base_trans_seq = pest_scenario.get_base_par_tran_seq();
		ObjectiveFunc obj_func(&(pest_scenario.get_ctl_observations()), &(pest_scenario.get_ctl_observation_info()), &(pest_scenario.get_prior_info()));

		Parameters cur_ctl_parameters = pest_scenario.get_ctl_parameters();
		//Allocates Space for Run Manager.  This initializes the model parameter names and observations names.
		//Neither of these will change over the course of the simulation


		run_manager_ptr->initialize(base_trans_seq.ctl2model_cp(cur_ctl_parameters), pest_scenario.get_ctl_observations());
		
		MOEA moea(pest_scenario, file_manager,output_file_writer, &performance_log, run_manager_ptr);
		
		//ZAK: Initialize random generator here
		moea.initialize();
        int q = pest_utils::quit_file_found();
        if ((q == 1) || (q == 2))
        {
		    cout << "'pest.pst' found, quitting" << endl;
		    fout_rec << "'pest.pst' found, quitting" << endl;
        }
		else
        {
            if (q == 4) {
                cout << "...pest.stp found with '4'.  run mgr has returned control, removing file." << endl;
                fout_rec << "...pest.stp found with '4'.  run mgr has returned control, removing file." << endl;

                if (!pest_utils::try_remove_quit_file()) {
                    cout << "...error removing pest.stp file, bad times ahead..." << endl;
                    fout_rec << "...error removing pest.stp file, bad times ahead..." << endl;

                }
            }
            moea.iterate_to_solution();
        }

		moea.finalize();


		// clean up

		delete run_manager_ptr;
		cout << endl << endl << "pestpp-mou analysis complete..." << endl;
        fout_rec << endl << endl << "pestpp-mou analysis complete..." << endl;
        auto end = chrono::steady_clock::now();
        cout << "started at " << start_string << endl;
        cout << "finished at " << get_time_string() << endl;
        cout << "took " << setprecision(6) << (double)chrono::duration_cast<chrono::seconds>(end - start).count()/60.0 << " minutes" << endl;
        cout << flush;
        fout_rec << "started at " << start_string << endl;
        fout_rec << "finished at " << get_time_string() << endl;
        fout_rec << "took " << setprecision(6) << (double)chrono::duration_cast<chrono::seconds>(end - start).count()/60.0 << " minutes" << endl;
        if (pest_scenario.get_pestpp_options().get_save_all_runs())
        {
            string all_runs_file = file_manager.get_base_filename() + ".allruns.rns";
            RunStorage::print_persistent_summary(all_runs_file, cout);
            RunStorage::print_persistent_summary(all_runs_file, fout_rec);
        }
        fout_rec.close();
        return 0;
#ifndef _DEBUG
	}
	catch (exception &e)
	{
		pest_utils::report_fatal_error(fatal_rec_file, e.what());
		return 1;
	}
	catch (...)
	{
		pest_utils::report_fatal_error(fatal_rec_file, "unknown error");
		return 1;
	}
#endif
}
