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
 * @file SVDSolver.cpp
 * @brief Implementation of SVDSolver.
 */
#include "RunManagerPanther.h"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <map>
#include <algorithm>
#include <sstream>
#include "SVDSolver.h"
#include "RunManagerAbstract.h"
#include "QSqrtMatrix.h"
#include "eigen_tools.h"
#include "ObjectiveFunc.h"
#include "utilities.h"
#include "FileManager.h"
#include "TerminationController.h"
#include "ParamTransformSeq.h"
#include "Transformation.h"
#include "PriorInformation.h"
#include "Regularization.h"
#include "OutputFileWriter.h"
#include "debug.h"
#include "covariance.h"
#include "linear_analysis.h"
#include "Ensemble.h"
#include "EnsembleSmoother.h"


using namespace std;
using namespace pest_utils;
using namespace Eigen;

const string SVDSolver::svd_solver_type_name = "svd_base_par";


/**
 * @brief Set.
 *
 * @param _mu Description.
 * @param _phi_comp Description.
 */
void MuPoint::set(double _mu, const PhiComponets &_phi_comp)
{
	mu = max(numeric_limits<double>::min(), _mu);
	mu = min(numeric_limits<double>::max(), mu);
	phi_comp = _phi_comp;

}

/**
 * @brief F.
 *
 * @return Description.
 */
double MuPoint::f() const
{
	return phi_comp.meas - target_phi_meas;
}

/**
 * @brief Error frac.
 *
 * @return Description.
 */
double MuPoint::error_frac()
{
	return abs(error_percent());
}

/**
 * @brief Error percent.
 *
 * @return Description.
 */
double MuPoint::error_percent()
{
	// the target can legitimately be zero - a phimlim of 0 together with a fracphim of 0, or a
	// problem whose measurement phi is already zero - and dividing by it gave inf, or nan when
	// the measured phi was zero too.
	//
	// this is not only cosmetic. error_frac() is the convergence test in dynamic_weight_adj
	// ("error_frac() <= wftol"), and it is printed to the rec file by MuPoint::print(). inf
	// never satisfies the test, which at least fails loudly; nan compares false against
	// everything, so it never converges AND makes MuPoint::operator< - which is abs(f()) <
	// abs(rhs.f()) - meaningless, leaving the search to pick its fallback weight arbitrarily.
	//
	// a zero target with a zero phi is exact agreement, so 0. a zero target with any phi at all
	// is infinitely far off in relative terms, so the largest finite value: it keeps the sign,
	// never satisfies the tolerance, and every comparison downstream stays well ordered.
	const double diff = phi_comp.meas - target_phi_meas;
	if (target_phi_meas == 0.0)
	{
		if (diff == 0.0)
			return 0.0;
		return (diff > 0.0) ? numeric_limits<double>::max() : -numeric_limits<double>::max();
	}
	return diff / target_phi_meas;
}

/**
 * @brief Print.
 *
 * @param os Description.
 */
void MuPoint::print(ostream &os)
{
		//streamsize n = os.precision(numeric_limits<double>::digits10 + 1);
		streamsize n = os.precision(6);
		//os << "    recalculating regularization weight factor         :" << endl;
		os << "      updated regularization  weight factor            : " << mu << endl;
		os << "      FRACPHIM adjusted measurement objective function : " << phi_comp.meas << endl;
		os.precision(3);
		os << "      discrepancy                                      : " << abs(error_percent() * 100) << "%" << endl;
		os.precision(n);

}
/**
 * @brief Overloaded operator < operator.
 *
 * @param rhs Description.
 *
 * @return Description.
 */
bool MuPoint::operator< (const MuPoint &rhs) const
{
	return abs(f()) < abs(rhs.f());
}


SVDSolver::SVDSolver(Pest &_pest_scenario, FileManager &_file_manager, ObjectiveFunc *_obj_func,
	const ParamTransformSeq &_par_transform, Jacobian &_jacobian,
	OutputFileWriter &_output_file_writer,
	PerformanceLog *_performance_log, Covariance& _parcov,std::mt19937* _rand_gen_ptr, const string &_description, bool _phiredswh_flag, 
	bool _splitswh_flag, bool _save_next_jacobian)
	: pest_scenario(_pest_scenario), ctl_info(&_pest_scenario.get_control_info()), par_group_info_ptr(&_pest_scenario.get_base_group_info()),
	ctl_par_info_ptr(&_pest_scenario.get_ctl_parameter_info()), obs_info_ptr(&_pest_scenario.get_ctl_observation_info()), obj_func(_obj_func),
	file_manager(_file_manager), observations_ptr(&_pest_scenario.get_ctl_observations()), par_transform(_par_transform), phiredswh_flag(_phiredswh_flag),
	splitswh_flag(_splitswh_flag), save_next_jacobian(_save_next_jacobian), prior_info_ptr(_pest_scenario.get_prior_info_ptr()), jacobian(_jacobian),
	regul_scheme_ptr(_pest_scenario.get_regul_scheme_ptr()), output_file_writer(_output_file_writer), description(_description), best_lambda(20.0),
	performance_log(_performance_log),
	terminate_local_iteration(false), parcov(_parcov), rand_gen_ptr(_rand_gen_ptr)
{
	svd_package = new SVD_REDSVD();
	// pest_scenario.get_pestpp_options().get_glm_normal_form() / pest_scenario.get_pestpp_options().get_der_forgive() / svd_info / base_lambda_vec / lambda_scale_vec are now
	// read live from the options at point of use (see the getters below) instead of cached here.

}

/**
 * @brief Set svd package.
 *
 * @param _svd_pack Description.
 */
void SVDSolver::set_svd_package(PestppOptions::SVD_PACK _svd_pack)
{
	
	if (_svd_pack == PestppOptions::EIGEN){
		delete svd_package;
		svd_package = new SVD_EIGEN;
	}
	else if (_svd_pack == PestppOptions::BDCSVD)
	{
		delete svd_package;
		svd_package = new SVD_EIGEN(1000000, 1.0e-7, true);
	}
	else if (_svd_pack == PestppOptions::REDSVD)
	{
		delete svd_package;
		svd_package = new SVD_REDSVD;

	}

	svd_package->set_max_sing(pest_scenario.get_svd_info().maxsing);
	svd_package->set_eign_thres(pest_scenario.get_svd_info().eigthresh);
	svd_package->set_performance_log(performance_log);
}

/**
 * @brief Destructor for .
 */
SVDSolver::~SVDSolver(void)
{
	delete svd_package;
}


ModelRun SVDSolver::solve(RunManagerAbstract &run_manager, TerminationController &termination_ctl, int max_iter,
	ModelRun &cur_run, ModelRun &optimum_run, RestartController &restart_controller, bool calc_first_jacobian)
{
	ostream &os = file_manager.rec_ofstream();
	ostream &fout_restart = file_manager.get_ofstream("rst");
	ModelRun best_upgrade_run(cur_run);
	// Start Solution iterations
	bool save_nextjac = false;
	//string matrix_inv = (mat_inv == MAT_INV::Q12J) ? "\"Q 1/2 J\"" : "\"Jt Q J\"";
	terminate_local_iteration = false;

	bool calc_jacobian = calc_first_jacobian;

	if (restart_controller.get_restart_option() == RestartController::RestartOption::RESUME_NEW_ITERATION)
	{
		restart_controller.get_restart_option() = RestartController::RestartOption::NONE;
	}

	for (int iter_num = 1; iter_num <= max_iter && !terminate_local_iteration; ++iter_num)
	{
		//only processed when debugging is turned on
		int global_iter_num = termination_ctl.get_iteration_number() + 1;
		int nruns_start_iter = run_manager.get_total_runs();
		ostringstream tmp_str;

		debug_msg("========================================================================");
		debug_msg("Iteration Number");
		debug_print(global_iter_num);
		cout << endl << endl;
		os << endl;
		output_file_writer.iteration_report(cout, global_iter_num, run_manager.get_total_runs(), get_description(), svd_package->description);

		if (restart_controller.get_restart_option() == RestartController::RestartOption::NONE)
		{
			output_file_writer.iteration_report(os, global_iter_num, run_manager.get_total_runs(), get_description(), svd_package->description);
		}

		if (restart_controller.get_restart_option() != RestartController::RestartOption::RESUME_UPGRADE_RUNS)
		{
			//
			//Save information necessary for restart
			RestartController::write_start_iteration(fout_restart, this->get_solver_type(), iter_num, global_iter_num);
			// save state of termination controller
			termination_ctl.save_state(fout_restart);
			//write current parameters so we have a backup for restarting
			RestartController::write_start_parameters_updated(fout_restart, file_manager.build_filename("parb", false));
			output_file_writer.write_par(file_manager.open_ofile_ext("par"), best_upgrade_run.get_ctl_pars(), *(par_transform.get_offset_ptr()),
				*(par_transform.get_scale_ptr()));
			file_manager.close_file("par");
			RestartController::write_finish_parameters_updated(fout_restart, file_manager.build_filename("parb", false));

			// write header for SVD file
			output_file_writer.write_svd_iteration(global_iter_num);

			tmp_str << "beginning iteration " << global_iter_num;
			performance_log->log_event(tmp_str.str());
	
			if (!calc_jacobian)
			{
				calc_jacobian = true;
			}
			else
			{
				bool restart_runs = (restart_controller.get_restart_option() == RestartController::RestartOption::RESUME_JACOBIAN_RUNS);
				bool success = iteration_jac(run_manager, termination_ctl, best_upgrade_run, false, restart_runs);
				if (!success)
					return best_upgrade_run;
				if (restart_runs) restart_controller.get_restart_option() = RestartController::RestartOption::NONE;
			}
			if (global_iter_num == 1) 
			{
				stringstream filename;
				string complete_filename;
				
				// Write rei0
				filename << "rei" << 0;
				output_file_writer.write_rei(file_manager.open_ofile_ext(filename.str()), global_iter_num-1,
					*(best_upgrade_run.get_obj_func_ptr()->get_obs_ptr()),
					best_upgrade_run.get_obs(), *(best_upgrade_run.get_obj_func_ptr()),
					best_upgrade_run.get_ctl_pars());
				file_manager.close_file(filename.str());
				filename.str(""); // reset the stringstream
				// Write 0.par
				filename << 0 << ".par";
				output_file_writer.write_par(file_manager.open_ofile_ext(filename.str()), best_upgrade_run.get_ctl_pars(), *(par_transform.get_offset_ptr()),
					*(par_transform.get_scale_ptr()));
				file_manager.close_file(filename.str());
			}
			// Update Regularization weights if REG_FRAC is used
			ModelRun prev_run(best_upgrade_run);
			os << endl;
			// write out report for starting phi
			PhiData phi_data = obj_func->phi_report(best_upgrade_run.get_obs(), best_upgrade_run.get_ctl_pars(), *regul_scheme_ptr);
			output_file_writer.phi_report(os, termination_ctl.get_iteration_number() + 1, run_manager.get_total_runs(), phi_data, regul_scheme_ptr->get_weight());
			//print out number of zero terms in jacobian
			long jac_num_nonzero = jacobian.get_nonzero();
			long jac_num_total = jacobian.get_size();
			long jac_num_zero = jac_num_total - jac_num_nonzero;
			streamsize n_prec = os.precision(2);
			os << "  Number of terms in the jacobian equal to zero: " << jac_num_zero << " / " << jac_num_total
				<< " (" << double(jac_num_zero) / double(jac_num_total) * 100 << "%)" << endl << endl;
			os.precision(n_prec);
		}

		{
			const set<string> &failed_parameter_runs = jacobian.get_failed_parameter_names();
			if (!failed_parameter_runs.empty())
			{
				os << endl;
				jacobian.report_errors(os);
				os << endl;
				os.flush();
				// NOTE: this used to be exit(0) - a *success* status on a derivative
				// failure. Now a throw, so the caller decides; the executables report it
				// as an error, which is what it always was.
				if (!pest_scenario.get_pestpp_options().get_der_forgive())
					throw PestError("failed parameter runs during jacobian calculation and 'der_forgive' is false");
			}
		}

		cout << "  computing upgrade vectors... " << endl;
		cout.flush();

		// This must be located before the call to iteration_upgrd.  As iteration_upgrd will update the base run
		//observations when performing a restart
		ModelRun prev_run(best_upgrade_run);
		bool upgrade_start = (restart_controller.get_restart_option() == RestartController::RestartOption::RESUME_UPGRADE_RUNS);
		best_upgrade_run = iteration_upgrd(run_manager, termination_ctl, prev_run, upgrade_start);
        if ((global_iter_num == 2) && (pest_scenario.get_pestpp_options().get_glm_debug_high_2nd_iter_phi()))
        {
            Observations fake_obs(optimum_run.get_obs());
            for (auto& oname : fake_obs.get_keys())
            {
                fake_obs.update_rec(oname,1.0e+10);
            }
            best_upgrade_run.set_observations(fake_obs);
        }
		// reload best parameters and set flag to switch to central derivatives next iteration
		double prev_phi = prev_run.get_phi(*regul_scheme_ptr);
		double best_new_phi = best_upgrade_run.get_phi(*regul_scheme_ptr);

		double phi_ratio = best_new_phi / prev_phi;

		cout << endl << "  ...Lambda testing complete for iteration " << termination_ctl.get_iteration_number() + 1 << endl;
		cout << "    starting phi = " << prev_phi << ";  ending phi = " << best_new_phi <<
			"  (" << phi_ratio * 100 << "% of starting phi)" << endl;

		if (prev_phi != 0 && par_group_info_ptr->have_switch_derivative() && !phiredswh_flag &&
			termination_ctl.get_iteration_number() + 1 > ctl_info->noptswitch &&
			(prev_phi - best_new_phi) / prev_phi < ctl_info->phiredswh)
		{
			phiredswh_flag = true;
			os << endl << "      Switching to central derivatives:" << endl;
			cout << endl << "    Switching to central derivatives:" << endl;
		}

		else if (!splitswh_flag && phiredswh_flag && par_group_info_ptr->have_switch_derivative() && prev_phi != 0 &&
			ctl_info->splitswh > 0 && phi_ratio >= ctl_info->splitswh)
		{
			splitswh_flag = true;
			os << endl << "    Switching to split threshold derivatives" << endl << endl;
			cout << endl << "  Switching to split threshold derivatives" << endl << endl;
		}

		restart_controller.get_restart_option() = RestartController::RestartOption::NONE;

		int nruns_end_iter = run_manager.get_total_runs();
		os << endl;
		os << "  Model calls in iteration " << global_iter_num << ": " << nruns_end_iter - nruns_start_iter << endl;
		os << "  Total model calls at end of iteration " << global_iter_num << ": " << nruns_end_iter << endl;
		if (terminate_local_iteration)
		{
			break;
		}
		tmp_str.str("");
		tmp_str << "completed iteration " << global_iter_num;
		performance_log->log_event(tmp_str.str());
		// write files that get wrtten at the end of each iteration
		stringstream filename;
		string complete_filename;

		// rei file for this iteration
		filename << "rei" << global_iter_num;
		output_file_writer.write_rei(file_manager.open_ofile_ext(filename.str()), global_iter_num,
			*(best_upgrade_run.get_obj_func_ptr()->get_obs_ptr()),
			best_upgrade_run.get_obs(), *(best_upgrade_run.get_obj_func_ptr()),
			best_upgrade_run.get_ctl_pars());
		file_manager.close_file(filename.str());
		filename.str(""); // reset the stringstream
		filename << global_iter_num << ".par";
		output_file_writer.write_par(file_manager.open_ofile_ext(filename.str()), best_upgrade_run.get_ctl_pars(), *(par_transform.get_offset_ptr()),
			*(par_transform.get_scale_ptr()));
		file_manager.close_file(filename.str());
		if (save_nextjac) {
			if (description.find("base") != string::npos)
				output_file_writer.write_jco(true, "jco",jacobian);
			else
				output_file_writer.write_jco(false, "jco",jacobian);

			//jacobian.save();
		}
		if (!optimum_run.obs_valid() || ModelRun::cmp_lt(best_upgrade_run, optimum_run, *regul_scheme_ptr))
		{
			optimum_run.set_ctl_parameters(best_upgrade_run.get_ctl_pars());
			optimum_run.set_observations(best_upgrade_run.get_obs());
			// save new optimum parameters to .par file
			output_file_writer.write_par(file_manager.open_ofile_ext("bpa"), optimum_run.get_ctl_pars(), *(par_transform.get_offset_ptr()),
				*(par_transform.get_scale_ptr()));
			file_manager.close_file("bpa");
			// save new optimum residuals to .rei file
			output_file_writer.write_rei(file_manager.open_ofile_ext("rei"), global_iter_num,
				*(optimum_run.get_obj_func_ptr()->get_obs_ptr()),
				optimum_run.get_obs(), *(optimum_run.get_obj_func_ptr()),
				optimum_run.get_ctl_pars());
			file_manager.close_file("rei");
			if (description.find("base") != string::npos)
				output_file_writer.write_jco(true, "jco", jacobian);
			else
				output_file_writer.write_jco(false, "jco", jacobian);
			//jacobian.save();
			// jacobian calculated next iteration will be at the current parameters and
			// will be more accurate than the one caluculated at the begining of this iteration
			save_nextjac = true;
            // par file for this iteration
            output_file_writer.write_par(file_manager.open_ofile_ext("par"), best_upgrade_run.get_ctl_pars(), *(par_transform.get_offset_ptr()),
                                         *(par_transform.get_scale_ptr()));
            file_manager.close_file("par");
		}
		os << endl;
		iteration_update_and_report(os, prev_run, best_upgrade_run, termination_ctl, run_manager);
		irls_reweight(os, best_upgrade_run, global_iter_num);

		if (termination_ctl.check_last_iteration()){
			break;
		}
	}
	return best_upgrade_run;
}

VectorXd SVDSolver::calc_residual_corrections(const Jacobian &jacobian, const Parameters &del_numeric_pars,
	const vector<string> obs_name_vec)
{
	VectorXd del_residuals;
	if (del_numeric_pars.size() > 0)
	{
		vector<string>frz_par_name_vec = del_numeric_pars.get_keys();
		//remove the parameters for which the jaocbian could not be computed
		const set<string> &failed_jac_par_names = jacobian.get_failed_parameter_names();
		auto end_iter = remove_if(frz_par_name_vec.begin(), frz_par_name_vec.end(),
			[&failed_jac_par_names](string &str)->bool{return failed_jac_par_names.find(str) != failed_jac_par_names.end(); });
		frz_par_name_vec.resize(std::distance(frz_par_name_vec.begin(), end_iter));

		VectorXd frz_del_par_vec = del_numeric_pars.get_data_eigen_vec(frz_par_name_vec);

		MatrixXd jac_frz = jacobian.get_matrix(obs_name_vec, frz_par_name_vec);
		del_residuals = (jac_frz)*  frz_del_par_vec;
	}
	else
	{
		del_residuals = VectorXd::Zero(obs_name_vec.size());
	}
	return del_residuals;
}


Eigen::VectorXd SVDSolver::jacobi_scaling(const Eigen::VectorXd& jtqj_diag, const Eigen::VectorXd& rel_sen,
	double rel_sen_thresh, double ref_quantile, int& num_frozen)
{
	if (rel_sen.size() != jtqj_diag.size())
		throw runtime_error("SVDSolver::jacobi_scaling(): diag and relative sensitivity vectors differ in length");
	vector<double> pos_rel_sen;
	for (int i = 0; i < rel_sen.size(); i++)
		if ((rel_sen(i) > 0.0) && (jtqj_diag(i) > 0.0))
			pos_rel_sen.push_back(rel_sen(i));
	double ref_rel_sen = 0.0;
	if (!pos_rel_sen.empty())
	{
		size_t k = (size_t)(ref_quantile * (pos_rel_sen.size() - 1));
		nth_element(pos_rel_sen.begin(), pos_rel_sen.begin() + k, pos_rel_sen.end());
		ref_rel_sen = pos_rel_sen[k];
	}
	Eigen::VectorXd S_diag = Eigen::VectorXd::Zero(jtqj_diag.size());
	num_frozen = 0;
	for (int i = 0; i < jtqj_diag.size(); i++)
	{
		if ((jtqj_diag(i) > 0.0) && (rel_sen(i) >= rel_sen_thresh * ref_rel_sen))
			S_diag(i) = 1.0 / sqrt(jtqj_diag(i));
		else
			num_frozen++;
	}
	return S_diag;
}


void SVDSolver::calc_lambda_upgrade_vec_JtQJ(const Jacobian &jacobian, const QSqrtMatrix &Q_sqrt, const DynamicRegularization &regul,
	const Eigen::VectorXd &Residuals, const vector<string> &obs_name_vec,
	const Parameters &base_active_ctl_pars, const Parameters &prev_frozen_active_ctl_pars,
	double lambda, Parameters &active_ctl_upgrade_pars, Parameters &upgrade_active_ctl_del_pars,
	Parameters &grad_active_ctl_del_pars)
{
	Parameters base_numeric_pars = par_transform.active_ctl2numeric_cp(base_active_ctl_pars);
	//Create a set of Derivative Parameters which does not include the frozen Parameters
	Parameters pars_nf = base_active_ctl_pars;
	pars_nf.erase(prev_frozen_active_ctl_pars);
	//Transform these parameters to numeric parameters
	par_transform.active_ctl2numeric_ip(pars_nf);
	vector<string> numeric_par_names = pars_nf.get_keys();

	//get the dss map to zero out insen pars
	map<string, double> dss = pest_scenario.calc_par_dss(jacobian, par_transform);

	//Compute effect of frozen parameters on the residuals vector
	Parameters delta_freeze_pars = prev_frozen_active_ctl_pars;
	Parameters base_freeze_pars(base_active_ctl_pars, delta_freeze_pars.get_keys());
	par_transform.ctl2numeric_ip(delta_freeze_pars);
	par_transform.ctl2numeric_ip(base_freeze_pars);
	delta_freeze_pars -= base_freeze_pars;
	VectorXd del_residuals = calc_residual_corrections(jacobian, delta_freeze_pars, obs_name_vec);
	VectorXd corrected_residuals = Residuals + del_residuals;
	VectorXd Sigma;
	VectorXd Sigma_trunc;
	Eigen::SparseMatrix<double> U;
	Eigen::SparseMatrix<double> Vt;
	// the last boolean arguement is an instruction to compute the square weights
	Eigen::SparseMatrix<double> q_mat = Q_sqrt.get_sparse_matrix(obs_name_vec, regul, true);
	// removed this line when true added to end of the previous call to get_sparce_matrix
	//q_mat = (q_mat * q_mat).eval();
	Eigen::SparseMatrix<double> jac = jacobian.get_matrix(obs_name_vec, numeric_par_names);
	
	performance_log->log_event("forming JtQJ matrix");
	Eigen::SparseMatrix<double> JtQJ = jac.transpose() * q_mat * jac;
	
	Eigen::VectorXd upgrade_vec;
	stringstream info_str;
	//PestppOptions::GLMNormalForm mar_mat = pest_scenario.get_pestpp_options().get_glm_normal_form();
	if ((pest_scenario.get_pestpp_options().get_glm_normal_form() == PestppOptions::GLMNormalForm::DIAG) ||
		(pest_scenario.get_pestpp_options().get_glm_normal_form() == PestppOptions::GLMNormalForm::JACOBI))
	{
		
		Eigen::SparseMatrix<double> S;
		VectorXd S_diag;
		if (pest_scenario.get_pestpp_options().get_glm_normal_form() == PestppOptions::GLMNormalForm::DIAG)
		//Compute Scaling Matrix Sii
		{
			performance_log->log_event("commencing to scale JtQJ matrix- first SVD...");
			svd_package->solve_ip(JtQJ, Sigma, U, Vt, Sigma_trunc, 0.0);
			VectorXd Sigma_inv_sqrt = Sigma.array().inverse().sqrt();
			S = Vt.transpose() * Sigma_inv_sqrt.asDiagonal() * U.transpose();
			S_diag = S.diagonal();
		}
		else
		{
			//Jacobi column scaling: S = diag(1/sqrt(diag(JtQJ))) computed directly.  parameters with
			//a zero diagonal are held fixed (S = 0): a zero-sensitivity column carries no gradient, and
			//leaving it in the solve with S = 1 let it drift at round-off (4e-7 on the ten-par fixture).
			//parameters whose relative sensitivity is negligible this iteration are held fixed too,
			//otherwise their huge S produces steps that overflow on back-transformation.  relative
			//sensitivity is diag(JtQJ)_i * p_i^2 for untransformed pars and diag(JtQJ)_i for log pars
			//(already unitless), so parameters that are only small in absolute terms because of their
			//units are kept.  the threshold is relative to the 90th percentile of the nonzero relative
			//sensitivities, not the maximum: a few dominant parameters can exceed the rest by orders of
			//magnitude and would otherwise freeze most of a large parameter set.
			performance_log->log_event("computing Jacobi scaling directly from diag(JtQJ)");
			VectorXd jtqj_diag = JtQJ.diagonal();
			const double rel_sen_thresh = 1.0e-6;
			const double rel_sen_ref_quantile = 0.9;
			const ParameterInfo &pi = pest_scenario.get_ctl_parameter_info();
			VectorXd rel_sen(jtqj_diag.size());
			for (int i = 0; i < jtqj_diag.size(); i++)
			{
				double w = 1.0;
				const ParameterRec *prec = pi.get_parameter_rec_ptr(numeric_par_names[i]);
				if ((prec != nullptr) && (prec->tranform_type != ParameterRec::TRAN_TYPE::LOG))
				{
					double p = abs(pars_nf.get_rec(numeric_par_names[i]));
					if (p > 0.0)
						w = p * p;
				}
				rel_sen(i) = jtqj_diag(i) * w;
			}
			int num_frozen = 0;
			S_diag = jacobi_scaling(jtqj_diag, rel_sen, rel_sen_thresh, rel_sen_ref_quantile, num_frozen);
			if (num_frozen > 0)
			{
				stringstream ss;
				ss << "JACOBI: " << num_frozen << " parameters with zero or negligible relative sensitivity (below " << rel_sen_thresh
					<< " x its 90th percentile) held fixed for this upgrade";
				performance_log->log_event(ss.str());
			}
		}
		MatrixXd S_tmp = S_diag.asDiagonal();
		S = S_tmp.sparseView();
		
		stringstream info_str1;
		info_str1 << "S info: " << "rows = " << S.rows() << ": cols = " << S.cols() << ": size = " << S.size() << ": nonzeros = " << S.nonZeros();
		performance_log->log_event(info_str1.str());
		performance_log->log_event("JS");
		
		Eigen::SparseMatrix<double> JS = jac * S;
		if (pest_scenario.get_pestpp_options().get_glm_normal_form() == PestppOptions::GLMNormalForm::JACOBI)
		{
			//scaled Marquardt: the scaled matrix has a unit diagonal, so damp it with lambda * I.
			performance_log->log_event("JS.transpose() * q_mat * JS + lambda * I");
			Eigen::SparseMatrix<double> I(JS.cols(), JS.cols());
			I.setIdentity();
			JtQJ = JS.transpose() * q_mat * JS + lambda * I;
		}
		else
		{
			performance_log->log_event("JS.transpose() * q_mat * JS + lambda * S.transpose() * S");
			JtQJ = JS.transpose() * q_mat * JS + lambda * S.transpose() * S;
		}
		
		info_str.str("");
		info_str << "S info: " << "rows = " << S.rows() << ": cols = " << S.cols() << ": size = " << S.size() << ": nonzeros = " << S.nonZeros();
		performance_log->log_event(info_str.str());

		// Returns truncated Sigma, U and Vt arrays with small singular parameters trimed off
		performance_log->log_event("commencing SVD factorization of lambda-scaled JtQJ");
		svd_package->solve_ip(JtQJ, Sigma, U, Vt, Sigma_trunc);
		performance_log->log_event("SVD factorization complete");

		output_file_writer.write_svd(Sigma, Vt, lambda, prev_frozen_active_ctl_pars, Sigma_trunc);

		VectorXd Sigma_inv = Sigma.array().inverse();
		performance_log->log_event("commencing linear algebra multiplication to compute ugrade");

		info_str << "Vt info: " << "rows = " << Vt.rows() << ": cols = " << Vt.cols() << ": size = " << Vt.size() << ": nonzeros = " << Vt.nonZeros();
		performance_log->log_event(info_str.str());
		info_str.str("");
		info_str << "U info: " << "rows = " << U.rows() << ": cols = " << U.cols() << ": size = " << U.size() << ": nonzeros = " << U.nonZeros();
		performance_log->log_event(info_str.str());
		info_str.str("");
		info_str << "jac info: " << "rows = " << jac.rows() << ": cols = " << jac.cols() << ": size = " << jac.size() << ": nonzeros = " << jac.nonZeros();
		performance_log->log_event(info_str.str());
		
		upgrade_vec = S * (Vt.transpose() * (Sigma_inv.asDiagonal() * (U.transpose() * ((jac * S).transpose()* (q_mat  * (corrected_residuals))))));
		if (pest_scenario.get_pestpp_options().get_glm_normal_form() == PestppOptions::GLMNormalForm::JACOBI)
		{
			//weakly sensitive log-transformed pars can get scaled steps of hundreds of decades, which
			//overflow when back-transformed before the change limits are applied. shrink the whole
			//vector (direction preserved) so no log par moves more than max_log_step decades; the
			//usual change limits then act as for the other normal forms.
			const double max_log_step = 10.0;
			const ParameterInfo &pi = pest_scenario.get_ctl_parameter_info();
			double max_abs_log_step = 0.0;
			for (int i = 0; i < upgrade_vec.size(); i++)
			{
				const ParameterRec *prec = pi.get_parameter_rec_ptr(numeric_par_names[i]);
				if ((prec != nullptr) && (prec->tranform_type == ParameterRec::TRAN_TYPE::LOG))
					max_abs_log_step = max(max_abs_log_step, abs(upgrade_vec(i)));
			}
			if (max_abs_log_step > max_log_step)
			{
				stringstream ss;
				ss << "JACOBI: largest log-parameter step " << max_abs_log_step << " decades, scaling upgrade vector by " << max_log_step / max_abs_log_step;
				performance_log->log_event(ss.str());
				upgrade_vec *= max_log_step / max_abs_log_step;
			}
		}
		
	}
	else if ((pest_scenario.get_pestpp_options().get_glm_normal_form() == PestppOptions::GLMNormalForm::IDENT) ||
		(pest_scenario.get_pestpp_options().get_glm_normal_form() == PestppOptions::GLMNormalForm::PRIOR))
	{
		JtQJ = jac.transpose() * q_mat * jac;
		Eigen::VectorXd innovation = jac.transpose() * (q_mat * corrected_residuals);
		
		if (pest_scenario.get_pestpp_options().get_glm_normal_form() == PestppOptions::GLMNormalForm::IDENT)
		{
			//nothing to do here
		}
		
		else if (pest_scenario.get_pestpp_options().get_glm_normal_form() == PestppOptions::GLMNormalForm::PRIOR)
		{
			
			//work up the inverse prior par cov
			Covariance prior_inv = parcov.get(numeric_par_names);
			prior_inv.inv_ip();
			
			
			//form the regularized normal matrix: JtQJ + Cp^-1 + lambda I.  lambda goes on the
			//diagonal only (it was a matrix of ones times lambda+1, which coupled every par)
			Eigen::MatrixXd lamb = (Eigen::MatrixXd::Identity(JtQJ.rows(), JtQJ.cols()) * lambda);
			
			lamb = lamb + prior_inv.e_ptr()->toDense();
			for (int i = 0; i < numeric_par_names.size(); i++)
			{
				if (abs(dss[numeric_par_names[i]]) < 1.0e-6)
				{
					lamb.col(i).setZero();
					lamb.row(i).setZero();
				}
			}
			lamb = lamb + JtQJ.toDense();
			JtQJ = lamb.sparseView();

			//augment innovations with prior-scaled penalty
			Parameters initial_numeric_pars = par_transform.ctl2numeric_cp(pest_scenario.get_ctl_parameters());
			Eigen::VectorXd reg_innovation = *prior_inv.e_ptr() * (base_numeric_pars.get_data_eigen_vec(numeric_par_names) -
				initial_numeric_pars.get_data_eigen_vec(numeric_par_names));
			//the prior pulls p back toward p0, so its term is taken away: JtQr - Cp^-1 (p - p0)
			innovation = innovation - reg_innovation;
		}

		performance_log->log_event("commencing SVD factorization - using identity lambda scaling");
		svd_package->solve_ip(JtQJ, Sigma, U, Vt, Sigma_trunc);
		performance_log->log_event("SVD factorization complete");
		//Only add lambda to singular values above the threshhold.  the prior form already has
		//lambda in its normal matrix, so it is not added again here
		if (pest_scenario.get_pestpp_options().get_glm_normal_form() == PestppOptions::GLMNormalForm::IDENT)
			Sigma = Sigma.array() + lambda;
		output_file_writer.write_svd(Sigma, Vt, lambda, prev_frozen_active_ctl_pars, Sigma_trunc);
		VectorXd Sigma_inv = Sigma.array().inverse();

		performance_log->log_event("commencing linear algebra multiplication to compute ugrade");
		stringstream info_str;
		info_str << "Vt info: " << "rows = " << Vt.rows() << ": cols = " << Vt.cols() << ": size = " << Vt.size() << ": nonzeros = " << Vt.nonZeros();
		performance_log->log_event(info_str.str());
		info_str.str("");
		info_str << "U info: " << "rows = " << U.rows() << ": cols = " << U.cols() << ": size = " << U.size() << ": nonzeros = " << U.nonZeros();
		performance_log->log_event(info_str.str());
		info_str.str("");
		info_str << "jac info: " << "rows = " << jac.rows() << ": cols = " << jac.cols() << ": size = " << jac.size() << ": nonzeros = " << jac.nonZeros();
		performance_log->log_event(info_str.str());
		//upgrade_vec = Vt.transpose() * (Sigma_inv.asDiagonal() * (U.transpose() * (jac.transpose() * (q_mat  * corrected_residuals))));
		upgrade_vec = Vt.transpose() * (Sigma_inv.asDiagonal() * (U.transpose() * innovation));

	}
	else if (pest_scenario.get_pestpp_options().get_glm_normal_form() == PestppOptions::GLMNormalForm::HP)
	{
		performance_log->log_event("commencing HP-style scaling (PEST_HP logic) with robust guards");

		// Form the raw normal matrix and innovation (RHS)
		JtQJ = jac.transpose() * q_mat * jac;
		Eigen::VectorXd innovation = jac.transpose() * (q_mat * corrected_residuals);

		// Robust Calculation of Scaling Factors (SC)
		Eigen::VectorXd d = JtQJ.diagonal();
		Eigen::VectorXd SC = Eigen::VectorXd::Zero(d.size());
		int no_effect_count = 0;
		double sensitivity_threshold = 1.0e-30; 
		double sc_upper_bound = 1.0e8; 

		for (int i = 0; i < d.size(); ++i) {
			if (d(i) > sensitivity_threshold) {
				SC(i) = 1.0 / sqrt(d(i));
				if (SC(i) > sc_upper_bound) SC(i) = sc_upper_bound;
			} else {
				SC(i) = 0.0; // Freeze parameter
				no_effect_count++;
			}
		}

		if (no_effect_count > 0) {
			stringstream ss;
			ss << "Warning: " << no_effect_count << " parameters have zero sensitivity and are frozen this iteration.";
			performance_log->log_event(ss.str());
		}

		// Apply Scaling
		Eigen::DiagonalMatrix<double, Eigen::Dynamic> SC_mat(SC);
		JtQJ = SC_mat * JtQJ * SC_mat;
		innovation = SC.cwiseProduct(innovation);

		// Calculate Damping (rrtemp) and Apply to Diagonal
		double max_sc = SC.maxCoeff();
		double rrtemp = (max_sc > 0) ? (lambda / (max_sc * max_sc)) : 0.0;

		Eigen::VectorXd damping = SC.array().square() * rrtemp;
		for (int i = 0; i < JtQJ.rows(); ++i)
		{
			// Adding 1.0 (Standard HP) + damping + a tiny epsilon for Cholesky stability
			JtQJ.coeffRef(i, i) += damping(i) + 1e-12; 
		}

		// Factorization
		performance_log->log_event("commencing SVD factorization of HP-scaled JtQJ");
		svd_package->solve_ip(JtQJ, Sigma, U, Vt, Sigma_trunc);
		
		output_file_writer.write_svd(Sigma, Vt, lambda, prev_frozen_active_ctl_pars, Sigma_trunc);

		// Robust Sigma Inversion (Prevents NaNs/Infs in the upgrade vector)
		VectorXd Sigma_inv = Sigma;
		for (int i = 0; i < Sigma.size(); ++i)
		{
			// Guard against dividing by zero if the matrix is rank-deficient
			Sigma_inv(i) = (Sigma(i) > 1e-15) ? (1.0 / Sigma(i)) : 0.0;
		}

		// Compute final upgrade vector and unscale by SC
		// Note: If SC(i) was 0, upgrade_vec(i) will be 0, effectively freezing the parameter.
		upgrade_vec = SC_mat * (Vt.transpose() * (Sigma_inv.asDiagonal() * (U.transpose() * innovation)));
		
		performance_log->log_event("upgrade calculation complete");
	}
	else
		throw runtime_error("unrecognized marquardt scaling type");

	// scale the upgrade vector using the technique described in the PEST manual
	if (pest_scenario.get_pestpp_options().get_jac_scale())
	{
		double beta = 1.0;
		Eigen::VectorXd gama = jac * upgrade_vec;
		Eigen::SparseMatrix<double> Q_mat_tmp = Q_sqrt.get_sparse_matrix(obs_name_vec, regul);
		Eigen::SparseMatrix<double> Q_diag = get_diag_matrix(Q_mat_tmp);
		Q_diag = (Q_diag * Q_diag).eval();
		double top = corrected_residuals.transpose() * Q_diag * gama;
		double bot = gama.transpose() * Q_diag * gama;
		if (bot != 0)
		{
			beta = top / bot;
		}
		if ((isnormal(beta)) && (beta > 0.0) && (beta < 1.0))
			upgrade_vec *= beta;
	}


	Eigen::VectorXd grad_vec;
	grad_vec = -2.0 * (jac.transpose() * (q_mat * Residuals));
	performance_log->log_event("linear algebra multiplication to compute ugrade complete");

	//tranfer newly computed components of the upgrade vector to upgrade.svd_uvec
	upgrade_active_ctl_del_pars.clear();
	grad_active_ctl_del_pars.clear();

	string *name_ptr;
	auto it_nf_end = pars_nf.end();
	for (size_t i = 0; i < numeric_par_names.size(); ++i)
	{
		name_ptr = &(numeric_par_names[i]);
		upgrade_active_ctl_del_pars[*name_ptr] = upgrade_vec(i);
		grad_active_ctl_del_pars[*name_ptr] = grad_vec(i);
		auto it_nf = pars_nf.find(*name_ptr);
		if (it_nf != it_nf_end)
		{
			it_nf->second += upgrade_vec(i);
		}
	}
	// Transform upgrade_pars back to derivative parameters
	active_ctl_upgrade_pars = par_transform.numeric2active_ctl_cp(pars_nf);
	Parameters tmp_pars(base_numeric_pars);
	par_transform.del_numeric_2_del_active_ctl_ip(upgrade_active_ctl_del_pars, tmp_pars);
	tmp_pars = base_numeric_pars;
	par_transform.del_numeric_2_del_active_ctl_ip(grad_active_ctl_del_pars, tmp_pars);

	//tranfere previously frozen componets of the ugrade vector to upgrade.svd_uvec
	for (auto &ipar : prev_frozen_active_ctl_pars)
	{
		active_ctl_upgrade_pars[ipar.first] = ipar.second;
	}
}





void SVDSolver::calc_upgrade_vec(double i_lambda, Parameters &prev_frozen_active_ctl_pars, QSqrtMatrix &Q_sqrt,
	const DynamicRegularization &regul, VectorXd &residuals_vec, vector<string> &obs_names_vec,
	const Parameters &base_run_active_ctl_pars, Parameters &upgrade_active_ctl_pars,
	Pest::LimitType &limit_type)
{
	stringstream ss;
	Parameters upgrade_ctl_del_pars;
	Parameters grad_ctl_del_pars;
	int num_upgrade_out_grad_in;
	Parameters new_frozen_active_ctl_pars;

	upgrade_active_ctl_pars.clear();
	// define a function type for upgrade methods
	
	performance_log->log_event("commencing calculation of upgrade vector");
	calc_lambda_upgrade_vec_JtQJ(jacobian, Q_sqrt, regul, residuals_vec, obs_names_vec,
		base_run_active_ctl_pars, prev_frozen_active_ctl_pars, i_lambda, upgrade_active_ctl_pars, upgrade_ctl_del_pars,
		grad_ctl_del_pars);
	if (upgrade_active_ctl_pars.get_notnormal_keys().size() > 0)
	{
		stringstream ss;
        ss << "not normal floating point in upgrade pars :" << endl;
        for (auto &n : upgrade_active_ctl_pars.get_notnormal_keys())
			ss << n << ',';

        ss << "(this usually happens when the SVD truncation is too aggressive)" << endl;
        ss << "(try increasing eigthresh)" << endl << endl;

        file_manager.rec_ofstream() << ss.str();

        cout << ss.str();
		throw runtime_error(ss.str());

	}
	performance_log->log_event("commencing check of parameter bounds");
	num_upgrade_out_grad_in = check_bnd_par(new_frozen_active_ctl_pars, base_run_active_ctl_pars, upgrade_active_ctl_pars, grad_ctl_del_pars,true,true);
	prev_frozen_active_ctl_pars.insert(new_frozen_active_ctl_pars.begin(), new_frozen_active_ctl_pars.end());


	performance_log->log_event("limiting out of bounds pars");
	Parameters notfrozen_upgrade_active_ctl_pars = upgrade_active_ctl_pars;
	notfrozen_upgrade_active_ctl_pars.erase(prev_frozen_active_ctl_pars.get_keys());
	pair<string,double> ctl_info = pest_scenario.enforce_par_limits(performance_log, notfrozen_upgrade_active_ctl_pars, base_run_active_ctl_pars, true, true);
	ss << "change limit/bound enforcement for lambda " << i_lambda << ": " << ctl_info.first << ", scaling factor: " << ctl_info.second;
	performance_log->log_event(ss.str());
	if (ctl_info.second < 0.01)
	{
		file_manager.rec_ofstream() << "WARNING: change limit/bound enforcement for lambda " << i_lambda << "resulted in less than 1% original upgrade vector length" << endl;
		cout << "WARNING: change limit/bound enforcement for lambda " << i_lambda << "resulted in less than 1% original upgrade vector length, see rec file for details" << endl;
		file_manager.rec_ofstream() << ss.str() << endl;
	}
	upgrade_active_ctl_pars = notfrozen_upgrade_active_ctl_pars;
	for (const auto& p : prev_frozen_active_ctl_pars)
		upgrade_active_ctl_pars[p.first] = p.second;

	performance_log->log_event("checking for denormal floating point values");
	if (upgrade_active_ctl_pars.get_notnormal_keys().size() > 0)
	{
		stringstream ss;
		for (auto &n : upgrade_active_ctl_pars.get_notnormal_keys())
			ss << n << ',';
		string message = "not normal floating point in upgrade pars after applying limits: " + ss.str();
		file_manager.rec_ofstream() << message << endl;
		cout << message;
		throw runtime_error(message);

	}
}

void SVDSolver::test_upgrade_to_find_freeze_pars(double i_lambda, Parameters &prev_frozen_active_ctl_pars, QSqrtMatrix &Q_sqrt,
		const DynamicRegularization &regul, VectorXd &residuals_vec, vector<string> &obs_names_vec,
		const Parameters &base_run_active_ctl_pars, Parameters &upgrade_active_ctl_pars)
{

	Parameters upgrade_ctl_del_pars;
	Parameters grad_ctl_del_pars;
	int num_upgrade_out_grad_in;
	Parameters new_frozen_active_ctl_pars;

	
	upgrade_active_ctl_pars.clear();
	

	performance_log->log_event("commencing calculation of upgrade vector");
	
	calc_lambda_upgrade_vec_JtQJ(jacobian, Q_sqrt, regul, residuals_vec, obs_names_vec,
		base_run_active_ctl_pars, prev_frozen_active_ctl_pars, i_lambda, upgrade_active_ctl_pars, upgrade_ctl_del_pars,
		grad_ctl_del_pars);

	performance_log->log_event("commencing check of parameter bounds and gradients");

	//get parameters who are at their bounds and heading out - these are the ones to freeze
	num_upgrade_out_grad_in = check_bnd_par(new_frozen_active_ctl_pars, base_run_active_ctl_pars, upgrade_active_ctl_pars, 
		grad_ctl_del_pars,false,false);
	prev_frozen_active_ctl_pars.insert(new_frozen_active_ctl_pars.begin(), new_frozen_active_ctl_pars.end());
	if (new_frozen_active_ctl_pars.size() == upgrade_active_ctl_pars.size())
		throw runtime_error("SVDSolver::test_upgrade_to_find_freeze_pars() error: all parameters at/near bounds and heading out - cannot continue");

}


/**
 * @brief Compute jacobian.
 *
 * @param run_manager Description.
 * @param termination_ctl Description.
 * @param cur_run Description.
 * @param restart_runs Description.
 *
 * @return Description.
 */
	ModelRun SVDSolver::compute_jacobian(RunManagerAbstract &run_manager, TerminationController &termination_ctl, ModelRun &cur_run, bool restart_runs)
	{
		ostream &os = file_manager.rec_ofstream();
		ostream &fout_restart = file_manager.get_ofstream("rst");
		ModelRun best_upgrade_run(cur_run);
		// Start Solution iterations
		terminate_local_iteration = false;

		RestartController::write_start_iteration(fout_restart, this->get_solver_type(), -9999, -9999);

		//write current parameters so we have a backup for restarting
		RestartController::write_start_parameters_updated(fout_restart, file_manager.build_filename("par", false));
		output_file_writer.write_par(file_manager.open_ofile_ext("par"), best_upgrade_run.get_ctl_pars(), *(par_transform.get_offset_ptr()),
			*(par_transform.get_scale_ptr()));
		file_manager.close_file("par");
		RestartController::write_finish_parameters_updated(fout_restart, file_manager.build_filename("par", false));

		cout << "COMPUTING JACOBIAN:" << endl << endl;
		os << "COMPUTING JACOBIAN:" << endl << endl;
		os << "    Model calls so far : " << run_manager.get_total_runs() << endl << endl << endl;
		iteration_jac(run_manager, termination_ctl, best_upgrade_run, false, restart_runs);

		//write final parameters for restarting
		output_file_writer.write_par(file_manager.open_ofile_ext("par"), best_upgrade_run.get_ctl_pars(), *(par_transform.get_offset_ptr()),
			*(par_transform.get_scale_ptr()));
		file_manager.close_file("par");
		return best_upgrade_run;
	}


ModelRun SVDSolver::iteration_reuse_jac(RunManagerAbstract &run_manager, TerminationController &termination_ctl, ModelRun &base_run,
	bool rerun_base, const string &jco_filename, const string &res_filename)
{
	ModelRun new_base_run(base_run);
	ostream &os = file_manager.rec_ofstream();

	vector<string> numeric_parname_vec = par_transform.ctl2numeric_cp(new_base_run.get_ctl_pars()).get_keys();


	string jac_filename = jco_filename;
	if (jco_filename.empty()) jac_filename = file_manager.build_filename("jcb");
	cout << "  reading previously computed jacobian:  " << jac_filename << endl;
	file_manager.get_ofstream("rec") << "  reading previously computed jacobian:  " << jac_filename << endl;
	jacobian.read(jac_filename);
	
	Parameters pars = pest_scenario.get_ctl_parameters();
	par_transform.ctl2numeric_ip(pars);

	// check for adj pars missing from jco
	vector<string> vnames = jacobian.parameter_list();;
	set<string> snames(vnames.begin(), vnames.end());
	vector<string> missing;
	vnames = pars.get_keys();
	for (auto jname : vnames)
	{
		if (snames.find(jname) == snames.end())
			missing.push_back(jname);
	}
	if (missing.size() > 0)
	{
		os << "ERROR: the following adjustable parameters were not found in the jacobian:" << endl;
		for (auto m : missing)
			os << m << endl;
		cout << "ERROR: jacobian missing adjustable parameters - see rec file for listing" << endl;
		throw runtime_error("ERROR: jacobian missing adjustable parameters - see rec file for listing");
 	}
	
	//check for obs missing from jco
	snames.clear();
	vnames = jacobian.observation_list(); 
	snames.insert(vnames.begin(),vnames.end());
	//vnames = pest_scenario.get_prior_info().get_keys();
	//set<string> pi_names(vnames.begin(), vnames.end());
	vnames = pest_scenario.get_ctl_ordered_obs_names();
	for (auto jname : vnames)
	{
		if (snames.find(jname) == snames.end())
			missing.push_back(jname);
	}
	
	if (missing.size() > 0)
	{
		os << "ERROR: the following observations were not found in the jacobian:" << endl;
		for (auto m : missing)
			os << m << endl;
		cout << "ERROR: jacobian missing observations - see rec file for listing" << endl;
		throw runtime_error("ERROR: jacobian missing observations - see rec file for listing");
	}
	vnames = pest_scenario.get_prior_info().get_keys();
	for (auto jname : vnames)
	{
		if (snames.find(jname) == snames.end())
			missing.push_back(jname);
	}

	if (missing.size() > 0)
	{
		os << "ERROR: the following prior info eqs were not found in the jacobian:" << endl;
		for (auto m : missing)
			os << m << endl;
		cout << "ERROR: jacobian missing prior info eqs - see rec file for listing" << endl;
		throw runtime_error("ERROR: jacobian missing prior info eqs - see rec file for listing");
	}

	//now check for extra columns in the jco
	snames.clear();
	vnames = pars.get_keys();
	snames.insert(vnames.begin(), vnames.end());
	vector<string> extra;
	vnames = jacobian.parameter_list();
	for (auto pname : vnames)
	{
		if (snames.find(pname) == snames.end())
			extra.push_back(pname);
	}
	if (extra.size() > 0)
	{
		os << "WARNING: the following jacobian parameters are not adjustable, dropping..." << endl;
		for (auto e : extra)
			os << e << endl;
		cout << "WARNING: jacobian has extra columns, dropping - see rec file for listing" << endl;
		snames.clear();
		snames.insert(extra.begin(), extra.end());
		jacobian.remove_cols(snames);
	}

	//and check for unneeded pi eqs
	extra.clear();
	snames.clear();
	vnames = pest_scenario.get_prior_info().get_keys();
	snames.insert(vnames.begin(), vnames.end());
	vnames = pest_scenario.get_ctl_ordered_obs_names();
	set<string> osnames(vnames.begin(), vnames.end());
	vnames = jacobian.observation_list();
	for (auto name : vnames)
	{
		if (osnames.find(name) == osnames.end())
		{
			if (snames.find(name) == snames.end())
			{
				extra.push_back(name);
			}
		}
	}
	if (extra.size() > 0)
	{
		os << "ERROR: the following jacobian prior info eqs are not in the control file..." << endl;
		for (auto e : extra)
			os << e << endl;
		cout << "ERROR: jacobian has prior info eqs are not in the control file - see rec file for listing" << endl;
		snames.clear();
		snames.insert(extra.begin(), extra.end());
		//throw runtime_error("ERROR: jacobian has prior info eqs are not in the control file - see rec file for listing");
		jacobian.remove_rows(snames);
	}
	
	jacobian.set_base_numeric_pars(pars);
	
	
	if (!res_filename.empty())
	{
		stringstream message;

		message << "  reading  residual file " << res_filename << " for hot-start...";
		cout << message.str();
		file_manager.rec_ofstream() << message.str();

		Observations temp_obs = new_base_run.get_obs_template();
		string rfile = res_filename;
		read_res(rfile, temp_obs);
		Parameters temp_pars = new_base_run.get_ctl_pars();
		new_base_run.update_ctl(temp_pars, temp_obs);
		run_manager.set_init_sim(temp_obs.get_data_vec(run_manager.get_obs_name_vec()));
		rerun_base = false;
		//message.clear();
		//message << "done" << endl;
		cout << "done" << endl;
		file_manager.rec_ofstream() << "done" << endl;
	}

	if (rerun_base)
	{
		cout << endl << endl;
		cout << "  running the model once with the current parameters... " << endl;
		run_manager.reinitialize(file_manager.build_filename("rnr"));
		int run_id = run_manager.add_run(par_transform.ctl2model_cp(new_base_run.get_ctl_pars()));
		run_manager.run();
		Parameters tmp_pars;
		Observations tmp_obs;
		bool success = run_manager.get_run(run_id, tmp_pars, tmp_obs);
		if (!success)
		{
			throw(PestError("Error: Base parameter run failed.  Can not continue."));
		}

		//Update parameters and observations for base run
		par_transform.model2ctl_ip(tmp_pars);
		new_base_run.update_ctl(tmp_pars, tmp_obs);

		//if at least one parameter in jacobian par names is in the base run, then update the jacobian pars and obs
		bool found = false;
		for (auto &par : tmp_pars)
		{
			auto i = find(jacobian.parameter_list().begin(), jacobian.parameter_list().end(), par.first);

			if (i != jacobian.parameter_list().end())
			{
				found = true;
				break;
			}
		}

		if (found)
		{
			jacobian.set_base_numeric_pars(par_transform.ctl2numeric_cp(new_base_run.get_ctl_pars()));
			jacobian.set_base_sim_obs(new_base_run.get_obs());
		}


	}

	//jacobian.save("jcb");
	output_file_writer.write_jco(true, "jcb", jacobian);

	// sen file for this iteration
	output_file_writer.append_sen(file_manager.sen_ofstream(), termination_ctl.get_iteration_number() + 1,
		jacobian, *(new_base_run.get_obj_func_ptr()), get_parameter_group_info(), *regul_scheme_ptr, false, par_transform);
	cout << endl;
	return new_base_run;
}

/**
 * @brief Iteration jac.
 *
 * @param run_manager Description.
 * @param termination_ctl Description.
 * @param base_run Description.
 * @param calc_init_obs Description.
 * @param restart_runs Description.
 *
 * @return Description.
 */
/** See the declaration. The setup below is lifted from iteration_upgrd()'s prologue so the two
 *  agree on what a candidate for a lambda means - same weight matrix, same residual sign, same
 *  frozen set, same limits. */
Parameters SVDSolver::compute_upgrade(double lambda, ModelRun& base_run, Pest::LimitType& limit_type)
{
	// non-zero-weight observations, then the prior-information equations - the order the
	// residual vector and the weight matrix are both built against
	vector<string> obs_names_vec;
	for (const auto& o : base_run.get_obs_template().get_keys())
		if (base_run.get_obj_func_ptr()->get_obs_info_ptr()->get_weight(o) > 0.0)
			obs_names_vec.push_back(o);
	{
		vector<string> prior_info_names = prior_info_ptr->get_keys();
		obs_names_vec.insert(obs_names_vec.end(), prior_info_names.begin(), prior_info_names.end());
	}

	// parameters whose jacobian column could not be computed start out frozen - there is no
	// derivative to move them along
	auto& failed_jac_pars_names = jacobian.get_failed_parameter_names();
	Parameters frozen_active_ctl_pars = base_run.get_ctl_pars().get_subset(
		failed_jac_pars_names.begin(), failed_jac_pars_names.end());

	QSqrtMatrix Q_sqrt(obs_info_ptr, prior_info_ptr);
	VectorXd residuals_vec = -1.0 * stlvec_2_eigenvec(base_run.get_residuals_vec(obs_names_vec));
	Parameters base_run_active_ctl_par = par_transform.ctl2active_ctl_cp(base_run.get_ctl_pars());

	// grow the frozen set the way the solver does before it trusts a lambda: parameters that
	// this step would push past a bound are held rather than allowed to leave the feasible box
	Parameters tmp_new_par;
	test_upgrade_to_find_freeze_pars(lambda, frozen_active_ctl_pars, Q_sqrt, *regul_scheme_ptr,
		residuals_vec, obs_names_vec, base_run_active_ctl_par, tmp_new_par);

	Parameters upgrade_active_ctl_pars;
	calc_upgrade_vec(lambda, frozen_active_ctl_pars, Q_sqrt, *regul_scheme_ptr, residuals_vec,
		obs_names_vec, base_run_active_ctl_par, upgrade_active_ctl_pars, limit_type);

	// hand back CTL space: active-ctl omits the frozen and fixed parameters, so a caller
	// diffing it against par_vector() would see holes that are not really holes
	Parameters upgrade_ctl_pars = base_run.get_ctl_pars();
	par_transform.active_ctl2ctl_ip(upgrade_active_ctl_pars);
	for (const auto& p : upgrade_active_ctl_pars)
		upgrade_ctl_pars.update_rec(p.first, p.second);
	return upgrade_ctl_pars;
}

bool SVDSolver::iteration_jac(RunManagerAbstract &run_manager, TerminationController &termination_ctl, ModelRun &base_run, bool calc_init_obs, bool restart_runs)
{
	// the in-tree composition of the three stages below - see jacobian_prepare()
	jacobian_prepare(run_manager, base_run, calc_init_obs, restart_runs);
	jacobian_run(run_manager);
	return jacobian_process(run_manager, termination_ctl, base_run);
}

/** Build the Jacobian runs and QUEUE them with the run manager, without running them.
 *
 * Returns how many runs are outstanding. Split out of iteration_jac() so a caller can own the
 * Jacobian batch the way the API already owns the ensemble batches: queue, run it however it
 * likes - a different run manager, a subset, its own scheduling - then harvest. The in-tree
 * loop composes the same three calls in the same order, so there is one code path, not two.
 */
int SVDSolver::jacobian_prepare(RunManagerAbstract &run_manager, ModelRun &base_run, bool calc_init_obs, bool restart_runs)
{
	ostream &fout_restart = file_manager.get_ofstream("rst");
	set<string> out_ofbound_pars;
	vector<string> numeric_parname_vec = par_transform.ctl2numeric_cp(base_run.get_ctl_pars()).get_keys();

	if (!restart_runs)
	{

		// Calculate Jacobian
		if (!base_run.obs_valid() || calc_init_obs == true) {
			calc_init_obs = true;
		}
		cout << "  calculating jacobian... " << endl;
		performance_log->log_event("commencing to build jacobian parameter sets");
		jacobian.build_runs(base_run, numeric_parname_vec, par_transform,
			*par_group_info_ptr, *ctl_par_info_ptr, run_manager, out_ofbound_pars,
			phiredswh_flag, calc_init_obs);

	}
	else
    {
        cout << "  restarting jacobian runs... " << endl;
	    map<string,vector<int>> par_run_map = run_manager.get_run_info_map();
        map<string,vector<int>> clean_par_run_map;
        string cur_par_name;
        for (auto& entry : par_run_map)
        {
            cur_par_name = entry.first.substr(9,entry.first.size());
            clean_par_run_map[cur_par_name] = entry.second;
        }
        par_run_map.clear();
	    vector<int> failed = run_manager.get_outstanding_run_ids();
        cout << "  " << failed.size() << " runs left to complete..." << endl;
        jacobian.set_par_run_map(clean_par_run_map);
	    cout << endl;
    }
    RestartController::write_jac_runs_built(fout_restart);
	return run_manager.get_nruns();
}

/** Run the queued Jacobian batch. The in-tree composition; a caller owning run management can
 *  drive the run manager itself instead and go straight to jacobian_process(). */
void SVDSolver::jacobian_run(RunManagerAbstract &run_manager)
{
	performance_log->log_event("jacobian parameter sets built, commencing model runs");
	jacobian.make_runs(run_manager);
}

/** Harvest the completed runs into the Jacobian, write the jco and sen output, and bring the
 *  base run up to date with what the model actually returned. */
bool SVDSolver::jacobian_process(RunManagerAbstract &run_manager, TerminationController &termination_ctl, ModelRun &base_run)
{
	performance_log->log_event("jacobian runs complete, processing runs");
	jacobian.process_runs(par_transform,
		*par_group_info_ptr, run_manager, *prior_info_ptr, splitswh_flag,
		pest_scenario.get_pestpp_options().get_glm_debug_der_fail());
	performance_log->log_event("processing jacobian runs complete");

	performance_log->log_event("saving jacobian and sen files");
	
	output_file_writer.write_jco(true,"jcb", jacobian);

	//Update parameters and observations for base run
	{
		Parameters tmp_pars;
		Observations tmp_obs;
		bool success = run_manager.get_run(0, tmp_pars, tmp_obs);
		par_transform.model2ctl_ip(tmp_pars);
		base_run.update_ctl(tmp_pars, tmp_obs);
	}
	// sen file for this iteration
	try
	{


		output_file_writer.append_sen(file_manager.sen_ofstream(), termination_ctl.get_iteration_number() + 1, jacobian,
			*(base_run.get_obj_func_ptr()), get_parameter_group_info(), *regul_scheme_ptr, false, par_transform);
	}
	catch (...)
	{
		file_manager.rec_ofstream() << "error saving sensitivities, continuing..." << endl;

	}
	return true;
}

/**
 * @brief Iteration upgrd.
 *
 * @param run_manager Description.
 * @param termination_ctl Description.
 * @param base_run Description.
 * @param restart_runs Description.
 *
 * @return Description.
 */
ModelRun SVDSolver::iteration_upgrd(RunManagerAbstract &run_manager, TerminationController &termination_ctl, ModelRun &base_run, bool restart_runs)
{
	// per-call copy read live from the options; the HP-lambda path below rewrites/resizes it,
	// so scoping it here (was a member) means each iteration starts fresh from the options
	// instead of the previous iteration's destructively-resized leftovers.
	std::vector<double> lambda_scale_vec = pest_scenario.get_pestpp_options().get_lambda_scale_vec();
	ostream &os = file_manager.rec_ofstream();
	ostream &fout_restart = file_manager.get_ofstream("rst");
	int num_success_calc = 0;
	int num_lamb_runs = 0;
	if (restart_runs)
	{
		run_manager.initialize_restart(file_manager.build_filename("rnu"));
		num_success_calc = 1; //I guess...
		{
			Parameters tmp_pars;
			Observations tmp_obs;
			bool success = run_manager.get_run(0, tmp_pars, tmp_obs);
			if (!success)
			{
				throw(PestError("Error: Cannot retrieve the base run to compute upgrade vectors."));
			}
			par_transform.model2ctl_ip(tmp_pars);
			base_run.update_ctl(tmp_pars, tmp_obs);
		}
		// the rnu file holds the base run (id 0), the lambda runs, then any glm_iter_mc
		// realisation runs.  only the lambda runs have a frozen parameter set in the fpr file
		num_lamb_runs = 1;
		{
			ifstream& fin = file_manager.open_ifile_ext("fpr");
			string line;
			while (getline(fin, line))
				if (line.find("frozen_parameter_set_end") == 0)
					++num_lamb_runs;
			file_manager.close_file("fpr");
		}
	}
	else
	{
		if (jacobian.get_base_numeric_par_names().size() == 0)
			throw runtime_error("SVDSolver::iteration_upgrd() error: no parameter runs in jacobian, cannot continue");
		vector<string> obs_names_vec;
		Observations obs = base_run.get_obs();
		for (auto &o : base_run.get_obs_template().get_keys())
		{
			if (base_run.get_obj_func_ptr()->get_obs_info_ptr()->get_weight(o) > 0.0)
				obs_names_vec.push_back(o);
		}

		//Freeze Parameter for which the jacobian could not be calculated
		auto &failed_jac_pars_names = jacobian.get_failed_parameter_names();
		auto  failed_jac_pars = base_run.get_ctl_pars().get_subset(failed_jac_pars_names.begin(), failed_jac_pars_names.end());

		// populate vectors with sorted observations (standard and prior info) and parameters
		{
			vector<string> prior_info_names = prior_info_ptr->get_keys();
			obs_names_vec.insert(obs_names_vec.end(), prior_info_names.begin(), prior_info_names.end());
		}

		// build weights matrix sqrt(Q)
		QSqrtMatrix Q_sqrt(obs_info_ptr, prior_info_ptr);
		//build residuals vector
		VectorXd residuals_vec = -1.0 * stlvec_2_eigenvec(base_run.get_residuals_vec(obs_names_vec));

		Parameters base_run_active_ctl_par = par_transform.ctl2active_ctl_cp(base_run.get_ctl_pars());

		
		Parameters tmp_new_par;
		Parameters frozen_active_ctl_pars = failed_jac_pars;
		Pest::LimitType limit_type;
		
		//use call to calc_upgrade_vec to compute frozen parameters
		test_upgrade_to_find_freeze_pars(0.0, frozen_active_ctl_pars, Q_sqrt, *regul_scheme_ptr, residuals_vec,
			obs_names_vec, base_run_active_ctl_par,
			tmp_new_par);
		if (regul_scheme_ptr->get_use_dynamic_reg())
		{
			dynamic_weight_adj(base_run, jacobian, Q_sqrt, residuals_vec, obs_names_vec,
				base_run_active_ctl_par, frozen_active_ctl_pars);
		}
		
		//Build model runs
		run_manager.reinitialize(file_manager.build_filename("rnu"));
		// Save base run as first model run so it is eassily accessible
		Parameters base_model_pars = par_transform.ctl2model_cp(base_run.get_ctl_pars());
		int run_id = run_manager.add_run(base_model_pars, "base_run");
		num_lamb_runs++; 
		run_manager.update_run(run_id, base_model_pars, base_run.get_obs());
		//Marquardt Lambda Update Vector
		vector<double> lambda_vec;

		ofstream &fout_rec = file_manager.rec_ofstream();
		// if glm_hp_lambdas is activated, we sidestep the entire old GLM lambda process
		// all this code comes from interpreting a portion of the PEST_HP Fortran code
		// that deals with lambda
		if (pest_scenario.get_pestpp_options().get_glm_hp_lambdas())
		{
			int lmrun = 3; // a default for cases where we're working in serial

			RunManagerPanther* panther_manager = dynamic_cast<RunManagerPanther*>(&run_manager);
			stringstream panther_message;
			
			// if we're using panther, then we can ask it for the curret number of agents.
			if (panther_manager) 
			{
				std::map<std::string, int> stats = panther_manager->get_agent_stats();
				lmrun = stats["total"];
				panther_message.str("");
				panther_message << "Number of connected agents to be used for lambda upgrades: " << lmrun;
				performance_log->log_event(panther_message.str());
				std::cout << "Number of connected agents to be used for lambda upgrades: " << lmrun << std::endl;
				fout_rec << "Number of connected agents to be used for lambda upgrade: " << lmrun << endl;
			} 
			else 
			{ // otherwise stick with our default
				panther_message.str("");
				panther_message << "The current run manager is not a Panther manager. Defaulting to 3 upgrade runs";
				performance_log->log_event(panther_message.str());
				std::cout << "The current run manager is not a Panther manager. Defaulting to 3 upgrade runs" << std::endl;
				fout_rec << "The current run manager is not a Panther manager. Defaulting to 3 upgrade runs" << endl;
			}
			// determine how many lambdas to use based on how many agents are available
			int maxitn;
            if (lmrun <= 3) {
                maxitn = 3;
            } else if (lmrun <= 5) {
                maxitn = lmrun;
            } else if (lmrun <= 12) {
                maxitn = 6;
            } else if (lmrun <= 21) {
                maxitn = 7;
            } else if (lmrun <= 32) {
                maxitn = 8;
            } else if (lmrun <= 45) {
                maxitn = 9;
            } else {
                maxitn = lmrun / 5;
            }
			

			// Using HP's lambda scale vec
			std::vector<double> hp_lambda_scale_vec = {1, 1.5, 0.75, 1.25, 0.5, 1.75, 2.0};
			
			// replacing the normal lambda_scale_vec
			lambda_scale_vec.assign(hp_lambda_scale_vec.begin(), hp_lambda_scale_vec.end());
            
			// Determine the number of scales to use
            int num_lrun_level = (lmrun - maxitn) / maxitn + 1;
            if (num_lrun_level > static_cast<int>(lambda_scale_vec.size())) {
                num_lrun_level = static_cast<int>(lambda_scale_vec.size());
            }

            // Slice the line search factor vector in place
            if (num_lrun_level < static_cast<int>(lambda_scale_vec.size())) {
                lambda_scale_vec.resize(num_lrun_level);
            }
			
			// Generate lambdas according to how PEST_HP does it
			const double def_rlambda1 = 10.0;
			const double def_lowest_lambda_fac = 1.0e-14;
			const double def_highest_lambda_fac = 1.0e14;
			double phi_initial = base_run.get_phi(*regul_scheme_ptr);
			int num_nonzero_obs = static_cast<int>(obs_names_vec.size());
			// this is the critical difference between GLM lambdas and HP lambdas
			// HP lambdas are a factor of the current phi
			double lambda_mid = phi_initial / static_cast<double>(num_nonzero_obs);
			double def_lowest_lambda = lambda_mid * def_lowest_lambda_fac;
			double def_highest_lambda = lambda_mid * def_highest_lambda_fac;
			double lambda = def_rlambda1 * lambda_mid;
			double rlamfac_exp;
			double rlamfac_down = 1.0;
			double rlamfac_up = 1.0;

			if (lambda > 0.1 * lambda_mid && lambda < 10.0 * lambda_mid)
			{
				rlamfac_exp = 2.0;
				if (lambda > lambda_mid)
					rlamfac_down = 2.0;
			}
			else if (lambda > 0.01 * lambda_mid && lambda < 100.0 * lambda_mid)
			{
				rlamfac_exp = 3.0;
				if (lambda > lambda_mid)
					rlamfac_down = 2.0;
			}
			else if (lambda < lambda_mid)
			{
				rlamfac_exp = 3.0;
			}
			else
			{
				rlamfac_exp = 4.0;
			}

			double rlamfac;
			if (lambda > lambda_mid)
				rlamfac = std::pow(lambda / lambda_mid, 1.0 / rlamfac_exp);
			else if (lambda < lambda_mid)
				rlamfac = std::pow(lambda_mid / lambda, 1.0 / rlamfac_exp);
			else
				rlamfac = 2.0;

			if (rlamfac < 2.0)
				rlamfac = 2.0;

			int half = maxitn / 2;
			
			double lamkpl = lambda; 
			double lamkph = lambda; 
			lambda_vec.push_back(lambda);
		
			for (int i = 0; i < half; ++i)
			{
				if (i == 0)
				{
					lamkpl /= rlamfac * rlamfac_down * 0.5; // HP does the first lambda down differently for whatever reason
				}
				else
				{
					lamkpl /= rlamfac * rlamfac_down;
				}
				lambda_vec.push_back(std::max(lamkpl, def_lowest_lambda));
			}
			
			for (int i = 0; i < (maxitn - 1 - half); ++i)
			{
				lamkph *= rlamfac * rlamfac_up;
				lambda_vec.push_back(std::min(lamkph, def_highest_lambda));
			}
			
			std::sort(lambda_vec.begin(), lambda_vec.end());
			auto iter = std::unique(lambda_vec.begin(), lambda_vec.end());
			lambda_vec.resize(std::distance(lambda_vec.begin(), iter));
		}
		
		else // non-HP option, do lambdas as normal
		{
			lambda_vec = pest_scenario.get_pestpp_options().get_base_lambda_vec();
			std::sort(lambda_vec.begin(), lambda_vec.end());
			auto iter = std::unique(lambda_vec.begin(), lambda_vec.end());
			lambda_vec.resize(std::distance(lambda_vec.begin(), iter));

			// if glm_panther_lambdas is turned on, we'll slightly modify the use lambda 
			// protocol to make sure we're utilizing just the right amount of lambda.
			if (pest_scenario.get_pestpp_options().get_glm_panther_lambdas())
			{
				int lmrun;
				RunManagerPanther* panther_manager = dynamic_cast<RunManagerPanther*>(&run_manager);
				stringstream panther_message;
				
				// if we're using panther, then we can ask it for the curret number of agents.
				if (panther_manager) 
				{
					std::map<std::string, int> stats = panther_manager->get_agent_stats();
					lmrun = stats["total"] - 1; // we subtract off one to account for the base run that also gets run during the Jacobian
					panther_message.str("");
					panther_message << "Number of connected agents to be used for lambda upgrades: " << lmrun;
					performance_log->log_event(panther_message.str());
					std::cout << "Number of connected agents to be used for lambda upgrades: " << lmrun << std::endl;
					fout_rec << "Number of connected agents to be used for lambda upgrade: " << lmrun << endl;

					// each lambda gets the normal run plus one run per scale that isn't 1.0
					std::sort(lambda_scale_vec.begin(), lambda_scale_vec.end());
					size_t runs_per_lambda = 1;
					for (double s : lambda_scale_vec)
						if (s != 1.0)
							runs_per_lambda++;
					int current_product = lambda_vec.size() * runs_per_lambda;

					// Loop until the product is less than or equal to lmrun
					while (current_product > lmrun) {
						// Decide whether to remove from lambda_vec or lambda_scale_vec
						// A simple heuristic is to remove from the larger vector to balance them
						if ((lambda_vec.size() > runs_per_lambda || runs_per_lambda == 1) && lambda_vec.size() > 1)
						{
							lambda_vec.pop_back(); // Remove the largest lambda
						} 
						else if (runs_per_lambda > 1)
						{
							// Remove the largest scale, but keep 1.0 since the normal run always happens
							if (lambda_scale_vec.back() == 1.0)
								lambda_scale_vec.erase(lambda_scale_vec.end() - 2);
							else
								lambda_scale_vec.pop_back();
							runs_per_lambda--;
						}
						else
							break;
						current_product = lambda_vec.size() * runs_per_lambda;
					}

					// Now, add lambdas while the runs for another lambda still fit
					while (current_product + static_cast<int>(runs_per_lambda) <= lmrun) {
						// Add a new lambda value.
						double lowest_lambda = lambda_vec.front();
						double highest_lambda = lambda_vec.back();

						// Add a new value, alternating between low and high
						if (lambda_vec.size() % 2 == 0) 
						{ // Add a low value
							lambda_vec.insert(lambda_vec.begin(), lowest_lambda / 10.0);
						} else 
						{ // Add a high value
							lambda_vec.push_back(highest_lambda * 10.0);
						}

						// Keep lambda_vec sorted after adding
						std::sort(lambda_vec.begin(), lambda_vec.end());

						current_product = lambda_vec.size() * runs_per_lambda;
					}
					// set the new lambda vector and lambda scale vector back to the base scenario
					std::sort(lambda_vec.begin(), lambda_vec.end());
					std::sort(lambda_scale_vec.begin(), lambda_scale_vec.end());
					pest_scenario.get_pestpp_options_ptr()->set_base_lambda_vec(lambda_vec);
					pest_scenario.get_pestpp_options_ptr()->set_lambda_scale_vec(lambda_scale_vec);
					} 
					
					else 
					{ // otherwise stick with our default
						panther_message.str("");
						panther_message << "The current run manager is not a Panther manager. Not altering GLM lambda runs.";
						performance_log->log_event(panther_message.str());
						std::cout << "The current run manager is not a Panther manager. Not altering GLM lambda runs." << std::endl;
						fout_rec << "The current run manager is not a Panther manager. Not altering GLM lambda runs." << endl;
					}

			
			}
		}
		
		int i_update_vec = 0;
		stringstream message;
		stringstream prf_message;

		ofstream &fout_frz = file_manager.open_ofile_ext("fpr");
		frozen_active_ctl_pars.insert(failed_jac_pars.begin(), failed_jac_pars.end());
		
		Parameters base_numeric_pars = par_transform.model2numeric_cp(base_model_pars);
		for (double i_lambda : lambda_vec)
		{
			prf_message.str("");
			prf_message << "beginning upgrade vector calculations, lambda = " << i_lambda;
			performance_log->log_event(prf_message.str());
			//std::cout << string(message.str().size(), '\b');
			fout_rec << "   ...calculating lambda upgrade vector: " << i_lambda << endl;
			message.str("");
			message << "  computing upgrade vector (lambda = " << i_lambda << ")  " << ++i_update_vec << " / " << lambda_vec.size() << "             " << endl;
			std::cout << message.str();
			fout_rec << message.str();

			Parameters new_pars;
			
			Parameters lam_frozen_active_ctl_pars = frozen_active_ctl_pars;	
			try
			{
				// test for pars to freeze
				test_upgrade_to_find_freeze_pars(i_lambda, lam_frozen_active_ctl_pars, Q_sqrt, *regul_scheme_ptr, residuals_vec,
				obs_names_vec, base_run_active_ctl_par,
				tmp_new_par);

				calc_upgrade_vec(i_lambda, lam_frozen_active_ctl_pars, Q_sqrt, *regul_scheme_ptr, residuals_vec,
					obs_names_vec, base_run_active_ctl_par, new_pars, limit_type);
			}
			catch (const runtime_error& error)
			{
				stringstream ss;
				ss << "error computing upgrade vector for lambda " << i_lambda << ", skipping : " << error.what();
				fout_rec << endl << endl << ss.str() << endl;
				std::cout << endl << ss.str() << endl;
				performance_log->log_event(ss.str());
				continue;
			}
			num_success_calc++;
			performance_log->log_event("transforming upgrade pars to model pars");
			Parameters new_par_model = par_transform.active_ctl2model_cp(new_pars);
			clamp_model_pars_to_bounds(new_par_model);
			performance_log->log_event("writing upgrade vector to csv file");
			output_file_writer.write_upgrade(termination_ctl.get_iteration_number(), 0, i_lambda, 1.0, new_pars);
			int run_id = run_manager.add_run(new_par_model, "normal", i_lambda);
			num_lamb_runs++;
			save_frozen_pars(fout_frz, lam_frozen_active_ctl_pars, run_id);

			//Add Scaled Upgrade Vectors
            vector<string> frozen_par_names = lam_frozen_active_ctl_pars.get_keys();
            Parameters new_numeric_pars = par_transform.model2numeric_cp(new_par_model);
            Parameters del_numeric_pars = new_numeric_pars - base_numeric_pars;
            
            for (double i_scale : lambda_scale_vec)
            {
                if (i_scale == 1.0) // skip scale == 1 as we run the normal length anyway
                    continue;
                Parameters scaled_pars = base_numeric_pars + del_numeric_pars * i_scale;
                
                Parameters scaled_active_ctl_pars = par_transform.numeric2active_ctl_cp(scaled_pars);

                // Take frozen parameters OUT of the active control parameters. The frozen set is applied to
                // the run's parameters when its results are read back, so it must hold what was actually run.
                // At scales < 1 a frozen par that moved lands between its base and frozen values, inside its
                // bounds, so it is unfrozen: it keeps its scaled value and is dropped from this run's frozen set
                Parameters scaled_frozen_active_ctl_pars = lam_frozen_active_ctl_pars;
                vector<string> erased_frozen_pars;
                for (const auto& frozen_par_name : frozen_par_names)
                {
                    if (scaled_active_ctl_pars.find(frozen_par_name) == scaled_active_ctl_pars.end())
                        continue;
                    if ((i_scale < 1.0) && (lam_frozen_active_ctl_pars.get_rec(frozen_par_name) !=
                        base_run_active_ctl_par.get_rec(frozen_par_name)))
                    {
                        scaled_frozen_active_ctl_pars.erase(frozen_par_name);
                        continue;
                    }
                    scaled_active_ctl_pars.erase(frozen_par_name);
                    erased_frozen_pars.push_back(frozen_par_name);
                }

                // scales < 1 fall between the base pars and the already limited upgrade, so they can't
                // violate limits and need no enforcement
                if (i_scale > 1.0)
                {
                    // Enforce change limits on the parameters that are still in the collection; bounds are
                    // clamped per parameter rather than shrinking the whole vector, unless tied bounds are
                    // enforced since the final clamp in enforce_par_limits() doesn't reach tied pars
                    pest_scenario.enforce_par_limits(performance_log, scaled_active_ctl_pars, base_run_active_ctl_par, true,
                        pest_scenario.get_pestpp_options().get_enforce_tied_bounds());
                }

                // Put the frozen parameters back IN at their frozen values, which is what the frozen set records:
                // scaling past them would push them out of bounds, and pars that didn't move stay where they were
                for (const auto& frozen_par_name : erased_frozen_pars)
                    scaled_active_ctl_pars.insert(frozen_par_name, lam_frozen_active_ctl_pars.get_rec(frozen_par_name));
                // --------------------------------------------------

                scaled_pars = par_transform.active_ctl2model_cp(scaled_active_ctl_pars);
                clamp_model_pars_to_bounds(scaled_pars);
                
                //now flip back to all ctl pars not just active...
                // scaled_ctl_pars = par_transform.numeric2ctl_cp(scaled_pars);
                output_file_writer.write_upgrade(termination_ctl.get_iteration_number(),
                    0, i_lambda, i_scale, scaled_active_ctl_pars);

                stringstream ss;
                ss << "scale(" << std::fixed << std::setprecision(2) << i_scale << ")";
                // par_transform.numeric2model_ip(scaled_pars);
                int run_id = run_manager.add_run(scaled_pars, ss.str(), i_lambda);
                num_lamb_runs++;
                fout_rec << "   ...calculating scaled lambda vector-scale factor: " << i_lambda << ", " << i_scale << endl;
                
                save_frozen_pars(fout_frz, scaled_frozen_active_ctl_pars, run_id);
            }

			////Try to extend the previous upgrade vector
			/*if ((upgrade_augment) &&  (limit_type == Pest::LimitType::LBND || limit_type == Pest::LimitType::UBND))
			{
				Parameters frozen_active_ctl_pars = failed_jac_pars;
				calc_upgrade_vec_freeze(i_lambda, frozen_active_ctl_pars, Q_sqrt, *regul_scheme_ptr, residuals_vec,
					obs_names_vec, base_run_active_ctl_par,
					new_pars, mar_mat, false);

				Parameters new_par_model = par_transform.active_ctl2model_cp(new_pars);
				int run_id = run_manager.add_run(new_par_model, "extended", i_lambda);
				save_frozen_pars(fout_frz, frozen_active_ctl_pars, run_id);
			}*/
		}
		file_manager.close_file("fpr");
		RestartController::write_upgrade_runs_built(fout_restart);

	}

	
	
	//instance of a Mat for the jco
    Mat j;
    LinearAnalysis la(j, pest_scenario, file_manager, *performance_log, parcov, rand_gen_ptr);

	pair<ParameterEnsemble, map<string, int>> fosm_real_info;

	if (pest_scenario.get_pestpp_options().get_uncert_flag())
	{
		cout << "-->starting iteration FOSM process..." << endl;
		
		performance_log->log_event("LinearAnalysis::glm_iter_fosm");
        Mat j(jacobian.get_sim_obs_names(), jacobian.get_base_numeric_par_names(),
              jacobian.get_matrix_ptr());
        if (pest_scenario.get_prior_info_ptr()->get_nnz_pi() > 0)
        {
            vector<string> pi_names = pest_scenario.get_ctl_ordered_pi_names();
            j.drop_rows(pi_names);
        }
        LinearAnalysis la(j, pest_scenario, file_manager, *performance_log, parcov, rand_gen_ptr);
		try
		{
			la.glm_iter_fosm(base_run, output_file_writer, termination_ctl.get_iteration_number(), &run_manager);
			if (pest_scenario.get_pestpp_options().get_glm_iter_mc())
				fosm_real_info = la.draw_fosm_reals(&run_manager, termination_ctl.get_iteration_number(), base_run);
		}
		catch (exception& e)
		{
			os << "Error in GLM iteration FOSM process:" << e.what() << ", continuing..." << endl;

		}
		cout << "-->finished iteration FOSM process..." << endl;
	}
	
	if (num_success_calc == 0)
	{
		throw runtime_error("no upgrade vectors were calculated successfully");
	}

	cout << endl;

	cout << "  performing upgrade vector model runs... ";
	run_manager.run();

	// process model runs
	cout << "  testing upgrade vectors... "  << endl;

	ifstream &fin_frz = file_manager.open_ifile_ext("fpr");
	bool best_run_updated_flag = false;

	Parameters base_run_active_ctl_par_tmp = par_transform.ctl2active_ctl_cp(base_run.get_ctl_pars());
	ModelRun best_upgrade_run(base_run);

	os << "  Summary of GLM lambda upgrade runs:" << endl;

	//int n_runs = run_manager.get_nruns();
	bool one_success = false;
	for (int i = 1; i < num_lamb_runs; ++i) {
		ModelRun upgrade_run(base_run);
		Parameters tmp_pars;
		Observations tmp_obs;
		string lambda_type; 
		double i_lambda;
		//This must be outside the loop to insure all parrameter sets are read in order
		bool success = run_manager.get_run(i, tmp_pars, tmp_obs, lambda_type, i_lambda);
		if ((pest_scenario.get_pestpp_options().get_glm_debug_lamb_fail()) && (i == 1))
		{
			file_manager.rec_ofstream() << "NOTE: 'GLM_DEBUG_LAMB_FAIL' is true, failing first lambda run" << endl;
			success = false;
		}
		if (success)
		{
			one_success = true;
			par_transform.model2ctl_ip(tmp_pars);
			upgrade_run.update_ctl(tmp_pars, tmp_obs);

			Parameters frozen_pars = read_frozen_pars(fin_frz, i);
			upgrade_run.set_frozen_ctl_parameters(frozen_pars);

			par_transform.ctl2active_ctl_ip(tmp_pars);
			double magnitude = Transformable::l2_norm(base_run_active_ctl_par_tmp, tmp_pars);
			streamsize n_prec = os.precision(2);
			os << "    Lambda = ";
			// general format with 6 significant digits: fixed with 2 decimals wrote every
			// lambda below 0.005 as 0.00
			os.unsetf(ios_base::floatfield);
			os << std::setprecision(6) << setw(8) << i_lambda << std::setprecision(2);
			os << "; Type: " << setw(12) << lambda_type;
			os << "; length = " << std::scientific << magnitude;
			os << setiosflags(ios::fixed);
			os.unsetf(ios_base::floatfield); // reset all flags to default
			os << ";  phi = " <<  setw(9) << std::setprecision(4) << upgrade_run.get_phi(*regul_scheme_ptr);
			os.precision(2);
			os << setiosflags(ios::fixed);
			os << " (" << upgrade_run.get_phi(*regul_scheme_ptr) / base_run.get_phi(*regul_scheme_ptr) * 100 << "% of starting phi)" << endl;
			os.precision(n_prec);
			os.unsetf(ios_base::floatfield); // reset all flags to default
			if (upgrade_run.obs_valid() && (!best_run_updated_flag ||
				ModelRun::cmp_lt(upgrade_run, best_upgrade_run, *regul_scheme_ptr)))
			{
				best_run_updated_flag = true;
				best_upgrade_run = upgrade_run;
				best_lambda = i_lambda;
			}
		}
		else
		{
			streamsize n_prec = os.precision(2);
			os << "      Marquardt Lambda = ";
			os.unsetf(ios_base::floatfield);
			os << std::setprecision(6) << setw(4) << i_lambda;
			os << "; length = " << "NA";
			os.precision(n_prec);
			os.unsetf(ios_base::floatfield); // reset all flags to default
			os << ";  run failed" << endl;
		}
	}
	file_manager.close_file("fpr");

	if (fosm_real_info.second.size() > 0)
	{
		Parameters frzn_pars = best_upgrade_run.get_frozen_ctl_pars();
	    pair<ObservationEnsemble, map<string, double>> fosm_obs_info = la.process_fosm_reals(&run_manager, fosm_real_info,
			termination_ctl.get_iteration_number(), base_run.get_phi(*regul_scheme_ptr));
		if (pest_scenario.get_pestpp_options().get_glm_accept_mc_phi())
		{
			Eigen::VectorXd par_vals;
			vector<string> pe_names = fosm_real_info.first.get_var_names();
			vector<string> oe_names = fosm_obs_info.first.get_var_names();
			for (const auto& info : fosm_obs_info.second)
			{
				
				if (info.second < best_upgrade_run.get_phi(*regul_scheme_ptr))
				{	
					par_vals = fosm_real_info.first.get_real_vector(info.first);
					Parameters tmp_pars(pe_names, fosm_real_info.first.get_real_vector(info.first));
					Observations tmp_obs(oe_names, fosm_obs_info.first.get_real_vector(info.first));
					par_transform.numeric2ctl_ip(tmp_pars);
					best_upgrade_run.update_ctl(tmp_pars, tmp_obs);
				}
			}
		}
		best_upgrade_run.add_frozen_ctl_parameters(frzn_pars);
	}

	
	// Print frozen parameter information
	const Parameters &frz_ctl_pars = best_upgrade_run.get_frozen_ctl_pars();

	if (frz_ctl_pars.size() > 0)
	{
		vector<string> keys = frz_ctl_pars.get_keys();
		std::sort(keys.begin(), keys.end());
		os << endl;
		os << "    Parameters frozen during best upgrade:" << endl;
		for (auto &ikey : keys)
		{
			auto iter = frz_ctl_pars.find(ikey);
			if (iter != frz_ctl_pars.end())
			{
				os << "      " << iter->first << " frozen at " << iter->second << endl;
			}
		}
	}

	// clean up run_manager memory
	run_manager.free_memory();

	if (!one_success)
	{
		throw runtime_error("all upgrade runs failed.");
	}
	// Only walk the lambda window when the lambdas are ours to choose. A user who wrote
	// `lambdas` in the control file asked for those values, and shifting them out from under
	// them is not an improvement - it is the tool ignoring an instruction. It is also actively
	// broken for a single value: with one lambda, first == last == best, so the "best is at
	// the top edge" branch always fires and replaces it with 10x, compounding every iteration.
	bool user_set_lambdas = pest_scenario.get_pestpp_options().is_user_set("LAMBDAS");
	if ((pest_scenario.get_pestpp_options().get_glm_hp_lambdas() == false) && (user_set_lambdas))
	{
		file_manager.rec_ofstream() << "Not adjusting lambda_vec: 'lambdas' was supplied in the "
			"control file, so those values are used as given" << std::endl;
	}
	if ((pest_scenario.get_pestpp_options().get_glm_hp_lambdas() == false) && (!user_set_lambdas))
	{
		// Check if best_lambda is at the edge of lambda_vec

		// regrab lambda_vec
		vector<double> lambda_vec = pest_scenario.get_pestpp_options().get_base_lambda_vec();
		std::sort(lambda_vec.begin(), lambda_vec.end());
		auto iter = std::unique(lambda_vec.begin(), lambda_vec.end());
		lambda_vec.resize(std::distance(lambda_vec.begin(), iter));

		auto last_lambda = lambda_vec.back();
		auto first_lambda = lambda_vec.front();
		file_manager.rec_ofstream() << "Checking to see if best lambda is at the edge" << std::endl;
		double lambda_spacing_factor = 10.0; // doing powers of 10 for now
		bool extended = false;

		if (best_lambda == last_lambda) // our best lambda is our highest lambda
		{
			// Add a new larger lambda
			double new_lambda = last_lambda * lambda_spacing_factor;
			if (std::find(lambda_vec.begin(), lambda_vec.end(), new_lambda) == lambda_vec.end())
			{
				lambda_vec.push_back(new_lambda);
				extended = true;
				file_manager.rec_ofstream() << "*** Extending lambda_vec: added larger lambda " << new_lambda << std::endl;
				lambda_vec.erase(lambda_vec.begin()); // remove the highest lambda
			}
		}
		else if (best_lambda == first_lambda)
		{
			// Add a new smaller lambda
			double new_lambda = first_lambda / lambda_spacing_factor;
			if (std::find(lambda_vec.begin(), lambda_vec.end(), new_lambda) == lambda_vec.end())
			{
				lambda_vec.pop_back();
				lambda_vec.push_back(new_lambda);
				extended = true;
				file_manager.rec_ofstream() << "*** Extending lambda_vec: added smaller lambda " << new_lambda << std::endl;
				
			}
		}
		std::sort(lambda_vec.begin(), lambda_vec.end());
		pest_scenario.get_pestpp_options_ptr()->set_base_lambda_vec(lambda_vec);
	}
	return best_upgrade_run;
}

//void SVDSolver::check_limits(const Parameters &init_active_ctl_pars, const Parameters &upgrade_active_ctl_pars,
//	map<string, Pest::LimitType> &limit_type_map, Parameters &active_ctl_parameters_at_limit)
//{
//	const string *name;
//	double p_init;
//	double p_upgrade;
//	double b_facorg_lim;
//	pair<bool, double> par_limit;
//	const ParameterRec *p_info;
//
//	for (auto &ipar : upgrade_active_ctl_pars)
//	{
//		name = &(ipar.first);  // parameter name
//		p_info = ctl_par_info_ptr->get_parameter_rec_ptr(*name);
//		if (p_info->is_active())
//		{
//			par_limit = pair<bool, double>(false, 0.0);
//			p_upgrade = ipar.second;  // upgrade parameter value
//			p_init = init_active_ctl_pars.get_rec(*name);
//
//			double init_value = ctl_par_info_ptr->get_parameter_rec_ptr(*name)->init_value;
//			if (init_value == 0.0)
//			{
//				init_value = ctl_par_info_ptr->get_parameter_rec_ptr(*name)->ubnd / 4.0;
//			}
//			b_facorg_lim = ctl_info->facorig * init_value;
//			if (abs(p_init) >= b_facorg_lim) {
//				b_facorg_lim = p_init;
//			}
//
//			// Check Relative Chanage Limit
//			if (p_info->chglim == "RELATIVE" && abs((p_upgrade - p_init) / b_facorg_lim) > ctl_info->relparmax)
//			{
//				par_limit.first = true;
//				par_limit.second = p_init + sign(p_upgrade - p_init) * ctl_info->relparmax *  abs(b_facorg_lim);
//				limit_type_map[*name] = Pest::LimitType::REL;
//			}
//
//			// Check Factor Change Limit
//			else if (p_info->chglim == "FACTOR") {
//				if (b_facorg_lim > 0 && p_upgrade < b_facorg_lim / ctl_info->facparmax)
//				{
//					par_limit.first = true;
//					par_limit.second = b_facorg_lim / ctl_info->facparmax;
//					limit_type_map[*name] = Pest::LimitType::FACT;
//				}
//				else if (b_facorg_lim > 0 && p_upgrade > b_facorg_lim*ctl_info->facparmax)
//				{
//					par_limit.first = true;
//					par_limit.second = b_facorg_lim * ctl_info->facparmax;
//					limit_type_map[*name] = Pest::LimitType::FACT;
//				}
//				else if (b_facorg_lim < 0 && p_upgrade < b_facorg_lim*ctl_info->facparmax)
//				{
//					par_limit.first = true;
//					par_limit.second = b_facorg_lim * ctl_info->facparmax;
//					limit_type_map[*name] = Pest::LimitType::FACT;
//				}
//				else if (b_facorg_lim < 0 && p_upgrade > b_facorg_lim / ctl_info->facparmax)
//				{
//					par_limit.first = true;
//					par_limit.second = b_facorg_lim / ctl_info->facparmax;
//					limit_type_map[*name] = Pest::LimitType::FACT;
//				}
//			}
//			// Check parameter upper bound
//			if ((!par_limit.first && p_upgrade > p_info->ubnd) ||
//				(par_limit.first && par_limit.second > p_info->ubnd)) {
//				par_limit.first = true;
//				par_limit.second = p_info->ubnd;
//				limit_type_map[*name] = Pest::LimitType::UBND;
//			}
//			// Check parameter lower bound
//			else if ((!par_limit.first && p_upgrade < p_info->lbnd) ||
//				(par_limit.first && par_limit.second < p_info->lbnd)) {
//				par_limit.first = true;
//				par_limit.second = p_info->lbnd;
//				limit_type_map[*name] = Pest::LimitType::LBND;
//			}
//			// Add any limited parameters to model_parameters_at_limit
//			if (par_limit.first) {
//				active_ctl_parameters_at_limit.insert(*name, par_limit.second);
//			}
//		}
//	}
//}

Parameters SVDSolver::limit_parameters_freeze_all_ip(const Parameters &init_active_ctl_pars,
	Parameters &upgrade_active_ctl_pars, const Parameters &prev_frozen_active_ctl_pars)
{
	map<string, Pest::LimitType> limit_type_map;
	Parameters limited_ctl_parameters;
	const string *name;
	double p_init;
	double p_upgrade;
	double p_limit;
	Parameters new_frozen_active_ctl_parameters, bnd_lim_pars ,chg_lim_pars;
	pair<bool, double> par_limit;

	//remove frozen parameters
	upgrade_active_ctl_pars.erase(prev_frozen_active_ctl_pars);

	//check_limits(init_active_ctl_ars, upgrade_active_ctl_pars, limit_type_map, limited_ctl_parameters);
	pest_scenario.enforce_par_limits(performance_log, upgrade_active_ctl_pars, init_active_ctl_pars,true,true);
	
	//// Remove parameters at their upper and lower bound limits as these will be frozen
	//vector<string> pars_at_bnds;
	//for (auto ipar : limit_type_map)
	//{
	//	if (ipar.second == Pest::Pest::LimitType::LBND || ipar.second == Pest::Pest::LimitType::UBND)
	//	{
	//		pars_at_bnds.push_back(ipar.first);
	//	}
	//}
	//limited_ctl_parameters.erase(pars_at_bnds);

	//// Calculate most stringent limit factor on a PEST parameter
	//double limit_factor = 1.0;
	//double tmp_limit;
	//string limit_parameter_name = "";
	//Parameters init_numeric_pars = par_transform.active_ctl2numeric_cp(init_active_ctl_pars);
	//Parameters upgrade_numeric_pars = par_transform.active_ctl2numeric_cp(upgrade_active_ctl_pars);
	//Parameters numeric_parameters_at_limit = par_transform.active_ctl2numeric_cp(limited_ctl_parameters);
	//for (auto &ipar : limited_ctl_parameters)
	//{
	//	name = &(ipar.first);
	//	p_limit = ipar.second;
	//	p_init = init_active_ctl_pars.get_rec(*name);
	//	p_upgrade = upgrade_active_ctl_pars.get_rec(*name);
	//	tmp_limit = (p_limit - p_init) / (p_upgrade - p_init);
	//	if (tmp_limit < limit_factor)  {
	//		limit_factor = tmp_limit;
	//		limit_parameter_name = *name;
	//	}
	//}
	//// Apply limit factor to PEST upgrade parameters
	//if (limit_factor != 1.0)
	//{
	//	for (auto &ipar : upgrade_active_ctl_pars)
	//	{
	//		name = &(ipar.first);
	//		p_init = init_active_ctl_pars.get_rec(*name);
	//		ipar.second = p_init + (ipar.second - p_init) *  limit_factor;
	//	}
	//}

	////Transform parameters back their ative control state and freeze any that violate their bounds
	//upgrade_active_ctl_pars = par_transform.numeric2active_ctl_cp(upgrade_numeric_pars);

	//check_limits(init_active_ctl_pars, upgrade_active_ctl_pars, limit_type_map, limited_ctl_parameters);
	//for (auto &ipar : upgrade_active_ctl_pars)
	//{
	//	name = &(ipar.first);
	//	if (limit_type_map[*name] == Pest::LimitType::UBND)
	//	{
	//		double limit_value = ctl_par_info_ptr->get_parameter_rec_ptr(*name)->ubnd;
	//		new_frozen_active_ctl_parameters[*name] = limit_value;
	//	}
	//	else if (limit_type_map[*name] == Pest::LimitType::LBND)
	//	{
	//		double limit_value = ctl_par_info_ptr->get_parameter_rec_ptr(*name)->lbnd;
	//		new_frozen_active_ctl_parameters[*name] = limit_value;
	//	}
	//}

	// Impose frozen Parameters
	for (auto &ipar : prev_frozen_active_ctl_pars)
	{
		upgrade_active_ctl_pars[ipar.first] = ipar.second;
	}
	map<string, double> bnd_map = pest_scenario.get_pars_at_near_bounds(upgrade_active_ctl_pars);
	for (auto &ipar : bnd_map)
	{
		upgrade_active_ctl_pars[ipar.first] = ipar.second;
	}
	return new_frozen_active_ctl_parameters;
}

/**
 * @brief Param change stats.
 *
 * @param p_old Description.
 * @param p_new Description.
 * @param have_fac Description.
 * @param fac_change Description.
 * @param have_rel Description.
 * @param rel_change Description.
 */
void SVDSolver::param_change_stats(double p_old, double p_new, bool &have_fac, double &fac_change, bool &have_rel, double &rel_change)
{
	have_rel = have_fac = true;
	double a = max(abs(p_new), abs(p_old));
	double b = min(abs(p_new), abs(p_old));
	// compute relative change
	if (p_old == 0) {
		have_rel = false;
		rel_change = -9999;
	}
	else
	{
		rel_change = (p_old - p_new) / p_old;
	}
	//compute factor change
	if (p_old == 0.0 || p_new == 0.0) {
		have_fac = false;
		fac_change = -9999;
	}
	else {
		fac_change = a / b;
	}
}

/**
 * @brief Iteration update and report.
 *
 * @param os Description.
 * @param base_run Description.
 * @param upgrade Description.
 * @param termination_ctl Description.
 * @param run_manager Description.
 */
void SVDSolver::iteration_update_and_report(ostream &os, const ModelRun &base_run, ModelRun &upgrade, TerminationController &termination_ctl, RunManagerAbstract &run_manager)
{
	const string *p_name;
	double p_old, p_new;
	double rel_change = -9999;
	bool have_fac = false, have_rel = false;
	double max_rel_change = 0;
	const Parameters &old_ctl_pars = base_run.get_ctl_pars();
	const Parameters &new_ctl_pars = upgrade.get_ctl_pars();

	if (termination_ctl.get_iteration_number() == 0)
	{
		PhiData phi_data = obj_func->phi_report(base_run.get_obs(), base_run.get_ctl_pars(), *regul_scheme_ptr);
		output_file_writer.write_obj_iter(0, 0, phi_data);
	}
	PhiData phi_data = obj_func->phi_report(upgrade.get_obs(), upgrade.get_ctl_pars(), *regul_scheme_ptr);

	output_file_writer.phi_report(os, termination_ctl.get_iteration_number(), run_manager.get_total_runs(), phi_data, regul_scheme_ptr->get_weight(), false, "Final");
	output_file_writer.par_report(os, termination_ctl.get_iteration_number()+1, new_ctl_pars, old_ctl_pars, "Control File");
	output_file_writer.write_obj_iter(termination_ctl.get_iteration_number() + 1, run_manager.get_total_runs(), phi_data);
	for (const auto &ipar : new_ctl_pars)
	{
		p_name = &(ipar.first);
		p_new = ipar.second;
		p_old = old_ctl_pars.get_rec(*p_name);
		rel_change = (p_old - p_new) / p_old;
		if ((p_old != 0.0) && abs(rel_change) >= abs(max_rel_change))
		{
			max_rel_change = rel_change;
		}
	}
	const Parameters old_numeric_pars = par_transform.ctl2numeric_cp(base_run.get_ctl_pars());
	const Parameters new_numeric_pars = par_transform.ctl2numeric_cp(upgrade.get_ctl_pars());
	output_file_writer.par_report(os, termination_ctl.get_iteration_number()+1, new_numeric_pars, old_numeric_pars, "Transformed Numeric");

	//Need to pass defualt regularization weights so this comparision is consistent across iterations
	termination_ctl.process_iteration(upgrade.get_phi_comp(DynamicRegularization::get_unit_reg_instance()), max_rel_change);
}

void SVDSolver::irls_reweight(ostream &os, const ModelRun &run, int global_iter_num)
{
	//l1 (irls) regularization: once the iteration is accepted, reset every regularization
	//prior info weight from its own residual at the accepted parameters.  this sits underneath
	//the weight factor search - irls sets the relative weights between equations, the search
	//still scales them all together at the start of the next iteration.  Q_sqrt and the phi
	//calcs read the weights straight off the prior info recs each time they are built, so
	//nothing else needs to be told.  the "final phi" report just above still used the old
	//weights, so the regul phi before/after here is the jump the next iteration starts from.
	double eps = pest_scenario.get_pestpp_options().get_glm_irls_eps();
	if (eps <= 0.0)
		return;
	if (global_iter_num < pest_scenario.get_pestpp_options().get_glm_irls_start_iter())
		return;
	PhiComponets phi_before = obj_func->get_phi_comp(run.get_obs(), run.get_ctl_pars(), *regul_scheme_ptr);
	int max_dev = pest_scenario.get_pestpp_options().get_glm_irls_max_dev();
	PriorInformation::IrlsStats stats = pest_scenario.get_prior_info_ptr()->irls_reweight(run.get_ctl_pars(), eps, irls_w0, max_dev);
	PhiComponets phi_after = obj_func->get_phi_comp(run.get_obs(), run.get_ctl_pars(), *regul_scheme_ptr);
	//the rec stream is left at 2 digits by the jacobian stats above, which turns the factors into "2e+01"
	streamsize n_prec = os.precision(6);
	os << endl << "  ---  IRLS (L1) prior information reweighting after iteration " << global_iter_num << "  ---" << endl;
	if (max_dev >= 0)
	{
		os << "    deviations allowed (glm_irls_max_dev)          : " << max_dev << endl;
		os << "    residual floor eps solved for that cap         : " << stats.eps << "  (minimum " << eps << ")" << endl;
	}
	else
		os << "    residual floor eps                             : " << eps << endl;
	os << "    prior information equations reweighted         : " << stats.n << endl;
	os << "    equations with |residual| above eps (active)   : " << stats.n_active << endl;
	os << "    equations with |residual| below eps (at floor) : " << stats.n_floor << endl;
	os << "    reweight factor w/w0 min / median / max        : " << stats.fmin << " / " << stats.fmed << " / " << stats.fmax << endl;
	os << "    regularization phi before / after reweighting  : " << phi_before.regul << " / " << phi_after.regul << endl << endl;
	os.precision(n_prec);
	cout << "  irls reweighting: " << stats.n << " prior info equations, " << stats.n_active << " active, " << stats.n_floor << " at floor, eps " << stats.eps << ", regul phi "
		<< phi_before.regul << " -> " << phi_after.regul << endl;
}

/**
 * @brief Par heading out bnd.
 *
 * @param p_org Description.
 * @param p_new Description.
 * @param lower_bnd Description.
 * @param upper_bnd Description.
 *
 * @return Description.
 */
int SVDSolver::clamp_model_pars_to_bounds(Parameters &model_pars)
{
	// last check before a run is added: clamp any par that ended up out of bounds (usually just round-off).
	// tied pars can't be clamped on their own since they're recomputed from their parent, so just warn
	Parameters ctl_pars = par_transform.model2ctl_cp(model_pars);
	int num_clamped = 0;
	stringstream ss;
	for (auto &p : ctl_pars)
	{
		const ParameterRec *p_rec = ctl_par_info_ptr->get_parameter_rec_ptr(p.first);
		if ((p.second >= p_rec->lbnd) && (p.second <= p_rec->ubnd))
			continue;
		if (p_rec->tranform_type == ParameterRec::TRAN_TYPE::TIED)
		{
			ss.str("");
			ss << "WARNING: tied parameter " << p.first << " is out of bounds in upgrade run: " << p.second
				<< " (bounds " << p_rec->lbnd << ", " << p_rec->ubnd << ")";
			file_manager.rec_ofstream() << ss.str() << endl;
			performance_log->log_event(ss.str());
			continue;
		}
		p.second = (p.second < p_rec->lbnd) ? p_rec->lbnd : p_rec->ubnd;
		num_clamped++;
	}
	if (num_clamped > 0)
	{
		ss.str("");
		ss << "clamped " << num_clamped << " out of bounds parameters before adding upgrade run";
		performance_log->log_event(ss.str());
		model_pars = par_transform.ctl2model_cp(ctl_pars);
	}
	return num_clamped;
}

bool SVDSolver::par_heading_out_bnd(double p_org, double p_new, double lower_bnd, double upper_bnd)
{
	/*bool out_of_bnd = false;
	double tolerance = 1.0e-5;
	if (((1.0 + tolerance) * p_org >= upper_bnd) && (((1.0 + tolerance) * p_new) >= upper_bnd))
		out_of_bnd = true;
	else if (((1.0 - tolerance) * p_org) <= lower_bnd && (((1.0 - tolerance) * p_new) <= lower_bnd))
		out_of_bnd = true;
	return out_of_bnd;*/

	int out_of_bnd = 0;
	double tolerance = 1.0e-7;
	if ((p_org >= upper_bnd - tolerance * abs(upper_bnd)) && (p_new >= p_org))
	{
		out_of_bnd = 1;
	}
	else if ((p_org <= lower_bnd + tolerance * abs(lower_bnd)) && (p_new <= p_org)){
		out_of_bnd = 2;
	}
	return out_of_bnd;
}

int SVDSolver::check_bnd_par(Parameters &new_freeze_active_ctl_pars, const Parameters &current_active_ctl_pars,
    const Parameters &upgrade_active_ctl_pars, const Parameters &del_grad_active_ctl_pars,
    bool include_bound, bool clamp)
{
    int num_upgrade_out_grad_in = 0;
    double p_org;
    double p_new;
    double upper_bnd;
    double lower_bnd;
    const string *name_ptr;
    const auto it_end = upgrade_active_ctl_pars.end();

	// helper function to freeze at bounds unless enforce_par_limits decreases that shift
    auto enforce_and_freeze = [&](const string* n_ptr, double val) {
        Parameters single_par;
        single_par.insert(*n_ptr, val);
        // only pass the current value of this par so enforce_par_limits doesn't copy the full par set each call
        Parameters single_current_par;
        single_current_par.insert(*n_ptr, current_active_ctl_pars.get_rec(*n_ptr));
        
        pest_scenario.enforce_par_limits(performance_log, single_par, single_current_par, true, true);
        
        new_freeze_active_ctl_pars.insert(*n_ptr, single_par.get_rec(*n_ptr));
    };

	// if already at bounds, just freeze
    auto just_freeze = [&](const string* n_ptr, double val) {
        Parameters single_par;
        single_par.insert(*n_ptr, val);
        
        new_freeze_active_ctl_pars.insert(*n_ptr, single_par.get_rec(*n_ptr));
    };

    for (const auto &ipar : current_active_ctl_pars)
    {
        name_ptr = &(ipar.first);
        const auto it = upgrade_active_ctl_pars.find(*name_ptr);

        if (it != it_end)
        {
            //first check upgrade parameters
            p_new = it->second;
            p_org = current_active_ctl_pars.get_rec(*name_ptr);
            upper_bnd = ctl_par_info_ptr->get_parameter_rec_ptr(*name_ptr)->ubnd;
            lower_bnd = ctl_par_info_ptr->get_parameter_rec_ptr(*name_ptr)->lbnd;
            //these are active parameters so this is not really necessary - just being extra safe
            bool par_active = ctl_par_info_ptr->get_parameter_rec_ptr(*name_ptr)->is_active();
            if (!par_active)
                continue;
            
            //if ((include_bound) && ((1.0 + tolerance) * p_new >= upper_bnd) && (abs(p_new - upper_bnd) <= tolerance) && (clamp))
			if ((include_bound) && (p_new > upper_bnd) && (clamp))
                enforce_and_freeze(name_ptr, upper_bnd);
			else if ((include_bound) && (p_new >= upper_bnd))
				just_freeze(name_ptr, upper_bnd);
			//else if ((include_bound) && ((1.0 + tolerance) * p_new >= upper_bnd) && (abs(p_new - lower_bnd) <= tolerance) && (clamp))
            else if ((include_bound) && (p_new < lower_bnd) && (clamp))
                enforce_and_freeze(name_ptr, lower_bnd);
			else if ((include_bound) && (p_new <= lower_bnd))
				just_freeze(name_ptr, lower_bnd);
            else
            {
                int par_going_out = par_heading_out_bnd(p_org, p_new, lower_bnd, upper_bnd);
                if ((par_going_out == 1) && (clamp))
                    enforce_and_freeze(name_ptr, upper_bnd);
				else if (par_going_out == 1)
					just_freeze(name_ptr, p_org);
                else if ((par_going_out == 2) && (clamp))
                    enforce_and_freeze(name_ptr, lower_bnd);
				else if (par_going_out == 2)
					just_freeze(name_ptr, p_org);
            }
        }
    }
    
    if (pest_scenario.get_pestpp_options().get_enforce_tied_bounds())
    {
        ParameterInfo pi = pest_scenario.get_ctl_parameter_info();

        TranTied* tt = par_transform.get_tied_ptr();
        Parameters current_ctl_pars = current_active_ctl_pars;
        tt->reverse(current_ctl_pars);
        Parameters upgrade_ctl_pars = upgrade_active_ctl_pars;
        tt->reverse(upgrade_ctl_pars);
        auto items = tt->get_items();
        pair<string, double> tt_item;
        for (const auto& ipar : upgrade_ctl_pars)
        {
            auto item_it = items.find(ipar.first);
            if (item_it == items.end())
                continue;

            tt_item = item_it->second;

            p_new = ipar.second;
            p_org = current_ctl_pars.get_rec(ipar.first);
            upper_bnd = ctl_par_info_ptr->get_parameter_rec_ptr(ipar.first)->ubnd;
            lower_bnd = ctl_par_info_ptr->get_parameter_rec_ptr(ipar.first)->lbnd;
            int par_going_out = par_heading_out_bnd(p_org, p_new, lower_bnd, upper_bnd);
            if (par_going_out > 0)
            {
                // Apply the same individual isolation for tied bounds
                Parameters single_tied_par;
                single_tied_par.insert(tt_item.first, current_ctl_pars.get_rec(tt_item.first));
                Parameters single_current_par;
                single_current_par.insert(tt_item.first, current_active_ctl_pars.get_rec(tt_item.first));
                pest_scenario.enforce_par_limits(performance_log, single_tied_par, single_current_par, true, true);
                new_freeze_active_ctl_pars.insert(tt_item.first, single_tied_par.get_rec(tt_item.first));
            }
        }
    }
    
    return num_upgrade_out_grad_in;
}
//void SVDSolver::limit_parameters_ip(const Parameters &init_active_ctl_pars, Parameters &upgrade_active_ctl_pars,
//	Pest::LimitType &limit_type, const Parameters &frozen_active_ctl_pars)
//{
//	map<string, Pest::LimitType> limit_type_map;
//	limit_type = Pest::LimitType::NONE;
//	const string *name;
//	double p_init;
//	double p_upgrade;
//	double p_limit;
//
//	Parameters limited_active_ctl_parameters;
//	//remove forozen parameters from upgrade pars
//	upgrade_active_ctl_pars.erase(frozen_active_ctl_pars);
//
//	check_limits(init_active_ctl_pars, upgrade_active_ctl_pars, limit_type_map, limited_active_ctl_parameters);
//
//	////delete any limits cooresponding to ignored types
//	//for (auto it = limited_active_ctl_parameters.begin(); it != limited_active_ctl_parameters.end();)
//	//{
//	//	const string &name = (*it).first;
//	//	const Pest::LimitType l_type = limit_type_map[name];
//
//	//	auto temp_it = it;
//	//	++temp_it;
//
//	//	if (l_type == Pest::LimitType::LBND || l_type == Pest::LimitType::UBND)
//	//	{
//	//		limited_active_ctl_parameters.erase(it);
//	//	}
//
//	//	it = temp_it;
//	//}
//	// Calculate most stringent limit factor on a numeric PEST parameters
//	double limit_factor = 1.0;
//	double tmp_limit;
//	string limit_parameter_name = "";
//	Parameters limited_numeric_parameters = par_transform.active_ctl2numeric_cp(limited_active_ctl_parameters);
//	//this can be optimized to just compute init_numeric_parameters for those parameters at their limits
//	Parameters init_numeric_pars = par_transform.active_ctl2numeric_cp(init_active_ctl_pars);
//	Parameters upgrade_numeric_pars = par_transform.active_ctl2numeric_cp(upgrade_active_ctl_pars);
//	for (auto &ipar : limited_numeric_parameters)
//	{
//		name = &(ipar.first);
//		p_limit = ipar.second;
//		p_init = init_numeric_pars.get_rec(*name);
//		p_upgrade = upgrade_numeric_pars.get_rec(*name);
//		tmp_limit = (p_limit - p_init) / (p_upgrade - p_init);
//		if (tmp_limit < limit_factor)
//		{
//			limit_factor = tmp_limit;
//			limit_parameter_name = *name;
//			limit_type = limit_type_map[*name];
//		}
//	}
//	if (limit_factor == 0.0)
//	{
//		cout << endl <<  "WARNING: zero-length upgrade vector resulting from parameter bounds enforcement" << endl;
//		file_manager.rec_ofstream() << "WARNING: zero-length upgrade vector resulting from parameter bounds enforcement" << endl;
//	}
//	// Apply limit factor to numeric PEST upgrade parameters
//	if (limit_factor != 1.0)
//	{
//		for (auto &ipar : upgrade_numeric_pars)
//		{
//			name = &(ipar.first);
//			p_init = init_numeric_pars.get_rec(*name);
//			ipar.second = p_init + (ipar.second - p_init) *  limit_factor;
//		}
//	}
//	//Convert newly limited parameters to their derivative state
//	upgrade_active_ctl_pars = par_transform.numeric2active_ctl_cp(upgrade_numeric_pars);
//	// Impose frozen Parameters as they were removed in the beginning
//	for (auto &ipar : frozen_active_ctl_pars)
//	{
//		upgrade_active_ctl_pars[ipar.first] = ipar.second;
//	}
//	return;
//}

PhiComponets SVDSolver::phi_estimate(const ModelRun &base_run, const Jacobian &jacobian, QSqrtMatrix &Q_sqrt, const DynamicRegularization &regul,
	const Eigen::VectorXd &residuals_vec, const vector<string> &obs_names_vec,
	const Parameters &base_run_active_ctl_par, const Parameters &freeze_active_ctl_pars,
	DynamicRegularization &regul_scheme, bool scale_upgrade)
{
	Parameters upgrade_ctl_del_pars;
	Parameters grad_ctl_del_pars;
	Parameters new_pars;

	typedef void(SVDSolver::*UPGRADE_FUNCTION) (const Jacobian &jacobian, const QSqrtMatrix &Q_sqrt, const DynamicRegularization &regul,
		const Eigen::VectorXd &Residuals, const vector<string> &obs_name_vec,
		const Parameters &base_ctl_pars, const Parameters &prev_frozen_ctl_pars,
		double lambda, Parameters &ctl_upgrade_pars, Parameters &upgrade_ctl_del_pars,
		Parameters &grad_ctl_del_pars);

	UPGRADE_FUNCTION calc_lambda_upgrade = &SVDSolver::calc_lambda_upgrade_vec_JtQJ;


	(*this.*calc_lambda_upgrade)(jacobian, Q_sqrt, regul, residuals_vec, obs_names_vec,
		base_run_active_ctl_par, freeze_active_ctl_pars, 0, new_pars, upgrade_ctl_del_pars,
		grad_ctl_del_pars);

	//Don't limit parameters as this is just an estimate
	//limit_parameters_ip(base_run_active_ctl_par, new_pars,
	//	limit_type, freeze_active_ctl_pars, true);

	Parameters new_ctl_pars = par_transform.active_ctl2ctl_cp(new_pars);
	Parameters delta_par = par_transform.active_ctl2numeric_cp(new_pars)
		- par_transform.active_ctl2numeric_cp(base_run_active_ctl_par);
	delta_par.erase(freeze_active_ctl_pars);
	vector<string> numeric_par_names = delta_par.get_keys();
	VectorXd delta_par_vec = transformable_2_eigen_vec(delta_par, numeric_par_names);
	Eigen::SparseMatrix<double> jac = jacobian.get_matrix(obs_names_vec, numeric_par_names);
	VectorXd delta_obs_vec = jac * delta_par_vec;
	//Transformable delta_obs(obs_names_vec, delta_obs_vec);
	Observations projected_obs = base_run.get_obs();
	Observations full_delta_obs(projected_obs);
	full_delta_obs.update_without_clear(obs_names_vec,delta_obs_vec);
	projected_obs += full_delta_obs;

	PhiComponets proj_phi_comp = base_run.get_obj_func_ptr()->get_phi_comp(projected_obs, new_ctl_pars, regul_scheme);
	return proj_phi_comp;
}




/** WFFAC, made safe to divide by.
 *
 * The weight search steps by multiplying and DIVIDING by wffac. wffac comes from the control
 * file, and DynamicRegularization::set_zero() leaves it at 0, so "mu / wffac" is a division by
 * zero - it returns inf, and the max(inf, wfmin) that follows keeps it. That is how an infinite
 * regularization weight factor reaches the rec file.
 *
 * Only values that cannot step the search are replaced: zero, negative, and non-finite. A wffac
 * between 0 and 1 is left alone - it makes for a slow or reversed search but it is arithmetic
 * the user asked for, and it produces a finite answer.
 */
static double safe_wffac(double wffac, ostream& os)
{
	if (isfinite(wffac) && (wffac > 0.0))
		return wffac;
	const double fallback = 1.3;   // the documented default
	os << "    WARNING: WFFAC is " << wffac << ", which cannot be used to step the weight search"
	   << endl << "             (dividing by it yields an infinite weight factor). Using "
	   << fallback << " for this iteration." << endl;
	return fallback;
}

void SVDSolver::dynamic_weight_adj(const ModelRun &base_run, const Jacobian &jacobian, QSqrtMatrix &Q_sqrt,
	const Eigen::VectorXd &residuals_vec, const vector<string> &obs_names_vec,
	const Parameters &base_run_active_ctl_par, const Parameters &freeze_active_ctl_pars)
{
	ostream &os = file_manager.rec_ofstream();

	double phimlim = regul_scheme_ptr->get_phimlim();
	double fracphim = regul_scheme_ptr->get_fracphim();
	double wfmin = regul_scheme_ptr->get_wfmin();
	double wfmax = regul_scheme_ptr->get_wfmax();
	double wffac = safe_wffac(regul_scheme_ptr->get_wffac(), file_manager.rec_ofstream());
	// read here, at point of use, so ++reg_use_achievable_target is live per iteration
	const bool use_achievable_target = pest_scenario.get_pestpp_options().get_reg_use_achievable_target();
	double mu_cur = regul_scheme_ptr->get_weight();
	double wftol = regul_scheme_ptr->get_wftol();
	int max_iter = regul_scheme_ptr->get_max_reg_iter();
	Parameters new_pars;
	vector<MuPoint> mu_vec;
	mu_vec.resize(4);

	// Equalize Reqularization Groups if IREGADJ = 1
	std::unordered_map<std::string, double> regul_grp_weights;
	auto reg_grp_phi = base_run.get_obj_func_ptr()->get_group_phi(base_run.get_obs(), base_run.get_ctl_pars(),
		DynamicRegularization::get_unit_reg_instance(), PhiComponets::OBS_TYPE::REGUL);
	double avg_reg_grp_phi = 0;
	for (const auto &igrp : reg_grp_phi)
	{
		avg_reg_grp_phi += igrp.second;
	}
	if (reg_grp_phi.size() > 0)
	{
		avg_reg_grp_phi /= reg_grp_phi.size();
	}
	if (avg_reg_grp_phi>0)
	{
		for (const auto &igrp : reg_grp_phi)
		{
			if (igrp.second > 0)
			{
				regul_grp_weights[igrp.first] = sqrt(avg_reg_grp_phi / igrp.second);
			}
		}
	}
	regul_scheme_ptr->set_regul_grp_weights(regul_grp_weights);

	DynamicRegularization tmp_regul_scheme = *regul_scheme_ptr;
	PhiComponets phi_comp_cur = base_run.get_obj_func_ptr()->get_phi_comp(base_run.get_obs(), base_run.get_ctl_pars(), *regul_scheme_ptr);
	double target_phi_meas_frac = phi_comp_cur.meas * fracphim;
	double target_phi_meas = max(phimlim, target_phi_meas_frac);

	// -- the achievable floor -------------------------------------------------------------
	//
	// FRACPHIM and PHIMLIM cooperate while phi is descending: the throttle governs far away,
	// phimlim takes over near the goal. Neither has a notion of "phi has STOPPED improving",
	// and that is the gap. Once phi plateaus above phimlim the target stays at fracphim*phi -
	// permanently out of reach - and the only lever the weight search has is the weight, so it
	// drives it to wfmin every iteration and the regularization objective is annihilated.
	//
	// Measured on a case with phimlim 45x below the attainable phi: meas phi 50 -> 0.789 ->
	// 0.0692 -> 0.045 -> 0.045 -> 0.045 while regul phi went 39.8 -> 249 -> 42.8 -> 0.293 ->
	// 0.002 -> 1.4e-05 and the weight fell 1 -> 3.2e-07. Regularization silently switched off.
	//
	// So: never ask for a bigger cut than the last iteration actually delivered. This can only
	// RELAX the target, never tighten it, so a run that was converging is unaffected - when
	// progress beats fracphim the throttle still governs.
	// Only when phi has genuinely STALLED - not merely when it moved slower than FRACPHIM
	// asked. Slow-but-converging is the case where phimlim is still reachable and the throttle
	// is doing its job; relaxing there would raise the target above an attainable phimlim and
	// under-fit. The pathology this exists for is the plateau, where the ratio pins at 1.
	const double stall_ratio = 0.99;
	// ...and only where FRACPHIM is the BINDING term, i.e. phi is still far enough above
	// phimlim that the throttle - not phimlim - is setting the target. That is exactly the
	// region where the open-loop demand can run away. Once phimlim binds, the run has reached
	// its goal and phi oscillating around it (ratio slightly above 1) is convergence, not a
	// stall; relaxing there would raise the target above an attainable phimlim.
	const bool fracphim_binds = (target_phi_meas_frac > phimlim);
	double achievable_target = -1.0;
	if (use_achievable_target && fracphim_binds && (prev_meas_phi > 0.0) &&
		(last_phi_ratio >= stall_ratio))
	{
		achievable_target = phi_comp_cur.meas * min(1.0, max(fracphim, last_phi_ratio));
		if (achievable_target > target_phi_meas)
		{
			os << "    Note: measurement phi has STALLED (" << last_phi_ratio
			   << " of its previous value) while the target is still " << fracphim
			   << " of current phi." << endl
			   << "          Relaxing this iteration's target from " << target_phi_meas
			   << " to " << achievable_target << " so the weight search is not driven toward"
			   << endl << "          wfmin chasing an unreachable target." << endl;
			target_phi_meas = achievable_target;
		}
	}

	os << endl << "    ---  Solving for regularization weight factor   ---   " << endl;
	os << "    Starting regularization weight factor      : " << mu_cur << endl;
	os << "    Starting measurement objective function    : " << phi_comp_cur.meas << endl;
	os << "    Starting regularization objective function : " << phi_comp_cur.regul << endl;
	os << endl << "    Target measurement objective function      : " << target_phi_meas << endl << endl;
	cout << "    ---  Solving for regularization weight factor   ---   " << endl;
	cout << "    Starting regularization weight factor      : " << mu_cur << endl;
	cout << "    Starting measurement objective function    : " << phi_comp_cur.meas << endl;
	cout << "    Starting regularization objective function : " << phi_comp_cur.regul << endl;
	cout << "    Target measurement objective function      : " << target_phi_meas << endl << endl;

	for (auto &i_mu : mu_vec)
	{
		i_mu.target_phi_meas = target_phi_meas;
	}
	PhiComponets proj_phi_cur = phi_estimate(base_run, jacobian, Q_sqrt, *regul_scheme_ptr, residuals_vec, obs_names_vec,
		base_run_active_ctl_par, freeze_active_ctl_pars, *regul_scheme_ptr);
	double f_cur = proj_phi_cur.meas - target_phi_meas;

	if (f_cur < 0)
	{
		mu_vec[0].set(mu_cur, proj_phi_cur);
		double mu_new = mu_vec[0].mu * wffac;
		mu_new = max(wfmin, mu_new);
		mu_new = min(mu_new, wfmax);
		tmp_regul_scheme.set_weight(mu_new);
		PhiComponets phi_proj_new = phi_estimate(base_run, jacobian, Q_sqrt, tmp_regul_scheme, residuals_vec, obs_names_vec,
			base_run_active_ctl_par, freeze_active_ctl_pars, tmp_regul_scheme);
		mu_vec[3].set(mu_new, phi_proj_new);
	}
	else
	{
		mu_vec[3].set(mu_cur, proj_phi_cur);
		double mu_new = mu_vec[3].mu * wffac;
		mu_new = max(wfmin, mu_new);
		mu_new = min(mu_new, wfmax);
		tmp_regul_scheme.set_weight(mu_new);
		PhiComponets phi_proj_new = phi_estimate(base_run, jacobian, Q_sqrt, tmp_regul_scheme, residuals_vec, obs_names_vec,
			base_run_active_ctl_par, freeze_active_ctl_pars, tmp_regul_scheme);
		mu_vec[0].set(mu_new, phi_proj_new);
	}

	// make sure f[0] and f[3] bracket the solution

	int i;
	for (i = 0; i < max_iter; ++i)
	{
		if (mu_vec[0].f() < 0)
		{
			break;
		}
		else
		{
			mu_vec[3] = mu_vec[0];
			mu_vec[0].mu = max(mu_vec[0].mu / wffac, wfmin);
			tmp_regul_scheme.set_weight(mu_vec[0].mu);
			mu_vec[0].phi_comp = phi_estimate(base_run, jacobian, Q_sqrt, tmp_regul_scheme, residuals_vec, obs_names_vec,
				base_run_active_ctl_par, freeze_active_ctl_pars, tmp_regul_scheme);
			mu_vec[0].print(os);
			os << endl;
			cout << "    ...solving for optimal weight factor : " << setw(6) << mu_vec[0].mu << endl << flush;
			//mu_vec[0].print(cout);
			//cout << endl;
		}
		if (mu_vec[0].mu <= wfmin) break;
	}

	for (; i < max_iter; ++i)
	{
		if (mu_vec[3].f() > 0)
		{
			break;
		}
		else
		{
			mu_vec[0] = mu_vec[3];
			mu_vec[3].mu = min(mu_vec[3].mu * wffac, wfmax);
			tmp_regul_scheme.set_weight(mu_vec[3].mu);
			mu_vec[3].phi_comp = phi_estimate(base_run, jacobian, Q_sqrt, tmp_regul_scheme, residuals_vec, obs_names_vec,
				base_run_active_ctl_par, freeze_active_ctl_pars, tmp_regul_scheme);
			mu_vec[3].print(os);
			os << endl;
			//mu_vec[0].print(cout);
			//cout << endl;
			cout << "    ...solving for optimal weight factor : " << setw(6) << mu_vec[3].mu << endl << flush;
		}
		if (mu_vec[3].mu >= wfmax) break;
	}

	double tau = (sqrt(5.0) - 1.0) / 2.0;
	double lw = mu_vec[3].mu - mu_vec[0].mu;
	mu_vec[1].mu = mu_vec[0].mu + (1.0 - tau) * lw;
	tmp_regul_scheme.set_weight(mu_vec[1].mu);
	mu_vec[1].phi_comp = phi_estimate(base_run, jacobian, Q_sqrt, tmp_regul_scheme, residuals_vec, obs_names_vec,
		base_run_active_ctl_par, freeze_active_ctl_pars, tmp_regul_scheme);

	mu_vec[2].mu = mu_vec[3].mu - (1.0 - tau) * lw;
	tmp_regul_scheme.set_weight(mu_vec[2].mu);
	mu_vec[2].phi_comp = phi_estimate(base_run, jacobian, Q_sqrt, tmp_regul_scheme, residuals_vec, obs_names_vec,
		base_run_active_ctl_par, freeze_active_ctl_pars, tmp_regul_scheme);

	if (mu_vec[0].f() > 0)
	{
		auto min_mu = (mu_vec[0] < mu_vec[3]) ? mu_vec[0] : mu_vec[3];
		os << "    ---  target NOT attainable at any weight in [wfmin, wfmax]  ---   " << endl
		   << "         (the target lies beyond the lowest weight the search could reach;\n"
		   << "          using the closest weight found - see the discrepancy below)" << endl;
		min_mu.print(os);
		os << endl;
		cout << "    ---  target NOT attainable at any weight  ---   " << endl;
		min_mu.print(cout);
		cout << endl;
		double m = (mu_vec[0] < mu_vec[3]) ? mu_vec[0].mu : mu_vec[3].mu;
		regul_scheme_ptr->set_weight(m);
	}
	else if (mu_vec[3].f() < 0)
	{
		auto min_mu = (mu_vec[0] < mu_vec[3]) ? mu_vec[0] : mu_vec[3];
		os << "    ---  target NOT attainable at any weight in [wfmin, wfmax]  ---   " << endl
		   << "         (the target lies beyond the highest weight the search could reach;\n"
		   << "          using the closest weight found - see the discrepancy below)" << endl;
		min_mu.print(os);
		os << endl;
		cout << "    ---  target NOT attainable at any weight  ---   " << endl;
		min_mu.print(cout);
		cout << endl;
		double m = (mu_vec[0] < mu_vec[3]) ? mu_vec[0].mu : mu_vec[3].mu;
		regul_scheme_ptr->set_weight(m);
	}

	else
	{
		// its own counter, not the shared `i`. the two bracketing loops above run off the same
		// counter, so whatever they used came straight out of the refinement budget - and on a
		// hard problem bracketing eats nearly all of it. measured on ies_10par_xsec: the weight
		// ratio was exactly 1.3^-19 on back to back iterations, meaning 19 of the 20 went to
		// bracketing downward and refinement got at most one pass.
		//
		// this only runs when bracketing already succeeded (both failure branches above return
		// with a fallback weight), so giving it a full budget doesnt let a failed search go on
		// longer. and it breaks on wftol below, so it stops when it has converged instead of
		// always burning max_iter.
		for (int j = 0; j < max_iter; ++j)
		{
			if (abs(mu_vec[0].f()) > abs(mu_vec[3].f()) && mu_vec[0].f() < 0)
			{
				mu_vec[0] = mu_vec[1];
				mu_vec[1] = mu_vec[2];
				lw = mu_vec[3].mu - mu_vec[0].mu;
				mu_vec[2].mu = mu_vec[3].mu - (1.0 - tau) * lw;
				tmp_regul_scheme.set_weight(mu_vec[2].mu);
				mu_vec[2].phi_comp = phi_estimate(base_run, jacobian, Q_sqrt, tmp_regul_scheme, residuals_vec, obs_names_vec,
					base_run_active_ctl_par, freeze_active_ctl_pars, tmp_regul_scheme);
			}
			else
			{
				mu_vec[3] = mu_vec[2];
				mu_vec[2] = mu_vec[1];
				lw = mu_vec[3].mu - mu_vec[0].mu;
				mu_vec[1].mu = mu_vec[0].mu + (1.0 - tau) * lw;
				tmp_regul_scheme.set_weight(mu_vec[1].mu);
				mu_vec[1].phi_comp = phi_estimate(base_run, jacobian, Q_sqrt, tmp_regul_scheme, residuals_vec, obs_names_vec,
					base_run_active_ctl_par, freeze_active_ctl_pars, tmp_regul_scheme);
			}

			auto min_mu = std::min_element(mu_vec.begin(), mu_vec.end());
			min_mu->print(os);
			os << endl;
			//mu_vec[0].print(cout);
			//cout << endl;
			cout << "    ...solving for optimal weight factor : " << setw(6) << min_mu->mu << endl << flush;
			if (min_mu->error_frac() <= wftol) break;
		}
		auto min_mu = std::min_element(mu_vec.begin(), mu_vec.end());

		// Only a success if the refinement actually met wftol. It used to print "found"
		// either way, which is why an unreachable target read as normal operation for years.
		const bool converged = (min_mu->error_frac() <= wftol);
		const string headline = converged
			? "    ---  optimal regularization weight factor found  ---   "
			: "    ---  weight search did NOT converge (wftol not met)  ---   ";
		os << headline << endl;
		min_mu->print(os);
		os << endl;
		cout << headline << endl;
		min_mu->print(cout);
		cout << endl;
		double new_mu = std::min_element(mu_vec.begin(), mu_vec.end())->mu;
		regul_scheme_ptr->set_weight(new_mu);
	}

	// -- standing diagnosis ----------------------------------------------------------------
	//
	// The failure this catches is silent by nature: phi stops improving, the target stays out
	// of reach, and the weight walks down to its floor one iteration at a time while every
	// message reads like normal operation. Name it plainly instead.
	{
		const double new_w = regul_scheme_ptr->get_weight();
		const bool no_progress = (prev_meas_phi > 0.0) &&
			(phi_comp_cur.meas >= prev_meas_phi * 0.999);
		const bool at_floor = (new_w <= wfmin * 10.0);
		const bool collapsing = (new_w < mu_cur * 0.5);
		if (no_progress && (collapsing || at_floor))
		{
			stringstream ss;
			ss << endl
			   << "    WARNING: measurement phi did not improve this iteration (" << prev_meas_phi
			   << " -> " << phi_comp_cur.meas << ") yet the target is " << target_phi_meas
			   << "," << endl
			   << "             so the weight search has nothing left to trade and is driving the"
			   << endl
			   << "             regularization weight down (" << mu_cur << " -> " << new_w << ").";
			if (at_floor)
				ss << endl << "             The weight is at or near WFMIN: regularization is now"
				   << " effectively DISABLED.";
			ss << endl
			   << "             PHIMLIM (" << phimlim << ") is likely below the phi this problem"
			   << " can attain." << endl
			   << "             Consider raising PHIMLIM toward an achievable fit"
			   << (use_achievable_target ? "" : ", or setting ++reg_use_achievable_target(true)")
			   << "." << endl;
			os << ss.str();
			cout << ss.str();
		}
	}

	// remember what this iteration started from, so the next one knows what was achievable
	if (prev_meas_phi > 0.0)
		last_phi_ratio = phi_comp_cur.meas / prev_meas_phi;
	prev_meas_phi = phi_comp_cur.meas;

	os << endl;
}

/**
 * @brief Save frozen pars.
 *
 * @param fout Description.
 * @param frozen_pars Description.
 * @param id Description.
 */
 void SVDSolver::save_frozen_pars(std::ostream &fout, const Parameters &frozen_pars, int id)
 {
		 fout << "frozen_parameter_set_begin  " << id << endl;
		 fout << frozen_pars;
		 fout << "frozen_parameter_set_end  " << id << endl;
		 fout.flush();
 }

/**
 * @brief Read frozen pars.
 *
 * @param fin Description.
 * @param id Description.
 *
 * @return Description.
 */
 Parameters SVDSolver::read_frozen_pars(std::istream &fin, int id)
 {
	 Parameters fz_pars;
	 string line;
	 vector<string> tokens;
	 double value;
	 int cur_read_id = 0;
	 bool failed = true;

	 while (getline(fin, line))
	 {
		strip_ip(line);
		tokens.clear();
		tokenize(line, tokens);

		if (tokens[0] == "frozen_parameter_set_begin")
		{
			fz_pars.clear();
		}
		else if (tokens[0] == "frozen_parameter_set_end")
		{
			failed = false;
			convert_ip(tokens[1], cur_read_id);
			if (cur_read_id == id)
			{
				break;
			}
			else
			{
				failed = true;
			}
		}
		else
		{
			convert_ip(tokens[2], value);
			fz_pars.insert(tokens[0], value);
		}
	 }
	 if (failed)
	 {
		 throw PestError("Error: reading past end of frozen parameter file (SVDSolver::read_frozen_pars)");
	 }
	 return fz_pars;
 }
