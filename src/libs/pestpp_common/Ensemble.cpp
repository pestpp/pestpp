/**
 * @file Ensemble.cpp
 * @brief Implementation of Ensemble.
 */
#include <random>
#include <iomanip>
#include <unordered_set>
#include <unordered_map>
#include <string_view>
#include <iterator>
#include <limits>
#include "Ensemble.h"
#include "RestartController.h"
#include "utilities.h"
#include "ParamTransformSeq.h"
#include "ObjectiveFunc.h"
#include "RedSVD-h.h"
#include "covariance.h"
#include "PerformanceLog.h"
#include "system_variables.h"
#include "pest_data_structs.h"
#include "eigen_tools.h"
#include "Transformable.h"

Ensemble::Ensemble(Pest *_pest_scenario_ptr, std::mt19937* _rand_gen_ptr): pest_scenario_ptr(_pest_scenario_ptr),
rand_gen_ptr(_rand_gen_ptr)
{
}

/**
 * @brief Ensemble.
 *
 * @param _pest_scenario_ptr Description.
 *
 * @return Description.
 */
Ensemble::Ensemble(Pest* _pest_scenario_ptr): pest_scenario_ptr(_pest_scenario_ptr)
{
}

/**
 * @brief Try align other rows.
 *
 * @param performance_log Description.
 * @param other Description.
 *
 * @return Description.
 */
bool Ensemble::try_align_other_rows(PerformanceLog* performance_log, Ensemble& other)
{
	map<string, int> other_real_map = other.get_real_map(), this_real_map = get_real_map();
	bool need_to_align = false;
	for (const auto& item : this_real_map)
	{
		//if even one realization name is not common, we are done here
		auto orm_it = other_real_map.find(item.first);
		if (orm_it == other_real_map.end())
			return false;
		//if this realization name is not at the same location then we do need to reorder
		if (item.second != orm_it->second)
			need_to_align = true;
	}
	//if we made it to here and need_to_align is false, then two ensembles are already row aligned
	if (!need_to_align)
		return false;
	performance_log->log_event("Ensemble::try_align_other_rows(): reorderig other ensemble");
	other.reorder(real_names, vector<string>(),true);
	return true;
}

/**
 * @brief Check for dups.
 */
void Ensemble::check_for_dups()
{
	vector<string> dups;
	set<string> names;
	for (auto &n : var_names)
	{
		if (names.find(n) != names.end())
			dups.push_back(n);
		names.insert(n);
	}

	names.clear();
	for (auto &n : real_names)
	{
		if (names.find(n) != names.end())
			dups.push_back(n);
		names.insert(n);
	}

	if (dups.size() > 0)
	{
		throw_ensemble_error("duplicate var/real names in ensemble: ", dups);
	}

}

/**
 * @brief Reserve.
 *
 * @param _real_names Description.
 * @param _var_names Description.
 */
void Ensemble::reserve(vector<string> _real_names, vector<string> _var_names)
{
	reals.resize(_real_names.size(), _var_names.size());
	reals.setZero();
	var_names = std::move(_var_names);
	real_names = std::move(_real_names);
	org_real_names = real_names;
}

void Ensemble::reserve(const vector<string>& _real_names, const SharedNames& _var_names)
{
	reals.resize(_real_names.size(), _var_names.size());
	reals.setZero();
	var_names = _var_names;
	real_names = _real_names;
	org_real_names = real_names;
}

/**
 * @brief Zeros like.
 *
 * @param nrows Description.
 *
 * @return Description.
 */
Ensemble Ensemble::zeros_like(int nrows)
{
	if (nrows < 0)
		nrows = real_names.size();
	Eigen::MatrixXd new_reals = Eigen::MatrixXd::Zero(nrows, var_names.size());

	vector<string> new_real_names;
	for (int i = 0; i < nrows; i++)
		new_real_names.push_back(real_names[i]);

	ParameterEnsemble new_en(pest_scenario_ptr, rand_gen_ptr);
	new_en.from_eigen_mat(new_reals, new_real_names, var_names);
	return new_en;

}

/**
 * @brief Broadcast vec2mat.
 *
 * @param other_var_names Description.
 * @param mat Description.
 */
void Ensemble::broadcast_vec2mat(const vector<string>& other_var_names, const Eigen::MatrixXd& mat)
{
	//todo

}

/**
 * @brief Replace col vals.
 *
 * @param other_var_names Description.
 * @param mat Description.
 */
void Ensemble::replace_col_vals(const vector<string>& other_var_names, const Eigen::MatrixXd& mat)
{

	if (shape().first != mat.rows())
		throw_ensemble_error("Ensemble::replace_col_vals(): first dimensions don't match");

	map<string, int> this_varmap, other_varmap;
	for (int i = 0; i < var_names.size(); i++)
		this_varmap[var_names[i]] = i;

	vector<string> missing;
	set<string> svnames(var_names.begin(), var_names.end());
	set<string>::iterator end = svnames.end();
	for (int i = 0; i < other_var_names.size(); i++)
	{
		if (svnames.find(other_var_names[i]) == end)
			missing.push_back(other_var_names[i]);
		other_varmap[other_var_names[i]] = i;
	}
	if (missing.size() > 0)
		throw_ensemble_error("Ensemble::replace_col_vals(): the following var names in other were not found", missing);
	for (auto& ovm : other_varmap)
	{
		reals.col(this_varmap[ovm.first]) = mat.col(ovm.second);
	}
}


/**
 * @brief Add 2 row ip.
 *
 * @param real_name Description.
 * @param row_vec Description.
 */
void Ensemble::add_2_row_ip(const string& real_name,const Eigen::VectorXd& row_vec)
{
    if (shape().second != row_vec.size())
        throw_ensemble_error("Ensemble::add_2_row_ip(): dimensions don't match");

    map<string,int> real_map = get_real_map();
    auto rm_it = real_map.find(real_name);
    if (rm_it == real_map.end())
    {
        throw_ensemble_error("Ensemble::add_2_row_ip(): real name '"+real_name+"' not found");
    }
    reals.row(rm_it->second) += row_vec;
}

/**
 * @brief Add 2 cols ip.
 *
 * @param other_var_names Description.
 * @param mat Description.
 */
void Ensemble::add_2_cols_ip(const vector<string> &other_var_names, const Eigen::MatrixXd &mat)
{
	
	if (shape().first != mat.rows())
		throw_ensemble_error("Ensemble::add_2_cols_ip(): first dimensions don't match");
	
	map<string, int> this_varmap, other_varmap;
	for (int i = 0; i < var_names.size(); i++)
		this_varmap[var_names[i]] = i;
	
	vector<string> missing;
	set<string> svnames(var_names.begin(), var_names.end());
	set<string>::iterator end = svnames.end();
	for (int i = 0; i < other_var_names.size(); i++)
	{
		if (svnames.find(other_var_names[i]) == end)
			missing.push_back(other_var_names[i]);
		other_varmap[other_var_names[i]] = i;
	}
	if (missing.size() > 0)
		throw_ensemble_error("Ensemble::add_2_cols_ip(): the following var names in other were not found", missing);
	for (auto &ovm : other_varmap)
	{
		reals.col(this_varmap.at(ovm.first)) += mat.col(ovm.second);
	}
}


/**
 * @brief Add 2 cols ip.
 *
 * @param other Description.
 */
void Ensemble::add_2_cols_ip(Ensemble &other)
{
	//add values to (a subset of the) columns of reals
	if (shape().first != other.shape().first)
	throw_ensemble_error("Ensemble::add_2_cols_ip(): first dimensions don't match");
	vector<string> other_real_names = other.get_real_names();
	vector<string> mismatch;
	for (int i = 0; i < shape().first; i++)
	{
		if (other_real_names[i] != real_names[i])
			mismatch.push_back(real_names[i]);

	}
	if (mismatch.size() > 0)
	throw_ensemble_error("the following real_names don't match other", mismatch);
	const vector<string>& other_var_names = other.get_var_names();
	add_2_cols_ip(other_var_names, other.get_eigen());

}


/**
 * @brief Draw thread function.
 *
 * @param id Description.
 * @param worker Description.
 * @param num_reals Description.
 * @param ies_verbose Description.
 * @param idx_map Description.
 * @param std_map Description.
 * @param eptr Description.
 */
void draw_thread_function(int id, DrawThread &worker, int num_reals, int ies_verbose, map<string, int> idx_map, map<string, double> std_map, exception_ptr &eptr)
{
	try
	{
		worker.work(id, num_reals, ies_verbose, idx_map, std_map);
	}
	catch (...)
	{
		eptr = current_exception();
	}

	return;
}


void Ensemble::draw(int num_reals, Covariance cov, Transformable &tran, const vector<string> &draw_names,
	const map<string, vector<string>> &grouper, PerformanceLog *plog, int level)
{
	//draw names should be "active" var_names (nonzero weight obs and not fixed/tied pars)
	//just a quick sanity check...
	//if ((draw_names.size() > 50000) && (!cov.isdiagonal()))
	//	cout << "  ---  Ensemble::draw() warning: non-diagonal cov used to draw for lots of variables...this might run out of memory..." << endl << endl;

	//matrix to hold the standard normal draws
	Eigen::MatrixXd draws(num_reals, draw_names.size());

	draws.setZero();
	

	//make sure the cov is aligned
	if (cov.get_col_names() != draw_names)
		cov = cov.get(draw_names);
    if (level > 3)
        cout << "cov:" << cov << endl;
	//make standard normal draws
	plog->log_event("making standard normal draws");
	//RedSVD::sample_gaussian(draws);
	for (int i = 0; i < num_reals; i++)
	{
		for (int j = 0; j < draw_names.size(); j++)
		{
			draws(i, j) = draw_standard_normal(*rand_gen_ptr);
		}
	}

	if (level > 2)
	{
		ofstream f("standard_normal_draws.dat");
		f << draws << endl;
		f.close();
		if (level > 3)
        {
		    cout << "standard normal draws: " << draws << endl;
        }
	}
	//Eigen::MatrixXd draws_temp = draws;

	Eigen::VectorXd std = cov.e_ptr()->diagonal().cwiseSqrt();
	map<string, double> std_map;
	for (int i = 0; i < std.size(); i++)
	{
		std_map[var_names[i]] = std(i);
	}
	//if diagonal cov, then scale by std
	if (cov.isdiagonal())
	{
		plog->log_event("scaling by std");

		for (int j = 0; j < draw_names.size(); j++)
		{
			//cout << var_names[j] << " , " << std(j) << endl;
			draws.col(j) *= std(j);
		}
	}
	//if not diagonal, eigen decomp of cov then project the standard normal draws
	else
	{

		if (grouper.size() > 0)
		{
			stringstream ss;
			ss.str("");
			ss << "...drawing by group" << endl;
			plog->log_event(ss.str());
			cout << ss.str();
			map<string, int> idx_map;
			
			for (int i = 0; i < var_names.size(); i++)
				idx_map[var_names[i]] = i;
			vector<string> group_keys;
			for (const auto& gi : grouper)
				group_keys.push_back(gi.first);
			DrawThread worker(plog, cov, &draws, group_keys, grouper);
			int num_threads = pest_scenario_ptr->get_pestpp_options().get_ies_num_threads();
			//if ((num_threads <= 0) || (group_keys.size() == 1))
			//jwhite 23 dec 2020 - something is up with the multithreaded draw (and its a really mem pig)
			//so turning it off
			worker.work(0, num_reals, level, idx_map, std_map);
		}
		else
		{
			int ncomps = draw_names.size();
			stringstream ss;
			ss << "Randomized Eigen decomposition of full cov using " << ncomps << " components";
			plog->log_event(ss.str());
			double fac = cov.e_ptr()->diagonal().minCoeff();
			ss.str("");
			ss << "min variance: " << fac;
			RedSVD::RedSymEigen<Eigen::SparseMatrix<double>> eig(*cov.e_ptr()* (1.0 / fac));
			//dirty trick alert: apply the abs to make sure all eigen values are positive - nasty!
			Eigen::MatrixXd proj = (eig.eigenvectors() * (fac * eig.eigenvalues()).cwiseAbs().cwiseSqrt().asDiagonal());


			if (level > 2)
			{
				ofstream f("cov_eigenvectors.dat");
				f << eig.eigenvectors() << endl;
				f.close();
				f.open("cov_sqrt_evals.dat");
				f << (fac * eig.eigenvalues()).cwiseAbs().cwiseSqrt() << endl;
				f.close();
				f.open("cov_projection_matrix.dat");
				f << proj << endl;
				f.close();
			}

			//project each standard normal draw in place
			plog->log_event("projecting realizations");
			/*for (int i = 0; i < num_reals; i++)
			{
				draws.row(i) = proj * draws.row(i).transpose();
			}*/
			draws = proj * draws.transpose();
			draws.transposeInPlace();
		}
	}

	//check for invalid values
	plog->log_event("checking realization for invalid values");
	bool found_invalid = false;
	int iv = 0;
	for (int j = 0; j < draw_names.size(); j++)
	{
		iv = 0;
		for (int i = 0; i < num_reals; i++)
		{


			if (OperSys::double_is_invalid(draws(i, j)))
			{
				found_invalid = true;
				iv++;
                if (level>2)
                    cout << "invalid: " << draw_names[j] << ": " << draws(i,j) << endl;
			}

		}
		if ((level>2) && (iv > 0))
		{
			cout << iv << " invalid values found for " << draw_names[j] << endl;

		}
	}



	real_names = get_generic_real_names(num_reals);

	org_real_names = real_names;
	//add the mean values - using the Transformable instance (initial par value or observed value)
	plog->log_event("resizing reals matrix");
	reals.resize(num_reals, var_names.size());
	reals.setZero(); // zero-weighted obs and fixed/tied pars get zero values here.
	plog->log_event("filling reals matrix and adding mean values");
	vector<string>::const_iterator start = draw_names.begin(), end=draw_names.end(), name;
	set<string> dset(draw_names.begin(), draw_names.end());
	map<string, int> dmap;
	for (int i = 0; i < draw_names.size(); i++)
		dmap[draw_names[i]] = i;
	for (int j = 0; j < var_names.size(); j++)
	{
		//int jj;
		//name = find(start, end, var_names[j]);
		//if (name != end)
		//{
		//	jj = name - start;
		//	reals.col(j) = draws.col(jj).array() + tran.get_rec(var_names[j]);
		//}
		if (dset.find(var_names[j]) != dset.end())
		{
			//Eigen::MatrixXd temp = draws.col(dmap[var_names[j]]);
			//double dtemp = tran.get_rec(var_names[j]);
			reals.col(j) = draws.col(dmap[var_names[j]]).array() + tran.get_rec(var_names[j]);
		}
	}
	if (found_invalid)
	{
		to_csv("trouble.csv");
		throw_ensemble_error("invalid values in realization draws - trouble.csv written");
	}
}

/**
 * @brief Get generic real names.
 *
 * @param num_reals Description.
 *
 * @return Description.
 */
vector<string> Ensemble::get_generic_real_names(int num_reals)
{
	//form some realization names
	vector<string> rnames;
	stringstream ss;
	for (int i = 0; i < num_reals; i++)
	{
		ss.str("");
		ss << i;
		rnames.push_back(ss.str());
	}
	return rnames;
}

/**
 * @brief Get empirical cov matrices.
 *
 * @param file_manager_ptr Description.
 *
 * @return Description.
 */
pair<Covariance,Covariance> Ensemble::get_empirical_cov_matrices(FileManager* file_manager_ptr)
{
	//Eigen::MatrixXd rmat = get_obs_resid(oe, false); //dont apply ineq constraints
	//ObservationEnsemble(Pest *_pest_scenario_ptr, Eigen::MatrixXd _reals, vector<string> _real_names, vector<string> _var_names);
	//the empirical covariance, and the schafer-strimmer (2005) shrinkage of its off-diagonals
	//toward zero.  both are worked out from the mean-centred values, with n-1
	Eigen::MatrixXd anom = get_eigen_anomalies();
	double num_reals = static_cast<double>(shape().first);
	Eigen::MatrixXd ercov = (anom.transpose() * anom) / (num_reals - 1.0);
	Covariance rcov(var_names, ercov.sparseView());
	Eigen::VectorXd wij;
	double wij_sum = 0;
	double demon = 0;
	for (int i = 0; i < ercov.rows(); i++)
	{
		for (int j = 0; j < ercov.cols(); j++)
		{
			if (i == j)
				continue;
			demon = demon + (ercov(i, j) * ercov(i, j));
		}
	}
	for (int i = 0; i < shape().second; i++)
	{
		for (int j = 0; j < shape().second; j++)
		{
			if (i == j)
				continue;
			wij = anom.col(i).cwiseProduct(anom.col(j));
			wij_sum = wij_sum + (wij.array() - wij.mean()).square().sum();
			
		}
	}
	double scale = (num_reals / ((num_reals - 1.) * (num_reals - 1.) * (num_reals - 1.))) * wij_sum;
	//no off-diagonals to shrink means full shrinkage; the factor stays between 0 and 1
	scale = (demon > 0.0) ? scale / demon : 1.0;
	scale = min(1.0, max(0.0, scale));
		
	Covariance rcov_diag;
	rcov_diag.from_diagonal(rcov);
	Eigen::MatrixXd shrunk = rcov_diag.e_ptr()->toDense();
	Eigen::MatrixXd t = (rcov_diag.e_ptr()->toDense().array() * scale) + (rcov.e_ptr()->toDense().array() * (1. - scale));
	Covariance rcov_shrunk(rcov.get_row_names(), t.sparseView());

	return pair<Covariance,Covariance> (rcov,rcov_shrunk);
}

/**
 * @brief Get diagonal cov matrix.
 *
 * @return Description.
 */
Covariance Ensemble::get_diagonal_cov_matrix()
{
	//build an empirical diagonal covariance matrix from the realizations


	Eigen::MatrixXd meandiff = get_eigen_anomalies();
	double var;
	vector<Eigen::Triplet<double>> triplets;
	double num_reals = double(reals.rows());
	for (int j = 0; j < var_names.size(); j++)
	{
		//calc variance for this var_name
		//from the anomalies, not the raw values (that was the mean square, not the variance)
		var = (meandiff.col(j).cwiseProduct(meandiff.col(j))).sum() / max(num_reals - 1.0, 1.0);
		//if (var == 0.0)
		if (var <=1.0e-30)
		{
			stringstream ss;
			ss << "invalid variance for ensemble variable: " << var_names[j] << ": " << var;
			throw_ensemble_error(ss.str());

		}
		triplets.push_back(Eigen::Triplet<double>(j, j, var));
	}

	//allocate and fill a spare Eigen matrix
	Eigen::SparseMatrix<double> mat;
	mat.conservativeResize(triplets.size(), triplets.size());
	mat.setFromTriplets(triplets.begin(), triplets.end());

	return Covariance(var_names, mat, Covariance::MatType::DIAGONAL);
}

/**
 * @brief Get eigen anomalies.
 *
 * @param on_real Description.
 *
 * @return Description.
 */
Eigen::MatrixXd Ensemble::get_eigen_anomalies(string on_real)
{
	return get_eigen_anomalies(vector<string>(),vector<string>(),on_real);
}

/**
 * @brief Get eigen anomalies.
 *
 * @param _real_names Description.
 * @param _var_names Description.
 * @param on_real Description.
 *
 * @return Description.
 */
Eigen::MatrixXd Ensemble::get_eigen_anomalies(const vector<string> &_real_names, const vector<string> &_var_names, string on_real)
{
	//get a matrix this is the differences of var_names  realized values from the mean realized value

	//the new Eigen matrix
	Eigen::MatrixXd _reals;
	if ((_real_names.size() == 0) && (_var_names.size() == 0))
		_reals = reals;
	else {
        _reals = get_eigen(_real_names, _var_names);
    }


	map<int, double> center_on_map;
	if (on_real.size() > 0)
	{
		//cheap median approx - doesn't deal with mean of the two middle elements if even 
		if (pest_utils::upper_cp(on_real) == MEDIAN_CENTER_ON_NAME)
		{
			int half_size = _reals.rows() / 2;
			vector<double> d(_reals.rows());
			vector<double>::iterator begin;
			vector<double>::iterator end;
			vector<double>::iterator half;
			vector<double>::iterator half_minus_one;
			double half_val;
			bool even = _reals.rows() % 2 == 0;

			for (int i = 0; i < _reals.cols(); i++)
			{
				d = eigenvec_2_stlvec(_reals.col(i));
				begin = d.begin();
				end = d.end();
				half = d.begin() + half_size;
				half_minus_one = half - 1;
				nth_element(begin,half,end);
				half_val = *half;
				if (even)
				{
					nth_element(begin, half_minus_one, end);
					center_on_map[i] = (half_val + *half_minus_one) / 2.0;
				}
				else
					center_on_map[i] = half_val;
			}
				

		}
		else
		{
			int idx;
			if (_real_names.size() > 0) {

                vector<string>::const_iterator it = find(_real_names.begin(), _real_names.end(), on_real);
                if (it == _real_names.end())
                    throw runtime_error("Ensemble::get_eigen_mean_diff() error: 'on_real' not found: " + on_real);
                idx = distance(_real_names.begin(), it);
            }
			else
            {
                vector<string>::iterator it = find(real_names.begin(), real_names.end(), on_real);
                if (it == real_names.end())
                    throw runtime_error("Ensemble::get_eigen_mean_diff() error: 'on_real' not found: " + on_real);
                idx = distance(real_names.begin(), it);
            }
			for (int i = 0; i < _reals.cols(); i++)
				center_on_map[i] = _reals(idx, i);
		}
	}
	else
	{
		for (int j = 0; j < _reals.cols(); j++)
			center_on_map[j] = _reals.col(j).mean();
	}

	//process each var name
	//double mean;
	int s = _reals.rows();
	for (int j = 0; j < _reals.cols(); j++)
	{
		//mean = _reals.col(j).mean();
		//Eigen::MatrixXd temp = _reals.col(j);
		_reals.col(j) = _reals.col(j) - (Eigen::VectorXd::Ones(s) * center_on_map[j]);
		//temp = _reals.col(j);
		//cout << temp << endl;
	}
	return _reals;
}

/**
 * @brief Get mean stl var vector.
 *
 * @return Description.
 */
vector<double> Ensemble::get_mean_stl_var_vector()
{
	vector<double> mean_vec;
	mean_vec.reserve(var_names.size());
	for (int j = 0; j < reals.cols(); j++)
	{
		mean_vec.push_back(reals.col(j).mean());
	}
	return mean_vec;
}

/**
 * @brief Fill moment maps.
 *
 * @param mean_map Description.
 * @param std_map Description.
 */
void Ensemble::fill_moment_maps(map<string, double>& mean_map, map<string, double>& std_map)
{
    mean_map.clear();
    std_map.clear();
	Eigen::VectorXd mean = reals.colwise().mean();
	Eigen::MatrixXd mean_diff = get_eigen_anomalies();
	//std = mean_diff.array().pow(2).colwise().sum().sqrt();
	//the sample standard deviation (n-1), the same as get_diagonal_cov_matrix()
	Eigen::VectorXd std = (mean_diff.array() * mean_diff.array()).colwise().sum().sqrt() / sqrt((double)max((int)real_names.size() - 1, 1));
	int i = 0;
	for (auto& name : var_names)
	{
		mean_map.insert(make_pair(name,mean[i]));
		std_map.insert(make_pair(name,std[i]));
		i++;
	}
}

//pair<map<string, double>, map<string, double>>  Ensemble::get_moment_maps(const vector<string> &_real_names)
//{
//	Eigen::VectorXd mean, std;
//	if (_real_names.size() == 0)
//	{
//		mean = reals.colwise().mean();
//		Eigen::MatrixXd mean_diff = get_eigen_anomalies();
//		//std = mean_diff.array().pow(2).colwise().sum().sqrt();
//		std = (mean_diff.array() * mean_diff.array()).colwise().sum().sqrt();
//	}
//	else
//	{
//		mean = get_eigen(_real_names,vector<string>()).colwise().mean();
//		Eigen::MatrixXd mean_diff = get_eigen_anomalies(_real_names,vector<string>());
//		//std = mean_diff.array().pow(2).colwise().sum().sqrt();
//		std = (mean_diff.array() * mean_diff.array()).colwise().sum().sqrt();
//	}
//	map<string, double> mean_map, std_map;
//	string name;
//	for (int i = 0; i < reals.cols(); i++)
//	{
//		name = var_names[i];
//		mean_map[name] = mean[i];
//		std_map[name] = std[i];
//	}
//	return pair<map<string, double>, map<string, double>>(mean_map,std_map);
//}

/**
 * @brief Replace col.
 *
 * @param var_name Description.
 * @param vec Description.
 * @param update_map Description.
 */
void Ensemble::replace_col(string var_name, Eigen::VectorXd& vec, bool update_map)
{
	int icol = var_names.find(var_name);
	if (icol < 0)
		throw_ensemble_error("replace_col(): var_name not found: " + var_name);
	if (vec.size() != reals.rows())
	{
		stringstream ss;
		ss << "replace_col(): vec of length " << vec.size() << " not aligned with reals first dimen " << reals.rows();
		throw_ensemble_error(ss.str());
	}
	reals.col(icol) = vec;
}

//Ensemble Ensemble::get_mean()
//{
//	Ensemble new_en(pest_scenario_ptr);
//	new_en.app
//
//}

/**
 * @brief From eigen mat.
 *
 * @param _reals Description.
 * @param _real_names Description.
 * @param _var_names Description.
 */
void Ensemble::from_eigen_mat(Eigen::MatrixXd _reals, const vector<string> &_real_names, const vector<string> &_var_names)
{
	//create a new Ensemble from components
	if (_reals.rows() != _real_names.size())
		throw_ensemble_error("Ensemble.from_eigen_mat() rows != real_names.size");
	if (_reals.cols() != _var_names.size())
		throw_ensemble_error("Ensemble.from_eigen_mat() cols != var_names.size");
	reals = _reals;
	view_guard.invalidate();
	var_names = _var_names;
	real_names = _real_names;
	org_real_names = real_names;
}

/**
 * @brief Set eigen.
 *
 * @param _reals Description.
 */
void Ensemble::set_eigen(Eigen::MatrixXd _reals)
{
	///reset the reals matrix attribute
	if (_reals.rows() != real_names.size())
		throw_ensemble_error("Ensemble.set_reals() rows != real_names.size");
	if (_reals.cols() != var_names.size())
		throw_ensemble_error("Ensemble.set_reals() cols != var_names.size");
	reals = _reals;
	view_guard.invalidate();
}


/**
 * @brief Reorder.
 *
 * @param _real_names Description.
 * @param _var_names Description.
 * @param update_org_real_names Description.
 */
void Ensemble::reorder(const vector<string> &_real_names, const vector<string> &_var_names, bool update_org_real_names)
{
	//reorder inplace
	reals = get_eigen(_real_names, _var_names);
	if (_var_names.size() != 0)
		var_names = _var_names;
	if (_real_names.size() != 0)
	{
		real_names = _real_names;
		if (update_org_real_names)
			org_real_names = _real_names;
	}
}

/**
 * @brief Drop rows.
 *
 * @param row_idxs Description.
 * @param update_org_real_names Description.
 */
void Ensemble::drop_rows(const vector<int> &row_idxs, bool update_org_real_names)
{
	//vector<int>::const_iterator start = row_idxs.begin(), end = row_idxs.end();
	set<int> sdrop_rows(row_idxs.begin(), row_idxs.end());
	set<int>::iterator end = sdrop_rows.end();
	vector<string> keep_names;
	for (int ireal = 0; ireal < reals.rows(); ireal++)
		if (sdrop_rows.find(ireal) == end)
			keep_names.push_back(real_names[ireal]);
	if (keep_names.size() == 0)
		reals = Eigen::MatrixXd();
	else
		reals = get_eigen(keep_names, vector<string>());
	real_names = keep_names;
	if (update_org_real_names)
		org_real_names = keep_names;
}

/**
 * @brief Drop rows.
 *
 * @param drop_names Description.
 * @param update_org_real_names Description.
 */
void Ensemble::drop_rows(const vector<string> &drop_names, bool update_org_real_names)
{
	vector<string> keep_names;
	//vector<string>::const_iterator start = drop_names.begin(), end = drop_names.end();
	set<string> sdrop_names(drop_names.begin(), drop_names.end());
	set<string>::iterator end = sdrop_names.end();
	for (auto &n : real_names)
		if (sdrop_names.find(n) == end)
			keep_names.push_back(n);
	if (keep_names.size() == 0)
		reals = Eigen::MatrixXd();
	else
		reals = get_eigen(keep_names, vector<string>());
	real_names = keep_names;
	if (update_org_real_names)
		org_real_names = keep_names;

}

/**
 * @brief Drop cols.
 *
 * @param drop_names Description.
 */
void Ensemble::drop_cols(const vector<string>& drop_names)
{
	vector<string> keep_names;
	set<string> sdrop_names(drop_names.begin(), drop_names.end());
	set<string>::iterator end = sdrop_names.end();
	//vector<string>::const_iterator start = drop_names.begin(), end = drop_names.end();
	for (auto& n : var_names)
		//if (find(start, end, n) == end)
		if (sdrop_names.find(n) == end)
			keep_names.push_back(n);
	if (keep_names.size() == 0)
		reals = Eigen::MatrixXd();
	else
		reals = get_eigen(vector<string>(), keep_names);
	var_names = keep_names;

}



/**
 * @brief Keep rows.
 *
 * @param row_idxs Description.
 */
void Ensemble::keep_rows(const vector<int> &row_idxs)
{
	vector<int>::const_iterator start = row_idxs.begin(), end = row_idxs.end();
	vector<string> keep_names;
	for (int ireal = 0; ireal < reals.rows(); ireal++)
		if (find(start, end, ireal) != end)
			keep_names.push_back(real_names[ireal]);
	/*reals = get_eigen(keep_names, vector<string>());
	real_names = keep_names;*/
	keep_rows(keep_names);
}

/**
 * @brief Keep rows.
 *
 * @param keep_names Description.
 */
void Ensemble::keep_rows(const vector<string> &keep_names)
{
	//make sure all names are in real_names
	vector<string>::const_iterator start = real_names.begin(), end = real_names.end();
	vector<string> missing;
	for (auto &n : keep_names)
		if (find(start, end, n) == end)
			missing.push_back(n);
	if (missing.size() > 0)
		throw_ensemble_error("Ensemble::keep_rows() error: the following real names not found: ", missing);
	//get_eigen() takes an empty row list as "all rows", so an empty keep list has to be
	//handled here or the matrix keeps every row while the names are cleared
	if (keep_names.size() == 0)
	{
		reals.resize(0, reals.cols());
		real_names.clear();
		return;
	}
	reals = get_eigen(keep_names, vector<string>());
	real_names = keep_names;
}


/**
 * @brief Get eigen.
 *
 * @param row_names Description.
 * @param col_names Description.
 * @param update_vmap Description.
 *
 * @return Description.
 */
Eigen::MatrixXd Ensemble::get_eigen(const vector<string>& row_names, const vector<string>& col_names, bool update_vmap)
{
	//get a dense eigen matrix from reals by row and col names
	vector<string> missing_rows,missing_cols;
	//vector<string>::iterator iter, start = real_names.begin(), end = real_names.end();
	vector<int> row_idxs, col_idxs;

	//check for missing
	vector<string> missing;

	if (row_names.size() > 0)
	{
		map<string, int> real_map;
		for (int i = 0; i < real_names.size(); i++)
			real_map[real_names[i]] = i;
		map<string,int>::iterator end = real_map.end();
		//set<string> real_set(real_names.begin(), end = real_names.end());
		//set<string>::iterator end = real_set.end();
		for (auto& name : row_names)
		{
			auto it = real_map.find(name);
			if (it == end)
				missing.push_back(name);
			else
				row_idxs.push_back(it->second);
		}
		if (missing.size() > 0)
			throw_ensemble_error("Ensemble.get_eigen() error: the following realization names were not found:", missing);
	}
	if (col_names.size() > 0)
	{
		//when only a few columns are wanted from a lot of names (like the weighted obs out of
		//millions of obs) and the name lookup hasn't been built, scan the names once against
		//a small lookup of the wanted columns instead of building the big one.
		//update_vmap is kept for callers but doesn't change anything now.
		if ((!var_names.has_lookup()) && (col_names.size() * 4 < var_names.size()))
		{
			std::unordered_map<std::string_view, int> want;
			want.reserve(col_names.size());
			for (int j = 0; j < col_names.size(); j++)
				want.emplace(std::string_view(col_names[j]), j);
			vector<int> found(col_names.size(), -1);
			int ivar = 0;
			for (auto& name : var_names)
			{
				auto it = want.find(std::string_view(name));
				//first one wins if a name is in there twice
				if ((it != want.end()) && (found[it->second] < 0))
					found[it->second] = ivar;
				ivar++;
			}
			for (int j = 0; j < col_names.size(); j++)
			{
				int icol = found[j];
				//a name asked for twice only went in the small lookup once
				if (icol < 0)
				{
					auto it = want.find(std::string_view(col_names[j]));
					if (it != want.end())
						icol = found[it->second];
				}
				if (icol < 0)
					missing.push_back(col_names[j]);
				else
					col_idxs.push_back(icol);
			}
		}
		else
		{
			for (auto& name : col_names)
			{
				int icol = var_names.find(name);
				if (icol < 0)
					missing.push_back(name);
				else
					col_idxs.push_back(icol);
			}
		}
		if (missing.size() > 0)
			throw_ensemble_error("Ensemble.get_eigen() error: the following variable names were not found:", missing);
	}


	Eigen::MatrixXd mat;

	// only mess with columns, keep rows the same
	if (row_names.size() == 0)
	{
		if (missing_cols.size() > 0)
			throw_ensemble_error("Ensemble.get_eigen() the following col_names not found:", missing_cols);
		mat.resize(real_names.size(), col_names.size());
		int j = 0;
		for (auto &jj : col_idxs)
		{
			mat.col(j) = reals.col(jj);
			j++;
		}
		return mat;
	}

	// only mess with rows, keep cols the same
	if (col_names.size() == 0)
	{
		if (missing_rows.size() > 0)
			throw_ensemble_error("Ensemble.get_eigen() the following row_names not found:", missing_rows);
		mat.resize(row_names.size(), var_names.size());
		int i = 0;
		for (auto &ii : row_idxs)
		{
			mat.row(i) = reals.row(ii);
			i++;
		}
		return mat;
	}

	//the slow one where we are rearranging rows and cols
	if (missing_rows.size() > 0)
		throw_ensemble_error("Ensemble.get_eigen() the following row_names not found:", missing_rows);

	if (missing_cols.size() > 0)
		throw_ensemble_error("Ensemble.get_eigen() the following col_names not found:", missing_cols);
	mat.resize(row_names.size(), col_names.size());
	int i=0, j=0;
	for (auto &ii : row_idxs)
	{
		j = 0;
		for (auto &jj : col_idxs)
		{
			//cout << i << ',' << j << ';' << ii << ',' << jj << endl;
			mat(i, j) = reals(ii, jj);
			j++;
		}
		i++;
	}
	return mat;

}


/**
 * @brief To csv.
 *
 * @param file_name Description.
 */
void Ensemble::to_csv(string file_name)
{
	///write the ensemble to a csv file
	ofstream csv(file_name);
	if (!csv.good())
	{
		throw_ensemble_error("Ensemble.to_csv() error opening csv file " + file_name + " for writing");
	}
	csv << setprecision(pest_scenario_ptr->get_pestpp_options().get_ensemble_output_precision());
	if (pest_scenario_ptr->get_pestpp_options().get_ies_csv_by_reals())
	{
		to_csv_by_reals(csv);
	}
	else
	{
		to_csv_by_vars(csv);
	}
	csv.close();
}

/**
 * @brief To csv by vars.
 *
 * @param csv Description.
 * @param write_header Description.
 */
void Ensemble::to_csv_by_vars(ofstream &csv, bool write_header)
{
	if (write_header)
		csv << "var_name";
	
	//for (int ireal = 0; ireal < reals.rows(); ireal++)
	int ireal = 0;
	map<string, int> real_map;
	for (int i = 0; i < real_names.size(); i++)
		real_map[real_names[i]] = i;
	map<string, int>::iterator end = real_map.end();
	vector<string> names = org_real_names;
	if (names.size() == 0)
		names = real_names;
	for (auto rname : names)
	{
		if (real_map.find(rname) == end)
			continue;

		ireal = real_map[rname];
		if (write_header)
			csv << ',' << pest_utils::lower_cp(real_names[ireal]);
	}
	if (write_header)
		csv << endl;
	for (int ivar = 0; ivar < reals.cols(); ivar++)
	{
		csv << pest_utils::lower_cp(var_names[ivar]);
		for (auto rname : names)
		{
			if (real_map.find(rname) == end)
				continue;
			ireal = real_map[rname];
			csv << ',' << reals.block(ireal, ivar, 1, 1);
		}
		csv << endl;
	}
}

/**
 * @brief To csv by reals.
 *
 * @param csv Description.
 * @param write_header Description.
 */
void Ensemble::to_csv_by_reals(ofstream &csv, bool write_header)
{
	if (write_header)
	{
		csv << "real_name";
		for (auto& vname : var_names)
			csv << ',' << pest_utils::lower_cp(vname);
		csv << endl;
	}
	//for (int ireal = 0; ireal < reals.rows(); ireal++)
	int ireal = 0;
	map<string, int> real_map;
	for (int i = 0; i < real_names.size(); i++)
		real_map[real_names[i]] = i;
	map<string, int>::iterator end = real_map.end();
	vector<string> names = org_real_names;
	if (names.size() == 0)
		names = real_names;

	for (auto rname : names)
	{
		if (real_map.find(rname) == end)
			continue;
		ireal = real_map[rname];
		csv << pest_utils::lower_cp(real_names[ireal]);
		for (int ivar=0; ivar < reals.cols(); ivar++)
		{
			csv << ',' << reals.block(ireal, ivar,1,1);
		}
		csv << endl;
	}

}

const vector<string> Ensemble::get_real_names(vector<int> &indices)
{
	//returns a subset of real_names by int index
	vector<string> names;
	for (auto &i : indices)
	{
		names.push_back(real_names[i]);
	}
	return names;
}

/**
 * @brief Get real vector.
 *
 * @param ireal Description.
 *
 * @return Description.
 */
Eigen::VectorXd Ensemble::get_real_vector(int ireal)
{
	//get a row vector from reals by index
	if (ireal >= shape().first)
	{
		stringstream ss;
		ss << "Ensemble::get_real_vector() : ireal (" << ireal << ") >= reals.shape[0] (" << ireal << ")";
		throw_ensemble_error(ss.str());
	}
	return reals.row(ireal);
}


/**
 * @brief Get var vector.
 *
 * @param var_name Description.
 *
 * @return Description.
 */
Eigen::VectorXd Ensemble::get_var_vector(const string& var_name)
{
	int icol = var_names.find(var_name);
	if (icol < 0)
		throw_ensemble_error("Ensemble::get_var_vector(): var_name not found: " + var_name);
	return reals.col(icol);

}

/**
 * @brief Get real vector.
 *
 * @param real_name Description.
 *
 * @return Description.
 */
Eigen::VectorXd Ensemble::get_real_vector(const string &real_name)
{
	//get a row vector from reals by realization name
	int idx = find(real_names.begin(), real_names.end(), real_name) - real_names.begin();
	if (idx >= real_names.size())
	{
		stringstream ss;
		ss << "Ensemble::get_real_vector() real_name '" << real_name << "' not found";
		throw_ensemble_error(ss.str());
	}
	return get_real_vector(idx);
}

/**
 * @brief Get real map.
 *
 * @param real_name Description.
 * @param forgive Description.
 *
 * @return Description.
 */
map<string,double> Ensemble::get_real_map(string real_name, bool forgive)
{
    map<string,double> real_map;
    vector<string>::iterator idx = find(real_names.begin(), real_names.end(), real_name);
    if (idx == real_names.end())
    {
        if (forgive)
        {
            return real_map;
        }
        else {
            throw_ensemble_error("Ensemble::get_real_map() real name not found:" + real_name);
        }
    }

    int i = idx - real_names.begin();
    for (int j=0;j<reals.cols();j++)
    {
        real_map[var_names[j]] = reals(i,j);
    }
    return real_map;

}

/**
 * @brief Update real ip.
 *
 * @param rname Description.
 * @param real Description.
 */
void Ensemble::update_real_ip(const string & rname, Eigen::VectorXd & real)
{
	vector<string>::iterator idx = find(real_names.begin(), real_names.end(), rname);
	if (idx == real_names.end())
	{
		throw_ensemble_error("Ensemble::update_real_ip() real name not found:" + rname);
	}
	//assume real is in order with reals along columns (var names)
	if (real.rows() != reals.cols())
		throw runtime_error("Ensemble::update_real_ip() real has wrong number of entries compared to reals");
	int i = idx - real_names.begin();
	reals.row(i) = real;

}

/**
 * @brief Update var map.
 */
void Ensemble::update_var_map()
{
	//the lookup lives with the (shared) names and always matches them, so this just makes
	//sure it has been built
	var_names.build_lookup();
}

vector<string>& SharedNames::mut()
{
	if (p.use_count() > 1)
		p = std::make_shared<Data>(p->names);
	else
		p->lookup.reset();
	return p->names;
}

const std::unordered_map<std::string_view, int>& SharedNames::get_lookup() const
{
	std::lock_guard<std::mutex> g(p->lookup_lock);
	if (!p->lookup)
	{
		auto lu = std::make_unique<std::unordered_map<std::string_view, int>>();
		lu->reserve(p->names.size());
		int i = 0;
		for (auto& name : p->names)
		{
			//first one wins if a name is in there twice, same as the old map insert()
			lu->emplace(std::string_view(name), i);
			i++;
		}
		p->lookup = std::move(lu);
	}
	return *p->lookup;
}

bool SharedNames::has_lookup() const
{
	std::lock_guard<std::mutex> g(p->lookup_lock);
	return p->lookup != nullptr;
}

void SharedNames::build_lookup() const
{
	get_lookup();
}

int SharedNames::find(const string& name) const
{
	const auto& lu = get_lookup();
	auto it = lu.find(std::string_view(name));
	if (it == lu.end())
		return -1;
	return it->second;
}

map<string, int> SharedNames::to_map() const
{
	map<string, int> m;
	int i = 0;
	for (auto& name : p->names)
	{
		m.insert(make_pair(name, i));
		i++;
	}
	return m;
}

/**
 * @brief Throw ensemble error.
 *
 * @param message Description.
 * @param vec Description.
 */
void Ensemble::throw_ensemble_error(string message, vector<string> vec)
{
	stringstream ss;
	ss << ' ';
	for (auto& v : vec)
		ss << v << endl;
	throw_ensemble_error(message + ss.str());
}

/**
 * @brief Throw ensemble error.
 *
 * @param message Description.
 */
void Ensemble::throw_ensemble_error(string message)
{
	string full_message = "Ensemble Error: " + message;
	cout << endl << endl << full_message << endl << endl;
	//cerr << endl << endl << full_message << endl << endl;
	throw runtime_error(full_message);
}

/**
 * @brief Set real names.
 *
 * @param _real_names Description.
 * @param update_org_names Description.
 */
void Ensemble::set_real_names(vector<string>& _real_names, bool update_org_names)
{
	if (_real_names.size() != real_names.size())
	{
		stringstream ss;
		ss << " set_real_names() _real_names.size(): " << _real_names.size() << " != real_names.size(): " << real_names.size();
		throw_ensemble_error(ss.str());

	}
	real_names = _real_names;
	if (update_org_names)
	{
		org_real_names = real_names;
	}
}



/**
 * @brief Destructor for .
 */
Ensemble::~Ensemble()
{
}

/**
 * @brief Get real map.
 *
 * @return Description.
 */
map<string, int> Ensemble::get_real_map()
{

	map<string, int> real_map;
	for (int i = 0; i < real_names.size(); i++)
		real_map[real_names[i]] = i;
	return real_map;
}

//Ensemble& Ensemble::operator=(const Ensemble& other)
//{
//	if (this != &other)
//	{
//		pest_scenario_ptr = other.pest_scenario_ptr;
//		rand_gen_ptr = other.rand_gen_ptr;
//	}
//	return *this;
//	
//}

/**
 * @brief Prepare csv.
 *
 * @param names Description.
 * @param csv Description.
 * @param forgive Description.
 *
 * @return Description.
 */
pair<map<string,int>, map<string, int>> Ensemble::prepare_csv(const vector<string> &names, ifstream &csv, bool forgive)
{
	//prepare the input csv for reading checks for compatibility with var_names, forgives extra names in csv
	if (!csv.good())
	{
		throw runtime_error("ifstream not good");
	}

	//process the header
	//any missing header labels will be marked to ignore those columns later
	string line;
	vector<string> header_tokens;
	if (!getline(csv, line))
		throw runtime_error("error reading header (first) line from csv file :");
	pest_utils::strip_ip(line);
	pest_utils::upper_ip(line);
	pest_utils::tokenize(line, header_tokens, ",", false);
	
	//read the index labels
	vector<string> index_tokens,tokens;
	int lcount = 1, nerr = 0;
	stringstream ss;
	
	while (getline(csv, line))
	{
		pest_utils::strip_ip(line);
		pest_utils::upper_ip(line);
		tokens.clear();
		pest_utils::tokenize(line, tokens, ",", false);
		if (header_tokens.size() != tokens.size())
		{
			ss << "wrong number of items on line " << lcount << ", expecting " << header_tokens.size() << " but found " << tokens.size() << endl;
			nerr++;
		}
		index_tokens.push_back(tokens[0]);
		lcount++;
	}

	if (nerr > 0)
	{
		string err = ss.str();
		throw_ensemble_error(err);
	}
	
	unordered_set<string> hset;
	bool csv_by_reals = pest_scenario_ptr->get_pestpp_options().get_ies_csv_by_reals();
	if (csv_by_reals)
		hset = unordered_set<string>(header_tokens.begin(), header_tokens.end());
	else
		hset = unordered_set<string>(index_tokens.begin(), index_tokens.end());

	// check for parameter names that in the pest control file but that are missing from the csv file
	
	vector<string> missing_names;
	unordered_set<string>::iterator end = hset.end();
	string name;
	for (auto &_name : names)
		if (hset.find(_name) == end)
			missing_names.push_back(_name);

	if (missing_names.size() > 0)
	{
		stringstream ss;
		if (csv_by_reals)
			ss << missing_names.size() << " names were not found in the csv file header:" << endl;
		else
			ss << missing_names.size() << " names were not found in the first column of the csv file:" << endl;
		cout << "..." << ss.str() << endl;
		for (auto& n : missing_names) {
			ss << n << endl;
		}

		if (!forgive) {
			throw runtime_error(ss.str());
		}
	}

	//a realization name used twice collapses to one entry below, so the matrix would be
	//sized for fewer realizations than the csv holds and the reader would write past its end
	{
		vector<string> rnames;
		if (csv_by_reals)
			rnames = index_tokens;
		else if (header_tokens.size() > 1)
			rnames = vector<string>(header_tokens.begin() + 1, header_tokens.end());
		set<string> seen, dups;
		for (auto& rn : rnames)
			if (!seen.insert(rn).second)
				dups.insert(rn);
		if (dups.size() > 0)
		{
			stringstream dss;
			dss << dups.size() << " realization name(s) used more than once in the csv file:";
			for (auto& d : dups)
				dss << " " << d;
			throw_ensemble_error(dss.str());
		}
	}

	vector<string> header_names;
	map<string, int> header_info,index_info;
	hset.clear();
	hset = unordered_set<string>(names.begin(), names.end());
	end = hset.end();
	if (csv_by_reals)
	{
		for (int i = 0; i < header_tokens.size(); i++)
		{
			if (hset.find(header_tokens[i]) != end)
			{
				header_info[header_tokens[i]] = i;
			}
		}
		for (int i = 0; i < index_tokens.size(); i++)
			index_info[index_tokens[i]] = i;
		real_names = index_tokens;
	}

	else
	{
		for (int i = 0; i < index_tokens.size(); i++)
		{
			if (hset.find(index_tokens[i]) != end)
			{
				index_info[index_tokens[i]] = i;
			}
		}
		//skip the index label
		real_names.clear();
		for (int i = 1; i < header_tokens.size(); i++)
		{
			header_info[header_tokens[i]] = i;
			real_names.push_back(header_tokens[i]);
		}

			
	}
	
	org_real_names = real_names;
	return pair<map<string,int>,map<string,int>> (header_info,index_info);

}

/**
 * @brief Extend cols.
 *
 * @param _reals Description.
 * @param _var_names Description.
 */
void Ensemble::extend_cols(Eigen::MatrixXd &_reals, const vector<string> &_var_names)
{
	//add new columns to reals
	set<string> svar_names(var_names.begin(),var_names.end());
	vector<string> dups;
	for (auto &vname : _var_names)
		if (svar_names.find(vname) != svar_names.end())
			dups.push_back(vname);
	if (dups.size() > 0)
		throw_ensemble_error("extend_cols(): the following var_names are already in the ensemble found: ", dups);
	if (_reals.rows() != reals.rows())
		throw_ensemble_error("extend_cols(): _reals.rows() != reals.rows()");
	int i_this;
	string vname;
	vector<string> new_var_names = var_names;
	new_var_names.insert(new_var_names.end(), _var_names.begin(), _var_names.end());
	reals.conservativeResize(real_names.size(), new_var_names.size());
	for (int i = 0; i < _var_names.size(); i++)
	{
		vname = _var_names[i];
		i_this = var_names.size() + i;
		reals.col(i_this) = _reals.col(i);
	}
	var_names = new_var_names;
	update_var_map();
}

/**
 * @brief Append other rows.
 *
 * @param _real_names Description.
 * @param _reals Description.
 */
void Ensemble::append_other_rows(const vector<string>& _real_names, Eigen::MatrixXd& _reals)
{

	//append rows to the end of reals
	if (_reals.cols() != shape().second)
	{
		if ((reals.cols() == 0) && (var_names.size() == _reals.cols()))
			;
		else
			throw_ensemble_error("append_other_rows(): different number of columns in _reals");
	}
	vector<string> probs;
	set<string> rnames(real_names.begin(), real_names.end());
	set<string>::iterator end = rnames.end();
	for (auto& rname : _real_names)
		//if (find(start, end, rname) != end)
		if (rnames.find(rname) != end)
			probs.push_back(rname);
	if (probs.size() > 0)
		throw_ensemble_error("append_other_rows(): the following _real_names are also in this::real_names: ", probs);
	vector<string> new_real_names = real_names;
	for (auto& rname : _real_names)
	{
		new_real_names.push_back(rname);
		//org_real_names.push_back(rname);
	}
	reals.conservativeResize(new_real_names.size(), var_names.size());

	int iother = 0;
	for (int i = real_names.size(); i < new_real_names.size(); i++)
	{
		reals.row(i) = _reals.row(iother);
		iother++;
	}
	real_names = new_real_names;
}

/**
 * @brief Append other rows.
 *
 * @param other Description.
 * @param reset_org_real_names Description.
 */
void Ensemble::append_other_rows(Ensemble &other, bool reset_org_real_names)
{
	//append rows to the end of reals
	if (other.shape().second != shape().second)
		throw_ensemble_error("append_other_rows(): different number of var_names in other");
	vector<string> probs;
	set<string> vnames(var_names.begin(), var_names.end());
	//vector<string>::iterator start = var_names.begin(), end = var_names.end();
	set<string>::iterator end = vnames.end();
	for (auto &vname : other.get_var_names())
		//if (find(start, end, vname) == end)
		if (vnames.find(vname) == end)
			probs.push_back(vname);
	if (probs.size() > 0)
		throw_ensemble_error("append_other_rows(): the following other::var_names not in this::var_names: ", probs);
	//start = real_names.begin();
	//end = real_names.end();
	set<string> rnames(real_names.begin(), real_names.end());
	end = rnames.end();
	for (auto &rname : other.get_real_names())
		//if (find(start, end, rname) != end)
		if (rnames.find(rname) != end)
			probs.push_back(rname);
	if (probs.size() > 0)
		throw_ensemble_error("append_other_rows(): the following other::real_names are also in this::real_names: ", probs);
	vector<string> new_real_names = real_names;
	for (auto &rname : other.get_real_names())
	{
		new_real_names.push_back(rname);
		//org_real_names.push_back(rname);
	}
	reals.conservativeResize(new_real_names.size(), var_names.size());

	//the other ensemble can have the same columns in another order, so they are matched by name
	vector<string> this_var_names = get_var_names();
	bool same_order = (other.get_var_names() == this_var_names);
	Eigen::MatrixXd other_reals;
	if (!same_order)
		other_reals = other.get_eigen(vector<string>(), this_var_names);
	int iother = 0;
	for (int i = real_names.size(); i < new_real_names.size(); i++)
	{
		if (same_order)
			reals.row(i) = other.get_real_vector(iother);
		else
			reals.row(i) = other_reals.row(iother);
		iother++;
	}
	real_names = new_real_names;
	if (reset_org_real_names)
		org_real_names = real_names;
}

/**
 * @brief Append.
 *
 * @param real_name Description.
 * @param trans Description.
 */
void Ensemble::append(string real_name, const Transformable &trans)
{
	stringstream ss;
	//make sure this real_name isn't ready used
	if (find(real_names.begin(), real_names.end(), real_name) != real_names.end())
	{
		ss << "Ensemble::append() error: real_name '" << real_name << "' already in real_names";
		throw_ensemble_error(ss.str());
	}
	//make sure all var_names are found
	vector<string> keys = trans.get_keys();
	//set<string> tset(keys.begin(), keys.end());
	vector<string> missing;
	Transformable::const_iterator end = trans.end();
	for (auto &n : var_names)
		//if (tset.find(n) == tset.end())
		if (trans.find(n) == end)
			missing.push_back(n);
	if (missing.size() > 0)
	{
		ss.str("");
		ss << "Ensemble::append() error: the following var_names not found: ";
		for (auto &m : missing)
			ss << m << " , ";
		throw_ensemble_error(ss.str());
	}

	reals.conservativeResize(real_names.size() + 1, var_names.size());
	reals.row(real_names.size()) = trans.get_data_eigen_vec(var_names);
	real_names.push_back(real_name);
	if (find(org_real_names.begin(),org_real_names.end(),real_name) == org_real_names.end())
		org_real_names.push_back(real_name);
}

/**
 * @brief Append.
 *
 * @param real_name Description.
 * @param vec Description.
 */
void Ensemble::append(string real_name, const Eigen::VectorXd& vec)
{
    stringstream ss;
    //make sure this real_name isn't ready used
    if (find(real_names.begin(), real_names.end(), real_name) != real_names.end())
    {
        ss << "Ensemble::append() error: real_name '" << real_name << "' already in real_names";
        throw_ensemble_error(ss.str());
    }
    if (vec.size() != reals.cols())
    {
        ss.str("");
        ss << "Ensemble::append() vector size (" << vec.size() << ") != number of columns (" << reals.cols() << ")";
        throw_ensemble_error(ss.str());
    }

    reals.conservativeResize(real_names.size() + 1, var_names.size());
    reals.row(real_names.size()) = vec;
    real_names.push_back(real_name);
    if (find(org_real_names.begin(),org_real_names.end(),real_name) == org_real_names.end())
        org_real_names.push_back(real_name);
}

/**
 * @brief Replace.
 *
 * @param idx Description.
 * @param trans Description.
 * @param real_name Description.
 */
void Ensemble::replace(int idx, const Transformable &trans, string real_name)
{
	stringstream ss;
	
	//make sure all var_names are found
	//vector<string> keys = trans.get_keys();
	//set<string> tset(keys.begin(), keys.end());
	Transformable::const_iterator end = trans.end();
	vector<string> missing;
	for (auto &n : var_names)
		if (trans.find(n) == end)
			missing.push_back(n);
	if (missing.size() > 0)
	{
		ss.str("");
		ss << "Ensemble::append() error: the following var_names not found: ";
		for (auto &m : missing)
			ss << m << " , ";
		throw_ensemble_error(ss.str());
	}

	reals.row(idx) = trans.get_data_eigen_vec(var_names);
	if (real_name.size() > 0)
	{
		//make sure this real_name isn't ready used
		if (find(real_names.begin(), real_names.end(), real_name) != real_names.end())
		{
			ss << "Ensemble::replace() error: real_name '" << real_name << "' already in real_names";
			throw_ensemble_error(ss.str());
		}
		real_names[idx] = real_name;
		org_real_names[idx] = real_name;
	}
}

/**
 * @brief Check for normal.
 *
 * @param context Description.
 */
void Ensemble::check_for_normal(string context)
{
	stringstream ss;
	ss << "realization,variable,value" << endl;
	bool nn_found = false;
	for (int i = 0; i < reals.rows(); i++)
		for (int j = 0; j < reals.cols(); j++)
			if (!isnormal(reals(i, j)) && (reals(i, j) != 0.0))
			{
				double v = reals(i, j);
				ss << real_names[i] << "," << var_names[j] << "," << reals(i,j) << endl;
				nn_found = true;
			}
	if (nn_found)
	{
		ofstream of("ensemble_not_normal.csv");
		of << ss.str();
		of.close();
		ss.str("");
		ss << "Ensemble::check_for_normal() - " << context << " - not normal values found, see file 'ensemble_not_normal.csv'";
		throw_ensemble_error(ss.str());
	}
}

/**
 * @brief To dense.
 *
 * @param file_name Description.
 */
void Ensemble::to_dense(string file_name)
{
    ofstream fout(file_name, ios::binary);
    if (!fout.good())
    {
        throw runtime_error("error opening file for dense binary ensemble:" + file_name);
    }

    vector<string> vnames = var_names;

    // write header
    int tmp = 0;
    fout.write((char*)&tmp, sizeof(tmp));

    pair<string, string> p;
    int n_real = reals.rows();
    int n_var = vnames.size();
    int n = -1 * n_var;
    fout.write((char*)&n, sizeof(n));
    fout.write((char*)&n, sizeof(n));

    //save var names - all the lengths in one write, then all the chars in one write
    vector<int> name_lens(n_var);
    string all_names;
    for (int j = 0; j < n_var; ++j)
    {
        string name = pest_utils::lower_cp(vnames[j]);
        name_lens[j] = name.size();
        all_names += name;
    }
    fout.write((char*)name_lens.data(), sizeof(int) * n_var);
    fout.write(all_names.data(), all_names.size());

    //write matrix - reals is stored by column, so copy a block of reals into row
    //order so each real's values are contiguous and go out in one write.
    //(1000 reals x 1e6 obs: 14.7 s writing value by value, ~8 s this way)
    int block_size = 64;
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> blk;
    for (int r0 = 0; r0 < n_real; r0 += block_size)
    {
        int nb = min(block_size, n_real - r0);
        blk = reals.middleRows(r0, nb);
        for (int i = 0; i < nb; ++i)
        {
            const string& name = real_names[r0 + i];
            tmp = name.size();
            fout.write((char*)&tmp, sizeof(tmp));
            fout.write(name.data(), tmp);
            fout.write((const char*)blk.row(i).data(), sizeof(double) * n_var);
        }
    }
    fout.close();
}


/**
 * @brief To binary.
 *
 * @param file_name Description.
 * @param transposed Description.
 */
void Ensemble::to_binary(string file_name, bool transposed)
{
	ofstream fout(file_name, ios::binary);
	if (!fout.good())
	{
		throw runtime_error("error opening file for binary ensemble:" + file_name);
	}
	int n_var = var_names.size();
	int n_real = real_names.size();
	int n;
	int tmp;
	double data;
	char par_name[200];
	char obs_name[200];

	// write header
	vector<string> too_long;
	for (auto& name : real_names)
		if (name.size() > 200)
			too_long.push_back(name);
	for (auto& name : var_names)
		if (name.size() > 200)
			too_long.push_back(name);
	if (too_long.size() > 0)
		throw_ensemble_error("Ensemble.to_binary(): the following real and/or par names are too long", too_long);
	
	tmp = n_var;
	fout.write((char*)&tmp, sizeof(tmp));
	tmp = n_real;
	fout.write((char*)&tmp, sizeof(tmp));
	
	//write number nonzero elements in jacobian (includes prior information)
	n = reals.size();
	fout.write((char*)&n, sizeof(n));

	//write matrix
	n = 0;
	//map<string, double>::const_iterator found_pi_par;
	//map<string, double>::const_iterator not_found_pi_par;
	//icount = row_idxs + 1 + col_idxs * self.shape[0]
	
	for (int irow = 0; irow < n_real; ++irow)
	{
		for (int jcol = 0; jcol < n_var; ++jcol)
		{
			
			data = reals(irow, jcol);
			fout.write((char*) &(irow), sizeof(irow));
			fout.write((char*) &(jcol), sizeof(jcol));
			fout.write((char*) &(data), sizeof(data));
		}
	}
	
	//save parameter names=
	for (vector<string>::const_iterator b = var_names.begin(), e = var_names.end();
		b != e; ++b) {
		string l = pest_utils::lower_cp(*b);
		pest_utils::string_to_fortran_char(l, par_name, 200);
		fout.write(par_name, 200);
	}

	//save observation and Prior information names
	for (vector<string>::const_iterator b = real_names.begin(), e = real_names.end();
		b != e; ++b) {
		string l = pest_utils::lower_cp(*b);
		pest_utils::string_to_fortran_char(l, obs_name, 200);
		fout.write(obs_name, 200);
	}
	
	//save observation names (part 2 prior information)
	fout.close();
}

/**
 * @brief From binary.
 *
 * @param file_name Description.
 * @param names Description.
 * @param transposed Description.
 *
 * @return Description.
 */
map<string, int> Ensemble::from_binary(string file_name, vector<string> &names, bool transposed)
{
	var_names.clear();
	real_names.clear();
	reals.resize(0, 0);
	bool is_new_format = pest_utils::read_binary(file_name, real_names, var_names.mut(), reals);
	if ((!is_new_format) && (transposed))
	{
		vector<string> temp = real_names;
		real_names = var_names;
		var_names = temp;
		temp.clear();
		reals.transposeInPlace();
	}

	
	map<string, int> header_info;
	for (int i = 0; i < var_names.size(); i++)
		header_info[var_names.at(i)] = i;
	org_real_names = real_names;
	return header_info;
}


/**
 * @brief From binary old.
 *
 * @param file_name Description.
 * @param names Description.
 * @param transposed Description.
 *
 * @return Description.
 */
map<string,int> Ensemble::from_binary_old(string file_name, vector<string> &names, bool transposed)
{
	//load an ensemble from a binary jco-type file.  if transposed=true, reals is transposed and row/col names are swapped for var/real names.
	//needed to store observation ensembles in binary since obs names are 20 chars and par names are 12 chars
	var_names.clear();
	real_names.clear();
	ifstream in;
	in.open(file_name.c_str(), ifstream::binary);
	if (!in.good())
		throw_ensemble_error("Ensemble::from_binary(): error opening binary matrix file: " + file_name);
	int n_col;
	int n_nonzero;
	int n_row;
	int i, j;
	unsigned int n;
	double data;
	
	map<string, int> header_info;

	// read header
	in.read((char*)&n_col, sizeof(n_col));
	in.read((char*)&n_row, sizeof(n_row));
	if (n_col > 0) //throw runtime_error("Ensemble:::from_binary() error: binary matrix file " + file_name + " was produced by deprecated version of PEST");
	{
		char col_name[200];
		char row_name[200];
		// there were two self-assignments here, n_col = n_col and n_row = n_row. they did
		// nothing at all - both values are already what was read from the file just above
		in.read((char*)&n_nonzero, sizeof(n_nonzero));

		// record current position in file
		streampos begin_sen_pos = in.tellg();

		//advance to col names section
		in.seekg(n_nonzero*(sizeof(double) + sizeof(int) + sizeof(int)), ios_base::cur);

		//read col names
		vector<string>* col_names = &var_names.mut();
		vector<string>* row_names = &real_names;
		

		for (int i_rec = 0; i_rec < n_col; ++i_rec)
		{
			in.read(col_name, 200);
			string temp_col = string(col_name, 200);
			pest_utils::strip_ip(temp_col);
			pest_utils::upper_ip(temp_col);
			col_names->push_back(temp_col);
		}
		//read row names
		for (int i_rec = 0; i_rec < n_row; ++i_rec)
		{
			in.read(row_name, 200);
			string temp_row = pest_utils::strip_cp(string(row_name, 200));
			pest_utils::upper_ip(temp_row);
			row_names->push_back(temp_row);
		}

		//make sure that var_names is compatible with names
		if (var_names.size() != names.size())
		{
			set<string> vset(var_names.begin(), var_names.end());
			set<string> nset(names.begin(), names.end());
			vector<string> diff;
			set_symmetric_difference(vset.begin(), vset.end(), nset.begin(), nset.end(), std::back_inserter(diff));
			throw_ensemble_error("the following names are common between the var names in the binary file and the var names expected", diff);
		}

		//return to data section of file
		in.seekg(begin_sen_pos, ios_base::beg);

		reals.resize(n_row, n_col);
		reals.setZero();
		for (int i_rec = 0; i_rec < n_nonzero; ++i_rec)
		{
			in.read((char*)&(i), sizeof(i));
			in.read((char*)&(j), sizeof(j));
			in.read((char*)&(data), sizeof(data));
			reals(i, j) = data;
		}
		in.close();
		
		set<string> vset(var_names.begin(), var_names.end());
		set<string> nset(names.begin(), names.end());
		vector<string> diff;
		set_symmetric_difference(vset.begin(), vset.end(), nset.begin(), nset.end(), std::back_inserter(diff));
		if (diff.size() > 0)
			throw_ensemble_error("the following names are common between the var names in the binary file and the var names expected", diff);
		
		map<string, int> header_info;
		for (int i = 0; i < col_names->size(); i++)
			header_info[col_names->at(i)] = i;
	}
	else
	{
		char col_name[12];
		char row_name[20];
		n_col = -n_col;
		n_row = -n_row;
		if ((n_col > 1e15) || (n_row > 1e15))
			throw_ensemble_error("Ensemble::from_binary() n_col or n_row > 1e15, something is prob wrong");
		in.read((char*)&n_nonzero, sizeof(n_nonzero));

		// record current position in file
		streampos begin_sen_pos = in.tellg();

		//advance to col names section
		in.seekg(n_nonzero*(sizeof(double) + sizeof(int)), ios_base::cur);

		//read col names
		vector<string>* col_names = &var_names.mut();
		vector<string>* row_names = &real_names;
		if (transposed)
		{
			col_names = &real_names;
			row_names = &var_names.mut();
		}

		for (int i_rec = 0; i_rec < n_col; ++i_rec)
		{
			in.read(col_name, 12);
			string temp_col = string(col_name, 12);
			pest_utils::strip_ip(temp_col);
			pest_utils::upper_ip(temp_col);
			col_names->push_back(temp_col);
		}
		//read row names
		for (int i_rec = 0; i_rec < n_row; ++i_rec)
		{
			in.read(row_name, 20);
			string temp_row = pest_utils::strip_cp(string(row_name, 20));
			pest_utils::upper_ip(temp_row);
			row_names->push_back(temp_row);
		}

		//make sure that var_names is compatible with names
		if (var_names.size() != names.size())
		{
			set<string> vset(var_names.begin(), var_names.end());
			set<string> nset(names.begin(), names.end());
			vector<string> diff;
			set_symmetric_difference(vset.begin(), vset.end(), nset.begin(), nset.end(), std::back_inserter(diff));
			throw_ensemble_error("the following names are common between the var names in the binary file and the var names expected", diff);
		}

		//return to sensitivity section of file
		in.seekg(begin_sen_pos, ios_base::beg);

		reals.resize(n_row, n_col);
		reals.setZero();
		for (int i_rec = 0; i_rec < n_nonzero; ++i_rec)
		{
			in.read((char*)&(n), sizeof(n));
			--n;
			in.read((char*)&(data), sizeof(data));
			j = int(n / (n_row)); // column index
			i = (n - n_row * j) % n_row;  //row index
			reals(i, j) = data;
		}
		if (transposed)
			reals.transposeInPlace();
		in.close();

		map<string, int> header_info;
		for (int i = 0; i < col_names->size(); i++)
			header_info[col_names->at(i)] = i;
	}
	return header_info;

}



/**
 * @brief Read csv by reals.
 *
 * @param num_reals Description.
 * @param csv Description.
 * @param header_info Description.
 * @param index_info Description.
 */
void Ensemble::read_csv_by_reals(int num_reals,ifstream &csv, map<string,int> &header_info, map<string,int> &index_info)
{
	if (header_info.size() == 0)
	{
		throw_ensemble_error("Ensemble::read_csv_by_reals() error: header_info is empty");
	}
	//read a csv file to an Ensmeble
	int lcount = 1;
	//vector<vector<double>> vectors;
	double val;
	string line;
	vector<string> tokens;
	string real_id;

	//real_names.clear();
	reals.resize(num_reals, var_names.size());
	reals.setZero();
	int irow = 0;

	map<string, int> var_map;
	for (int i = 0; i < var_names.size(); i++)
		var_map[var_names[i]] = i;

	while (getline(csv, line))
	{
		pest_utils::strip_ip(line);
		tokens.clear();
		pest_utils::tokenize(line, tokens, ",", false);
		if (tokens[tokens.size() - 1].size() == 0)
			tokens.pop_back();

		try
		{
			pest_utils::convert_ip(tokens[0], real_id);
		}
		catch (exception &e)
		{
			stringstream ss;
			ss << "error converting token '" << tokens[0] << "' to <string> real_name on line " << lcount << ": " << line << endl << e.what();
			throw runtime_error(ss.str());
		}
		//real_names.push_back(real_id);
		

		for (auto &hi : header_info)
		{
			try
			{
				//val = pest_utils::convert_cp<double>(tokens[hi.second]);
				val = stod(tokens[hi.second]);
			}
			catch (exception &e)
			{
				stringstream ss;
				ss << "error converting token '" << tokens[hi.second] << "' to double for " << hi.first << " on line " << lcount << " : " << e.what();
				throw runtime_error(ss.str());
			}
			reals(irow, var_map[hi.first]) = val;
		}
		lcount++;
		irow++;

	}
	if (lcount-1 != num_reals)
		throw runtime_error("different number of reals found");
	
}


/**
 * @brief Read csv by vars.
 *
 * @param num_reals Description.
 * @param csv Description.
 * @param header_info Description.
 * @param index_info Description.
 */
void Ensemble::read_csv_by_vars(int num_reals, ifstream &csv, map<string, int> &header_info, map<string, int> &index_info)
{
	//read a csv file to an Ensmeble
	int lcount = 1;
	//vector<vector<double>> vectors;
	double val;
	string line;
	vector<string> tokens;
	string var_name;

	//real_names.clear();
	reals.resize(num_reals, var_names.size());
	reals.setZero();
	int var_idx;

	map<string, int> var_map;
	for (int i = 0; i < var_names.size(); i++)
		var_map[var_names[i]] = i;

	while (getline(csv, line))
	{
		
		pest_utils::strip_ip(line);
		pest_utils::upper_ip(line);
		tokens.clear();
		pest_utils::tokenize(line, tokens, ",", false);
		if (tokens[tokens.size() - 1].size() == 0)
			tokens.pop_back();

		try
		{
			pest_utils::convert_ip(tokens[0], var_name);
		}
		catch (exception &e)
		{
			stringstream ss;
			ss << "error converting token '" << tokens[0] << "' to <string> var_name on line " << lcount << ": " << line << endl << e.what();
			throw runtime_error(ss.str());
		}
		//a row for a name not in the ensemble is skipped (as extra columns are when the csv
		//is by reals).  var_map[] would have handed back column 0 and overwritten it
		auto vit = var_map.find(var_name);
		if (vit == var_map.end())
		{
			lcount++;
			continue;
		}
		var_idx = vit->second;
		for (auto &hi : header_info)
		{
			try
			{
				//val = pest_utils::convert_cp<double>(tokens[hi.second]);
				val = stod(tokens[hi.second]);
			}
			catch (exception &e)
			{
				stringstream ss;
				ss << "error converting token '" << tokens[hi.second] << "' to double for " << hi.first << " on line " << lcount << " : " << e.what();
				throw runtime_error(ss.str());
			}
			reals(hi.second-1, var_idx) = val;
		}
		lcount++;
		

	}
	
}




/**
 * @brief Parameter ensemble.
 *
 * @param _pest_scenario_ptr Description.
 * @param rand_gen_ptr Description.
 *
 * @return Description.
 */
ParameterEnsemble::ParameterEnsemble(Pest *_pest_scenario_ptr, std::mt19937* rand_gen_ptr):Ensemble(_pest_scenario_ptr, rand_gen_ptr)
{
	par_transform = pest_scenario_ptr->get_base_par_tran_seq();
	tstat = transStatus::CTL;
	set_fixed_names();
}

ParameterEnsemble::ParameterEnsemble(Pest *_pest_scenario_ptr, std::mt19937* _rand_gen_ptr, Eigen::MatrixXd _reals,
	vector<string> _real_names, vector<string> _var_names):Ensemble(_pest_scenario_ptr, _rand_gen_ptr)
{
	par_transform = pest_scenario_ptr->get_base_par_tran_seq();
	if (_reals.rows() != _real_names.size())
		throw_ensemble_error("ParameterEnsemble() _reals.rows() != _real_names.size()");
	if (_reals.cols() != _var_names.size())
		throw_ensemble_error("ParameterEnsemble() _reals.cols() != _var_names.size()");
	reals = _reals;
	var_names = _var_names;
	real_names = _real_names;
	org_real_names = _real_names;
	tstat = transStatus::CTL;
	set_fixed_names();
}

/**
 * @brief Parameter ensemble.
 *
 * @param _pest_scenario_ptr Description.
 *
 * @return Description.
 */
ParameterEnsemble::ParameterEnsemble(Pest* _pest_scenario_ptr): 
	Ensemble(_pest_scenario_ptr)
{
	par_transform = pest_scenario_ptr->get_base_par_tran_seq();
	tstat = transStatus::CTL;
	set_fixed_names();
}


/**
 * @brief Draw uniform.
 *
 * @param num_reals Description.
 * @param par_names Description.
 * @param plog Description.
 * @param level Description.
 * @param frec Description.
 */
void ParameterEnsemble::draw_uniform(int num_reals, vector<string> par_names, PerformanceLog* plog, int level, ofstream& frec)
{
	var_names = par_names;
	const ParamTransformSeq& ptrans = pest_scenario_ptr->get_base_par_tran_seq();
	Parameters lb = pest_scenario_ptr->get_ctl_parameter_info().get_low_bnd(par_names);
	Parameters ub = pest_scenario_ptr->get_ctl_parameter_info().get_up_bnd(par_names);
	ptrans.ctl2numeric_ip(lb);
	ptrans.ctl2numeric_ip(ub);
	Parameters dist = ub - lb;
	reals.resize(num_reals, var_names.size());
	reals.setZero();

	vector<double> vals;
	for (int j=0;j<par_names.size();j++)
	{
		vals = uniform_draws(num_reals, lb[par_names[j]], ub[par_names[j]], *rand_gen_ptr);
		reals.col(j) = stlvec_2_eigenvec(vals);
	}

	stringstream ss;
	real_names.clear();
	/*for (int i = 0; i < num_reals; i++)
	{
		ss.str("");
		ss << "member:" << i;
		real_names.push_back(ss.str());
	}*/
	real_names = get_generic_real_names(num_reals);
	org_real_names = real_names;
	tstat = ParameterEnsemble::transStatus::NUM;
}

/**
 * @brief Draw.
 *
 * @param num_reals Description.
 * @param par Description.
 * @param cov Description.
 * @param plog Description.
 * @param level Description.
 * @param frec Description.
 *
 * @return Description.
 */
map<string,double> ParameterEnsemble::draw(int num_reals, Parameters par, Covariance &cov, PerformanceLog *plog, int level, ofstream& frec)
{
	///draw a parameter ensemble
	var_names = pest_scenario_ptr->get_ctl_ordered_adj_par_names(); //only draw for adjustable pars
	vector<string> cov_names = cov.get_col_names();
	set<string> scov_names(cov_names.begin(), cov_names.end());
	var_names.clear();
	for (auto name : pest_scenario_ptr->get_ctl_ordered_adj_par_names())
	{
		if (scov_names.find(name) != scov_names.end())
			var_names.push_back(name);
	}
	
	//Parameters par = pest_scenario_ptr->get_ctl_parameters();
	par_transform.active_ctl2numeric_ip(par);//removes fixed/tied pars
	tstat = transStatus::NUM;
	ParameterGroupInfo pgi = pest_scenario_ptr->get_base_group_info();
	//vector<string> group_names = pgi.get_group_names();
	vector<string> group_names = pest_scenario_ptr->get_ctl_ordered_par_group_names();
	vector<string> vars_in_group,sorted_var_names;
	map<string, vector<string>> grouper;
	sorted_var_names.reserve(var_names.size());
	bool same = true;
	if (pest_scenario_ptr->get_pestpp_options().get_ies_group_draws())
	{
		for (auto &group : group_names)
		{
			vars_in_group.clear();
			for (auto name : var_names)
			{
				if (pgi.get_group_rec(name).name == group)
					vars_in_group.push_back(name);
			}
			if (vars_in_group.size() == 0)
				continue;
			sort(vars_in_group.begin(), vars_in_group.end());
			sorted_var_names.insert(sorted_var_names.end(), vars_in_group.begin(), vars_in_group.end());

			grouper[group] = vars_in_group;
		}

		//check
		if (var_names.size() != sorted_var_names.size())
			throw_ensemble_error("sorted par names not equal to org par names");
		for (int i = 0; i < var_names.size(); i++)
			if (var_names[i] != sorted_var_names[i])
			{
				same = false;
				break;
			}
		if (!same)
		{
			plog->log_event("parameters not grouped by parameter groups, reordering par ensemble");
			cout << "parameters not grouped by parameter groups, reordering par ensemble" << endl;
			var_names = sorted_var_names;
		}
	}
	Ensemble::draw(num_reals, cov, par, var_names, grouper, plog, level);
	/*map<string, int> header_info;
	for (int i = 0; i < var_names.size(); i++)
		header_info[var_names[i]] = i;
	
	ParameterInfo pi = pest_scenario_ptr->get_ctl_parameter_info();
	ParameterRec::TRAN_TYPE ft = ParameterRec::TRAN_TYPE::FIXED;
	for (auto name : pest_scenario_ptr->get_ctl_ordered_par_names() )
	{
		if (pi.get_parameter_rec_ptr(name)->tranform_type == ft)
		{
			fixed_names.push_back(name);
		}
	}*/
	//fill_fixed(header_info);
	//save_fixed();
	vector<string> f;
	pfinfo.set_fixed_names(f);
	if (!same)
	{
		reorder(vector<string>(), var_names);
		//reorder(vector<string>(), pest_scenario_ptr->get_ctl_ordered_adj_par_names());
	}
	map<string, double> norm_map;
	if (pest_scenario_ptr->get_pestpp_options().get_ies_enforce_bounds())
	{
		//dont use the shrinking bounds enforcement - too many chances for zero-length realizations
		norm_map = enforce_bounds(plog, false);
	}
	return norm_map;


}

/**
 * @brief Set pest scenario.
 *
 * @param _pest_scenario Description.
 */
void ParameterEnsemble::set_pest_scenario(Pest *_pest_scenario)
{
	pest_scenario_ptr = _pest_scenario;
	par_transform = pest_scenario_ptr->get_base_par_tran_seq();
	set_fixed_names();
}

/**
 * @brief Set fixed names.
 */
void ParameterEnsemble::set_fixed_names()
{
	vector<string> fixed_names;
	/*ParameterInfo* pi = pest_scenario_ptr->get_ctl_parameter_info_ptr_4_mod();
	for (auto& pname : pest_scenario_ptr->get_ctl_ordered_par_names())
	{
		if (pi->get_parameter_rec_ptr(pname)->tranform_type == ParameterRec::TRAN_TYPE::FIXED)
		{
			fixed_names.push_back(pname);
		}
	}*/
	pfinfo.set_fixed_names(fixed_names);
}

/**
 * @brief Set zeros.
 */
void ParameterEnsemble::set_zeros()
{
	reals.setZero();
}

/**
 * @brief Zeros like.
 *
 * @param nrows Description.
 *
 * @return Description.
 */
ParameterEnsemble ParameterEnsemble::zeros_like(int nrows)
{
	if (nrows < 0)
		nrows = real_names.size();
	Eigen::MatrixXd new_reals = Eigen::MatrixXd::Zero(nrows, var_names.size());
	stringstream ss;
	vector<string> new_real_names;
	for (int i = 0; i < nrows; i++)
        if (i < real_names.size())
		    new_real_names.push_back(real_names[i]);
        else
        {
            ss.str("");
            ss << "zeros_like_real_" << i;
            new_real_names.push_back(ss.str());
        }


	ParameterEnsemble new_en(pest_scenario_ptr, rand_gen_ptr);
	new_en.from_eigen_mat(new_reals, new_real_names, var_names);
	new_en.set_trans_status(get_trans_status());
	return new_en;


}

bool ParameterEnsemble::per_par_transforms()
{
	TranTied* tied_ptr = par_transform.get_tied_ptr();
	if ((tied_ptr != nullptr) && (tied_ptr->get_items().size() > 0))
		return false;
	const TranLog10* log_ptr = par_transform.get_log10_ptr();
	const TranScale* scale_ptr = par_transform.get_scale_ptr();
	const TranOffset* offset_ptr = par_transform.get_offset_ptr();
	const TranFixed* fixed_ptr = par_transform.get_fixed_ptr();
	//anything in the sequences beyond these five and the shortcut doesnt hold
	size_t n_known = (log_ptr ? 1 : 0) + (scale_ptr ? 1 : 0) + (offset_ptr ? 1 : 0) + (fixed_ptr ? 1 : 0) + (tied_ptr ? 1 : 0);
	vector<Transformation*> c2m = par_transform.get_ctl2model_tranformations();
	size_t n_tran = c2m.size() + par_transform.get_ctl2active_ctl_tranformations().size() +
		par_transform.get_active_ctl2numeric_tranformations().size();
	if (n_tran != n_known)
		return false;
	//the shortcut applies scale then offset going to model space
	if ((scale_ptr != nullptr) && (offset_ptr != nullptr))
	{
		auto is = find(c2m.begin(), c2m.end(), (Transformation*)scale_ptr);
		auto io = find(c2m.begin(), c2m.end(), (Transformation*)offset_ptr);
		if (is > io)
			return false;
	}
	return true;
}

map<string,int> ParameterEnsemble::add_runs(RunManagerAbstract *run_mgr_ptr,const vector<int> &real_idxs,
                                         int da_cycle, string additional_tag)
{
	//add runs to the run manager, keyed by realization name so the caller can change
	//ensemble membership before processing
	map<string,int> real_run_ids;

	//get the pars and transform to be in sync with ensemble trans status
	Parameters pars = pest_scenario_ptr->get_ctl_parameters();
	if (tstat == transStatus::NUM)
	{
		par_transform.active_ctl2numeric_ip(pars);
	}
	else if (tstat == transStatus::MODEL)
	{
		par_transform.active_ctl2model_ip(pars);
	}
    //map<string, pair<string, double>> tied_items = par_transform.get_tied_ptr()->get_items();
	Parameters pars_real = pars;
	Eigen::VectorXd evec;
	vector<double> svec;
	int run_id;
	vector<string> run_real_names;
	if (real_idxs.size() > 0)
		for (auto i : real_idxs)
			run_real_names.push_back(real_names[i]);
	else
		run_real_names = real_names;

	int idx;
	map<string, int> rmap;

	for (int i = 0; i < real_names.size(); i++)
		rmap[real_names[i]] = i;
	vector<string> nn;

	string info_txt = "";
	//if (da_cycle != NetPackage::NULL_DA_CYCLE)
	{
		stringstream ss;
		ss << " da_cycle:" << da_cycle << " ";
		info_txt = ss.str();
	}
	if (additional_tag.size() > 0)
    {
	    info_txt = info_txt + " " + additional_tag;
    }
	string rname,rinfo_txt;

	//fast path: with only per-parameter transformations, each run's model-space vector is a
	//base vector (every par not in the ensemble, already in model space) with the ensemble
	//columns dropped in after their own log/scale/offset. this skips copying and transforming
	//a name-keyed map of every parameter for every run, which is most of the queueing cost
	//when there are lots of pars. the ops and their order match the map path exactly.
	const TranFixed* fixed_ptr = par_transform.get_fixed_ptr();
	bool fast = per_par_transforms();
	if (fast && (fixed_ptr != nullptr))
	{
		//an ensemble column that is also a fixed par gets overwritten by the fixed value in
		//the map path - rare enough to just use that path
		for (auto& vname : var_names)
			if (fixed_ptr->get_value(vname).first)
			{
				fast = false;
				break;
			}
	}
	if (fast)
	{
		const vector<string>& run_par_names = run_mgr_ptr->get_par_name_vec();
		unordered_map<string, int> run_par_idx;
		run_par_idx.reserve(run_par_names.size());
		for (int k = 0; k < run_par_names.size(); k++)
			run_par_idx[run_par_names[k]] = k;
		Parameters base_pars = pars;
		if (tstat == ParameterEnsemble::transStatus::CTL)
			par_transform.active_ctl2model_ip(base_pars);
		else if (tstat == ParameterEnsemble::transStatus::NUM)
			par_transform.numeric2model_ip(base_pars);
		vector<double> base_vec = base_pars.get_data_vec(run_par_names);

		const TranLog10* log_ptr = par_transform.get_log10_ptr();
		const TranScale* scale_ptr = par_transform.get_scale_ptr();
		const TranOffset* offset_ptr = par_transform.get_offset_ptr();
		int nvar = var_names.size();
		vector<int> var_run_idx(nvar, -1);
		vector<char> var_log(nvar, 0), var_has_scale(nvar, 0), var_has_offset(nvar, 0);
		vector<double> var_scale(nvar, 1.0), var_offset(nvar, 0.0);
		pair<bool, double> tv;
		for (int j = 0; j < nvar; j++)
		{
			auto it = run_par_idx.find(var_names[j]);
			if (it != run_par_idx.end())
				var_run_idx[j] = it->second;
			if (tstat == ParameterEnsemble::transStatus::MODEL)
				continue;
			if ((tstat == ParameterEnsemble::transStatus::NUM) && (log_ptr != nullptr) &&
				(log_ptr->get_items().find(var_names[j]) != log_ptr->get_items().end()))
				var_log[j] = 1;
			if (scale_ptr != nullptr)
			{
				tv = scale_ptr->get_value(var_names[j]);
				var_has_scale[j] = tv.first;
				var_scale[j] = tv.second;
			}
			if (offset_ptr != nullptr)
			{
				tv = offset_ptr->get_value(var_names[j]);
				var_has_offset[j] = tv.first;
				var_offset[j] = tv.second;
			}
		}

		vector<double> run_vec;
		double v;
		int k;
		for (int i = 0; i < run_real_names.size(); i++)
		{
			rname = run_real_names[i];
			idx = rmap[rname];
			run_vec = base_vec;
			for (int j = 0; j < nvar; j++)
			{
				k = var_run_idx[j];
				if (k < 0)
					continue;
				v = reals(idx, j);
				if (var_log[j])
					v = pow(10.0, v);
				if (var_has_scale[j])
					v *= var_scale[j];
				if (var_has_offset[j])
					v += var_offset[j];
				run_vec[k] = v;
			}
			//per-realization fixed values are already in model space, same as replace_fixed(...,true)
			for (auto& r : pfinfo.get_real_fixed_values(rname))
			{
				auto it = run_par_idx.find(r.first);
				if (it != run_par_idx.end())
					run_vec[it->second] = r.second;
			}
			nn.clear();
			for (k = 0; k < run_vec.size(); k++)
				if ((!isnormal(run_vec[k])) && (run_vec[k] != 0.0))
					nn.push_back(run_par_names[k]);
			if (nn.size() > 0)
			{
				stringstream ss;
				ss << "ParameterEnsemble:: add_runs() error: denormal values for realization " << rname << " : ";
				for (auto n : nn)
					ss << n << ",";
				throw_ensemble_error(ss.str());
			}
			run_id = run_mgr_ptr->add_run(run_vec, info_txt + "  realization:" + rname);
			real_run_ids[rname] = run_id;
		}
	}
	//the general path, through a map of every parameter
	else
	for (int i=0;i<run_real_names.size();i++)
	{
	    rname = run_real_names[i];
		//idx = find(real_names.begin(), real_names.end(), rname) - real_names.begin();
		idx = rmap[rname];
		//Eigen::VectorXd rvector = get_real_vector(idx);
		pars_real = pars;
		pars_real.update_without_clear(var_names, get_real_vector(idx));
		//make sure the pars are in the right trans status
		if (tstat == ParameterEnsemble::transStatus::CTL)
			par_transform.active_ctl2model_ip(pars_real);
		else if (tstat == ParameterEnsemble::transStatus::NUM)
			par_transform.numeric2model_ip(pars_real);
		replace_fixed(rname, pars_real, true);
		nn = pars_real.get_notnormal_keys();
		if (nn.size() > 0) {
            stringstream ss;
            ss << "ParameterEnsemble:: add_runs() error: denormal values for realization " << rname << " : ";
            for (auto n : nn)
                ss << n << ",";
            throw_ensemble_error(ss.str());
        }
		run_id = run_mgr_ptr->add_run(pars_real,info_txt+"  realization:"+rname);
		real_run_ids[rname]  = run_id;
	}

	// Tell the run manager which of these runs mid-run screening may not abandon.
	//
	// 'base' is the control file's own parameter values rather than a draw, and every drop
	// path spares it - EnsembleMethod::drop_bad_reals(), MOEA and SeqQuadProgram all say so
	// explicitly. Screening is only allowed to be an EARLY version of a decision the tool
	// would have made anyway, so it has to honour the same exception; abandoning base's run
	// removes a realization no process would have removed, which shifts the mean phi and can
	// flip an iteration from accepting its upgrade to rejecting it.
	//
	// Registered HERE, rather than in the three tools' screener callbacks, because this is the
	// only point that knows both the realization names and the run ids just issued for them -
	// and the only one every tool goes through. mou and sqp do not use queue_ensemble_util(),
	// so anything written there would have silently covered ies alone.
	// Accumulates: a single batch may be queued from several ensembles, each with its own
	// 'base' run, and all of them need the exemption. reinitialize() clears it per batch.
	map<string, int>::const_iterator bit = real_run_ids.find(BASE_REAL_NAME);
	if (bit != real_run_ids.end())
		run_mgr_ptr->add_screen_exempt_run(bit->second);

	return real_run_ids;
}

/**
 * @brief From eigen mat.
 *
 * @param mat Description.
 * @param _real_names Description.
 * @param _var_names Description.
 * @param _tstat Description.
 */
void ParameterEnsemble::from_eigen_mat(Eigen::MatrixXd mat, const vector<string> &_real_names, const vector<string> &_var_names, ParameterEnsemble::transStatus _tstat)
{
	//create a par ensemble from components
	vector<string> missing;
	/*
	vector<string>::const_iterator start = _var_names.begin();
	vector<string>::const_iterator end = _var_names.end();*/

	vector<string> vnames = pest_scenario_ptr->get_ctl_ordered_par_names();
	set<string> vset(vnames.begin(), vnames.end());
	set<string>::iterator end = vset.end();

	/*for (auto &name : pest_scenario_ptr->get_ctl_ordered_par_names())
		if (find(start, end, name) == end)
			missing.push_back(name);*/
	for (auto &name : _var_names)
	{
		if (vset.find(name) == end)
			missing.push_back(name);
	}
	if (missing.size() > 0)
		throw_ensemble_error("ParameterEnsemble.from_eigen_mat() the following par names not found: ", missing);
	Ensemble::from_eigen_mat(mat, _real_names, _var_names);
	tstat = _tstat;
}

/**
 * @brief From binary.
 *
 * @param file_name Description.
 * @param forgive Description.
 */
void ParameterEnsemble::from_binary(string file_name, bool forgive)
{
	//fixed_names.clear();
	//fixed_map.clear();
	vector<string> names = pest_scenario_ptr->get_ctl_ordered_adj_par_names();
	map<string,int> header_info = Ensemble::from_binary(file_name, names, false);
	unordered_set<string>svar_names(var_names.begin(), var_names.end());
	vector<string> missing;
	for (auto& name : names)
	{
		if (svar_names.find(name) == svar_names.end())
		{
			missing.push_back(name);
		}

	}
	if (missing.size() > 0)
	{
		if (forgive)
		{
			cout << "from_binary() warning: " << missing.size() << "adjustable parameters are missing from file " << file_name << endl;
			cout << "forgive is true, so continuing..." << endl;

		}

		else
		{
			throw_ensemble_error("from_binary() error: the following adjustable parameter names in the control file are not in the binary parameter ensemble file:", missing);
		}
	}
	missing.clear();
	svar_names.clear();
    names = pest_scenario_ptr->get_ctl_ordered_par_names();
	svar_names.insert(names.begin(),names.end());
	unordered_set<string>::iterator send = svar_names.end();
	for (auto& name: var_names)
    {
	    if (svar_names.find(name) == send)
        {
	        missing.push_back(name);
        }
    }
	if (missing.size() > 0)
    {
	    drop_cols(missing);
    }




	prep_par_ensemble_after_read(header_info);
}

//ParameterEnsemble ParameterEnsemble::get_new(const vector<string> &_real_names, const vector<string> &_var_names)
//{
//	
//	ParameterEnsemble new_pe(pest_scenario_ptr);
//	new_pe.set_var_names(_var_names);
//	new_pe.set_real_names(_real_names);
//	new_pe.set_eigen(get_eigen(_real_names, _var_names))
//
//	//return ParameterEnsmeble(get_eigen(_real_names,_var_names),)
//}

/**
 * @brief From csv.
 *
 * @param file_name Description.
 * @param forgive Description.
 */
void ParameterEnsemble::from_csv(string file_name, bool forgive)
{
	//fixed_names.clear();
	//fixed_map.clear();
	ifstream csv(file_name);
	if (!csv.good())
		throw runtime_error("error opening parameter csv " + file_name + " for reading");
	bool csv_by_reals = pest_scenario_ptr->get_pestpp_options().get_ies_csv_by_reals();
	//var_names = pest_scenario_ptr->get_ctl_ordered_adj_par_names();
	var_names = pest_scenario_ptr->get_ctl_ordered_par_names();
	//map<string,int>header_info = prepare_csv(var_names, csv, true);
	pair<map<string, int>, map<string, int>> p = prepare_csv(var_names, csv, true);
	map<string, int> header_info = p.first, index_info = p.second;

	//blast through the file to get number of reals
	/*string line;
	int num_reals = 0;
	while (getline(csv, line))
		num_reals++;
	csv.close();*/
	int num_reals;
	if (csv_by_reals)
		num_reals = index_info.size();
	else
		num_reals = header_info.size();

	//make sure all adjustable parameters are present
	vector<string> missing;
	map<string, int> *map_ptr;
	if (csv_by_reals)
		map_ptr = &header_info;
	else
		map_ptr = &index_info;
	map<string, int>::iterator end = map_ptr->end();

	for (auto& _p : pest_scenario_ptr->get_ctl_ordered_adj_par_names())
	{
		if (map_ptr->find(_p) == end)
			missing.push_back(_p);
	}
	if (missing.size() > 0)
	{
		if (forgive)
		{
			cout << "ParameterEnsemble.from_csv() error: the following adjustable pars not in csv: " << endl;
			for (auto& m : missing)
				cout << m << endl;
			cout << "forgive is true, so continuing..." << endl;
		}
		else
		{
			throw_ensemble_error("ParameterEnsemble.from_csv() error: the following adjustable pars not in csv:", missing);
		}
	}

	csv.close();
	csv.open(file_name);
	if (!csv.good())
		throw runtime_error("error re-opening parameter csv " + file_name + " for reading");
	string line;
	getline(csv, line);
	if (csv_by_reals) {
        Ensemble::read_csv_by_reals(num_reals, csv, header_info, index_info);
        prep_par_ensemble_after_read(header_info);
    }
	else
    {
		Ensemble::read_csv_by_vars(num_reals, csv, header_info, index_info);
        prep_par_ensemble_after_read(index_info);}

}

/**
 * @brief Prep par ensemble after read.
 *
 * @param header_info Description.
 */
void ParameterEnsemble::prep_par_ensemble_after_read(map<string, int>& header_info)
{
	ParameterInfo pi = pest_scenario_ptr->get_ctl_parameter_info();
	ParameterRec::TRAN_TYPE ft = ParameterRec::TRAN_TYPE::FIXED;
	ParameterRec::TRAN_TYPE tt = ParameterRec::TRAN_TYPE::TIED;
	vector<string> tied_names;
	vector<string> names = pest_scenario_ptr->get_ctl_ordered_adj_par_names();
	unordered_set<string>snames(names.begin(), names.end());
	names.clear();
	vector<string> fixed_names;
	for (auto& name : var_names)
	{
		if (snames.find(name) != snames.end())
		{
			continue;
		}
		if (pi.get_parameter_rec_ptr(name)->tranform_type == ft)
		{
			fixed_names.push_back(name);
		}
		else if (pi.get_parameter_rec_ptr(name)->tranform_type == tt)
		{
			tied_names.push_back(name);
		}
	}

	pfinfo.set_fixed_names(fixed_names);
	fill_fixed(header_info, fixed_names);
	save_fixed(fixed_names);

	if (tied_names.size() > 0)
	{
		drop_cols(tied_names);
	}

	//...and the adjustable ones the file did not carry either. Done after the tied columns are
	//dropped so the count reported is the count that survives into the run.
	fill_missing_from_ctl(header_info, fixed_names);

	tstat = transStatus::CTL;
	org_real_names = real_names;
	update_var_map();
}

/**
 * @brief Give ADJUSTABLE parameters absent from a user-supplied ensemble their control-file value.
 *
 * fill_fixed() above does this for fixed parameters and has for a long time. Adjustable ones
 * got nothing, and "nothing" is not neutral here: ParameterEnsemble::from_csv() sets var_names
 * to EVERY control-file parameter and read_csv_by_reals() then does
 *
 *     reals.resize(num_reals, var_names.size());
 *     reals.setZero();
 *
 * so a parameter the csv did not mention is not absent - it is present, and it is ZERO. The
 * caller is warned that the column is missing (or refused outright, when forgive is false) but
 * the value it silently acquired was never the control value. Zero is a perfectly plausible
 * number, so nothing downstream could tell; the model simply ran with it. On a LOG parameter it
 * is not even plausible - it is out of bounds, and becomes NaN when transformed.
 *
 * This is a no-op on the binary path, where var_names comes from the file itself, so a missing
 * parameter really is an absent column and the tools fill it from the control file already.
 *
 * @param header_info The columns the file actually supplied.
 * @param fixed_names Already handled by fill_fixed(); skipped so the two do not double-count.
 */
void ParameterEnsemble::fill_missing_from_ctl(const map<string, int> &header_info, vector<string>& fixed_names)
{
	unordered_set<string> already(fixed_names.begin(), fixed_names.end());
	map<string, int> var_map;
	for (int i = 0; i < var_names.size(); i++)
		var_map[var_names[i]] = i;

	Parameters pars = pest_scenario_ptr->get_ctl_parameters();
	vector<string> filled;
	for (auto& name : var_names)
	{
		if (header_info.find(name) != header_info.end())
			continue;                       // the file supplied it
		if (already.find(name) != already.end())
			continue;                       // fill_fixed() has it
		if (pars.find(name) == pars.end())
			continue;                       // not a control-file parameter; leave it alone
		Eigen::VectorXd vec(reals.rows());
		vec.setOnes();
		reals.col(var_map[name]) = (pars.get_rec(name) * vec);
		filled.push_back(name);
	}
	if (filled.size() > 0)
	{
		//named rather than counted: which parameter reverted to its control value decides
		//whether the ensemble still means what the caller thought it meant
		cout << "filled " << filled.size() << " adjustable par(s) not listed in user-supplied "
			 << "par ensemble with `parval1` values from control file:" << endl;
		for (auto& name : filled)
			cout << "  " << name << endl;
	}
}

/**
 * @brief Fill fixed.
 *
 * @param header_info Description.
 * @param fixed_names Description.
 */
void ParameterEnsemble::fill_fixed(const map<string, int> &header_info, vector<string>& fixed_names)
{
	
	if (fixed_names.size() == 0)
		return;
	map<string, int> var_map;
	for (int i = 0; i < var_names.size(); i++)
		var_map[var_names[i]] = i;

	Parameters pars = pest_scenario_ptr->get_ctl_parameters();
	int c = 0;
	for (auto &fname : fixed_names)
	{
		if (header_info.find(fname) == header_info.end())
		{
			Eigen::VectorXd vec(reals.rows());
			vec.setOnes();
			//reals.col(var_map[fname]) = reals.col(var_map[fname]) + (pars[fname] * vec);
			reals.col(var_map[fname]) = (pars[fname] * vec);
			c++;
		}
	}
	if (c > 0)
		cout << "filled " << c << " fixed pars not listed in user-supplied par ensemble with `parval1` values from control file" << endl;


}

/**
 * @brief Save fixed.
 *
 * @param fixed_names Description.
 */
void ParameterEnsemble::save_fixed(vector<string>& fixed_names)
{
	if (fixed_names.size() == 0)
		return;

	Eigen::MatrixXd fixed_reals = get_eigen(vector<string>(), fixed_names);
	double scale,offset;
    for (int i=0;i<fixed_names.size();i++)
    {
        scale = pest_scenario_ptr->get_ctl_parameter_info_ptr_4_mod()->get_parameter_rec_ptr(fixed_names[i])->scale;
        offset = pest_scenario_ptr->get_ctl_parameter_info_ptr_4_mod()->get_parameter_rec_ptr(fixed_names[i])->offset;
        fixed_reals.col(i).array() *= scale;
        fixed_reals.col(i).array() += offset;
    }
	Eigen::VectorXd v;
	for (int i = 0; i < real_names.size(); i++)
	{
		v = fixed_reals.row(i);
		pfinfo.add_realization(real_names[i], v, fixed_names);
		/*for (int j = 0; j < fixed_names.size(); j++)
		{
			pair<string, string> key(real_names[i], fixed_names[j]);
			fixed_map[key] = fixed_reals(i, j);

		}*/
	}
	// add the "base" if its not in the real names already
	if (find(real_names.begin(), real_names.end(), BASE_REAL_NAME) == real_names.end())
	{
		const Parameters& pars = pest_scenario_ptr->get_ctl_parameters();
		v = pars.get_data_eigen_vec(fixed_names);
		// held in model values (scale and offset on), like every other realization above
		const ParameterInfo* pinfo = &pest_scenario_ptr->get_ctl_parameter_info();
		for (int i = 0; i < fixed_names.size(); i++)
		{
			const ParameterRec* prec = pinfo->get_parameter_rec_ptr(fixed_names[i]);
			v[i] = v[i] * prec->scale + prec->offset;
		}
		pfinfo.add_realization(BASE_REAL_NAME, v, fixed_names);
		/*for (auto fname : fixed_names)
		{
			pair<string, string> key(BASE_REAL_NAME, fname);
			fixed_map[key] = pars[fname];
		}*/
	}
	
	drop_cols(fixed_names);


}

/**
 * @brief Enforce change limits and bounds.
 *
 * @param plog Description.
 * @param other Description.
 *
 * @return Description.
 */
map<string,double> ParameterEnsemble::enforce_change_limits_and_bounds(PerformanceLog* plog, ParameterEnsemble& other)
{
	string rname;
	vector<string> other_names = other.get_real_names();
	set<string> s_other_real_names(other_names.begin(), other_names.end());
	transform_ip(ParameterEnsemble::transStatus::NUM);
	other.transform_ip(ParameterEnsemble::transStatus::NUM);
	other_names = other.get_var_names();
	Eigen::VectorXd other_real;
	double init_norm, shrunk_norm;
	map<string, double> norm_map;
	const ParamTransformSeq& bts = pest_scenario_ptr->get_base_par_tran_seq();
	
	for (int i = 0; i < reals.rows(); i++)
	{
		rname = real_names[i];
		if (s_other_real_names.find(rname) == s_other_real_names.end())
			throw_ensemble_error("enforce_change_limits(): real name '" + rname + "' not in other ensemble");
		other_real = other.get_real_vector(rname);
		Parameters real_pars(var_names, reals.row(i));
		Parameters other_pars(other_names, other_real);
		bts.numeric2ctl_ip(real_pars);
		bts.numeric2ctl_ip(other_pars);
		init_norm = (other_real - reals.row(i).transpose()).squaredNorm();
		pest_scenario_ptr->enforce_par_limits(plog, real_pars, other_pars, true, false);
		bts.ctl2numeric_ip(real_pars);
		//pest_scenario_ptr->enforce_par_limits(real, base, true, false);
		reals.row(i) = real_pars.get_data_eigen_vec(var_names);
		shrunk_norm = (other_real - reals.row(i).transpose()).squaredNorm();
		if (init_norm > 0.0)
		{
			norm_map[rname] = sqrt(shrunk_norm) / sqrt(init_norm);
		}
		else
			norm_map[rname] = 1.0;
	}
	map<string, double> bounds_norm_map = enforce_bounds(plog, false);
	//the bounds map only has the realizations that were shrunk to a bound.  a lookup with []
	//makes a 0 for every other name, which put a ratio of 0 on everything
	for (auto& n : norm_map)
	{
		auto b_it = bounds_norm_map.find(n.first);
		if (b_it != bounds_norm_map.end())
			n.second = min(n.second, b_it->second);
	}
	return norm_map;
}

/**
 * @brief Enforce bounds.
 *
 * @param plog Description.
 * @param shrink Description.
 *
 * @return Description.
 */
map<string,double> ParameterEnsemble::enforce_bounds(PerformanceLog* plog, bool shrink)
{
	
	/*if (tstat != ParameterEnsemble::transStatus::NUM)
	{
		throw_ensemble_error("pe.enforce_bounds() tstat != NUM not implemented");
	}*/
	transform_ip(ParameterEnsemble::transStatus::NUM);
	map<string, double> norm_map;
	double init_norm, shrunk_norm;
	Parameters base = pest_scenario_ptr->get_ctl_parameters();
	Eigen::VectorXd base_vec = base.get_data_eigen_vec(var_names);
	const ParamTransformSeq& bts = pest_scenario_ptr->get_base_par_tran_seq();
	
	//fancy vector shrinking style enforcement
	if (shrink)
	{	
		for (int i = 0; i < reals.rows(); i++)
		{
			Parameters real(var_names, reals.row(i));
			bts.numeric2ctl_ip(real);
			init_norm = (base_vec - reals.row(i).transpose()).squaredNorm();
			pest_scenario_ptr->enforce_par_limits(plog, real, base, false, true);
			//pest_scenario_ptr->enforce_par_limits(real, base, true, false);
			bts.ctl2numeric_ip(real);
			reals.row(i) = real.get_data_eigen_vec(var_names);
			shrunk_norm = (base_vec - reals.row(i).transpose()).squaredNorm();
			if (init_norm > 0.0)
				norm_map[real_names[i]] = sqrt(shrunk_norm) / sqrt(init_norm);
			else
				norm_map[real_names[i]] = 1.0;
		}
	}
	//reset parameters to be inbounds - very crude
	else
	{

		double l, u, v;
		if (pest_scenario_ptr->get_pestpp_options().get_enforce_tied_bounds())

		{
			Parameters real = pest_scenario_ptr->get_ctl_parameters();//.get_subset(var_names.begin(), var_names.end());
			//pest_scenario_ptr->get_base_par_tran_seq().ctl2numeric_ip(real);
			pair<Parameters, Parameters> ppar;
			ppar = pest_scenario_ptr->get_effective_ctl_lower_upper_bnd(real);
			for (int i = 0; i < reals.rows(); i++)
			{
				init_norm = (base_vec - reals.row(i).transpose()).squaredNorm();
				real.update_without_clear(var_names, reals.row(i));
				Parameters real_ctl = pest_scenario_ptr->get_base_par_tran_seq().numeric2ctl_cp(real);

				//cout << "";
				for (auto n : var_names)
				{
					v = real_ctl[n];
					l = ppar.first[n];
					u = ppar.second[n];
					v = v < l ? l : v;
					v = v > u ? u : v;
					real_ctl.update_rec(n, v);
				}
				reals.row(i) = pest_scenario_ptr->get_base_par_tran_seq().ctl2numeric_cp(real_ctl).get_data_eigen_vec(var_names);
				shrunk_norm = (base_vec - reals.row(i).transpose()).squaredNorm();
				if (init_norm > 0.0)
					norm_map[real_names[i]] = sqrt(shrunk_norm) / sqrt(init_norm);
				else
					norm_map[real_names[i]] = 1.0;
			}
		}
		else
		{
			//this works except maybe not when tied pars are present
			ParameterInfo pinfo = pest_scenario_ptr->get_ctl_parameter_info();
			Parameters lower = pest_scenario_ptr->get_ctl_parameter_info().get_low_bnd(var_names);
			Parameters upper = pest_scenario_ptr->get_ctl_parameter_info().get_up_bnd(var_names);
			par_transform.ctl2numeric_ip(lower);
			par_transform.ctl2numeric_ip(upper);
			Eigen::VectorXd col;

			for (int j = 0; j < reals.cols(); j++)
			{
				l = lower[var_names[j]];
				u = upper[var_names[j]];
				col = reals.col(j);
				for (int i = 0; i < reals.rows(); i++)
				{
					v = col(i);
					v = v < l ? l : v;
					col(i) = v > u ? u : v;
				}
				reals.col(j) = col;
			}
		}
		

	}
	return norm_map;
}

/**
 * @brief Keep rows.
 *
 * @param keep Description.
 * @param update_fixed_map Description.
 */
void ParameterEnsemble::keep_rows(const vector<int>& keep, bool update_fixed_map)
{
	vector<string> str_keep;
	for (auto& k : keep)
	{
		if ((k < 0) || (k > real_names.size() - 1))
		{
			stringstream ss;
			ss << "ParameterEnsemble::drop_rows() : integer index not in range: " << k;
			throw_ensemble_error(ss.str());
		}
		str_keep.push_back(real_names[k]);
	}
	keep_rows(str_keep, update_fixed_map);


}

/**
 * @brief Keep rows.
 *
 * @param keep Description.
 * @param update_fixed_map Description.
 */
void ParameterEnsemble::keep_rows(const vector<string>& keep, bool update_fixed_map)
{

	if (update_fixed_map)
	{
		pfinfo.keep_realizations(keep);

	}

	Ensemble::keep_rows(keep);
}




/**
 * @brief Replace col vals and fixed.
 *
 * @param other_var_names Description.
 * @param mat Description.
 */
void ParameterEnsemble::replace_col_vals_and_fixed(const vector<string>& other_var_names, const Eigen::MatrixXd& mat)
{
	//this is only used by pestpp-da in seq mode for moving fixed state pars forward thru cycles
	if (shape().first != mat.rows())
		throw_ensemble_error("ParameterEnsemble::replace_col_vals_and_fixed(): first dimensions don't match");

	map<string, int> this_varmap, other_varmap;
	for (int i = 0; i < var_names.size(); i++)
		this_varmap[var_names[i]] = i;

	vector<string> missing;
	set<string> svnames(var_names.begin(), var_names.end());

	set<string>::iterator end = svnames.end();
	for (int i = 0; i < other_var_names.size(); i++)
	{
		if (svnames.find(other_var_names[i]) == end)
			missing.push_back(other_var_names[i]);
		other_varmap[other_var_names[i]] = i;
	}
	if (missing.size() > 0)
	{
		//check for any fixed par names
		vector<string> still_missing;
		set<string>found;
		ParameterInfo* pi = pest_scenario_ptr->get_ctl_parameter_info_ptr_4_mod();
		for (auto& m : missing)
		{
			if (pi->get_parameter_rec_ptr(m)->tranform_type == ParameterRec::TRAN_TYPE::FIXED)
            {
				found.emplace(m);
			}
			else
				still_missing.push_back(m);
		}
		
		if (still_missing.size() > 0)
			throw_ensemble_error("ParameterEnsemble::replace_col_vals_and_fixed(): the following par names in other were not found in adj or fixed pars", still_missing);
		//update fixed_names

		vector<string> fixed_names(found.begin(),found.end());

		// add these to the fixed pars already held - set_fixed_names would clear the
		// per-realization values of every other fixed par
		pfinfo.add_fixed_names(fixed_names);
		pfinfo.update_realizations(other_var_names, real_names, mat);

		//update the other_varmap and the other mat
		for (auto& ovm : other_varmap)
		{
			if (found.find(ovm.first) == found.end())
				reals.col(this_varmap[ovm.first]) = mat.col(ovm.second);
		}
	}
	else
	{
		for (auto& ovm : other_varmap)
		{
			reals.col(this_varmap[ovm.first]) = mat.col(ovm.second);
		}
	}
}

/**
 * @brief To binary.
 *
 * @param file_name Description.
 */
void ParameterEnsemble::to_binary(string file_name)
{
	if (pest_scenario_ptr->get_pestpp_options().get_ies_ordered_binary())
		return to_binary_ordered(file_name);
	else
		return to_binary_unordered(file_name);
}

/**
 * @brief To binary unordered.
 *
 * @param file_name Description.
 */
void ParameterEnsemble::to_binary_unordered(string file_name)
{
	ofstream fout(file_name, ios::binary);
	if (!fout.good())
	{
		throw runtime_error("error opening file for binary parameter ensemble:" + file_name);
	}

	vector<string> vnames = var_names;
	ParameterInfo pi = pest_scenario_ptr->get_ctl_parameter_info();
	ParameterRec::TRAN_TYPE ft = ParameterRec::TRAN_TYPE::FIXED;
	ParameterRec::TRAN_TYPE tt = ParameterRec::TRAN_TYPE::TIED;

	vector<string> f_names,t_names;
	set<string> snames(var_names.begin(), var_names.end());
	set<string>::iterator end = snames.end();
	for (auto& name : pest_scenario_ptr->get_ctl_ordered_par_names())
	{
		if (snames.find(name) != end)
			continue;
		if (pi.get_parameter_rec_ptr(name)->tranform_type == ft)
			f_names.push_back(name);
		else if (pi.get_parameter_rec_ptr(name)->tranform_type == tt)
			t_names.push_back(name);
		else
		{
			//throw_ensemble_error("ParameterEnsemble::to_binary_unordered()::unsupported transform for parameter '" + name + "'");
		}
	}
	//this order matters!
	vnames.insert(vnames.end(),f_names.begin(),f_names.end());
	vnames.insert(vnames.end(), t_names.begin(), t_names.end());
	
	vector<string> too_long;
	for (auto& name : real_names)
		if (name.size() > 200)
			too_long.push_back(name);
	for (auto& name : var_names)
		if (name.size() > 200)
			too_long.push_back(name);
	if (too_long.size() > 0)
		throw_ensemble_error("ParameterEnsemble.to_binary(): the following real and/or par names are too long", too_long);

	int n_var = vnames.size();
	int n_real = real_names.size();
	int n;
	int tmp;
	double data;
	char par_name[200];
	char obs_name[200];

	// write header
	tmp = n_var;
	fout.write((char*)&tmp, sizeof(tmp));
	tmp = n_real;
	fout.write((char*)&tmp, sizeof(tmp));

	//write number nonzero elements in jacobian (includes prior information)

	n = reals.size() + (f_names.size() * shape().first) + (t_names.size() * shape().first);
	fout.write((char*)&n, sizeof(n));
	pair<string, string> p;
	//map<pair<string, string>, double>::iterator fixed_end = fixed_map.end();
	Parameters ctl_pars = pest_scenario_ptr->get_ctl_parameters();
	map<string, TranTied::pair_string_double> tied_items = par_transform.get_tied_ptr()->get_items();
	//write matrix
	n = 0;
	transform_ip(transStatus::CTL);
	Eigen::VectorXd t;
	double fvalue;
	for (int irow = 0; irow < n_real; ++irow)
	{
		t = reals.row(irow);
		for (int jcol = 0; jcol < var_names.size(); ++jcol)
		{
			n = irow;
			fout.write((char*)&(n), sizeof(n));
			n = jcol;
			fout.write((char*)&(n), sizeof(n));
			data = t[jcol];
			fout.write((char*)&(data), sizeof(data));
		}

		int jcol = var_names.size();

		for (auto &fname : f_names)
		{
		
			n = irow + 1 + (jcol * n_real);
			p = pair<string, string>(real_names[irow], fname);
			if (pfinfo.get_fixed_value(fname,real_names[irow],fvalue))
			{
				//the stored values of fixed pars have scale and offset applied, the file holds
				//control file values (as the ordered writers save them)
				data = (fvalue - pi.get_parameter_rec_ptr(fname)->offset) / pi.get_parameter_rec_ptr(fname)->scale;
				
			}
			else
			{
				data = ctl_pars[fname];
			}
			n = irow;
			fout.write((char*)&(n), sizeof(n));
			n = jcol;
			fout.write((char*)&(n), sizeof(n));
			fout.write((char*) &(data), sizeof(data));
			jcol++;
		}

		for (auto& tname : t_names)
		{
			n = irow + 1 + (jcol * n_real);
			data = t[var_names.find(tied_items.at(tname).first)] * tied_items.at(tname).second;
			n = irow;
			fout.write((char*)&(n), sizeof(n));
			n = jcol;
			fout.write((char*)&(n), sizeof(n));
			fout.write((char*)&(data), sizeof(data));
			jcol++;
		}
	}
	//save parameter names
	for (vector<string>::const_iterator b = vnames.begin(), e = vnames.end();
		b != e; ++b) {
		string l = pest_utils::lower_cp(*b);
		pest_utils::string_to_fortran_char(l, par_name, 200);
		fout.write(par_name, 200);
	}

	//save observation and Prior information names
	for (vector<string>::const_iterator b = real_names.begin(), e = real_names.end();
		b != e; ++b) {
		string l = pest_utils::lower_cp(*b);
		pest_utils::string_to_fortran_char(l, obs_name, 200);
		fout.write(obs_name, 200);
	}
	//save observation names (part 2 prior information)
	fout.close();
	transform_ip(transStatus::NUM);
}

/**
 * @brief To binary ordered.
 *
 * @param file_name Description.
 */
void ParameterEnsemble::to_binary_ordered(string file_name)
{
	ofstream fout(file_name, ios::binary);
	if (!fout.good())
	{
		throw runtime_error("error opening file for binary parameter ensemble:" + file_name);
	}

	bool has_tied = false;
	if (par_transform.get_tied_ptr()->get_items().size() > 0)
	    has_tied = true;

	//vector<string> vnames = var_names;
	vector<string> vnames = pest_scenario_ptr->get_ctl_ordered_par_names();
	//vnames.insert(vnames.end(), fixed_names.begin(), fixed_names.end());
	ParameterInfo pi = pest_scenario_ptr->get_ctl_parameter_info();
	ParameterRec::TRAN_TYPE ft = ParameterRec::TRAN_TYPE::FIXED;
	ParameterRec::TRAN_TYPE tt = ParameterRec::TRAN_TYPE::TIED;

	vector<string> f_names;
	set<string> snames(var_names.begin(), var_names.end());
	set<string>::iterator end = snames.end();
	for (auto &name : pest_scenario_ptr->get_ctl_ordered_par_names())
	{
		if (snames.find(name) != end)
			continue;
		if ((pi.get_parameter_rec_ptr(name)->tranform_type == ft) || 
			(pi.get_parameter_rec_ptr(name)->tranform_type == tt))
		{
			f_names.push_back(name);
		}
		else
		{
			f_names.push_back(name);
		}
	}
	//vnames.insert(vnames.end(),f_names.begin(),f_names.end());
	vector<string> too_long;
	for (auto& name : real_names)
		if (name.size() > 200)
			too_long.push_back(name);
	for (auto& name : var_names)
		if (name.size() > 200)
			too_long.push_back(name);
	if (too_long.size() > 0)
		throw_ensemble_error("ParameterEnsemble.to_binary(): the following real and/or par names are too long", too_long);

	int n_var = vnames.size();
	int n_real = real_names.size();
	int n;
	int tmp;
	double data;
	char par_name[200];
	char obs_name[200];

	// write header
	tmp = n_var;
	fout.write((char*)&tmp, sizeof(tmp));
	tmp = n_real;
	fout.write((char*)&tmp, sizeof(tmp));

	//write number nonzero elements in jacobian (includes prior information)

	n = reals.size() + (f_names.size() * shape().first);
	fout.write((char*)&n, sizeof(n));

	//write matrix
	n = 0;
	Parameters org_pars = pest_scenario_ptr->get_ctl_parameters();
	if (tstat == transStatus::MODEL)
		par_transform.ctl2model_ip(org_pars);
	else if (tstat == transStatus::NUM)
		par_transform.ctl2numeric_ip(org_pars);
	for (int irow = 0; irow<n_real; ++irow)
	{
		Parameters pars = org_pars;
		pars.update_without_clear(var_names, reals.row(irow));
		if (tstat == transStatus::MODEL)
			par_transform.model2ctl_ip(pars);
		else if (tstat == transStatus::NUM)
			par_transform.numeric2ctl_ip(pars);
        else if ((has_tied) && (tstat == transStatus::CTL))
        {
            par_transform.active_ctl2model_ip(pars);
            par_transform.model2ctl_ip(pars);
        }
		replace_fixed(real_names[irow], pars);

		for (int jcol = 0; jcol<n_var; ++jcol)
		{
			n = irow;
			fout.write((char*) &(n), sizeof(n));
			n = jcol;
			fout.write((char*) &(n), sizeof(n));
			data = pars[vnames[jcol]];
			fout.write((char*) &(data), sizeof(data));
		}

	}
	//save parameter names
	for (vector<string>::const_iterator b = vnames.begin(), e = vnames.end();
		b != e; ++b) {
		string l = pest_utils::lower_cp(*b);
		pest_utils::string_to_fortran_char(l, par_name, 200);
		fout.write(par_name, 200);
	}


	//save observation and Prior information names
	for (vector<string>::const_iterator b = real_names.begin(), e = real_names.end();
		b != e; ++b) {
		string l = pest_utils::lower_cp(*b);
		pest_utils::string_to_fortran_char(l, obs_name, 200);
		fout.write(obs_name, 200);
	}
	//save observation names (part 2 prior information)
	fout.close();
}


/**
 * @brief To dense ordered.
 *
 * @param file_name Description.
 */
void ParameterEnsemble::to_dense_ordered(string file_name)
{

	ofstream fout(file_name, ios::binary);
	if (!fout.good())
	{
		throw runtime_error("error opening file for binary parameter ensemble:" + file_name);
	}

	//vector<string> vnames = var_names;
	vector<string> vnames = pest_scenario_ptr->get_ctl_ordered_par_names();
	//vnames.insert(vnames.end(), fixed_names.begin(), fixed_names.end());
	ParameterInfo pi = pest_scenario_ptr->get_ctl_parameter_info();
	ParameterRec::TRAN_TYPE ft = ParameterRec::TRAN_TYPE::FIXED;
	ParameterRec::TRAN_TYPE tt = ParameterRec::TRAN_TYPE::TIED;

	vector<string> f_names;
	set<string> snames(var_names.begin(), var_names.end());
	set<string>::iterator end = snames.end();
	for (auto& name : pest_scenario_ptr->get_ctl_ordered_par_names())
	{
		if (snames.find(name) != end)
			continue;
		if ((pi.get_parameter_rec_ptr(name)->tranform_type == ft) ||
			(pi.get_parameter_rec_ptr(name)->tranform_type == tt))
		{
			f_names.push_back(name);
		}
		else
		{
			f_names.push_back(name);
		}
	}
	
	int n_var = vnames.size();
	int n_real = real_names.size();
	int n;
	int tmp;
	double data;

	// write header
	tmp = 0;
	fout.write((char*)&tmp, sizeof(tmp));

	n = -1 * n_var;
	fout.write((char*)&n, sizeof(n));
	fout.write((char*)&n, sizeof(n));

	//save parameter names
	int mx = 0;
	for (vector<string>::const_iterator b = vnames.begin(), e = vnames.end();
		b != e; ++b)
	{
		string name = pest_utils::lower_cp(*b);
		tmp = name.size();
		fout.write((char*)&tmp, sizeof(tmp));
		mx = max(tmp, mx);
	}
	
	for (vector<string>::const_iterator b = vnames.begin(), e = vnames.end();
		b != e; ++b)
	{
		string name = pest_utils::lower_cp(*b);
		char* par_name = new char[name.size()];
		pest_utils::string_to_fortran_char(name, par_name, name.size());
		fout.write(par_name, name.size());
        delete[] par_name;
	}
	

	//write matrix
	n = 0;
	bool has_tied = false;
	if (par_transform.get_tied_ptr()->get_items().size() > 0)
	    has_tied = true;
	Parameters org_pars = pest_scenario_ptr->get_ctl_parameters();
	if (tstat == transStatus::MODEL)
		par_transform.ctl2model_ip(org_pars);
	else if (tstat == transStatus::NUM)
		par_transform.ctl2numeric_ip(org_pars);

	//fast path: with only per-parameter transformations, each row is a base vector (every par
	//not in the ensemble, in ctl space) with the ensemble columns dropped in after undoing their
	//own log. same ops and order as the map path below, without copying and transforming a
	//name-keyed map of every parameter for every row.
	bool fast = (tstat != transStatus::MODEL) && per_par_transforms();
	const TranFixed* fixed_ptr = par_transform.get_fixed_ptr();
	if (fast && (fixed_ptr != nullptr))
	{
		for (auto& vname : var_names)
			if (fixed_ptr->get_value(vname).first)
			{
				fast = false;
				break;
			}
	}
	if (fast)
	{
		Parameters base_pars = org_pars;
		if (tstat == transStatus::NUM)
			par_transform.numeric2ctl_ip(base_pars);
		vector<double> base_vec(n_var);
		unordered_map<string, int> vidx;
		vidx.reserve(n_var);
		for (int jcol = 0; jcol < n_var; ++jcol)
		{
			base_vec[jcol] = base_pars[vnames[jcol]];
			vidx[vnames[jcol]] = jcol;
		}
		const TranLog10* log_ptr = par_transform.get_log10_ptr();
		int nvar = var_names.size();
		vector<int> var_col(nvar, -1);
		vector<char> var_log(nvar, 0);
		for (int j = 0; j < nvar; j++)
		{
			auto it = vidx.find(var_names[j]);
			if (it != vidx.end())
				var_col[j] = it->second;
			if ((tstat == transStatus::NUM) && (log_ptr != nullptr) &&
				(log_ptr->get_items().find(var_names[j]) != log_ptr->get_items().end()))
				var_log[j] = 1;
		}
		ParameterInfo* pinfo = pest_scenario_ptr->get_ctl_parameter_info_ptr_4_mod();
		vector<double> row;
		double v;
		for (int irow = 0; irow < n_real; ++irow)
		{
			row = base_vec;
			for (int j = 0; j < nvar; j++)
			{
				if (var_col[j] < 0)
					continue;
				v = reals(irow, j);
				if (var_log[j])
					v = pow(10.0, v);
				row[var_col[j]] = v;
			}
			//same as replace_fixed(): per-realization fixed values back to ctl space
			for (auto& r : pfinfo.get_real_fixed_values(real_names[irow]))
			{
				auto it = vidx.find(r.first);
				if (it == vidx.end())
					continue;
				v = r.second;
				v -= pinfo->get_parameter_rec_ptr(r.first)->offset;
				v /= pinfo->get_parameter_rec_ptr(r.first)->scale;
				row[it->second] = v;
			}
			string name = real_names[irow];
			tmp = name.size();
			char* real_name = new char[tmp];
			fout.write((char*)&tmp, sizeof(tmp));
			pest_utils::string_to_fortran_char(name, real_name, tmp);
			fout.write(real_name, tmp);
			delete[] real_name;
			fout.write((char*)row.data(), sizeof(double) * n_var);
		}
		fout.close();
		return;
	}

	for (int irow = 0; irow < n_real; ++irow)
	{
		Parameters pars = org_pars;
		pars.update_without_clear(var_names, reals.row(irow));
		if (tstat == transStatus::MODEL)
			par_transform.model2ctl_ip(pars);
		else if (tstat == transStatus::NUM)
			par_transform.numeric2ctl_ip(pars);
        else if ((has_tied) && (tstat == transStatus::CTL))
        {
            par_transform.active_ctl2model_ip(pars);
            par_transform.model2ctl_ip(pars);
        }
		replace_fixed(real_names[irow], pars);
		string name = real_names[irow];
		tmp = name.size();
		char* real_name = new char[tmp];
		fout.write((char*)&tmp, sizeof(tmp));
		pest_utils::string_to_fortran_char(name, real_name, tmp);
		fout.write(real_name, tmp);
        delete[] real_name;
		for (int jcol = 0; jcol < n_var; ++jcol)
		{
			data = pars[vnames[jcol]];
			fout.write((char*)&(data), sizeof(data));
		}
	}
	
	fout.close();
}

/**
 * @brief To dense.
 *
 * @param file_name Description.
 */
void ParameterEnsemble::to_dense(string file_name)
{
	if (pest_scenario_ptr->get_pestpp_options().get_ies_ordered_binary())
		return to_dense_ordered(file_name);
	else
		return to_dense_unordered(file_name);
}

/**
 * @brief To dense unordered.
 *
 * @param file_name Description.
 */
void ParameterEnsemble::to_dense_unordered(string file_name)
{
	ofstream fout(file_name, ios::binary);
	if (!fout.good())
	{
		throw runtime_error("error opening file for binary parameter ensemble:" + file_name);
	}

	vector<string> vnames = var_names;
	ParameterInfo pi = pest_scenario_ptr->get_ctl_parameter_info();
	ParameterRec::TRAN_TYPE ft = ParameterRec::TRAN_TYPE::FIXED;
	ParameterRec::TRAN_TYPE tt = ParameterRec::TRAN_TYPE::TIED;

	vector<string> f_names, t_names;
	set<string> snames(var_names.begin(), var_names.end());
	set<string>::iterator end = snames.end();
	for (auto& name : pest_scenario_ptr->get_ctl_ordered_par_names())
	{
		if (snames.find(name) != end)
			continue;
		if (pi.get_parameter_rec_ptr(name)->tranform_type == ft)
			f_names.push_back(name);
		else if (pi.get_parameter_rec_ptr(name)->tranform_type == tt)
			t_names.push_back(name);
		else
		{
			throw_ensemble_error("ParameterEnsemble::to_binary_unordered()::unsupported transform for parameter '" + name + "'");
		}
	}
	//this order matters!
	vnames.insert(vnames.end(), f_names.begin(), f_names.end());
	vnames.insert(vnames.end(), t_names.begin(), t_names.end());

	// write header
	int tmp = 0;
	fout.write((char*)&tmp, sizeof(tmp));

	pair<string, string> p;
	//map<pair<string, string>, double>::iterator fixed_end = fixed_map.end();
	Parameters ctl_pars = pest_scenario_ptr->get_ctl_parameters();
	map<string, TranTied::pair_string_double> tied_items = par_transform.get_tied_ptr()->get_items();
	int n_real = reals.rows();
	int n_var = vnames.size();
	int n = -1 * n_var;
	fout.write((char*)&n, sizeof(n));
	fout.write((char*)&n, sizeof(n));

	//save parameter names
	int mx = 0;
	for (vector<string>::const_iterator b = vnames.begin(), e = vnames.end();
		b != e; ++b)
	{
		string name = pest_utils::lower_cp(*b);
		tmp = name.size();
		fout.write((char*)&tmp, sizeof(tmp));
		mx = max(tmp, mx);
	}
	for (vector<string>::const_iterator b = vnames.begin(), e = vnames.end();
		b != e; ++b)
	{
		string name = pest_utils::lower_cp(*b);
		char* par_name = new char[name.size()];
		pest_utils::string_to_fortran_char(name, par_name, name.size());
		fout.write(par_name, name.size());
		delete[] par_name;
	}

	//write matrix
	n = 0;
	double data;
	transform_ip(transStatus::CTL);
	Eigen::VectorXd t;
	double fvalue;
	for (int irow = 0; irow < n_real; ++irow)
	{
		t = reals.row(irow);
		string name = real_names[irow];
		tmp = name.size();
		char* real_name = new char[tmp];
		fout.write((char*)&tmp, sizeof(tmp));
		pest_utils::string_to_fortran_char(name, real_name, tmp);
		fout.write(real_name, tmp);
		delete[] real_name;
		for (int jcol = 0; jcol < var_names.size(); ++jcol)
		{
			data = t[jcol];
			fout.write((char*)&(data), sizeof(data));
		}
	
		int jcol = var_names.size();

		for (auto& fname : f_names)
		{

			if (pfinfo.get_fixed_value(fname,real_names[irow],fvalue))
			{
				//the stored values of fixed pars have scale and offset applied, the file holds
				//control file values (as the ordered writers save them)
				data = (fvalue - pi.get_parameter_rec_ptr(fname)->offset) / pi.get_parameter_rec_ptr(fname)->scale;
				
			}
			else
			{
				data = ctl_pars[fname];
			}
			fout.write((char*)&(data), sizeof(data));
			jcol++;
		}

		for (auto& tname : t_names)
		{
			data = t[var_names.find(tied_items.at(tname).first)] * tied_items.at(tname).second;
			fout.write((char*)&(data), sizeof(data));
			jcol++;
		}
	}
	fout.close();
	transform_ip(transStatus::NUM);

}



/**
 * @brief To csv.
 *
 * @param file_name Description.
 */
void ParameterEnsemble::to_csv(string file_name)
{
	//write the par ensemble to csv file - transformed back to CTL status
	
	ofstream csv(file_name);
	if (!csv.good())
	{
		throw_ensemble_error("ParameterEnsemble.to_csv() error opening csv file " + file_name + " for writing");
	}
	csv << setprecision(pest_scenario_ptr->get_pestpp_options().get_ensemble_output_precision());
	if (pest_scenario_ptr->get_pestpp_options().get_ies_csv_by_reals())
		to_csv_by_reals(csv);
	else
		to_csv_by_vars(csv);
	csv.close();
}


/**
 * @brief To csv by vars.
 *
 * @param csv Description.
 * @param write_header Description.
 */
void ParameterEnsemble::to_csv_by_vars(ofstream &csv, bool write_header)
{
	vector<string> names = pest_scenario_ptr->get_ctl_ordered_par_names();
	if (write_header)
		csv << "var_name";
	int ireal = 0;
	map<string, int> real_map;
	for (int i = 0; i < real_names.size(); i++)
		real_map[real_names[i]] = i;
	map<string, int>::iterator end = real_map.end();
	for (auto rname : org_real_names)
	{
		if (real_map.find(rname) == end)
			continue;
		ireal = real_map[rname];
		if (write_header)
			csv << ',' << pest_utils::lower_cp(real_names[ireal]);
	}
	if (write_header)
		csv << endl;
    bool has_tied = false;
    if (par_transform.get_tied_ptr()->get_items().size() > 0)
        has_tied = true;

	map<string, Parameters> tpar_map;
	for (auto rname : org_real_names)
	{
		if (real_map.find(rname) == end)
			continue;
		Parameters pars = pest_scenario_ptr->get_ctl_parameters();
		if (tstat == transStatus::NUM)
		{
			par_transform.active_ctl2numeric_ip(pars);
		}
		else if (tstat == transStatus::MODEL)
		{
			par_transform.active_ctl2model_ip(pars);
		}
        else if ((has_tied) && (tstat == transStatus::CTL))
        {
            par_transform.active_ctl2model_ip(pars);
            par_transform.model2ctl_ip(pars);
        }
		ireal = real_map[rname];
		pars.update_without_clear(var_names, reals.row(ireal));
		if (tstat == transStatus::MODEL)
			par_transform.model2ctl_ip(pars);
		else if (tstat == transStatus::NUM)
			par_transform.numeric2ctl_ip(pars);
		replace_fixed(real_names[ireal], pars);
		tpar_map[rname] = pars;
	}
	for (auto &name : names)
	{
		csv << pest_utils::lower_cp(name);
		for (auto rname : org_real_names)
		{
			if (real_map.find(rname) == end)
				continue;
			Parameters *tpars = &tpar_map[rname];
			csv << ',' << tpars->get_rec(name);
		}
		csv << endl;
	}
}

/**
 * @brief To csv by reals.
 *
 * @param csv Description.
 * @param write_header Description.
 */
/**
 * @brief Assemble the complete CTL-space values, fixed and tied parameters included.
 *
 * This is the single assembly path: to_csv_by_reals() writes what this produces, so the
 * DataFrame a caller gets and the csv on disk cannot disagree.
 *
 * Per realization: start from the control-file parameters, push them into the ensemble's
 * current transform space so the adjustable values line up, overlay this realization's
 * values, back-transform to CTL, then substitute the per-realization fixed values.
 */
ParameterSnapshot ParameterEnsemble::get_ctl_snapshot()
{
	ParameterSnapshot snap;
	if (pest_scenario_ptr == nullptr)
		throw_ensemble_error("ParameterEnsemble::get_ctl_snapshot(): no pest scenario set");
	snap.col_names = pest_scenario_ptr->get_ctl_ordered_par_names();

	// this is a public entry point now, so don't assume the transform seq is populated -
	// a null tied pointer means an ensemble that was never tied to a real control file
	bool has_tied = false;
	TranTied* tied_ptr = par_transform.get_tied_ptr();
	if ((tied_ptr != nullptr) && (tied_ptr->get_items().size() > 0))
		has_tied = true;

	map<string, int> real_map;
	for (int i = 0; i < real_names.size(); i++)
		real_map[real_names[i]] = i;
	map<string, int>::iterator end = real_map.end();
	vector<string> rnames = org_real_names;
	if (rnames.size() == 0)
		rnames = real_names;

	// the emitted order follows org_real_names, restricted to realizations still present
	vector<string> ordered;
	set<string> emitted;
	for (auto rname : rnames)
		if (real_map.find(rname) != end)
		{
			ordered.push_back(rname);
			emitted.insert(rname);
		}
	// ...plus any live realization org_real_names has never heard of - mou renames every
	// member each generation, so the survivors that were parents arent in there and were
	// getting dropped, which left par_df() with fewer rows than obs_df()
	for (auto rname : real_names)
		if (emitted.find(rname) == emitted.end())
			ordered.push_back(rname);

	snap.values.resize(ordered.size(), snap.col_names.size());
	int irow = 0;
	for (auto rname : ordered)
	{
		Parameters pars = pest_scenario_ptr->get_ctl_parameters();
		if (tstat == transStatus::NUM)
		{
			par_transform.active_ctl2numeric_ip(pars);
		}
		else if (tstat == transStatus::MODEL) {
			par_transform.active_ctl2model_ip(pars);
		}

		int ireal = real_map[rname];
		pars.update_without_clear(var_names, reals.row(ireal));
		if (tstat == transStatus::MODEL)
			par_transform.model2ctl_ip(pars);
		else if (tstat == transStatus::NUM)
			par_transform.numeric2ctl_ip(pars);
		// here we need to check for tied parameters...
		else if ((has_tied) && (tstat == transStatus::CTL))
		{
			par_transform.active_ctl2model_ip(pars);
			par_transform.model2ctl_ip(pars);
		}
		replace_fixed(real_names[ireal], pars);

		snap.row_names.push_back(real_names[ireal]);
		for (int j = 0; j < snap.col_names.size(); j++)
			snap.values(irow, j) = pars[snap.col_names[j]];
		irow++;
	}
	return snap;
}

/**
 * @brief Push CTL-space values back into the ensemble.
 *
 * The inverse of get_ctl_snapshot(): forward-transform each realization from CTL into
 * whatever space this ensemble is currently in, keep the adjustable columns in `reals`, and
 * put the fixed values back into the per-realization fixed store (in the offset/scale form
 * save_fixed() uses). Tied parameters are skipped - they are derived from their parents when
 * needed, so there is nothing to write.
 *
 * Everything is matched by name, so the snapshot may be in any row/column order.
 */
void ParameterEnsemble::set_from_ctl_snapshot(const ParameterSnapshot& snap)
{
	if (pest_scenario_ptr == nullptr)
		throw_ensemble_error("ParameterEnsemble::set_from_ctl_snapshot(): no pest scenario set");
	if (snap.values.rows() != (int)snap.row_names.size())
		throw_ensemble_error("set_from_ctl_snapshot(): row count != row_names.size()");
	if (snap.values.cols() != (int)snap.col_names.size())
		throw_ensemble_error("set_from_ctl_snapshot(): col count != col_names.size()");

	map<string, int> col_idx, row_idx;
	for (int j = 0; j < snap.col_names.size(); j++)
		col_idx[snap.col_names[j]] = j;
	for (int i = 0; i < snap.row_names.size(); i++)
		row_idx[snap.row_names[i]] = i;

	vector<string> missing;
	for (auto& rname : real_names)
		if (row_idx.find(rname) == row_idx.end())
			missing.push_back(rname);
	if (missing.size() > 0)
		throw_ensemble_error("set_from_ctl_snapshot(): snapshot is missing realizations", missing);

	for (auto& vname : var_names)
		if (col_idx.find(vname) == col_idx.end())
			missing.push_back(vname);
	vector<string> fixed_names = pfinfo.get_fixed_names();
	for (auto& fname : fixed_names)
		if (col_idx.find(fname) == col_idx.end())
			missing.push_back(fname);
	if (missing.size() > 0)
		throw_ensemble_error("set_from_ctl_snapshot(): snapshot is missing parameters", missing);

	// Only realizations the caller actually changed are written. Going CTL -> NUM is not
	// bit-identical to the NUM values already stored (a log/exp round trip moves the last
	// bit), and in an iterative solve that ULP-level nudge grows over iterations. Comparing
	// against the current CTL values first makes "read a snapshot and write it back
	// unmodified" a true no-op, and leaves untouched realizations exactly as they were.
	ParameterSnapshot current = get_ctl_snapshot();
	map<string, int> cur_row_idx, cur_col_idx;
	for (int i = 0; i < current.row_names.size(); i++)
		cur_row_idx[current.row_names[i]] = i;
	for (int j = 0; j < current.col_names.size(); j++)
		cur_col_idx[current.col_names[j]] = j;

	vector<double> row_vals(snap.col_names.size());
	for (int i = 0; i < real_names.size(); i++)
	{
		int si = row_idx[real_names[i]];

		map<string, int>::iterator cur_it = cur_row_idx.find(real_names[i]);
		if (cur_it != cur_row_idx.end())
		{
			bool unchanged = true;
			for (int j = 0; j < snap.col_names.size(); j++)
			{
				map<string, int>::iterator cj = cur_col_idx.find(snap.col_names[j]);
				if (cj == cur_col_idx.end())
					continue;
				if (snap.values(si, j) != current.values(cur_it->second, cj->second))
				{
					unchanged = false;
					break;
				}
			}
			if (unchanged)
				continue;
		}

		for (int j = 0; j < snap.col_names.size(); j++)
			row_vals[j] = snap.values(si, j);

		// overlay the snapshot on a full control-file parameter set, then push it into
		// whatever space this ensemble stores
		Parameters pars = pest_scenario_ptr->get_ctl_parameters();
		pars.update_without_clear(snap.col_names, row_vals);
		if (tstat == transStatus::NUM)
			par_transform.ctl2numeric_ip(pars);
		else if (tstat == transStatus::MODEL)
			par_transform.ctl2model_ip(pars);

		for (int j = 0; j < var_names.size(); j++)
			reals(i, j) = pars.get_rec(var_names[j]);

		// fixed values are held with offset/scale applied - mirror save_fixed()
		if (fixed_names.size() > 0)
		{
			map<string, double> fmap;
			for (auto& fname : fixed_names)
			{
				double v = snap.values(si, col_idx[fname]);
				double scale = pest_scenario_ptr->get_ctl_parameter_info_ptr_4_mod()->get_parameter_rec_ptr(fname)->scale;
				double offset = pest_scenario_ptr->get_ctl_parameter_info_ptr_4_mod()->get_parameter_rec_ptr(fname)->offset;
				fmap[fname] = (v * scale) + offset;
			}
			pfinfo.add_realization(real_names[i], fmap);
		}
	}
	// the numbers were replaced wholesale, so any outstanding borrowed view is stale
	view_guard.invalidate();
}

/**
 * @brief To csv by reals.
 *
 * @param csv Description.
 * @param write_header Description.
 */
void ParameterEnsemble::to_csv_by_reals(ofstream &csv, bool write_header)
{
	ParameterSnapshot snap = get_ctl_snapshot();
	if (write_header)
	{
		csv << "real_name";
		for (auto& vname : snap.col_names)
			csv << ',' << pest_utils::lower_cp(vname);
		csv << endl;
	}
	for (int i = 0; i < snap.row_names.size(); i++)
	{
		csv << pest_utils::lower_cp(snap.row_names[i]);
		for (int j = 0; j < snap.col_names.size(); j++)
			csv << ',' << snap.values(i, j);
		csv << endl;
	}
}

/**
 * @brief Replace fixed.
 *
 * @param real_name Description.
 * @param pars Description.
 * @param to_model Description.
 */
/**
 * @brief Append rows from another ParameterEnsemble, INCLUDING their fixed-parameter values.
 *
 * Ensemble::append_other_rows() moves the matrix and the row names and nothing else - it lives
 * on the base class and knows nothing of the per-realization side channel, which is a
 * ParameterEnsemble member. Appending through it therefore drops whatever fixed values a
 * realization carried, and the realization quietly reverts to control values everywhere it is
 * later reported.
 *
 * That is what happened to mou's Pareto archive: the population files showed each member's
 * paired uncertain parameters correctly while the archive - the file that IS the answer -
 * showed the control value for every one of them.
 */
void ParameterEnsemble::append_rows_with_fixed(ParameterEnsemble& other, const vector<string>& rnames)
{
	Eigen::MatrixXd mat = other.get_eigen(rnames, vector<string>());
	append_other_rows(rnames, mat);
	carry_fixed_from(other, rnames);
}


/**
 * @brief Copy the per-realization fixed values for @p rnames out of @p other.
 *
 * Split from append_rows_with_fixed() because an ensemble can acquire rows without appending:
 * the matrix constructor builds one from an Eigen block and row names alone, which is how mou
 * SEEDS its archive - and that path carried no side channel either.
 */
void ParameterEnsemble::carry_fixed_from(ParameterEnsemble& other, const vector<string>& rnames)
{
	FixedParInfo& src = other.get_fixed_info();
	vector<string> src_names = src.get_fixed_names();
	if (src_names.size() == 0)
		return;
	//union the names rather than substitute: set_fixed_names() clears the map, so replacing
	//would discard whatever this ensemble already held for its existing rows
	map<string, map<string, double>> keep = pfinfo.get_fixed_info_map();
	vector<string> all_names = pfinfo.get_fixed_names();
	set<string> have(all_names.begin(), all_names.end());
	for (auto& n : src_names)
		if (have.find(n) == have.end())
			all_names.push_back(n);
	pfinfo.set_fixed_names(all_names);
	if (keep.size() > 0)
		pfinfo.add_realizations(keep);
	map<string, map<string, double>> add;
	for (auto& pname : src_names)
	{
		map<string, double> per_real;
		for (auto& rname : rnames)
		{
			double v;
			if (src.get_fixed_value(pname, rname, v))
				per_real[rname] = v;
		}
		if (per_real.size() > 0)
			add[pname] = per_real;
	}
	if (add.size() > 0)
		pfinfo.add_realizations(add);

	//Every row must now have an entry. Setting the names changes the contract: with no names,
	//get_real_fixed_values() short-circuits and returns nothing for anybody, which is why the
	//archive never complained before. With names, it iterates them and THROWS on a realization
	//it has never seen - and rows reach the archive by paths that carry no side channel at all.
	//Fill those from the control file, in model space, the way the fixed-parameter draw does.
	vector<string> now_names = pfinfo.get_fixed_names();
	if (now_names.size() > 0)
	{
		Parameters ctl = pest_scenario_ptr->get_ctl_parameters();
		ParameterInfo* pinfo = pest_scenario_ptr->get_ctl_parameter_info_ptr_4_mod();
		for (auto& rname : real_names)
		{
			double v;
			if (pfinfo.get_fixed_value(now_names[0], rname, v))
				continue;
			map<string, double> fill;
			for (auto& pname : now_names)
			{
				double cv = ctl.get_rec(pname);
				cv *= pinfo->get_parameter_rec_ptr(pname)->scale;
				cv += pinfo->get_parameter_rec_ptr(pname)->offset;
				fill[pname] = cv;
			}
			pfinfo.add_realization(rname, fill);
		}
	}
}


void ParameterEnsemble::replace_fixed(string real_name,Parameters &pars, bool to_model)
{
	
	map<string, double> rmap = pfinfo.get_real_fixed_values(real_name);
	double val, offset, scale;

	for (auto& r : rmap)
	{
		val = r.second;
		if (!to_model) {
			scale = pest_scenario_ptr->get_ctl_parameter_info_ptr_4_mod()->get_parameter_rec_ptr(r.first)->scale;
			offset = pest_scenario_ptr->get_ctl_parameter_info_ptr_4_mod()->get_parameter_rec_ptr(r.first)->offset;
			val -= offset;
			val /= scale;
		}
		pars.update_rec(r.first, val);
	}

	

}

/**
 * @brief Transform ip.
 *
 * @param to_tstat Description.
 */
void ParameterEnsemble::transform_ip(transStatus to_tstat)
{
	//transform the ensemble in place
	if (to_tstat == tstat)
		return;
	
	set<string> log_pars = par_transform.get_log10_ptr()->get_items();
	set<string>::iterator log_end = log_pars.end();
	int j = 0;
	if ((to_tstat == transStatus::NUM) && (tstat == transStatus::CTL))
	{	
		for (auto& var_name : var_names)
		{
			if (log_pars.find(var_name) != log_end)
			{
				reals.col(j) = reals.col(j).array().log10();
			}
			j++;
		}
		tstat = to_tstat;

	}
	else if ((to_tstat == transStatus::CTL) && (tstat == transStatus::NUM))
	{
		for (auto& var_name : var_names)
		{
			if (log_pars.find(var_name) != log_end)
			{
				reals.col(j) = Eigen::pow(10,reals.col(j).array());
			}
			j++;
		}
		tstat = to_tstat;

	}
	else
		throw_ensemble_error("ParameterEnsemble::transform_ip() only CTL to NUM implemented");

}
/**
 * @brief Get diagonal cov matrix.
 *
 * @return Description.
 */
Covariance ParameterEnsemble::get_diagonal_cov_matrix()
{
	transform_ip(transStatus::NUM);
	return Ensemble::get_diagonal_cov_matrix();
}

/**
 * @brief Observation ensemble.
 *
 * @param _pest_scenario_ptr Description.
 * @param _rand_gen_ptr Description.
 *
 * @return Description.
 */
ObservationEnsemble::ObservationEnsemble(Pest *_pest_scenario_ptr, std::mt19937* _rand_gen_ptr): Ensemble(_pest_scenario_ptr, _rand_gen_ptr)
{
}

ObservationEnsemble::ObservationEnsemble(Pest *_pest_scenario_ptr, std::mt19937* _rand_gen_ptr, Eigen::MatrixXd _reals,
	vector<string> _real_names, vector<string> _var_names) : Ensemble(_pest_scenario_ptr, _rand_gen_ptr)
{
	if (_reals.rows() != _real_names.size())
		throw_ensemble_error("ParameterEnsemble() _reals.rows() != _real_names.size()");
	if (_reals.cols() != _var_names.size())
		throw_ensemble_error("ParameterEnsemble() _reals.cols() != _var_names.size()");
	reals = _reals;
	var_names = _var_names;
	real_names = _real_names;
}

/**
 * @brief Observation ensemble.
 *
 * @param _pest_scenario Description.
 *
 * @return Description.
 */
ObservationEnsemble::ObservationEnsemble(Pest* _pest_scenario): Ensemble(_pest_scenario)
{

}

/**
 * @brief Initialize without noise.
 *
 * @param num_reals Description.
 */
void ObservationEnsemble::initialize_without_noise(int num_reals)
{
	var_names = pest_scenario_ptr->get_ctl_ordered_obs_names();
	Observations obs = pest_scenario_ptr->get_ctl_observations();
	Eigen::VectorXd obsvals = obs.get_data_eigen_vec(var_names);
	reals.resize(num_reals, var_names.size());
	for (int i = 0; i < num_reals; i++)
	{
		reals.row(i) = obsvals;
	}
	real_names.clear();
	stringstream ss;
	for (int i = 0; i < num_reals; i++)
	{
		ss.str("");
		ss << i;
		real_names.push_back(ss.str());
	}
	org_real_names = real_names;

}

/**
 * @brief Draw.
 *
 * @param num_reals Description.
 * @param cov Description.
 * @param plog Description.
 * @param level Description.
 * @param frec Description.
 */
void ObservationEnsemble::draw(int num_reals, Covariance &cov, PerformanceLog *plog, int level, ofstream& frec)
{
	//draw an obs ensemble using only nz obs names
	var_names = pest_scenario_ptr->get_ctl_ordered_nz_obs_names();
	Observations obs = pest_scenario_ptr->get_ctl_observations();
	ObservationInfo oi = pest_scenario_ptr->get_ctl_observation_info();
	map<string, vector<string>> grouper;
	vector<string> ogroups = pest_scenario_ptr->get_ctl_ordered_obs_group_names();
	vector<string> vars_in_group;
	vector<string> sorted_var_names;
	if (pest_scenario_ptr->get_pestpp_options().get_ies_group_draws())
	{
		for (auto group : ogroups)
		{
            vars_in_group.clear();
            for (auto &oname : var_names)
            {
                if (oi.get_group(oname) == group)
                    vars_in_group.push_back(oname);
            }
            if (vars_in_group.size() == 0)
                continue;
            sort(vars_in_group.begin(), vars_in_group.end());
            sorted_var_names.insert(sorted_var_names.end(), vars_in_group.begin(), vars_in_group.end());
            grouper[group] = vars_in_group;
        }
	}

    //check
    bool same = true;
    if (var_names.size() == sorted_var_names.size()) {
        //throw_ensemble_error("sorted obs names not equal to org obs names");
        for (int i = 0; i < var_names.size(); i++)
            if (var_names[i] != sorted_var_names[i]) {
                same = false;
                break;
            }
    }
    if (!same)
    {
        plog->log_event("observations not grouped by observation groups, reordering obs ensemble");
        cout << "observations not grouped by observations groups, reordering obs ensemble" << endl;
        var_names = sorted_var_names;
    }
    else
    {
        sorted_var_names = var_names;
    }

	Ensemble::draw(num_reals, cov, obs, sorted_var_names, grouper, plog, level);

	//apply any bounds that were supplied (var_names is still just the nz obs here)
	enforce_obs_bounds(frec, true);

	//now fill in all the zero-weighted obs
	Eigen::MatrixXd drawn = reals;
	vector<string> full_var_names = pest_scenario_ptr->get_ctl_ordered_obs_names();
	reals.resize(num_reals, full_var_names.size());
	reals.setConstant(-1.0e30);
	map<string, int> vmap;
	for (int i = 0; i < var_names.size(); i++)
		vmap[var_names[i]] = i;
	map<string, int>::iterator end = vmap.end();
	//for (auto n : full_var_names)
	string n;
	double val;
	for (int i = 0; i < full_var_names.size(); i++)
	{
		n = full_var_names[i];
		if (vmap.find(n) != end)
			reals.col(i) = drawn.col(vmap[n]);
		else
		{
			val = obs.get_rec(n);
			reals.col(i).setConstant(val);
		}
	}
	var_names = full_var_names;

}

/**
 * @brief Clamp realizations to the obs 'lower_bound' / 'upper_bound' external columns.
 *
 * this used to live inline in draw().  it is pulled out so the structural noise draws at a
 * reinflation can be clamped the same way.  draw() calls it with report = true, which writes
 * the same bounded-obs listing it always has.  whenever any value is actually clamped, a count
 * per obs is written as well, whoever the caller is.
 *
 * @param frec the rec file stream.
 * @param report list every bounded obs and its bounds.
 * @param names the obs to clamp; empty means all of var_names.
 *
 * @return the number of values clamped.
 */
int ObservationEnsemble::enforce_obs_bounds(ofstream& frec, bool report, const vector<string>& names)
{
	map<string, double> lower_bnd = pest_scenario_ptr->get_ext_file_double_map("observation data external", "lower_bound");
	map<string, double> upper_bnd = pest_scenario_ptr->get_ext_file_double_map("observation data external", "upper_bound");
	if ((lower_bnd.size() == 0) && (upper_bnd.size() == 0))
		return 0;
	set<string> snames(names.begin(), names.end());
	if (report)
	{
		frec << "Note: the following observations contain 'lower_bound' and/or 'upper_bound' information that will be" << endl;
		frec << "      enforced on the additive noise realizations: " << endl;
	}
	double v, lb, ub;
	Eigen::VectorXd col;
	string var_name;
	int total = 0, count;
	vector<pair<string, int>> clamped;
	for (int j = 0; j < reals.cols(); j++)
	{
		var_name = var_names[j];
		if ((snames.size() > 0) && (snames.find(var_name) == snames.end()))
			continue;
		lb = std::numeric_limits<double>::lowest();
		ub = 1.79769e+308;//std::numeric_limits<double>::max();
		if (auto lb_it = lower_bnd.find(var_name); lb_it != lower_bnd.end())
		{
			lb = lb_it->second;
		}
		if (auto ub_it = upper_bnd.find(var_name); ub_it != upper_bnd.end())
		{
			ub = ub_it->second;
		}
		if (report)
			frec << var_name << " " << lb << " " << ub << endl;
		col = reals.col(j);
		count = 0;
		for (int i = 0; i < reals.rows(); i++)
		{
			v = col(i);
			if ((v < lb) || (v > ub))
				count++;
			v = v < lb ? lb : v;
			col(i) = v > ub ? ub : v;
		}
		reals.col(j) = col;
		if (count > 0)
		{
			clamped.push_back(make_pair(var_name, count));
			total += count;
		}
	}
	if (total > 0)
	{
		frec << "Note: obs bound enforcement clamped " << total << " values in " << clamped.size()
			 << " observations (obs name, number of realizations clamped):" << endl;
		for (auto& c : clamped)
			frec << "      " << c.first << " " << c.second << endl;
	}
	return total;
}

/**
 * @brief Update from obs.
 *
 * @param row_idx Description.
 * @param obs Description.
 */
void ObservationEnsemble::update_from_obs(int row_idx, Observations &obs)
{
	//update a row in reals from an int id
	if (row_idx >= real_names.size())
		throw_ensemble_error("ObservtionEnsemble.update_from_obs() obs_idx out of range");
	reals.row(row_idx) = obs.get_data_eigen_vec(var_names);
	return;
}

/**
 * @brief Update from obs.
 *
 * @param real_name Description.
 * @param obs Description.
 */
void ObservationEnsemble::update_from_obs(string real_name, Observations &obs)
{
	//update a row in reals from a string id
	vector<string>::iterator real,start = real_names.begin(), end = real_names.end();
	real = find(start, end, real_name);
	if (real == end)
	{
		throw_ensemble_error("real_name not in real_names:" + real_name);
	}
	update_from_obs(real - start, obs);
}

/**
 * @brief Update from runs.
 *
 * @param real_run_ids Description.
 * @param run_mgr_ptr Description.
 *
 * @return Description.
 */
vector<int> ObservationEnsemble::update_from_runs(map<string, int>& real_run_ids, RunManagerAbstract* run_mgr_ptr,
	const vector<string>& par_real_names, vector<int>* abandoned_idxs)
{
	ParameterEnsemble run_mgr_pe(pest_scenario_ptr, rand_gen_ptr);
	return update_from_runs(real_run_ids, run_mgr_ptr, run_mgr_pe, par_real_names, abandoned_idxs);
}

//where each of names sits in the run storage names. usually they are the same list in the same
//order, so check that first; otherwise look them up once. every name has to be in storage
static vector<int> storage_positions(const vector<string>& stor_names, const vector<string>& names, const string& what)
{
	vector<int> idx(names.size());
	if (stor_names == names)
	{
		for (int i = 0; i < idx.size(); i++)
			idx[i] = i;
		return idx;
	}
	unordered_map<string_view, int> stor_map;
	stor_map.reserve(stor_names.size());
	for (int i = 0; i < stor_names.size(); i++)
		stor_map.emplace(string_view(stor_names[i]), i);
	vector<string> missing;
	for (int i = 0; i < names.size(); i++)
	{
		auto it = stor_map.find(string_view(names[i]));
		if (it == stor_map.end())
			missing.push_back(names[i]);
		else
			idx[i] = it->second;
	}
	if (missing.size() > 0)
	{
		stringstream ss;
		ss << "ObservationEnsemble.update_from_runs(): " << missing.size() << " " << what
		   << " names not found in run storage, first one: " << missing[0];
		throw runtime_error(ss.str());
	}
	return idx;
}

/**
 * @brief Update from runs.
 *
 * @param real_run_ids Description.
 * @param run_mgr_ptr Description.
 * @param run_mgr_pe Description.
 *
 * @return Description.
 */
vector<int> ObservationEnsemble::update_from_runs(map<string, int>& real_run_ids, RunManagerAbstract* run_mgr_ptr, ParameterEnsemble& run_mgr_pe,
	const vector<string>& par_real_names, vector<int>* abandoned_idxs)
{
	//run_mgr_pe is reset here and filled with the parameter value from the run mgr - these can be used to check that the
	//par values from the run mgr are consistent with what par values were desired

	//update the obs ensemble in place from the run manager

	vector<int> failed_real_idxs;
	run_mgr_pe = ParameterEnsemble(pest_scenario_ptr, rand_gen_ptr);
	vector<string> par_names = pest_scenario_ptr->get_ctl_parameters().get_keys();
	run_mgr_pe.reserve(real_names,par_names);
	run_mgr_pe.set_zeros();

	//read each run as the plain vectors run storage holds, and put them in place through
	//position maps worked out once here. going through Parameters/Observations rebuilt a
	//name-keyed map of every obs for every run and then looked every name up again to fill
	//the row - with millions of obs that was most of the time spent here
	const vector<string>& stor_par_names = run_mgr_ptr->get_par_name_vec();
	const vector<string>& stor_obs_names = run_mgr_ptr->get_obs_name_vec();
	vector<int> obs_idx = storage_positions(stor_obs_names, var_names.get(), "observation");
	vector<int> par_idx = storage_positions(stor_par_names, par_names, "parameter");
	vector<double> par_vec, obs_vec;
	Eigen::VectorXd real(par_names.size());

	//resolve each run's par realization name against membership as it stands right now.
	//this is the whole point of keying by name: the caller may have added, dropped or
	//reordered realizations since add_runs() was called.
	const vector<string>& key_names = par_real_names.size() > 0 ? par_real_names : real_names;
	vector<pair<int,int>> resolved = resolve_run_positions(real_run_ids, key_names, real_names.size());
	for (auto &rr : resolved)
	{
		//ask about this run only. get_failed_run_ids() reads the status of every run in storage, and
		//mou calls this function once per population member for the nested stacks - with 900 members
		//and 28,000 runs that was 26 million status reads and hours of processing
		if (run_mgr_ptr->n_run_failures_exceeded(rr.second))
		{
			failed_real_idxs.push_back(rr.first);
		}

		// get_run() answers FALSE when the run did not complete, and that answer must be
		// honoured - it fills `obs` either way, so ignoring it processes whatever the storage
		// record happens to hold.
		//
		// Which is never nothing, and never obviously wrong. RunStorage::add_run() writes only
		// the status byte, the info text and the PARAMETER block; the observation region of
		// the record is skipped and the file grows past it, so it is a hole that reads back as
		// ZEROS. Not the no_data sentinel - zeros, which are a plausible observation value
		// that no sentinel check will ever flag. And where preemption has stored partial
		// results, update_run_partial() has written real numbers into that same region, which
		// then read back as though the run had finished.
		//
		// The gap is runs that are neither completed NOR in failed_runs: model failures were
		// always handled, cancelled runs were not, and a cancelled run took this branch and
		// contributed its record verbatim to the ensemble.
		//
		// Not preemption-specific, which is why the check belongs here rather than around the
		// cancel. Treating it as a failed realization is also what makes screening
		// result-preserving: the realization is dropped, which is exactly what
		// drop_bad_reals() would have done to it once it finished and was seen to violate.
		else
		{
			// get_run() fills pars/obs from the stored record whatever it answers, so what
			// matters is whether the record actually HOLDS anything - not the status byte.
			//
			// The status byte was the obvious test and it is the wrong one, because its
			// meaning is not shared across run managers. Under the EXTERNAL run manager the
			// caller's own script writes observations into run storage and leaves the status
			// at the 0 that add_run() set, signalling failure only by explicitly writing a
			// negative value. Status 0 there means "fine, here are your values", so rejecting
			// status <= 0 dropped every realization of every external run.
			//
			// Asking about the values instead is run-manager agnostic, and it is answerable
			// only because add_run() now initializes the observation block to no_data. It used
			// to leave a hole that read back as zeros, which is a plausible observation value
			// and indistinguishable from a real result - that is the whole reason a run which
			// never completed could contribute confident numbers to an ensemble.
			run_mgr_ptr->get_run(rr.second, par_vec, obs_vec);
			bool abandoned = run_mgr_ptr->run_was_abandoned(rr.second);
			bool no_values = true;
			if (!abandoned)
			{
				for (auto& v : obs_vec)
					if (v != Observations::no_data)
					{
						no_values = false;
						break;
					}
			}
			if (abandoned || no_values)
			{
				failed_real_idxs.push_back(rr.first);
				// ...and separately note the ones that were CANCELLED rather than failed, so
				// the caller can say which is which. The realization is lost either way; only
				// the wording differs, and it differs a lot to whoever reads it.
				if ((abandoned_idxs != nullptr) && abandoned)
					abandoned_idxs->push_back(rr.first);
			}
			else
			{
				int nvar = obs_idx.size();
				for (int j = 0; j < nvar; j++)
					reals(rr.first, j) = obs_vec[obs_idx[j]];
				for (int j = 0; j < par_idx.size(); j++)
					real[j] = par_vec[par_idx[j]];
				run_mgr_pe.update_real_ip(real_names[rr.first], real);
			}
		}
	}
	return failed_real_idxs;
}

/**
 * @brief Map queued runs onto the rows their realizations occupy now.
 */
vector<pair<int,int>> ObservationEnsemble::resolve_run_positions(const map<string,int>& real_run_ids,
	const vector<string>& key_names, int n_rows)
{
	vector<pair<int,int>> resolved;
	//walk positions rather than the map so the result is in ascending row order regardless of
	//how the names sort, and so a row with no queued run is simply passed over
	int n = key_names.size() < n_rows ? key_names.size() : n_rows;
	map<string,int>::const_iterator rit, rend = real_run_ids.end();
	for (int i = 0; i < n; i++)
	{
		rit = real_run_ids.find(key_names[i]);
		//no run was queued for this realization, or it was added after the runs went out
		if (rit == rend)
			continue;
		resolved.push_back(pair<int,int>(i, rit->second));
	}
	return resolved;
}

/**
 * @brief From binary.
 *
 * @param file_name Description.
 */
void ObservationEnsemble::from_binary(string file_name)
{
	//load obs en from binary jco-type file
	vector<string> names = pest_scenario_ptr->get_ctl_ordered_nz_obs_names();
	if (names.size() == 0)
	{
		names = pest_scenario_ptr->get_ctl_ordered_obs_names();
	}
	Ensemble::from_binary(file_name, names, false);
	unordered_set<string>svar_names(var_names.begin(), var_names.end());
	vector<string> missing;
	for (auto& name : pest_scenario_ptr->get_ctl_ordered_nz_obs_names())
		if (svar_names.find(name) == svar_names.end())
			missing.push_back(name);
	if (missing.size() > 0)
		throw_ensemble_error("from_binary() error: the following non-zero-weighted obs names in the control file are not in the binary obs ensemble file:", missing);
	names = pest_scenario_ptr->get_ctl_ordered_obs_names();
	missing.clear();
	svar_names.clear();
	svar_names.insert(names.begin(),names.end());
	unordered_set<string>::iterator send = svar_names.end();

    for (auto& name : var_names)
    {
        if (svar_names.find(name) == send)
        {
            missing.push_back(name);
        }
    }
    if (missing.size() > 0)
    {
        //drop these extra vars
        drop_cols(missing);
    }
	if (var_names.size() < names.size())
	{
		Eigen::MatrixXd full(reals.rows(), names.size());
		full.setZero();
		int icol;
		for (int j = 0; j < names.size(); j++)
		{
			icol = var_names.find(names[j]);
			if (icol >= 0)
				full.col(j) = reals.col(icol);
		}
		var_names = names;
		reals = full;
	}
}

/**
 * @brief From csv.
 *
 * @param file_name Description.
 */
void ObservationEnsemble::from_csv(string file_name)
{
	//load the obs en from a csv file
	var_names = pest_scenario_ptr->get_ctl_ordered_obs_names();
	bool csv_by_reals = pest_scenario_ptr->get_pestpp_options().get_ies_csv_by_reals();
	ifstream csv(file_name);
	if (!csv.good())
		throw runtime_error("error opening observation csv " + file_name + " for reading");
	vector<string> names = pest_scenario_ptr->get_ctl_ordered_nz_obs_names();
	bool forgive = false;
	if (names.size() == 0)
	{
		names = pest_scenario_ptr->get_ctl_ordered_obs_names();
		forgive = true;
	}

	pair<map<string,int>, map<string, int>> p = prepare_csv(names, csv, forgive);

	map<string, int> header_info = p.first, index_info = p.second;
	//blast through the file to get number of reals
	string line;
	int num_reals;
	if (csv_by_reals)
		num_reals = index_info.size();
	else
		num_reals = header_info.size();
	
	csv.close();
	csv.open(file_name);
	if (!csv.good())
		throw runtime_error("error re-opening observation csv " + file_name + " for reading");
	getline(csv, line);
	//Ensemble::read_csv(num_reals, csv,header_info,index_info);
	if (csv_by_reals)
		Ensemble::read_csv_by_reals(num_reals, csv, header_info, index_info);
	else
		Ensemble::read_csv_by_vars(num_reals, csv, header_info, index_info);
}

/**
 * @brief From eigen mat.
 *
 * @param mat Description.
 * @param _real_names Description.
 * @param _var_names Description.
 */
void ObservationEnsemble::from_eigen_mat(Eigen::MatrixXd mat, const vector<string> &_real_names, const vector<string> &_var_names)
{
	//reset obs en from components
	vector<string> missing;
	vector<string>::const_iterator start = _var_names.begin();
	vector<string>::const_iterator end = _var_names.end();

	for (auto &name : pest_scenario_ptr->get_ctl_ordered_obs_names())
		if (find(start, end, name) == end)
			missing.push_back(name);
	if (missing.size() > 0)
		throw_ensemble_error("ObservationEnsemble.from_eigen_mat() the following obs names not found: ", missing);
	Ensemble::from_eigen_mat(mat, _real_names, _var_names);
}

DrawThread::DrawThread(PerformanceLog * _performance_log, Covariance & _cov,
	Eigen::MatrixXd *_draws_ptr, vector<string> &_group_keys, const map<string, vector<string>> &_grouper) : cov(_cov),
	group_keys(_group_keys), grouper(_grouper)
{

	performance_log = _performance_log;
	draws_ptr = _draws_ptr;
}


/**
 * @brief Work.
 *
 * @param thread_id Description.
 * @param num_reals Description.
 * @param ies_verbose Description.
 * @param idx_map Description.
 * @param std_map Description.
 */
void DrawThread::work(int thread_id, int num_reals, int ies_verbose, map<string, int> idx_map, map<string,double> std_map)
{
	stringstream ss;

	unique_lock<mutex> cov_guard(cov_lock,defer_lock);
	unique_lock<mutex> draw_guard(draw_lock,defer_lock);
	unique_lock<mutex> pfm_guard(pfm_lock,defer_lock);
	unique_lock<mutex> key_guard(key_lock, defer_lock);
	int count = 0;
	string group;
	vector<string> names;
	Covariance gcov;
	vector<int> idx;
	Eigen::MatrixXd block, proj;
	RedSVD::RedSymEigen<Eigen::SparseMatrix<double>> eig;
	while (true)
	{
		//get the key for more work, or return if all work done
		while (true)
		{
			if (key_guard.try_lock())
			{
				if (group_keys.size() == 0)
				{
					ss.str("");
					ss << "draw thread: " << thread_id << " processed " << count << " groups";
					if (ies_verbose > 1)
					{
						cout << ss.str() << endl;

					}
					while (true)
					{
						if (pfm_guard.try_lock())
						{
							performance_log->log_event(ss.str());
							pfm_guard.unlock();
							break;
						}
					}
					key_guard.unlock();
					return;
				}
			}
			group = group_keys[group_keys.size() - 1];
			group_keys.pop_back();
			names = grouper[group];
			if (names.size() == 0)
			{
				ss.str("");
				ss << "no entries for grouper key:" << group;
				while (true)
				{
					if (pfm_guard.try_lock())
					{
						performance_log->log_event(ss.str());
						pfm_guard.unlock();
						break;
					}
				}
				key_guard.unlock();
				continue;
			}
			key_guard.unlock();
			break;
		}
		
		if (ies_verbose > 1)
		{
			ss.str("");
			ss << "...processing " << group << " with " <<names.size() << " elements" << endl;
			cout << ss.str();
			while (true)
			{
				if (pfm_guard.try_lock())
				{
					performance_log->log_event(ss.str());
					pfm_guard.unlock();
					break;
				}
			}
		}

		//if there is only one par in the group
		if (names.size() == 1)
		{
			ss.str("");
			ss << "thread: " << thread_id << " - only one element in group " <<group << ", scaling by std";
			while (true)
			{
				if (pfm_guard.try_lock())
				{
					performance_log->log_event(ss.str());
					pfm_guard.unlock();
					break;
				}
			}
			int j = idx_map[names[0]];
			while (true)
			{
				if (draw_guard.try_lock())
				{
					draws_ptr->col(j) *= std_map[names[0]];
					draw_guard.unlock();
					break;
				}
			}
			
			continue;
		}

		//get a sub cov
		while (true)
		{
			if (cov_guard.try_lock())
			{
				gcov = cov.get(names);
				cov_guard.unlock();
				break;
			}
		}
		
		if (ies_verbose > 2)
		{
			gcov.to_ascii(group + "_cov.dat");
		}

		idx.clear();
		for (auto n : names)
			idx.push_back(idx_map[n]);

		if (idx.size() != idx[idx.size() - 1] - idx[0] + 1)
		{
			ss.str("");
			ss << "thread: " << thread_id << " - DrawThread error: idx out of order for group: " << group;
			while (true)
			{
				if (pfm_guard.try_lock())
				{
					performance_log->log_event(ss.str());
					pfm_guard.unlock();
					break;
				}
			}
			throw runtime_error(ss.str());
		}


		double fac = gcov.e_ptr()->diagonal().minCoeff();
		ss.str("");
		ss << "thread: " << thread_id <<  " - min variance for group " << group << ": " << fac;
		while (true)
		{
			if (pfm_guard.try_lock())
			{
				performance_log->log_event(ss.str());
				pfm_guard.unlock();
				break;
			}
		}

		
		ss.str("");
		ss << "thread: " << thread_id <<  " - Randomized Eigen decomposition of full cov for " << names.size() << " element matrix" << endl;
		while (true)
		{
			if (pfm_guard.try_lock())
			{
				performance_log->log_event(ss.str());
				pfm_guard.unlock();
				break;
			}
		}
		eig.compute(*gcov.e_ptr() * (1.0 / fac), names.size());

		proj = (eig.eigenvectors() * (fac *eig.eigenvalues()).cwiseSqrt().asDiagonal());

		if (ies_verbose > 2)
		{
			ofstream f(group + "_evec.dat");
			f << eig.eigenvectors() << endl;
			//f << svd.matrixU() << endl;
			f.close();
			ofstream ff(group + "_sqrt_evals.dat");
			ff << (fac * eig.eigenvalues()).cwiseSqrt() << endl;
			//ff << svd.singularValues() << endl;
			ff.close();
			ofstream fff(group + "_proj.dat");
			fff << proj << endl;
			fff.close();
		}
		while (true)
		{
			if (draw_guard.try_lock())
			{
				block = draws_ptr->block(0, idx[0], num_reals, idx.size());
				draws_ptr->block(0, idx[0], num_reals, idx.size()) = (proj * block.transpose()).transpose();
				draw_guard.unlock();
				break;
			}
		}
		

	}

}

/**
 * @brief Fixed par info.
 *
 * @param _fixed_names Description.
 *
 * @return Description.
 */
FixedParInfo::FixedParInfo(vector<string> _fixed_names)
{
	fixed_names = _fixed_names;
	initialized = false;
	initialize();
}

/**
 * @brief Get fixed value.
 *
 * @param pname Description.
 * @param rname Description.
 * @param value Description.
 *
 * @return Description.
 */
bool FixedParInfo::get_fixed_value(const string& pname, const string& rname, double& value)
{
	if (fixed_names.size() == 0)
	{
		return false;
	}
	auto fi_it = fixed_info.find(pname);
	if (fi_it == fixed_info.end())
	{
		return false;
	}
	auto rn_it = fi_it->second.find(rname);
	if (rn_it == fi_it->second.end())
	{
		return false;
	}

	value = rn_it->second;
	return true;
}

/**
 * @brief Get par fixed values.
 *
 * @param pname Description.
 *
 * @return Description.
 */
map<string, double> FixedParInfo::get_par_fixed_values(const string& pname)
{
	if (!initialized)
	{
		throw runtime_error("FixedParInfo::get_par_fixed_values(): not initialized");
	}
	if (fixed_names.size() == 0)
	{
		return map<string, double>();
	}
	auto fi_it = fixed_info.find(pname);
	if (fi_it == fixed_info.end())
	{
		throw runtime_error("FixedParInfo::get_par_fixed_values(): pname '"+pname+"' not in fixed_info");
	}

	return fi_it->second;
}

/**
 * @brief Get real fixed values.
 *
 * @param rname Description.
 * @param pnames Description.
 *
 * @return Description.
 */
vector<double> FixedParInfo::get_real_fixed_values(const string& rname, vector<string>& pnames)
{
	if (!initialized)
	{
		throw runtime_error("FixedParInfo::get_real_fixed_values(): not initialized");
	}
	if (fixed_names.size() == 0)
	{
		return vector<double>();
	}
	vector<double> real_vals(pnames.size());
	int c = 0;
	for (auto& name : pnames)
	{
		// one lookup per level - this used to walk fixed_info four times for every name
		auto fi_it = fixed_info.find(name);
		if (fi_it == fixed_info.end())
			throw runtime_error("FixedParInfo::get_real_fixed_values(): pname '" + name +"' not in fixed_info");
		auto rn_it = fi_it->second.find(rname);
		if (rn_it == fi_it->second.end())
			throw runtime_error("FixedParInfo::get_real_fixed_values(): rname '" + rname + "' not in fixed_info");
		real_vals[c] = rn_it->second;
		c++;
	}
	return real_vals;
}

/**
 * @brief Get real fixed values.
 *
 * @param rname Description.
 *
 * @return Description.
 */
map<string, double> FixedParInfo::get_real_fixed_values(const string& rname)
{
	if (!initialized)
	{
		throw runtime_error("FixedParInfo::get_real_fixed_values(): not initialized");
	}
	if (fixed_names.size() == 0)
	{
		return map<string, double>();
	}
	map<string, double> rmap;
	double val;

	for (auto& fi : fixed_info)
	{
		if (fi.second.find(rname) == fi.second.end())
		{
			throw runtime_error("FixedParInfo::get_real_fixed_values(): rname '" + rname + "' not in fixed_info");
		}
		rmap[fi.first] = fi.second.at(rname);
	}
	return rmap;
}

/**
 * @brief Add realization.
 *
 * @param rname Description.
 * @param rvals Description.
 * @param pnames Description.
 */
void FixedParInfo::add_realization(string rname, Eigen::VectorXd& rvals, vector<string>& pnames)
{
	if (!initialized)
	{
		throw runtime_error("FixedParInfo::add_realization(): not initialized");
	}
	if (fixed_names.size() == 0)
	{
		return;
	}
	if (rvals.size() != pnames.size())
	{
		throw runtime_error("FixedParInfo::add_realization(): rvals.size() != pnames.size()");
	}
	map<string, double> v;
	for (int i = 0; i < rvals.size(); i++)
		v[pnames[i]] = rvals[i];
	map<string,double>::iterator  end = v.end();
	for (auto& name : fixed_names)
	{
		if (v.find(name) == end)
			throw runtime_error("FixedParInfo::add_realization(): fixed name '" + name + "' not in pnames");
		fixed_info.at(name)[rname] = v.at(name);
	}
}

/**
 * @brief Get real names.
 *
 * @return Description.
 */
vector<string> FixedParInfo::get_real_names()
{
    if (!initialized)
    {
        return vector<string>();
    }
    if (fixed_names.size() == 0)
    {
        return vector<string>();
    }
    vector<string> rnames;
    for (auto& fi : fixed_info)
    {
        for (auto& ri : fi.second)
        {
            rnames.push_back(ri.first);
        }
    }
    return rnames;

}

/**
 * @brief Add realizations.
 *
 * @param other_fixed_info Description.
 */
void FixedParInfo::add_realizations(map<string,map<string,double>>& other_fixed_info)
{
    if (!initialized)
    {
        throw runtime_error("FixedParInfo::update_realizations: not initialized");
    }
    if (fixed_names.size() == 0)
    {
        //this needs to be error checked..
        fixed_info = other_fixed_info;
        return;
    }
    map<string,map<string,double>>::iterator end = fixed_info.end();
    for (auto& ofi : other_fixed_info)
    {
        if (fixed_info.find(ofi.first) == end)
        {
            throw runtime_error("FixedParInfo::add_realizations() error: pname "+ofi.first+" not in fixed_info");
        }
        for (auto& ori : ofi.second)
        {
            //probably should error check this also to make sure other_fixed_info isn't replacing things...
            fixed_info.at(ofi.first)[ori.first] = ori.second;
        }
    }
}


/**
 * @brief Add realization.
 *
 * @param rname Description.
 * @param rvals Description.
 */
void FixedParInfo::add_realization(string rname, map<string, double>& rvals)
{
    if (!initialized)
    {
        throw runtime_error("FixedParInfo::add_realization(): not initialized");
    }
    if (fixed_names.size() == 0)
    {
        return;
    }
    map<string,double>::iterator  end = rvals.end();
    for (auto& name : fixed_names)
    {
        if (rvals.find(name) == end)
            throw runtime_error("FixedParInfo::add_realization(): fixed name '" + name + "' not in pnames");
        fixed_info.at(name)[rname] = rvals.at(name);
    }


}

/**
 * @brief Keep realizations.
 *
 * @param keep Description.
 */
void FixedParInfo::keep_realizations(const vector<string>& keep)
{
	if (!initialized)
	{
		throw runtime_error("FixedParInfo::keep_realizations(): not initialized");
	}
	if (fixed_names.size() == 0)
	{
		return;
	}

	set<string> skeep(keep.begin(), keep.end());
	set<string>::iterator end = skeep.end();
	set<string> sdrop;
	map<string, double> rmap = fixed_info.at(fixed_names[0]);
	for (auto& r : rmap)
		if (skeep.find(r.first) == end)
			sdrop.emplace(r.first);
	end = sdrop.end();
	for (auto& fi : fixed_info)
	{
		for (auto it = fi.second.begin(); it != fi.second.end();)
		{
			if (sdrop.find(it->first) != end)
			{
				fi.second.erase(it++);
			}
			else
			{
				++it;
			}
		}
	}
}


/**
 * @brief Update realizations.
 *
 * @param other_var_names Description.
 * @param other_real_names Description.
 * @param other_mat Description.
 */
void FixedParInfo::update_realizations(const vector<string>& other_var_names, const vector<string>& other_real_names, const Eigen::MatrixXd& other_mat)
{
	if (!initialized)
	{
		throw runtime_error("FixedParInfo::update_realizations: not initialized");
	}
	if (fixed_names.size() == 0)
	{
		return;
	}
	for (int j = 0; j < other_var_names.size(); j++)
	{
		auto fi_it = fixed_info.find(other_var_names[j]);
		if (fi_it == fixed_info.end())
			continue;
		for (int i = 0; i < other_real_names.size(); i++)
		{
			fi_it->second[other_real_names[i]] = other_mat(i, j);
		}
	}
}

/**
 * @brief Update par values.
 *
 * @param pval_map Description.
 */
void FixedParInfo::update_par_values(const map<string, double>& pval_map)
{
	for (auto& p : pval_map)
	{
		if (auto fi_it = fixed_info.find(p.first); fi_it != fixed_info.end())
		{
			for (auto& pm : fi_it->second)
			{
				pm.second = p.second;
			}

		}
	}
}

/**
 * @brief Fill fixed.
 *
 * @param fixed_map Description.
 * @param rnames Description.
 */
void FixedParInfo::fill_fixed(map<string, double>& fixed_map, vector<string>& rnames)
{
	if (!initialized)
	{
		throw runtime_error("FixedParInfo::update_realizations: not initialized");
	}
	if (fixed_names.size() == 0)
	{
		return;
	}
	for (auto& pname : fixed_names)
	{
		double fval = fixed_map.at(pname);
		for (auto& rname : rnames)
			fixed_info.at(pname)[rname] = fval;
	}

}



void FixedParInfo::add_fixed_names(const vector<string>& _fixed_names)
{
	for (auto& name : _fixed_names)
	{
		if (fixed_info.find(name) != fixed_info.end())
			continue;
		fixed_names.push_back(name);
		fixed_info[name] = map<string, double>();
	}
	initialized = true;
}

/**
 * @brief Initialize.
 */
void FixedParInfo::initialize()
{
	fixed_info.clear();

	for (auto& name : fixed_names)
	{
		fixed_info[name] = map<string, double>();
	}
	initialized = true;
	
}
