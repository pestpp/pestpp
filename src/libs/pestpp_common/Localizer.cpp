/**
 * @file Localizer.cpp
 * @brief Implementation of Localizer.
 */
#include <random>
#include <algorithm>
#include <iomanip>
#include <unordered_set>
#include <iterator>
#include "Ensemble.h"
#include "RestartController.h"
#include "utilities.h"
#include "ParamTransformSeq.h"
#include "ObjectiveFunc.h"
#include "RedSVD-h.h"
#include "covariance.h"
#include "PerformanceLog.h"
#include "system_variables.h"
#include "Localizer.h"

/**
 * @brief Initialize.
 *
 * @param performance_log Description.
 * @param frec Description.
 * @param forgive_missing Description.
 *
 * @return Description.
 */
bool Localizer::initialize(PerformanceLog *performance_log, ofstream& frec, bool forgive_missing)
{
	stringstream ss;
	how = How::OBSERVATIONS; //set this for the case with no localization
	string loc_typ;
	string how_str;

	par2col_map.clear();
	obs2row_map.clear();
	colname2col_map.clear();
	rowname2row_map.clear();

	how_str = pest_scenario_ptr->get_pestpp_options().get_ies_localize_how();
	loc_typ = pest_scenario_ptr->get_pestpp_options().get_ies_loc_type();
	if (loc_typ[0] == 'C')
	{
	    ss.str("");
	    ss << "WARNING: covariance type localization deprecated, resetting to local-analysis";
        frec << ss.str() << endl;
        cout << ss.str() << endl;
        performance_log->log_event(ss.str());
		loctyp = LocTyp::LOCALANALYSIS;
	}
	else if (loc_typ[0] == 'L')
	{
		loctyp = LocTyp::LOCALANALYSIS;
	}
	else
	{
	    performance_log->log_event("Localizer error: 'ies_localization_type' must start with 'C' (covariance) or 'L' (local analysis) not " + loc_typ);
	    cout << "Localizer error: 'ies_localization_type' must start with 'C' (covariance) or 'L' (local analysis) not " << loc_typ << endl;
		throw runtime_error("Localizer error: 'ies_localization_type' must start with 'C' (covariance) or 'L' (local analysis) not " + loc_typ);
	}

    how = How::PARAMETERS;
    if (how_str[0] == 'P')
    {

    }
    else if (how_str[0] == 'O')
    {
        ss.str("");
        ss << "WARNING: localization 'how' by observations is deprecated, resetting to 'how' by parameters";
        frec << ss.str() << endl;
        cout << ss.str() << endl;
        performance_log->log_event(ss.str());
        how = How::PARAMETERS;
    }
//	if (how_str[0] == 'P')
//	{
//		how = How::PARAMETERS;
//	}
//	else if (how_str[0] == 'O')
//	{
//		how = How::OBSERVATIONS;
//	}
	else
	{
	    performance_log->log_event("Localizer error: 'ies_localize_how' or 'da_localize_how' must start with 'P' (pars) or 'O' (obs) not " + how_str);
	    cout << "Localizer error: 'ies_localize_how' or 'da_localize_how' must start with 'P' (pars) or 'O' (obs) not \" + how_str" << endl;
	    throw runtime_error("Localizer error: 'ies_localize_how' or 'da_localize_how' must start with 'P' (pars) or 'O' (obs) not " + how_str);
	}

//	if ((loctyp == LocTyp::COVARIANCE) && (how == How::OBSERVATIONS)) {
//        performance_log->log_event("Localizer error: covariance localization can only be used with localization by parameters");
//        cout << "Localizer error: covariance localization can only be used with localization by parameters" << endl;
//
//        throw runtime_error(
//                "Localizer error: covariance localization can only be used with localization by parameters");
//    }
	string filename = pest_scenario_ptr->get_pestpp_options().get_ies_localizer();
	autoadaloc = pest_scenario_ptr->get_pestpp_options().get_ies_autoadaloc();
	sigma_dist = pest_scenario_ptr->get_pestpp_options().get_ies_autoadaloc_sigma_dist();
	use = true;
	if ((filename.size() == 0) && (!autoadaloc))
	{
		initialized = true;
		use = false;
		return use;
	}
	//use = true;

	if (filename.size() == 0)
	{
		initialized = true;
		return use;
	}
	performance_log->log_event("loading localizer matrix from file " + filename);

	org_mat.from_file(filename);
	
	performance_log->log_event("processing localizer matrix");
	_localizer_map = process_mat(performance_log,org_mat,forgive_missing);
	if ((filename.size() > 0) && (pest_scenario_ptr->get_pestpp_options().get_ies_localizer_combine_common()))
	{
		CombineStats st = combine_common(_localizer_map, how, frec);
		ss.str("");
		ss << "...ies_localizer_combine_common: " << st.n_in << " local solves combined into " << st.n_out
		   << " by common nonzero pattern (largest combined set " << st.largest << ")";
		frec << ss.str() << endl;
		cout << ss.str() << endl;
		performance_log->log_event(ss.str());
		if (!pest_scenario_ptr->get_pestpp_options().get_ies_use_approx())
		{
			//with the full solution the prior term is factored over the parameters in each
			//local solve, so a combined solve is the group-column answer, not the per-column one
			ss.str("");
			ss << "WARNING: ies_localizer_combine_common with ies_use_approx = false: the combined local solves give the "
			   << "result the same columns would give as one parameter group, which differs from solving the columns one "
			   << "at a time because the prior term is factored over the parameters in each solve";
			frec << ss.str() << endl << endl;
			cout << ss.str() << endl;
			performance_log->log_event(ss.str());
		}
	}
    vector<string> missing_from_loc;
	if ((filename.size() > 0) && (how == How::PARAMETERS))
    {
        map<string,int>::iterator end = par2col_map.end();
        for (auto& pname : pest_scenario_ptr->get_ctl_ordered_adj_par_names())
        {
            if (par2col_map.find(pname) == end)
            {
                missing_from_loc.push_back(pname);
            }
        }
        if (missing_from_loc.size() > 0)
        {
            int i = 0;
            ss.str("");
            ss << "Localizer warning: the following adjustable parameters were not listed in localizing " << endl;
            ss << "                   matrix, which implies they are 'fixed' and will not be adjusted:" << endl;
            for (auto& m : missing_from_loc)
            {
                ss << " " << m;
                i++;
                if (i > 5)
                {
                    ss << endl;
                    i = 0;
                }
            }
            performance_log->log_event(ss.str());
            cout << ss.str() << endl;
            frec << ss.str() << endl;

        }
    }
	if (autoadaloc)
	{
		//string how = pest_scenario_ptr->get_pestpp_options().get_ies_localize_how();
		if (how != How::PARAMETERS) {
            performance_log->log_event(
                    "error: using a localizer matrix and autoadaloc requires ies_ or da_ localize_how == 'PARAMETERS'");
            cout << "error: using a localizer matrix and autoadaloc requires ies_ or da_ localize_how == 'PARAMETERS'"
                 << endl;
            throw runtime_error(
                    "using a localizer matrix and autoadaloc requires ies_ or da_ localize_how == 'PARAMETERS'");
        }
	}
	else
		cur_mat = org_mat;
	initialized = true;
	if (pest_scenario_ptr->get_pestpp_options().get_ies_verbose_level() > 1)
    {
	    if (pest_scenario_ptr->get_pestpp_options().get_save_binary())
        {
	        org_mat.to_binary_new("initialized_localizer.jcb");
	        performance_log->log_event("saved 'initialized_localizer.jcb'");
        }
	    else
        {
	        org_mat.to_ascii("initialized_localizer.mat");
            performance_log->log_event("saved 'initialized_localizer.mat'");
        }
    }
	return use;
}

void Localizer::update_obs_info_from_mat(Mat& mat, vector<vector<string>>& obs_map, vector<string>& missing, vector<string>& dups, set<string>& obs_names, 
	map<string, vector<string>>& obgnme_map, vector<string>& not_allowed, bool forgive_missing)
{
	vector<string> row_names = mat.get_row_names();
	set<string> dup_check;
	string o;
	
	rowname2row_map.clear();
	obs2row_map.clear();
	missing.clear();
	dups.clear();
	not_allowed.clear();
	obs_map.clear();

	for (int i = 0; i < mat.nrow(); i++)
	{
		o = row_names[i];
		rowname2row_map[o] = i;
		if (obs_names.find(o) != obs_names.end())
		{
			obs2row_map[o] = i;
			obs_map.push_back(vector<string>{o});
			if (dup_check.find(o) != dup_check.end())
				dups.push_back(o);
			dup_check.emplace(o);
		}
		else if (auto og_it = obgnme_map.find(o); og_it != obgnme_map.end())
		{

			if (og_it->second.size() == 0) {
                if (!forgive_missing) {
                    cout << "Localizer::process_mat() error: listed observation group '" << o <<
                         "' has no non-zero weight observations" << endl;
                    throw runtime_error("Localizer::process_mat() error: listed observation group '" + o +
                                        "' has no non-zero weight observations");
                }
                else
                {
                    missing.push_back(o);
                }
            }
            else
            {
                    obs_map.push_back(og_it->second);

                    for (auto &oo : og_it->second) {
                        obs2row_map[oo] = i;
                        if (dup_check.find(oo) != dup_check.end())
                            dups.push_back(oo);
                        dup_check.emplace(oo);
                        if (obs_names.find(oo) == obs_names.end())
                            not_allowed.push_back(oo);

                    }
            }
		}
		else
			missing.push_back(o);
	}

}

void Localizer::update_par_info_from_mat(Mat& mat, vector<vector<string>>& par_map, vector<string>& missing, vector<string>& dups, set<string>& par_names,
	map<string, vector<string>>& pargp_map, vector<string>& not_allowed)
{
	vector<string> row_names = mat.get_row_names();
	set<string> dup_check;
	string o;

	colname2col_map.clear();
	par2col_map.clear();
	missing.clear();
	dups.clear();
	not_allowed.clear();
	par_map.clear();

	vector<string> col_names = mat.get_col_names();
	string p;
	for (int i = 0; i < mat.ncol(); ++i)
	{
		p = col_names[i];
		colname2col_map[p] = i;
		if (par_names.find(p) != par_names.end())
		{
			par2col_map[p] = i;
			par_map.push_back(vector<string>{p});
			if (dup_check.find(p) != dup_check.end())
				dups.push_back(p);
			dup_check.emplace(p);
		}
		else if (auto pg_it = pargp_map.find(p); pg_it != pargp_map.end())
		{
			par_map.push_back(pg_it->second);
			if (pg_it->second.size() == 0) {
			    cout << "Localizer::process_mat() error:  listed parameter group '" << p <<
                        "' has no adjustable parameters" << endl;
                throw runtime_error("Localizer::process_mat() error:  listed parameter group '" + p +
                                    "' has no adjustable parameters");
            }

			for (auto& pp : pg_it->second)
			{
				par2col_map[pp] = i;
				if (dup_check.find(pp) != dup_check.end())
					dups.push_back(pp);
				dup_check.emplace(pp);
				if (par_names.find(pp) == par_names.end())
					not_allowed.push_back(pp);

			}
		}
		else
			missing.push_back(p);
	}
}

/**
 * @brief Process mat.
 *
 * @param performance_log Description.
 * @param mat Description.
 * @param forgive_missing Description.
 *
 * @return Description.
 */
unordered_map<string, pair<vector<string>, vector<string>>> Localizer::process_mat(PerformanceLog* performance_log, Mat& mat,  bool forgive_missing)
{
	stringstream ss;

	//error checking and building up container of names
	vector<string> names = pest_scenario_ptr->get_ctl_ordered_adj_par_names();
	set<string> par_names(names.begin(), names.end());
	names = pest_scenario_ptr->get_ctl_ordered_nz_obs_names();
	set<string> obs_names(names.begin(), names.end());

	par2col_map.clear();
	obs2row_map.clear();
	colname2col_map.clear();
	rowname2row_map.clear();
	
	map<string, vector<string>> pargp_map;
	ParameterGroupInfo *pi = pest_scenario_ptr->get_base_group_info_ptr();
	string gname;
	for (auto& p : par_names)
	{
		gname = pi->get_group_name(p);
		pargp_map[gname].push_back(p);
	}
	
	map<string, vector<string>> obgnme_map;
	for (auto &og : pest_scenario_ptr->get_ctl_ordered_obs_group_names())
	{
		ObservationInfo *oi = pest_scenario_ptr->get_observation_info_ptr();
		names.clear();
		for (auto &o : obs_names)
			if (oi->get_group(o) == og)
				names.push_back(o);
		obgnme_map[og] = names;
	}

	vector<string> missing, dups, not_allowed;
	vector<vector<string>> obs_map;
	set<string> dup_check;


	update_obs_info_from_mat(mat, obs_map, missing, dups, obs_names, obgnme_map, not_allowed, forgive_missing);
	
	if (not_allowed.size() > 0)
	{
		ss.str("");
		ss << "Localizer::process_mat() error: the following obs names were identified through obs groups but are not in the non-zero weight obs names: ";
		for (auto &oo : not_allowed)
			ss << oo << ",";
		cout << ss.str() << endl;
        performance_log->log_event("error:" + ss.str());
		throw runtime_error(ss.str());
	}
		
	if (missing.size() > 0)
	{
		if (forgive_missing)
		{
			mat.drop_rows(missing);
			ss.str("");
			ss << "dropped " << missing.size() << " from localizer rows because forgive_missing is true";
			cout << ss.str() << endl;
			performance_log->log_event(ss.str());
			update_obs_info_from_mat(mat, obs_map, missing, dups, obs_names, obgnme_map, not_allowed);
		}
		else
		{
			ss.str("");
			ss << "Localizer::process_mat() error:  the following rows in " << filename << " were not found in the non-zero-weight observation names or observation group names: ";
			for (auto& m : missing)
				ss << m << ',';
			performance_log->log_event("error:" + ss.str());
            cout << ss.str() << endl;
			throw runtime_error(ss.str());
		}
	}
	if (dups.size() > 0)
	{
		ss.str("");
		ss << "Localizer::process_mat() error:  the following observations were listed more than once (possibly through an obs group): ";
		for (auto & d : dups)
			ss << d << ',';
		performance_log->log_event("error:" + ss.str());
        cout << ss.str() << endl;
		throw runtime_error(ss.str());
	}

	vector<vector<string>> par_map;
	update_par_info_from_mat(mat, par_map, missing, dups, par_names, pargp_map, not_allowed);
	if (not_allowed.size() > 0)
	{
		ss.str("");
		ss << "Localizer::process_mat() error: the following par names were identified through par groups but are not in the adj par names: ";
		for (auto &pp : not_allowed)
			ss << pp << ",";
        cout << ss.str() << endl;
        performance_log->log_event("error:" + ss.str());
		throw runtime_error(ss.str());

	}
	if (missing.size() > 0)
	{
		if (forgive_missing)
		{

			mat.drop_cols(missing);
			ss.str("");
			ss << "dropped " << missing.size() << " from localizer columns because forgive_missing is true";
			performance_log->log_event(ss.str());
			update_par_info_from_mat(mat, par_map, missing, dups, par_names, pargp_map, not_allowed);
		}
		else
		{
			ss.str("");
			ss << "Localizer::process_mat() error: the following cols in " << filename << " were not found in the active parameter names or parameter group names: ";
			for (auto& m : missing)
				ss << m << ',';
			performance_log->log_event("error:" + ss.str());
			cout << ss.str() << endl;
			throw runtime_error(ss.str());
		}
	
	}
	if (dups.size() > 0)
	{
		ss << "Localizer::process_mat() error: the following parameters were listed more than once (possibly through a par group): ";
		for (auto & d : dups)
			ss << d << ',';
		performance_log->log_event("error:" + ss.str());
		cout << ss.str() << endl;
		throw runtime_error(ss.str());
	}


	//map all the nz locations in the matrix
	map<int, vector<int>> idx_map;
	vector<string> vobs, vpar;

	//int i, j;
	unordered_map<string, pair<vector<string>, vector<string>>> localizer_map;

	if (how == How::PARAMETERS)
	{
		vector<string> col_names = mat.get_col_names();
		for (int k = 0; k < mat.e_ptr()->outerSize(); ++k)
		{
			for (Eigen::SparseMatrix<double>::InnerIterator it(*mat.e_ptr(), k); it; ++it)
			{
				// [] starts a new column with an empty vector, so both branches are the
				// same push_back - one lookup instead of two
				idx_map[it.col()].push_back(it.row());
			}
		}
		//populate the localizer map
		for (auto &idx : idx_map)
		{
			vpar = par_map[idx.first];
			vobs.clear();
			for (auto &i : idx.second)
			{
				vobs.insert(vobs.end(), obs_map[i].begin(), obs_map[i].end());
			}
			pair<vector<string>, vector<string>> p(vobs, vpar);
			//localizer_map.push_back(p);
			localizer_map[col_names[idx.first]] = p;
		}

	}
	else
	{
		vector<string> row_names = mat.get_row_names();
		for (int k = 0; k < mat.e_ptr()->outerSize(); ++k)
		{
			for (Eigen::SparseMatrix<double>::InnerIterator it(*mat.e_ptr(), k); it; ++it)
			{
				// same as above - [] seeds the empty vector for us
				idx_map[it.row()].push_back(it.col());
			}
		}
		//populate the localizer map
		for (auto &idx : idx_map)
		{
			vobs = obs_map[idx.first];
			vpar.clear();
			for (auto &i : idx.second)
			{
				vpar.insert(vpar.end(), par_map[i].begin(), par_map[i].end());
			}
			pair<vector<string>, vector<string>> p(vobs, vpar);
			//localizer_map.push_back(p);
			localizer_map[row_names[idx.first]] = p;
		}
	}
	return localizer_map;
}


/**
 * @brief Report.
 *
 * @param f_rec Description.
 */
Localizer::CombineStats Localizer::combine_common(unordered_map<string, pair<vector<string>, vector<string>>>& lmap, How how,
	ostream& frec, const string& when, int max_sets)
{
	CombineStats st;
	st.n_in = (int)lmap.size();
	//the side that defines the solve, sorted, is the key; the members of each key are sorted
	//too so the merged entry and its parameter order do not depend on hash order
	map<string, vector<string>> members;
	for (auto& kv : lmap)
	{
		vector<string> side = (how == How::PARAMETERS) ? kv.second.first : kv.second.second;
		sort(side.begin(), side.end());
		string key;
		for (auto& n : side)
		{
			key += n;
			key += '\n';
		}
		members[key].push_back(kv.first);
	}
	unordered_map<string, pair<vector<string>, vector<string>>> merged;
	map<string, vector<string>> merged_members;
	map<int, int> size_counts;
	for (auto& m : members)
	{
		vector<string>& names = m.second;
		sort(names.begin(), names.end());
		if (names.size() == 1)
		{
			merged[names[0]] = lmap[names[0]];
			continue;
		}
		pair<vector<string>, vector<string>> p = lmap[names[0]];
		for (size_t i = 1; i < names.size(); i++)
		{
			pair<vector<string>, vector<string>>& other = lmap[names[i]];
			if (how == How::PARAMETERS)
				p.second.insert(p.second.end(), other.second.begin(), other.second.end());
			else
				p.first.insert(p.first.end(), other.first.begin(), other.first.end());
		}
		string mname = names[0] + "+" + to_string(names.size() - 1);
		merged[mname] = p;
		merged_members[mname] = names;
		size_counts[(int)names.size()] += 1;
		st.largest = max(st.largest, (int)names.size());
	}
	lmap = merged;
	st.n_out = (int)lmap.size();

	//the rec block
	frec << endl << "  ---  ies_localizer_combine_common summary" << (when.size() ? " (" + when + ")" : "") << "  ---  " << endl;
	frec << "    local solves before combining: " << st.n_in << endl;
	frec << "    local solves after combining:  " << st.n_out << endl;
	if (merged_members.empty())
	{
		frec << "    no two localizer columns share a nonzero pattern, nothing was combined" << endl << endl;
		return st;
	}
	frec << "    columns left on their own:     " << (st.n_out - (int)merged_members.size()) << endl;
	frec << "    combined sets by size (columns per solve: number of solves):";
	for (auto& sc : size_counts)
		frec << " " << sc.first << ":" << sc.second;
	frec << endl;
	frec << "    largest combined set:          " << st.largest << " columns" << endl;
	int listed = 0;
	for (auto& m : merged_members)
	{
		if (listed >= max_sets)
		{
			frec << "    ... " << ((int)merged_members.size() - listed) << " more combined sets not listed" << endl;
			break;
		}
		frec << "    " << m.first << " (" << m.second.size() << " columns):";
		int shown = 0;
		for (auto& c : m.second)
		{
			if (shown >= 20)
			{
				frec << " ... +" << ((int)m.second.size() - shown);
				break;
			}
			frec << " " << c;
			shown++;
		}
		frec << endl;
		listed++;
	}
	frec << endl;
	return st;
}


void Localizer::report(ofstream &f_rec)
{
	vector<string> zeros;
	vector<string> col_names = cur_mat.get_col_names();

	double sum;
	for (int i = 0; i < cur_mat.e_ptr()->cols(); i++)
	{
		sum = cur_mat.e_ptr()->col(i).sum();
		if (sum == 0.0)
			zeros.push_back(col_names[i]);
	}
	if (zeros.size() > 0)
	{
		cout << "Note: " << zeros.size() << " parameters/parameter groups in the localizer have no non-zero entries";
		if (pest_scenario_ptr->get_pestpp_options().get_ies_verbose_level() > 1)
		{
			cout << ", see.rec file for listing" << endl;
			f_rec << "Note: the following parameters/parameter groups have no non-zero entries in the localizer meaning they will not be adjusted:" << endl;
			int i = 0;
			for (auto z : zeros)
			{
				f_rec << z << " ";
				i++;
				if (i > 10)
				{
					f_rec << endl;
					i = 0;
				}
			}
			f_rec << endl;
		}
		else
		{
			cout << endl;
		}
	}
	zeros.clear();
	vector<string> row_names = cur_mat.get_row_names();
	for (int i = 0; i < cur_mat.e_ptr()->rows(); i++)
	{
		sum = cur_mat.e_ptr()->row(i).sum();
		if (sum == 0.0)
			zeros.push_back(row_names[i]);
	}
	if (zeros.size() > 0)
	{
		cout << "Note: " << zeros.size() << " observations/observation groups in the localizer have no non-zero entries, see .rec file for listing" << endl;

		f_rec << "WARNING: the following observations/observation groups have no non-zero entries in the localizer meaning their residuals cannot be reduced:" << endl;
		int i = 0;
		for (auto z : zeros)
		{
			f_rec << z << " ";
			i++;
			if (i > 10)
			{
				f_rec << endl;
				i = 0;
			}
		}
		f_rec << endl;

	}

}

unordered_map<string, pair<vector<string>, vector<string>>> Localizer::get_localanalysis_case_map(int iter, vector<string>& act_obs_names, vector<string>& act_par_names, 
	ObservationEnsemble &oe, ParameterEnsemble &pe, PerformanceLog *performance_log, ofstream& frec)
{

	set<string> sact_par_names(act_par_names.begin(), act_par_names.end());
	set<string> sact_obs_names(act_obs_names.begin(), act_obs_names.end());
	set<string>::iterator pend = sact_par_names.end();
	set<string>::iterator oend = sact_obs_names.end();
	vector<string> ptemp, otemp;
	unordered_map<string, pair<vector<string>, vector<string>>> lmap;
	for (auto& i : _localizer_map)
	{
		ptemp.clear();
		otemp.clear();
		for (auto& o : i.second.first)
			if (sact_obs_names.find(o) != oend)
				otemp.push_back(o);
		for (auto& p : i.second.second)
			if (sact_par_names.find(p) != pend)
				ptemp.push_back(p);
		if ((otemp.size() > 0) && (ptemp.size() > 0))
			lmap[i.first] = pair<vector<string>, vector<string>>(otemp, ptemp);

	}
	if (!autoadaloc)
	{
		return lmap;
	}




	//which obs each par can be paired with: one 0/1 mask over act_obs_names per localizer
	//entry, and for each par in act_par_names the index of its mask (-1 = no obs at all).
	//pars in the same localizer entry share a mask, so this stays small no matter how many
	//pars and obs the localizer covers.  both are empty with no localizer: every pair is tested
	vector<vector<char>> obs_masks;
	vector<int> par_mask_idx;
	if (lmap.size() > 0)
	{
		unordered_map<string, int> act_obs_idx, act_par_idx;
		for (int i = 0; i < act_obs_names.size(); i++)
			act_obs_idx[act_obs_names[i]] = i;
		for (int i = 0; i < act_par_names.size(); i++)
			act_par_idx[act_par_names[i]] = i;
		par_mask_idx.assign(act_par_names.size(), -1);
		obs_masks.reserve(lmap.size());
		for (const auto& i : lmap)
		{
			obs_masks.emplace_back(act_obs_names.size(), 0);
			vector<char>& mask = obs_masks.back();
			for (const auto& oname : i.second.first)
				mask[act_obs_idx.at(oname)] = 1;
			for (const auto& pname : i.second.second)
				par_mask_idx[act_par_idx.at(pname)] = obs_masks.size() - 1;
		}
	}



	cout << "...starting automatic adaptive localization calculations" << endl;
	stringstream ss;
	performance_log->log_event("autoadaloc: checking for compat with par and obs ensembles");
	if (pe.shape().first != oe.shape().first)
	{
		ss.str("");
		ss << "Localizer::get_localizer_map() Error: for autoadaloc, pe must have same number of reals (" << pe.shape().first << ") as oe (" << oe.shape().first << ")";
		performance_log->log_event(ss.str());
		cout << ss.str() << endl;
        frec << ss.str() << endl;
		throw runtime_error(ss.str());
	}

    vector<string> indicator_pars = pest_scenario_ptr->get_pestpp_options().get_ies_aal_indicator_pars();
    vector<string> found_indicator_pars;
    map<string,int> pmap = pe.get_var_map();
    for (auto& pname : indicator_pars)
    {
        if (pmap.find(pname) != pmap.end())
        {
            found_indicator_pars.push_back(pname);
        }
    }

    double sigma_dist_use = sigma_dist;
    if (found_indicator_pars.size() > 0)
    {
        frec << "...found " << found_indicator_pars.size() << " spurious correlation indicator pars:" << endl;
        for (auto& pname : found_indicator_pars)
        {
            frec << "...    " << pname << endl;
        }
        frec << endl;
        sigma_dist_use = 0.0;
    }

	//vector<string> par_names = pe.get_pest_scenario_ptr()->get_ctl_ordered_adj_par_names(), obs_names = pe.get_pest_scenario_ptr()->get_ctl_ordered_nz_obs_names();

	performance_log->log_event("autoadaloc: calculating correlation coefficients");
	Eigen::MatrixXd pe_diff = pe.get_eigen_anomalies(vector<string>(), act_par_names), oe_diff = oe.get_eigen_anomalies(vector<string>(), act_obs_names);
	double scale = 1.0 / double(pe.shape().first - 1);
	Eigen::ArrayXd par_std = ((pe_diff.array().square().colwise().sum()) * scale).cwiseSqrt();
	Eigen::ArrayXd obs_std = ((oe_diff.array().square().colwise().sum()) * scale).cwiseSqrt();

	int npar = act_par_names.size(), nobs = act_obs_names.size(), nreals = pe.shape().first;

	int ies_verbose = pe.get_pest_scenario_ptr()->get_pestpp_options().get_ies_verbose_level();

	string pst_filename = pe.get_pest_scenario_ptr()->get_pst_filename();
	ofstream f_out;
	if (ies_verbose > 1)
	{
		ss.str("");
		ss << pst_filename.substr(0, pst_filename.size() - 4) << "." << iter << ".autoadaloc.csv";
		string filename = ss.str();
		f_out.open(filename);
		if (!f_out.good())
        {
		    cout << "autoadaloc error opening filename " << filename << " for verbose output" << endl;
            throw runtime_error("autoadaloc error opening filename " + filename + " for verbose output");
        }

		f_out << "obsnme,parnme,correlation_coeff,background_mean,background_stdev,threshold,kept";
		for (int i = 0; i < nreals - 1; i++)
			f_out << "," << i;
		f_out << endl;
	}

	//here we go...
	vector<int> par_indices;
	for (int jpar = 0; jpar < npar; jpar++)
		par_indices.push_back(jpar);
	vector<Eigen::Triplet<double>> triplets;
	AutoAdaLocThread worker(performance_log, &f_out, iter, ies_verbose, npar, nobs, par_indices, pe_diff, oe_diff, par_std, obs_std, act_par_names, act_obs_names, triplets,sigma_dist_use,obs_masks,par_mask_idx);

	int num_threads = pe.get_pest_scenario_ptr()->get_pestpp_options().get_ies_num_threads();

	if (num_threads < 1)
		worker.work(0);
	else
	{
		Eigen::setNbThreads(1);
		vector<thread> threads;
		vector<exception_ptr> exception_ptrs;
		performance_log->log_event("launching autoadaloc threads");

		for (int i = 0; i < num_threads; i++)
		{
			exception_ptrs.push_back(exception_ptr());
		}

		for (int i = 0; i < num_threads; i++)
		{
			//threads.push_back(thread(&LocalUpgradeThread::work, &worker, i, iter, cur_lam));

			threads.push_back(thread(aal_upgrade_thread_function, i, std::ref(worker), std::ref(exception_ptrs[i])));

		}
		performance_log->log_event("waiting to join threads");
		//for (auto &t : threads)
		//	t.join();
		for (int i = 0; i < num_threads; ++i)
		{
			if (exception_ptrs[i])
			{
				try
				{
					rethrow_exception(exception_ptrs[i]);
				}
				catch (const std::exception& e)
				{
					ss.str("");
					ss << "thread " << i << "raised an exception: " << e.what();

					throw runtime_error(ss.str());
				}
			}
			threads[i].join();
		}
		performance_log->log_event("threaded localized upgrade calculation done");

	}

	if (triplets.size() == 0)
	{
		ss.str("");
		ss << "autoadaloc error: no non-zero entries in localization matrix, can not continue";
		cout << ss.str() << endl;
		throw runtime_error(ss.str());
	}

    if (found_indicator_pars.size() > 0)
    {
        pmap.clear();
        for (int i=0;i<act_par_names.size();i++)
        {
            pmap[act_par_names[i]] = i;
        }
        double global_max_abs_cc = 0.0;
        for (auto& pname : found_indicator_pars)
        {
            int idx = pmap[pname];
            double max_abs_cc = 0;
            for (auto& t : triplets)
            {
                if (t.col() == idx)
                {
                   max_abs_cc = max(max_abs_cc,abs(t.value()));
                }
            }
            frec << "...maximum abs CC for indicator par " << pname << ": " << max_abs_cc << endl;
            global_max_abs_cc = max(global_max_abs_cc,max_abs_cc);
        }
        frec << "...maximum abs CC across all indicator pars: " << global_max_abs_cc << endl;
        vector<Eigen::Triplet<double>> temp;
        for (auto& t : triplets)
        {
            if (abs(t.value()) > global_max_abs_cc)
            {
                temp.push_back(t);
            }
        }
        frec <<"...number of nonzero localizer entries reduced from " << triplets.size() << " to " << temp.size() << endl;
        triplets = temp;
        temp.clear();
    }

	if (ies_verbose > 1)
	{
		f_out.close();

		performance_log->log_event("instantiating (thresholded) correlation coefficient matrix from triplets");
		cur_mat.from_triplets(act_obs_names, act_par_names, triplets);
		ss.str("");
		ss << pst_filename.substr(0, pst_filename.size() - 4) << "." << iter << ".autoadaloc.tCC";
		string filename = ss.str();
		if (pe.get_pest_scenario_ptr()->get_pestpp_options().get_save_binary())
		{
			filename = filename + ".jcb";
			performance_log->log_event("saving (thresholded) CC matrix in binary format to " + filename);
			cur_mat.to_binary_new(filename);
		}
		else
		{
			filename = filename + ".mat";
			performance_log->log_event("saving (thresholded) CC matrix in ASCII format to " + filename);
			cur_mat.to_ascii(filename);
		}
	}


	
	map<int, int> par_count, obs_count;
	for (int i = 0; i < act_par_names.size(); i++)
		par_count[i] = 0;
	for (int i = 0; i < act_obs_names.size(); i++)
		obs_count[i] = 0;
	vector<Eigen::Triplet<double>> ones;
	for (auto &t : triplets)
	{
		//Im not sure using the emp CC value is the right thing to do here...
		//so just gonna use 1.0 for now...
		//ones.push_back(Eigen::Triplet<double>(t.row(), t.col(), abs(t.value())));
		ones.push_back(Eigen::Triplet<double>(t.row(), t.col(), 1.0));
		par_count[t.col()]++;
		obs_count[t.row()]++;
	}
	triplets.clear();
	vector<int> zeros;
	for (const auto& p : par_count)
		if (p.second == 0)
			zeros.push_back(p.first);
	if (zeros.size() > 0) {
        cout << "Note: " << zeros.size() << " parameters have no nonzero entries in autoadaloc localizer" << endl;
        frec << "Note: " << zeros.size() << " parameters have no nonzero entries in autoadaloc localizer" << endl;
    }


        zeros.clear();
	for (const auto& o : obs_count)
		if (o.second == 0)
			zeros.push_back(o.first);

	if (zeros.size() > 0) {
        cout << "Note: " << zeros.size() << " observations have no nonzero entries in autoadaloc localizer" << endl;
        frec << "Note: " << zeros.size() << " observations have no nonzero entries in autoadaloc localizer" << endl;
    }
	performance_log->log_event("instantiating localizer matrix from triplets");
	cur_mat.from_triplets(act_obs_names, act_par_names, ones);

	ss.str("");
	ss << "autoadaloc matrix constructed with " << cur_mat.e_ptr()->nonZeros() << " non-zero elements";
	performance_log->log_event(ss.str());
	lmap = process_mat(performance_log, cur_mat);
	if (pest_scenario_ptr->get_pestpp_options().get_ies_localizer_combine_common())
	{
		//the screen above rebuilt the map one parameter per entry, so the merge is redone here
		CombineStats st = combine_common(lmap, how, frec, "after autoadaloc, iteration " + to_string(iter));
		ss.str("");
		ss << "...ies_localizer_combine_common after autoadaloc: " << st.n_in << " local solves combined into "
		   << st.n_out << " (largest combined set " << st.largest << ")";
		frec << ss.str() << endl;
		performance_log->log_event(ss.str());
	}
	cout << "automatic adaptive localization calculations done" << endl;
	return lmap;
}


/**
 * @brief Aal upgrade thread function.
 *
 * @param id Description.
 * @param worker Description.
 * @param eptr Description.
 */
void aal_upgrade_thread_function(int id, AutoAdaLocThread &worker, exception_ptr &eptr)
{
	try
	{
		worker.work(id);
	}
	catch (...)
	{
		eptr = current_exception();
	}

	return;
}



AutoAdaLocThread::AutoAdaLocThread(PerformanceLog *_performance_log, ofstream *_f_out, int _iter, int _ies_verbose, int _npar, int _nobs, vector<int> &_par_indices,
	Eigen::MatrixXd &_pe_diff, Eigen::MatrixXd &_oe_diff, Eigen::ArrayXd &_par_std, Eigen::ArrayXd &_obs_std, vector<string> &_par_names, vector<string> &_obs_names,
	vector<Eigen::Triplet<double>> &_triplets, double _sigma_dist, const vector<vector<char>> &_obs_masks, const vector<int> &_par_mask_idx): pe_diff(_pe_diff), oe_diff(_oe_diff), par_indices(_par_indices), par_std(_par_std), obs_std(_obs_std),par_names(_par_names),
	obs_names(_obs_names),triplets(_triplets), obs_masks(_obs_masks), par_mask_idx(_par_mask_idx)
{
	iter = _iter;
	npar = _npar;
	nobs = _nobs;
	ies_verbose = _ies_verbose;
	performance_log = _performance_log;
	f_out = _f_out;
	sigma_dist = _sigma_dist;
	par_count = 0;

}

/**
 * @brief Work.
 *
 * @param thread_id Description.
 */
void AutoAdaLocThread::work(int thread_id)
{

	stringstream ss;
	int jpar, pcount = 0, nreals = pe_diff.rows();
	double cc, bg_mean = 0, bg_std, thres;
    bg_std = sqrt(1.0/((double)nreals-2));
	double sign;
	double scale = 1.0 / double(nreals - 1);
	Eigen::VectorXd par_ss, obs_ss, obs_ss_shift;

	par_ss.resize(nreals);
	obs_ss.resize(nreals);
	obs_ss_shift.resize(nreals);
	Eigen::ArrayXd bg_cc_vec(nreals - 1);
	unique_lock<mutex> par_indices_guard(par_indices_lock, defer_lock);
	unique_lock<mutex> oe_diff_gaurd(oe_diff_lock, defer_lock);
	unique_lock<mutex> f_out_guard(f_out_lock, defer_lock);
	unique_lock<mutex> triplets_guard(triplets_lock, defer_lock);
	unique_lock<mutex>pfm_guard(pfm_lock, defer_lock);
	unique_lock<mutex>par_names_guard(par_names_lock, defer_lock);
	//the obs mask for the current par (null = all obs) and whether it has no obs at all
	const vector<char>* obs_mask = nullptr;
	bool no_listed_obs = false;
	vector<Eigen::Triplet<double>> otrips;
	while (true)
	{

		while (true)
		{
			if (par_indices_guard.try_lock())
			{
				if (par_indices.size() == 0)
				{
					ss.str("");
					ss << "autoadaloc thread: " << thread_id << " processed " << pcount << " parameters ";
					if (ies_verbose > 2)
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
					par_indices_guard.unlock();
					return;
				}
				if (par_count % 1000 == 0)
				{
					ss.str("");
					ss << "autoadaloc iter " << iter << " progress: " << par_count << " of " << npar << " parameters done";
					while (true)
					{
						if (pfm_guard.try_lock())
						{
							performance_log->log_event(ss.str());
							pfm_guard.unlock();
							break;
						}
					}
					if (ies_verbose > 2)
						cout << ss.str() << endl;
				}
				
				jpar = par_indices[par_indices.size() - 1];
				par_indices.pop_back();
				if (par_std[jpar] == 0.0)
				{
					par_indices_guard.unlock();
					continue;
				}

				pcount++;
				par_count++;
				par_indices_guard.unlock();
				break;
			}
		}

        par_ss = pe_diff.col(jpar) * (1.0 / par_std[jpar]);
        obs_mask = nullptr;
        no_listed_obs = false;
        if (par_mask_idx.size() > 0)
        {
            // a par that isnt in the localizer gets no obs
            if (par_mask_idx[jpar] < 0)
                no_listed_obs = true;
            else
                obs_mask = &obs_masks[par_mask_idx[jpar]];
        }

		bool no_obs = true;
		otrips.clear();
		for (int iobs = 0; iobs < nobs; iobs++)
		{

			if (obs_std[iobs] == 0.0)
			{
				continue;
			}

			if (no_listed_obs)
				continue;
			if ((obs_mask != nullptr) && (!(*obs_mask)[iobs]))
				continue;
			obs_ss = oe_diff.col(iobs);
			obs_ss = obs_ss * (1.0 / obs_std[iobs]);
			cc = (par_ss.transpose() * obs_ss)[0] * scale;
            (cc < 0.0) ? sign = -1. : sign = 1.;

			thres = bg_mean + (sign * sigma_dist * bg_std);
			if (ies_verbose > 1)
			{
				//the background correlations for the csv: this par with the obs shifted
				//(circularly) 1 to n-1 realizations.  they are a record only - the cutoff above
				//uses the background mean and standard deviation in theory (0 and sqrt(1/(n-2)))
				for (int k = 1; k < nreals; k++)
				{
					for (int i = 0; i < nreals; i++)
						obs_ss_shift[i] = obs_ss[(i + k) % nreals];
					bg_cc_vec[k - 1] = (par_ss.transpose() * obs_ss_shift)[0] * scale;
				}
				
				while (true)
				{
					if (f_out_guard.try_lock())
					{
						*f_out << obs_names[iobs] << "," << par_names[jpar] << "," << cc << "," << bg_mean << "," << bg_std << "," << thres << "," << (((sign * cc) - (sign * thres)) > 0.0);
						for (int i = 0; i < nreals - 1; i++)
							*f_out << "," << bg_cc_vec[i];
						*f_out << endl;
						f_out_guard.unlock();
						break;

					}
				}
				
			}
			if (((sign * cc) - (sign * thres)) > 0.0)
			{
				//cout << par_names[jpar] << " " << obs_names[iobs] << " " << cc << " " << bg_mean << " " << bg_std << " " << thres << " kept " << endl;
				otrips.push_back(Eigen::Triplet<double>(iobs, jpar, cc));
//				while (true)
//				{
//					if (triplets_guard.try_lock())
//					{
//						triplets.push_back(Eigen::Triplet<double>(iobs, jpar, cc));
//						triplets_guard.unlock();
//						break;
//					}
//				}
				no_obs = false;
				
			}
			

		}
		if (no_obs)
		{
			//string pname;
//			while (true)
//			{
//				if (par_names_guard.try_lock())
//				{
//					pname = par_names[jpar];
//					par_names_guard.unlock();
//					break;
//				}
//			}

            string pname = par_names[jpar];
			ss.str("");

			ss << "autoadaloc warning: parameter " << pname << " is completely localized -it maps to no observations";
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
		else
        {
            while (true)
            {
                if (triplets_guard.try_lock())
                {
                    for (auto& t : otrips)
                    {
                        triplets.push_back(t);
                    }
                    triplets_guard.unlock();
                    break;
                }
            }
        }
	}
}


/**
 * @brief Get obs hadamard vector.
 *
 * @param par_name Description.
 * @param obs_names Description.
 *
 * @return Description.
 */
Eigen::VectorXd Localizer::get_obs_hadamard_vector(string par_name, vector<string>& obs_names)
{
	int idx;
	if (colname2col_map.find(par_name) == colname2col_map.end())
	{
		if (par2col_map.find(par_name) == par2col_map.end())
        {
		    cout << "Localizer::get_obs_hadamard_vector(): error: par name '" << par_name << "' not found" << endl;
            throw runtime_error("Localizer::get_obs_hadamard_vector(): error: par name '" + par_name + "' not found");

        }

		idx = par2col_map[par_name];
	}
	else
	{
		idx = colname2col_map[par_name];
	}
	Eigen::VectorXd loc(obs_names.size());
	loc.setZero();
	Eigen::VectorXd col = cur_mat.e_ptr()->col(idx);
	map<string, int>::iterator end = obs2row_map.end();
	for (int i = 0; i < obs_names.size(); i++)
	{
		if (obs2row_map.find(obs_names[i]) != end)
			loc[i] = col[obs2row_map.at(obs_names[i])];
	}
	return loc;
}

/**
 * @brief Get obsdiff hadamard matrix.
 *
 * @param num_reals Description.
 * @param col_name Description.
 * @param obs_names Description.
 *
 * @return Description.
 */
Eigen::MatrixXd Localizer::get_obsdiff_hadamard_matrix(int num_reals, string col_name, vector<string> &obs_names)
{
	auto col_it = colname2col_map.find(col_name);
	if (col_it == colname2col_map.end()) {
        cout << "Localizer::get_obsdiff_hadamard_matrix error: col_name not found in localizer matrix: " << col_name << endl;
        throw runtime_error(
                "Localizer::get_obsdiff_hadamard_matrix error: col_name not found in localizer matrix: " + col_name);
    }
	int idx = col_it->second;
	Eigen::VectorXd mat_vec = cur_mat.e_ptr()->col(idx);
	Eigen::MatrixXd loc(obs_names.size(), num_reals);
	loc.setZero();
	for (int i=0;i<obs_names.size();i++)
	{
		loc.row(i).setConstant(mat_vec[obs2row_map.at(obs_names[i])]);
	}
	return loc;
}


/**
 * @brief Get pardiff hadamard matrix.
 *
 * @param num_reals Description.
 * @param row_name Description.
 * @param par_names Description.
 *
 * @return Description.
 */
Eigen::MatrixXd Localizer::get_pardiff_hadamard_matrix(int num_reals, string row_name, vector<string> &par_names)
{
	auto row_it = rowname2row_map.find(row_name);
	if (row_it == rowname2row_map.end()) {
        cout << "Localizer::get_pardiff_hadamard_matrix error: row_name not found in localizer matrix: " << row_name << endl;
        throw runtime_error(
                "Localizer::get_pardiff_hadamard_matrix error: row_name not found in localizer matrix: " + row_name);
    }
	int idx = row_it->second;
	Eigen::VectorXd mat_vec = cur_mat.e_ptr()->row(idx);
	Eigen::MatrixXd loc(par_names.size(), num_reals);
	loc.setZero();
	for (int i = 0; i<par_names.size(); i++)
	{
		loc.row(i).setConstant(mat_vec[par2col_map.at(par_names[i])]);
	}
	return loc;
}
