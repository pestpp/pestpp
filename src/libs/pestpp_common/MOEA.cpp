/**
 * @file MOEA.cpp
 * @brief Implementation of MOEA.
 */
#include <random>
#include <iomanip>
#include <iterator>
#include <map>
#include "MOEA.h"
#include "Ensemble.h"
#include "RunManagerAbstract.h"
#include "ModelRunPP.h"
#include "RestartController.h"
#include "EnsembleMethodUtils.h"
#include "constraints.h"
#include "eigen_tools.h"
#include "RedSVD-h.h"


using namespace std;

/**
 * @brief Drive one batch of model runs through the run manager's sliced interface.
 *
 * Does the same work as run_mgr_ptr->run(), but in slices, so control comes back between
 * them. That gap is the seam an API caller uses to watch run states, read timings or cancel
 * runs while the batch is in flight; driving the in-tree path through it too keeps both on
 * the same code. Run managers that cannot yield mid-batch finish it in the first slice.
 */
static void drive_run_batch(RunManagerAbstract* run_mgr_ptr, double slice_sec = 0.05)
{
	run_mgr_ptr->begin_batch();
	while (run_mgr_ptr->run_slice(slice_sec) == RunManagerAbstract::RUN_SLICE_STATUS::RUNNING)
	{
		// control is here between slices - nothing the tools need to do yet, but this is
		// where a caller-supplied progress/cancel hook would go
	}
	run_mgr_ptr->end_batch();
}


//util functions
typedef std::function<bool(std::pair<std::string, double>, std::pair<std::string, double>)> Comparator;
// Compare two (name, value) pairs by value, with a deterministic tie-break on the NAME.
//
// The name tie-break is not cosmetic, and it is needed for two separate reasons:
//
//  1. std::sort is UNSTABLE, so with a value-only comparator equal values come out in an order
//     that depends on the implementation and the optimizer.  This is the same defect already
//     fixed in SQP's FilterRec, where it ordered differently on libstdc++ vs MSVC.
//  2. This comparator is also used as the ordering for `sortedset` (std::set) below.  There, two
//     pairs with equal values compare EQUIVALENT, so the set silently DROPS one of them - a
//     member disappears from the crowding/fitness ordering depending on insertion order.
//
// Ties are the common case here, not the rare one: every boundary member gets CROWDING_EXTREME.
Comparator compFunctor = [](std::pair<std::string, double> elem1, std::pair<std::string, double> elem2)
{
	if (elem1.second != elem2.second)
		return elem1.second < elem2.second;
	return elem1.first < elem2.first;
};

typedef std::set<std::pair<std::string, double>, Comparator> sortedset;



ParetoObjectives::ParetoObjectives(Pest& _pest_scenario, FileManager& _file_manager,
	PerformanceLog* _performance_log):
	pest_scenario(_pest_scenario),file_manager(_file_manager),
	performance_log(_performance_log)

{

}

/**
 * @brief Get member struct.
 *
 * @param op Description.
 * @param dp Description.
 *
 * @return Description.
 */
map<string, map<string, double>> ParetoObjectives::get_member_struct(ObservationEnsemble& op, ParameterEnsemble& dp)
{
	map<string, map<string, double>> _member_struct;

	//map<string, map<double, string>> obj_struct;
	vector<string> real_names = op.get_real_names();
	Eigen::VectorXd obj_vals, obj_sd_vals;
	map<string, map<string, double>> temp;
	for (auto obj_name : *obs_obj_names_ptr)
	{
		obj_vals = op.get_eigen(vector<string>(), vector<string>{obj_name});

		//if this is a max obj, just flip the values here
		if (obj_dir_mult_ptr->find(obj_name) != obj_dir_mult_ptr->end())
		{
			obj_vals *= obj_dir_mult_ptr->at(obj_name);
		}
		map<double, string> obj_map;
		map<string, double> t;
		for (int i = 0; i < real_names.size(); i++)
		{
			obj_map[obj_vals[i]] = real_names[i];
			t[real_names[i]] = obj_vals[i];
		}
		//obj_struct[obj_name] = obj_map;
		temp[obj_name] = t;

	}

	//add variance info for obj values to member_struct
	if (prob_pareto) {
		map<double, string> obj_sd_map;
		map<string, double> t;
		
		for (auto obj_sd_name : *obs_obj_sd_names_ptr)
		{
			obj_sd_vals = op.get_eigen(vector<string>(), vector<string>{obj_sd_name});
					

			for (int i = 0; i < real_names.size(); i++)
			{
				//obj_sd_map[obj_sd_vals[i]] = real_names[i];
				t[real_names[i]] = obj_sd_vals[i];
			}
			temp[obj_sd_name] = t;

		}
		for (auto obj_sd_name : *pi_obj_sd_names_ptr)
		{
			obj_sd_vals = op.get_eigen(vector<string>(), vector<string>{obj_sd_name});

			for (int i = 0; i < real_names.size(); i++)
			{
				//obj_sd_map[obj_sd_vals[i]] = real_names[i];
				t[real_names[i]] = obj_sd_vals[i];
			}
			temp[obj_sd_name] = t;

		}
	}
	

	//map<string, map<string, double>> member_struct;

	for (auto real_name : real_names)
	{
		map<string, double> obj_map;
		for (auto& t : temp)
		{
			//obj_map[t.second[real_name]] = t.first;
			obj_map[t.first] = t.second[real_name];
		}

		_member_struct[real_name] = obj_map;
	}
	temp.clear();

	



	//add any prior info obj values to member_struct
	if (pi_obj_names_ptr->size() > 0)
	{
		PriorInformation* pi_ptr = pest_scenario.get_prior_info_ptr();
		
		pair<double, double> pi_res_sim;
		const ParamTransformSeq& pts = pest_scenario.get_base_par_tran_seq();
		vector<string> pnames = dp.get_var_names();
		// the member goes on top of the matching base values (numeric or ctl), then back to
		// ctl values.  going back on the ctl pars themselves takes 10^ of the other log pars
		bool is_num = dp.get_trans_status() == ParameterEnsemble::transStatus::NUM;
		Parameters base_pars = pest_scenario.get_ctl_parameters();
		if (is_num)
			pts.ctl2numeric_ip(base_pars);
		for (auto real_name : real_names)
		{
			Parameters pars = base_pars;
			pars.update_without_clear(pnames, dp.get_real_vector(real_name));
			if (is_num)
				pts.numeric2ctl_ip(pars);
			for (auto obj_name : *pi_obj_names_ptr)
			{
				pi_res_sim = pi_ptr->get_pi_rec(obj_name).calc_sim_and_resid(pars);
				//account for dir mult here
				_member_struct[real_name][obj_name] = pi_res_sim.first * obj_dir_mult_ptr->at(obj_name);
			}
		}
	}
	return _member_struct;

}

/**
 * @brief Compare two.
 *
 * @param first Description.
 * @param second Description.
 * @param envtyp Description.
 *
 * @return Description.
 */
bool ParetoObjectives::compare_two(string& first, string& second, MouEnvType envtyp)
{
	// look both up once - this is the sort comparator, so it runs n log n times a generation
	auto first_it = infeas.find(first);
	auto second_it = infeas.find(second);
    if (first_it != infeas.end())
	{	//if both are infeas, select the solution that is less infeasible
		if (second_it != infeas.end())
		{
			if (first_it->second > second_it->second)
				return false;
			else
				return true;
		}
		return false;
	}
	if (second_it != infeas.end())
		return true;
	if (envtyp == MouEnvType::NSGA)
		return compare_two_nsga(first, second);
	else if (envtyp == MouEnvType::SPEA)
		return compare_two_spea(first, second);
	else
		throw runtime_error("ParetoObjectives::compare_two(): unrecognized envtyp");
}


/**
 * @brief Compare two spea.
 *
 * @param first Description.
 * @param second Description.
 *
 * @return Description.
 */
bool ParetoObjectives::compare_two_spea(string& first, string& second)
{
	if (spea2_constrained_fitness_map.at(first) < spea2_constrained_fitness_map.at(second))
		return true;
	else
		return false;
}

/**
 * @brief Compare two nsga.
 *
 * @param first Description.
 * @param second Description.
 *
 * @return Description.
 */
bool ParetoObjectives::compare_two_nsga(string& first, string& second)
{
	if (member_front_map.at(first) < member_front_map.at(second))
		return true;
	if (member_front_map.at(first) == member_front_map.at(second))
	{
		if (crowd_map.at(first) > crowd_map.at(second))
			return true;
		else
			return false;
	}
	return false;
}

/**
 * @brief Drop duplicates.
 *
 * @param _member_struct Description.
 */
void ParetoObjectives::drop_duplicates(map<string, map<string, double>>& _member_struct)
{
	performance_log->log_event("checking for duplicate solutions");
	duplicates.clear();
	

	//performance_log->log_event("checking for duplicate solutions");
	vector<string> names;
	map<string, double> solution_p,solution_q;
	string name_p,name_q;
	for (const auto& m : _member_struct)
		names.push_back(m.first);

	for (int i=0;i<names.size();i++)
	{
		name_p = names[i];
		solution_p = _member_struct[names[i]];
		//for (auto solution_q : member_struct)
		for (int j=i+1;j<names.size();j++)
		{
			name_q = names[j];
			solution_q = _member_struct[name_q];
			//if (solution_p.first == solution_q.first)
			//	continue;
			if ((first_equals_second(solution_p, solution_q)) && (duplicates.find(name_q) == duplicates.end()))
			{
				duplicates.emplace(name_p);
			}
			
		}
	}
	if (duplicates.size() > 0)
	{
		stringstream ss;
		ss << "WARNING: " << duplicates.size() << " duplicate solutions found, dropping (see rec file for listing)";
		performance_log->log_event(ss.str());
		cout << ss.str() << endl;
		ofstream& frec = file_manager.rec_ofstream();
		frec << "WARNING: " << duplicates.size() << " duplicate solutions found:" << endl;
		int i = 0;
		for (auto d : duplicates)
		{
			frec << d << " ";
			i++;
			if (i > 5)
			{
				frec << endl;
				i = 0;
			}
		}
		frec << endl;
		for (auto d : duplicates)
			member_struct.erase(d);	
	}
}

/**
 * @brief Get mopso fitness.
 *
 * @param members Description.
 * @param op Description.
 * @param dp Description.
 *
 * @return Description.
 */
map<string, double> ParetoObjectives::get_mopso_fitness(vector<string> members, ObservationEnsemble& op, ParameterEnsemble& dp)
{
	map<string, map<string, double>> _member_struct = get_member_struct(op, dp);
	return get_mopso_fitness(members, _member_struct);
}

/**
 * @brief Get mopso fitness.
 *
 * @param members Description.
 * @param _member_struct Description.
 *
 * @return Description.
 */
map<string, double> ParetoObjectives::get_mopso_fitness(vector<string> members, map<string, map<string, double>>& _member_struct)
{
	double alpha = pest_scenario.get_pestpp_options().get_mou_pso_alpha();
	stringstream ss;
	if (alpha == 0)
	{
		if (obj_names_ptr->size() == 1)
		{
			ss.str("");
			ss << "WARNING: There is only one objective. Using constant alpha = 1.0 or specify another value.";
			performance_log->log_event(ss.str());
			alpha = 1.0;
		}
		else
		{
			double maxarchivesize = pest_scenario.get_pestpp_options().get_mou_max_archive_size();
			double pfull = static_cast<double>(members.size()) / maxarchivesize;
			double rramp = pest_scenario.get_pestpp_options().get_mou_pso_rramp();
			double rfit = pest_scenario.get_pestpp_options().get_mou_pso_rfit();

			if (abs(rramp) > 5e+02)
				throw runtime_error("PSO RRAMP is too large. Must be between -500 and 500.");
			if (abs(rramp) < 1e-10)
				throw runtime_error("PSO RRAMP is too close to zero");
			if (rfit <= 0)
				throw runtime_error("PSO RFIT must be positive");

			alpha = 1 + (exp(rramp * pfull) - 1.0) / (exp(rramp) - 1) * (rfit - 1.0);

			stringstream ss;
			ss.str("");
			ss << "Computing fitness using alpha = " << alpha;
			performance_log->log_event(ss.str());
		}
	}

	map<string, double> fitness;

	if (prob_pareto)
	{
		map<string, double> cluster_crowding = get_cluster_crowding_fitness(members);


		//normalize cd
		double mx = -1.0e+30;
		double mn = 1.0e+30;
		for (auto& cd : cluster_crowding)
		{
			if ((cd.second > mx) && (cd.second != CROWDING_EXTREME))
				mx = cd.second;
			else if (members.size() == 2)
				mx = 0.0;

			if ((cd.second < mn) && (cd.second != CROWDING_EXTREME))
				mn = cd.second;
			else if (members.size() == 2)
				mn = 0.0;
		}
		if (mx < 0.0)
		{
	        ss.str("");
	        ss << "WARNING: pso gbest solution max crowding distance == 0.0" << endl;
	        file_manager.rec_ofstream() << ss.str();
	        cout << ss.str();
	        mx = 0.0;
    	}

		for (auto& cd : cluster_crowding) {
			if (cd.second == CROWDING_EXTREME)
			{
				cd.second = 1;
			}
			else if (mx >= 0.0) {
				cd.second = pow(1 - (cd.second - mn) / (mx - mn + 1), alpha);
			}
			else {
				cd.second = pow(0.5, alpha);
			}
		}

		fitness = cluster_crowding;
	}
	else
	{
		stringstream ss;
		map<string, double> crowd_dist = get_cuboid_crowding_distance(members);
		sortedset crowd_sorted(crowd_dist.begin(), crowd_dist.end(), compFunctor);
		//normalize cd
		double mx = -1.0e+30;
		for (auto& cd : crowd_dist)
			if ((cd.second != CROWDING_EXTREME) && (cd.second > mx))
				mx = cd.second;
			else if (members.size() == 2)
				mx = cd.second;
			else if (crowd_sorted.size() == 1)
				mx = cd.second;
		if (mx < 0.0)
		{
	        ss.str("");
	        ss << "WARNING: pso gbest solution max crowding distance == 0.0" << endl;
	        file_manager.rec_ofstream() << ss.str();
	        cout << ss.str();
	        mx = 0.0;
    	}


		for (auto& cd : crowd_dist) {
			if (cd.second == CROWDING_EXTREME) {
				cd.second = 1.0;
			}
			else if (mx != 0.0) {
				cd.second = pow(cd.second / mx, alpha);
			}
			else {
				cd.second = pow(0.5, alpha);
			}
		}

		fitness = crowd_dist;

	}

	return fitness;
}

/**
 * @brief Get spea2 archive names to keep.
 *
 * @param num_members Description.
 * @param keep Description.
 * @param op Description.
 * @param dp Description.
 */
void ParetoObjectives::get_spea2_archive_names_to_keep(int num_members, vector<string>& keep, const ObservationEnsemble& op, const ParameterEnsemble& dp)
{
	//the spea2 truncation rule (zitzler et al 2001): take out the member whose nearest neighbour
	//is closest, ties broken by the second nearest and so on, one member at a time
	ParameterEnsemble temp_dp = dp;
	ObservationEnsemble temp_op = op;
	map<string, map<string, double>> ms = get_member_struct(temp_op, temp_dp);
	map<string, Eigen::VectorXd> ovals;
	for (auto& k : keep)
	{
		const map<string, double>& mm = ms.at(k);
		Eigen::VectorXd v(mm.size());
		int i = 0;
		for (auto& o : mm)
			v[i++] = o.second;
		ovals[k] = v;
	}
	//all the distances once, then one member out per pass
	int n = keep.size();
	Eigen::MatrixXd dist(n, n);
	for (int i = 0; i < n; i++)
		for (int j = 0; j < n; j++)
			dist(i, j) = (ovals[keep[i]] - ovals[keep[j]]).squaredNorm();
	vector<bool> alive(n, true);
	int n_alive = n;
	// sorted distances from member i to the other members still kept
	auto sorted_dists = [&](int i)
	{
		vector<double> d;
		for (int j = 0; j < n; j++)
			if ((j != i) && (alive[j]))
				d.push_back(dist(i, j));
		sort(d.begin(), d.end());
		return d;
	};
	while ((n_alive > num_members) && (n_alive > 1))
	{
		//the nearest neighbour distance of each member, and the smallest of those
		vector<double> nearest(n, numeric_limits<double>::max());
		double smallest = numeric_limits<double>::max();
		for (int i = 0; i < n; i++)
		{
			if (!alive[i])
				continue;
			for (int j = 0; j < n; j++)
				if ((j != i) && (alive[j]) && (dist(i, j) < nearest[i]))
					nearest[i] = dist(i, j);
			smallest = min(smallest, nearest[i]);
		}
		//the full sorted lists are only needed to split the members that tie
		int rm = -1;
		vector<double> rm_dists;
		for (int i = 0; i < n; i++)
		{
			if ((!alive[i]) || (nearest[i] != smallest))
				continue;
			vector<double> d = sorted_dists(i);
			if ((rm == -1) || (lexicographical_compare(d.begin(), d.end(), rm_dists.begin(), rm_dists.end())))
			{
				rm = i;
				rm_dists = d;
			}
		}
		alive[rm] = false;
		n_alive--;
	}
	vector<string> kept;
	for (int i = 0; i < n; i++)
		if (alive[i])
			kept.push_back(keep[i]);
	keep = kept;
}


/**
 * @brief Update.
 *
 * @param op Description.
 * @param dp Description.
 * @param constraints_ptr Description.
 */
void ParetoObjectives::update(ObservationEnsemble& op, ParameterEnsemble& dp, Constraints* constraints_ptr)
{
	stringstream ss;
	ss << "ParetoObjectives::update() for  " << op.shape().first << " population members";
	performance_log->log_event(ss.str());
	performance_log->log_event("preparing fast-lookup containers");
	ofstream& frec = file_manager.rec_ofstream();

	//update the member struct container
	member_struct = get_member_struct(op, dp);

	drop_duplicates(member_struct);

	if (member_struct.size() == 0)
		throw runtime_error("ParetoObjectives error: member_struct is empty");

	vector<string> real_names;
	for (auto& m : member_struct)
		real_names.push_back(m.first);
	infeas_ordered.clear();
	infeas.clear();
	bool all_infeas = false;
	//TODO: work out if there are actually any constraints (instead of all objectives)
	bool check_constraints = false;
	if (constraints_ptr)
	{
		
		vector<string> t = *obs_obj_names_ptr;
		set<string> obj_names(t.begin(), t.end());
		for (auto name : constraints_ptr->get_obs_constraint_names())
		{
			if (obj_names.find(name) == obj_names.end())
			{
				check_constraints = true;
				break;
			}
		}

		if (!check_constraints)
		{
			obj_names.clear();
			t = *pi_obj_names_ptr;
			obj_names.insert(t.begin(), t.end());
			for (auto name : constraints_ptr->get_pi_constraint_names())
			{
				if (obj_names.find(name) == obj_names.end())
				{
					check_constraints = true;
					break;
				}
			}

		}
		if (check_constraints) {
            performance_log->log_event("feasible sorting");
            //sort into feasible and infeasible
            map<string, double> violations;
            double vsum;
            Observations obs = pest_scenario.get_ctl_observations();
            // prior info equations are written in ctl values and dp is often held in numeric
            // (log10) values here, so each member goes on top of the matching base values and
            // back to ctl values
            bool dp_is_num = dp.get_trans_status() == ParameterEnsemble::transStatus::NUM;
            const ParamTransformSeq& pts = pest_scenario.get_base_par_tran_seq();
            Parameters base_pars = pest_scenario.get_ctl_parameters();
            if (dp_is_num)
                pts.ctl2numeric_ip(base_pars);
            vector<string> onames = op.get_var_names(), pnames = dp.get_var_names();
            set<string> obs_obj_set(obs_obj_names_ptr->begin(), obs_obj_names_ptr->end());
			set<string> obs_obj_sd_set(obs_obj_sd_names_ptr->begin(), obs_obj_sd_names_ptr->end());
            set<string> pi_obj_set(pi_obj_names_ptr->begin(), pi_obj_names_ptr->end());
            set<string>::iterator end;
            ObservationInfo *oi = pest_scenario.get_observation_info_ptr();
            PriorInformation *pi = pest_scenario.get_prior_info_ptr();
            feas_member_struct.clear();

            for (auto real_name : real_names) {
                vsum = 0.0;
                obs.update_without_clear(onames, op.get_real_vector(real_name));
                //TODO: add a constraint tol ++ arg and use it here
                // the 'false' arg is to not apply risk shifting to the satisfaction calcs since
                // 'op' has already been shifted
                violations = constraints_ptr->get_unsatified_obs_constraints(obs, 0.0, false);
                end = obs_obj_set.end();
                for (const auto& v : violations) {
                    if (obs_obj_set.find(v.first) == end)
                        vsum += pow(v.second * oi->get_weight(v.first), 2);
                }
                Parameters pars = base_pars;
                pars.update_without_clear(pnames, dp.get_real_vector(real_name));
                if (dp_is_num)
                    pts.numeric2ctl_ip(pars);
                violations = constraints_ptr->get_unsatified_pi_constraints(pars, 0.0);
                end = pi_obj_set.end();
                for (const auto& v : violations) {
                    if (pi_obj_set.find(v.first) == end)
                        vsum += pow(v.second * pi->get_pi_rec(v.first).get_weight(), 2);
                }
                if (vsum > 0.0) {
                    infeas[real_name] = vsum;
                } else
                    feas_member_struct[real_name] = member_struct[real_name];
            }
            /*if (feas_member_struct.size() == 0)
            {
                ss.str("");
                ss << "WARNING: all members are infeasible" << endl;
                frec << ss.str();
                cout << ss.str();
                all_infeas = true;
            }
            else
            {
                ss.str("");
                ss << feas_member_struct.size() << " feasible solutions" << endl;
                frec << ss.str();
                cout << ss.str();
                member_struct = feas_member_struct;
            }*/

            //sort the infeasible members by violation
            vector<pair<string, double>> infeas_vec;
            for (auto inf : infeas)
                infeas_vec.push_back(inf);

            std::sort(infeas_vec.begin(), infeas_vec.end(),
                      compFunctor);

            for (const auto& inf : infeas_vec)
                infeas_ordered.push_back(inf.first);
        }
		else
        {
            feas_member_struct = member_struct;
        }
	}


	performance_log->log_event("calculating fitness");
	pair<map<string, double>, map<string, double>> fitness_maps = get_spea2_fitness(member_struct);
	spea2_constrained_fitness_map = fitness_maps.first;
	spea2_unconstrained_fitness_map = fitness_maps.second;

	//a fitness below 1.0 reads as nondominated.  the duplicates that were dropped have no
	//entry, which reads as 0.0, the best there is, so they are put behind everything
	double worst_fitness = 0.0;
	for (auto& f : spea2_constrained_fitness_map)
		worst_fitness = max(worst_fitness, f.second);
	double behind = floor(worst_fitness) + 1.0;
	for (auto& d : duplicates)
	{
		spea2_constrained_fitness_map[d] = 2.0 * behind + 1.0;
		spea2_unconstrained_fitness_map[d] = 2.0 * behind + 1.0;
	}

	//remove infeasible solutions - after spea fitness calcs
	if (check_constraints)
	{
		if (infeas.size() == member_struct.size())
		{
			ss.str("");
			ss << "WARNING: all members are infeasible" << endl;
			frec << ss.str();
			cout << ss.str();
			all_infeas = true;
		}
		else
		{
			ss.str("");
			ss << feas_member_struct.size() << " feasible solutions" << endl;
			frec << ss.str();
			cout << ss.str();
			member_struct = feas_member_struct;
		}
	}
	performance_log->log_event("pareto front sorting");
	
	if (all_infeas)
	{
		//one front per member, least infeasible first. fronts are numbered from 1, the same as
		//sort_members_by_dominance_into_fronts(), because get_nsga2_pareto_dominance() takes
		//front 1 as the nondominated set - starting at 0 handed the archive and pso the second
		//least infeasible member instead of the least
		front_map.clear();
		for (int i = 0; i < infeas_ordered.size(); i++)
			front_map[i + 1].push_back(infeas_ordered[i]);
	}
		
	else
		front_map = sort_members_by_dominance_into_fronts(member_struct);

	return;
}



/**
 * @brief Get spea2 fitness.
 *
 * @param generation Description.
 * @param op Description.
 * @param dp Description.
 * @param constraints_ptr Description.
 * @param report Description.
 * @param sum_tag Description.
 *
 * @return Description.
 */
map<string, double> ParetoObjectives::get_spea2_fitness(int generation, ObservationEnsemble& op, ParameterEnsemble& dp, Constraints* constraints_ptr, bool report, string sum_tag)
{
	stringstream ss;
	ofstream& frec = file_manager.rec_ofstream();
	ss << "ParetoObjectives::get_spea2_fitness() for " << op.shape().first << " population members";
	performance_log->log_event(ss.str());
	// spea does not use probabilistic dominance. this has to be set before update() sorts, the
	// same as get_nsga2_pareto_dominance() does - it was left unset, and whatever was in memory
	// could send the sort down the ppd path and die looking for _sd entries that are not there
	ppd_sort = false;
	update(op, dp, constraints_ptr);

	if (member_struct.size() == 0)
		throw runtime_error("ParetoObjectives error: member_struct is empty");

	if (sum_tag.size() > 0)
	{
		vector<string> real_names = op.get_real_names();
		write_pareto_summary(sum_tag, generation, op, dp,constraints_ptr);
	}
	return spea2_constrained_fitness_map;
}

pair<vector<string>, vector<string>> ParetoObjectives::get_nsga2_pareto_dominance(int generation, ObservationEnsemble& op,
	ParameterEnsemble& dp, Constraints* constraints_ptr, bool sort_ppd, bool report, string sum_tag)
{
	ppd_sort = sort_ppd;
	iter = generation;
	//prob_pareto = sort_ppd;
	stringstream ss;
	ofstream& frec = file_manager.rec_ofstream();
	ss << "ParetoObjectives::get_nsga2_pareto_dominance() for " << op.shape().first << " population members";
	performance_log->log_event(ss.str());
	update(op, dp, constraints_ptr);

	if (member_struct.size() == 0)
		throw runtime_error("ParetoObjectives::get_nsga2_pareto_dominance() error: member_struct is empty");
	

	if (obs_obj_names_ptr->size() + pi_obj_names_ptr->size() > 1)
	{
		frec << "...pareto dominance sort yielded " << front_map.size() << " domination fronts" << endl;

		for (const auto& front : front_map)
		{
			if (front.second.size() == 0)
			{
				ss.str("");
				ss << "ParetoObjectives::get_nsga2_pareto_dominance() error: front " << front.first << " has no members";
				performance_log->log_event(ss.str());
				throw runtime_error(ss.str());
			}
			if (front.first < 10)
			    frec << front.second.size() << " in the front " << front.first << endl;
			else if (front.first == 10)
			    frec << "(not reporting remaining front membership)" << endl;
		}
	}

	vector<string> nondom_crowd_ordered,dom_crowd_ordered;
	vector<string> crowd_ordered_front;
	crowd_map.clear();
	member_front_map.clear();
	for (auto& front : front_map)
	{	
		for (auto m : front.second)
			member_front_map[m] = front.first;
		//TODO: Deb says we only need to worry about crowding sort if not all
		//members of the front are going to be retained.  For now, just sorting all fronts...
		
		if (front.second.size() == 1)
		{
			crowd_ordered_front = front.second;
			crowd_map[front.second[0]] = -999.0;
			fitness_map[front.second[0]] = -999;
			
			if (prob_pareto)
			{
				for (auto& obj_name : *obs_obj_names_ptr)
				{
					const string& sd_name = ppd_obj_to_sd_ptr->at(obj_name);
					double sd = member_struct[front.second[0]].at(sd_name);
					//min_sd is only set once a multi-member front has been through
					//get_cluster_crowding_fitness() - keep the member's own sd until then
					if (auto min_it = min_sd.find(obj_name); (min_it != min_sd.end()) && (sd < min_it->second - FLOAT_EPSILON))
						sd = min_it->second;
					member_struct[front.second[0]][sd_name + "_SYN"] = sd;
				}
			}
		}

		else
		{
			crowd_ordered_front = sort_members_by_crowding_distance(front.first, front.second, crowd_map, member_struct);
		}

		if (front.first == 1)
			for (auto front_member : crowd_ordered_front)
				nondom_crowd_ordered.push_back(front_member);
		else
			for (auto front_member : crowd_ordered_front)
				dom_crowd_ordered.push_back(front_member);
	}

	//now add the infeasible members
	//if there is at least one feasible nondom solution, then add the infeasible ones to dom solutions
	bool all_infeas = true;
	if (infeas.size() < op.shape().first - duplicates.size())
	{

		if (nondom_crowd_ordered.size() > 0)
			for (auto inf : infeas_ordered)
				dom_crowd_ordered.push_back(inf);
		else
			for (auto inf : infeas_ordered)
				nondom_crowd_ordered.push_back(inf);
		all_infeas = false;
	}

	if (all_infeas)
	{
		if (infeas.size() != nondom_crowd_ordered.size() + dom_crowd_ordered.size())
		{
			ss.str("");
			ss << "ParetoObjectives::get_nsga2_pareto_dominance() internal error: final sorted population size: " <<
				nondom_crowd_ordered.size() + dom_crowd_ordered.size() << " != member_struct size: " << member_struct.size();
			cout << ss.str();
			throw runtime_error(ss.str());
		}
	}
	
	else if (infeas.size() + member_struct.size() != nondom_crowd_ordered.size() + dom_crowd_ordered.size())
	{
		ss.str("");
		ss << "ParetoObjectives::get_nsga2_pareto_dominance() internal error: final sorted population size: " <<
			nondom_crowd_ordered.size() + dom_crowd_ordered.size() << " != member_struct size: " << member_struct.size();
		cout << ss.str();
		throw runtime_error(ss.str());
	}
	

	if (sum_tag.size() > 0)
	{
		vector<string> real_names = op.get_real_names();
		write_pareto_summary(sum_tag, generation, op, dp, constraints_ptr);
	}	
	return pair<vector<string>, vector<string>>(nondom_crowd_ordered, dom_crowd_ordered);
}

/**
 * @brief Write pareto summary.
 *
 * @param sum_tag Description.
 * @param generation Description.
 * @param op Description.
 * @param dp Description.
 * @param constr_ptr Description.
 */
void ParetoObjectives::write_pareto_summary(string& sum_tag, int generation, ObservationEnsemble& op, ParameterEnsemble& dp, Constraints* constr_ptr)
{
	//update(op, dp, constr_ptr);
	if (!file_manager.check_ofile_tag_exists(sum_tag))
		file_manager.open_ofile_ext(sum_tag);
	ofstream& sum = file_manager.get_ofstream(sum_tag);
	for (auto member : op.get_real_names())
	{
		// one lookup for the member, then reuse it - the loops below used to re-find the
		// member for every objective
		auto ms_it = member_struct.find(member);
		if (ms_it == member_struct.end())
			continue;
		sum << generation << "," << pest_utils::lower_cp(member);
		for (auto obj : *obs_obj_names_ptr)
		{
			sum << "," << obj_dir_mult_ptr->at(obj) * ms_it->second[obj];
		}
		for (auto obj : *pi_obj_names_ptr)
		{
			sum << "," << obj_dir_mult_ptr->at(obj) * ms_it->second[obj];
		}
		if (prob_pareto)
		{
			for (auto objsd : *obs_obj_sd_names_ptr)
			{
				sum << "," << ms_it->second.at(objsd);
			}
			for (auto objsd : *obs_obj_sd_names_ptr)
			{
				sum << "," << ms_it->second.at(objsd + "_SYN");
			}
		}
		sum << "," << member_front_map[member];
		sum << "," << crowd_map[member];
		if (prob_pareto)
			sum << "," << nn_map[member];
		
		//same order as the header
		sum << "," << spea2_unconstrained_fitness_map[member];
		sum << "," << spea2_constrained_fitness_map[member];
		if (auto inf_it = infeas.find(member); inf_it != infeas.end())
		{
			sum << "," << 0 << "," << inf_it->second;
		}
		else
		{
			sum << "," << 1 << "," << -999;
		}
		sum << endl;
	}
	cout << "...wrote pareto summary to " << file_manager.get_base_filename() << "." << sum_tag << endl;
	file_manager.rec_ofstream() << "...wrote pareto summary to " << file_manager.get_base_filename() << "." << sum_tag << endl;

}

/**
 * @brief Prep pareto summary file.
 *
 * @param summary_tag Description.
 */
void ParetoObjectives::prep_pareto_summary_file(string summary_tag)
{
	file_manager.open_ofile_ext(summary_tag);
	ofstream& sum = file_manager.get_ofstream(summary_tag);
	sum << "generation,member";
	for (auto obj : *obs_obj_names_ptr)
		sum << "," << pest_utils::lower_cp(obj);
	for (auto obj : *pi_obj_names_ptr)
		sum << "," << pest_utils::lower_cp(obj);
	if (prob_pareto)
	{
		for (auto objsd : *obs_obj_sd_names_ptr)
			sum << "," << pest_utils::lower_cp(objsd);
		for (auto objsd : *obs_obj_sd_names_ptr)
			sum << "," << pest_utils::lower_cp(objsd + "_SYN");
		sum << ",nsga2_front,nsga2_crowding_distance,nn_count,spea2_unconstrained_fitness,spea2_constrained_fitness,is_feasible,feasible_distance" << endl;
	}
	else
		sum << ",nsga2_front,nsga2_crowding_distance,spea2_unconstrained_fitness,spea2_constrained_fitness,is_feasible,feasible_distance" << endl;
}

/**
 * @brief Get spea2 kth nn crowding distance.
 *
 * @param op Description.
 * @param dp Description.
 *
 * @return Description.
 */
map<string, double> ParetoObjectives::get_spea2_kth_nn_crowding_distance(ObservationEnsemble& op, ParameterEnsemble& dp)
{
	//this updates the complicated map-based structure that stores the member names: obj_names:value nested pairs
	map<string, map<string, double>> _member_struct = get_member_struct(op, dp);
	//just reuse the same routine used for the pareto dominance sort...
	return get_spea2_kth_nn_crowding_distance(_member_struct);
}


/**
 * @brief Get spea2 kth nn crowding distance.
 *
 * @param _member_struct Description.
 *
 * @return Description.
 */
map<string, double> ParetoObjectives::get_spea2_kth_nn_crowding_distance(map<string, map<string, double>>& _member_struct)
{
	vector<string> members;
	for (const auto& m : _member_struct)
		members.push_back(m.first);
	return get_spea2_kth_nn_crowding_distance(members, _member_struct);
}

/**
 * @brief Get spea2 kth nn crowding distance.
 *
 * @param members Description.
 * @param _member_struct Description.
 *
 * @return Description.
 */
map<string, double> ParetoObjectives::get_spea2_kth_nn_crowding_distance(vector<string>& members, map<string, map<string, double>>& _member_struct)
{
	map<string, double> crowd_distance_map;
	if (members.size() < 2)
	{
		//throw runtime_error("ParetoObjectives::get_kth_nn_crowding_distance(): less than 2 members");
		crowd_distance_map[members[0]] = 0.0;
		return crowd_distance_map;
	}
	int k = ceil(sqrt(members.size())) - 2; //minus one for zero-based indexing and minus one since the distances will be one less than the num of members
	if (k > members.size())
		k = members.size() - 1;
	map<string, Eigen::VectorXd> obj_member_map;
	
	string m = members[0];
	vector<string> obj_names;
	for (const auto& obj_map : _member_struct[m])
	{
		obj_names.push_back(obj_map.first);
	}
	Eigen::VectorXd ovals(obj_names.size());
	for (auto member : members)
	{
		crowd_distance_map[member] = 1.0;
		for (int i = 0; i < obj_names.size(); i++)
		{
			ovals[i] = _member_struct[member][obj_names[i]];
		}
		obj_member_map[member] = ovals;
	}

	vector<double> distances;
	double distance;
	for (int i=0;i<members.size();i++)
	{
		distances.clear();
		ovals = obj_member_map[members[i]];
		for (int j = 0; j < members.size(); j++)
		{
			if (j == i)
				continue;
			distance = (ovals - obj_member_map[members[j]]).squaredNorm();
			distances.push_back(distance);
		}
		sort(distances.begin(), distances.end());
		crowd_distance_map[members[i]] = sqrt(distances[k]);	
	}
	return crowd_distance_map;
}


/**
 * @brief Get cuboid crowding distance.
 *
 * @param op Description.
 * @param dp Description.
 *
 * @return Description.
 */
map<string, double> ParetoObjectives::get_cuboid_crowding_distance(ObservationEnsemble& op, ParameterEnsemble& dp)
{
	//this updates the complicated map-based structure that stores the member names: obj_names:value nested pairs
	map<string, map<string, double>> _member_struct = get_member_struct(op, dp);
	//just reuse the same routine used for the pareto dominance sort...
	return get_cuboid_crowding_distance(_member_struct);
}

/**
 * @brief Get cuboid crowding distance.
 *
 * @param _member_struct Description.
 *
 * @return Description.
 */
map<string, double> ParetoObjectives::get_cuboid_crowding_distance(map<string, map<string, double>>& _member_struct)
{
	vector<string> members;
	for (const auto& m : _member_struct)
		members.push_back(m.first);
	return get_cuboid_crowding_distance(members, _member_struct);
}

/**
 * @brief Get cuboid crowding distance.
 *
 * @param members Description.
 *
 * @return Description.
 */
map<string, double> ParetoObjectives::get_cuboid_crowding_distance(vector<string>& members)
{
	return get_cuboid_crowding_distance(members, member_struct);
}

/**
 * @brief Get cuboid crowding distance.
 *
 * @param members Description.
 * @param _member_struct Description.
 *
 * @return Description.
 */
map<string, double> ParetoObjectives::get_cuboid_crowding_distance(vector<string>& members, map<string, map<string, double>>& _member_struct)
{

	map<string, map<string, double>> obj_member_map;
	map<string, double> crowd_distance_map;
	string m = members[0];
	vector<string> obj_names;
	//for (auto obj_map : _member_struct[m])
	//{
	//	obj_member_map[obj_map.first] = map<string, double>();
	//	obj_names.push_back(obj_map.first);
	//}



	for (auto member : members)
	{
		crowd_distance_map[member] = 0.0;
		/*for (const auto& obj_map : _member_struct[member])
			obj_member_map[obj_map.first][member] = obj_map.second;*/

		for (auto obj_map : *obs_obj_names_ptr) //need to make sure the SDs are not included
			obj_member_map[obj_map][member] = _member_struct[member][obj_map];
		//the prior info objectives count too
		for (auto obj_map : *pi_obj_names_ptr)
			obj_member_map[obj_map][member] = _member_struct[member][obj_map];
	}

	//map<double,string>::iterator start, end;
	map<string, double> omap;
	double obj_range;

	for (const auto& obj_map : obj_member_map)
	{
		omap = obj_map.second;
		//note: for members with identical distances, only the first one gets into the 
		//sorted set but this is ok since we initialized the distance map with zeros
		//for all members, so it works out...
		sortedset crowd_sorted(omap.begin(), omap.end(), compFunctor);

		sortedset::iterator start = crowd_sorted.begin(), last = prev(crowd_sorted.end(), 1);

		obj_range = last->second - start->second;
		//an objective that is the same for every member says nothing about crowding
		if (obj_range == 0.0)
			continue;

		//the obj extrema - makes sure they are retained 
		crowd_distance_map[start->first] = CROWDING_EXTREME;
		crowd_distance_map[last->first] = CROWDING_EXTREME;
		if (crowd_sorted.size() == 3)
		{
			sortedset::iterator it = next(start, 1);
			crowd_distance_map[it->first] = crowd_distance_map[it->first] + ((last->second - start->second) / obj_range);

		}
		else if (crowd_sorted.size() > 3)
		{
			//need iterators to start and stop one off from the edges
			start = next(crowd_sorted.begin(), 1);
			last = prev(crowd_sorted.end(), 1);

			sortedset::iterator it = start;

			sortedset::iterator inext, iprev;
			for (; it != last; ++it)
			{
				iprev = prev(it, 1);
				inext = next(it, 1);
				crowd_distance_map[it->first] = crowd_distance_map[it->first] + ((inext->second - iprev->second) / obj_range);
			}
		}
	}
	return crowd_distance_map;
}

/**
 * @brief Get euclidean distance.
 *
 * @param first Description.
 * @param second Description.
 *
 * @return Description.
 */
vector<double> ParetoObjectives::get_euclidean_distance(map<string, double> first, map<string, double> second)
{
	vector<double> euclidean_dist{ 0, 0 };

	for (auto& obj : *obs_obj_names_ptr)
		euclidean_dist.at(0) += pow(first.at(obj) - second.at(obj), 2);

	if (prob_pareto)
	{
		for (auto& obj : *obs_obj_names_ptr) {
            euclidean_dist.at(1) += 4 * pow(first.at(obj) - second.at(obj), 2) *
                                    (pow(first.at(ppd_obj_to_sd_ptr->at(obj)), 2) + pow(second.at(ppd_obj_to_sd_ptr->at(obj)), 2));
        }
            for (auto& objsd : *obs_obj_sd_names_ptr)
		{
			euclidean_dist.at(0) += pow(first.at(objsd), 2) + pow(second.at(objsd), 2);
			euclidean_dist.at(1) += 2 * pow(pow(first.at(objsd), 2) + pow(second.at(objsd), 2), 2);
		}

	}

	return euclidean_dist;
}

// get_euclidean_fitness() was removed here. Its whole body was commented out, so it returned an
// uninitialized double - whatever happened to be on the stack - and nothing called it. Left in
// place it was a trap: wiring it up would have fed garbage fitness into the sort with nothing to
// show where the numbers came from. The commented-out formula is in the history if it is wanted:
//   beta < 0 : pow(E / exp(pow(V, 0.5)), 0.5)
//   else     : pow(E / (beta * pow(V, 0.5) + 1), 0.5)

/**
 * @brief Get cluster crowding fitness.
 *
 * @param members Description.
 *
 * @return Description.
 */
map<string, double> ParetoObjectives::get_cluster_crowding_fitness(vector<string>& members)
{
	return get_cluster_crowding_fitness(members, member_struct);
}

/**
 * @brief Get cluster crowding fitness.
 *
 * @param members Description.
 * @param _member_struct Description.
 *
 * @return Description.
 */
map<string, double> ParetoObjectives::get_cluster_crowding_fitness(vector<string>& members, map<string, map<string, double>>& _member_struct)
{

	map<string, map<string, double>> obj_member_map;
	map<string, double> nondomprob_map, fit_map;
	
	//every objective, prior info ones (and _risk_) included - they have no sd, so they are
	//not padded below, but they still mark the ends of the front
	for (auto member : members)
	{
		nondomprob_map[member] = 0.0;
		fit_map[member] = 0.0;

		for (auto& obj_map : *obj_names_ptr) //need to make sure the SDs are not included
			obj_member_map[obj_map][member] = _member_struct[member][obj_map];
	}

	//map<double,string>::iterator start, end;
	map<string, double> omap;
	double fitness;
	vector<double> nonuniq_obj;

	for (const auto& obj_map : obj_member_map)
	{
		omap = obj_map.second;
		//note: for members with identical distances, only the first one gets into the 
		//sorted set but this is ok since we initialized the distance map with zeros
		//for all members, so it works out...
		sortedset crowd_sorted(omap.begin(), omap.end(), compFunctor);

		sortedset::iterator start = crowd_sorted.begin(), last = prev(crowd_sorted.end(), 1);

		//minimum sd padding, only for objectives that have an sd - one without (prior info,
		//_risk_) is known exactly and stays that way
		auto sd_it = ppd_obj_to_sd_ptr->find(obj_map.first);
		if (sd_it != ppd_obj_to_sd_ptr->end())
		{
			const string& sd_name = sd_it->second;
			if (members.size() <= pest_scenario.get_pestpp_options().get_mou_max_archive_size())
				min_sd[obj_map.first] = (last->second - start->second) / (members.size());
			else
				min_sd[obj_map.first] = (last->second - start->second) / (pest_scenario.get_pestpp_options().get_mou_max_archive_size());

			for (auto m : members)
			{
				if (_member_struct.at(m).at(sd_name) < min_sd.at(obj_map.first) - FLOAT_EPSILON)
					_member_struct[m][sd_name + "_SYN"] = min_sd.at(obj_map.first);
				else
					_member_struct[m][sd_name + "_SYN"] = _member_struct.at(m).at(sd_name);
			}
		}

		nonuniq_obj.clear();

		if (omap.size() != crowd_sorted.size())
		{
			for (const auto& o : omap)
			{
				int count = 0;
				for (const auto& cd : crowd_sorted)
					if ((cd.second == o.second) && (cd.first != o.first))
						count++;

				if (count > 0)
					nonuniq_obj.push_back(o.second);
			}
		}

		if (nonuniq_obj.size() != 0)
		{
			for (auto m : members)
			{
				if (find(nonuniq_obj.begin(), nonuniq_obj.end(), _member_struct[m][obj_map.first]) != nonuniq_obj.end())
					fit_map[m] = -1;
			}
		}

		//the member with the lowest value of this objective is the end of the front
		fit_map[start->first] = CROWDING_EXTREME;
	}

	//crowding distance calculation for non extreme members;
	int nn = 1, nn_max = pest_scenario.get_pestpp_options().get_mou_max_nn_search();
		
	double gamma1 = pest_scenario.get_pestpp_options().get_mou_fit_gamma();
	if (gamma1 == 0)
	{
		double epsilon = pest_scenario.get_pestpp_options().get_mou_fit_epsilon();
		gamma1 = 1 - ppd_beta - epsilon;
	}

	double gamma2 = pow (gamma1, 2);
	double pd, dp, nn_count;
	for (auto m : members)
	{		
		nn_count = 0;
		for (auto n : members)
		{
			if (m != n)
			{
				pd = dominance_prob_adhoc(_member_struct[n], _member_struct[m]);
				dp = dominance_prob_adhoc(_member_struct[m], _member_struct[n]);
				if ((pd > gamma1) && (dp > gamma2))
					nn_count += 1.0;
			}
		}

		nn_map[m] = nn_count;

		if (fit_map[m] != CROWDING_EXTREME)
			fit_map[m] = nn_count;
		
	}

	return fit_map;
}

vector<string> ParetoObjectives::sort_members_by_crowding_distance(int front, vector<string>& members, map<string,double>& crowd_map, 
	map<string, map<string, double>>& _member_struct)
{

	pair<map<string, double>, map<string, double>> euclidean_maps;
	map<string, double> expected_dist_map;
	map<string, double> var_dist_map;
	map<string, double> fit_map;

	if (prob_pareto)
	{
		fit_map = get_mopso_fitness(members, _member_struct);
	}
	else
		fit_map = get_cuboid_crowding_distance(members, _member_struct);

	vector <pair<string, double>> cs_vec;
	for (const auto& cd : fit_map)
	{
		cs_vec.push_back(cd);
		/*pair <string, double> pnd {cd.first, probnondom_map[cd.first]};
		cs_vec.push_back(pnd);*/
		crowd_map[cd.first] = cd.second;

		/*expected_crowd_map[cd.first] = expected_dist_map[cd.first];
		var_crowd_map[cd.first] = var_dist_map[cd.first];*/
		fitness_map[cd.first] = fit_map[cd.first];
	}

	std::sort(cs_vec.begin(), cs_vec.end(),
		compFunctor);

	reverse(cs_vec.begin(), cs_vec.end());

	vector<string> crowd_ordered;
	for (const auto& cs : cs_vec)
		crowd_ordered.push_back(cs.first);

	//TODO: check here that all solutions made it thru the crowd distance sorting
	if (crowd_ordered.size() != members.size())
		throw runtime_error("ParetoObjectives::sort_members_by_crowding_distance() error: final sort size != initial size");
	return crowd_ordered;
}

/**
 * @brief Get spea2 fitness.
 *
 * @param _member_struct Description.
 *
 * @return Description.
 */
pair<map<string, double>, map<string, double>> ParetoObjectives::get_spea2_fitness(map<string, map<string, double>>& _member_struct)
{
	performance_log->log_event("get_spea_fitness");
	map<string, double> kdist = get_spea2_kth_nn_crowding_distance(_member_struct);
	map<string, vector<string>> solutions_dominated_map;
	map<string, int> num_dominating_map;
	int dom;
	fill_domination_containers(_member_struct, solutions_dominated_map, num_dominating_map,true);
	map<string, double> _unconstrained_fitness_map;
	map<string, double> _fitness_map;
	double max_infeas = -1.0e+30;
	for (auto& in : infeas)
		max_infeas = max(max_infeas, in.second);

	//the raw fitness of a member is the summed strength of the members that dominate it, where
	//the strength of a member is how many members it dominates (zitzler et al 2001)
	map<string, int> raw_fitness;
	for (auto& sol_map : solutions_dominated_map)
		raw_fitness[sol_map.first] = 0;
	for (auto& sol_map : solutions_dominated_map)
		for (auto& sol : sol_map.second)
			raw_fitness[sol] += (int)sol_map.second.size();

	for (auto& sol_map : solutions_dominated_map)
	{
		dom = raw_fitness[sol_map.first];
		_unconstrained_fitness_map[sol_map.first] = (double)dom + (1.0/(kdist[sol_map.first] + 2.0)); //convert the distance to density
		_fitness_map[sol_map.first] = _unconstrained_fitness_map[sol_map.first];

		//include scaled infeasibility sum in fitness...
		if (auto inf_it = infeas.find(sol_map.first); inf_it != infeas.end())
			_fitness_map[sol_map.first] += (inf_it->second / (max_infeas + 2.0)); // +2.0 to make sure it is less than 0.5, similar to distance penalty
	}
	return pair<map<string, double>, map<string, double>>(_fitness_map,_unconstrained_fitness_map);

}

void ParetoObjectives::fill_domination_containers(map<string, map<string, double>>& _member_struct, map<string,
	vector<string>>& solutions_dominated_map, map<string, int>& num_dominating_map, bool dup_as_dom)
{
	solutions_dominated_map.clear();
	num_dominating_map.clear();
	int domination_counter;
	vector<string> solutions_dominated, first_front;
	performance_log->log_event("fill domination containers");
		for (const auto& solution_p : _member_struct)
		{
			domination_counter = 0;
			solutions_dominated.clear();
			for (const auto& solution_q : _member_struct)
			{
				if (solution_p.first == solution_q.first) //string compare real name
					continue;

				//if the solutions are identical...
				if (first_equals_second(solution_p.second, solution_q.second))
				{
					if (dup_as_dom)
						domination_counter++;
					else
						throw runtime_error("ParetoObjectives::fill_domination_containers(): solution '" + solution_p.first + "' and '" + solution_q.first + "' are identical");
				}
				else if (first_dominates_second(solution_p.second, solution_q.second))
				{
					solutions_dominated.push_back(solution_q.first);
				}
				else if (first_dominates_second(solution_q.second, solution_p.second))
				{
					domination_counter++;
				}
			}
			num_dominating_map[solution_p.first] = domination_counter;
			solutions_dominated_map[solution_p.first] = solutions_dominated;
		}
}

/**
 * @brief Sort members by dominance into fronts.
 *
 * @param _member_struct Description.
 *
 * @return Description.
 */
map<int,vector<string>> ParetoObjectives::sort_members_by_dominance_into_fronts(map<string, map<string, double>>& _member_struct)
{
	//following fast non-dom alg in Deb
	performance_log->log_event("starting 'fast non-dom sort");
	//map<string,map<string,double>> Sp, F1;
	map<string, vector<string>> solutions_dominated_map;
	map<string, int> num_dominating_map;
	fill_domination_containers(_member_struct, solutions_dominated_map, num_dominating_map); 
	vector<string> solutions_dominated, first_front;
	performance_log->log_event("finding first front");
	for (const auto& num_dom : num_dominating_map)
	{	
		//solution_p is in the first front
		if (num_dom.second == 0)
		{
			first_front.push_back( num_dom.first);
		}
	}
	performance_log->log_event("sorting remaining fronts");
	int i = 1;
	int nq;
    vector<string> q_front;
	map<int, vector<string>> front_map;
	front_map[1] = first_front;
	vector<string> front = first_front;
    vector<string> sorted = first_front;
	int num_front_solutions = front.size();

	while (true)
	{
		q_front.clear();
		for (auto solution_p : front)
		{
			solutions_dominated = solutions_dominated_map[solution_p];
			for (auto solution_q : solutions_dominated)
			{
				/*if (!first_dominates_second(_member_struct[solution_q], _member_struct[solution_p])) num_dominating_map[solution_q] = 0;
				else num_dominating_map[solution_q]--;
				*/
				num_dominating_map[solution_q]--;
				if (num_dominating_map[solution_q] <= 0)
					q_front.push_back(solution_q);
			}
		}
		if (q_front.size() == 0)
			break;
		i++;
		front_map[i] = q_front;

		num_front_solutions += q_front.size();
		if (num_front_solutions > _member_struct.size())
        {
		    cout << "note: nsga-ii front sorting: number of visited solutions " << num_front_solutions << " >= number of members " << _member_struct.size() << endl;
		    cout << "q_front:" <<endl;
		    for (auto& f : q_front)
		        cout << "  " << f << endl;
            cout << "front:" <<endl;
            for (auto& f : front)
                cout << "  " << f << endl;
            throw runtime_error("error in nsga-ii front sorting: number of visited solutions > number of members");

            break;
        }
        front = q_front;
//		for (auto& sol : front)
//        {
//		    sorted.push_back(sol);
//        }
//
//		//do we really need more than 10 front for multiobjectives - I dont think so...
//		if ((i > 10) && ((*obs_obj_names_ptr + *pi_obj_names_ptr) > 1))
//        {
//		    set<string> ssorted(sorted.begin(),sorted.end());
//		    set<string>::iterator end = ssorted.end();
//		    q_front.clear();
//		    for (auto& member : _member_struct)
//            {
//		        if (ssorted.find(member.first) == end)
//                {
//		            q_front.push_back(member.first);
//                }
//            }
//		    i++;
//		    front_map[i] = q_front;
//		    break;
//        }


	}
	
	if (num_front_solutions != _member_struct.size())
	{
		stringstream ss;
		ss << "ERROR: ParetoObjectives::sort_members_by_dominance_into_fronts(): number of solutions in fronts (";
		ss << num_front_solutions << ") != member_struct.size() (" << _member_struct.size() << "," << endl;
		file_manager.rec_ofstream() << ss.str();
		cout << ss.str();
		throw runtime_error(ss.str());
	}

	return front_map;
}

//compute probability of dominance
/**
 * @brief Dominance probability.
 *
 * @param first Description.
 * @param second Description.
 *
 * @return Description.
 */
double ParetoObjectives::get_obj_sd(const map<string, double>& member, const string& obj_name) const
{
	//only observation objectives have an sd.  prior info objectives (including _risk_) are
	//treated as known exactly
	auto it = ppd_obj_to_sd_ptr->find(obj_name);
	if (it == ppd_obj_to_sd_ptr->end())
		return 0.0;
	return member.at(it->second);
}

double ParetoObjectives::dominance_probability(const map<string, double>& first, const map<string, double>& second)
{
	double prob_dom = 1;

	for (auto obj_name : *obj_names_ptr)
	{
		prob_dom *= (std_norm_df(0, first.at(obj_name) - second.at(obj_name), sqrt(pow(get_obj_sd(first, obj_name),2) + pow(get_obj_sd(second, obj_name),2)), true));
	}

	return prob_dom;
}

/**
 * @brief Dominance prob adhoc.
 *
 * @param first Description.
 * @param second Description.
 *
 * @return Description.
 */
double ParetoObjectives::dominance_prob_adhoc(map<string, double>& first, map<string, double>& second)
{
	map<string, double> f = first, s = second;
	for (auto obj_name : *obj_names_ptr)
	{
		//objectives without an sd (prior info objectives, _risk_) have nothing to pad
		if ((ppd_obj_to_sd_ptr->find(obj_name) == ppd_obj_to_sd_ptr->end()) || (min_sd.find(obj_name) == min_sd.end()))
			continue;

        if (f.at(ppd_obj_to_sd_ptr->at(obj_name)) < min_sd.at(obj_name) - FLOAT_EPSILON)
            f.at(ppd_obj_to_sd_ptr->at(obj_name)) = min_sd.at(obj_name);


        if (s.at(ppd_obj_to_sd_ptr->at(obj_name)) < min_sd.at(obj_name) - FLOAT_EPSILON)
            s.at(ppd_obj_to_sd_ptr->at(obj_name)) = min_sd.at(obj_name);
	}

	double pd = dominance_probability(f, s);

	return pd;
}

/**
 * @brief First equals second.
 *
 * @param first Description.
 * @param second Description.
 *
 * @return Description.
 */
bool ParetoObjectives::first_equals_second(const map<string, double>& first, const map<string, double>& second)
{
	// objectives only, as in first_dominates_second() - members with the same objectives but
	// different sd are duplicates
	for (const auto& obj_name : *obj_names_ptr)
	{
		if (abs(first.at(obj_name) - second.at(obj_name)) >= FLOAT_EPSILON)
			return false;
	}
	return true;
}

/**
 * @brief First dominates second.
 *
 * @param first Description.
 * @param second Description.
 *
 * @return Description.
 */
bool ParetoObjectives::first_dominates_second(const map<string, double>& first, const map<string, double>& second)
{

	if (ppd_sort)
	{
		double pd = dominance_probability(first, second);

		if (pd < ppd_beta - FLOAT_EPSILON) {
			return false;
		}
		else
			return true;
	}
	else
	{
		for (const auto& obj_name : *obj_names_ptr)
		{
			if (first.at(obj_name) > second.at(obj_name) + FLOAT_EPSILON)
				return false;
		}
		return true;
	}

}

/**
 * @brief Std norm df.
 *
 * @param x Description.
 * @param mu Description.
 * @param sd Description.
 * @param cumdf Description.
 *
 * @return Description.
 */
double ParetoObjectives::std_norm_df(double x, double mu, double sd, bool cumdf)
{
	double Z, val;
	const double sqrt_2 = sqrt(2.0);
	const double inv_sqrt_2pi = 0.3989422804;

	if (sd == 0)
		sd = 1E-30;

	Z = (x - mu) / sd;

	if (cumdf)
		val = 0.5 * (1 + erf((x - mu)/(sqrt_2*sd)));
	else
		val = inv_sqrt_2pi*exp(-0.5 * Z * Z);

	return val;
}



MOEA::MOEA(Pest &_pest_scenario, FileManager &_file_manager, OutputFileWriter &_output_file_writer, 
	PerformanceLog *_performance_log, RunManagerAbstract* _run_mgr_ptr)
	: pest_scenario(_pest_scenario), file_manager(_file_manager),
	output_file_writer(_output_file_writer), performance_log(_performance_log),
	run_mgr_ptr(_run_mgr_ptr), constraints(_pest_scenario, &_file_manager, _output_file_writer, *_performance_log),
	objectives(_pest_scenario,_file_manager,_performance_log)
	
{
	rand_gen = std::mt19937(pest_scenario.get_pestpp_options().get_random_seed());
	dp.set_rand_gen(&rand_gen);
	dp.set_pest_scenario(&pest_scenario);
	op.set_rand_gen(&rand_gen);
	op.set_pest_scenario_ptr(&pest_scenario);
	dp_archive.set_rand_gen(&rand_gen);
	dp_archive.set_pest_scenario(&pest_scenario);
	op_archive.set_rand_gen(&rand_gen);
	op_archive.set_pest_scenario_ptr(&pest_scenario);
}


template<typename T, typename A>
/**
 * @brief Message.
 *
 * @param level Description.
 * @param _message Description.
 * @param _extras Description.
 * @param echo Description.
 */
void MOEA::message(int level, const string& _message, vector<T, A> _extras, bool echo)
{
	stringstream ss;
	if (level == 0)
		ss << endl << "  ---  ";
	else if (level == 1)
		ss << "...";
	ss << _message;
	if (_extras.size() > 0)
	{

		for (auto& e : _extras)
			ss << e << " , ";

	}
	if (level == 0)
		ss << "  ---  ";
	if (echo)// && ((verbose_level >= 2) || (level < 2)))
		cout << ss.str() << endl;
	file_manager.rec_ofstream() << ss.str() << endl;
	performance_log->log_event(_message);

}

/**
 * @brief Message.
 *
 * @param level Description.
 * @param _message Description.
 */
void MOEA::message(int level, const string& _message)
{
	message(level, _message, vector<string>());
}

template<typename T>
/**
 * @brief Message.
 *
 * @param level Description.
 * @param _message Description.
 * @param extra Description.
 */
void MOEA::message(int level, const string& _message, T extra)
{
	stringstream ss;
	ss << _message << " " << extra;
	string s = ss.str();
	message(level, s);
}

/**
 * @brief Throw moea error.
 *
 * @param message Description.
 */
void MOEA::throw_moea_error(const string& message)
{
	performance_log->log_event("MOEA error: " + message);
	cout << endl << "   ************   " << endl << "    MOEA error: " << message << endl << endl;
	file_manager.rec_ofstream() << endl << "   ************   " << endl << "    MOEA error: " << message << endl << endl;
	//flush rather than close, and do NOT destroy the performance log.
	//
	//This used to close_file("rec") and then explicitly call performance_log->~PerformanceLog()
	//before throwing. Under the executables that is invisible - the process exits moments later.
	//Under the API it is not: a caller that CATCHES this error and carries on is left with a
	//FileManager whose "rec" ofstream has been deleted and erased from the map, so the next
	//rec_ofstream() throws PestFileErrorAccess. When that next call happens during teardown, the
	//exception escapes a destructor and the process is terminated outright - no error, no stack,
	//just gone. That is what it did on windows while linux and macos happened to survive it.
	//
	//The explicit destructor call was pure undefined behaviour for no gain besides: the object is
	//owned elsewhere and destroyed again later, and PerformanceLog's destructor is empty anyway.
	file_manager.rec_ofstream().flush();
	throw runtime_error("MOEA error: " + message);
}

/**
 * @brief The environmental selector, derived live from 'mou_env_selector'.
 *
 * Was cached during initialize(); read at point of use now so the selector can be
 * switched between generations. NSGA_PPD shares the NSGA type - the probabilistic
 * pareto part rides on `prob_pareto`, which is still set during initialize().
 */
MouEnvType MOEA::get_envtype()
{
	string env = pest_scenario.get_pestpp_options().get_mou_env_selector();
	if ((env == "NSGA") || (env == "NSGA_PPD"))
		return MouEnvType::NSGA;
	else if (env == "SPEA")
		return MouEnvType::SPEA;
	throw_moea_error("'mou_env_selector' type not recognized: " + env + ", should be 'NSGA' or 'SPEA'");
	return MouEnvType::NSGA;   // not reached
}

/**
 * @brief The mating pool selector, derived live from 'mou_mating_selector'.
 */
MouMateType MOEA::get_mattype()
{
	string mate = pest_scenario.get_pestpp_options().get_mou_mating_selector();
	if (mate == "RANDOM")
		return MouMateType::RANDOM;
	else if (mate == "TOURNAMENT")
		return MouMateType::TOURNAMENT;
	throw_moea_error("'mou_mating_selector' type not recognized: " + mate + ", should be 'RANDOM' or 'TOURNAMENT'");
	return MouMateType::RANDOM;   // not reached
}

/**
 * @brief The generator list, parsed live from 'mou_generator'.
 *
 * Was accumulated into a member during initialize() (and never cleared, so a second
 * initialize() doubled it); parsing at point of use lets the generator mix change
 * between generations.
 */
vector<MouGenType> MOEA::get_gen_types()
{
	vector<MouGenType> types;
	vector<string> tokens;
	pest_utils::tokenize(pest_utils::upper_cp(pest_scenario.get_pestpp_options().get_mou_generator()), tokens, ",");
	for (auto token : tokens)
	{
		if (token == "DE")
			types.push_back(MouGenType::DE);
		else if (token == "SBX")
			types.push_back(MouGenType::SBX);
		else if (token == "PM")
			types.push_back(MouGenType::PM);
		else if (token == "PSO")
			types.push_back(MouGenType::PSO);
		else if (token == "SIMPLEX")
			types.push_back(MouGenType::SMP);
		else
			throw_moea_error("unrecognized generator type '" + token + "', should be in {'DE','SBX','PM','PSO'}");
	}
	return types;
}

/**
 * @brief Get max len obj name.
 *
 * @return Description.
 */
int MOEA::get_max_len_obj_name()
{
	int max_len = 20;
	for (auto obs_obj : obs_obj_names)
	{
		max_len = max(int(obs_obj.size()), max_len);
	}
	for (auto pi_obj : pi_obj_names)
	{
		max_len = max(int(pi_obj.size()), max_len);
	}
	return max_len;
}

/**
 * @brief Decvar report.
 *
 * @param _dp Description.
 *
 * @return Description.
 */
map<string, map<string, double>> MOEA::decvar_report(ParameterEnsemble& _dp)
{

    stringstream ss;
    ss.str("");
    int max_len = 19;
    for (auto& dv : dv_names)
    {
        max_len = max(max_len,(int)dv.size());
    }
    ss << left << setw(max_len) << "decision variable " << right << setw(10) << "ubnd " << setw(10) << "lbnd " << setw(12) << "mean " << setw(12);
    ss << "stdev " << setw(12) << "min " << setw(12) << "max " << endl;
    map<string,double> meanmap,stdmap;
    _dp.fill_moment_maps(meanmap,stdmap);
    Eigen::VectorXd vec;
    const ParameterRec* prec;
    map<string,map<string,double>> summary;
    map<string,double> sum;
    for (auto& dv : dv_names)
    {
        sum.clear();
        prec = pest_scenario.get_ctl_parameter_info().get_parameter_rec_ptr(dv);
        ss << left << setw(max_len) << dv << " ";
        ss << right << setw(10) << prec->ubnd << " ";
        ss << right << setw(10) << prec->lbnd << " ";
        ss << right << setw(12) << meanmap[dv] << " ";
        ss << right << setw(12) << stdmap[dv] << " ";
        vec = _dp.get_var_vector(dv);
        ss << setw(12) << vec.minCoeff() << " ";
        ss << setw(12) << vec.maxCoeff();
        ss << endl;
        sum["mean"] = meanmap[dv];
        sum["std"] = stdmap[dv];
        sum["min"] = vec.minCoeff();
        sum["max"] = vec.maxCoeff();
        summary[dv] = sum;
    }
    ss << endl;
    file_manager.rec_ofstream() << ss.str();
    cout << ss.str();
    return summary;
}

/**
 * @brief Decvar change report.
 *
 * @param current_dv_summary Description.
 *
 * @return Description.
 */
map<string, map<string, double>> MOEA::decvar_change_report(map<string, map<string, double>>& current_dv_summary)
{
    map<string, map<string, double>> change_summary;
    if (previous_dv_summary.size() == 0)
        return change_summary;
    double change, percent_change;

    stringstream ss;
    int max_len = 19;
    for (auto& n : dv_names)
        max_len = max(max_len,(int)n.size());

    ss << left << setw(max_len) << "decision variable " << right << setw(11) << "mean change ";
    ss << setw(11) << "% change ";
    ss << setw(11) << "max change " << setw(11) << "% change ";
    ss << setw(11) << "min change " << setw(11) << "% change " << endl;

    vector<string> tags{ "mean","max","min" };
    for (auto dv : dv_names)
    {
        change_summary[dv] = map<string, double>();
        if (previous_dv_summary.find(dv) == previous_dv_summary.end())
            throw_moea_error("decvar_change_report() error: dv '" + dv + "' not in previous summary");
        if (current_dv_summary.find(dv) == current_dv_summary.end())
            throw_moea_error("decvar_change_report() error: dv '" + dv + "' not in current summary");
        ss << left << setw(max_len) << dv << " ";
        for (auto tag : tags)
        {

            change = previous_dv_summary[dv][tag] - current_dv_summary[dv][tag];
            if ((previous_dv_summary[dv][tag] <= 0.0) || (change == 0.0))
                percent_change = 0.0;
            else
                percent_change = 100.0 * (change / previous_dv_summary[dv][tag]);

            ss << right << setw(11) << change << " ";
            ss << setw(11) << percent_change << " ";
            change_summary[dv][tag] = change;
            change_summary[dv][tag+"_percent"] = percent_change;
        }
        ss << endl;
    }

    file_manager.rec_ofstream() << ss.str() << endl;
    cout << ss.str() << endl;
    return change_summary;
}

/**
 * @brief Obj func report.
 *
 * @param _dp Description.
 * @param _op Description.
 *
 * @return Description.
 */
map<string, map<string, double>> MOEA::obj_func_report(ParameterEnsemble& _dp, ObservationEnsemble& _op)
{
	map<string, map<string, double>> summary = get_obj_func_summary_stats(_dp, _op);
	stringstream frec;
	//frec << endl << "  ---  Objective Function Summary  ---  " << endl;

	int max_len = get_max_len_obj_name();
	string dir;
	frec << left << setw(max_len) << "objective function" << right << setw(10) << "direction" << setw(13) << "mean";
	frec << setw(13) << "std dev" << setw(13) << "min" << setw(13) << "max" << setw(13) << "knee" << endl;
    frec << endl << setprecision(7);
	for (auto obs_obj : obs_obj_names)
	{

		frec << left << setw(max_len) << obs_obj;
		dir = "minimize";
		if (obj_dir_mult[obs_obj] == -1)
			dir = "maximize";

		frec << right << setw(10) << dir;
		frec << right << setw(13) << summary[obs_obj]["mean"];
		frec << setw(13) << summary[obs_obj]["std"];
		frec << setw(13) << summary[obs_obj]["min"];
		frec << setw(13) << summary[obs_obj]["max"] ;
		frec << setw(13) << summary[obs_obj]["knee"];
		frec << endl;
	}

	
	for (auto pi_obj : pi_obj_names)
	{
		frec << left << setw(max_len) << pi_obj;
		dir = "minimize";
		if (obj_dir_mult[pi_obj] == -1)
			dir = "maximize";
		frec << right << setw(10) << dir;
		frec << right << setw(13) << summary[pi_obj]["mean"];
		frec << setw(13) << summary[pi_obj]["std"];
		frec << setw(13) << summary[pi_obj]["min"];
		frec << setw(13) << summary[pi_obj]["max"];
        frec << setw(13) << summary[pi_obj]["knee"];
		frec << endl;
	}



	frec << endl;
	file_manager.rec_ofstream() << frec.str();
	cout << frec.str();
	return summary;
}

/**
 * @brief Obj func change report.
 *
 * @param current_obj_summary Description.
 *
 * @return Description.
 */
map<string, map<string, double>> MOEA::obj_func_change_report(map<string, map<string, double>>& current_obj_summary)
{
	map<string, map<string, double>> change_summary;
	if (previous_obj_summary.size() == 0)
		return change_summary;
	double change, percent_change;
	
	stringstream ss;
	int max_len = get_max_len_obj_name();
	ss << left << setw(max_len) << "objective function" << right << setw(12) << "mean change";
	ss << setw(12) << "% change";
	ss << setw(12) << "max change" << setw(12) << "% change";
	ss << setw(12) << "min change" << setw(12) << "% change";
    ss << setw(12) << "knee change" << setw(12) << "% change";
	ss << endl;

	vector<string> tags{ "mean","max","min","knee" };
	for (auto obs_obj : obs_obj_names)
	{
		change_summary[obs_obj] = map<string, double>();
		if (previous_obj_summary.find(obs_obj) == previous_obj_summary.end())
			throw_moea_error("obj_func_change_report() error: obs obj '" + obs_obj + "' not in previous summary");
		if (current_obj_summary.find(obs_obj) == current_obj_summary.end())
			throw_moea_error("obj_func_change_report() error: obs obj '" + obs_obj + "' not in current summary");
		ss << left << setw(max_len) << obs_obj;
		for (auto tag : tags)
		{
			
			change = previous_obj_summary[obs_obj][tag] - current_obj_summary[obs_obj][tag];
			if ((previous_obj_summary[obs_obj][tag] <= 0.0) || (change == 0.0))
				percent_change = 0.0;
			else
				percent_change = 100.0 * (change / previous_obj_summary[obs_obj][tag]);
			
			ss << right << setw(12) << change;
			ss << setw(12) << percent_change;
			change_summary[obs_obj][tag] = change;
			change_summary[obs_obj][tag+"_percent"] = percent_change;
		}
		ss << endl;
	}
	for (auto pi_obj : pi_obj_names)
	{
		change_summary[pi_obj] = map<string, double>();
		auto prev_it = previous_obj_summary.find(pi_obj);
		if (prev_it == previous_obj_summary.end())
			throw_moea_error("obj_func_change_report() error: pi obj '" + pi_obj + "' not in previous summary");
		auto cur_it = current_obj_summary.find(pi_obj);
		if (cur_it == current_obj_summary.end())
			throw_moea_error("obj_func_change_report() error: pi obj '" + pi_obj + "' not in current summary");
		ss << left << setw(max_len) << pi_obj;
		for (auto tag : tags)
		{
			change = prev_it->second[tag] - cur_it->second[tag];
			if ((prev_it->second[tag] <= 0.0) || (change == 0.0))
				percent_change = 0.0;
			else
				percent_change = 100.0 * (change / prev_it->second[tag]);
			
			ss << right << setw(12) << change;
			ss << setw(12) << percent_change;
			change_summary[pi_obj][tag] = change;
			change_summary[pi_obj][tag + "_percent"] = percent_change;
		}
		ss << endl;
	}
	file_manager.rec_ofstream() << ss.str() << endl;
	cout << ss.str() << endl;
	return change_summary;
}

/**
 * @brief Get obj func summary stats.
 *
 * @param _dp Description.
 * @param _op Description.
 *
 * @return Description.
 */
map<string, map<string, double>> MOEA::get_obj_func_summary_stats(ParameterEnsemble& _dp, ObservationEnsemble& _op)
{

	//pair<map<string, double>, map<string, double>> mm = _op.get_moment_maps();
	map<string, double> mean_map, std_map;
	_op.fill_moment_maps(mean_map, std_map);
	_op.update_var_map();
	map<string, int> var_map = _op.get_var_map();
	map<string, double> sum;
	map<string, map<string, double>> summary_stats;
	string opt_member_name;
	pair<Parameters,Observations> p = get_optimal_solution(_dp,_op,opt_member_name);
	for (auto obs_obj : obs_obj_names)
	{
		sum.clear();
		sum["mean"] = mean_map[obs_obj];
		sum["std"] = std_map[obs_obj];
		sum["min"] = _op.get_eigen_ptr()->col(var_map[obs_obj]).minCoeff();
		sum["max"] = _op.get_eigen_ptr()->col(var_map[obs_obj]).maxCoeff();
		sum["knee"] = p.second[obs_obj];
		summary_stats[obs_obj] = sum;
	}
	_dp.update_var_map();
	var_map = _dp.get_var_map();
	vector<string> dp_names = _dp.get_var_names();
	Parameters pars = pest_scenario.get_ctl_parameters();
	const ParamTransformSeq& pts = pest_scenario.get_base_par_tran_seq();
	pts.ctl2numeric_ip(pars);
	_dp.transform_ip(ParameterEnsemble::transStatus::NUM);
	Eigen::VectorXd vec;
	pair<double, double> sim_res;
	map<string, vector<double>> pi_vals;
	PriorInformation* prior_info_ptr = pest_scenario.get_prior_info_ptr();
	for (auto pi_obj : pi_obj_names)
		pi_vals[pi_obj] = vector<double>();
	for (int i = 0; i < _dp.shape().first; i++)
	{
		vec = _dp.get_eigen_ptr()->row(i);
		pts.ctl2numeric_ip(pars);
		pars.update_without_clear(dp_names, vec);
		pts.numeric2ctl_ip(pars);
		
		for (auto pi_obj : pi_obj_names)
		{
			sim_res = prior_info_ptr->get_pi_rec(pi_obj).calc_sim_and_resid(pars);
			pi_vals[pi_obj].push_back(sim_res.first);
		}
	}

	for (auto pi_obj : pi_obj_names)
	{
        sim_res = prior_info_ptr->get_pi_rec(pi_obj).calc_sim_and_resid(p.first);
		vec = stlvec_2_eigenvec(pi_vals[pi_obj]);
		sum.clear();
		sum["mean"] = vec.mean();
		sum["std"] = sqrt((vec.array() - vec.mean()).pow(2).sum() / (vec.size() - 1));
		sum["min"] = vec.minCoeff();
		sum["max"] = vec.maxCoeff();
		sum["knee"] = sim_res.first;
		summary_stats[pi_obj] = sum;
	}

//	//calculate relative hyper volumes
//	//first form the ideal solution vector
//	Eigen::VectorXd ideal(summary_stats.size());
//	int i=0;
//	for (auto& oname : obs_obj_names)
//    {
//	    if (obj_dir_mult[oname] == 1)
//	        ideal[i] = summary_stats.at(oname).at("min");
//	    else
//            ideal[i] = summary_stats.at(oname).at("max");
//	    i++;
//    }
//	for (auto& pname : pi_obj_names)
//    {
//        if (obj_dir_mult[pname] == 1)
//            ideal[i] = summary_stats.at(pname).at("min");
//        else
//            ideal[i] = summary_stats.at(pname).at("max");
//        i++;
//    }
	

	return summary_stats;
}


/**
 * @brief Sanity checks.
 */
void MOEA::sanity_checks()
{
	PestppOptions* ppo = pest_scenario.get_pestpp_options_ptr();
	vector<string> errors;
	vector<string> warnings;
	stringstream ss;

	if ((population_dv_file.size() == 0) && (population_obs_restart_file.size() > 0))
		errors.push_back("population_dv_file is empty but population_obs_restart_file is not - how can this work?");
	
	if ((ppo->get_mou_population_size() < error_min_members) && (population_dv_file.size() == 0))
	{
		ss.str("");
		ss << "population_size < " << error_min_members << ", this is redic, increasing to " << warn_min_members;
		warnings.push_back(ss.str());
		ppo->set_mou_population_size(warn_min_members);   // was set_ies_num_reals (wrong option)
	}
	if ((ppo->get_mou_population_size() < warn_min_members) && (population_dv_file.size() == 0))
	{
		ss.str("");
		ss << "mou_population_size < " << warn_min_members << ", this is prob too few";
		warnings.push_back(ss.str());
	}
	
	bool use_pso = false;
	vector<MouGenType> check_gen_types = get_gen_types();
	for (auto gt : check_gen_types)
		if (gt == MouGenType::PSO)
			use_pso = true;
	if (use_pso)
		if (check_gen_types.size() > 1)
			errors.push_back("'PSO' generator cannot be used with other generators...");

	
	if (warnings.size() > 0)
	{
		message(0, "sanity_check warnings");
		for (auto& w : warnings)
			message(1, w);
		message(1, "continuing initialization...");
	}
	if (errors.size() > 0)
	{
		message(0, "sanity_check errors - uh oh");
		for (auto& e : errors)
			message(1, e);
		throw_moea_error(string("sanity_check() found some problems - please review rec file"));
	}

	

	//cout << endl << endl;
}


/**
 * @brief Update archive nsga.
 *
 * @param _op Description.
 * @param _dp Description.
 */
void MOEA::update_archive_nsga(ObservationEnsemble& _op, ParameterEnsemble& _dp)
{
	message(2, "updating archive");
	stringstream ss;
	if (op_archive.shape().first != dp_archive.shape().first)
	{
		ss.str("");
		ss << "MOEA::update_archive_nsga(): op_archive members " << op_archive.shape().first << " != dp_archive members " << dp_archive.shape().first;
		throw_moea_error(ss.str());
	}
	//if this is a population reset because of trying to reuse chances, then we need to reset the archive now also...
    if (should_use_multigen())
    {
        message(2,"resetting archive for multi-generational population");
        dp_archive = _dp;
        op_archive = _op;
        DomPair dompair = objectives.get_nsga2_pareto_dominance(iter, op_archive, dp_archive, &constraints, prob_pareto, true,
                                                                ARC_SUM_TAG);
        dp_archive.keep_rows(dompair.first);
        op_archive.keep_rows(dompair.first);

    }
    else {
        //check that members of _op aren't in the archive already
        vector<string> keep, temp = op_archive.get_real_names();
        set<string> archive_members(temp.begin(), temp.end());
        for (auto &member : _op.get_real_names()) {
            if (archive_members.find(member) == archive_members.end())
                keep.push_back(member);
        }
        if (keep.size() == 0) {
            message(2, "all nondominated members in already in archive");
            return;
        }

        ss.str("");
        ss << "adding " << keep.size() << " non-dominated members to archive";
        message(2, ss.str());
        Eigen::MatrixXd other = _op.get_eigen(keep, vector<string>());
        op_archive.append_other_rows(keep, other);
        //carries the per-realization parameter values too, so an archived solution still
        //reports what it was actually run with
        dp_archive.append_rows_with_fixed(_dp, keep);
        other.resize(0, 0);
        message(2, "pareto dominance sorting archive of size", op_archive.shape().first);
        DomPair dompair = objectives.get_nsga2_pareto_dominance(iter, op_archive, dp_archive, &constraints, prob_pareto, true, ARC_SUM_TAG);

        ss.str("");
        ss << "resizing archive from " << op_archive.shape().first << " to " << dompair.first.size()
           << " current non-dominated solutions";
        message(2, ss.str());
        op_archive.keep_rows(dompair.first);
        dp_archive.keep_rows(dompair.first);
    }

	if (op_archive.shape().first > pest_scenario.get_pestpp_options().get_mou_max_archive_size())
	{
	    vector<string> keep;
		ss.str("");
		ss << "trimming archive size from " << op_archive.shape().first << " to max archive size " << pest_scenario.get_pestpp_options().get_mou_max_archive_size();
		message(2, ss.str());
		vector<string> members = op_archive.get_real_names();
		keep.clear();
		for (int i = 0; i < pest_scenario.get_pestpp_options().get_mou_max_archive_size(); i++)
			keep.push_back(members[i]);
		op_archive.keep_rows(keep);
		dp_archive.keep_rows(keep);
	}

	//report only trimmed archive with updated fitness value
	objectives.get_nsga2_pareto_dominance(iter, op_archive, dp_archive, &constraints, prob_pareto, true, ARC_TRIM_SUM_TAG);

	dp_archive.reset_org_real_names();
	op_archive.reset_org_real_names();

	save_populations(dp_archive, op_archive, "archive");
}

/**
 * @brief Update archive spea.
 *
 * @param _op Description.
 * @param _dp Description.
 */
void MOEA::update_archive_spea(ObservationEnsemble& _op, ParameterEnsemble& _dp)
{
    int current_archive_size = get_scheduled_population_size(iter) * 2;
	message(2, "updating archive");
	stringstream ss;
	if (op_archive.shape().first != dp_archive.shape().first)
	{
		ss.str("");
		ss << "MOEA::update_archive_spea(): op_archive members " << op_archive.shape().first << " != dp_archive members " << dp_archive.shape().first;
		throw_moea_error(ss.str());
	}
    if (should_use_multigen())
    {
        message(1,"resetting archive for multigenerational population");
        dp_archive = _dp;
        op_archive = _op;
        vector<string> keep = dp_archive.get_real_names();
        if (op_archive.shape().first > current_archive_size)
        {
            objectives.get_spea2_archive_names_to_keep(current_archive_size, keep, op_archive, dp_archive);
            op_archive.keep_rows(keep);
            dp_archive.keep_rows(keep);
        }
        save_populations(dp_archive, op_archive, "archive");
        return;
    }

    //check that members of _op aren't in the archive already
    vector<string> keep, temp = op_archive.get_real_names();
    set<string> archive_members(temp.begin(), temp.end());
    for (auto &member : _op.get_real_names()) {
        if (archive_members.find(member) == archive_members.end())
            keep.push_back(member);
    }
    if (keep.size() == 0) {
        message(2, "all members in already in archive");
        return;
    }

    ss.str("");
    ss << "adding " << keep.size() << " members to archive";
    message(2, ss.str());
    Eigen::MatrixXd other = _op.get_eigen(keep, vector<string>());
    op_archive.append_other_rows(keep, other);
    dp_archive.append_rows_with_fixed(_dp, keep);
    other.resize(0, 0);
    message(2, "spea fitness calculation for archive of size ", op_archive.shape().first);
    map<string, double> fit = objectives.get_spea2_fitness(iter, op_archive, dp_archive, &constraints, true,
                                                           ARC_SUM_TAG);


	keep.clear();
	for (auto& f : fit)
		if (f.second < 1.0)
			keep.push_back(f.first);

	ss.str("");
	ss << "resizing archive from " << op_archive.shape().first << " to " << keep.size() << " current non-dominated solutions";
	message(2, ss.str());
	op_archive.keep_rows(keep);
	dp_archive.keep_rows(keep);
	if (keep.size() > 0)
	{
		if (op_archive.shape().first > current_archive_size)
		{
			objectives.get_spea2_archive_names_to_keep(current_archive_size, keep, op_archive, dp_archive);
			op_archive.keep_rows(keep);
			dp_archive.keep_rows(keep);
		}
        dp_archive.reset_org_real_names();
        op_archive.reset_org_real_names();
        objectives.get_nsga2_pareto_dominance(iter, op_archive, dp_archive, &constraints, prob_pareto, true,
                                                                ARC_SUM_TAG);
		save_populations(dp_archive, op_archive, "archive");
	}
}

/**
 * @brief Queue chance runs.
 *
 * @param _dp Description.
 */
void MOEA::queue_chance_runs(ParameterEnsemble& _dp)
{
	/* queue up chance-related runs using the class attributes dp and op*/
	stringstream ss;
	if (constraints.should_update_chance(iter))
	{
		dp.transform_ip(ParameterEnsemble::transStatus::NUM);
		Parameters pars = pest_scenario.get_ctl_parameters();
		Parameters opars;
		pest_scenario.get_base_par_tran_seq().ctl2numeric_ip(pars);
		Observations obs = pest_scenario.get_ctl_observations();
		//if this is the first iter and no restart
        ss.str("");
        ss << "queuing chance runs for generation " << iter;
		message(1,ss.str());
		if (chancepoints == chancePoints::SINGLE)
		{
			//dont use the _dp, use the class attr dp and op here
			//because they are in sync. _dp hasn't been run yet...
			string opt_member;
			Parameters::iterator end = pars.end();
			pair<Parameters, Observations> po_pair = get_optimal_solution(dp, op, opt_member);
            opars = po_pair.first;
            pest_scenario.get_base_par_tran_seq().ctl2numeric_ip(opars);
			for (auto& item : opars)
				if (pars.find(item.first) != end)
					pars.update_rec(item.first,item.second);

			obs = po_pair.second;
			constraints.add_runs(iter, pars, obs, run_mgr_ptr);
		}
		else if (chancepoints == chancePoints::ALL)
		{
			//mou_cumulative_stack: the stacks from earlier generations are kept, so members that
			//dont get a stack of their own can share any stack that has been run so far
			bool cumulative = pest_scenario.get_pestpp_options().get_mou_cumulative_stack();
			if (cumulative)
			{
				ss.str("");
				ss << "'mou_cumulative_stack': holding " << constraints.get_stacked_member_names().size() << " stacks from earlier generations";
				message(1, ss.str());
			}
			int num = get_num_chance_points(iter);
			if ((num > 0) && (num < _dp.shape().first))
			{
				//the stack is only run at opt_num_chance_points members of the population being run,
				//picked to fill the dec var space. everyone else shares those stacks.  these members
				//are all new, so no stack is run twice
				vector<string> picked = get_space_filling_members(_dp, num);
				ss.str("");
				ss << "'opt_chance_points' = ALL with 'opt_num_chance_points' = " << num << ", running the stack at " << picked.size() << " members:";
				for (auto& p : picked)
					ss << " " << p;
				message(1, ss.str());
				ParameterEnsemble stack_dp = _dp;
				stack_dp.keep_rows(picked);
				stack_dp.transform_ip(ParameterEnsemble::transStatus::NUM);
				constraints.add_runs(iter, stack_dp, obs, run_mgr_ptr, cumulative);
			}
			else
			{
				constraints.add_runs(iter, _dp, obs, run_mgr_ptr, cumulative);
			}
		}
		else if (chancepoints == chancePoints::PARETO)
		{
			//the stack is only run at up to opt_num_chance_points members, everyone else shares
			//those stacks.  a member that already has a stack isn't run again
			//if opt_num_chance_points isn't set, 5 members are used
			int cap = get_num_chance_points(iter);
			if (cap < 1)
				cap = 5;
			vector<string> picked;
			ParameterEnsemble stack_dp(&pest_scenario, &rand_gen);
			if (iter == 0)
			{
				//nothing has been run yet so there is nothing to rank: fill the dec var space
				picked = get_space_filling_members(_dp, cap);
				stack_dp = _dp;
			}
			else
			{
				//the stacks of members that have left the population aren't kept, unless
				//mou_cumulative_stack is on
				if (pest_scenario.get_pestpp_options().get_mou_cumulative_stack())
				{
					ss.str("");
					ss << "'mou_cumulative_stack': holding " << constraints.get_stacked_member_names().size() << " stacks from earlier generations";
					message(1, ss.str());
				}
				else
				{
					vector<string> pnames = dp.get_real_names();
					constraints.keep_only_member_stacks(set<string>(pnames.begin(), pnames.end()));
				}
				picked = get_pareto_chance_members(cap);
				stack_dp = dp;
			}
			ss.str("");
			ss << "'opt_chance_points' = PARETO, running the stack at " << picked.size() << " members:";
			for (auto& p : picked)
				ss << " " << p;
			message(1, ss.str());
			if (picked.size() > 0)
			{
				stack_dp.keep_rows(picked);
				stack_dp.transform_ip(ParameterEnsemble::transStatus::NUM);
				constraints.add_runs(iter, stack_dp, obs, run_mgr_ptr, true);
				if (iter > 0)
				{
					//these members were run in an earlier generation, so record their own
					//(unshifted) outputs for the sharing
					vector<string> onames = op_unshifted.get_var_names();
					Observations sim;
					Eigen::VectorXd vec;
					for (auto& p : picked)
					{
						vec = op_unshifted.get_real_vector(p);
						sim.update_without_clear(onames, vec);
						constraints.set_stack_member_sim(p, sim, obs_obj_names);
					}
				}
			}
		}
		 
		else
		{
			throw_moea_error("internal error: trying to call unsupported chancePoints type");
		}

	}
}

/**
 * @brief read opt_num_chance_points: either a single number, used for every generation, or the
 * name of a file with two columns, generation and the number of members to run the stack at.
 */
void MOEA::initialize_num_chance_points()
{
	num_chance_points_schedule.clear();
	string arg = pest_scenario.get_pestpp_options().get_opt_num_chance_points();
	if (arg.size() == 0)
		return;
	stringstream ss;
	int gen, num;
	if (arg.find_first_not_of("+-0123456789") == string::npos)
	{
		try
		{
			num = stoi(arg);
		}
		catch (...)
		{
			throw_moea_error("error casting 'opt_num_chance_points' value '" + arg + "' to an integer");
		}
		if (num < 0)
			throw_moea_error("'opt_num_chance_points' can't be negative");
		num_chance_points_schedule[0] = num;
		ss << "'opt_num_chance_points' = " << num << " for every generation";
		message(1, ss.str());
		return;
	}
	ifstream in(arg);
	if (!in.good())
		throw_moea_error("error opening 'opt_num_chance_points' file '" + arg + "'");
	message(1, "reading 'opt_num_chance_points' from file '" + arg + "'");
	string line;
	vector<string> tokens;
	int lcount = 0;
	while (getline(in, line))
	{
		lcount++;
		tokens.clear();
		pest_utils::tokenize(pest_utils::strip_cp(line), tokens, "\t ,");
		if ((tokens.size() == 0) || (tokens[0].substr(0, 1) == "#"))
			continue;
		ss.str("");
		ss << "'opt_num_chance_points' file '" << arg << "' line " << lcount << ": ";
		if (tokens.size() < 2)
			throw_moea_error(ss.str() + "needs two entries, generation and number of members");
		try
		{
			gen = stoi(tokens[0]);
			num = stoi(tokens[1]);
		}
		catch (...)
		{
			throw_moea_error(ss.str() + "error casting '" + tokens[0] + "' and '" + tokens[1] + "' to integers");
		}
		if ((gen < 0) || (num < 0))
			throw_moea_error(ss.str() + "generation and number of members can't be negative");
		num_chance_points_schedule[gen] = num;
	}
	in.close();
	if (num_chance_points_schedule.size() == 0)
		throw_moea_error("no entries found in 'opt_num_chance_points' file '" + arg + "'");
	ss.str("");
	ss << "'opt_num_chance_points' (generation:number of members, a generation that isn't listed uses the last one listed before it):";
	for (auto& item : num_chance_points_schedule)
		ss << " " << item.first << ":" << item.second;
	message(1, ss.str());
}

/**
 * @brief the number of members to run the stack at in a generation: the opt_num_chance_points
 * entry for the last listed generation at or before this one. 0 means it isn't set.
 */
int MOEA::get_num_chance_points(int gen)
{
	int num = 0;
	for (auto& item : num_chance_points_schedule)
	{
		if (item.first > gen)
			break;
		num = item.second;
	}
	return num;
}

/**
 * @brief pick members that fill the dec var space, for the first stack evaluation with
 * opt_chance_points = pareto.
 *
 * the first pick is the member nearest the mean of the population. each later pick is the member
 * farthest from the ones already picked. distance is in numeric dec var space with each dec var
 * scaled by its bound range, and the risk dec var is left out - the same as the stack sharing.
 */
vector<string> MOEA::get_space_filling_members(ParameterEnsemble& _dp, int num_members)
{
	vector<string> rnames = _dp.get_real_names();
	int nreal = rnames.size();
	num_members = min(max(num_members, 1), nreal);
	vector<string> dvnames = dv_names;
	vector<string>::iterator rit = find(dvnames.begin(), dvnames.end(), RISK_NAME);
	if (rit != dvnames.end())
		dvnames.erase(rit);
	ParameterEnsemble pe_num(_dp);
	pe_num.transform_ip(ParameterEnsemble::transStatus::NUM);
	Eigen::MatrixXd mat = pe_num.get_eigen(rnames, dvnames);
	ParameterInfo pinfo = pest_scenario.get_ctl_parameter_info();
	vector<string> all_par_names = pest_scenario.get_ctl_ordered_par_names();
	Parameters lbnd = pinfo.get_low_bnd(all_par_names);
	Parameters ubnd = pinfo.get_up_bnd(all_par_names);
	pest_scenario.get_base_par_tran_seq().ctl2numeric_ip(lbnd);
	pest_scenario.get_base_par_tran_seq().ctl2numeric_ip(ubnd);
	for (int k = 0; k < dvnames.size(); k++)
	{
		double r = abs(ubnd.get_rec(dvnames[k]) - lbnd.get_rec(dvnames[k]));
		if (r > 0.0)
			mat.col(k) /= r;
		else
			mat.col(k).setZero();
	}
	Eigen::RowVectorXd mean = mat.colwise().mean();
	vector<double> min_dist(nreal);
	int idx = 0;
	for (int i = 0; i < nreal; i++)
	{
		min_dist[i] = (mat.row(i) - mean).squaredNorm();
		if (min_dist[i] < min_dist[idx])
			idx = i;
	}
	vector<int> picked_idx;
	picked_idx.push_back(idx);
	for (int i = 0; i < nreal; i++)
		min_dist[i] = (mat.row(i) - mat.row(idx)).squaredNorm();
	while (picked_idx.size() < num_members)
	{
		idx = 0;
		for (int i = 0; i < nreal; i++)
			if (min_dist[i] > min_dist[idx])
				idx = i;
		picked_idx.push_back(idx);
		for (int i = 0; i < nreal; i++)
			min_dist[i] = min(min_dist[i], (mat.row(i) - mat.row(idx)).squaredNorm());
	}
	vector<string> picked;
	for (auto i : picked_idx)
		picked.push_back(rnames[i]);
	return picked;
}

/**
 * @brief pick the members of the current population that get a stack, for opt_chance_points =
 * pareto after the first generation.
 *
 * members are taken in the order of the pareto sort (feasible and nondominated first, most
 * isolated first within a front, so the ends of the front come first), skipping members that
 * already have a stack, until there are num_members of them.
 */
vector<string> MOEA::get_pareto_chance_members(int num_members)
{
	num_members = max(num_members, 1);
	vector<string> stacked = constraints.get_stacked_member_names();
	set<string> sstacked(stacked.begin(), stacked.end());
	DomPair dompair = objectives.get_nsga2_pareto_dominance(-999, op, dp, &constraints, prob_pareto, false);
	vector<string> ordered = dompair.first;
	ordered.insert(ordered.end(), dompair.second.begin(), dompair.second.end());
	vector<string> picked;
	for (auto& name : ordered)
	{
		if (picked.size() >= num_members)
			break;
		if (sstacked.find(name) == sstacked.end())
			picked.push_back(name);
	}
	return picked;
}

/**
 * @brief Run population.
 *
 * @param _dp Description.
 * @param _op Description.
 * @param allow_chance Description.
 *
 * @return Description.
 */
/**
 * @brief Queue a population (plus any chance runs) with the run manager.
 *
 * First half of run_population(). Paired with process_population(); a caller that wants to
 * watch or cancel runs mid-generation drives the run manager itself in between.
 */
map<string, int> MOEA::queue_population(ParameterEnsemble& _dp, bool allow_chance)
{
	run_mgr_ptr->reinitialize();
	//queue up any chance related runs
	if (allow_chance)
		queue_chance_runs(_dp);

	message(1, "running population of size ", _dp.shape().first);
	stringstream ss;
	ss << "queuing " << _dp.shape().first << " runs";
	performance_log->log_event(ss.str());
	//run_mgr_ptr->reinitialize();
	map<string, int> real_run_ids;
	try
	{
		real_run_ids = _dp.add_runs(run_mgr_ptr);
	}
	catch (const exception& e)
	{
		stringstream ss;
		ss << "run_ensemble() error queueing runs: " << e.what();
		throw_moea_error(ss.str());
	}
	catch (...)
	{
		throw_moea_error(string("run_ensemble() error queueing runs"));
	}
	return real_run_ids;
}

/**
 * @brief Collect a queued population's runs into _op, returning the failed indices.
 */

vector<string> MOEA::get_violating_members(ObservationEnsemble& _op)
{
	vector<string> out;
	if (violation_obs.size() == 0)
		return out;
	vector<string> vnames = _op.get_var_names();
	vector<string> rnames = _op.get_real_names();
	Eigen::MatrixXd m = *_op.get_eigen_ptr();
	for (int i = 0; i < (int)rnames.size(); i++)
	{
		Observations sim;
		for (int j = 0; j < (int)vnames.size(); j++)
			sim.insert(vnames[j], m(i, j));
		// empty valid-name set: every value in a processed run is real. The same call judges a
		// PARTIAL read during preemption by passing the names actually read.
		if (viol_detector.is_violating(sim, set<string>(), violation_obs))
			out.push_back(rnames[i]);
	}
	return out;
}

void MOEA::drop_violating_members(ParameterEnsemble& _dp, ObservationEnsemble& _op)
{
	if (violation_obs.size() == 0)
		return;
	vector<string> viol = get_violating_members(_op);
	if (viol.size() == 0)
		return;
	stringstream ss;
	// 'base' is spared, exactly as EnsembleMethod::drop_bad_reals() spares it: it is the
	// control-file member and dropping it would remove the run the user asked for
	vector<string> drop;
	for (auto& v : viol)
	{
		if (v == BASE_REAL_NAME)
			message(2, "not dropping 'base' even though it meets 'drop_violations' conditions");
		else
			drop.push_back(v);
	}
	if (drop.size() == 0)
		return;
	// A HARD drop, like ies/da: the members go, and if that leaves too small a population the
	// run stops. Declining to drop would be worse in two ways - it silently carries on with
	// members the user declared worthless, and it makes mid-run preemption unsound, because a
	// cancelled run can never be un-cancelled to restore a population the floor would have
	// saved. Same rule everywhere means screening can only change wall-clock, never results.
	ss.str("");
	ss << drop.size() << " members meet 'drop_violations' conditions and are being dropped";
	message(1, ss.str());
	_dp.drop_rows(drop);
	_op.drop_rows(drop);

	if (_op.shape().first < error_min_members)
	{
		ss.str("");
		ss << "population size " << _op.shape().first << " after dropping "
		   << drop.size() << " 'drop_violations' members is below the minimum of "
		   << error_min_members << " - check the nominated observations and their inequality "
		   << "groups";
		message(0, ss.str());
		throw_moea_error(ss.str());
	}
}

vector<int> MOEA::process_population(ParameterEnsemble& _dp, ObservationEnsemble& _op, bool allow_chance, map<string, int>& real_run_ids)
{
	stringstream ss;
	performance_log->log_event("processing runs");
	
	vector<int> failed_real_indices;
	vector<int> abandoned_real_indices;
	try
	{
		failed_real_indices = _op.update_from_runs(real_run_ids, run_mgr_ptr,
			_dp.get_real_names(), &abandoned_real_indices);
	}
	catch (const exception& e)
	{
		stringstream ss;
		ss << "error processing runs: " << e.what();
		throw_moea_error(ss.str());
	}
	catch (...)
	{
		throw_moea_error(string("error processing runs"));
	}
	//for testing
	if (pest_scenario.get_pestpp_options().get_ies_debug_fail_subset())
		failed_real_indices.push_back(0);

	if (failed_real_indices.size() > 0)
	{
		// Abandoned and failed are both dropped and are reported SEPARATELY. A member the
		// screener gave up on did what it was asked to; calling it a failure sends whoever
		// reads this hunting a model problem that does not exist.
		set<int> abandoned(abandoned_real_indices.begin(), abandoned_real_indices.end());
		vector<string> par_real_names = _dp.get_real_names();
		vector<string> obs_real_names = _op.get_real_names();
		stringstream fss, ass;
		int n_failed = 0;
		for (auto& i : failed_real_indices)
		{
			if (abandoned.find(i) != abandoned.end())
				ass << par_real_names[i] << ":" << obs_real_names[i] << ',';
			else
			{
				fss << par_real_names[i] << ":" << obs_real_names[i] << ',';
				n_failed++;
			}
		}
		if (n_failed > 0)
		{
			stringstream ss;
			ss << "the following par:obs realization runs failed: " << fss.str();
			performance_log->log_event(ss.str());
			message(1, "failed realizations: ", n_failed);
			string s = ss.str();
			message(1, s);
		}
		if (abandoned.size() > 0)
		{
			stringstream ss;
			ss << "the following " << abandoned.size() << " par:obs realization runs were "
			   << "abandoned mid-run for violating a nominated observation - these are NOT "
			   << "model failures: " << ass.str();
			performance_log->log_event(ss.str());
			string s = ss.str();
			message(1, s);
		}
		performance_log->log_event("dropping failed and abandoned realizations");
		_dp.drop_rows(failed_real_indices);
		_op.drop_rows(failed_real_indices);
	}

	// beside the failed-run drop, so every population evaluation is covered - the initial one
	// and each generation - rather than only the generation path
	drop_violating_members(_dp, _op);

	//do this here in case something is wrong, we know sooner than later
	if (allow_chance)
	{
		constraints.process_runs(run_mgr_ptr, iter);
		constraints.update_chance_offsets();
	}
	return failed_real_indices;
}

/**
 * @brief Queue, run and process a population - the in-tree composition.
 */
vector<int> MOEA::run_population(ParameterEnsemble& _dp, ObservationEnsemble& _op, bool allow_chance)
{
	map<string, int> real_run_ids = queue_population(_dp, allow_chance);
	performance_log->log_event("making runs");
	try
	{
		drive_run_batch(run_mgr_ptr);
	}
	catch (const exception& e)
	{
		stringstream ss;
		ss << "error running population: " << e.what();
		throw_moea_error(ss.str());
	}
	catch (...)
	{
		throw_moea_error(string("error running ensemble"));
	}
	return process_population(_dp, _op, allow_chance, real_run_ids);
}

/**
 * @brief Get chance shifted op.
 *
 * @param _dp Description.
 * @param _op Description.
 * @param opt_member Description.
 *
 * @return Description.
 */
ObservationEnsemble MOEA::get_chance_shifted_op(ParameterEnsemble& _dp, ObservationEnsemble& _op, string& opt_member)
{
	if (get_risk_obj())
		return constraints.get_chance_shifted_constraints(_dp, _op, iter, RISK_NAME, opt_member, obs_obj_names);
	else
		return constraints.get_chance_shifted_constraints(_dp, _op, iter, string(), opt_member, obs_obj_names);
}

/**
 * @brief Finalize.
 */
void MOEA::finalize()
{
	archive_stack_eval();
}

/**
 * @brief mou_archive_stack_eval: after the last generation, run the stack at every archive member
 * that doesn't have one already, shift every archive member with its own stack and re-sort the
 * archive.  members that are no longer feasible or nondominated drop out.
 */
void MOEA::archive_stack_eval()
{
	if (!pest_scenario.get_pestpp_options().get_mou_archive_stack_eval())
		return;
	stringstream ss;
	if ((!constraints.get_use_chance()) || (constraints.get_use_fosm()))
	{
		message(1, "'mou_archive_stack_eval' needs stack-based chance constraints, skipping");
		return;
	}
	if (dp_archive.shape().first == 0)
	{
		message(1, "'mou_archive_stack_eval': the archive is empty, skipping");
		return;
	}
	vector<string> anames = dp_archive.get_real_names();
	//only the stacks of archive members are of use now, and a stack that has been run isn't run again
	constraints.keep_only_member_stacks(set<string>(anames.begin(), anames.end()));
	vector<string> stacked = constraints.get_stacked_member_names();
	set<string> sstacked(stacked.begin(), stacked.end());
	vector<string> need;
	for (auto& name : anames)
		if (sstacked.find(name) == sstacked.end())
			need.push_back(name);
	ss.str("");
	ss << "'mou_archive_stack_eval': archive has " << anames.size() << " members, " << stacked.size()
		<< " already have a stack, running the stack at the other " << need.size();
	message(0, ss.str());

	run_mgr_ptr->reinitialize();
	Observations obs = pest_scenario.get_ctl_observations();
	if (need.size() > 0)
	{
		ParameterEnsemble stack_dp = dp_archive;
		stack_dp.keep_rows(need);
		stack_dp.transform_ip(ParameterEnsemble::transStatus::NUM);
		constraints.add_runs(iter, stack_dp, obs, run_mgr_ptr, true);
	}
	//the archive members' own runs are made again: the archive only holds shifted values
	ParameterEnsemble adp = dp_archive;
	ObservationEnsemble aop(&pest_scenario, &rand_gen);
	aop.reserve(adp.get_real_names(), op_archive.get_var_names());
	map<string, int> real_run_ids;
	try
	{
		real_run_ids = adp.add_runs(run_mgr_ptr);
		drive_run_batch(run_mgr_ptr);
	}
	catch (const exception& e)
	{
		ss.str("");
		ss << "'mou_archive_stack_eval' error running the archive: " << e.what();
		throw_moea_error(ss.str());
	}
	vector<int> failed = aop.update_from_runs(real_run_ids, run_mgr_ptr, adp.get_real_names());
	if (failed.size() > 0)
	{
		message(1, "'mou_archive_stack_eval': dropping failed archive members: ", (int)failed.size());
		adp.drop_rows(failed);
		aop.drop_rows(failed);
	}
	if (need.size() > 0)
	{
		constraints.process_runs(run_mgr_ptr, iter);
		constraints.update_chance_offsets();
	}
	//a member whose stack didnt survive (too few stack runs came back) cant be checked
	stacked = constraints.get_stacked_member_names();
	sstacked = set<string>(stacked.begin(), stacked.end());
	vector<string> keep;
	for (auto& name : adp.get_real_names())
		if (sstacked.find(name) != sstacked.end())
			keep.push_back(name);
	if (keep.size() < adp.shape().first)
	{
		message(1, "'mou_archive_stack_eval': dropping archive members without a usable stack: ", (int)(adp.shape().first - keep.size()));
		adp.keep_rows(keep);
		aop.keep_rows(keep);
	}
	if (adp.shape().first == 0)
	{
		message(0, "'mou_archive_stack_eval': no archive members could be checked, the archive is left as it was");
		return;
	}
	string opt_member;
	ObservationEnsemble aop_shifted = get_chance_shifted_op(adp, aop, opt_member);
	int nbefore = anames.size();
	DomPair dompair = objectives.get_nsga2_pareto_dominance(iter, aop_shifted, adp, &constraints, prob_pareto, true, ARC_SUM_TAG);
	adp.keep_rows(dompair.first);
	aop_shifted.keep_rows(dompair.first);
	dp_archive = adp;
	op_archive = aop_shifted;
	ss.str("");
	ss << "'mou_archive_stack_eval': " << dp_archive.shape().first << " of " << nbefore
		<< " archive members remain after each was shifted with its own stack";
	message(0, ss.str());
	objectives.get_nsga2_pareto_dominance(iter, op_archive, dp_archive, &constraints, prob_pareto, true, ARC_TRIM_SUM_TAG);
	dp_archive.reset_org_real_names();
	op_archive.reset_org_real_names();
	save_populations(dp_archive, op_archive, "archive", true);
}

/**
 * @brief Initialize.
 */
/**
 * @brief First half of initialize(): everything up to the initial population evaluation.
 *
 * Returns how many runs the caller must service, or 0 when the population needs no evaluating
 * (a restart file supplied the results). Paired with initialize_finish(); the caller drives the
 * run manager in between, which is the only point at which the drawn initial population can be
 * REPLACED with one of the caller's own.
 *
 * Splitting here rather than anywhere else because this is the single batch that decides what
 * the search starts from. The other two evaluations in this function - the control-file values
 * and the mean values - are one-off diagnostics on noptmax<=0 paths and stay atomic.
 */
int MOEA::initialize_prepare()
{
	//robust optimization and chance constraints are neighbouring approaches to optimization
	//under uncertainty, and they consume the same stack - but they are not composable. A
	//robust run pairs each member with ONE realization and shifts nothing; a chance run
	//evaluates against the whole stack and shifts by a risk quantile. Asking for both leaves
	//opt_risk silently ignored, which is the trap retiring sqp_risk removed.
	use_robust = pest_scenario.get_pestpp_options().get_opt_use_robust();
	if (use_robust && (pest_scenario.get_pestpp_options().get_opt_risk() != 0.5))
		throw_moea_error("++opt_use_robust and ++opt_risk are mutually exclusive: robust "
			"optimization evaluates each member against its own paired parameter realization "
			"and does no risk shifting, so opt_risk would have no effect. Use one or the "
			"other - opt_risk for chance constraints, opt_use_robust for robust optimization.");

	// same nomination the ies/da tools use - a 'drop_violations' column in the external
	// observation file - read straight from the scenario so it cannot depend on the
	// construction order of anything else
	violation_obs = ViolationDetector::read_nominated(pest_scenario);
	viol_detector = ViolationDetector(&pest_scenario);
	string partial_warn = ViolationDetector::check_partial_obs_config(pest_scenario);
	if (partial_warn.size() > 0)
		message(0, partial_warn);

    // Two independent things. The interval says how often to ASK agents what they have so far,
    // and stands on its own: partial results are what the rmr reports as progress and what the
    // api hands back, with or without anything to judge them against. The screener is the
    // judging half, and only exists when 'drop_violations' observations were nominated - it is
    // the same violation test the process-time drop uses, so a run abandoned mid-flight is one
    // that would have been dropped on arrival anyway.
    double _poll_min = pest_scenario.get_pestpp_options().get_request_partial_obs_interval();
    if (_poll_min > 0.0)
    {
        run_mgr_ptr->set_partial_request_interval(_poll_min * 60.0);
        stringstream _pss;
        _pss << "asking agents for partial results every " << _poll_min << " minute(s)";
        if (violation_obs.size() == 0)
            _pss << " (reporting only - no 'drop_violations' observations are nominated, so "
                 << "no run will be abandoned)";
        message(1, _pss.str());
    }
    if (violation_obs.size() > 0)
    {
        run_mgr_ptr->set_run_screener(
            [this](int run_id, Observations& sim, const set<string>& valid) -> RunVerdict
            {
                return viol_detector.is_violating(sim, valid, violation_obs)
                    ? RunVerdict::ABANDON : RunVerdict::KEEP;
            });
        message(1, "runs that already violate a nominated observation will be abandoned");
    }

	if (violation_obs.size() > 0)
	{
		stringstream vss;
		vss << violation_obs.size() << " 'drop_violations' observations detected, see rec file "
		    << "for listing";
		message(1, vss.str());
		ofstream& vf_rec = file_manager.rec_ofstream();
		vf_rec << endl << "The following observations are being used as 'drop_violations' "
		       << "constraints:" << endl;
		for (auto& o : violation_obs)
			vf_rec << o << endl;
	}
	stringstream ss;
	ofstream& frec = file_manager.rec_ofstream();
	message(0, "initializing MOEA process");
	
	pp_args = pest_scenario.get_pestpp_options().get_passed_args();

	act_obs_names = pest_scenario.get_ctl_ordered_nz_obs_names();
	act_par_names = pest_scenario.get_ctl_ordered_adj_par_names();

	//define these here to make sure the iter loop later behaves
	iter = 0;
	restart_iter_offset = 0;
	member_count = 0;

	warn_min_members = 20;
	// 4 is fine. It was briefly raised to 5 on the theory that the generators could not make
	// progress at exactly 4 - a population of 4 hung pestpp-mou on CI for 82 minutes. The hang
	// was real but the diagnosis was not: it was selection() failing to terminate, because its
	// retry `continue`s jumped over the tries++ that was supposed to bound them, and because
	// tournament mating can only ever supply n-1 distinct members. Both are fixed in
	// selection(), and a population of 4 now runs to completion.
	//
	// The measurement that suggested otherwise was taken against a stale binary - `make
	// pestpp-mou` builds and links but does not run local_install, so bin/ still held the
	// previous day's executable. Raising this threshold cost henry_test, which legitimately
	// collapses to 4 members and was then refused outright.
	error_min_members = 4;

	initialize_population_schedule();

	//set some defaults
	PestppOptions* ppo = pest_scenario.get_pestpp_options_ptr();

	// get_envtype() validates the option; only the prob_pareto side-effects on `objectives`
	// and the init messages live here
	string env = ppo->get_mou_env_selector();
	get_envtype();
	if (env == "NSGA")
	{
		prob_pareto = false;
		objectives.set_prob_pareto(prob_pareto);
		message(1, "using 'nsga2' env selector");
	}
	else if (env == "NSGA_PPD")
	{
		prob_pareto = true;
		objectives.set_ppd_beta();
		objectives.set_prob_pareto(prob_pareto);
		message(1, "using 'nsga2_ppd' env selector");
	}
	else
	{
		// objectives has to be told too, the same as for nsga - otherwise its flag is never set
		prob_pareto = false;
		objectives.set_prob_pareto(prob_pareto);
		message(1, "using 'spea2' env selector");
	}

	if (get_mattype() == MouMateType::RANDOM)
		message(1, "using random mating pool selector");
	else
		message(1, "using binary tournament mating pool selector");

	int save_every = ppo->get_mou_save_population_every();   // local, just for the init message
	if (save_every <= 0)
	{
		message(1, "'mou_save_population_every' less than/equal to zero, not saving generation-specific populations (and archives)");
	}
	else
	{
		message(1, "saving generation specific populations and archives every nth generation", save_every);
	}


	//reset the par bound PI augmentation since that option is just for simplex
	ppo->set_opt_include_bnd_pi(false);

	//process dec var args
	vector<string> dec_var_groups = ppo->get_opt_dec_var_groups();
	if (dec_var_groups.size() != 0)
	{
		//first make sure all the groups are actually listed in the control file
		vector<string> missing;
		vector<string> pst_groups = pest_scenario.get_ctl_ordered_par_group_names();
		vector<string>::iterator end = pst_groups.end();
		vector<string>::iterator start = pst_groups.begin();
		for (auto grp : dec_var_groups)
			if (find(start, end, grp) == end)
				missing.push_back(grp);
		if (missing.size() > 0)
		{
			ss.str("");
			ss << "the following ++opt_dec_var_groups were not found: ";
			for (auto m : missing)
				ss << m << ",";
			throw_moea_error(ss.str());
		}


		//find the parameter in the dec var groups
		ParameterGroupInfo pinfo = pest_scenario.get_base_group_info();
		string group;
		end = dec_var_groups.end();
		start = dec_var_groups.begin();
		for (auto& par_name : pest_scenario.get_ctl_ordered_adj_par_names())
		{
			group = pinfo.get_group_name(par_name);
			if (find(start, end, group) != end)
			{
				dv_names.push_back(par_name);

			}
		}

		if (dv_names.size() == 0)
		{
			ss.str("");
			ss << "no adjustable decision variables found in supplied dec var groups : ";
			for (auto g : dec_var_groups)
			{
				ss << g << ",";
			}
			throw_moea_error(ss.str());
		}
		ss.str("");
		ss << "'opt_dec_var_groups' passed, using " << dv_names.size() << " adjustable parameters as decision variables";
		message(2, ss.str());
		ofstream& frec = file_manager.rec_ofstream();
		frec << "decision variables:" << endl;
		int icol = 0;
		for (auto dv_name : dv_names)
		{
			frec << dv_name << " ";
			icol++;
			if (icol == 10)
			{
				frec << endl;
				icol = 0;
			}
		}
		frec << endl;
	}
	//otherwise, just use all adjustable parameters as dec vars
	else
	{
		message(2, "using all adjustable parameters as decision variables: ", act_par_names.size());
		dv_names = act_par_names;
	}


	message(1, "number of decision variables: ", dv_names.size());
	message(1, "max run fail: ", ppo->get_max_run_fail());


	//some risk-based stuff here
	string chance_points = ppo->get_opt_chance_points();
	if (chance_points == "ALL")
	{
		//evaluate the chance constraints at every individual, very costly, but most robust
		chancepoints = chancePoints::ALL;
		initialize_num_chance_points();
		if (num_chance_points_schedule.size() > 0)
			message(1, "'opt_chance_points' = ALL, evaluating chance at the number of population members in 'opt_num_chance_points'");
		else
			message(1, "'opt_chance_points' = ALL, evaluating chance at all population members");
	}
	
	else if (chance_points == "SINGLE")
	{
		//evaluate the chance constraints only at the population member nearest the optimal tradeoff.
		//much cheaper, but assumes linear coupling
		chancepoints = chancePoints::SINGLE;
		message(1, "'opt_chance_points' = SINGLE, evaluating chance at representative point");
		if (ppo->get_mou_cumulative_stack())
			message(1, "'mou_cumulative_stack' is not used with 'opt_chance_points' = SINGLE, ignoring");
	}
	else if (chance_points == "PARETO")
	{
		//evaluate the chance constraints at a few members along the pareto front, everyone else shares
		chancepoints = chancePoints::PARETO;
		initialize_num_chance_points();
		if (num_chance_points_schedule.size() > 0)
			message(1, "'opt_chance_points' = PARETO, evaluating chance at up to the number of population members in 'opt_num_chance_points'");
		else
			message(1, "'opt_chance_points' = PARETO, evaluating chance at up to 5 population members");
	}
	else
	{
		ss.str("");
		ss << "unrecognized 'opt_chance_points' value :" << chance_points << ", should be 'all', 'single' or 'pareto'";
		throw_moea_error(ss.str());
	}


	//process objectives
	Constraints::ConstraintSense gt = Constraints::ConstraintSense::greater_than, lt = Constraints::ConstraintSense::less_than;
	pair<Constraints::ConstraintSense, string> sense;
	map<string, string> obj_sense_map;
	vector<string> onames = pest_scenario.get_ctl_ordered_nz_obs_names();
	vector<string> passed_obj_names = ppo->get_mou_objectives();

	//for PPD, find the standard deviation observation of an obs objective: <obj>_SD, or the
	//obs named in the objective's link_to column.  it has to be zero weighted - it is an
	//output that describes the objective, not something to fit or a constraint/objective
	vector<string> all_onames = pest_scenario.get_ctl_ordered_obs_names();
	set<string> all_oset(all_onames.begin(), all_onames.end());
	map<string, string> obslink = pest_scenario.get_ext_file_string_map("observation data external", "link_to");
	auto add_ppd_sd_obs = [&](const string& obj_name, vector<string>& sd_names)
	{
		string sdobs = obj_name + "_SD";
		if (all_oset.find(sdobs) == all_oset.end())
		{
			bool found = false;
			if (auto link_it = obslink.find(obj_name); link_it != obslink.end())
			{
				sdobs = link_it->second;
				found = all_oset.find(sdobs) != all_oset.end();
			}
			if (!found)
			{
				ss.str("");
				ss << "PPD is active but objective '" << obj_name
					<< "' needs the corresponding standard deviation observation: '" << sdobs << "'";
				throw_moea_error(ss.str());
			}
		}
		if (pest_scenario.get_observation_info_ptr()->get_weight(sdobs) != 0.0)
		{
			ss.str("");
			ss << "PPD standard deviation observation '" << sdobs << "' for objective '" << obj_name
				<< "' has a nonzero weight - standard deviation observations must have zero weight";
			throw_moea_error(ss.str());
		}
		if (ppd_obj_to_sd.find(obj_name) != ppd_obj_to_sd.end())
		{
			ss.str("");
			ss << "objective '" << obj_name << "' already in ppd_obj_to_sd map";
			throw_moea_error(ss.str());
		}
		message(1, "found PPD standard deviation observation: '" + sdobs + "' for objective: '" + obj_name + "'");
		sd_names.push_back(sdobs);
		ppd_obj_to_sd[obj_name] = sdobs;
	};
	//prior info objectives have no uncertainty, so no sd observation is needed: the dominance
	//sort takes their sd as zero (see get_obj_sd())
	auto report_ppd_pi_obj = [&](const string& obj_name)
	{
		message(1, "PPD: prior information objective '" + obj_name + "' has no uncertainty, its standard deviation is taken as zero");
	};

	if (passed_obj_names.size() == 0)
	{
		for (auto oname : onames)
		{
			sense = Constraints::get_sense_from_group_name(pest_scenario.get_ctl_observation_info().get_group(oname));
			if (sense.first == gt)
			{
				obs_obj_names.push_back(oname);
				obj_sense_map[oname] = "maximize";
				obj_dir_mult[oname] = -1.0;
			}
			else if (sense.first == lt)
			{
				obs_obj_names.push_back(oname);
				obj_sense_map[oname] = "minimize";
				obj_dir_mult[oname] = 1.0;
			}

		}

		onames = pest_scenario.get_ctl_ordered_pi_names();
		for (auto oname : onames)
		{
			if (pest_scenario.get_prior_info().get_pi_rec(oname).get_weight() == 0.0)
				continue;
			sense = Constraints::get_sense_from_group_name(pest_scenario.get_prior_info().get_pi_rec(oname).get_group());
			if (sense.first == gt)
			{
				pi_obj_names.push_back(oname);
				obj_sense_map[oname] = "maximize";
				obj_dir_mult[oname] = -1.0;
			}
			else if (sense.first == lt)
			{
				pi_obj_names.push_back(oname);
				obj_sense_map[oname] = "minimize";
				obj_dir_mult[oname] = 1.0;
			}
		}

		message(1, "'mou_objectives' not passed, using all nonzero weighted obs and prior info eqs that use the proper obs group naming convention");
		//the sd observations are zero weighted, so they are never picked up as objectives above
		if (prob_pareto)
		{
			for (auto& oname : obs_obj_names)
				add_ppd_sd_obs(oname, obs_obj_sd_names);
			for (auto& oname : pi_obj_names)
				report_ppd_pi_obj(oname);
		}
	}
	else
	{
		vector<string> onames = pest_scenario.get_ctl_ordered_nz_obs_names();
		set<string> oset(onames.begin(), onames.end());
		onames = pest_scenario.get_ctl_ordered_pi_names();
		set<string> pinames(onames.begin(), onames.end());
		onames.clear();
		vector<string> missing,keep_obs, keep_pi,err_sense,keep_obs_sd, keep_pi_sd, zero_obs, zero_pi;
		for (auto obj_name : passed_obj_names)
		{
			//a zero weighted obs or prior info eq can't be an objective (when mou_objectives is
			//not passed, zero weighted ones are skipped).  oset only holds the nonzero weighted obs
			if ((oset.find(obj_name) == oset.end()) && (all_oset.find(obj_name) != all_oset.end()))
			{
				zero_obs.push_back(obj_name);
				continue;
			}
			if ((oset.find(obj_name) == oset.end()) && (pinames.find(obj_name) != pinames.end()) &&
				(pest_scenario.get_prior_info().get_pi_rec(obj_name).get_weight() == 0.0))
			{
				zero_pi.push_back(obj_name);
				continue;
			}
			if ((oset.find(obj_name) == oset.end()) && (pinames.find(obj_name) == pinames.end()))
				missing.push_back(obj_name);
			else if (oset.find(obj_name) != oset.end())
			{
				sense = Constraints::get_sense_from_group_name(pest_scenario.get_ctl_observation_info().get_group(obj_name));
				if ((sense.first != gt) && (sense.first != lt))
					err_sense.push_back(obj_name);
				else
				{
					if (sense.first == gt)
					{
						keep_obs.push_back(obj_name);
						obj_sense_map[obj_name] = "maximize";
						obj_dir_mult[obj_name] = -1.0;
					}
					else if (sense.first == lt)
					{
						keep_obs.push_back(obj_name);
						obj_sense_map[obj_name] = "minimize";
						obj_dir_mult[obj_name] = 1.0;
					}
					obs_obj_names.push_back(obj_name);
				}
				if (prob_pareto)
					add_ppd_sd_obs(obj_name, keep_obs_sd);
			}
			//else if (oset.find(obj_name+"_sd") != oset.end()) //find the corresponding sd observations
			//{
			//	keep_obs_sd.push_back(obj_name + "_sd");
			//}
			else
			{
				sense = Constraints::get_sense_from_group_name(pest_scenario.get_prior_info().get_pi_rec(obj_name).get_group());
				if ((sense.first != gt) && (sense.first != lt))
					err_sense.push_back(obj_name);
				else
				{
					if (sense.first == gt)
					{
						keep_pi.push_back(obj_name);
						obj_sense_map[obj_name] = "maximize";
						obj_dir_mult[obj_name] = -1.0;
					}
					else if (sense.first == lt)
					{
						keep_pi.push_back(obj_name);
						obj_sense_map[obj_name] = "minimize";
						obj_dir_mult[obj_name] = 1.0;
					}
					pi_obj_names.push_back(obj_name);
				}
				if (prob_pareto)
					report_ppd_pi_obj(obj_name);
			}
		}
		if (zero_obs.size() > 0)
		{
			ss.str("");
			ss << "the following 'mou_objectives' are zero weighted observations, which can't be objectives: ";
			for (auto& z : zero_obs)
				ss << z << ",";
			throw_moea_error(ss.str());
		}
		if (zero_pi.size() > 0)
		{
			ss.str("");
			ss << "the following 'mou_objectives' are zero weighted prior information equations, which can't be objectives: ";
			for (auto& z : zero_pi)
				ss << z << ",";
			throw_moea_error(ss.str());
		}
		if (err_sense.size() > 0)
		{
			ss.str("");
			ss << "the following non-zero weighted 'mou_objectives' do not have the correct obs group naming convention (needed to identify objective direction):";
			for (auto e : err_sense)
				ss << e << ";";
			throw_moea_error(ss.str());
		}
		if ((keep_obs.size() == 0) && (keep_pi.size() == 0))
		{
			throw_moea_error("none of the supplied observation and/or prior info 'mou_objectives' were found in the non-zero-weighted observations");
		}
		
		else if (missing.size() > 0)
		{
			ss.str("");
			ss << "the following mou_objectives were not found in the non-zero-weighted observations or prior info eqs: ";
			for (auto m : missing)
				ss << m << ",";
			//message(1, ss.str());
            throw_moea_error(ss.str());

		}
		obj_names = passed_obj_names;
		obs_obj_names = keep_obs;
		obs_obj_sd_names = keep_obs_sd;
		pi_obj_names = keep_pi;
		pi_obj_sd_names = keep_pi_sd;
	}
	
	if (obj_names.size() == 0)
	{
		obj_names = obs_obj_names;
		obj_names.insert(obj_names.end(), pi_obj_names.begin(), pi_obj_names.end());
	}

	ss.str("");
	ss << "...using the following observations as objectives: " << endl;
	for (auto name : obs_obj_names)
	{
		ss << setw(30) << name << "   " << obj_sense_map[name] << endl;
	}
	file_manager.rec_ofstream() << ss.str();
	cout << ss.str();

	if (pi_obj_names.size() > 0)
	{
		ss.str("");
		ss << "...using the following prior info eqs as objectives: " << endl;
		for (auto name : pi_obj_names)
		{
			ss << setw(30) << name << "   " << obj_sense_map[name] << endl;
		}
		file_manager.rec_ofstream() << ss.str();
		cout << ss.str();

	}
	
	if (get_risk_obj())
	{
		set<string> snames(act_par_names.begin(), act_par_names.end());
		if (snames.find(RISK_NAME) == snames.end())
			throw_moea_error("couldn't find '" + RISK_NAME + "' in adj par names for risk objective");
		if (find(dv_names.begin(), dv_names.end(), RISK_NAME) == dv_names.end())
		{
			//throw_moea_error(RISK_NAME + " not found in decision variable names");
			message(1, "adding '" + RISK_NAME + "' to decision variable names");
			dv_names.push_back(RISK_NAME);
		}
		if (find(pi_obj_names.begin(), pi_obj_names.end(), RISK_NAME) == pi_obj_names.end())
		{
			//throw_moea_error(RISK_NAME + " not found in prior information objective names");
			PriorInformation* pi_ptr = pest_scenario.get_prior_info_ptr();
			ParameterInfo par_info = pest_scenario.get_ctl_parameter_info();
			ss.str("");
			ss << RISK_NAME << " 1.0 * " << RISK_NAME << " = 0.5 1.0 greater_than";
			pi_ptr->AddRecord(pest_utils::upper_cp(ss.str()));
			message(1, "added prior information objective for '" + RISK_NAME + "': ", ss.str());
			pi_obj_names.push_back(RISK_NAME);
			obj_names.push_back(RISK_NAME);
			if (prob_pareto)
				report_ppd_pi_obj(RISK_NAME);
			obj_dir_mult[RISK_NAME] = -1;
		}
		ss.str("");
		ss << "'mou_risk_objective' is true, using " << RISK_NAME << " decision variable as risk in chance calcs";
		message(1, ss.str());

		//reset bounds of the risk parameter
		double b = pest_scenario.get_ctl_parameter_info().get_parameter_rec_ptr(RISK_NAME)->lbnd;
		pest_scenario.get_ctl_parameter_info_ptr_4_mod()->get_parameter_rec_ptr_4_mod(RISK_NAME)->lbnd = max(b,0.01);
		b = pest_scenario.get_ctl_parameter_info().get_parameter_rec_ptr(RISK_NAME)->ubnd;
		pest_scenario.get_ctl_parameter_info_ptr_4_mod()->get_parameter_rec_ptr_4_mod(RISK_NAME)->ubnd = min(b, 0.99);
		//set this just to make sure everything gets initialized right
		pest_scenario.get_pestpp_options_ptr()->set_opt_risk(0.95);


	}
	n_adaptive_dvs = 0;
	set<string> s_dv_names(dv_names.begin(), dv_names.end());
	if (s_dv_names.find(DE_F_NAME) != s_dv_names.end())
	{
		message(1, "self-adaptive diffevol 'F' value found, resetting bounds to min:0.5 max:1.0");
		double b = pest_scenario.get_ctl_parameter_info().get_parameter_rec_ptr(DE_F_NAME)->lbnd;
		pest_scenario.get_ctl_parameter_info_ptr_4_mod()->get_parameter_rec_ptr_4_mod(DE_F_NAME)->lbnd = max(b, 0.5);
		b = pest_scenario.get_ctl_parameter_info().get_parameter_rec_ptr(DE_F_NAME)->ubnd;
		pest_scenario.get_ctl_parameter_info_ptr_4_mod()->get_parameter_rec_ptr_4_mod(DE_F_NAME)->ubnd = min(b, 1.0);
		n_adaptive_dvs++;
	}

	if (s_dv_names.find(CR_NAME) != s_dv_names.end())
	{
		message(1, "self-adaptive crossover probability value found, resetting bounds to min:0.8, max:1.0");
		double b = pest_scenario.get_ctl_parameter_info().get_parameter_rec_ptr(CR_NAME)->lbnd;
		pest_scenario.get_ctl_parameter_info_ptr_4_mod()->get_parameter_rec_ptr_4_mod(CR_NAME)->lbnd = max(b, 0.8);
		b = pest_scenario.get_ctl_parameter_info().get_parameter_rec_ptr(CR_NAME)->ubnd;
		pest_scenario.get_ctl_parameter_info_ptr_4_mod()->get_parameter_rec_ptr_4_mod(CR_NAME)->ubnd = min(b, 1.0);
		n_adaptive_dvs++;
	}

	if (s_dv_names.find(MR_NAME) != s_dv_names.end())
	{
		message(1, "self-adaptive mutation probability value found, resetting bounds to min:0.01, max:0.3");
		double b = pest_scenario.get_ctl_parameter_info().get_parameter_rec_ptr(MR_NAME)->lbnd;
		pest_scenario.get_ctl_parameter_info_ptr_4_mod()->get_parameter_rec_ptr_4_mod(MR_NAME)->lbnd = max(b, 0.8);
		b = pest_scenario.get_ctl_parameter_info().get_parameter_rec_ptr(MR_NAME)->ubnd;
		pest_scenario.get_ctl_parameter_info_ptr_4_mod()->get_parameter_rec_ptr_4_mod(MR_NAME)->ubnd = min(b, 1.0);
		n_adaptive_dvs++;
	}
	constraints.initialize(dv_names, numeric_limits<double>::max());

	constraints.initial_report();

	if (pest_scenario.get_control_info().noptmax == 0)
	{
		message(0, "'noptmax'=0, running control file parameter values and quitting");

		Parameters pars = pest_scenario.get_ctl_parameters();
		const ParamTransformSeq& pts = pest_scenario.get_base_par_tran_seq();
		pts.ctl2numeric_ip(pars);
		ParameterEnsemble _pe(&pest_scenario, &rand_gen);
		_pe.reserve(vector<string>(), pest_scenario.get_ctl_ordered_adj_par_names());
		_pe.set_trans_status(ParameterEnsemble::transStatus::NUM);
		_pe.append(BASE_REAL_NAME, pars);
		string par_csv = file_manager.get_base_filename() + ".par.csv";
		//message(1, "saving parameter values to ", par_csv);
		//_pe.to_csv(par_csv);
		ParameterEnsemble pe_base = _pe;
		pe_base.reorder(vector<string>(), act_par_names);
		ObservationEnsemble _oe(&pest_scenario, &rand_gen);
		_oe.reserve(vector<string>(), pest_scenario.get_ctl_ordered_obs_names());
		_oe.append(BASE_REAL_NAME, pest_scenario.get_ctl_observations());
		ObservationEnsemble oe_base = _oe;
		oe_base.reorder(vector<string>(), act_obs_names);
		//initialize the phi handler
		Covariance parcov;
		parcov.from_parameter_bounds(pest_scenario, file_manager.rec_ofstream());
		L2PhiHandler ph(&pest_scenario, &file_manager, &oe_base, &pe_base, &parcov);
		if (ph.get_lt_obs_names().size() > 0)
		{
			message(1, "less_than inequality defined for observations: ", ph.get_lt_obs_names().size());
		}
		if (ph.get_gt_obs_names().size())
		{
			message(1, "greater_than inequality defined for observations: ", ph.get_gt_obs_names().size());
		}
		message(1, "running control file parameter values");

		vector<int> failed_idxs = run_population(_pe, _oe, false);
		if (failed_idxs.size() != 0)
		{
			message(0, "control file parameter value run failed...bummer");
			throw_moea_error(string("control file parameter value run failed"));
		}
		string obs_csv = file_manager.get_base_filename() + ".obs.csv";
		message(1, "saving results from control file parameter value run to ", obs_csv);
		_oe.to_csv(obs_csv);

		ph.update(_oe, _pe);
		message(0, "control file parameter phi report:");
		ph.report(true);
		ph.write(0, 1);
		save_real_par_rei(pest_scenario, _pe, _oe, output_file_writer, file_manager, -1, BASE_REAL_NAME);

		message(0, "control file parameter objective function summary: ");
		obj_func_report(_pe, _oe);

		vector<string> names = _oe.get_var_names();
		Observations obs(names, _oe.get_real_vector(BASE_REAL_NAME));
		names = _pe.get_var_names();
		pars.update(names, eigenvec_2_stlvec(_pe.get_real_vector(BASE_REAL_NAME)));
		
		constraints.mou_report(0, pars, obs, obs_obj_names, pi_obj_names, false);
		return 0;
	}
	
	int pop_size = pest_scenario.get_pestpp_options().get_mou_population_size();
	// the list itself is parsed live by get_gen_types() (which also validates); this is the
	// init report plus the one piece of genuine pso start-up state (curr_omega)
	for (auto gen_type : get_gen_types())
	{
		if (gen_type == MouGenType::DE)
			message(1, "using differential evolution generator");
		else if (gen_type == MouGenType::SBX)
			message(1, "using simulated binary cross over generator");
		else if (gen_type == MouGenType::PM)
			message(1, "using polynomial mutation generator");
		else if (gen_type == MouGenType::PSO)
		{
			message(1, "using particle swarm generator");
			curr_omega = pest_scenario.get_pestpp_options().get_mou_pso_inertia()[0];
		}
		else if (gen_type == MouGenType::SMP)
			message(1, "using simplex generator");
	}
	//TODO: report constraints being applied

	sanity_checks();

	file_manager.open_ofile_ext(lineage_tag);
	ofstream& lin = file_manager.get_ofstream(lineage_tag);
	lin << "child";
	for (int i = 0; i < MAX_LINEAGE_PARENTS; i++)
		lin << ",parent_" << (i + 1);
	lin << endl;

	if (use_robust)
	{
		initialize_unc_stack();
		//the record: which stack realization each member was evaluated against. Member names
		//are globally unique and the archive appends rather than renames, so this joins back
		//to any archived solution for the whole run.
		file_manager.open_ofile_ext(parreal_tag);
		ofstream& prl = file_manager.get_ofstream(parreal_tag);
		prl << "member,generation,par_real" << endl;
	}

	//initialize the constraints using ctl file pars and obs
	//throughout the process, we can update these pars and obs
	//to control where in dec var space the stack/fosm estimates are
	//calculated
	//effective_constraint_pars = pest_scenario.get_ctl_parameters();
	//effective_constraint_obs = pest_scenario.get_ctl_observations();
	

	//int num_members = pest_scenario.get_pestpp_options().get_mou_population_size();
	population_dv_file = ppo->get_mou_dv_population_file();
	population_obs_restart_file = ppo->get_mou_obs_population_restart_file();
	
	initialize_dv_population();

	//generation 0 needs pairing too, or the initial population - the one every later
	//generation descends from - would run with the uncertain parameters at their control
	//values, i.e. carrying no uncertainty at all. Done here rather than inside
	//initialize_dv_population() because a supplied mou_dv_population_file is READ there, and
	//reading calls set_fixed_names(), which clears the side channel this writes to.
	assign_par_reals(dp);

	initialize_obs_restart_population();
	
	try
	{
		dp.check_for_dups();
	}
	catch (const exception& e)
	{
		string message = e.what();
		throw_moea_error("error in dv population: " + message);
	}

	try
	{
		op.check_for_dups();
	}
	catch (const exception& e)
	{
		string message = e.what();
		throw_moea_error("error in obs population: " + message);
	}

	if (pest_scenario.get_control_info().noptmax == -2)
	{
		message(0, "'noptmax'=-2, running mean parameter/decision variable ensemble values and quitting");
		message(1, "calculating mean parameter values");
		
		Parameters pars;
		vector<double> mv = dp.get_mean_stl_var_vector();
		pars.update(dp.get_var_names(), dp.get_mean_stl_var_vector());
		const ParamTransformSeq& pts = dp.get_par_transform();

		ParameterEnsemble _pe(&pest_scenario, &rand_gen);
		_pe.reserve(vector<string>(), dp.get_var_names());
		_pe.set_trans_status(dp.get_trans_status());
		_pe.append("mean", pars);
		string par_csv = file_manager.get_base_filename() + ".mean.par.csv";
		message(1, "saving mean parameter/decision variable values to ", par_csv);
		_pe.to_csv(par_csv);
		ParameterEnsemble pe_base = _pe;
		pe_base.reorder(vector<string>(), act_par_names);
		ObservationEnsemble _oe(&pest_scenario, &rand_gen);
		_oe.reserve(vector<string>(), op.get_var_names());
		_oe.append("mean", pest_scenario.get_ctl_observations());
		ObservationEnsemble oe_base = _oe;
		oe_base.reorder(vector<string>(), act_obs_names);
		//initialize the phi handler
		Covariance parcov;
		parcov.from_parameter_bounds(pest_scenario, file_manager.rec_ofstream());

		L2PhiHandler ph(&pest_scenario, &file_manager, &oe_base, &pe_base, &parcov);
		if (ph.get_lt_obs_names().size() > 0)
		{
			message(1, "less_than inequality defined for observations: ", ph.get_lt_obs_names().size());
		}
		if (ph.get_gt_obs_names().size())
		{
			message(1, "greater_than inequality defined for observations: ", ph.get_gt_obs_names().size());
		}
		message(1, "running mean values");

		vector<int> failed_idxs = run_population(_pe, _oe,false);
		if (failed_idxs.size() != 0)
		{
			message(0, "mean value run failed...bummer");
			return 0;
		}
		string obs_csv = file_manager.get_base_filename() + ".mean.obs.csv";
		message(1, "saving results from mean value run to ", obs_csv);
		_oe.to_csv(obs_csv);

		ph.update(_oe, _pe);
		message(0, "mean phi report:");
		ph.report(true);
		ph.write(0, 1);
		save_real_par_rei(pest_scenario, _pe, _oe, output_file_writer, file_manager, -1, "mean");
		message(0, "mean objective function summary: ");
		obj_func_report(_pe, _oe);

		vector<string> names = _oe.get_var_names();
		Observations obs(names, _oe.get_real_vector("mean"));
		names = _pe.get_var_names();
		pars.update(names, eigenvec_2_stlvec(_pe.get_real_vector("mean")));

		constraints.mou_report(0, pars, obs, obs_obj_names, pi_obj_names, false);
		return 0;
	}


	

	//we are restarting
	if (population_obs_restart_file.size() > 0)
	{
		if (constraints.get_use_chance())
		{
			//this can be done, but we need to make sure the appropriate chance restart
			//args were supplied: base_jacobian or obs_stack
			throw_moea_error("chance constraints/objectives not yet supported with restart");
		}
	
		//since mou reqs strict linking of realization names, let's see if we can find an intersection set 
		vector<string> temp = dp.get_real_names();
		set<string> dvnames(temp.begin(), temp.end());
		temp = op.get_real_names();
		set<string> obsnames(temp.begin(), temp.end());
		set<string> common;
		set_intersection(dvnames.begin(), dvnames.end(), obsnames.begin(), obsnames.end(),std::inserter(common,common.end()));
		
		// all members are common to both dp and op
		if (common.size() == dp.shape().first)
		{
			op.reorder(dp.get_real_names(), vector<string>());
		}
		
		//otherwise some members are not common
		else
		{
			ss.str("");
			ss << "WARNING: only " << common.size() << " members are common between the dv population and obs restart population.";
			message(1, ss.str());
			if (common.size() < error_min_members)
			{
			    if (pest_scenario.get_control_info().noptmax > 0)
				    throw_moea_error("too few members to continue");
			    else
                {
                    ss.str("");
                    ss << "WARNING: very few population members..." << endl;
                    message(0,ss.str());
                }

			}
			
			message(2,"aligning dv and obs populations");
			temp.clear();
			temp.resize(common.size());
			copy(common.begin(), common.end(), temp.begin());
			sort(temp.begin(), temp.end());
			dp.reorder(temp, vector<string>(), true);
			op.reorder(temp, vector<string>(), true);
			message(2, "dv population size: ", dp.shape().first);
			message(2, "obs population size", op.shape().first);
			message(2, "checking for denormal values in dv population");
			dp.check_for_normal("initial transformed dv population");
			message(2, "checking for denormal values in obs restart population");
			op.check_for_normal("restart obs population");
		}
		//TODO: make any risk runs that need to be done here or do we assume the 
		//restart population has already been shifted?

		//TODO: save both sim and sim+chance observation populations
		
	}
	else
	{
		message(2, "checking for denormal values in dv population");
		dp.check_for_normal("initial transformed dv population");
		//save the initial population once here
		ss.str("");
		ss << file_manager.get_base_filename() << ".0." << dv_pop_file_tag;
		if (pest_scenario.get_pestpp_options().get_save_binary())
		{
            if (pest_scenario.get_pestpp_options().get_save_dense())
            {
                ss << ".bin";
                dp.to_dense(ss.str());
            }
            else {
                ss << ".jcb";
                dp.to_binary(ss.str());
            }

		}
		else
		{
			ss << ".csv";
			dp.to_csv(ss.str());
		}
		
		message(1, " saved initial dv population to ", ss.str());
		performance_log->log_event("running initial population");
		message(1, "running initial population of size", dp.shape().first);
	
		init_ran_population = true;
		// NOTHING is queued here, deliberately. The window between prepare and queue is the
		// whole point of the split: it is the only moment at which a caller can REPLACE the
		// drawn initial population with its own. Queueing here would draw the population and
		// commit it in one step, which is the atomicity this exists to undo.
		init_needs_finish = true;
		return (int)dp.shape().first;
	}
	// the restart branch above supplied results without running anything: nothing to service,
	// but finish() still has all the reporting and archive setup to do
	init_ran_population = false;
	init_real_run_ids.clear();
	init_needs_finish = true;
	return 0;
}

/**
 * @brief Queue the initial population, after any caller changes to it.
 *
 * Separate from initialize_prepare() so the population can be replaced in between. Records the
 * run ids for initialize_finish(), which is what pairs the process with this batch.
 */
map<string, int> MOEA::queue_initial_population()
{
	// allow_chance: queue_population() batches the chance runs together with the population,
	// so this one batch is everything the caller has to service
	init_real_run_ids = queue_population(dp, true);
	return init_real_run_ids;
}

/**
 * @brief Process the initial population's runs.
 *
 * Separate from initialize_finish() so an API caller can process through the same path the
 * in-tree code uses - chance-aware, which the generic ensemble process is not. Clears the run
 * ids, which is how initialize_finish() knows the process is already done.
 */
vector<int> MOEA::process_initial_population()
{
	vector<int> failed = process_population(dp, op, true, init_real_run_ids);
	init_real_run_ids.clear();
	return failed;
}

/**
 * @brief Second half of initialize(): process the initial population and set the search up.
 *
 * Safe to call when nothing was queued - a restart supplies the results instead - which is why
 * the process is guarded on init_real_run_ids rather than assumed.
 */
void MOEA::initialize_finish()
{
	if (!init_needs_finish)
		return;
	init_needs_finish = false;
	stringstream ss;
	ofstream& frec = file_manager.rec_ofstream();
	if (init_ran_population)
	{
		// empty when an API caller already processed through process_initial_population();
		// non-empty on the in-tree path, where this call IS the process
		if (init_real_run_ids.size() > 0)
			process_initial_population();
		if (dp.shape().first == 0)
			throw_moea_error(string("all members failed during initial population evaluation"));

		dp.transform_ip(ParameterEnsemble::transStatus::NUM);
	}
	ss.str("");
	ss << file_manager.get_base_filename() << ".0." << obs_pop_file_tag;
	if (pest_scenario.get_pestpp_options().get_save_binary())
	{
        if (pest_scenario.get_pestpp_options().get_save_dense())
        {
            ss << ".bin";
            op.to_dense(ss.str());
        }
        else {
            ss << ".jcb";
            op.to_binary(ss.str());
        }
	}
	else
	{
		ss << ".csv";
		op.to_csv(ss.str());
	}
	message(1, " saved observation population to ", ss.str());

    message(0, "initial population decision variable summary:");
    previous_dv_summary = decvar_report(dp);

	message(0, "initial population objective function summary:");
	previous_obj_summary = obj_func_report(dp, op);

	if (constraints.get_use_chance())
	{
        string sum = constraints.mou_population_observation_constraint_summary(0,op,"pre-shift",obs_obj_names);
        frec << sum << endl;
        cout << sum << endl;
	    string opt_member;
		op_unshifted = op;
		ObservationEnsemble shifted_op = get_chance_shifted_op(dp, op, opt_member);
		ss.str("");
		ss << file_manager.get_base_filename() << ".0.chance." << obs_pop_file_tag;
		if (pest_scenario.get_pestpp_options().get_save_binary())
		{
            if (pest_scenario.get_pestpp_options().get_save_dense())
            {
                ss << ".bin";
                shifted_op.to_dense(ss.str());

            }
            else {
                ss << ".jcb";
                shifted_op.to_binary(ss.str());
            }
		}
		else
		{
			ss << ".csv";
			shifted_op.to_csv(ss.str());
		}
		message(1, " saved chance-shifted observation population to ", ss.str());

		op = shifted_op;
		message(0, "chance-shifted initial population objective function summary");
		previous_obj_summary = obj_func_report(dp, op);
	}

	//save the initial dv population again in case runs failed or members were dropped as part of restart
	ss.str("");
	ss << file_manager.get_base_filename() << ".0." << dv_pop_file_tag;
	if (pest_scenario.get_pestpp_options().get_save_binary())
	{
        if (pest_scenario.get_pestpp_options().get_save_dense())
        {
            ss << ".bin";
            dp.to_dense(ss.str());
        }
        else {
            ss << ".jcb";
            dp.to_binary(ss.str());
        }
	}
	else
	{
		ss << ".csv";
		dp.to_csv(ss.str());
	}
	message(1, " saved initial dv population to ", ss.str());

	//TODO: think about a bad phi (or phis) for MOEA

	if (op.shape().first < error_min_members)
	{
		message(0, "too few population members:", op.shape().first);
		message(1, "need at least ", error_min_members);
		if (pest_scenario.get_control_info().noptmax > 0)
		    throw_moea_error(string("too few active population members, cannot continue"));
	}
	if (op.shape().first < warn_min_members)
	{
		ss.str("");
		ss << "WARNING: less than " << warn_min_members << " active population members...might not be enough";
		string s = ss.str();
		message(0, s);
	}


	//do an initial pareto dominance sort
	message(1, "performing initial pareto dominance sort");
	objectives.set_pointers(obj_names, obs_obj_names, obs_obj_sd_names, pi_obj_names, pi_obj_sd_names, obj_dir_mult,ppd_obj_to_sd);
	vector<string> keep;
	if (get_envtype() == MouEnvType::NSGA)
	{

		DomPair dompair = objectives.get_nsga2_pareto_dominance(iter, op, dp, &constraints, prob_pareto, true, POP_SUM_TAG);

		//drop any duplicates
		keep.clear();
		for (auto nondom : dompair.first)
		{
			keep.push_back(nondom);
		}
		for (auto nondom : dompair.second)
		{
			keep.push_back(nondom);
		}
		if (keep.size() == 0)
		{
			throw_moea_error("initial sorting yielded zero valid solutions");
		}
		dp.keep_rows(keep);
		op.keep_rows(keep);

		//initialize op and dp archives
		op_archive = ObservationEnsemble(&pest_scenario, &rand_gen,
			op.get_eigen(dompair.first, vector<string>()), dompair.first, op.get_var_names());
		dp_archive = ParameterEnsemble(&pest_scenario, &rand_gen,
			dp.get_eigen(dompair.first, vector<string>()), dompair.first, dp.get_var_names());
		dp_archive.set_trans_status(dp.get_trans_status());
		//the matrix constructor above carries rows and names only, so the members that SEED the
		//archive would otherwise report control values for anything held in the side channel -
		//which for a robust run is the paired uncertain parameters
		dp_archive.carry_fixed_from(dp, dompair.first);
		ss.str("");
		ss << "initialized archives with " << dompair.first.size() << " nondominated members";
		message(2, ss.str());


		//this causes the initial archive pareto summary file to be written
		objectives.get_nsga2_pareto_dominance(iter, op_archive, dp_archive, &constraints, prob_pareto, true, ARC_SUM_TAG);
		objectives.get_nsga2_pareto_dominance(iter, op_archive, dp_archive, &constraints, prob_pareto, true, ARC_TRIM_SUM_TAG);
	}
	else if (get_envtype() == MouEnvType::SPEA)
	{
		map<string, double> fit = objectives.get_spea2_fitness(iter, op, dp, &constraints, true, POP_SUM_TAG);
		keep.clear();
		for (auto& rname : dp.get_real_names())
        {
		    if (fit.find(rname) != fit.end())
		        keep.push_back(rname);
        }
		dp.keep_rows(keep);
		op.keep_rows(keep);
		op_archive = op; //copy
		dp_archive = dp; //copy
		vector<string> keep;
		for (auto& f : fit)
			if (f.second < 1.0)
				keep.push_back(f.first);
		op_archive.keep_rows(keep);
		dp_archive.keep_rows(keep);

		if (keep.size() == 0)
		{
			message(2, "initial archive empty - no feasible non-dominated solutions...");
		}
		else
		{
			ss.str("");
			ss << "initialized archives with " << keep.size() << " nondominated members";
			message(2, ss.str());
			//dont set this here b/c it is set dynamically each gen using population schedule
			//pest_scenario.get_pestpp_options().get_mou_max_archive_size() = num_members * 2;

			//this causes the initial archive pareto summary file to be written
			objectives.get_spea2_fitness(iter, op_archive, dp_archive, &constraints, true, ARC_SUM_TAG);
		}

	}
    save_populations(dp_archive, op_archive, "archive");


    string opt_member;
	if (constraints.get_use_chance())
	{
		ofstream& f_rec = file_manager.rec_ofstream();

		pair<Parameters, Observations> po_pair = get_optimal_solution(dp, op, opt_member);
		constraints.presolve_chance_report(iter, po_pair.second, true," --- initial chance constraint summary (calculated at optimal/mean decision variable point) --- ", opt_member);
	}

	constraints.mou_report(0,dp, op, obs_obj_names,pi_obj_names);

    initialize_pso();

    par_sim_map.clear();
    obs_sim_map.clear();
    fixed_sim_map.clear();
    update_sim_maps(dp,op);
    ss.str("");
    ss << "number of initial feasible solutions: " << objectives.get_num_feasible();
    message(1,ss.str());
	message(0, "initialization complete");
}

/**
 * @brief Queue, run and process the initial population - the in-tree composition.
 *
 * Kept so every existing caller is unaffected: this must produce byte-identical output to the
 * single function it replaced, which is what the equivalence test asserts. The two halves exist
 * for callers that want to own the batch; the exe path still just calls this.
 */
void MOEA::initialize()
{
	int n_runs = initialize_prepare();
	if (n_runs > 0)
	{
		queue_initial_population();
		performance_log->log_event("making runs");
		try
		{
			drive_run_batch(run_mgr_ptr);
		}
		catch (const exception& e)
		{
			stringstream ss;
			ss << "error running initial population: " << e.what();
			throw_moea_error(ss.str());
		}
		catch (...)
		{
			throw_moea_error(string("error running initial population"));
		}
	}
	initialize_finish();
}


/**
 * @brief Update sim maps.
 *
 * @param _dp Description.
 * @param _op Description.
 */
void MOEA::update_sim_maps(ParameterEnsemble& _dp, ObservationEnsemble& _op)
{
    map<string,int> rmap = _dp.get_real_map();
    for (auto& ridx : rmap)
    {
        par_sim_map[ridx.first] = _dp.get_eigen_ptr()->row(ridx.second);
    }
    rmap = _op.get_real_map();
    for (auto& ridx : rmap)
    {
        obs_sim_map[ridx.first] = _op.get_eigen_ptr()->row(ridx.second);
    }
    //and the fixed par values, so members from earlier generations still have them when
    //fill_populations_from_maps() rebuilds the population
    map<string, map<string, double>> fi = _dp.get_fixed_info().get_fixed_info_map();
    for (auto& pf : fi)
        for (auto& rv : pf.second)
            fixed_sim_map[pf.first][rv.first] = rv.second;

}

/**
 * @brief Get initial pso velocities.
 *
 * @param num_members Description.
 *
 * @return Description.
 */
ParameterEnsemble MOEA::get_initial_pso_velocities(int num_members) {
	ParameterEnsemble _pso_velocity = dp.zeros_like(num_members);
	Parameters lb = pest_scenario.get_ctl_parameter_info().get_low_bnd(dv_names);
	Parameters ub = pest_scenario.get_ctl_parameter_info().get_up_bnd(dv_names);
	_pso_velocity.get_par_transform().ctl2numeric_ip(lb);
	_pso_velocity.get_par_transform().ctl2numeric_ip(ub);
	Parameters dist = ub - lb;

	pso_vmax.clear();
	double vmax_scale_factor = pest_scenario.get_pestpp_options().get_mou_pso_vmax_factor();
	for (auto& dv_name : dv_names) 
		pso_vmax[dv_name] = dist[dv_name] * vmax_scale_factor;
	

	double init_vel_scale_fac = 0.5;
	for (auto& dv_name : dv_names)
	{
		vector<double> vals = uniform_draws(num_members, -dist[dv_name] * init_vel_scale_fac, dist[dv_name] * init_vel_scale_fac, rand_gen);
		Eigen::VectorXd real = stlvec_2_eigenvec(vals);
		_pso_velocity.replace_col(dv_name, real);
	}
	
    return _pso_velocity;
}

/**
 * @brief Initialize pso.
 */
void MOEA::initialize_pso()
{
	pso_velocity = get_initial_pso_velocities(dp.shape().first);
    update_pso_velocity_map(pso_velocity);
	pso_pbest_dp = ParameterEnsemble(&pest_scenario, &rand_gen, dp.get_eigen(), dp.get_real_names(), dp.get_var_names());
	pso_pbest_dp.set_trans_status(dp.get_trans_status());
	pso_pbest_op = ObservationEnsemble(&pest_scenario, &rand_gen, op.get_eigen(), op.get_real_names(), op.get_var_names());

}

/**
 * @brief Update pso velocity map.
 *
 * @param _pso_velocity Description.
 */
void MOEA::update_pso_velocity_map(ParameterEnsemble& _pso_velocity)
{
    map<string,int> rmap = _pso_velocity.get_real_map();
    for (auto& ridx : rmap)
    {
        pso_velocity_map[ridx.first] = _pso_velocity.get_eigen_ptr()->row(ridx.second);
    }
}

/**
 * @brief Get optimal solution.
 *
 * @param _dp Description.
 * @param _op Description.
 * @param opt_member_name Description.
 *
 * @return Description.
 */
pair<Parameters, Observations> MOEA::get_optimal_solution(ParameterEnsemble& _dp, ObservationEnsemble& _op, string& opt_member_name)
{
	Parameters pars;
	Observations obs;
	stringstream ss;
	bool use_mean = false;
	if (((iter == 0) && (population_obs_restart_file.size() == 0)) || (obs_obj_names.size() == 0))
		use_mean = true;

	if (use_mean)
	{
		//just use dp member nearest the mean dec var values

		vector<double> t = _dp.get_mean_stl_var_vector();
		Eigen::VectorXd dp_mean = stlvec_2_eigenvec(t);
		t.resize(0);
		int idx_min = -1;
		double dist, dist_min = numeric_limits<double>::max();
		for (int i = 0; i < _dp.shape().first; i++)
		{
			//dist = dp_mean.dot(_dp.get_eigen_ptr()->row(i));
            dist = (dp_mean - _dp.get_eigen_ptr()->row(i).transpose()).squaredNorm();
			if (dist < dist_min)
			{
				idx_min = i;
				dist_min = dist;
			}
		}
		if (idx_min == -1)
			throw_moea_error("couldn't find nearest mean point");
		string min_member = _dp.get_real_names()[idx_min];
		if (dist_min > 0.0) dist_min = sqrt(dist_min);
		ss.str("");
		ss << "using member " << min_member << " as nearest-to-mean single point" << endl;
		ss << "    with distance of " << dist_min << " from mean of decision variable population";
		message(2, ss.str());
		opt_member_name = min_member;

		pars.update_without_clear(_dp.get_var_names(), _dp.get_real_vector(min_member));
		obs.update_without_clear(_op.get_var_names(), _op.get_real_vector(min_member));
		pest_scenario.get_base_par_tran_seq().numeric2ctl_ip(pars);
	}
	else
	{
		//calculate the optimal tradeoff point from the current op
		//dont worry about pi-based obj since they aren't chance-based
		message(2, "seeking optimal trade-off point for single 'optimal' chance point runs");
		vector<double> obj_extrema;
		Eigen::VectorXd obj_vec; 

		for (auto obj_name : obs_obj_names)
		{
			//if this is a max obj
			if (auto dir_it = obj_dir_mult.find(obj_name); (dir_it != obj_dir_mult.end()) &&
				(dir_it->second == -1.0))
				obj_extrema.push_back(_op.get_var_vector(obj_name).maxCoeff());
			else
				obj_extrema.push_back(_op.get_var_vector(obj_name).minCoeff());
		}

		Eigen::VectorXd opt_vec = stlvec_2_eigenvec(obj_extrema);

		//find the member nearest the optimal tradeoff
		int opt_idx = -1;
		Eigen::MatrixXd obj_op = _op.get_eigen(vector<string>(), obs_obj_names);
		double dist, opt_dist = numeric_limits<double>::max();
		for (int i = 0; i < _op.shape().first; i++)
		{
			dist = (opt_vec - obj_op.row(i).transpose()).squaredNorm();
			if (dist < opt_dist)
			{
				opt_idx = i;
				opt_dist = dist;
			}
		}
		if (opt_idx == -1)
			throw_moea_error("couldn't find nearest optimal point");
		string opt_member = _op.get_real_names()[opt_idx];
		if (opt_dist > 0.0) opt_dist = sqrt(opt_dist);
		ss.str("");
		ss << "using member " << opt_member << " as single, 'optimal' point" << endl;
		ss << "   with distance of " << opt_dist << " from optimal trade - off";
		message(2, ss.str());
		pars.update_without_clear(_dp.get_var_names(), _dp.get_real_vector(opt_member));
		obs.update_without_clear(_op.get_var_names(), _op.get_real_vector(opt_member));
		opt_member_name=opt_member;
        pest_scenario.get_base_par_tran_seq().numeric2ctl_ip(pars);
	}
	return pair<Parameters, Observations>(pars, obs);
}


/**
 * @brief Generate population.
 *
 * @return Description.
 */
/**
 * @brief Write one lineage row, padded to a fixed width.
 *
 * Every row is CHILD plus exactly MAX_LINEAGE_PARENTS fields, blank where a generator has
 * fewer parents than that. Ragged rows are worse than missing ones here: a reader that trusts
 * the header silently mislabels every column of the longer rows rather than failing.
 *
 * Extra parents beyond the header width are dropped rather than widening the row, because a
 * row wider than its header is the exact failure this exists to prevent.
 */
void MOEA::write_lineage(ofstream& lin, const string& child, const vector<string>& parents)
{
	lin << child;
	for (int i = 0; i < MAX_LINEAGE_PARENTS; i++)
	{
		lin << ",";
		if (i < (int)parents.size())
			lin << parents[i];
	}
	lin << endl;
}


/**
 * @brief Build the uncertain-parameter stack that members are paired with.
 *
 * Same sources as the chance machinery - opt_par_stack for a file, opt_stack_size to draw -
 * because they already mean "an ensemble of the uncertain parameters". They are read here
 * rather than inherited from Constraints, which does not build a stack when chance is off,
 * and chance is always off under robust.
 *
 * The stack is converted to MODEL space once, here, because that is the space the side channel
 * is written in: ParameterEnsemble::add_runs() calls replace_fixed() AFTER transforming the
 * run's parameters to model space and with to_model=true, so whatever is stored goes into the
 * model's input verbatim. Values left in control space would be handed to the model unscaled.
 */
void MOEA::initialize_unc_stack()
{
	stringstream ss;
	//the uncertain parameters are the adjustable ones that are not decision variables - the
	//same split sqp makes
	set<string> dvset(dv_names.begin(), dv_names.end());
	unc_names.clear();
	for (auto& name : act_par_names)
		if (dvset.find(name) == dvset.end())
			unc_names.push_back(name);
	if (unc_names.size() == 0)
		throw_moea_error("++opt_use_robust needs uncertain parameters to pair members with, "
			"but every adjustable parameter is a decision variable. Put the uncertain "
			"parameters in a group that is not listed in ++opt_dec_var_groups.");
	message(1, "robust optimization: number of uncertain parameters: ", unc_names.size());

	PestppOptions* ppo = pest_scenario.get_pestpp_options_ptr();
	string par_stack_file = ppo->get_opt_par_stack();
	int stack_size = ppo->get_opt_stack_size();
	unc_stack = ParameterEnsemble(&pest_scenario, &rand_gen);
	if (par_stack_file.size() > 0)
	{
		string ext = pest_utils::lower_cp(par_stack_file).substr(par_stack_file.size() - 3,
			par_stack_file.size());
		message(1, "robust optimization: loading uncertain parameter stack from ", par_stack_file);
		try
		{
			if (ext.compare("csv") == 0)
				unc_stack.from_csv(par_stack_file, true);
			else
				unc_stack.from_binary(par_stack_file, true);
		}
		catch (const exception& e)
		{
			throw_moea_error("error processing ++opt_par_stack '" + par_stack_file + "': "
				+ string(e.what()));
		}
	}
	else if (stack_size > 0)
	{
		message(1, "robust optimization: drawing uncertain parameter stack of size ", stack_size);
		Covariance parcov;
		parcov.try_from(pest_scenario, file_manager);
		unc_stack.draw(stack_size, pest_scenario.get_ctl_parameters(), parcov, performance_log,
			pest_scenario.get_pestpp_options().get_ies_verbose_level(),
			file_manager.rec_ofstream());
	}
	else
		throw_moea_error("++opt_use_robust needs a stack of uncertain parameter realizations "
			"to pair members with: set ++opt_stack_size to draw one, or ++opt_par_stack to "
			"supply one.");

	if (unc_stack.shape().first == 0)
		throw_moea_error("the uncertain parameter stack is empty");
	//seeded from the user's seed like everything else, but as its own sequence
	int base_seed = pest_scenario.get_pestpp_options().get_random_seed();
	robust_rand_gen = std::mt19937(derived_random_seed(base_seed, "mou_robust_pairing"));
	ss.str("");
	ss << "robust optimization: pairing stream seeded " << derived_random_seed(base_seed,
		"mou_robust_pairing") << " (derived from ++random_seed " << base_seed << ")";
	message(2, ss.str());
	//every uncertain parameter must be in the stack - a member paired against a stack that
	//does not carry one of them would silently run it at its control value in every member,
	//which is no uncertainty at all
	unc_stack.update_var_map();
	map<string, int> vmap = unc_stack.get_var_map();
	vector<string> missing;
	for (auto& name : unc_names)
		if (vmap.find(name) == vmap.end())
			missing.push_back(name);
	if (missing.size() > 0)
	{
		ss.str("");
		ss << "the following uncertain parameters are missing from the ++opt_use_robust stack: ";
		for (auto& m : missing)
			ss << m << ",";
		throw_moea_error(ss.str());
	}

	unc_stack.transform_ip(ParameterEnsemble::transStatus::CTL);
	unc_stack_real_names = unc_stack.get_real_names();
	ss.str("");
	ss << "robust optimization: stack holds " << unc_stack.shape().first
	   << " realizations of " << unc_names.size() << " uncertain parameters";
	message(1, ss.str());
}


/**
 * @brief Pair every member of @p _pop with one randomly drawn stack realization.
 *
 * WITH REPLACEMENT and independently per member, so two members may share a realization and
 * the stack size need not relate to the population size.
 *
 * Called after the generators have finished, never during them - see the note on the
 * FixedParInfo members in MOEA.h for why the values must not be ensemble columns.
 *
 * Note what this means for selection: each member is evaluated under a DIFFERENT realization,
 * so a comparison between two members compares two (decision, uncertainty) pairs rather than
 * two decisions. That is the noisy-fitness formulation, it is the cheap one - population-size
 * runs per generation, as now - and the record written here is what makes it interpretable
 * afterwards.
 */
void MOEA::assign_par_reals(ParameterEnsemble& _pop)
{
	if (!use_robust)
		return;
	vector<string> real_names = _pop.get_real_names();
	if (real_names.size() == 0)
		return;

	//preserve anything already in the channel (a control file's genuine fixed parameters)
	//rather than substituting for it: set_fixed_names() clears the map, and add_realization()
	//throws unless EVERY name it holds is supplied for every realization
	map<string, map<string, double>> existing = _pop.get_fixed_info().get_fixed_info_map();
	vector<string> all_fixed = _pop.get_fixed_info().get_fixed_names();
	set<string> already(all_fixed.begin(), all_fixed.end());
	for (auto& name : unc_names)
		if (already.find(name) == already.end())
			all_fixed.push_back(name);

	//control-space -> model space, once per stack realization: scale and offset, exactly as
	//the fixed-parameter draw path does before storing
	ParameterInfo* pinfo = pest_scenario.get_ctl_parameter_info_ptr_4_mod();
	unc_stack.update_var_map();
	map<string, int> vmap = unc_stack.get_var_map();
	Eigen::MatrixXd stack_mat = *unc_stack.get_eigen_ptr();

	//uniform_int_draws() rather than std::uniform_int_distribution, which is
	//implementation-defined: the record of which realization each member drew is the whole
	//point here, so it has to be the same record on every platform.  Drawn from the dedicated
	//robust stream - see the member declaration.
	int n_stack_reals = (int)unc_stack.shape().first;
	ofstream& prl = file_manager.get_ofstream(parreal_tag);

	_pop.get_fixed_info().set_fixed_names(all_fixed);
	for (auto& rname : real_names)
	{
		int idx = uniform_int_draws(1, 0, n_stack_reals - 1, robust_rand_gen)[0];
		map<string, double> rvals;
		//carry forward whatever was already held for this realization
		for (auto& fname : all_fixed)
		{
			if (auto ex_it = existing.find(fname); ex_it != existing.end())
			{
				map<string, double>& per_real = ex_it->second;
				if (auto pr_it = per_real.find(rname); pr_it != per_real.end())
					rvals[fname] = pr_it->second;
			}
		}
		for (auto& uname : unc_names)
		{
			double val = stack_mat(idx, vmap.at(uname));
			val *= pinfo->get_parameter_rec_ptr(uname)->scale;
			val += pinfo->get_parameter_rec_ptr(uname)->offset;
			rvals[uname] = val;
		}
		//anything still unaccounted for would trip add_realization()'s completeness check;
		//fall back to the control value rather than let it throw
		for (auto& fname : all_fixed)
			rvals.try_emplace(fname, pest_scenario.get_ctl_parameters().get_rec(fname));

		_pop.get_fixed_info().add_realization(rname, rvals);
		prl << rname << "," << iter << "," << unc_stack_real_names[idx] << endl;
	}
	prl.flush();
}


ParameterEnsemble MOEA::generate_population()
{
	//int total_new_members = pest_scenario.get_pestpp_options().get_mou_population_size();
    int total_new_members = get_scheduled_population_size(iter);
	//add new members for any missing
	//total_new_members += (total_new_members - dp.shape().first);
	// one live read per generation - the generator mix can change between generations
	vector<MouGenType> cur_gen_types = get_gen_types();
	int new_members_per_gen = int(total_new_members / cur_gen_types.size());
	ParameterEnsemble new_pop(&pest_scenario, &rand_gen);
	new_pop.set_trans_status(ParameterEnsemble::transStatus::NUM);
	objectives.get_nsga2_pareto_dominance(iter, op, dp, &constraints, prob_pareto, false);
	for (auto gen_type : cur_gen_types)
	{
		ParameterEnsemble p(&pest_scenario);
		if (gen_type == MouGenType::DE)
		{
			p = generate_diffevol_population(new_members_per_gen, dp);
		}

		else if (gen_type == MouGenType::SBX)
		{
			p = generate_sbx_population(new_members_per_gen, dp);
		}
		else if (gen_type == MouGenType::PM)
		{
			p = generate_pm_population(new_members_per_gen, dp);
		}
		else if (gen_type == MouGenType::PSO)
		{
			p = generate_pso_population(new_members_per_gen, dp);
		}
        else if (gen_type == MouGenType::SMP)
        {
            p = generate_simplex_population(new_members_per_gen, dp, op);
        }
        else
			throw_moea_error("unrecognized mou generator");
		if (new_pop.shape().first == 0)
			new_pop = p;
		else
			//the base class append drops the per-member fixed values of the appended rows
			new_pop.append_rows_with_fixed(p, p.get_real_names());
	}

	if ((pest_scenario.get_pestpp_options().get_mou_shuffle_fixed_pars()) && (new_pop.get_fixed_info().get_map_size() > 0))
    {

	    vector<string> real_names = new_pop.get_real_names();
        vector<string> fixed_names = new_pop.get_fixed_info().get_fixed_names();

        vector<int> ireals;
	    for (int i=0;i<real_names.size();i++)
	        ireals.push_back((i));
        portable_shuffle(ireals, rand_gen);   // std::shuffle is not portable - see the helper
        string name1,name2;
        Eigen::MatrixXd new_fixed(real_names.size(),fixed_names.size());
        new_fixed.setZero();
        vector<double> t;
        for (int i=0;i<real_names.size();i++)
        {
            name1 = real_names[i];
            name2 = real_names[ireals[i]];
            t = new_pop.get_fixed_info().get_real_fixed_values(name2,fixed_names);
            new_fixed.row(i) = Eigen::Map<Eigen::VectorXd>(&t[0],t.size());
            //cout << name1 << ", " << new_fixed.row(i) << endl;
        }
        new_pop.get_fixed_info().update_realizations(fixed_names,real_names,new_fixed);
    }

	//robust optimization: pair each new member with one stack realization. AFTER the
	//generators, so the values are never genetic material, and after the fixed-par
	//shuffle above, which permutes a DISJOINT set of names (the control file's fixed
	//parameters) and must not be allowed to permute these.
	assign_par_reals(new_pop);

	return new_pop;
}

/**
 * @brief Fill populations from maps.
 *
 * @param new_dp Description.
 * @param new_op Description.
 */
void MOEA::fill_populations_from_maps(ParameterEnsemble& new_dp, ObservationEnsemble& new_op )
{
    vector<string> rnames;
    for (auto& entry : par_sim_map)
    {
        rnames.push_back(entry.first);
    }
    new_dp.reserve(rnames,dp.get_var_names());

    map<string,int> rmap = new_dp.get_real_map();
    for (auto& ridx : rmap)
    {
        new_dp.get_eigen_ptr_4_mod()->row(ridx.second) = par_sim_map.at(ridx.first);
    }
    new_op.reserve(rnames,op.get_var_names());
    rmap = new_op.get_real_map();
    for (auto& ridx : rmap)
    {
        new_op.get_eigen_ptr_4_mod()->row(ridx.second) = obs_sim_map.at(ridx.first);
    }
    //reserve() leaves the fixed par record holding only the current generation's members,
    //so hand back the fixed values for everyone in the rebuilt population
    if (fixed_sim_map.size() > 0)
    {
        map<string, map<string, double>> fi;
        for (auto& pf : fixed_sim_map)
            for (auto& rname : rnames)
            {
                auto it = pf.second.find(rname);
                if (it == pf.second.end())
                    throw_moea_error("fill_populations_from_maps(): no fixed value for par '" +
                        pf.first + "' for member '" + rname + "'");
                fi[pf.first][rname] = it->second;
            }
        new_dp.get_fixed_info().add_realizations(fi);
    }

}

/**
 * @brief Iterate to solution.
 */
/**
 * @brief Generate the next generation's candidate population.
 *
 * The 'generate' phase of a generation: guard the current population size, build the
 * offspring, and size the observation population that will receive their results. No model
 * runs. Split out so an API caller can inspect or modify the candidates before running them.
 */
void MOEA::generate_generation(GenerationContext& ctx)
{
		message(0, "starting generation ", iter);

		if (dp.shape().first < error_min_members)
        {
            throw_moea_error("too few members to continue");
        }
		if (dp.shape().first < warn_min_members)
        {
		    message(0,"WARNING: very few members in current population...");
        }

		//generate offspring
		ctx.new_dp = generate_population();
}

/**
 * @brief Run the candidate population (including any chance runs).
 *
 * The in-tree composition of queue_population()/process_population(); a caller driving its
 * own run_slice() loop calls those two directly instead.
 */
void MOEA::run_generation(GenerationContext& ctx)
{
	// size the obs population here rather than in generate_generation(), so that members
	// added to or removed from new_dp between the two phases are honored
	ctx.new_op.reserve(ctx.new_dp.get_real_names(), op.get_var_names());
	run_population(ctx.new_dp, ctx.new_op, true);
}

/**
 * @brief Evaluate the run results and pick the surviving population.
 *
 * The 'evaluate' phase: chance shifting, merging parents and offspring, then environmental
 * selection (nsga2 or spea2), archive update, and finally replacing dp/op with the
 * survivors. This is where the env selectors are reached.
 */
void MOEA::evaluate_generation(GenerationContext& ctx)
{
	stringstream ss;
	int num_members = pest_scenario.get_pestpp_options().get_mou_population_size();
	vector<string>& keep = ctx.keep;
		save_populations(ctx.new_dp, ctx.new_op);
        //update_sim_maps(ctx.new_dp,ctx.new_op);


        if (pest_scenario.get_pestpp_options().get_mou_use_multigen())
        {
            update_sim_maps(ctx.new_dp,ctx.new_op);
        }

        if (should_use_multigen())
        {
            message(1,"using multi-generational population in dominance sorting");
            fill_populations_from_maps(ctx.new_dp,ctx.new_op);
        }

        //the population before risk shifting, kept so the survivors' unshifted values can go
        //into op_unshifted after sorting
        ObservationEnsemble raw_op;
		if (constraints.get_use_chance())
		{
            //without the multi-gen population, the parents have to compete with the children,
            //the same as in the non-chance branch below.  op holds the parents' shifted values,
            //so add their unshifted values and shift parents and children together against the
            //current stacks
            if (!should_use_multigen())
            {
                vector<string> pnames = dp.get_real_names();
                vector<string> onames = ctx.new_op.get_var_names();
                ObservationEnsemble parent_raw(&pest_scenario, &rand_gen,
                    op_unshifted.get_eigen(pnames, onames), pnames, onames);
                ctx.new_dp.append_other_rows(dp);
                if (dp.get_fixed_info().get_map_size() > 0)
                {
                    map<string,map<string,double>> fi = dp.get_fixed_info().get_fixed_info_map();
                    ctx.new_dp.get_fixed_info().add_realizations(fi);
                }
                //true: the parents' names go into the original-name list too, which is what
                //decides the rows a saved population file gets
                ctx.new_op.append_other_rows(parent_raw, true);
            }
            raw_op = ctx.new_op;

            if (pest_scenario.get_pestpp_options().get_mou_verbose_level() > 2) {
                ss.str("");
                ss << "all.pre-shift";
                save_populations(ctx.new_dp, ctx.new_op, ss.str());
            }


            string csum = constraints.mou_population_observation_constraint_summary(iter,ctx.new_op,"pre-shift",obs_obj_names);
		    cout << csum;
		    file_manager.rec_ofstream() << csum;
		    string opt_member;
			pair<Parameters,Observations> po = get_optimal_solution(dp, op, opt_member);
			constraints.presolve_chance_report(iter, po.second,true, "chance constraint summary (calculated at optimal/mean decision variable point)", opt_member);
			ObservationEnsemble new_op_shifted = get_chance_shifted_op(ctx.new_dp, ctx.new_op,opt_member);
			save_populations(ctx.new_dp, new_op_shifted,"chance");
			ctx.new_op = new_op_shifted;
		}
        else if (!should_use_multigen()) {
            //append offspring dp and (risk-shifted) op to make new dp and op containers

            ctx.new_dp.append_other_rows(dp);
            if (dp.get_fixed_info().get_map_size() > 0)
            {
                map<string,map<string,double>> fi = dp.get_fixed_info().get_fixed_info_map();
                ctx.new_dp.get_fixed_info().add_realizations(fi);
            }
            ctx.new_op.append_other_rows(op);
        }

        vector<MouGenType> pso_check = get_gen_types();
        if (find(pso_check.begin(),pso_check.end(),MouGenType::PSO) != pso_check.end()) {
            update_pso_pbest(ctx.new_dp, ctx.new_op);
        }

		if (get_envtype() == MouEnvType::NSGA)
		{
			message(1, "pareto dominance sorting combined parent-child populations of size ", ctx.new_dp.shape().first);
			DomPair dompair = objectives.get_nsga2_pareto_dominance(iter, ctx.new_op, ctx.new_dp, &constraints, prob_pareto, true, POP_SUM_TAG);
			//the ordering must not be by fitness

            if (should_use_multigen()) {
                message(2,"keeping all feasible nondom members from multi-generational population");
                keep = dompair.first;
            }
            else {
                keep.clear();
                for (auto nondom : dompair.first) {
                    if (keep.size() >= num_members)
                        break;
                    keep.push_back(nondom);
                }
            }

			if (keep.size() > 0)
			{
				//update the archive of nondom members
				ParameterEnsemble new_dp_nondom = ctx.new_dp;
				new_dp_nondom.keep_rows(keep);
				ObservationEnsemble new_op_nondom = ctx.new_op;
				new_op_nondom.keep_rows(keep);
				update_archive_nsga(new_op_nondom, new_dp_nondom);
			}

			//now fill out the rest of keep with dom solutions
			for (auto dom : dompair.second)
			{
				if (keep.size() >= num_members)
					break;
				keep.push_back(dom);
			}

			message(1, "resizing current populations to ", keep.size());
			ctx.new_dp.keep_rows(keep);
			ctx.new_op.keep_rows(keep);
			dp = ctx.new_dp;
			op = ctx.new_op;
			if (constraints.get_use_chance())
			{
				raw_op.keep_rows(keep);
				op_unshifted = raw_op;
			}



		}

		else if (get_envtype() == MouEnvType::SPEA)
		{
			map<string, double> fit = objectives.get_spea2_fitness(iter, ctx.new_op, ctx.new_dp, &constraints, true, POP_SUM_TAG);
			//first find all members with fitness less than 1 (nondom)
            if (should_use_multigen())
            {
                message(2,"keeping all feasible nondom members from multigenerational population");
                keep = ctx.new_dp.get_real_names();
            }
            else {
                keep.clear();
                for (auto member : ctx.new_dp.get_real_names()) {
                    auto fit_it = fit.find(member);
                    if ((fit_it != fit.end()) && (fit_it->second < 1.0))
                        keep.push_back(member);
                }
                ss.str("");
                ss << keep.size() << " non-dominated members (spea2 fitness less than 1.0)";
                cout << ss.str() << endl;
                file_manager.rec_ofstream() << ss.str() << endl;
                if (keep.size() < num_members) {
                    //fill with members of increasing fitness value
                    sortedset fit_sorted(fit.begin(), fit.end(), compFunctor);
                    sortedset::iterator it = next(fit_sorted.begin(), keep.size());
                    for (; it != fit_sorted.end(); ++it) {
                        keep.push_back(it->first);
                        if (keep.size() == num_members)
                            break;
                    }
                    //cout << keep.size() << endl;;
                }
            }
			if (keep.size() > num_members)
			{
				objectives.get_spea2_archive_names_to_keep(num_members, keep, ctx.new_op, ctx.new_dp);
			}
			message(1, "resizing current populations to ", keep.size());
			ctx.new_dp.keep_rows(keep);
			ctx.new_op.keep_rows(keep);
			dp = ctx.new_dp;
			op = ctx.new_op;
			if (constraints.get_use_chance())
			{
				raw_op.keep_rows(keep);
				op_unshifted = raw_op;
			}
			update_archive_spea(op, dp);
		}

		else
		{
			throw_moea_error("unrecognized 'mou_env'");
		}
}

/**
 * @brief Per-generation decision-variable and objective reporting.
 */
void MOEA::report_generation(GenerationContext& ctx)
{
	stringstream ss;
	map<string, map<string, double>> summary;
        ss.str("");
        ss << "generation " << iter << " decision variable summary:";
        message(0, ss.str());
        summary = decvar_report(dp);

        ss.str("");
        ss << "generation " << iter << " decision variable change summary:";
        message(0, ss.str());
        decvar_change_report(summary);
        previous_dv_summary = summary;

		ss.str("");
		ss << "generation " << iter << " objective function summary:";
		message(0, ss.str());
		summary = obj_func_report(dp, op);
		ss.str("");
		ss << "generation " << iter << " objective function change summary:";
		message(0, ss.str());
		obj_func_change_report(summary);
		previous_obj_summary = summary;
		constraints.mou_report(iter, ctx.new_dp, ctx.new_op, obs_obj_names, pi_obj_names, true);
        ss.str("");
        ss << "number of feasible solutions at the end of generation " << iter << ": " << objectives.get_num_feasible();
        message(1,ss.str());
}

/**
 * @brief The generation loop, composed from the phases above.
 *
 * generate -> run -> evaluate -> report is exactly the sequence an API caller writes; this
 * is the in-tree client of that surface.
 */
void MOEA::solve_generation()
{
	// iter is advanced HERE, before the generation runs, so that a caller driving its own
	// loop gets the same numbering the built-in one does - the generation number is not
	// cosmetic, it names the .N. population files and is read by the reporting and chance
	// machinery. initialize() leaves iter at 0, so the first pass through here is generation 1.
	advance_generation();
	GenerationContext ctx(&pest_scenario, &rand_gen);
	generate_generation(ctx);
	run_generation(ctx);
	evaluate_generation(ctx);
	report_generation(ctx);
}

void MOEA::iterate_to_solution()
{
	// read noptmax live in the loop condition (was hoisted to a local), matching the other
	// tools, so a runtime change to noptmax extends/ends the run
	while(iter < pest_scenario.get_control_info().noptmax)
	{
		solve_generation();
        int q = pest_utils::quit_file_found();
        if ((q == 1) || (q == 2))
        {
		    message(0,"'pest.stp' found, quitting");
            message(1,"force-saving current populations");
            save_populations(dp,op,"",true);
            save_populations(dp_archive, op_archive, "archive",true);
		    break;
        }
        else if (q == 4) {
            message(0,"pest.stp found with '4'.  run mgr has returned control, removing file.");

            if (!pest_utils::try_remove_quit_file()) {
                message(0,"error removing pest.stp file, bad times ahead...");
            }
        }
	}

}

/**
 * @brief Should use multigen.
 *
 * @return Description.
 */
bool MOEA::should_use_multigen() {

    if (pest_scenario.get_pestpp_options().get_mou_use_multigen()) {
        return true;
    }
    //if ((constraints.should_update_chance(iter)) && (pest_scenario.get_pestpp_options().get_opt_recalc_fosm_every() != 1))
    //{
    //    return true;
    //}
    return false;
}

/**
 * @brief Initialize population schedule.
 */
int MOEA::get_scheduled_population_size(int generation)
{
    // The schedule is built once at initialize() for generations 0..noptmax. Any generation
    // past that is off the end of it - which an API caller driving its own loop reaches
    // routinely, and the built-in loop reaches whenever noptmax is raised mid-run. Both ways
    // of reading it straight were wrong: generate_population() used at() and threw a bare
    // "map::at: key not found" with nothing to connect it to the population schedule, and
    // update_archive_spea() used operator[], which silently INSERTED a size of zero and
    // carried on with an empty archive - the quieter and worse of the two.
    //
    // Holding the last scheduled size is the same treatment the mda lambda schedule already
    // gets when noptmax outgrows it.
    if (population_schedule.size() == 0)
        return pest_scenario.get_pestpp_options().get_mou_population_size();
    map<int, int>::const_iterator it = population_schedule.find(generation);
    if (it != population_schedule.end())
        return it->second;
    map<int, int>::const_iterator ub = population_schedule.upper_bound(generation);
    if (ub == population_schedule.begin())
        return ub->second;                  // before the first entry; take the first
    --ub;                                   // the largest scheduled generation at or below
    stringstream ss;
    ss << "generation " << generation << " is past the end of the population schedule (built"
       << " for 0.." << population_schedule.rbegin()->first << "); holding population size "
       << ub->second;
    message(2, ss.str());
    return ub->second;
}

void MOEA::initialize_population_schedule()
{
    stringstream ss;
    population_schedule.clear();
    int num_members = pest_scenario.get_pestpp_options().get_mou_population_size();
    string fname = pest_scenario.get_pestpp_options().get_mou_population_schedule();
    string line;
    vector<string> tokens;
    int lcount = 0, gen,psize;
    for (int i=0;i<max(1,pest_scenario.get_control_info().noptmax+1);i++)
        population_schedule[i] = num_members;
    if (fname.size() > 0)
    {
        message(2,"reading population schedule from file '"+fname+"'");
        ifstream in(fname);
        if (in.bad())
        {
            throw_moea_error("error opening mou_population_schedule file '"+fname+"'");
        }
        while (getline(in,line))
        {
            lcount++;
            tokens.clear();
            pest_utils::tokenize(line,tokens,"\t ,");
            if (tokens.size() < 2)
            {
                ss.str("");
                ss << "mou_population_schedule file '" << fname << "' line " << lcount << " needs at least two entries";
                throw_moea_error(ss.str());
            }
            try
            {
                gen = stoi(tokens[0]);
            }
            catch (...)
            {
                ss.str("");
                ss << "error casting '" << tokens[0] << "' to generation integer on line " << lcount << " in mou_schedule_file";
                throw_moea_error(ss.str());
            }
            try
            {
                psize = stoi(tokens[1]);
            }
            catch (...)
            {
                ss.str("");
                ss << "error casting '" << tokens[1] << "' to population size integer on line " << lcount << " in mou_schedule_file";
                throw_moea_error(ss.str());
            }
            if (psize < error_min_members) {
                ss.str("");
                ss << "population size " << psize << " on line " << lcount << " in mou_schedule_file less than min "
                   << error_min_members;
                throw_moea_error(ss.str());
            }
            population_schedule[gen] = psize;
        }
        in.close();
    }

    ofstream& frec = file_manager.rec_ofstream();
    frec << "...population schedule: generation,population size:" << endl;
    for (int i=0;i<pest_scenario.get_control_info().noptmax;i++)
    {
        frec << "...   " << i << ", " << population_schedule.at(i) << endl;
    }
}

/**
 * @brief Initialize dv population.
 *
 * @return Description.
 */
bool MOEA::initialize_dv_population()
{
	stringstream ss;
	//int num_members = pest_scenario.get_pestpp_options().get_mou_population_size();
	int num_members = population_schedule[0];
	string dv_filename = pest_scenario.get_pestpp_options().get_mou_dv_population_file();
	bool drawn = false;
	if (dv_filename.size() == 0)
	{
		ofstream& frec = file_manager.rec_ofstream();
		message(1, "drawing initial dv population of size: ", num_members);
		Parameters draw_par = pest_scenario.get_ctl_parameters();
		
		dp.draw_uniform(num_members, dv_names, performance_log, 1, file_manager.rec_ofstream());
		vector<string> real_names;
		
		for (int i = 0; i < num_members; i++)
		{
			ss.str("");
			ss << "GEN=0_MEMBER=" << i;
			real_names.push_back(ss.str());
			member_count++;
		}
		dp.set_real_names(real_names, true);
	
		drawn = true;
	}
	else
	{
		string par_ext = pest_utils::lower_cp(dv_filename).substr(dv_filename.size() - 3, dv_filename.size());
		performance_log->log_event("processing dv population file " + dv_filename);
		if (par_ext.compare("csv") == 0)
		{
			message(1, "loading dv population from csv file", dv_filename);
			try
			{
				dp.from_csv(dv_filename);
			}
			catch (const exception& e)
			{
				ss << "error processing dv population file: " << e.what();
				throw_moea_error(ss.str());
			}
			catch (...)
			{
				throw_moea_error(string("error processing dv population file"));
			}
		}
		else if ((par_ext.compare("jcb") == 0) || (par_ext.compare("jco") == 0) || (par_ext.compare("bin") == 0))
		{
			message(1, "loading dv population from binary file", dv_filename);
			try
			{
				dp.from_binary(dv_filename);
			}
			catch (const exception& e)
			{
				ss << "error processing binary file: " << e.what();
				throw_moea_error(ss.str());
			}
			catch (...)
			{
				throw_moea_error(string("error processing binary file"));
			}
		}
		else
		{
			ss << "unrecognized dv population file extension " << par_ext << ", looking for csv, jcb, bin, or jco";
			throw_moea_error(ss.str());
		}

		dp.transform_ip(ParameterEnsemble::transStatus::NUM);
		ss.str("");
		ss << "dv population with " << dp.shape().first << " members read from '" << dv_filename << "'" << endl;
		message(1, ss.str());

		if (dp.shape().first == 0)
		{
			throw_moea_error("zero members found in dv population file");
		}

		if (pp_args.find("MOU_POPULATION_SIZE") != pp_args.end())
		{
			int num_members = pest_scenario.get_pestpp_options().get_mou_population_size();
			
			if (num_members < dp.shape().first)
			{
				message(1, "'mou_population_size' arg passed, truncated dv population to ", num_members);
				vector<string> keep_names, real_names = dp.get_real_names();
				for (int i = 0; i < num_members; i++)
				{
					keep_names.push_back(real_names[i]);
				}
				dp.keep_rows(keep_names);
			}
		}
		//this is just to make sure we dont accidentally generate duplicate real nanmes later...
		int gen,max_gen = 0;
		vector<string> tokens;
		string t;
		for (auto name : dp.get_real_names())
		{
			tokens.clear();
			if (name.find("GEN=") != string::npos)
			{
				pest_utils::tokenize(name, tokens, "=");
				t = tokens[1];
				tokens.clear();
				pest_utils::tokenize(t, tokens, "_");
				if (tokens.size() > 0)
				{
					t = tokens[0];
					try
					{
						gen = stoi(t);
					}
					catch (...)
					{
						continue;
					}
					max_gen = max(max_gen, gen);
				}
			}
		}
		if (max_gen > 0)
		{
			message(1, "previous generation numbers detected in dv population, fast forwarding generation counter to", max_gen);
			restart_iter_offset = max_gen;
		}
	}
	return drawn;


}


/**
 * @brief Initialize obs restart population.
 */
void MOEA::initialize_obs_restart_population()
{
	string obs_filename = pest_scenario.get_pestpp_options().get_mou_obs_population_restart_file();
	if (obs_filename.size() == 0)
	{
		op.reserve(dp.get_real_names(), pest_scenario.get_ctl_ordered_obs_names());
		return;
	}
	stringstream ss;
	//throw_moea_error(string("restart obs population not implemented"));
	string par_ext = pest_utils::lower_cp(obs_filename).substr(obs_filename.size() - 3, obs_filename.size());
	performance_log->log_event("processing obs population file " + obs_filename);
	if (par_ext.compare("csv") == 0)
	{
		message(1, "loading obs population from csv file", obs_filename);
		try
		{
			op.from_csv(obs_filename);
		}
		catch (const exception& e)
		{
		ss << "error processing obs population file: " << e.what();
		throw_moea_error(ss.str());
		}
		catch (...)
		{
			throw_moea_error(string("error processing obs population file"));
		}
	}
	else if ((par_ext.compare("jcb") == 0) || (par_ext.compare("jco") == 0) || (par_ext.compare("bin") == 0))
	{
	message(1, "loading obs population from binary file", obs_filename);
	try
	{
		op.from_binary(obs_filename);
	}
	catch (const exception& e)
	{
		ss << "error processing obs population binary file: " << e.what();
		throw_moea_error(ss.str());
	}
	catch (...)
	{
		throw_moea_error(string("error processing obs population binary file"));
	}
	}
	else
	{
	ss << "unrecognized obs population restart file extension " << par_ext << ", looking for csv, jcb, bin,  or jco";
	throw_moea_error(ss.str());
	}

	ss.str("");
	ss << "obs population with " << op.shape().first << " members read from '" << obs_filename << "'" << endl;
	message(1, ss.str());
	if (op.shape().first == 0)
	{
		throw_moea_error("zero members found in obs population restart file");
	}

}



/**
 * @brief Update pso pbest.
 *
 * @param _dp Description.
 * @param _op Description.
 */
void MOEA::update_pso_pbest(ParameterEnsemble& _dp, ObservationEnsemble& _op)
{
	//a personal best is the best position a particle has ever held.  the position a member
	//has now takes its place only if the stored one does not dominate it: feasible beats
	//infeasible, the smaller violation beats the bigger, and otherwise by the objectives

	//how the stored personal bests stand
	ParameterEnsemble pb_dp = pso_pbest_dp;
	ObservationEnsemble pb_op = pso_pbest_op;
	map<string, map<string, double>> pb_struct;
	map<string, double> pb_infeas;
	if (pb_dp.shape().first > 0)
	{
		objectives.update(pb_op, pb_dp, &constraints);
		pb_infeas = objectives.get_infeas();
		pb_struct = objectives.get_members(pb_op, pb_dp);
	}

	//how the members stand now (this also leaves the sort as it was left before)
	ParameterEnsemble tdp = _dp;
	ObservationEnsemble top = _op;
	objectives.update(top, tdp, &constraints);
	objectives.get_nsga2_pareto_dominance(-999, _op, _dp, &constraints, prob_pareto, false);
	map<string, double> cur_infeas = objectives.get_infeas();
	map<string, map<string, double>> cur_struct = objectives.get_members(_op, _dp);

	//child -> parent
	map<string, string> parent_of;
	for (const auto& lm : current_pso_lineage_map)
		parent_of[lm.second] = lm.first;

	Eigen::VectorXd real;
	for (auto& name : _dp.get_real_names())
	{
		//whose stored personal best this member carries: its parent's if it is a new child,
		//its own if it did not move
		string stored = name;
		if (auto p_it = parent_of.find(name); p_it != parent_of.end())
			stored = p_it->second;
		auto pb_it = pb_struct.find(stored);
		auto cur_it = cur_struct.find(name);
		if ((pb_it == pb_struct.end()) || (cur_it == cur_struct.end()))
			continue;
		auto pb_inf = pb_infeas.find(stored);
		auto cur_inf = cur_infeas.find(name);
		bool keep_stored;
		if ((pb_inf != pb_infeas.end()) && (cur_inf != cur_infeas.end()))
			keep_stored = pb_inf->second < cur_inf->second;
		else if (cur_inf != cur_infeas.end())
			keep_stored = true;
		else if (pb_inf != pb_infeas.end())
			keep_stored = false;
		else
			keep_stored = objectives.dominates(pb_it->second, cur_it->second);
		if (keep_stored)
		{
			real = pso_pbest_dp.get_real_vector(stored);
			tdp.update_real_ip(name, real);
			real = pso_pbest_op.get_real_vector(stored);
			top.update_real_ip(name, real);
		}
	}
	pso_pbest_dp = tdp;
	pso_pbest_op = top;
}

/**
 * @brief Get updated pso velocity.
 *
 * @param _dp Description.
 * @param gbest_solutions Description.
 *
 * @return Description.
 */
pair<ParameterEnsemble, ParameterEnsemble> MOEA::get_updated_pso_velocity(ParameterEnsemble& _dp, vector<string>& gbest_solutions)
{
	double cog_const, social_const;
	stringstream ss;
	vector<double> cog_const_range = pest_scenario.get_pestpp_options().get_mou_pso_cognitive_const();
	if (cog_const_range.size() == 1)
		cog_const = cog_const_range[0];
	else if (cog_const_range.size() == 2)
	{
		cog_const = cog_const_range[0] + (cog_const_range[1] - cog_const_range[0]) * ((double)iter / (double)pest_scenario.get_control_info().noptmax);
		message(1, "computing pso velocity using cognitive const: ", cog_const);
	}
	else
		throw_moea_error("invalid cognitive const range");

	vector<double> social_const_range = pest_scenario.get_pestpp_options().get_mou_pso_social_const();
	if (social_const_range.size() == 1)
		social_const = social_const_range[0];
	else if (social_const_range.size() == 2)
	{
		social_const = social_const_range[0] + (social_const_range[1] - social_const_range[0]) * ((double)iter / (double)pest_scenario.get_control_info().noptmax);
		message(1, "computing pso velocity using social const: ", social_const);
	}
	else
		throw_moea_error("invalid social const range");

	int num_dv = _dp.shape().second;
	vector<double> r;
	Eigen::VectorXd rand1, rand2, cur_real, p_best, g_best, new_par_vel, new_par_dval, cur_vel, inertia_comp, social_comp, cog_comp;
	pso_pbest_dp.transform_ip(_dp.get_trans_status());
	dp_archive.set_trans_status(_dp.get_trans_status());
	Eigen::MatrixXd new_vel(_dp.shape().first, _dp.shape().second), child_dv(_dp.shape().first, _dp.shape().second);
	string real_name;
	vector<string> real_names = pso_velocity.get_real_names();
	set<string> snames(real_names.begin(), real_names.end());

	double omega;
	vector<double> inertia_info = pest_scenario.get_pestpp_options().get_mou_pso_inertia();
	string pso_dv_bound_handling = pest_scenario.get_pestpp_options().get_mou_pso_dv_bound_handling();
	if (((iter - 1) <= inertia_info[2]) && (inertia_info[2] != 0))
	{
		omega = inertia_info[0] + (inertia_info[1] - inertia_info[0]) * ((iter - 1) / inertia_info[2]);
		curr_omega = omega;
		message(1, "computing pso velocity using inertia weight: ", omega);
	}
	else
		omega = curr_omega;

	Parameters lb = pest_scenario.get_ctl_parameter_info().get_low_bnd(dv_names);
	Parameters ub = pest_scenario.get_ctl_parameter_info().get_up_bnd(dv_names);
	// the bounds are compared with the population's values, so they have to be in the same space.
	// the population is held in numeric (transformed) space; comparing log10 values against
	// control file bounds called nearly every move of a log-transformed dec var out of bounds and
	// pushed the whole population onto its upper bound within a few generations. the initial
	// velocities and the other generators already transform their bounds the same way
	if (_dp.get_trans_status() == ParameterEnsemble::transStatus::NUM)
	{
		_dp.get_par_transform().ctl2numeric_ip(lb);
		_dp.get_par_transform().ctl2numeric_ip(ub);
	}

	// the population can hold more than the dec vars (e.g. a supplied dv population file that
	// carries every par) and in any order, so find each dec var's column by name. dv_idx[j] is
	// the column of dv_names[j]; is_dv marks the columns that pso is allowed to move
	vector<string> dp_var_names = _dp.get_var_names();
	map<string, int> dp_var_idx;
	for (int k = 0; k < dp_var_names.size(); k++)
		dp_var_idx[dp_var_names[k]] = k;
	vector<int> dv_idx;
	vector<bool> is_dv(dp_var_names.size(), false);
	for (auto& dv_name : dv_names)
	{
		if (dp_var_idx.find(dv_name) == dp_var_idx.end())
			throw_moea_error("get_updated_pso_velocity(): decision variable '" + dv_name + "' not found in dv population");
		dv_idx.push_back(dp_var_idx.at(dv_name));
		is_dv[dv_idx.back()] = true;
	}
	// pbest and the archive should share the population's columns, but get them by name if not
	bool pbest_aligned = pso_pbest_dp.get_var_names() == dp_var_names;
	bool archive_aligned = dp_archive.get_var_names() == dp_var_names;

	real_names = _dp.get_real_names();
	for (int i = 0; i < _dp.shape().first; i++)
	{
		real_name = real_names[i];
		if (snames.find(real_name) != snames.end())
			cur_vel = pso_velocity.get_real_vector(real_name);
		else
		{
			//cur_vel = pso_velocity.get_real_vector(current_pso_lineage_map.at(real_name));
			cur_vel = pso_velocity_map.at(real_name);
		}

		r = uniform_draws(num_dv, 0.0, 1.0, rand_gen);
		rand1 = stlvec_2_eigenvec(r);
		r = uniform_draws(num_dv, 0.0, 1.0, rand_gen);
		rand2 = stlvec_2_eigenvec(r);
		cur_real = _dp.get_real_vector(real_name);
		if (pbest_aligned)
			p_best = pso_pbest_dp.get_real_vector(real_name);
		else
			p_best = pso_pbest_dp.get_eigen(vector<string>{real_name}, dp_var_names).row(0);
		if (archive_aligned)
			g_best = dp_archive.get_real_vector(gbest_solutions[i]);
		else
			g_best = dp_archive.get_eigen(vector<string>{gbest_solutions[i]}, dp_var_names).row(0);

		inertia_comp = omega * cur_vel.array();
		cog_comp = cog_const * rand1.array() * (p_best.array() - cur_real.array());
		social_comp = social_const * rand2.array() * (g_best.array() - cur_real.array());

		new_par_vel = inertia_comp + cog_comp + social_comp;
		new_par_dval = cur_real.array() + new_par_vel.array();
		// non-dec-var columns stay at the member's own values with zero velocity
		for (int k = 0; k < is_dv.size(); k++)
		{
			if (!is_dv[k])
			{
				new_par_vel[k] = 0.0;
				new_par_dval[k] = cur_real[k];
			}
		}

		if (pso_dv_bound_handling == "CLAMP") //this replaces the original "reset/basic"
		{
			for (int j = 0; j < dv_names.size(); j++)
			{
				int k = dv_idx[j];
				double lb_val = lb[dv_names[j]];
				double ub_val = ub[dv_names[j]];
				double new_dv;
				new_dv = new_par_dval[k];
				new_dv = new_dv < lb_val - FLOAT_EPSILON ? lb_val : new_dv;
				new_dv = new_dv > ub_val + FLOAT_EPSILON ? ub_val : new_dv;
				new_par_dval[k] = new_dv;
			}
		}
		else
		{
			
			double new_dv;
			vector<string> dv_out_of_bounds;
			for (int j = 0; j < dv_names.size(); j++)
			{
				int k = dv_idx[j];
				double old_par_vel = new_par_vel[k];
				double lb_val = lb[dv_names[j]];
				double ub_val = ub[dv_names[j]];

				double vmax = pso_vmax[dv_names[j]];
				if (new_par_vel[k] > vmax + FLOAT_EPSILON) {
					new_par_vel[k] = vmax;
				}
				else if (new_par_vel[k] < -vmax - FLOAT_EPSILON) {
					new_par_vel[k] = -vmax;
				}

				new_dv = cur_real[k] + new_par_vel[k];
				new_par_dval[k] = new_dv;
				double curr_vel = new_par_vel[k];
				int draws = 0, actual_draws, max_draws;
				if (pest_scenario.get_pestpp_options().get_mou_debug_dv_handling())
					max_draws = 0;
				else
					max_draws = 1000;

				while (true)
				{

					if (!((new_dv <= ub_val + FLOAT_EPSILON) && (new_dv >= lb_val - FLOAT_EPSILON)))
					{
						double wiggle_room = 0;
						if ((new_dv > ub_val + FLOAT_EPSILON))
							wiggle_room = ub_val - cur_real[k];
						else if ((new_dv < lb_val - FLOAT_EPSILON))
							wiggle_room = lb_val - cur_real[k];
						else
							throw_moea_error("invalid dv value in pso velocity calculation");

						draws++;
						if (draws > max_draws)
						{
							
							ss << "WARNING: problem with perturbing member: " << real_name << endl;
							ss << "at dv: " << dv_names[j] << endl;
							ss << setprecision(17) << fixed
								<< "wiggle room: " << wiggle_room << endl
								<< "inertia component: " << inertia_comp[k] << endl
								<< "cognitive component: " << cog_comp[k] << endl
								<< "social component: " << social_comp[k] << endl
								<< "current dv: " << cur_real[k] << endl
								<< "new dv: " << new_dv << endl
								<< "pbest: " << p_best[k] << endl
								<< "gbest: " << g_best[k] << endl
							    << "seems we're stuck in infinite loop in pso velocity calculation" << endl
								<< "CLAMPING this dv" << endl;
							ofstream& frec = file_manager.rec_ofstream();
							frec << ss.str();

							new_dv = new_par_dval[k];
							new_dv = new_dv < lb_val - FLOAT_EPSILON ? lb_val : new_dv;
							new_dv = new_dv > ub_val + FLOAT_EPSILON ? ub_val : new_dv;
							new_par_dval[k] = new_dv;
							new_par_vel[k] = old_par_vel;
							break;
						}

						//Adam's recursive perturbation algo to seek new feasible dv
						if ((pso_dv_bound_handling == "REPERTURB") || (pso_dv_bound_handling == "HYBRID"))
						{
							double curr_dv = new_dv;

							vector<double> r1 = uniform_draws(1, 0.0, 1.0, rand_gen);
							vector<double> r2 = uniform_draws(1, 0.0, 1.0, rand_gen);
							vector<double> r3 = uniform_draws(1, 0.0, 1.0, rand_gen);

							//do clamping sometimes -- recommended for MOO; straight up REPERTURBATION generally performs better for SOO
							if ((2 * abs(wiggle_room) / (ub_val - lb_val)) < r3[0] - FLOAT_EPSILON &&
								(pso_dv_bound_handling == "HYBRID"))
							{
								new_dv = new_par_dval[k];
								new_dv = new_dv < lb_val - FLOAT_EPSILON ? lb_val : new_dv;
								new_dv = new_dv > ub_val + FLOAT_EPSILON ? ub_val : new_dv;
								new_par_dval[k] = new_dv;
								new_par_dval[k] = new_dv;
								break;
							}

							inertia_comp[k] = omega * curr_vel;
							cog_comp[k] = cog_const * r1[0] * (p_best[k] - curr_dv);
							social_comp[k] = social_const * r2[0] * (g_best[k] - curr_dv);

							curr_vel = inertia_comp[k] + cog_comp[k] + social_comp[k];

							double vmax = pso_vmax[dv_names[j]];
							if (curr_vel > vmax + FLOAT_EPSILON) {
								curr_vel = vmax;
							}
							else if (curr_vel < -vmax - FLOAT_EPSILON) {
								curr_vel = -vmax;
							}
							new_dv = curr_dv + curr_vel;
							new_par_dval[k] = new_dv;
							//new_par_vel[k] = curr_vel;
							new_par_vel[k] = new_dv - cur_real[k];
						}
						else
							throw_moea_error("invalid pso_dv_bound_handling option. Choose between REPERTURB, CLAMP, or HYBRID");
					}
					else
						break;
				}
				
				if (draws > max_draws)
					dv_out_of_bounds.push_back(dv_names[j]);
					
				
					
			}
			if (dv_out_of_bounds.size() > 0)
			{
				ss.str("");
				ss << "WARNING: too many  draws to bring" << real_name << "within dv bounds" << endl;
				ss << "the following dvs were clamped: ";
				for (auto d : dv_out_of_bounds)
					ss << d << " ";
				ss << "see rec file for more details." << endl;
				performance_log->log_event(ss.str());
			}
		}
		new_vel.row(i) = new_par_vel;
		child_dv.row(i) = new_par_dval;
	}
	return pair<ParameterEnsemble, ParameterEnsemble>(ParameterEnsemble(&pest_scenario, &rand_gen, new_vel, _dp.get_real_names(), _dp.get_var_names()), 
		ParameterEnsemble(&pest_scenario, &rand_gen, child_dv, _dp.get_real_names(), _dp.get_var_names()));
}



/**
 * @brief Get pso gbest solutions.
 *
 * @param num_reals Description.
 * @param _dp Description.
 * @param _op Description.
 *
 * @return Description.
 */
vector<string> MOEA::get_pso_gbest_solutions(int num_reals, ParameterEnsemble& _dp, ObservationEnsemble& _op)
{
	stringstream ss;
	DomPair dompair = objectives.get_nsga2_pareto_dominance(-999, _op, _dp, &constraints, prob_pareto, false);
	vector<string> nondom_solutions = dompair.first;
	vector<string> gbest_solutions;
	double alpha = pest_scenario.get_pestpp_options().get_mou_pso_alpha();
    int num_objs = pi_obj_names.size()+obs_obj_names.size();

	//if no non dom solutions, then use the dominated ones...
	if (nondom_solutions.size() == 0)
	{
        ss.str("");
        ss << "WARNING: no nondom solutions for pso gbest calculation, using dominated solutions" << endl;
		nondom_solutions = dompair.second;
	}
    //todo: should we warn for nondom > 1 and objs == 1?
	else if ((nondom_solutions.size() == 1) && (num_objs > 1))
	{
	    ss.str("");
	    ss << "WARNING: only one nondom solution for pso gbest calculation" << endl;
	    file_manager.rec_ofstream() << ss.str();
	    cout << ss.str();
		for (int i = 0; i < num_reals; i++)
			gbest_solutions.push_back(nondom_solutions[0]);
		return gbest_solutions;
	}
	

	map<string, double> fitness = objectives.get_mopso_fitness(nondom_solutions, _op, _dp);
	vector<string> working;
	string candidate;
	int count = 0;
	vector < double> r;
	bool found;
	double size = nondom_solutions.size();
	for (int i = 0; i < num_reals; i++)
	{
		count = 0;
		found = false;

		
		
		while (true)
		{
			working = nondom_solutions;
			portable_shuffle(working, rand_gen);
			r = uniform_draws(nondom_solutions.size(), 0.0, 1.0, rand_gen);
			for (int i = 0; i < r.size(); i++)
				if (fitness[working[i]] >= r[i] - FLOAT_EPSILON)
				{
					candidate = working[i];
					found = true;
					break;
				}

			if (found)
				break;
			count++;
			if (count > 1000000) {
                throw_moea_error("MOEA::get_pso_gbest_solutions() seems to be stuck in a infinite loop....");
            }
		}
		gbest_solutions.push_back(candidate);
	}
	return gbest_solutions;
}

/**
 * @brief Generate pso population.
 *
 * @param num_members Description.
 * @param _dp Description.
 *
 * @return Description.
 */
ParameterEnsemble MOEA::generate_pso_population(int num_members, ParameterEnsemble& _dp)
{
    //generate this first before pso resets the objectives member map...
    ParameterEnsemble temp(&pest_scenario, _dp.get_rand_gen_ptr());

    if (num_members > _dp.shape().first)
    {
        int num_reals = num_members - _dp.shape().first;
        message(1,"augmenting PSO population DE population of size",num_reals);
        temp = generate_diffevol_population(num_reals, _dp);

    }
    message(1, "generating PSO population of size", num_members);
	vector<string> gbest_solutions = get_pso_gbest_solutions(_dp.shape().first, dp_archive, op_archive);
	pair<ParameterEnsemble, ParameterEnsemble> new_gen = get_updated_pso_velocity(_dp, gbest_solutions);
	ParameterEnsemble cur_velocity = new_gen.first;
	ParameterEnsemble new_dp = new_gen.second;

    if (temp.shape().first > 0) {
        new_dp.append_other_rows(temp);

        pso_pbest_dp.append_other_rows(temp);
        vector<string> real_names = temp.get_real_names();
        ParameterEnsemble ptemp = get_initial_pso_velocities(temp.shape().first);
        ptemp.set_real_names(real_names);
        cur_velocity.append_other_rows(ptemp);
    }


    current_pso_lineage_map.clear();
	string new_name;
	vector<string> new_names;
	map<string,string> primary_parent_map;
    ofstream& lin = file_manager.get_ofstream(lineage_tag);
	for (auto real_name : new_dp.get_real_names())
	{
		new_name = get_new_member_name("pso");
		current_pso_lineage_map[real_name] = new_name;
		new_names.push_back(new_name);
		primary_parent_map[new_name] = real_name;
		write_lineage(lin, new_name, vector<string>{real_name});

	}
	cur_velocity.set_real_names(new_names);
	pso_velocity = cur_velocity;
    update_pso_velocity_map(pso_velocity);
	new_dp.set_real_names(new_names);
	new_dp.set_trans_status(_dp.get_trans_status());
	new_dp.enforce_bounds(performance_log,false);
	new_dp.check_for_normal("new pso population");
    if (num_members < new_dp.shape().first)
    {
        vector<string> keep;
        for (int i=0;i<num_members;i++)
            keep.push_back(new_names[i]);
        new_dp.keep_rows(keep,true);
        pso_velocity.keep_rows(keep,true);
    }
    if (_dp.get_fixed_info().get_map_size() > 0) {
        vector<string> fi_fixed_names = _dp.get_fixed_info().get_fixed_names();
        new_dp.get_fixed_info().set_fixed_names(fi_fixed_names);
        map<string, double> fi;
        vector<string> rnames = _dp.get_fixed_info().get_real_names();
        set<string> sdp_rnames(rnames.begin(),rnames.end());
        set<string>::iterator dpend = sdp_rnames.end();
        rnames = temp.get_fixed_info().get_real_names();
        set<string> stemp_rnames(rnames.begin(),rnames.end());
        set<string>::iterator tend = stemp_rnames.end();
        for (auto &p : primary_parent_map) {
            if (sdp_rnames.find(p.second) != dpend)
                fi = _dp.get_fixed_info().get_real_fixed_values(p.second);
            else if (stemp_rnames.find(p.second) != tend)
                fi = temp.get_fixed_info().get_real_fixed_values(p.second);
            else
                throw_moea_error("fixed info for existing realization '"+p.second+"' not found");
            new_dp.get_fixed_info().add_realization(p.first, fi);
        }
    }
	return new_dp;
}



/**
 * @brief Simplex cceua kn.
 *
 * @param s Description.
 * @param k Description.
 * @param optbounds Description.
 *
 * @return Description.
 */
ParameterEnsemble MOEA::simplex_cceua_kn(ParameterEnsemble s, int k, int optbounds)
{
	//C++ implementation of the cceua algorithm, Duan et al. (1992) with the addition of k worst points
	// 	   and n steps along the reflection path


	//TODO get npt from s.
	int nopt = 30; //number of variables in the model, in an ideal situations has nopt realizations, handle size of s in generate_simplex_population
	int nps = nopt + 1; // number of members in a simplex

	//TODO get parameters and fitness from s
	Eigen::MatrixXd svals(nps, nopt); //PARAMETERS 
	Eigen::VectorXd sfvals(nps);     //OBJECTIVE FUNCTION for members of the simplex

	//TOERASE, FILL WITH RANDOM NUMBERS FOR NOW
	for (int i = 0; i < nps; i++)
	{
		for (int j = 0; j < nopt; j++)
			svals(i, j) = uniform_draws(1, 0.0, 1.0, rand_gen)[0];
		sfvals(i) = uniform_draws(1, 0.0, 1.0, rand_gen)[0];
	}

	//TODO GET bl bu from s
	Eigen::VectorXd bl(nopt); 
	Eigen::VectorXd bu(nopt);
	for (int i = 0; i < nopt; i++)
	{
		bu(i) = 1.0; //zdt1 example
		bl(i) = 0.0; //zdt1 example

	}
	//Create vector with n steps from reflection [1, 1-1/n, 1-2/n, ...1-(n-1)/n]
	//Examples:                             n=1, [1]
	//                                      n=4, [1, 1-1/4, 1-2/4, 1-3/4]
	//TODO DECIDE TO INCLUDE one or more contraction points right the way or under some circumstance
	//A contraction point could use -1+2/n or something similar.
	vector<double> alpha_d_vec = pest_scenario.get_pestpp_options().get_mou_simplex_factors();
	int nsteps = alpha_d_vec.size();

	//initialize structures for kth worst values
	Eigen::MatrixXd skw(k, nopt);
	Eigen::VectorXd sfkw(k);

	//Separate the k worst points
	for (int ik = 0; ik < k; ik++)
	{
		skw.row(ik) = svals.row(svals.rows() - ik -1);
		sfkw(ik) = sfvals(svals.rows() - ik -1);
	}

	//Loop through the k worst points and n steps reflections
	Eigen::MatrixXd snewkn(k * alpha_d_vec.size(), nopt);
	int inew = 0;
	for (int ik = 0; ik < k; ik++)
	{
		// Compute the centroid of the simplex excluding the selected kth worst point
		Eigen::MatrixXd svalsek(nps - 1, nopt);
		int j = 0;
		for (int ikk = 0; ikk < nps; ikk++)
		{
			if (ikk != ik)
			{
				svalsek.row(j) = svals.row(ikk);
				j++;
			}

		}
		Eigen::VectorXd ce = svalsek.rowwise().mean();

		//Query reflection/contration points stored in vector of reflection/contraction  points
		for (int ia = 0; ia < alpha_d_vec.size(); ia++)
		{
			Eigen::VectorXd valskrow = skw.row(ik);
			Eigen::VectorXd delta = ce - valskrow;
			double alpha;
			alpha = alpha_d_vec[ia];
			Eigen::VectorXd delta_a = delta * alpha;
			Eigen::VectorXd ce_delta_a = ce + delta_a;
						
			//Check if is outside the bounds :
			int ibound = 0;
			
			Eigen::VectorXd sl = ce_delta_a - bl;

			if ((sl.array() < 0.0).count() > 0)
				ibound = 1;

			sl = bu - ce_delta_a;
			if ((sl.array() < 0.0).count() > 0)
				ibound = 2;

			if (ibound >= 1)
				//TODO BRING TO THE BOUND INSTEAD OF RANDOM.
				switch (optbounds){
					case 1:
						//RANDOM, ORIGINAL SCE
						ce_delta_a = bl.array() + uniform_draws(1, 0.0, 1.0, rand_gen)[0] * (bu.array() - bl.array()); //TODO CHECK RECIPE
						break;
					case 2:
						//ENFORCE BOUNDS CODE
						for (int j = 0; j < ce_delta_a.size();j++ )
						{
							if (ce_delta_a(j) > bu(j))
								ce_delta_a(j) = bu(j);
							if (ce_delta_a(j) < bl(j))
								ce_delta_a(j) = bl(j);
						}						
						break;
					case 3:
						//RANDOM, ONLY FOR THE PARAMETER BEYOND THE BOUND
						break;
				}
			snewkn.row(inew) = ce_delta_a;
			inew++; //index used to fill k x n matrix

		}

	}

	//TOD0 assign snewk back in s

	return s;//TODO fnew, icall
} 

/**
 * @brief Generate simplex population.
 *
 * @param num_members Description.
 * @param _dp Description.
 * @param _op Description.
 *
 * @return Description.
 */
ParameterEnsemble MOEA::generate_simplex_population(int num_members, ParameterEnsemble& _dp, ObservationEnsemble& _op)
{
    message(1, "generating simplex population of size", num_members);
    //for now just using nsga selector. TODO: work in spea2 selector if requested
    DomPair t = objectives.get_nsga2_pareto_dominance(-999,_op,_dp,&constraints,prob_pareto,false);
    vector<string> fitness;
    for (auto& tt : t.first)
        fitness.push_back(tt);
    for (auto& tt : t.second)
        fitness.push_back(tt);


	int num_reflect = min(pest_scenario.get_pestpp_options().get_mou_simplex_reflections(),_dp.shape().first-1);
	vector<double> step_factors = pest_scenario.get_pestpp_options().get_mou_simplex_factors();
    num_members = num_reflect * step_factors.size();

    Eigen::MatrixXd new_reals(num_members, _dp.shape().second);
    new_reals.setZero();
    _dp.transform_ip(ParameterEnsemble::transStatus::NUM);
    vector<string> new_member_names;

    ofstream& lin = file_manager.get_ofstream(lineage_tag);
    vector<string> real_names = _dp.get_real_names();
    string new_name,current_name;
    _dp.update_var_map();
    map<string, int> var_map = _dp.get_var_map();
    string dv_name;
    int ii;
    int i_last;
    Parameters lbnd = pest_scenario.get_ctl_parameter_info().get_low_bnd(dv_names);
    Parameters ubnd = pest_scenario.get_ctl_parameter_info().get_up_bnd(dv_names);
    const ParamTransformSeq& bts = pest_scenario.get_base_par_tran_seq();
    bts.ctl2numeric_ip(lbnd);
    bts.ctl2numeric_ip(ubnd);

    vector<string> best;
    for (int i=0;i<fitness.size()-num_reflect;i++)
        best.push_back(fitness[i]);

    //get the centroid in dec var space of the best individuals (excluding the ones that will be reflected)
    Eigen::VectorXd best_centroid = _dp.get_eigen(best,vector<string>()).colwise().mean();

    //to hold the current and newly reflected individuals
    Eigen::VectorXd current,reflected;

    stringstream ss;


    int i_newreal = 0;
    map<string,string> primary_parent_map;
    for (int k=0;k<num_reflect;k++)
    {
        //fitness is sorted from best to worst, so work from the end
        current_name = fitness[fitness.size()-k-1];
        //get the current worst individual
        current = _dp.get_real_vector(current_name);
        //reflect
        reflected = best_centroid - current;

        //now generate the step factor reflections
        for (auto& f : step_factors)
        {
            //the reflected point: the centroid plus the scaled step away from the worst
            new_reals.row(i_newreal) = best_centroid + (reflected * f);
            //get a new name for this individual
            ss.str("");
            ss << "simplex_k" << k << "_f" << setprecision(2) << f;
            new_name = get_new_member_name(ss.str());
            new_member_names.push_back(new_name);
            i_newreal++;
            //write the lineage info
            write_lineage(lin, new_name, vector<string>{current_name});
            primary_parent_map[new_name] = current_name;
        }
    }
    ParameterEnsemble new_dp(&pest_scenario, &rand_gen, new_reals, new_member_names, _dp.get_var_names());
    new_dp.set_trans_status(ParameterEnsemble::transStatus::NUM);
    if (pest_scenario.get_pestpp_options().get_mou_simplex_mutation())
    {
        gauss_mutation_ip(new_dp);
    }
    new_dp.enforce_bounds(performance_log, false);
    if (_dp.get_fixed_info().get_map_size() > 0) {
        vector<string> fi_fixed_names = _dp.get_fixed_info().get_fixed_names();
        new_dp.get_fixed_info().set_fixed_names(fi_fixed_names);
        map<string, double> fi;
        for (auto &p : primary_parent_map) {
            fi = _dp.get_fixed_info().get_real_fixed_values(p.second);
            new_dp.get_fixed_info().add_realization(p.first, fi);
        }
    }
    return new_dp;
}


/**
 * @brief Generate diffevol population.
 *
 * @param num_members Description.
 * @param _dp Description.
 *
 * @return Description.
 */
ParameterEnsemble MOEA::generate_diffevol_population(int num_members, ParameterEnsemble& _dp)
{
	/* adaptive idea:  Front. Built Environ., 09 July 2020 | https://doi.org/10.3389/fbuil.2020.00102
	A Comparative Study of Differential Evolution Variants in Constrained Structural Optimization
	Manolis Georgioudakis1 and Vagelis Plevris2**/
	message(1, "generating diffevol population of size", num_members);
	vector<int> r_int_vec;
	for (int i = 0; i < dv_names.size() - n_adaptive_dvs; i++)
		r_int_vec.push_back(i);


	Eigen::VectorXd y, x, diff;
	double org_crossover = pest_scenario.get_pestpp_options().get_mou_crossover_probability();
	double r;
	
	vector<double> cr_vals;
	Eigen::MatrixXd new_reals(num_members, _dp.shape().second);
	new_reals.setZero();
	_dp.transform_ip(ParameterEnsemble::transStatus::NUM);
	vector<string> new_member_names;
	
	//since _dp might contain both dev vars and pars, we want to 
	//make sure we are only fooling with dec vars
	//the var_map lets us map between dv name and col index
	ofstream& lin = file_manager.get_ofstream(lineage_tag);
	vector<string> real_names = _dp.get_real_names();
	string new_name;
	_dp.update_var_map();
	map<string, int> var_map = _dp.get_var_map();
	string dv_name;
	int ii;
	int i_last;
	vector<int> selected;
	double org_f = pest_scenario.get_pestpp_options().get_mou_de_f();
	double f = org_f, crossover = org_crossover;
	bool adaptive_f = false;
	bool adaptive_cr = false;
	if (var_map.find(DE_F_NAME) != var_map.end())
		adaptive_f = true;
	if (var_map.find(CR_NAME) != var_map.end())
		adaptive_cr = true;
	Parameters lbnd = pest_scenario.get_ctl_parameter_info().get_low_bnd(dv_names);
	Parameters ubnd = pest_scenario.get_ctl_parameter_info().get_up_bnd(dv_names);
	const ParamTransformSeq& bts = pest_scenario.get_base_par_tran_seq();
	bts.ctl2numeric_ip(lbnd);
	bts.ctl2numeric_ip(ubnd);
	int tries = 0;
	int i = 0;
	map<string,string> primary_parent_map;
	while (i < num_members)
    {
		selected = selection(4, _dp, get_mattype());
		if (adaptive_f)
		{
			if (uniform_draws(1, 0.0, 1.0, rand_gen)[0] > 0.1)
				f = _dp.get_eigen_ptr()->row(selected[0])[var_map[DE_F_NAME]];
			else
				f = org_f;
		}
		if (adaptive_cr)
		{
			if (uniform_draws(1, 0.0, 1.0, rand_gen)[0] > 0.1)
				crossover = _dp.get_eigen_ptr()->row(selected[0])[var_map[CR_NAME]];
			else
				crossover = org_crossover;
		}
		
		//differential vector
		diff = _dp.get_eigen_ptr()->row(selected[0]) + (f * (_dp.get_eigen_ptr()->row(selected[1]) - _dp.get_eigen_ptr()->row(selected[2])));

		//current member if in range, otherwise, select randomly
		if (i < _dp.shape().first)
			x = _dp.get_eigen_ptr()->row(i);
		else
			//this risks "inbreeding" but maybe that's good?!
			x = _dp.get_eigen_ptr()->row(selected[3]);
		//copy to preserve non-dec var values;
		y = x; 
		//random cross over probs - one per decision variable
		cr_vals = uniform_draws(_dp.shape().second, 0.0, 1.0, rand_gen);
		
		//get the R values for this member;
		portable_shuffle(r_int_vec, rand_gen);
		r = r_int_vec[0];

		//only change dec vars
		double dsum = 0.0;
		for(int idv=0;idv<dv_names.size();idv++)
		{
			ii = var_map[dv_names[idv]];
			if ((cr_vals[ii] < crossover) || (ii == r))
			{
				y[ii] = diff[ii];
				y[ii] = min(y[ii], ubnd[dv_names[idv]]);
				y[ii] = max(y[ii], lbnd[dv_names[idv]]);

				
			}
		}

		tries++;
		if (tries > 1000000)
			throw_moea_error("diffevol generator appears to be stuck in an infinite loop...");

		double n = (x - y).squaredNorm();
		if (n < epsilon)
			continue;
		new_name = get_new_member_name("de");
		new_member_names.push_back(new_name);
        primary_parent_map[new_name] = real_names[selected[0]];
		{
			vector<string> _par;
			for (auto idx : selected)
				_par.push_back(real_names[idx]);
			write_lineage(lin, new_name, _par);
		}
		new_reals.row(i) = y;
		i++;
	}

	ParameterEnsemble new_dp(&pest_scenario, &rand_gen, new_reals, new_member_names, _dp.get_var_names());
	
	new_dp.set_trans_status(ParameterEnsemble::transStatus::NUM);
	new_dp.enforce_bounds(performance_log, false);
	//transfer any fixed par info
	if (_dp.get_fixed_info().get_map_size() > 0)
    {
	    vector<string> fi_fixed_names = _dp.get_fixed_info().get_fixed_names();
	    new_dp.get_fixed_info().set_fixed_names(fi_fixed_names);
	    map<string,double> fi;
	    for (auto& p : primary_parent_map)
        {
	        fi = _dp.get_fixed_info().get_real_fixed_values(p.second);
	        new_dp.get_fixed_info().add_realization(p.first,fi);
        }
    }
	return new_dp;
}

/**
 * @brief Generate pm population.
 *
 * @param num_members Description.
 * @param _dp Description.
 *
 * @return Description.
 */
ParameterEnsemble MOEA::generate_pm_population(int num_members, ParameterEnsemble& _dp)
{
	message(1, "generating PM population of size", num_members);
	_dp.transform_ip(ParameterEnsemble::transStatus::NUM);
	//bounds for every column in dp, not just the dec vars: dp can also hold adjustable pars
	//that are not dec vars, and a missing name read as bounds of 0 and 0
	Parameters lbnd = pest_scenario.get_ctl_parameter_info().get_low_bnd(_dp.get_var_names());
	Parameters ubnd = pest_scenario.get_ctl_parameter_info().get_up_bnd(_dp.get_var_names());
	pest_scenario.get_base_par_tran_seq().ctl2numeric_ip(lbnd);
	pest_scenario.get_base_par_tran_seq().ctl2numeric_ip(ubnd);
	vector<int> selected;
	Eigen::VectorXd child, parent;
	double org_mut_prob = pest_scenario.get_pestpp_options().get_mou_mutation_probability();
	if (org_mut_prob < -0.0)
		org_mut_prob = 1.0 / (double)_dp.shape().second;
	
	double disrupt_prob = 0.2;
	vector<string> _dv_names = _dp.get_var_names();
	vector<string> real_names = _dp.get_real_names();
	Eigen::MatrixXd new_reals(num_members, _dp.shape().second);
	new_reals.setZero();
	int tries = 0;
	int imember = 0;
	ofstream& lin = file_manager.get_ofstream(lineage_tag);
	vector<string> new_member_names;
	string new_name;

	_dp.update_var_map();
	map<string, int> var_map = _dp.get_var_map();
	bool adaptive_mr = false;
	if (var_map.find(MR_NAME) != var_map.end())
		adaptive_mr = true;
	double mut_prob = org_mut_prob;
	map<string,string> primary_parent_map;
	while (imember < num_members)
	{
		selected = selection(1, _dp, get_mattype());
		parent = _dp.get_real_vector(selected[0]);
		if (adaptive_mr)
			mut_prob = parent[var_map[MR_NAME]];
		child = hybrid_pm(parent, mut_prob, disrupt_prob, _dv_names, lbnd, ubnd);
		if ((parent - child).squaredNorm() < epsilon)
			continue;
		
		tries++;
		if (tries > 10000000)
			throw_moea_error("hybrid polynomial mutation appears to be stuck in an infinite loop...");
		
		new_reals.row(imember) = child;
		imember++;
		new_name = get_new_member_name("pm");
		new_member_names.push_back(new_name);
		{
			vector<string> _par;
			for (auto idx : selected)
				_par.push_back(real_names[idx]);
			write_lineage(lin, new_name, _par);
		}
		primary_parent_map[new_name] = real_names[selected[0]];
	}

	ParameterEnsemble tmp_dp(&pest_scenario, &rand_gen, new_reals, new_member_names, _dp.get_var_names());
	tmp_dp.set_trans_status(ParameterEnsemble::transStatus::NUM);
	tmp_dp.enforce_bounds(performance_log,false);
    if (_dp.get_fixed_info().get_map_size() > 0) {
        vector<string> fi_fixed_names = _dp.get_fixed_info().get_fixed_names();
        tmp_dp.get_fixed_info().set_fixed_names(fi_fixed_names);
        map<string, double> fi;
        for (auto &p : primary_parent_map) {
            fi = _dp.get_fixed_info().get_real_fixed_values(p.second);
            tmp_dp.get_fixed_info().add_realization(p.first, fi);
        }
    }

	return tmp_dp;
}

/**
 * @brief Selection.
 *
 * @param num_to_select Description.
 * @param _dp Description.
 * @param _mattype Description.
 *
 * @return Description.
 */
vector<int> MOEA::selection(int num_to_select, ParameterEnsemble& _dp, MouMateType _mattype)
{
	int i_member = 0, p1_idx,p2_idx;
	vector<int> member_count, working_count, selected, r_int_vec;
	vector<double> rnds;
	for (int i = 0; i < _dp.shape().first; i++)
		member_count.push_back(i);
	vector<string> real_names = _dp.get_real_names();
	for (int i = 0; i < _dp.shape().first; i++)
		r_int_vec.push_back(i);
	set<int> selected_members;
	//the members in the order they were drawn - a set hands them back in row order, which
	//made the lowest row of every draw the first parent
	vector<int> selected_order;
	string s1, s2;
	int tries = 0;

	// How many DISTINCT members this population can actually supply.
	//
	// A pass needs TWO unselected members to do anything - p1 and p2 must both be fresh, and
	// the shuffle makes them distinct - but the tournament path only ever adds ONE of them.
	// So once a single unselected member is left, no pass can proceed: asking for N distinct
	// from a population of N never returns. That is not hypothetical, it hung pestpp-mou for
	// 82 minutes on CI - a population of exactly 4, which error_min_members permits, with
	// num_to_select == 4 - and it would have run forever.
	//
	// A population of 1 is worse still: working_count[1] below is then an out-of-bounds read.
	int n_members = (int)member_count.size();
	int n_distinct = (_mattype == MouMateType::TOURNAMENT)
		? min(num_to_select, n_members - 1)   // tournament tops out one short of the population
		: min(num_to_select, n_members);
	if (n_members < 2)
		n_distinct = 0;                       // nothing to hold a tournament between
	n_distinct = max(n_distinct, 0);

	while ((int)selected_members.size() < n_distinct)
	{
		// FIRST, not last. This used to sit at the bottom of the loop, below two `continue`s,
		// so on the one path that actually spins - both draws already selected - it was never
		// reached and the guard could not fire. A bound that the stuck case skips is not a
		// bound.
		tries++;
		if (tries > 1000000000)
			throw_moea_error("selection process appears to be stuck in an infinite loop...");

		working_count = member_count;//copy member count index to working count
		// sampled with replacement
		portable_shuffle(working_count, rand_gen); //randomly shuffle working count
		//just take the first two since this should change each time thru
		p1_idx = working_count[0];
		if (selected_members.find(p1_idx) != selected_members.end())
			continue;
		p2_idx = working_count[1];
		if (selected_members.find(p2_idx) != selected_members.end())
			continue;
		s1 = real_names[p1_idx];
		s2 = real_names[p2_idx];
		if (_mattype==MouMateType::TOURNAMENT)
		{
			int winner = objectives.compare_two(s1, s2, get_envtype()) ? p1_idx : p2_idx;
			selected_members.emplace(winner);
			selected_order.push_back(winner);
		}
		else if (_mattype == MouMateType::RANDOM)
		{
			selected_members.emplace(p1_idx);
			selected_order.push_back(p1_idx);
			if ((int)selected_members.size() == n_distinct)
				break;
			selected_members.emplace(p2_idx);
			selected_order.push_back(p2_idx);
		}
		else
		{
			throw_moea_error("selector error: unrecognized MouMatingType, should be 'random' or 'tournament'");
		}
	}
	vector<int> members = selected_order;

	// Callers index selected[0..num_to_select-1] unconditionally, so the contract is a
	// fixed-LENGTH result - clamping the count alone would just move the hang to an
	// out-of-bounds read. Where the population cannot supply that many distinct members, pad
	// by sampling from the ones it did supply, with replacement, which is what the comment
	// above has always claimed this does. A repeated parent gives the DE generator a zero
	// difference term, and its own (x - y) check already treats that as a candidate to skip.
	while ((int)members.size() < num_to_select)
	{
		if (members.empty())
			members.push_back(0);             // degenerate: a single-member population
		else
			members.push_back(members[uniform_int_draws(1, 0, (int)members.size() - 1, rand_gen)[0]]);
	}
	return members;
}

/**
 * @brief Generate sbx population.
 *
 * @param num_members Description.
 * @param _dp Description.
 *
 * @return Description.
 */
ParameterEnsemble MOEA::generate_sbx_population(int num_members, ParameterEnsemble& _dp)
{
	message(1, "generating SBX population of size", num_members);

	_dp.transform_ip(ParameterEnsemble::transStatus::NUM);

	vector<int> r_int_vec;
	vector<double> rnds;
	
	for (int i = 0; i < dv_names.size(); i++)
		r_int_vec.push_back(i);

	double org_crossover_probability = pest_scenario.get_pestpp_options().get_mou_crossover_probability();
	double crossover_distribution_index = 10.0;
	double crossover = org_crossover_probability;
	int i_member = 0;
	int p1_idx, p2_idx;
	Eigen::MatrixXd new_reals(num_members, _dp.shape().second);
	new_reals.setZero();
	pair<Eigen::VectorXd, Eigen::VectorXd> children;
	vector<string> new_member_names;
	vector<int> selected;
	ofstream& lin = file_manager.get_ofstream(lineage_tag);
	vector<string> real_names = _dp.get_real_names();
	vector<string> _dv_names = _dp.get_var_names();
	string new_name;

	//bounds for every column in dp, not just the dec vars: dp can also hold adjustable pars
	//that are not dec vars, and a missing name read as bounds of 0 and 0
	Parameters lbnd = pest_scenario.get_ctl_parameter_info().get_low_bnd(_dp.get_var_names());
	Parameters ubnd = pest_scenario.get_ctl_parameter_info().get_up_bnd(_dp.get_var_names());
	pest_scenario.get_base_par_tran_seq().ctl2numeric_ip(lbnd);
	pest_scenario.get_base_par_tran_seq().ctl2numeric_ip(ubnd);
	Eigen::VectorXd parent1, parent2;
	int tries = 0;
	_dp.update_var_map();
	map<string, int> var_map = _dp.get_var_map();
	bool adaptive_cr = false;
	if (var_map.find(CR_NAME) != var_map.end())
		adaptive_cr = true;
	map<string,string> primary_parent_map;
	while (i_member < num_members)
	{
		selected = selection(2, _dp, get_mattype());
		p1_idx = selected[0];
		p2_idx = selected[1];

		//generate two children thru cross over
		parent1 = _dp.get_real_vector(p1_idx);
		parent2 = _dp.get_real_vector(p2_idx);
		if ((parent1 - parent2).squaredNorm() < epsilon)
			continue;
		if (adaptive_cr)
		{
			if (uniform_draws(1, 0.0, 1.0, rand_gen)[0] > 0.1)
			{
				if (uniform_draws(1, 0.0, 1.0, rand_gen)[0] > 0.5)
					crossover = parent1[var_map[CR_NAME]];
				else
					crossover = parent2[var_map[CR_NAME]];
			}
			else
				crossover = org_crossover_probability;
		}
		children = sbx_new(crossover, crossover_distribution_index, parent1, parent2,_dv_names, lbnd,ubnd);

		//put the two children into the child population
		new_reals.row(i_member) = children.first;
		new_name = get_new_member_name("sbx");
		write_lineage(lin, new_name, vector<string>{real_names[p1_idx], real_names[p2_idx]});
		new_member_names.push_back(new_name);
		//both children need a parent for their per-member fixed values, not just the second
		primary_parent_map[new_name] = real_names[p1_idx];
		//cout << i_member << "," << p1_idx << "," << p2_idx << new_names[new_names.size() - 1] << endl;
		i_member++;
		if (i_member >= num_members)
			break;
		new_reals.row(i_member) = children.second;
		new_name = get_new_member_name("sbx");
		write_lineage(lin, new_name, vector<string>{real_names[p1_idx], real_names[p2_idx]});
		new_member_names.push_back(new_name);
		primary_parent_map[new_name] = real_names[p1_idx];
		//cout << i_member << "," << p1_idx << "," << p2_idx << new_names[new_names.size() -1] << endl;
		i_member++;
		tries++;
		if (tries > 1000000)
			throw_moea_error("sbx appears to be stuck in an infinite loop");
	}
		
	ParameterEnsemble tmp_dp(&pest_scenario, &rand_gen, new_reals, new_member_names, _dp.get_var_names());
	tmp_dp.set_trans_status(ParameterEnsemble::transStatus::NUM);

	//if (find(get_gen_types().begin(),get_gen_types().end(),MouGenType::PM) == get_gen_types().end())
	gauss_mutation_ip(tmp_dp);
	//generate_pm_population(tmp_dp.shape().first, tmp_dp);
	
	tmp_dp.enforce_bounds(performance_log,false);
    if (_dp.get_fixed_info().get_map_size() > 0) {
        vector<string> fi_fixed_names = _dp.get_fixed_info().get_fixed_names();
        tmp_dp.get_fixed_info().set_fixed_names(fi_fixed_names);
        map<string, double> fi;
        for (auto &p : primary_parent_map) {
            fi = _dp.get_fixed_info().get_real_fixed_values(p.second);
            tmp_dp.get_fixed_info().add_realization(p.first, fi);
        }
    }
	return tmp_dp;
}

/**
 * @brief Save pi constraints.
 *
 * @param _dp Description.
 * @param pinames Description.
 *
 * @return Description.
 */
Ensemble MOEA::save_pi_constraints(ParameterEnsemble &_dp, vector<string> &pinames)
{
	//check if there are prior info equations
	//if (constraints.num_pi_constraints() > 0)
	//	{
		// get the parameter and realization names
		vector<string> parnames;
		parnames = _dp.get_var_names();
		vector<string> realnames;
		realnames = _dp.get_real_names();

		// empty Parameters and parvals vector for populating later
		Parameters pars;
		Eigen::VectorXd parvals;

		// pi obj for later
		PriorInformation constraints_pi = pest_scenario.get_prior_info();

		//Instantiate an empty Ensemble class with reserved row and col names
		Ensemble pioe(&pest_scenario);
		pioe.reserve(realnames,pinames);
		//pioe.update_var_map();
		Eigen::MatrixXd piX(realnames.size(),pinames.size());

		//piX.resize(realnames.size(),pinames.size());

		int i = 0;
		for (auto &real : realnames)
			{
			// get Parameters for each realization
			parvals = _dp.get_real_vector(real);
			pars.update_without_clear(parnames,parvals);

			Eigen::VectorXd pivals;
			pivals.resize(pinames.size());
			int j = 0;
			//loop over pi_constraint_names
			for (auto &piname : pinames)
				{
				PriorInformationRec pi_rec = constraints_pi.get_pi_rec(piname);

				pair<double,double> pi_sim_resid = pi_rec.calc_sim_and_resid(pars);
				// update the matrix
				piX(i,j) = pi_sim_resid.first;
				j++;
				}
			i++;
			}
	pioe.update_var_map();
	pioe.from_eigen_mat(piX,realnames,pinames);

	//}
	pioe.update_var_map();
	return pioe;
}


/**
 * @brief Save populations.
 *
 * @param _dp Description.
 * @param _op Description.
 * @param tag Description.
 * @param force_save Description.
 */
void MOEA::save_populations(ParameterEnsemble& _dp, ObservationEnsemble& _op, string tag, bool force_save)
{
	
	stringstream ss;
	string fname;
    _dp.reset_org_real_names();
	ss << file_manager.get_base_filename();
	if (tag.size() > 0)
	{
		ss << "." << tag;
	}
	ss << "." << dv_pop_file_tag;
	if (pest_scenario.get_pestpp_options().get_save_binary())
	{
        if (pest_scenario.get_pestpp_options().get_save_dense())
        {
            ss << ".bin";
            _dp.to_dense(ss.str());
        }
        else {
            ss << ".jcb";
            _dp.to_binary(ss.str());
        }
	}
	else
	{
		ss << ".csv";
		_dp.to_csv(ss.str());
	}
	string name = ss.str();
	ss.str("");
	ss << "saved decision variable population of size " << _dp.shape().first << " X " << _dp.shape().second << " to '" << name << "'";
	message(1, ss.str());
	ss.str("");
	if (((pest_scenario.get_pestpp_options().get_mou_save_population_every() > 0) && (iter % pest_scenario.get_pestpp_options().get_mou_save_population_every() == 0)) || (iter == pest_scenario.get_control_info().noptmax) || (force_save))
	{
		ss << file_manager.get_base_filename() << "." << iter;
		if (tag.size() > 0)
		{
			ss << "." << tag;
		}
		ss << "." << dv_pop_file_tag;
		if (pest_scenario.get_pestpp_options().get_save_binary()) {
            if (pest_scenario.get_pestpp_options().get_save_dense()) {
                ss << ".bin";
                _dp.to_dense(ss.str());
            } else {
                ss << ".jcb";
                _dp.to_binary(ss.str());
            }
        }
		else
		{
			ss << ".csv";
			_dp.to_csv(ss.str());
		}
		string name = ss.str();
		ss.str("");
		ss << "saved generation-specific decision variable population of size " << _dp.shape().first << " X " << _dp.shape().second << " to '" << name << "'";
		message(1, ss.str());
	}

	// record prior information constraint obs names
	vector<string> pinames;
	pinames = constraints.get_pi_constraint_names();
	// remove __risk__ from pinames
	pinames.erase(std::remove(pinames.begin(), pinames.end(), "_RISK_"), pinames.end());

	if (pinames.size() >0)
	{
		Ensemble _dpi= save_pi_constraints(_dp, pinames);

		ss.str("");
		ss << file_manager.get_base_filename();
		if (tag.size() > 0)
		{
			ss << "." << tag;
		}

		ss << "." << pi_pop_file_tag;
		if (pest_scenario.get_pestpp_options().get_save_binary())
		{
			if (pest_scenario.get_pestpp_options().get_save_dense())
			{
				ss << ".bin";
				_dpi.to_dense(ss.str());
			}
			else {
				ss << ".jcb";
				_dpi.to_binary(ss.str());
			}
		}
		else
		{
			ss << ".csv";
			_dpi.to_csv(ss.str());
		}
		string name = ss.str();
		ss.str("");
		ss << "saved prior information population of size " << _dpi.shape().first << " X " << _dpi.shape().second << " to '" << name << "'";
		message(1, ss.str());
		ss.str("");
		if (((pest_scenario.get_pestpp_options().get_mou_save_population_every() > 0) && (iter % pest_scenario.get_pestpp_options().get_mou_save_population_every() == 0)) || (iter == pest_scenario.get_control_info().noptmax) || (force_save))
		{
			ss << file_manager.get_base_filename() << "." << iter;
			if (tag.size() > 0)
			{
				ss << "." << tag;
			}
			ss << "." << pi_pop_file_tag;
			if (pest_scenario.get_pestpp_options().get_save_binary()) {
				if (pest_scenario.get_pestpp_options().get_save_dense()) {
					ss << ".bin";
					_dpi.to_dense(ss.str());
				} else {
					ss << ".jcb";
					_dpi.to_binary(ss.str());
				}
			}
			else
			{
				ss << ".csv";
				_dpi.to_csv(ss.str());
			}
			string name = ss.str();
			ss.str("");
			ss << "saved generation-specific prior information population of size " << _dpi.shape().first << " X " << _dpi.shape().second << " to '" << name << "'";
			message(1, ss.str());
		}
	}


	ss.str("");
	ss << file_manager.get_base_filename();
	if (tag.size() > 0)
	{
		ss << "." << tag;
	}
	ss << "." << obs_pop_file_tag;
	if (pest_scenario.get_pestpp_options().get_save_binary())
	{
        if (pest_scenario.get_pestpp_options().get_save_dense())
        {
            ss << ".bin";
            _op.to_dense(ss.str());
        }
        else {
            ss << ".jcb";
            _op.to_binary(ss.str());
        }
	}
	else
	{
		ss << ".csv";
		_op.to_csv(ss.str());
	}
	name = ss.str();
	ss.str("");
	ss << "saved observation population of size " << _op.shape().first << " X " << _op.shape().second << " to '" << name << "'";
	message(1, ss.str());

	if ((pest_scenario.get_pestpp_options().get_mou_save_population_every() > 0) && (iter % pest_scenario.get_pestpp_options().get_mou_save_population_every() == 0))
	{
		ss.str("");
		ss << file_manager.get_base_filename() << "." << iter;
		if (tag.size() > 0)
		{
			ss << "." << tag;
		}
		ss << "." << obs_pop_file_tag;
		if (pest_scenario.get_pestpp_options().get_save_binary())
		{
            if (pest_scenario.get_pestpp_options().get_save_dense())
            {
                ss << ".bin";
                _op.to_dense(ss.str());
            }
            else {
                ss << ".jcb";
                _op.to_binary(ss.str());
            }
		}
		else
		{
			ss << ".csv";
			_op.to_csv(ss.str());
		}
		name = ss.str();
		ss.str("");
		ss << "saved generation-specific observation population of size " << _op.shape().first << " X " << _op.shape().second << " to '" << name << "'";
		message(1, ss.str());
	}

}

/**
 * @brief Get new member name.
 *
 * @param tag Description.
 *
 * @return Description.
 */
string MOEA::get_new_member_name(string tag)
{
	stringstream ss;
	ss << "gen=" << iter+restart_iter_offset << "_member=" << member_count;
	if (tag.size() > 0)
	{
		ss << "_" << tag;
	}
	member_count++;
	return pest_utils::upper_cp(ss.str());
}

/**
 * @brief Sbx.
 *
 * @param probability Description.
 * @param di Description.
 * @param idx1 Description.
 * @param idx2 Description.
 *
 * @return Description.
 */
pair<Eigen::VectorXd, Eigen::VectorXd> MOEA::sbx(double probability, double di, int idx1, int idx2)
{
	int i;
	//double rnd1, rnd2, rnd3, rnd4;
	vector<double> rnds;
	double y1, y2, yL, yu;
	double c1, c2;
	double alpha, beta, betaq;
	double valueX1, valueX2, valueX1initial, valueX2initial;
	const double EPS = 1.0e-14;
	// get parents from dp
	Eigen::VectorXd x1 = dp.get_eigen_ptr()->row(idx1); // parent #1
	Eigen::VectorXd x2 = dp.get_eigen_ptr()->row(idx2); // parent #2
	// initialize offspring
	Eigen::VectorXd offs1(x1.size()); // ofspring #1
	Eigen::VectorXd offs2(x2.size()); // offspring #2

	//ZQ: get upper and lower bounds for each variable
	vector<string> var_names = dp.get_var_names();
	string vname;
	Parameters lbnd = pest_scenario.get_ctl_parameter_info().get_low_bnd(var_names);
	Parameters ubnd = pest_scenario.get_ctl_parameter_info().get_up_bnd(var_names);
	pest_scenario.get_base_par_tran_seq().ctl2numeric_ip(lbnd);
	pest_scenario.get_base_par_tran_seq().ctl2numeric_ip(ubnd);

	offs1.setZero();
	offs2.setZero();

	int n_var = dv_names.size();
	//can't set all rnds outside of loop or all vars will be treated the same
	rnds = uniform_draws(4, 0.0, 1.0, rand_gen);

	//if (rnds[0] <= probability) 
	if (true)
	{
		for (i = 0; i < n_var; i++) {
			valueX1 = x1[i];
			valueX2 = x2[i];
			valueX1initial = valueX1;
			valueX2initial = valueX2;
			vname = var_names[i];
			// cout << "valueX1 "<<valueX1<<" valueX2 "<<valueX2<<std::endl;
			if (rnds[1] <= 0.5) {
				if (fabs(valueX1 - valueX2) > EPS) {

					if (valueX1 < valueX2) {
						y1 = valueX1;
						y2 = valueX2;
					}
					else {
						y1 = valueX2;
						y2 = valueX1;
					} // if                       

					yL = lbnd[vname];
					yu = ubnd[vname];

					//cout << yL << " " << yu << endl;
					//cout <<"yL "<< yL << " yu "<<yu<<endl;

					beta = 1.0 + (2.0 * (y1 - yL) / (y2 - y1));
					//cout <<"beta "<< beta<<endl;
					alpha = 2.0 - pow(beta, -(di + 1.0));
					//cout <<"alpha "<< beta<<endl;
					//cout <<"distributionIndex_ "<< distributionIndex_<<endl;
					if (rnds[2] <= (1.0 / alpha)) {
						betaq = pow((rnds[2] * alpha), (1.0 / (di + 1.0)));
					}
					else {
						betaq = pow((1.0 / (2.0 - rnds[2] * alpha)), (1.0 / (di + 1.0)));
					} // if
					//cout <<"betaq "<< betaq<<endl;
					//cout <<"rand "<< rand<<endl;
					c1 = 0.5 * ((y1 + y2) - betaq * (y2 - y1));
					beta = 1.0 + (2.0 * (yu - y2) / (y2 - y1));
					alpha = 2.0 - pow(beta, -(di + 1.0));
					//cout <<"beta2 "<< beta<<endl;
					//cout <<"alpha2 "<< alpha<<endl;
					if (rnds[2] <= (1.0 / alpha)) {
						betaq = pow((rnds[2] * alpha), (1.0 / (di + 1.0)));
					}
					else {
						betaq = pow((1.0 / (2.0 - rnds[2] * alpha)), (1.0 / (di + 1.0)));
					} // if
					//cout <<"betaq2 "<< betaq<<endl;
					c2 = 0.5 * ((y1 + y2) + betaq * (y2 - y1));

					if (c1 < yL)
						c1 = yL;

					if (c2 < yL)
						c2 = yL;

					if (c1 > yu)
						c1 = yu;

					if (c2 > yu)
						c2 = yu;

					if (rnds[3] <= 0.5)
					{
						if (std::isnan(c2) || std::isnan(c1)) {
							c2 = valueX1initial;
							c1 = valueX2initial;
						}
						offs1[i] = c2;
						offs2[i] = c1;
					}
					else {
						if (std::isnan(c2) || std::isnan(c1)) { // sometimes, c1 or c2 can be nan, so in this case use the values from the parents
							c1 = valueX1initial;
							c2 = valueX2initial;
						}
						offs1[i] = c1;
						offs2[i] = c2;
					}
				}
				else {
					offs1[i] = valueX1;
					offs2[i] = valueX2;
				}
			}
			else {
				offs1[i] = valueX2;
				offs2[i] = valueX1;
			}
		}
	}
	pair<Eigen::VectorXd, Eigen::VectorXd> vec_pair(offs1, offs2);
	return vec_pair;
}


Eigen::VectorXd MOEA::hybrid_pm(Eigen::VectorXd& parent, double mutation_probability, double disrupt_probabilty,
	vector<string>& _dv_names, Parameters& lbnd, Parameters& ubnd)
{
	/*
	On the Disruption-level of Polynomial Mutation for Evolutionary Multi-objective Optimisation Algorithms.

    December 2009Computing and Informatics 29(5):783-800

    SourceDBLP

    Mohammad HamdanMohammad Hamdan
	
	*/
	stringstream ss;
	vector<double> rnds;
	Eigen::VectorXd child = parent; // parent #1
	double delta1, delta2, delta, deltaq1,deltaq2,deltaq;
	string vname;
	double nm = 20;
	for (int i = 0; i < child.size(); i++)
	{
		vname = _dv_names[i];
		rnds = uniform_draws(3, 0.0, 1.0, rand_gen);
		if (rnds[0] < mutation_probability)
		{
			delta1 = (child[i] - lbnd[vname]) / (ubnd[vname] - lbnd[vname]);
			delta2 = (ubnd[vname] - child[i]) / (ubnd[vname] - lbnd[vname]);
			if (rnds[1] > disrupt_probabilty)
				delta = min(delta1, delta2);
			else
			{
				if (rnds[2] <= 0.5)
					delta = delta1;
				else
					delta = delta2;
			}
			deltaq1 = pow((2.0 * rnds[2]) + ((1.0 - (2.0 * rnds[2])) * pow(1 - delta, nm + 1.0)), (1.0 / (nm + 1))) - 1.0;
			deltaq2 = 1.0 - pow((2.0 * (1 - rnds[2])) + (2.0 * (rnds[2] - 0.5) * pow(1 - delta, nm + 1.0)), 1.0 / (nm + 1));
			if (rnds[2] <= 0.5)
			{
				deltaq = deltaq1;
			}
			else
			{
				deltaq = deltaq2;
			}
			child[i] = child[i] + (deltaq * (ubnd[vname] - lbnd[vname]));

		}
	}
	return child;
}

//pair<Eigen::VectorXd, Eigen::VectorXd> MOEA::sbx_new(double crossover_probability, double di, Eigen::VectorXd& parent1, 
//	Eigen::VectorXd parent2, vector<string>& _dv_names, Parameters& lbnd, Parameters& ubnd)
//{
//
//	stringstream ss;
//	int i;
//	//double rnd1, rnd2, rnd3, rnd4;
//	vector<double> rnds;
//	double lt, ut;
//	double p1, p2, c1, c2;
//	// get parents from dp
//	Eigen::VectorXd child1 = parent1; // parent #1
//	Eigen::VectorXd child2 = parent2; // parent #2
//	string vname;
//	pair<double, double> betas;
//
//	int n_var = _dv_names.size();
//	//can't set all rnds outside of loop or all vars will be treated the same
//	rnds = uniform_draws(4, 0.0, 1.0, rand_gen);
//
//	int tries = 0;
//	double abs_diff;
//	while (true)
//	{
//		
//		child1 = parent1; 
//		child2 = parent2; 
//		for (i = 0; i < n_var; i++)
//		{
//			rnds = uniform_draws(1, 0.0, 1.0, rand_gen);
//			p1 = parent1[i];
//			p2 = parent2[i];
//			vname = _dv_names[i];
//			if (rnds[0] <= crossover_probability)
//			{
//				abs_diff = abs(p1 - p2);
//				if (abs_diff < epsilon)
//					abs_diff = 1e-10;
//				lt = (p1 + p2 + (2 * lbnd[vname]))/abs_diff;
//				ut = ((2. * ubnd[vname]) - p1 - p2) / abs_diff;
//				lt = max(lt, 1.0);
//				ut = max(ut, 1.0);
//				/*if (lt < 0)
//					throw_moea_error("sbx error: lower transform bound less than zero");
//				if (ut < 0)
//				*/	//throw_moea_error("sbx error: upper transform bound less than zero");
//				betas = get_betas(lt, ut, di);
//				c1 = 0.5 * ((p1 + p2) - betas.first * abs_diff);
//				c2 = 0.5 * ((p1 + p2) - betas.second * abs_diff);
//				if (isnan(c1))
//				{
//					ss.str("");
//					ss << "sbx error: denormal value generated for " << vname << ", beta1: " << betas.first << ", lt:" << lt << ", ut: " << ut << ", v1:" << p1 << ", v2: " << p2;
//					throw_moea_error(ss.str());
//				}
//				if (isnan(c2))
//				{
//					ss.str("");
//					ss << "sbx error: denormal value generated for " << vname << ", beta2: " << betas.second << ", lt:" << lt << ", ut: " << ut << ", v1:" << p1 << ", v2: " << p2;
//					throw_moea_error(ss.str());
//				}
//				child1[i] = c1;
//				child2[i] = c2;
// 			}
//		}
//		tries++;
//		if (tries > 10000000)
//			throw_moea_error("sbx generation process appears to be stuck in an infinite loop...");
//		//hack alert - we dont wanna waste time with identical solutions, so we will keep trying 
//		//until both child1 and child2 are different from parents - evolution!
//		if ((parent1 - child1).squaredNorm() < epsilon)
//			continue;
//		else if ((parent2 - child2).squaredNorm() < epsilon)
//			continue;
//		else
//			break;
//			
//	}
//	
//	return pair<Eigen::VectorXd, Eigen::VectorXd>(child1, child2);
//
//}

pair<Eigen::VectorXd, Eigen::VectorXd> MOEA::sbx_new(double crossover_probability, double di, Eigen::VectorXd& parent1,
	Eigen::VectorXd parent2, vector<string>& _dv_names, Parameters& lbnd, Parameters& ubnd)
{
	/* https://gist.github.com/Tiagoperes/1779d5f1c89bae0cfdb87b1960bba36d */

	stringstream ss;
	vector<double> rnds;
	double p1, p2, c1, c2;
	// get parents from dp
	Eigen::VectorXd child1 = parent1; // parent #1
	Eigen::VectorXd child2 = parent2; // parent #2
	string vname;

	int n_var = _dv_names.size();
	
	int tries = 0;
	double alpha, beta, betaq;
	while (true)
	{

		child1 = parent1;
		child2 = parent2;
		for (int i = 0; i < n_var; i++)
		{
			rnds = uniform_draws(4, 0.0, 1.0, rand_gen);
			p1 = parent1[i];
			p2 = parent2[i];
			vname = _dv_names[i];
			//this uses crossover like de instead of like standard sbx but we need to generate
			//a full child population for testing...
			if (rnds[0] <= crossover_probability)
			{			
				if (abs(p1 - p2) > epsilon)
				{
					get_sbx_child_values(p1, p2, lbnd[vname], ubnd[vname], di, rnds[1], c1, c2);
					child1[i] = c1;
					child2[i] = c2;
				}
			}
		}
		tries++;
		if (tries > 10000000)
			throw_moea_error("sbx generation process appears to be stuck in an infinite loop...");
		//hack alert - we dont wanna waste time with identical solutions, so we will keep trying 
		//until both child1 and child2 are different from parents - evolution!
		if ((parent1 - child1).squaredNorm() < epsilon)
			continue;
		else if ((parent2 - child2).squaredNorm() < epsilon)
			continue;
		else
			break;

	}
	return pair<Eigen::VectorXd, Eigen::VectorXd>(child1, child2);

}

/**
 * @brief Get sbx child values.
 *
 * @param p1 Description.
 * @param p2 Description.
 * @param lbnd Description.
 * @param ubnd Description.
 * @param eta Description.
 * @param rnd Description.
 * @param c1 Description.
 * @param c2 Description.
 */
void MOEA::get_sbx_child_values(const double& p1, const double& p2, const double& lbnd, const double& ubnd, const double& eta, double& rnd, double& c1, double& c2)
{
	double y1 = min(p1, p2);
	double y2 = max(p1, p2);
	double beta = 1.0 + (2.0 * (y1 - lbnd) / (y2 - y1));
	double alpha = 2.0 - pow(beta, -1.0 * (eta + 1));
	double betaq;
	
	if (rnd <= (1.0 / alpha))
	{
		betaq = pow((rnd * alpha), (1.0 / (eta + 1.0)));
	}
	else
	{
		betaq = pow((1.0 / (2.0 - rnd * alpha)), (1.0 / (eta + 1.0)));
	}
	c1 = 0.5 * ((y1 + y2) - betaq * (y2 - y1));
	c1 = max(lbnd, c1);
	c1 = min(ubnd, c1);

	beta = 1.0 + (2.0 * (ubnd - y2) / (y2 - y1));
	alpha = 2.0 - pow(beta, -1.0 * (eta + 1.0));
	if (rnd <= (1.0 / alpha))
	{
		betaq = pow((rnd * alpha), (1.0 / (eta + 1.0)));
	}
	else
	{
		betaq = pow((1.0 / (2.0 - (rnd * alpha))), (1.0 / (eta + 1.0)));
	}
	//the second child sits above the midpoint (plus betaq), the first below it
	c2 = 0.5 * ((y1 + y2) + betaq * (y2 - y1));
	c2 = max(lbnd, c2);
	c2 = min(ubnd, c2);


}
/**
 * @brief Get betas.
 *
 * @param v1 Description.
 * @param v2 Description.
 * @param distribution_index Description.
 *
 * @return Description.
 */
pair<double,double> MOEA::get_betas(double v1, double v2, double distribution_index)
{
	stringstream ss;
	bool are_close = false;
	if (abs(v1 - v2) <= epsilon)
		are_close = true;
	double p1,p2,u1,u2,b1,b2;	
	vector<double> rands = uniform_draws(2, 0.0, 1.0,rand_gen);
	if (are_close)
		p1 = 1., p2 = 1.;
	else
	{
		p1 = 1. - (1. / (2. * pow(v1, distribution_index)));
		p2 = 1. - (1. / (2. * pow(v2, distribution_index)));
	}
	u1 = p1 * rands[0];
	u2 = p2 * rands[1];
	if (u1 <= 0.5)
	{
		b1 = pow((2. * u1), (1. / distribution_index + 1));
	}
	else
	{
		b1 = pow((1. / (2. - (2. * u1))), (1.0 / (distribution_index + 1)));
	}
	if (u2 <= 0.5)
	{
		b2 = pow((2. * u2), (1. / distribution_index + 1));
	}
	else
	{
		b2 = pow((1. / (2. - (2. * u2))), (1.0 / (distribution_index + 1)));
	}

	if (isnan(b1))
	{
		ss.str("");
		ss << "sbx error: denormal beta1 generated: v1:" << v1 << ", v2:" << v2 << ", rand: "<< rands[0] << ", p1:" << p1 << ", p2: " << p2 << ", u1:" << u1 << ", u2: " << u2;
		throw_moea_error(ss.str());
	}
	if (isnan(b2))
	{
		ss.str("");
		ss << "sbx error: denormal beta1 generated: v1:" << v1 << ", v2:" << v2 << ", rand: " << rands[1] << ", p1:" << p1 << ", p2: " << p2 << ", u1:" << u1 << ", u2: " << u2;
		throw_moea_error(ss.str());
	}

	return pair<double, double>(b1, b2);

}

/**
 * @brief Gauss mutation ip.
 *
 * @param _dp Description.
 */
void MOEA::gauss_mutation_ip(ParameterEnsemble& _dp)
{
	/* 
	Information Sciences, Vol. 133/3-4, pp. 229-247 (2001.5)
	Search Space Boundary Extension Method inReal-Coded Genetic Algorithms
	Shigeyoshi Tsutsui* and David E. Goldberg**
	*/

	double org_mutation_probability = pest_scenario.get_pestpp_options().get_mou_mutation_probability();
	if (org_mutation_probability < 0.0)
		org_mutation_probability = 1.0 / _dp.shape().second;

	_dp.transform_ip(ParameterEnsemble::transStatus::NUM);
	_dp.update_var_map();
	map<string, int> var_map = _dp.get_var_map();
	bool adaptive_mr = false;
	if (var_map.find(MR_NAME) != var_map.end())
		adaptive_mr = true;
	vector<string> var_names =_dp.get_var_names();
	string vname;
	Parameters lbnd = pest_scenario.get_ctl_parameter_info().get_low_bnd(var_names);
	Parameters ubnd = pest_scenario.get_ctl_parameter_info().get_up_bnd(var_names);
	pest_scenario.get_base_par_tran_seq().ctl2numeric_ip(lbnd);
	pest_scenario.get_base_par_tran_seq().ctl2numeric_ip(ubnd);
	Eigen::VectorXd indiv;
	vector<double> rnds;
	double mut_val;
	Eigen::MatrixXd reals = _dp.get_eigen();
	double mutation_probability = org_mutation_probability;
	for (int i = 0; i < _dp.shape().first; i++)
	{
		indiv = reals.row(i);
		if (adaptive_mr)
		{
			if (uniform_draws(1, 0.0, 1.0, rand_gen)[0] > 0.1)
				mutation_probability = org_mutation_probability;
			else
				mutation_probability = org_mutation_probability;

		}
		for (int var = 0; var < var_names.size(); var++)
		{
			vname = var_names[var];
			rnds = uniform_draws(2, 0.0, 1.0, rand_gen);
			if (rnds[0] <= mutation_probability)
			{
				mut_val = draw_standard_normal(rand_gen) * (ubnd[vname] - lbnd[vname]) / 10.0;
				indiv[var] += mut_val;
			}
		} 
		reals.row(i) = indiv;	
	}
	_dp.set_eigen(reals);
}



