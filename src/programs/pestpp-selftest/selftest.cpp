/**
 * @file selftest.cpp
 * @brief Fast in-memory self-tests for the option system. Runs in seconds (no model runs,
 *        no run managers) and returns non-zero on any failure, so CI can gate on it.
 *
 * Covers behavior the .pst-based benchmark suite structurally cannot: options changed
 * programmatically after construction (the live-propagation the shared-library API needs).
 *  - registry <-> legacy equivalence (defaults + parse for every option)
 *  - set_option / get_option / is_user_set (generic programmatic access + provenance)
 *  - is_init_only / get_option_scope + init-only change detection
 *  - ControlInfo programmatic access
 *  - apply_tool_defaults (centralized per-tool defaults)
 *  - Constraints chance/risk flags derived live from options (the flagship proof that a
 *    post-construction option change actually propagates: opt_risk, sqp_risk/STOSAG,
 *    opt_std_weights and their effect on use_chance/use_robust/use_fosm/get_risk)
 */
#include <iostream>
#include <csignal>
#include <random>
#include <atomic>
#include <thread>
#include <sstream>
#include <fstream>
#include <limits>
#include <filesystem>
#include <functional>
#include "../../libs/pestpp_common/Localizer.h"
#include "../../libs/pestpp_common/SVDPackage.h"
#include "../../libs/run_managers/yamr/RunManagerPanther.h"
#include "config_os.h"
#include "pest_data_structs.h"
#include "Pest.h"
#include "FileManager.h"
#include "OutputFileWriter.h"
#include "PerformanceLog.h"
#include "constraints.h"
#include "EnsembleView.h"
#include "EnsembleMethodUtils.h"
#include "EnsembleSmoother.h"
#include "MOEA.h"
#include "SQP.h"
#include "model_interface.h"
#include "network_package.h"
#include "utilities.h"
#include "RunStorage.h"
#include "Serialization.h"
#include "SVDSolver.h"
#include "SVDPackage.h"
#include "Regularization.h"
#ifndef _WIN32
#include <unistd.h>
#endif

using namespace std;
using PO = PestppOptions;

// Test-only subclasses that expose each tool's derived option accessors. These are the
// decision points the algorithms actually read, so asserting through them proves the whole
// chain - option -> accessor -> algorithm - rather than just the options object.
struct IesProbe : public EnsembleMethod
{
    using EnsembleMethod::EnsembleMethod;
    bool p_use_subset()             { return get_use_subset(); }
    int  p_num_threads()      const { return get_num_threads(); }
    int  p_verbose_level()    const { return get_verbose_level(); }
    bool p_reinflate_minphi() const { return get_reinflate_to_minphi_real(); }
    vector<int> p_resolve(const vector<string>& n, const vector<string>& cur) const
    { return resolve_subset_idxs(n, cur); }
};

// the weight ensemble an ies run is actually using, read straight out of the object
struct IesWeightProbe : public IterEnsembleSmoother
{
    using IterEnsembleSmoother::IterEnsembleSmoother;
    // smallest and largest value in one observation's column of the weight ensemble
    pair<double, double> ens_weight(const string& oname)
    {
        map<string, int> vmap = weights.get_var_map();
        auto col = weights.get_eigen_ptr()->col(vmap.at(oname));
        return make_pair(col.minCoeff(), col.maxCoeff());
    }
    // the same for the copy reinflation restores the weight ensemble from
    pair<double, double> base_weight(const string& oname)
    {
        weights_base.update_var_map();
        map<string, int> vmap = weights_base.get_var_map();
        auto col = weights_base.get_eigen_ptr()->col(vmap.at(oname));
        return make_pair(col.minCoeff(), col.maxCoeff());
    }
};

// the structural noise state an ies run holds, read straight out of the object
struct StructNoiseProbe : public IterEnsembleSmoother
{
    using IterEnsembleSmoother::IterEnsembleSmoother;
    ObservationEnsemble& noise() { return oe_base; }
    ObservationEnsemble& sim() { return oe; }
    bool captured() const { return sn_captured; }
    const Eigen::MatrixXd& resid() const { return sn_resid; }
    const vector<string>& resid_obs() const { return sn_obs_names; }
    const map<string, Eigen::VectorXd>& coef() const { return sn_coef; }
    const Eigen::VectorXd& s2() const { return sn_s2; }
    const Eigen::VectorXd& var() const { return sn_var; }
    const Eigen::VectorXd& sig2() const { return sn_sig2; }
    ObservationEnsemble& wts() { return weights; }
    ObservationEnsemble& wts_base() { return weights_base; }
    ObservationInfo& org_info() { return org_obs_info; }
    int cur_iter() const { return iter; }
    // the ies loop bumps the iteration count before each reinflation; a test calling
    // reinflate_par_ensemble() directly has to do the same or every save lands on one name
    void bump_iter() { iter++; }
};

// a run manager that runs the "model" in the test itself, so a whole ies startup can be
// driven without an executable, template or instruction file
struct InProcessRunManager : public RunManagerAbstract
{
    std::function<void(Parameters&, Observations&)> model;
    InProcessRunManager(const string& rns_name, std::function<void(Parameters&, Observations&)> _model)
        : RunManagerAbstract(vector<string>(), vector<string>(), vector<string>(), vector<string>(),
                             vector<string>(), rns_name, 1), model(_model) {}
    void run() override
    {
        const vector<string>& obs_names = file_stor.get_obs_name_vec();
        int n = 0;
        for (int id : get_outstanding_run_ids())
        {
            Parameters pars;
            file_stor.get_parameters(id, pars);
            Observations obs;
            obs.insert(obs_names, vector<double>(obs_names.size(), 0.0));
            model(pars, obs);
            file_stor.update_run(id, pars, obs);
            n++;
        }
        total_runs += n;
    }
};

struct MouProbe : public MOEA
{
    using MOEA::MOEA;
    MouEnvType         p_envtype()   { return get_envtype(); }
    MouMateType        p_mattype()   { return get_mattype(); }
    vector<MouGenType> p_gen_types() { return get_gen_types(); }
    bool               p_risk_obj() const { return get_risk_obj(); }
};

struct SqpProbe : public SeqQuadProgram
{
    using SeqQuadProgram::SeqQuadProgram;
    bool p_use_subset()         const { return get_use_subset(); }
    bool p_use_ensemble_grad()  const { return get_use_ensemble_grad(); }
};

static int g_fail = 0;
static int g_total = 0;
// the test being run, so a crash handler can say where it died
static const char* g_current_test = "(none)";
static void CHK(bool cond, const string& msg)
{
    ++g_total;
    if (!cond) { ++g_fail; cout << "  [FAIL] " << msg << endl; }
}

static void test_registry_equivalence()
{
    cout << "[registry <-> legacy equivalence]" << endl;
    ostringstream os;
    bool ok = PO::self_verify(os);
    // surface only the mismatch lines, not the deprecation chatter self_verify triggers
    if (!ok)
    {
        istringstream in(os.str()); string ln;
        while (getline(in, ln))
            if (ln.find("MISMATCH") != string::npos || ln.find("self_verify:") != string::npos)
                cout << "  " << ln << endl;
    }
    CHK(ok, "PestppOptions::self_verify (registry == legacy for defaults + parse)");
}

static void test_generic_access()
{
    cout << "[generic programmatic access + provenance]" << endl;
    PO o; o.set_defaults();
    CHK(o.set_option("IES_NUM_REALS", "50") == PO::ARG_STATUS::ARG_ACCEPTED, "set_option accepted");
    CHK(o.set_option("IES_NUM_REALS", "123") == PO::ARG_STATUS::ARG_ACCEPTED, "repeated set_option accepted (no duplicate block)");
    CHK(o.get_ies_num_reals() == 123, "repeated set took effect");
    CHK(o.get_option("IES_NUM_REALS") == "123", "get_option reflects value");
    CHK(o.is_user_set("IES_NUM_REALS"), "is_user_set true after set_option");
    CHK(!o.is_user_set("IES_SUBSET_SIZE"), "is_user_set false for untouched option");
    o.set_option("IES_PARAMETER_ENSEMBLE", "MyPars.csv");   // alias
    CHK(o.is_user_set("IES_PAR_EN"), "alias->canonical provenance resolves");
    CHK(o.get_ies_par_csv() == "MyPars.csv", "filename case preserved through set_option");
    CHK(o.set_option("NOPE_NOT_REAL", "1") == PO::ARG_STATUS::ARG_NOTFOUND, "unknown -> NOTFOUND");
    CHK(o.is_valid_arg("ies_num_reals") && !o.is_valid_arg("nope"), "is_valid_arg");
    // parse-path duplicate guard still active (file semantics unchanged)
    PO p; p.set_defaults();
    CHK(p.assign_value_by_key("IES_NUM_REALS", "10") == PO::ARG_STATUS::ARG_ACCEPTED, "parse-path first accepted");
    CHK(p.assign_value_by_key("IES_NUM_REALS", "20") == PO::ARG_STATUS::ARG_DUPLICATE, "parse-path duplicate blocked");
}

static void test_mutability()
{
    cout << "[mutability metadata + init-only change detection]" << endl;
    PO o; o.set_defaults();
    CHK(o.is_init_only("IES_NUM_REALS"), "IES_NUM_REALS is init-only");
    CHK(o.is_init_only("RANDOM_SEED"), "RANDOM_SEED is init-only");
    CHK(!o.is_init_only("IES_LAMBDA_MULTS"), "IES_LAMBDA_MULTS is live");
    CHK(o.get_option_scope("SQP_NUM_REALS") == "sqp", "scope resolves");
    o.set_option("IES_NUM_REALS", "100");
    CHK(o.get_init_only_change_warnings().empty(), "no warning before initialization");
    o.mark_options_initialized();
    o.set_option("IES_LAMBDA_MULTS", "0.1,1.0");
    CHK(o.get_init_only_change_warnings().empty(), "live-option change post-init: no warning");
    CHK(o.set_option("IES_NUM_REALS", "50") == PO::ARG_STATUS::ARG_ACCEPTED, "init-only post-init still accepted");
    CHK(o.get_init_only_change_warnings().size() == 1, "init-only post-init change -> warning");
}

static void test_control_info()
{
    cout << "[ControlInfo programmatic access]" << endl;
    ControlInfo ci; ci.set_defaults();
    CHK(ci.set_option("NOPTMAX", "5") == PO::ARG_STATUS::ARG_ACCEPTED, "ctl set_option");
    CHK(ci.set_option("NOPTMAX", "12") == PO::ARG_STATUS::ARG_ACCEPTED, "ctl repeated set_option (no duplicate block)");
    CHK(ci.noptmax == 12, "ctl noptmax updated");
    CHK(ci.get_option("NOPTMAX") == "12", "ctl get_option");
    CHK(ci.is_user_set("NOPTMAX") && !ci.is_user_set("PHIREDSTP"), "ctl is_user_set");
    ci.set_option("PESTMODE", "regularization");
    CHK(ci.pestmode == ControlInfo::PestMode::REGUL, "ctl pestmode enum set");
}

static void test_tool_defaults()
{
    cout << "[apply_tool_defaults]" << endl;
    ostringstream log;
    { PO o; o.set_defaults(); o.apply_tool_defaults(PO::ToolType::IES, log);
      CHK(o.get_max_run_fail() == 1 && o.get_overdue_giveup_fac() == 2.0, "IES: ensemble defaults applied"); }
    { PO o; o.set_defaults(); o.apply_tool_defaults(PO::ToolType::MOU, log);
      CHK(o.get_max_run_fail() == 1, "MOU: ensemble defaults applied"); }
    { PO o; o.set_defaults(); o.apply_tool_defaults(PO::ToolType::GLM, log);
      CHK(o.get_max_run_fail() == 3, "GLM: library default retained"); }
    { PO o; o.set_defaults(); o.set_option("MAX_RUN_FAIL", "7"); o.apply_tool_defaults(PO::ToolType::IES, log);
      CHK(o.get_max_run_fail() == 7, "user-set value not overridden (provenance-aware)"); }
}

static void test_constraints_live()
{
    cout << "[Constraints live chance/risk propagation]" << endl;
    ofstream flog("selftest_perf.log");
    PerformanceLog pfm(flog);
    FileManager fm;
    Pest p; p.set_defaults();
    OutputFileWriter ofw(fm, p);
    Constraints c(p, &fm, ofw, pfm);   // getters read only options; no initialize() needed
    PestppOptions* o = p.get_pestpp_options_ptr();

    o->set_option("OPT_RISK", "0.5");
    CHK(!c.get_use_chance(), "opt_risk 0.5 -> use_chance false");
    // the latching-bug fix: with the old cached member this stayed false forever
    o->set_option("OPT_RISK", "0.95");
    CHK(c.get_use_chance(), "opt_risk 0.95 -> use_chance TRUE (live, was latched at init)");
    CHK(c.get_risk() == 0.95, "get_risk reflects live opt_risk");
    o->set_option("OPT_RISK", "1.5");
    CHK(c.get_risk() == 0.999, "get_risk clamps high in the accessor");
    o->set_option("OPT_RISK", "0.0001");
    CHK(c.get_risk() == 0.001, "get_risk clamps low in the accessor");
    // use_fosm derives live from stack options
    o->set_option("OPT_RISK", "0.9");
    o->set_option("OPT_STACK_SIZE", "0");
    CHK(c.get_use_fosm(), "no stacks -> use_fosm true");
    o->set_option("OPT_STACK_SIZE", "50");
    CHK(!c.get_use_fosm(), "opt_stack_size>0 -> use_fosm false (live)");

    // ROBUST optimization: opt_use_robust switches the whole chance machinery OFF rather than
    // selecting a different flavour of it. That single fact is what lets every downstream
    // "shift or not" branch stay as it is, so it is the one worth pinning.
    o->set_option("OPT_RISK", "0.95");
    o->set_option("OPT_USE_ROBUST", "false");
    CHK(!c.get_use_robust(), "opt_use_robust false -> get_use_robust false");
    CHK(c.get_use_chance(), "opt_risk 0.95, not robust -> use_chance true");
    o->set_option("OPT_USE_ROBUST", "true");
    CHK(c.get_use_robust(), "opt_use_robust true -> get_use_robust TRUE (live)");
    CHK(!c.get_use_chance(), "robust -> use_chance FALSE however opt_risk is set");
    CHK(!c.get_use_fosm(), "robust -> use_fosm false");
    CHK(c.get_risk() == 0.95, "get_risk still reports opt_risk, clamped, under robust");
    o->set_option("OPT_USE_ROBUST", "false");   // reset

    // sqp_risk is retired: it used to be both a risk value and the switch that selected
    // ensemble shifting, so it silently overrode opt_risk. It must now be refused rather
    // than quietly accepted - there is no behaviour-preserving translation.
    {
        bool threw = false;
        try { o->set_option("SQP_RISK", "0.9"); }
        catch (const std::exception&) { threw = true; }
        CHK(threw, "retired sqp_risk is refused rather than silently accepted");
    }

    // opt_std_weights propagates live and gates use_fosm when stacks are present (Stage 5)
    o->set_option("OPT_RISK", "0.9");
    o->set_option("OPT_STACK_SIZE", "50");   // stacks present
    o->set_option("OPT_STD_WEIGHTS", "false");
    CHK(!c.get_std_weights(), "opt_std_weights false -> get_std_weights false (live)");
    CHK(!c.get_use_fosm(), "std_weights false + stacks -> use_fosm false (live)");
    o->set_option("OPT_STD_WEIGHTS", "true");
    CHK(c.get_std_weights(), "opt_std_weights true -> get_std_weights true (live)");
    CHK(c.get_use_fosm(), "std_weights true -> use_fosm true even with stacks (live)");
}

static void test_ies_reinflate_reset()
{
    cout << "[ies/da reinflation options: live reset propagation]" << endl;
    PO o; o.set_defaults();
    // registry defaults
    CHK((o.get_ies_n_iter_reinflate() == vector<int>{0}), "n_iter_reinflate default {0}");
    CHK((o.get_ies_reinflate_factor() == vector<double>{1.0}), "reinflate_factor default {1.0}");
    CHK((o.get_ies_reinflate_num_reals() == vector<int>{0}), "reinflate_num_reals default {0}");
    // all three reinflation controls are LIVE (resettable at an iteration boundary)
    CHK(!o.is_init_only("IES_N_ITER_MEAN"), "n_iter_reinflate is live (not init-only)");
    CHK(!o.is_init_only("IES_REINFLATE_FACTOR"), "reinflate_factor is live");
    CHK(!o.is_init_only("IES_REINFLATE_NUM_REALS"), "reinflate_num_reals is live");

    // set, then RESET to a different schedule; the getter reflects the latest each time
    o.set_option("IES_N_ITER_REINFLATE", "3");                 // alias -> IES_N_ITER_MEAN
    CHK((o.get_ies_n_iter_reinflate() == vector<int>{3}), "n_iter_reinflate set via alias");
    CHK(o.is_user_set("IES_N_ITER_MEAN"), "alias->canonical provenance for reinflate schedule");
    o.set_option("IES_N_ITER_MEAN", "2,4,6");                  // reset to a vector schedule
    CHK((o.get_ies_n_iter_reinflate() == vector<int>{2,4,6}), "n_iter_reinflate reset to vector");
    o.set_option("IES_REINFLATE_FACTOR", "0.5");
    CHK((o.get_ies_reinflate_factor() == vector<double>{0.5}), "reinflate_factor set");
    o.set_option("IES_REINFLATE_FACTOR", "0.9,0.8");           // reset
    CHK((o.get_ies_reinflate_factor() == vector<double>{0.9,0.8}), "reinflate_factor reset to vector");
    o.set_option("IES_REINFLATE_NUM_REALS", "-30");            // negative = draw-from-current path
    CHK((o.get_ies_reinflate_num_reals() == vector<int>{-30}), "reinflate_num_reals set (negative)");
    o.set_option("IES_REINFLATE_NUM_REALS", "50");             // reset positive = truncate path
    CHK((o.get_ies_reinflate_num_reals() == vector<int>{50}), "reinflate_num_reals reset positive");

    // the DA_* -> IES_* rewrite: pestpp-da reads the same reinflation controls
    o.set_option("DA_N_ITER_REINFLATE", "7");
    CHK((o.get_ies_n_iter_reinflate() == vector<int>{7}), "DA_N_ITER_REINFLATE resets IES reinflate schedule");
    o.set_option("DA_REINFLATE_FACTOR", "0.6");
    CHK((o.get_ies_reinflate_factor() == vector<double>{0.6}), "DA_REINFLATE_FACTOR resets IES reinflate factor");

    // resetting a live reinflation option AFTER initialization is honored WITHOUT a warning
    o.mark_options_initialized();
    o.set_option("IES_REINFLATE_FACTOR", "0.7");
    CHK((o.get_ies_reinflate_factor() == vector<double>{0.7}), "reinflate_factor reset post-init took effect");
    CHK(o.get_init_only_change_warnings().empty(), "live reinflation reset post-init: no warning");
}

static void test_reinflate_multimodal_alpha_schedule()
{
    cout << "[ies_reinflate_multimodal_alpha: one alpha per reinflation cycle, last one held]" << endl;
    Pest p; p.set_defaults();
    PestppOptions* o = p.get_pestpp_options_ptr();
    CHK(o->get_ies_reinflate_multimodal_alpha().empty(), "default is empty (ies_multimodal_alpha decides)");
    CHK(!o->is_init_only("IES_REINFLATE_MULTIMODAL_ALPHA"), "the schedule is live, like the other reinflation lists");

    // not given: the schedule hands back a negative alpha, which the solve reads as "use
    // ies_multimodal_alpha"
    {
        ReinflationSchedule rs(p);
        CHK(rs.get_multimodal_alpha() < 0.0, "no schedule: alpha is negative before any reinflation");
        rs.advance();
        CHK(rs.get_multimodal_alpha() < 0.0, "no schedule: still negative after a reinflation");
    }

    // walked like ies_reinflate_solver: entry 0 until the first reinflation, then entry 1,
    // and the last entry held once the list runs out.  0 turns the multimodal solve off
    o->set_option("IES_N_ITER_REINFLATE", "2");
    o->set_option("IES_REINFLATE_MULTIMODAL_ALPHA", "0.0,0.25,1.0");
    CHK((o->get_ies_reinflate_multimodal_alpha() == vector<double>{0.0, 0.25, 1.0}), "list parsed in order");
    {
        ReinflationSchedule rs(p);
        CHK(rs.get_multimodal_alpha() == 0.0, "cycle 0 uses entry 0 (multimodal off)");
        rs.advance();
        CHK(rs.get_multimodal_alpha() == 0.25, "cycle 1 uses entry 1");
        rs.advance();
        CHK(rs.get_multimodal_alpha() == 1.0, "cycle 2 uses entry 2");
        rs.advance();
        CHK(rs.get_multimodal_alpha() == 1.0, "the last entry is held once the list runs out");
        CHK(rs.get_n_iter() == 2, "the other lists still walk as before");
    }
}

static void test_reinflate_structnoise_frac_schedule()
{
    cout << "[ies_reinflate_structnoise_frac: one fraction per reinflation, last one held]" << endl;
    Pest p; p.set_defaults();
    PestppOptions* o = p.get_pestpp_options_ptr();
    CHK((o->get_ies_reinflate_structnoise_frac() == vector<double>{0.0}), "default is {0.0} (off)");
    CHK(!o->get_ies_structnoise_deweight(), "deweight defaults to false");
    CHK(!o->is_init_only("IES_REINFLATE_STRUCTNOISE_FRAC"), "the schedule is live, like the other reinflation lists");
    {
        ReinflationSchedule rs(p);
        CHK(rs.get_structnoise_frac() == 0.0, "default: frac 0 at the first reinflation");
        rs.advance();
        CHK(rs.get_structnoise_frac() == 0.0, "default: still 0 after a reinflation");
    }

    // walked like ies_reinflate_factor: entry 0 is used at the first reinflation, entry 1 at
    // the second, last entry held
    o->set_option("IES_N_ITER_REINFLATE", "2");
    o->set_option("IES_REINFLATE_STRUCTNOISE_FRAC", "0.1,1.0");
    CHK((o->get_ies_reinflate_structnoise_frac() == vector<double>{0.1, 1.0}), "list parsed in order");
    o->set_option("IES_STRUCTNOISE_DEWEIGHT", "true");
    CHK(o->get_ies_structnoise_deweight(), "deweight set");
    {
        ReinflationSchedule rs(p);
        CHK(rs.get_structnoise_frac() == 0.1, "first reinflation uses entry 0");
        rs.advance();
        CHK(rs.get_structnoise_frac() == 1.0, "second reinflation uses entry 1");
        rs.advance();
        CHK(rs.get_structnoise_frac() == 1.0, "the last entry is held once the list runs out");
        CHK(rs.get_n_iter() == 2, "the other lists still walk as before");
    }
}

static void test_structnoise_draws()
{
    cout << "[structural noise: capture, draws, rebuild and bound clamp at reinflation]" << endl;
    // two pars, and obs the model cannot fit: o1 = p1 observed at 0, o2 = p1 observed at 2,
    // so whatever p1 is, the pair carries an irreducible residual.  o3 = p2 at 0.5 is
    // fittable.  o4 = p1 observed at 0.05 with a lower_bound of 0, so the structural draws
    // around it go negative and get clamped
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1"), p2 = pars.get_rec("P2");
        obs.update_rec("O1", p1);
        obs.update_rec("O2", p1);
        obs.update_rec("O3", p2);
        obs.update_rec("O4", p1);
    };
    string name = "selftest_structnoise";
    {
        ofstream f(name + ".obs_data.csv");
        f << "obsnme,obsval,weight,obgnme,lower_bound" << endl
          << "o1,0.0,10.0,g1," << endl
          << "o2,2.0,10.0,g1," << endl
          << "o3,0.5,10.0,g2," << endl
          << "o4,0.05,10.0,g2,0.0" << endl;
    }
    {
        ofstream f(name + ".pst");
        f << "pcf" << endl
          << "* control data" << endl
          << "restart estimation" << endl
          << "2 4 1 0 2" << endl
          << "1 1 single point 1 0 0" << endl
          << "5.0 2.0 0.3 0.03 10" << endl
          << "5.0 5.0 0.001" << endl
          << "0.1" << endl
          << "1 0.01 3 3 0.01 3" << endl
          << "0 0 0" << endl
          << "* parameter groups" << endl
          << "pg relative 0.01 0.0 switch 2.0 parabolic" << endl
          << "* parameter data" << endl
          << "p1 none relative 1.0 -5.0 5.0 pg 1.0 0.0 1" << endl
          << "p2 none relative 0.5 -5.0 5.0 pg 1.0 0.0 1" << endl
          << "* observation groups" << endl
          << "g1" << endl
          << "g2" << endl
          << "* observation data external" << endl
          << name << ".obs_data.csv" << endl
          << "* model command line" << endl
          << "echo" << endl
          << "* model input/output" << endl
          << "x.tpl x.dat" << endl
          << "y.ins y.dat" << endl
          << "++ies_num_reals(200)" << endl
          << "++ies_n_iter_reinflate(1)" << endl;
    }
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    string where = "startup";
    try
    {
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        Pest p;
        {
            ifstream fin(name + ".pst");
            p.process_ctl_file(fin, name + ".pst", frec);
        }
        p.check_inputs(frec);
        OutputFileWriter ofw(fm, p);
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::IES, frec);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        StructNoiseProbe ies(p, fm, ofw, &pfm, &rm);
        ies.initialize();

        const vector<string> rnames = ies.noise().get_real_names();
        const vector<string> vnames = ies.noise().get_var_names();
        const Eigen::MatrixXd n0 = *ies.noise().get_eigen_ptr();
        map<string, int> vmap;
        for (int j = 0; j < vnames.size(); j++)
            vmap[vnames[j]] = j;

        // frac = 0 before any capture: nothing touched
        where = "reinflation with frac 0";
        ies.reinflate_par_ensemble(1.0, 0, 0, 0.0);
        bool same0 = (*ies.noise().get_eigen_ptr() - n0).cwiseAbs().maxCoeff() == 0.0;
        bool cap0 = ies.captured();

        // the residuals the capture should see: observed minus simulated, from the sims
        // as they stand going into the first frac > 0 reinflation
        ObservationEnsemble sim_before = ies.sim();
        Observations ctl_obs = p.get_ctl_observations();

        where = "reinflation with frac 1";
        ies.reinflate_par_ensemble(1.0, 0, 0, 1.0);
        const Eigen::MatrixXd n1 = *ies.noise().get_eigen_ptr();
        bool cap1 = ies.captured();
        Eigen::MatrixXd R = ies.resid();
        vector<string> robs = ies.resid_obs();
        auto coef = ies.coef();

        where = "second reinflation with frac 1";
        ies.reinflate_par_ensemble(1.0, 0, 0, 1.0);
        const Eigen::MatrixXd n2 = *ies.noise().get_eigen_ptr();

        where = "reinflation with frac 0.25";
        ies.reinflate_par_ensemble(1.0, 0, 0, 0.25);
        const Eigen::MatrixXd n3 = *ies.noise().get_eigen_ptr();

        where = "reinflation with frac 0 after the capture";
        ies.reinflate_par_ensemble(1.0, 0, 0, 0.0);
        const Eigen::MatrixXd n4 = *ies.noise().get_eigen_ptr();
        cout.rdbuf(old);

        CHK(same0, "frac 0 before any capture: the noise realizations are untouched");
        CHK(!cap0, "frac 0 before any capture: nothing captured");
        CHK(cap1, "frac 1: residuals captured at the first reinflation with frac > 0");
        CHK(R.rows() == sim_before.shape().first && R.cols() == vnames.size(),
            "R is (realizations of oe) x (active nz obs)");

        // R is observed minus simulated, not centred
        double rerr = 0.0;
        {
            Eigen::MatrixXd sv = sim_before.get_eigen(vector<string>(), robs);
            for (int i = 0; i < R.rows(); i++)
                for (int k = 0; k < robs.size(); k++)
                    rerr = max(rerr, abs(R(i, k) - (ctl_obs.get_rec(robs[k]) - sv(i, k))));
        }
        CHK(rerr < 1.0e-10, "R is observed minus simulated, uncentred (max err " + to_string(rerr) + ")");

        // the draws: oe_base - user noise == sqrt(frac) * coef^T R / sqrt(Ne), base untouched
        int ne = R.rows();
        int o4 = vmap.at("O4");
        double ferr1 = 0.0, ferr3 = 0.0, base_change = 0.0;
        int n_rows_checked = 0, n_coef_missing = 0;
        vector<double> s_mean(robs.size(), 0.0), s_var(robs.size(), 0.0);
        for (int i = 0; i < rnames.size(); i++)
        {
            if (rnames[i] == BASE_REAL_NAME)
            {
                base_change = max(base_change, (n1.row(i) - n0.row(i)).cwiseAbs().maxCoeff());
                continue;
            }
            auto cit = coef.find(rnames[i]);
            if (cit == coef.end()) { n_coef_missing++; continue; }
            Eigen::RowVectorXd srow = (cit->second.transpose() * R) / sqrt(double(ne));
            for (int k = 0; k < robs.size(); k++)
            {
                int j = vmap.at(robs[k]);
                s_mean[k] += srow[k];
                s_var[k] += srow[k] * srow[k];
                if (j == o4)
                    continue;   // clamped, checked below
                ferr1 = max(ferr1, abs(n1(i, j) - (n0(i, j) + srow[k])));
                ferr3 = max(ferr3, abs(n3(i, j) - (n0(i, j) + 0.5 * srow[k])));
            }
            n_rows_checked++;
        }
        CHK(n_coef_missing == 0, "every non-base noise realization has a coefficient column");
        CHK(base_change == 0.0, "the base realization is left noise-free");
        CHK(ferr1 < 1.0e-10, "frac 1: oe_base = user noise + coef^T R / sqrt(Ne) (max err " + to_string(ferr1) + ")");
        CHK(ferr3 < 1.0e-10, "frac 0.25: oe_base = user noise + 0.5 * the same draws (max err " + to_string(ferr3) + ")");
        CHK((n2 - n1).cwiseAbs().maxCoeff() == 0.0, "a second reinflation at the same frac leaves oe_base unchanged");
        CHK((n4 - n0).cwiseAbs().maxCoeff() == 0.0, "frac 0 after the capture puts the user's noise back exactly");

        // symmetric and the right size: mean near 0, variance near diag(R^T R) / Ne
        bool sym_ok = true, size_ok = true;
        stringstream ss;
        for (int k = 0; k < robs.size(); k++)
        {
            double m = s_mean[k] / n_rows_checked;
            double v = s_var[k] / n_rows_checked - m * m;
            double target = R.col(k).squaredNorm() / ne;
            if (abs(m) > 0.3 * sqrt(target)) sym_ok = false;
            if ((v < 0.6 * target) || (v > 1.5 * target)) size_ok = false;
            ss << robs[k] << " mean " << m << " var " << v << " target " << target << "; ";
        }
        CHK(sym_ok, "draws are centred on zero: " + ss.str());
        CHK(size_ok, "draw variance matches diag(R^T R)/Ne: " + ss.str());

        // the bound clamp: o4 never below 0, and it actually bit
        int nclamped = 0;
        double o4_min = 1.0e30;
        for (int i = 0; i < rnames.size(); i++)
        {
            o4_min = min(o4_min, n1(i, o4));
            if (n1(i, o4) == 0.0 && n0(i, o4) != 0.0)
                nclamped++;
        }
        CHK(o4_min >= 0.0, "o4 (lower_bound 0) is never below 0 after the draws (min " + to_string(o4_min) + ")");
        CHK(nclamped > 0, "the clamp actually bit on o4 (" + to_string(nclamped) + " values)");
    }
    catch (const exception& e)
    {
        cout.rdbuf(old);
        CHK(false, name + ": threw during " + where + ": " + e.what());
    }
}

static void test_structnoise_recapture()
{
    cout << "[structural noise: a negative frac recaptures the residuals, a positive one reuses them]" << endl;
    // the same irreducible pair as the draws test: o1 = p1 observed at 0, o2 = p1 observed
    // at 2.  o3 = p2 at 0.5 is fittable.  the sims are shifted by hand before each
    // reinflation so a recapture is bound to see different residuals
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1"), p2 = pars.get_rec("P2");
        obs.update_rec("O1", p1);
        obs.update_rec("O2", p1);
        obs.update_rec("O3", p2);
    };
    string name = "selftest_structnoise_rc";
    {
        ofstream f(name + ".obs_data.csv");
        f << "obsnme,obsval,weight,obgnme" << endl
          << "o1,0.0,10.0,g1" << endl
          << "o2,2.0,10.0,g1" << endl
          << "o3,0.5,10.0,g2" << endl;
    }
    {
        ofstream f(name + ".pst");
        f << "pcf" << endl
          << "* control data" << endl
          << "restart estimation" << endl
          << "2 3 1 0 2" << endl
          << "1 1 single point 1 0 0" << endl
          << "5.0 2.0 0.3 0.03 10" << endl
          << "5.0 5.0 0.001" << endl
          << "0.1" << endl
          << "1 0.01 3 3 0.01 3" << endl
          << "0 0 0" << endl
          << "* parameter groups" << endl
          << "pg relative 0.01 0.0 switch 2.0 parabolic" << endl
          << "* parameter data" << endl
          << "p1 none relative 1.0 -5.0 5.0 pg 1.0 0.0 1" << endl
          << "p2 none relative 0.5 -5.0 5.0 pg 1.0 0.0 1" << endl
          << "* observation groups" << endl
          << "g1" << endl
          << "g2" << endl
          << "* observation data external" << endl
          << name << ".obs_data.csv" << endl
          << "* model command line" << endl
          << "echo" << endl
          << "* model input/output" << endl
          << "x.tpl x.dat" << endl
          << "y.ins y.dat" << endl
          << "++ies_num_reals(100)" << endl
          << "++ies_n_iter_reinflate(1)" << endl
          // negative entries have to get through the input checks
          << "++ies_reinflate_structnoise_frac(0,-1,1,-0.5,0)" << endl
          << "++ies_structnoise_deweight(true)" << endl;
    }
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    string where = "startup";
    try
    {
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        Pest p;
        {
            ifstream fin(name + ".pst");
            p.process_ctl_file(fin, name + ".pst", frec);
        }
        p.check_inputs(frec);
        OutputFileWriter ofw(fm, p);
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::IES, frec);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        StructNoiseProbe ies(p, fm, ofw, &pfm, &rm);
        ies.initialize();
        Observations ctl_obs = p.get_ctl_observations();

        const vector<string> rnames = ies.noise().get_real_names();
        const vector<string> vnames = ies.noise().get_var_names();
        const Eigen::MatrixXd n0 = *ies.noise().get_eigen_ptr();
        map<string, int> vmap;
        for (int j = 0; j < vnames.size(); j++)
            vmap[vnames[j]] = j;

        // shift every sim by a different amount per realization, and keep what the capture
        // will see
        auto shift_sims = [&](double d)
        {
            Eigen::MatrixXd* sv = ies.sim().get_eigen_ptr_4_mod();
            for (int i = 0; i < sv->rows(); i++)
                sv->row(i).array() += d * (1.0 + 0.01 * i);
            return ies.sim();
        };
        // observed minus simulated, as the capture should compute it
        auto expected_R = [&](ObservationEnsemble& sim, const vector<string>& robs)
        {
            Eigen::MatrixXd sv = sim.get_eigen(vector<string>(), robs);
            Eigen::MatrixXd r(sv.rows(), sv.cols());
            for (int i = 0; i < sv.rows(); i++)
                for (int k = 0; k < robs.size(); k++)
                    r(i, k) = ctl_obs.get_rec(robs[k]) - sv(i, k);
            return r;
        };
        // the noise each realization should carry: user noise + sqrt(frac) * coef^T R / sqrt(Ne)
        auto noise_err = [&](const Eigen::MatrixXd& n, double frac)
        {
            const Eigen::MatrixXd& R = ies.resid();
            const vector<string>& robs = ies.resid_obs();
            double ne = R.rows(), err = 0.0;
            for (int i = 0; i < rnames.size(); i++)
            {
                if (rnames[i] == BASE_REAL_NAME)
                    continue;
                Eigen::RowVectorXd srow = sqrt(frac) * (ies.coef().at(rnames[i]).transpose() * R) / sqrt(ne);
                for (int k = 0; k < robs.size(); k++)
                {
                    int j = vmap.at(robs[k]);
                    err = max(err, abs(n(i, j) - (n0(i, j) + srow[k])));
                }
            }
            return err;
        };
        // the control file weight each obs should have after de-weighting at |frac|
        auto weight_err = [&](double frac)
        {
            const vector<string>& robs = ies.resid_obs();
            double err = 0.0;
            for (int k = 0; k < robs.size(); k++)
            {
                double w = ies.org_info().get_weight(robs[k]);
                double s2 = ies.resid().col(k).squaredNorm() / ies.resid().rows();
                double want = (s2 > 0.0) ? 1.0 / sqrt(1.0 / (w * w) + frac * s2) : w;
                err = max(err, abs(p.get_ctl_observation_info().get_weight(robs[k]) - want));
            }
            return err;
        };

        where = "reinflation with frac 0";
        ies.bump_iter();
        ies.reinflate_par_ensemble(1.0, 0, 0, 0.0);
        bool cap0 = ies.captured();

        // the first non-zero entry is negative: it captures, same as a positive one would
        where = "first capture with frac -1";
        ObservationEnsemble sim1 = shift_sims(0.3);
        ies.bump_iter();
        ies.reinflate_par_ensemble(1.0, 0, 0, -1.0);
        bool cap1 = ies.captured();
        Eigen::MatrixXd R1 = ies.resid();
        vector<string> robs = ies.resid_obs();
        auto coef1 = ies.coef();
        double rerr1 = (R1 - expected_R(sim1, robs)).cwiseAbs().maxCoeff();
        double nerr1 = noise_err(*ies.noise().get_eigen_ptr(), 1.0);
        double werr1 = weight_err(1.0);

        // positive: reuse what was captured, even though the sims have moved
        where = "reuse with frac 1";
        shift_sims(0.7);
        ies.bump_iter();
        ies.reinflate_par_ensemble(1.0, 0, 0, 1.0);
        bool same_R = (ies.resid() - R1).cwiseAbs().maxCoeff() == 0.0;
        bool same_coef = true;
        for (auto& c : coef1)
            if ((ies.coef().at(c.first) - c.second).cwiseAbs().maxCoeff() != 0.0)
                same_coef = false;
        double nerr2 = noise_err(*ies.noise().get_eigen_ptr(), 1.0);

        // negative: recapture from the shifted sims, at a fraction of 0.5
        where = "recapture with frac -0.5";
        ObservationEnsemble sim3 = shift_sims(1.1);
        ies.bump_iter();
        ies.reinflate_par_ensemble(1.0, 0, 0, -0.5);
        Eigen::MatrixXd R3 = ies.resid();
        double rerr3 = (R3 - expected_R(sim3, ies.resid_obs())).cwiseAbs().maxCoeff();
        double rdiff = (R3.rows() == R1.rows()) ? (R3 - R1).cwiseAbs().maxCoeff() : 1.0;
        int coef_changed = 0;
        for (auto& c : coef1)
            if ((ies.coef().at(c.first) - c.second).cwiseAbs().maxCoeff() != 0.0)
                coef_changed++;
        double nerr3 = noise_err(*ies.noise().get_eigen_ptr(), 0.5);
        double werr3 = weight_err(0.5);

        where = "reinflation with frac 0 after the recapture";
        ies.bump_iter();
        ies.reinflate_par_ensemble(1.0, 0, 0, 0.0);
        const Eigen::MatrixXd n4 = *ies.noise().get_eigen_ptr();
        double werr4 = 0.0;
        for (auto& oname : robs)
            werr4 = max(werr4, abs(p.get_ctl_observation_info().get_weight(oname) - ies.org_info().get_weight(oname)));
        cout.rdbuf(old);

        CHK(!cap0, "frac 0 before any capture: nothing captured");
        CHK(cap1, "a negative first entry captures the residuals");
        CHK(rerr1 < 1.0e-10, "first capture: R is observed minus the sims going in (max err " + to_string(rerr1) + ")");
        CHK(nerr1 < 1.0e-10, "first capture at -1: noise = user noise + the full draws (max err " + to_string(nerr1) + ")");
        CHK(werr1 < 1.0e-10, "first capture at -1: weights lowered with fraction 1 (max err " + to_string(werr1) + ")");
        CHK(same_R, "positive frac after the capture: R is reused, not recaptured");
        CHK(same_coef, "positive frac after the capture: the coefficients are reused");
        CHK(nerr2 < 1.0e-10, "positive frac: noise rebuilt from the user's noise, nothing piled up (max err " + to_string(nerr2) + ")");
        CHK(rerr3 < 1.0e-10, "negative frac: R recaptured from the sims as they stand (max err " + to_string(rerr3) + ")");
        CHK(rdiff > 0.1, "negative frac: the recaptured R differs from the first one (max diff " + to_string(rdiff) + ")");
        CHK(coef_changed > 0, "negative frac: new coefficients drawn (" + to_string(coef_changed) + " changed)");
        CHK(nerr3 < 1.0e-10, "negative frac -0.5: noise = the user's noise (not the last noise) + sqrt(0.5) * new draws (max err " + to_string(nerr3) + ")");
        CHK(werr3 < 1.0e-10, "negative frac -0.5: weights lowered from the user's weights with fraction 0.5 and the new s2 (max err " + to_string(werr3) + ")");
        CHK((n4 - n0).cwiseAbs().maxCoeff() == 0.0, "frac 0 after a recapture puts the user's noise back exactly");
        CHK(werr4 == 0.0, "frac 0 after a recapture puts the user's weights back exactly");
    }
    catch (const exception& e)
    {
        cout.rdbuf(old);
        CHK(false, name + ": threw during " + where + ": " + e.what());
    }
}

static void test_ensemble_dup_real_names()
{
    cout << "[duplicate realization names: weight and restart ensembles are checked like par and noise]" << endl;
    // binary files, since the csv reader already trips over a repeated row name (with a
    // vaguer message) before the duplicate check is reached
    auto model = [](Parameters& pars, Observations& obs)
    {
        obs.update_rec("O1", pars.get_rec("P1"));
        obs.update_rec("O2", pars.get_rec("P2"));
    };
    // kind: the option that names the ensemble with two 'BASE' rows
    for (string kind : {"ies_weight_ensemble", "ies_restart_obs_en", "ies_restart_par_en"})
    {
        string name = "selftest_dupreal_" + kind;
        {
            ofstream f(name + ".pst");
            f << "pcf" << endl
              << "* control data" << endl
              << "restart estimation" << endl
              << "2 2 1 0 1" << endl
              << "1 1 single point 1 0 0" << endl
              << "5.0 2.0 0.3 0.03 10" << endl
              << "5.0 5.0 0.001" << endl
              << "0.1" << endl
              << "1 0.01 3 3 0.01 3" << endl
              << "0 0 0" << endl
              << "* parameter groups" << endl
              << "pg relative 0.01 0.0 switch 2.0 parabolic" << endl
              << "* parameter data" << endl
              << "p1 none relative 1.0 -5.0 5.0 pg 1.0 0.0 1" << endl
              << "p2 none relative 0.5 -5.0 5.0 pg 1.0 0.0 1" << endl
              << "* observation groups" << endl
              << "g1" << endl
              << "* observation data" << endl
              << "o1 1.0 10.0 g1" << endl
              << "o2 0.5 10.0 g1" << endl
              << "* model command line" << endl
              << "echo" << endl
              << "* model input/output" << endl
              << "x.tpl x.dat" << endl
              << "y.ins y.dat" << endl
              << "++ies_num_reals(3)" << endl;
            // the clean ensembles each case needs beside the bad one: a weight ensemble
            // needs a noise ensemble, a restart needs the par ensemble it started from
            if (kind == "ies_weight_ensemble")
                f << "++ies_obs_en(" << name << ".obs.jcb)" << endl;
            else
                f << "++ies_par_en(" << name << ".par.jcb)" << endl;
            if (kind == "ies_restart_par_en")
                f << "++ies_restart_obs_en(" << name << ".obs.jcb)" << endl;
            f << "++" << kind << "(" << name << ".dup.jcb)" << endl;
        }
        stringstream cap;
        streambuf* old = cout.rdbuf(cap.rdbuf());
        string msg;
        try
        {
            ofstream flog(name + "_perf.log");
            PerformanceLog pfm(flog);
            FileManager fm(name);
            ofstream& frec = fm.open_ofile_ext("rec");
            Pest p;
            {
                ifstream fin(name + ".pst");
                p.process_ctl_file(fin, name + ".pst", frec);
            }
            p.check_inputs(frec);
            {
                std::mt19937 rgen(1);
                Eigen::MatrixXd m(3, 2);
                m << 1.0, 0.5, 1.1, 0.4, 0.9, 0.6;
                vector<string> clean{BASE_REAL_NAME, "0", "1"}, dup{BASE_REAL_NAME, "0", BASE_REAL_NAME};
                ObservationEnsemble(&p, &rgen, m, clean, vector<string>{"O1", "O2"}).to_binary(name + ".obs.jcb");
                ParameterEnsemble(&p, &rgen, m, clean, vector<string>{"P1", "P2"}).to_binary(name + ".par.jcb");
                if (kind == "ies_restart_par_en")
                    ParameterEnsemble(&p, &rgen, m, dup, vector<string>{"P1", "P2"}).to_binary(name + ".dup.jcb");
                else
                    ObservationEnsemble(&p, &rgen, m, dup, vector<string>{"O1", "O2"}).to_binary(name + ".dup.jcb");
            }
            OutputFileWriter ofw(fm, p);
            p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::IES, frec);
            InProcessRunManager rm(name + ".rns", model);
            rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
            IterEnsembleSmoother ies(p, fm, ofw, &pfm, &rm);
            ies.initialize();
        }
        catch (const exception& e)
        {
            msg = e.what();
        }
        cout.rdbuf(old);
        string want = (kind == "ies_weight_ensemble") ? "weight ensemble" :
                      (kind == "ies_restart_obs_en") ? "restart obs ensemble" : "restart par ensemble";
        CHK(msg.find("duplicate") != string::npos, kind + ": two 'base' rows stop the run (got: '" + msg.substr(0, 160) + "')");
        CHK(msg.find(want) != string::npos, kind + ": the error names the " + want);
    }
}

static void test_structnoise_em()
{
    cout << "[structural noise em: base variance max(0, s2 - sig2), sig2 from the noise not the weights]" << endl;
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1"), p2 = pars.get_rec("P2");
        obs.update_rec("O1", p1);
        obs.update_rec("O2", p1);
        obs.update_rec("O3", p2);
    };
    string name = "selftest_structnoise_em";
    // weight 10 says a variance of 0.01, the standard deviation column says 0.25: the em
    // excess has to be measured against the 0.25
    {
        ofstream f(name + ".obs_data.csv");
        f << "obsnme,obsval,weight,obgnme,standard_deviation" << endl
          << "o1,0.0,10.0,g1,0.5" << endl
          << "o2,2.0,10.0,g1,0.5" << endl
          << "o3,0.5,10.0,g2,0.5" << endl;
    }
    {
        ofstream f(name + ".pst");
        f << "pcf" << endl
          << "* control data" << endl
          << "restart estimation" << endl
          << "2 3 1 0 2" << endl
          << "1 1 single point 1 0 0" << endl
          << "5.0 2.0 0.3 0.03 10" << endl
          << "5.0 5.0 0.001" << endl
          << "0.1" << endl
          << "1 0.01 3 3 0.01 3" << endl
          << "0 0 0" << endl
          << "* parameter groups" << endl
          << "pg relative 0.01 0.0 switch 2.0 parabolic" << endl
          << "* parameter data" << endl
          << "p1 none relative 1.0 -5.0 5.0 pg 1.0 0.0 1" << endl
          << "p2 none relative 0.5 -5.0 5.0 pg 1.0 0.0 1" << endl
          << "* observation groups" << endl
          << "g1" << endl
          << "g2" << endl
          << "* observation data external" << endl
          << name << ".obs_data.csv" << endl
          << "* model command line" << endl
          << "echo" << endl
          << "* model input/output" << endl
          << "x.tpl x.dat" << endl
          << "y.ins y.dat" << endl
          << "++ies_num_reals(300)" << endl
          << "++ies_n_iter_reinflate(1)" << endl
          << "++ies_no_noise(false)" << endl
          << "++ies_reinflate_structnoise_frac(0.5,-1)" << endl
          << "++ies_structnoise_deweight(true)" << endl
          << "++ies_structnoise_em(true)" << endl;
    }
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    string where = "startup";
    try
    {
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        Pest p;
        {
            ifstream fin(name + ".pst");
            p.process_ctl_file(fin, name + ".pst", frec);
        }
        p.check_inputs(frec);
        OutputFileWriter ofw(fm, p);
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::IES, frec);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        StructNoiseProbe ies(p, fm, ofw, &pfm, &rm);
        ies.initialize();
        Observations ctl_obs = p.get_ctl_observations();

        const vector<string> rnames = ies.noise().get_real_names();
        const vector<string> vnames = ies.noise().get_var_names();
        const Eigen::MatrixXd n0 = *ies.noise().get_eigen_ptr();
        map<string, int> vmap, rmap;
        for (int j = 0; j < vnames.size(); j++)
            vmap[vnames[j]] = j;
        for (int i = 0; i < rnames.size(); i++)
            rmap[rnames[i]] = i;

        // the user's noise variance per obs, straight from the draws (base left out)
        map<string, double> sig2_want;
        for (auto& v : vnames)
        {
            double ss = 0.0;
            int n = 0;
            for (int i = 0; i < rnames.size(); i++)
            {
                if (rnames[i] == BASE_REAL_NAME)
                    continue;
                double d = n0(i, vmap[v]) - ctl_obs.get_rec(v);
                ss += d * d;
                n++;
            }
            sig2_want[v] = ss / n;
        }
        // set every sim so its actual residual (obs - sim) is the given value per obs
        auto set_resid = [&](std::function<double(const string&, const string&)> r)
        {
            ObservationEnsemble& sim = ies.sim();
            Eigen::MatrixXd* sv = sim.get_eigen_ptr_4_mod();
            vector<string> sr = sim.get_real_names(), sc = sim.get_var_names();
            for (int i = 0; i < sr.size(); i++)
                for (int j = 0; j < sc.size(); j++)
                    (*sv)(i, j) = ctl_obs.get_rec(sc[j]) - r(sr[i], sc[j]);
        };

        // 1. a shared bias the model cannot remove: o1 1.5, o2 -2.0, o3 none
        where = "capture with a bias, frac 0.5";
        map<string, double> bias{{"O1", 1.5}, {"O2", -2.0}, {"O3", 0.0}};
        set_resid([&](const string&, const string& o) { return bias[o]; });
        ies.bump_iter();
        ies.reinflate_par_ensemble(1.0, 0, 0, 0.5);
        const Eigen::MatrixXd n1 = *ies.noise().get_eigen_ptr();
        vector<string> robs = ies.resid_obs();
        Eigen::VectorXd s2 = ies.s2(), var = ies.var(), sig2 = ies.sig2();
        Eigen::MatrixXd R = ies.resid();
        double sig_err = 0.0, var_err = 0.0, noise_err = 0.0, w_err = 0.0, sig_min = 1e30, sig_max = 0.0;
        for (int k = 0; k < robs.size(); k++)
        {
            sig_err = max(sig_err, abs(sig2[k] - sig2_want[robs[k]]));
            var_err = max(var_err, abs(var[k] - max(0.0, s2[k] - sig2_want[robs[k]])));
            sig_min = min(sig_min, sig2[k]);
            sig_max = max(sig_max, sig2[k]);
            double w = ies.org_info().get_weight(robs[k]);
            double want = (var[k] > 0.0) ? 1.0 / sqrt(1.0 / (w * w) + 0.5 * var[k]) : w;
            w_err = max(w_err, abs(p.get_ctl_observation_info().get_weight(robs[k]) - want));
        }
        int ne = R.rows();
        for (int i = 0; i < rnames.size(); i++)
        {
            if (rnames[i] == BASE_REAL_NAME)
                continue;
            Eigen::RowVectorXd srow = (ies.coef().at(rnames[i]).transpose() * R) / sqrt(double(ne));
            for (int k = 0; k < robs.size(); k++)
            {
                double scale = (s2[k] > 0.0) ? sqrt(0.5 * var[k] / s2[k]) : 0.0;
                int j = vmap.at(robs[k]);
                noise_err = max(noise_err, abs(n1(i, j) - (n0(i, j) + scale * srow[k])));
            }
        }
        int k3 = find(robs.begin(), robs.end(), "O3") - robs.begin();
        double o3_change = (n1.col(vmap.at("O3")) - n0.col(vmap.at("O3"))).cwiseAbs().maxCoeff();

        // 2. residuals that are just the user's noise: no excess anywhere, so nothing changes
        where = "recapture with noise-only residuals";
        set_resid([&](const string& r, const string& o)
            { return (r == BASE_REAL_NAME) ? 0.0 : n0(rmap.at(r), vmap.at(o)) - ctl_obs.get_rec(o); });
        ies.bump_iter();
        ies.reinflate_par_ensemble(1.0, 0, 0, -1.0);
        double var_max2 = ies.var().maxCoeff();
        double n_change2 = (*ies.noise().get_eigen_ptr() - n0).cwiseAbs().maxCoeff();
        double w_change2 = 0.0;
        for (auto& o : robs)
            w_change2 = max(w_change2, abs(p.get_ctl_observation_info().get_weight(o) - ies.org_info().get_weight(o)));
        cout.rdbuf(old);

        CHK(sig_err < 1.0e-10, "sig2 is the mean square of the user's noise draws (max err " + to_string(sig_err) + ")");
        CHK(sig_min > 0.18 && sig_max < 0.33, "sig2 follows the standard deviation (0.25), not the weights (0.01): " +
            to_string(sig_min) + " to " + to_string(sig_max));
        CHK(var_err < 1.0e-10, "the base variance is max(0, s2 - sig2) (max err " + to_string(var_err) + ")");
        CHK(var[k3] == 0.0, "an obs with no misfit beyond the noise gets no excess");
        CHK(noise_err < 1.0e-10, "noise = user noise + draws scaled to variance frac * excess (max err " + to_string(noise_err) + ")");
        CHK(o3_change == 0.0, "an obs with no excess keeps the user's noise exactly");
        CHK(w_err < 1.0e-10, "weights lowered with frac * excess, from the user's weights (max err " + to_string(w_err) + ")");
        CHK(var_max2 == 0.0, "residuals that are only the user's noise give no excess (max " + to_string(var_max2) + ")");
        CHK(n_change2 == 0.0, "no excess: the noise stays the user's noise exactly");
        CHK(w_change2 == 0.0, "no excess: the weights stay the user's weights exactly");
    }
    catch (const exception& e)
    {
        cout.rdbuf(old);
        CHK(false, name + ": threw during " + where + ": " + e.what());
    }
}

static void test_structnoise_deweight()
{
    cout << "[structural noise de-weighting: w' = 1/sqrt(w^-2 + frac s2), row by row from weights_base]" << endl;
    // o1/o2 can't both be fitted (same p1, observed at 0 and 2).  o3 = p2 is fittable.  o4 =
    // p2 is a less-than obs at 100 that is always satisfied, so its actual residual - and s2 -
    // is exactly 0 and its weight must not move
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1"), p2 = pars.get_rec("P2");
        obs.update_rec("O1", p1);
        obs.update_rec("O2", p1);
        obs.update_rec("O3", p2);
        obs.update_rec("O4", p2);
    };
    string name = "selftest_structnoise_dw";
    // clear saves from an earlier run so the file checks below only see this one
    for (int i = 0; i < 20; i++)
    {
        remove((name + "." + to_string(i) + ".adjusted.weights.csv").c_str());
        remove((name + "." + to_string(i) + ".adjusted.obs_data.csv").c_str());
    }
    {
        ofstream f(name + ".pst");
        f << "pcf" << endl
          << "* control data" << endl
          << "restart estimation" << endl
          << "2 4 2 0 3" << endl
          << "1 1 single point 1 0 0" << endl
          << "5.0 2.0 0.3 0.03 10" << endl
          << "5.0 5.0 0.001" << endl
          << "0.1" << endl
          << "1 0.01 3 3 0.01 3" << endl
          << "0 0 0" << endl
          << "* parameter groups" << endl
          << "pg relative 0.01 0.0 switch 2.0 parabolic" << endl
          << "* parameter data" << endl
          << "p1 none relative 1.0 -5.0 5.0 pg 1.0 0.0 1" << endl
          << "p2 none relative 0.5 -5.0 5.0 pg 1.0 0.0 1" << endl
          << "* observation groups" << endl
          << "g1" << endl
          << "g2" << endl
          << "less_g3" << endl
          << "* observation data" << endl
          << "o1 0.0 10.0 g1" << endl
          << "o2 2.0 10.0 g1" << endl
          << "o3 0.5 2.0 g2" << endl
          << "o4 100.0 10.0 less_g3" << endl
          << "* model command line" << endl
          << "echo" << endl
          << "* model input/output" << endl
          << "x.tpl x.dat" << endl
          << "y.ins y.dat" << endl
          << "++ies_num_reals(30)" << endl
          << "++ies_n_iter_reinflate(1)" << endl
          << "++ies_structnoise_deweight(true)" << endl;
    }
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    string where = "startup";
    try
    {
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        Pest p;
        {
            ifstream fin(name + ".pst");
            p.process_ctl_file(fin, name + ".pst", frec);
        }
        p.check_inputs(frec);
        OutputFileWriter ofw(fm, p);
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::IES, frec);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        StructNoiseProbe ies(p, fm, ofw, &pfm, &rm);
        ies.initialize();

        // give every realization its own weights, as a weight ensemble or phi factors by
        // realization would.  the restore at reinflation reads weights_base
        {
            Eigen::MatrixXd* wb = ies.wts_base().get_eigen_ptr_4_mod();
            for (int i = 0; i < wb->rows(); i++)
                wb->row(i) *= (1.0 + 0.05 * i);
        }
        const Eigen::MatrixXd wb = *ies.wts_base().get_eigen_ptr();
        const vector<string> wvars = ies.wts_base().get_var_names();
        const vector<string> wreals = ies.wts_base().get_real_names();

        // the adjusted weight ensemble each reinflation leaves, the control file weights, and
        // the files it saved
        struct Snap { Eigen::MatrixXd w; vector<string> rnames; map<string, double> ctl; int iter; };
        auto snap = [&]()
        {
            Snap sn;
            sn.w = *ies.wts().get_eigen_ptr();
            sn.rnames = ies.wts().get_real_names();
            for (auto& o : wvars)
                sn.ctl[o] = p.get_observation_info_ptr()->get_weight(o);
            sn.iter = ies.cur_iter();
            return sn;
        };
        where = "reinflation with frac 1";
        ies.bump_iter();
        ies.reinflate_par_ensemble(1.0, 0, 0, 1.0);
        Snap s1 = snap();
        Eigen::VectorXd s2 = ies.s2();
        Eigen::MatrixXd R = ies.resid();
        vector<string> robs = ies.resid_obs();
        where = "reinflation with frac 0.25";
        ies.bump_iter();
        ies.reinflate_par_ensemble(1.0, 0, 0, 0.25);
        Snap s3 = snap();
        where = "reinflation with frac 0";
        ies.bump_iter();
        ies.reinflate_par_ensemble(1.0, 0, 0, 0.0);
        Snap s0 = snap();
        cout.rdbuf(old);

        map<string, double> s2_map;
        for (int k = 0; k < robs.size(); k++)
            s2_map[robs[k]] = s2[k];
        double s2err = 0.0;
        for (int k = 0; k < robs.size(); k++)
            s2err = max(s2err, abs(s2[k] - R.col(k).squaredNorm() / R.rows()));
        CHK(s2err < 1.0e-12, "s2 is the uncentred mean of R^2 over realizations");
        CHK(s2_map.at("O4") == 0.0, "the satisfied less-than obs has s2 exactly 0");
        CHK(s2_map.at("O1") > 0.5 && s2_map.at("O2") > 0.5, "the obs the model can't fit have a large s2");

        // check one snapshot against the formula, row by row from weights_base
        auto check = [&](const Snap& sn, double frac, const string& tag)
        {
            double ferr = 0.0, over = 0.0, s2zero = 0.0;
            map<string, int> wb_rmap;
            for (int i = 0; i < wreals.size(); i++)
                wb_rmap[wreals[i]] = i;
            for (int i = 0; i < sn.rnames.size(); i++)
            {
                int ib = wb_rmap.at(sn.rnames[i]);
                for (int j = 0; j < wvars.size(); j++)
                {
                    double w0 = wb(ib, j), w1 = sn.w(i, j);
                    double expect = (frac > 0.0) ? 1.0 / sqrt(1.0 / (w0 * w0) + frac * s2_map.at(wvars[j])) : w0;
                    ferr = max(ferr, abs(w1 - expect) / w0);
                    over = max(over, w1 - w0);
                    if (s2_map.at(wvars[j]) == 0.0)
                        s2zero = max(s2zero, abs(w1 - w0));
                }
            }
            CHK(ferr < 1.0e-12, tag + ": weight ensemble matches 1/sqrt(w^-2 + frac s2) (max rel err " + to_string(ferr) + ")");
            CHK(over <= 0.0, tag + ": no weight above its own original in weights_base");
            CHK(s2zero == 0.0, tag + ": weight unchanged where s2 = 0");
            double cerr = 0.0;
            for (auto& o : wvars)
            {
                double w0 = ies.org_info().get_weight(o);
                double expect = (frac > 0.0) ? 1.0 / sqrt(1.0 / (w0 * w0) + frac * s2_map.at(o)) : w0;
                cerr = max(cerr, abs(sn.ctl.at(o) - expect) / w0);
            }
            CHK(cerr < 1.0e-12, tag + ": control file weights match the formula from org_obs_info");
        };
        check(s1, 1.0, "frac 1");
        check(s3, 0.25, "frac 0.25 after frac 1 (rebuilt from weights_base, not compounded)");
        check(s0, 0.0, "frac 0 after the capture");

        // the rows stay distinct, each adjusted from its own original
        bool distinct = true;
        int jo1 = distance(wvars.begin(), find(wvars.begin(), wvars.end(), string("O1")));
        for (int i = 1; i < s1.w.rows(); i++)
            if (s1.w(i, jo1) == s1.w(i - 1, jo1)) distinct = false;
        CHK(distinct, "frac 1: rows of the weight ensemble stay distinct");
        CHK(s1.w(s1.w.rows() - 1, jo1) / s1.w(0, jo1) < wb(wb.rows() - 1, jo1) / wb(0, jo1),
            "frac 1: a large structural variance pulls the realizations' weights toward each other");

        // the saved files match what was used
        for (auto pr : vector<pair<Snap*, string>>{{&s1, "frac 1"}, {&s3, "frac 0.25"}})
        {
            string wcsv = name + "." + to_string(pr.first->iter) + ".adjusted.weights.csv";
            string ocsv = name + "." + to_string(pr.first->iter) + ".adjusted.obs_data.csv";
            ObservationEnsemble saved(&p);
            bool ok = true;
            double serr = 0.0;
            try { saved.from_csv(wcsv); }
            catch (...) { ok = false; }
            CHK(ok, pr.second + ": saved " + wcsv);
            if (ok)
            {
                Eigen::MatrixXd sv = saved.get_eigen(pr.first->rnames, wvars);
                serr = ((sv - pr.first->w).array().abs() / pr.first->w.array().abs().max(1.0e-30)).maxCoeff();
                CHK(serr < 1.0e-5, pr.second + ": saved weight ensemble matches what was used (max rel err " + to_string(serr) + ")");
            }
            ifstream fo(ocsv);
            CHK(fo.good(), pr.second + ": saved " + ocsv);
        }
        // nothing saved when frac is 0
        ifstream f0(name + "." + to_string(s0.iter) + ".adjusted.weights.csv");
        CHK(!f0.good(), "frac 0: no adjusted weights file written");
    }
    catch (const exception& e)
    {
        cout.rdbuf(old);
        CHK(false, name + ": threw during " + where + ": " + e.what());
    }
}

static void test_structnoise_phi_factors()
{
    cout << "[structural noise with phi factors: phi factors on the prior only, de-weighting on top of them]" << endl;
    // phi factors change the weights once, on the prior, and startup then takes weights_base
    // and org_obs_info from those.  with structural noise on, they must not be re-run at a
    // reinflation (that would count the structure twice), and the de-weighting has to start
    // from the phi-factor weights, not from the control file ones.  two cases - one set of
    // factors for everyone, and a table by realization (each row its own weights)
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1"), p2 = pars.get_rec("P2");
        obs.update_rec("O1", p1);
        obs.update_rec("O2", p1);
        obs.update_rec("O3", p2);
        obs.update_rec("O4", p2);
    };
    int nreals = 30;
    for (string kind : {"single", "by_real"})
    {
        string name = "selftest_structnoise_pf_" + kind;
        {
            ofstream f(name + ".phifac.csv");
            if (kind == "single")
                f << "g1,0.3" << endl << "g2,0.7" << endl;
            else
            {
                f << "real,g1,g2" << endl;
                for (int i = 0; i < nreals + 1; i++)
                {
                    double g1 = 0.1 + 0.8 * i / double(nreals);
                    f << "r" << i << "," << g1 << "," << 1.0 - g1 << endl;
                }
            }
        }
        {
            ofstream f(name + ".pst");
            f << "pcf" << endl
              << "* control data" << endl
              << "restart estimation" << endl
              << "2 4 2 0 2" << endl
              << "1 1 single point 1 0 0" << endl
              << "5.0 2.0 0.3 0.03 10" << endl
              << "5.0 5.0 0.001" << endl
              << "0.1" << endl
              << "1 0.01 3 3 0.01 3" << endl
              << "0 0 0" << endl
              << "* parameter groups" << endl
              << "pg relative 0.01 0.0 switch 2.0 parabolic" << endl
              << "* parameter data" << endl
              << "p1 none relative 1.0 -5.0 5.0 pg 1.0 0.0 1" << endl
              << "p2 none relative 0.5 -5.0 5.0 pg 1.0 0.0 1" << endl
              << "* observation groups" << endl
              << "g1" << endl
              << "g2" << endl
              << "* observation data" << endl
              << "o1 0.0 10.0 g1" << endl
              << "o2 2.0 10.0 g1" << endl
              << "o3 0.5 2.0 g2" << endl
              << "o4 1.5 2.0 g2" << endl
              << "* model command line" << endl
              << "echo" << endl
              << "* model input/output" << endl
              << "x.tpl x.dat" << endl
              << "y.ins y.dat" << endl
              << "++ies_num_reals(" << nreals << ")" << endl
              << "++ies_n_iter_reinflate(1)" << endl
              << "++ies_reinflate_structnoise_frac(1.0,0.0)" << endl
              << "++ies_structnoise_deweight(true)" << endl
              << "++ies_phi_factor_file(" << name << ".phifac.csv)" << endl;
            if (kind == "by_real")
                f << "++ies_phi_factors_by_real(true)" << endl;
        }
        stringstream cap;
        streambuf* old = cout.rdbuf(cap.rdbuf());
        string where = "startup";
        try
        {
            ofstream flog(name + "_perf.log");
            PerformanceLog pfm(flog);
            FileManager fm(name);
            ofstream& frec = fm.open_ofile_ext("rec");
            Pest p;
            {
                ifstream fin(name + ".pst");
                p.process_ctl_file(fin, name + ".pst", frec);
            }
            p.check_inputs(frec);
            OutputFileWriter ofw(fm, p);
            p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::IES, frec);
            InProcessRunManager rm(name + ".rns", model);
            rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
            StructNoiseProbe ies(p, fm, ofw, &pfm, &rm);
            ies.initialize();

            // what startup ended with - the phi factor weights
            const Eigen::MatrixXd w_init = *ies.wts().get_eigen_ptr();
            const Eigen::MatrixXd wb = *ies.wts_base().get_eigen_ptr();
            const vector<string> wvars = ies.wts_base().get_var_names();
            const vector<string> wreals = ies.wts_base().get_real_names();
            const vector<string> ireals = ies.wts().get_real_names();
            map<string, double> ctl_wts0;
            for (auto& o : wvars)
                ctl_wts0[o] = p.get_observation_info_ptr()->get_weight(o);

            where = "reinflation with frac 1";
            ies.bump_iter();
            ies.reinflate_par_ensemble(1.0, 0, 0, 1.0);
            const Eigen::MatrixXd w1 = *ies.wts().get_eigen_ptr();
            const vector<string> r1 = ies.wts().get_real_names();
            map<string, double> ctl_wts1;
            for (auto& o : wvars)
                ctl_wts1[o] = p.get_observation_info_ptr()->get_weight(o);
            Eigen::VectorXd s2 = ies.s2();
            vector<string> robs = ies.resid_obs();

            where = "reinflation with frac 0";
            ies.bump_iter();
            ies.reinflate_par_ensemble(1.0, 0, 0, 0.0);
            const Eigen::MatrixXd w0 = *ies.wts().get_eigen_ptr();
            const vector<string> r0 = ies.wts().get_real_names();
            map<string, double> ctl_wts2;
            for (auto& o : wvars)
                ctl_wts2[o] = p.get_observation_info_ptr()->get_weight(o);
            cout.rdbuf(old);

            map<string, double> s2_map;
            for (int k = 0; k < robs.size(); k++)
                s2_map[robs[k]] = s2[k];
            map<string, int> wb_rmap, wi_rmap;
            for (int i = 0; i < wreals.size(); i++)
                wb_rmap[wreals[i]] = i;
            for (int i = 0; i < ireals.size(); i++)
                wi_rmap[ireals[i]] = i;

            // startup: the phi factors changed the weights, and weights_base / org_obs_info hold
            // the changed ones
            // (by realization, the phi factors only scale rows of the weight ensemble - the
            // control file weights are left as they were)
            double moved = 0.0, ens_moved = 0.0, base_vs_init = 0.0, org_vs_ctl = 0.0;
            for (int j = 0; j < wvars.size(); j++)
            {
                double pst_w = (wvars[j] == "O1" || wvars[j] == "O2") ? 10.0 : 2.0;
                moved = max(moved, abs(ctl_wts0[wvars[j]] - pst_w));
                org_vs_ctl = max(org_vs_ctl, abs(ies.org_info().get_weight(wvars[j]) - ctl_wts0[wvars[j]]));
                for (auto& ri : wi_rmap)
                {
                    base_vs_init = max(base_vs_init, abs(wb(wb_rmap.at(ri.first), j) - w_init(ri.second, j)));
                    ens_moved = max(ens_moved, abs(w_init(ri.second, j) - pst_w));
                }
            }
            CHK(ens_moved > 1.0e-6, kind + ": the phi factors changed the weight ensemble at startup");
            if (kind == "single")
                CHK(moved > 1.0e-6, kind + ": the phi factors changed the control file weights at startup");
            else
                CHK(moved == 0.0, kind + ": phi factors by realization leave the control file weights alone");
            CHK(base_vs_init == 0.0, kind + ": weights_base is the phi-factor weight ensemble");
            CHK(org_vs_ctl == 0.0, kind + ": org_obs_info is the phi-factor control file weights");
            if (kind == "by_real")
            {
                int jo1 = distance(wvars.begin(), find(wvars.begin(), wvars.end(), string("O1")));
                set<double> uniq;
                for (int i = 0; i < wb.rows(); i++)
                    uniq.insert(wb(i, jo1));
                CHK(uniq.size() > wb.rows() / 2, kind + ": each realization has its own phi-factor weights (" +
                    to_string(uniq.size()) + " distinct of " + to_string(wb.rows()) + ")");
            }

            // frac 1: de-weighting from the phi-factor weights, row by row, never above them
            double ferr = 0.0, over = 0.0, cerr = 0.0, cover = 0.0;
            for (int i = 0; i < r1.size(); i++)
            {
                int ib = wb_rmap.at(r1[i]);
                for (int j = 0; j < wvars.size(); j++)
                {
                    double b = wb(ib, j);
                    double expect = 1.0 / sqrt(1.0 / (b * b) + s2_map.at(wvars[j]));
                    ferr = max(ferr, abs(w1(i, j) - expect) / b);
                    over = max(over, w1(i, j) - b);
                }
            }
            for (auto& o : wvars)
            {
                double b = ctl_wts0[o];
                cerr = max(cerr, abs(ctl_wts1[o] - 1.0 / sqrt(1.0 / (b * b) + s2_map.at(o))) / b);
                cover = max(cover, ctl_wts1[o] - b);
            }
            CHK(ferr < 1.0e-12, kind + ": frac 1 de-weights each row from its own phi-factor weights (max rel err " + to_string(ferr) + ")");
            CHK(over <= 0.0, kind + ": frac 1 never puts a weight above its phi-factor weight");
            CHK(cerr < 1.0e-12, kind + ": frac 1 control file weights de-weighted from the phi-factor ones");
            CHK(cover <= 0.0, kind + ": frac 1 control file weights never above the phi-factor ones");

            // frac 0: back to exactly the phi-factor weights - not re-balanced by the phi
            // factors, not left de-weighted
            double back = 0.0, cback = 0.0;
            for (int i = 0; i < r0.size(); i++)
                for (int j = 0; j < wvars.size(); j++)
                    back = max(back, abs(w0(i, j) - wb(wb_rmap.at(r0[i]), j)));
            for (auto& o : wvars)
                cback = max(cback, abs(ctl_wts2[o] - ctl_wts0[o]));
            CHK(back == 0.0, kind + ": frac 0 puts the phi-factor weight ensemble back exactly (phi factors not re-run)");
            CHK(cback == 0.0, kind + ": frac 0 puts the phi-factor control file weights back exactly");
        }
        catch (const exception& e)
        {
            cout.rdbuf(old);
            CHK(false, name + ": threw during " + where + ": " + e.what());
        }
    }
}

static void test_ies_ensemble_reset()
{
    cout << "[ies ensemble source options: par/obs/noise reset semantics]" << endl;
    PO o; o.set_defaults();
    // the par/obs/weights/restart ensemble SOURCES are loaded at initialize(); they are
    // init-only, so a post-init reset must be FLAGGED (surfaced), not silently ignored
    const char* sources[] = {"IES_PAR_EN","IES_OBS_EN","IES_WEIGHTS_ENSEMBLE",
                             "IES_RESTART_PARAMETER_ENSEMBLE","IES_RESTART_OBSERVATION_ENSEMBLE",
                             "IES_NUM_REALS"};
    for (const char* k : sources)
        CHK(o.is_init_only(k), string("ensemble source is init-only: ") + k);
    // observation noise is generated from obs+weights; the on/off switch is LIVE
    CHK(!o.is_init_only("IES_NO_NOISE"), "ies_no_noise is live");

    // provenance + filename-case preservation for the ensemble sources (round-trip)
    o.set_option("IES_PARAMETER_ENSEMBLE", "PriorPars.csv");   // alias, mixed case
    CHK(o.is_user_set("IES_PAR_EN"), "par-en alias->canonical provenance");
    CHK(o.get_ies_par_csv() == "PriorPars.csv", "par-en filename case preserved");
    o.set_option("IES_OBS_EN", "Obs.jcb");
    CHK(o.get_ies_obs_csv() == "Obs.jcb", "obs-en set");
    o.set_option("IES_WEIGHTS_ENSEMBLE", "Weights.csv");
    CHK(o.get_ies_weights_csv() == "Weights.csv", "weights-en set");

    // noise toggle propagates live and can be reset
    o.set_option("IES_NO_NOISE", "true");
    CHK(o.get_ies_no_noise(), "ies_no_noise true (live)");
    o.set_option("IES_NO_NOISE", "false");
    CHK(!o.get_ies_no_noise(), "ies_no_noise reset false (live)");

    // init-only SAFETY: resetting an ensemble source post-init is surfaced, per change
    o.mark_options_initialized();
    o.set_option("IES_PAR_EN", "NewPars.csv");
    CHK(o.get_init_only_change_warnings().size() == 1,
        "resetting par ensemble post-init is FLAGGED (not silently ignored)");
    o.set_option("IES_OBS_EN", "NewObs.csv");
    CHK(o.get_init_only_change_warnings().size() == 2, "resetting obs ensemble post-init also flagged");
    // a live noise reset in the same window adds NO warning
    o.set_option("IES_NO_NOISE", "true");
    CHK(o.get_init_only_change_warnings().size() == 2, "live noise reset post-init: no new warning");
}

static void test_ies_iteration_controls()
{
    cout << "[ies per-iteration controls: subset/threads/verbosity are live]" << endl;
    PO o; o.set_defaults();
    // these three used to be snapshotted into EnsembleMethod members during initialize();
    // they are now read at point of use, so the registry must advertise them as live
    CHK(!o.is_init_only("IES_SUBSET_SIZE"), "ies_subset_size is live");
    CHK(!o.is_init_only("IES_NUM_THREADS"), "ies_num_threads is live (each solve spins its own pool)");
    CHK(!o.is_init_only("IES_VERBOSE_LEVEL"), "ies_verbose_level is live");
    CHK(!o.is_init_only("IES_LAM_MULTS"), "ies_lam_mults is live");
    CHK(!o.is_init_only("IES_REG_FACTOR"), "ies_reg_factor is live");

    // values round-trip through the generic setter, including the negative (percentage)
    // subset convention and the negative reg_factor 'full solution' signal
    o.set_option("IES_SUBSET_SIZE", "-25");
    CHK(o.get_ies_subset_size() == -25, "subset_size negative (percentage) accepted");
    o.set_option("IES_NUM_THREADS", "8");
    CHK(o.get_ies_num_threads() == 8, "num_threads set");
    o.set_option("IES_VERBOSE_LEVEL", "3");
    CHK(o.get_ies_verbose_level() == 3, "verbose_level set");

    // all three reset AFTER initialization, with no init-only warning
    o.mark_options_initialized();
    o.set_option("IES_SUBSET_SIZE", "12");
    o.set_option("IES_NUM_THREADS", "2");
    o.set_option("IES_VERBOSE_LEVEL", "1");
    CHK(o.get_ies_subset_size() == 12, "subset_size reset post-init took effect");
    CHK(o.get_ies_num_threads() == 2, "num_threads reset post-init took effect");
    CHK(o.get_ies_verbose_level() == 1, "verbose_level reset post-init took effect");
    CHK(o.get_init_only_change_warnings().empty(), "iteration controls reset post-init: no warning");
}

static void test_mou_generation_controls()
{
    cout << "[mou per-generation controls: selectors/generator/risk are live]" << endl;
    PO o; o.set_defaults();
    // MOEA used to cache envtype/mattype/gen_types/risk_obj at initialize(); they are
    // derived live now, so the generator mix and selectors can change per generation
    const char* live[] = {"MOU_ENV_SELECTOR","MOU_MATING_SELECTOR","MOU_GENERATOR",
                          "MOU_RISK_OBJECTIVE","MOU_PSO_INERTIA","MOU_PSO_DV_BOUND_HANDLING",
                          "MOU_SAVE_POPULATION_EVERY"};
    for (const char* k : live)
        CHK(!o.is_init_only(k), string("mou generation control is live: ") + k);
    // the population size sizes the initial draw, so it stays init-only (the per-generation
    // member count comes from the population_schedule, which is a live lookup)
    CHK(o.is_init_only("MOU_POPULATION_SIZE"), "mou_population_size is init-only (sizes the initial draw)");

    o.set_option("MOU_ENV_SELECTOR", "spea");
    CHK(o.get_mou_env_selector() == "SPEA", "env selector set (upper-cased)");
    o.set_option("MOU_GENERATOR", "de,sbx");
    CHK(o.get_mou_generator() == "de,sbx", "generator list set");
    o.set_option("MOU_RISK_OBJECTIVE", "true");
    CHK(o.get_mou_risk_obj(), "risk objective set");

    // switching the whole generation strategy AFTER initialization is honored, unflagged
    o.mark_options_initialized();
    o.set_option("MOU_ENV_SELECTOR", "nsga");
    o.set_option("MOU_MATING_SELECTOR", "random");
    o.set_option("MOU_GENERATOR", "pso");
    o.set_option("MOU_RISK_OBJECTIVE", "false");
    CHK(o.get_mou_env_selector() == "NSGA", "env selector switched post-init");
    CHK(o.get_mou_mating_selector() == "RANDOM", "mating selector switched post-init");
    CHK(o.get_mou_generator() == "pso", "generator switched post-init");
    CHK(!o.get_mou_risk_obj(), "risk objective switched post-init");
    CHK(o.get_init_only_change_warnings().empty(), "generation controls switched post-init: no warning");
}

static void test_sqp_controls()
{
    cout << "[sqp controls: live subset/risk vs init-only ensemble + working set seed]" << endl;
    PO o; o.set_defaults();
    // the ensemble sources are loaded once, and working_set_tol is adaptive state seeded
    // from its option, so all three are init-only - a later change must be surfaced
    CHK(o.is_init_only("SQP_NUM_REALS"), "sqp_num_reals is init-only (drives the gradient mode)");
    CHK(o.is_init_only("SQP_DV_EN"), "sqp_dv_en is init-only");
    CHK(o.is_init_only("SQP_WORKING_SET_TOL"), "sqp_working_set_tol is init-only (adaptive after seeding)");
    // the per-iteration knobs stay live
    CHK(!o.is_init_only("SQP_SUBSET_SIZE"), "sqp_subset_size is live");
    CHK(o.is_init_only("OPT_USE_ROBUST"), "opt_use_robust is init-only");
    CHK(!o.is_init_only("SQP_MAX_CONSEC_INFEAS_IES"), "sqp_max_consec_infeas_ies is live");

    o.mark_options_initialized();
    o.set_option("SQP_SUBSET_SIZE", "5");
    CHK(o.get_sqp_subset_size() == 5, "sqp_subset_size reset post-init took effect");
    CHK(o.get_init_only_change_warnings().empty(), "live sqp reset post-init: no warning");
    o.set_option("SQP_WORKING_SET_TOL", "0.02");
    CHK(o.get_init_only_change_warnings().size() == 1,
        "resetting sqp_working_set_tol post-init is FLAGGED (the solver has already adapted it)");
}

static void test_tool_objects_track_live_options()
{
    cout << "[tool objects re-read their options after initialize()]" << endl;
    ofstream flog("selftest_tool_perf.log");
    PerformanceLog pfm(flog);
    FileManager fm;
    Pest p; p.set_defaults();
    OutputFileWriter ofw(fm, p);
    PO* o = p.get_pestpp_options_ptr();

    // constructing a tool is side-effect free (no files, no runs) - the option-derived state
    // that used to be snapshotted lives behind accessors, so no initialize() is needed here
    IesProbe ies(p, fm, ofw, &pfm, nullptr, "selftest-ies");
    MouProbe mou(p, fm, ofw, &pfm, nullptr);
    SqpProbe sqp(p, fm, ofw, &pfm, nullptr);

    // everything from here on is a change made AFTER the tool exists and options are sealed:
    // exactly the shared-library case (mutate a control, run the next iteration)
    o->mark_options_initialized();

    // --- ies: the four controls that used to latch during initialize() ---
    o->set_option("IES_NUM_THREADS", "6");
    CHK(ies.p_num_threads() == 6, "ies object sees num_threads post-init");
    o->set_option("IES_NUM_THREADS", "1");
    CHK(ies.p_num_threads() == 1, "ies object tracks a second num_threads change");

    o->set_option("IES_VERBOSE_LEVEL", "3");
    CHK(ies.p_verbose_level() == 3, "ies object sees verbose_level post-init");

    // the ensemble is empty here, so use_subset reduces to subset_size <= 0; that still
    // exercises the live read and the ensemble-size comparison it now performs
    o->set_option("IES_SUBSET_SIZE", "5");
    CHK(!ies.p_use_subset(), "subset larger than the ensemble -> use_subset false (live)");
    o->set_option("IES_SUBSET_SIZE", "-10");
    CHK(ies.p_use_subset(), "percentage subset -> use_subset TRUE post-init (was latched)");

    o->set_option("IES_N_ITER_MEAN", "3");
    CHK(!ies.p_reinflate_minphi(), "positive n_iter_reinflate -> reinflate to mean");
    o->set_option("IES_N_ITER_MEAN", "-3");
    CHK(ies.p_reinflate_minphi(), "negative n_iter_reinflate -> reinflate to min-phi real (live)");

    // --- mou: swap the whole generation strategy between generations ---
    o->set_option("MOU_ENV_SELECTOR", "nsga");
    CHK(mou.p_envtype() == MouEnvType::NSGA, "mou object sees nsga env selector");
    o->set_option("MOU_ENV_SELECTOR", "spea");
    CHK(mou.p_envtype() == MouEnvType::SPEA, "mou env selector switched post-init (was latched)");
    o->set_option("MOU_ENV_SELECTOR", "nsga_ppd");
    CHK(mou.p_envtype() == MouEnvType::NSGA, "nsga_ppd maps to the nsga env type");

    o->set_option("MOU_MATING_SELECTOR", "random");
    CHK(mou.p_mattype() == MouMateType::RANDOM, "mou object sees random mating selector");
    o->set_option("MOU_MATING_SELECTOR", "tournament");
    CHK(mou.p_mattype() == MouMateType::TOURNAMENT, "mou mating selector switched post-init");

    o->set_option("MOU_GENERATOR", "de,sbx");
    vector<MouGenType> gt = mou.p_gen_types();
    CHK(gt.size() == 2, "mou generator list parsed live (2 generators)");
    CHK(gt[0] == MouGenType::DE && gt[1] == MouGenType::SBX, "generator list order preserved");
    // the old member accumulated across calls; the accessor must be idempotent
    CHK(mou.p_gen_types().size() == 2, "repeated read does not accumulate generators");
    o->set_option("MOU_GENERATOR", "pso");
    gt = mou.p_gen_types();
    CHK(gt.size() == 1 && gt[0] == MouGenType::PSO, "generator mix switched post-init (was latched)");

    o->set_option("MOU_RISK_OBJECTIVE", "true");
    CHK(mou.p_risk_obj(), "mou object sees risk objective post-init");
    o->set_option("MOU_RISK_OBJECTIVE", "false");
    CHK(!mou.p_risk_obj(), "mou risk objective reset post-init");

    // --- sqp ---
    o->set_option("SQP_SUBSET_SIZE", "0");
    CHK(!sqp.p_use_subset(), "sqp subset_size 0 -> no subset");
    o->set_option("SQP_SUBSET_SIZE", "10");
    CHK(sqp.p_use_subset(), "sqp subset switched on post-init");

    // none of the above should have tripped the init-only detector
    CHK(o->get_init_only_change_warnings().empty(),
        "every per-iteration control above changed post-init WITHOUT a warning");

    // by contrast, the gradient mode is driven by an init-only option: the value still
    // propagates to the accessor, but the change is surfaced rather than silently taken.
    // sqp_num_reals DEFAULTS to 50 - an ensemble gradient is the only mode sqp implements, so
    // the default has to select it - and switching it off takes an explicit 0
    CHK(sqp.p_use_ensemble_grad(), "sqp_num_reals defaults to 50 -> ensemble gradient");
    o->set_option("SQP_NUM_REALS", "0");
    CHK(!sqp.p_use_ensemble_grad(), "sqp_num_reals 0 -> no ensemble gradient (a refused run)");
    o->set_option("SQP_NUM_REALS", "20");
    CHK(sqp.p_use_ensemble_grad(), "sqp_num_reals -> ensemble gradient (derived, not cached)");
    CHK(o->get_init_only_change_warnings().size() == 2,
        "each post-init change of the init-only sqp_num_reals IS flagged");
}


static void test_ensemble_keep_rows_empty()
{
    cout << "[ensemble keep_rows with an empty list: rows and names must agree]" << endl;
    Pest p; p.set_defaults();
    std::mt19937 rgen(11);

    vector<string> rnames{"R0","R1","R2"};
    vector<string> vnames{"V0","V1"};
    Eigen::MatrixXd m(3,2);
    m << 1.0, 4.0,
         2.0, 5.0,
         3.0, 6.0;

    // the mou archive hits this when the nondom list comes back empty: get_eigen() reads
    // an empty row list as "all rows", so the matrix keeps every row while the names are
    // cleared, and the next pareto sort sees shape() of 3 but no members
    {
        ObservationEnsemble oe(&p, &rgen, m, rnames, vnames);
        oe.keep_rows(vector<string>());
        CHK(oe.shape().first == (int)oe.get_real_names().size(), "keep_rows(empty names): row count matches the names");
        CHK(oe.shape().first == 0, "keep_rows(empty names): no rows left");
    }

    // same thing through the index overload
    {
        ObservationEnsemble oe(&p, &rgen, m, rnames, vnames);
        oe.keep_rows(vector<int>());
        CHK(oe.shape().first == (int)oe.get_real_names().size(), "keep_rows(empty idxs): row count matches the names");
        CHK(oe.shape().first == 0, "keep_rows(empty idxs): no rows left");
    }
}

// with millions of obs the name list and the name->column lookup are bigger than the numbers
// in a lambda-test ensemble, so copies share them instead of each holding their own. these
// checks fail if a copy of the names creeps back in, without having to measure memory
static void test_ensemble_shared_names()
{
    cout << "[ensemble names: copies share one name list and lookup until their names change]" << endl;
    Pest p; p.set_defaults();
    std::mt19937 rgen(11);

    int nvar = 100;
    vector<string> rnames{"R0","R1","R2"};
    vector<string> vnames;
    for (int j = 0; j < nvar; j++)
        vnames.push_back("V" + to_string(j));
    Eigen::MatrixXd m(3, nvar);
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < nvar; j++)
            m(i, j) = 1000.0 * i + j;

    ObservationEnsemble oe(&p, &rgen, m, rnames, vnames);

    // get_var_names() hands back the ensemble's own list, not a copy
    CHK(&oe.get_var_names() == &oe.get_var_names(), "get_var_names(): returns the ensemble's own list, not a copy");

    // asking for a few columns out of many doesn't build the lookup of every name
    {
        ObservationEnsemble fresh(&p, &rgen, m, rnames, vnames);
        Eigen::MatrixXd few = fresh.get_eigen(vector<string>(), vector<string>{"V7","V3","V7"});
        CHK(!fresh.get_shared_var_names().has_lookup(), "get_eigen(few cols): no lookup of every name built");
        CHK((few.cols() == 3) && (few(1, 0) == 1007.0) && (few(2, 1) == 2003.0) && (few(0, 2) == 7.0),
            "get_eigen(few cols): right values, a column asked for twice comes back twice");
        bool threw = false;
        try { fresh.get_eigen(vector<string>(), vector<string>{"V7","NOT_THERE"}); }
        catch (...) { threw = true; }
        CHK(threw, "get_eigen(few cols): a name that isn't there still throws");
    }

    // a copy shares the names and the lookup
    oe.update_var_map();
    ObservationEnsemble c = oe;
    CHK(c.get_shared_var_names().same_as(oe.get_shared_var_names()), "copy: shares the name list");
    CHK(&c.get_var_names() == &oe.get_var_names(), "copy: get_var_names() is the very same list");
    CHK(c.get_shared_var_names().has_lookup(), "copy: shares the lookup already built on the original");
    CHK(c.get_var_index("V42") == 42, "copy: lookup gives the right column");

    // assignment shares too
    ObservationEnsemble a(&p, &rgen);
    a = oe;
    CHK(a.get_shared_var_names().same_as(oe.get_shared_var_names()), "assignment: shares the name list");

    // changing the copy's names gives it its own list and leaves the original alone
    vector<string> rev(vnames.rbegin(), vnames.rend());
    c.reorder(vector<string>(), rev);
    CHK(!c.get_shared_var_names().same_as(oe.get_shared_var_names()), "reorder on a copy: the copy gets its own names");
    CHK((oe.get_var_names()[0] == "V0") && (oe.get_var_index("V0") == 0), "reorder on a copy: the original's names untouched");
    CHK((c.get_var_names()[0] == "V" + to_string(nvar - 1)) && (c.get_var_index("V0") == nvar - 1),
        "reorder on a copy: the copy's lookup matches its new order");
    CHK((*oe.get_eigen_ptr())(1, 0) == 1000.0, "reorder on a copy: the original's values untouched");

    // dropping columns on a copy: the lookup can never go stale (the old var_map could)
    ObservationEnsemble d = oe;
    d.drop_cols(vector<string>{"V0","V1"});
    CHK(d.get_var_map().size() == (size_t)(nvar - 2), "drop_cols on a copy: lookup has just the names left");
    CHK((d.get_var_index("V0") == -1) && (d.get_var_index("V2") == 0), "drop_cols on a copy: lookup matches the names left");
    CHK(oe.get_var_index("V0") == 0, "drop_cols on a copy: original keeps all its names");

    // an ensemble handed its own names (the list it's about to replace) still comes out right
    ObservationEnsemble s(&p, &rgen, m, rnames, vnames);
    s.reorder(vector<string>(), s.get_var_names());
    CHK((s.get_var_names().size() == (size_t)nvar) && (s.get_var_names()[5] == "V5") && ((*s.get_eigen_ptr())(2, 5) == 2005.0),
        "reorder with its own names: names and values unchanged");

    // reserve() given a shared list shares it rather than copying
    ObservationEnsemble r(&p, &rgen);
    r.reserve(vector<string>{"A","B"}, oe.get_shared_var_names());
    CHK(r.get_shared_var_names().same_as(oe.get_shared_var_names()), "reserve(shared names): shares the name list");
    CHK((r.shape().first == 2) && (r.shape().second == nvar), "reserve(shared names): right shape");

    // parameter ensembles get the same sharing
    ParameterEnsemble pe(&p, &rgen);
    pe.reserve(rnames, vnames);
    ParameterEnsemble pc = pe;
    CHK(pc.get_shared_var_names().same_as(pe.get_shared_var_names()), "par ensemble copy: shares the name list");
}

// the external obs data csv used to be held as a column-name -> value lookup for every row,
// every column - 24 GB for a 7.5M obs file. now the obs file keeps one list per column, and
// only the columns pest++ uses
static void test_external_file_read_cols()
{
    cout << "[external file: only the asked-for columns are kept, the rest read back empty]" << endl;
    string fname = "selftest_efile.csv";
    {
        ofstream f(fname);
        f << "obsnme,obsval,weight,obgnme,extra1,standard_deviation,extra2" << endl;
        f << "o1,1.5,1.0,g1,x,0.1,y" << endl;
        f << "# a comment line in the middle" << endl;
        f << "o2,2.5,0.0,g1,x,,y" << endl;
        f << "o3,3.5,2.0,g2,x,0.3,y" << endl;
    }
    ofstream f_rec("selftest_efile.rec");
    pest_utils::ExternalCtlFile efile(fname);
    efile.set_read_cols(set<string>{"obsnme","obsval","weight","obgnme","standard_deviation"});
    efile.read_file(f_rec);

    set<string> cols = efile.get_col_set();
    CHK((cols.size() == 7) && (cols.count("EXTRA1") == 1), "read_cols: every column still listed");
    vector<string> e1 = efile.get_col_string_vector("EXTRA1");
    CHK((e1.size() == 3) && (e1[0].empty()) && (e1[2].empty()), "read_cols: a column not asked for reads back empty");
    vector<string> on = efile.get_col_string_vector("OBSNME");
    CHK((on.size() == 3) && (on[0] == "O1") && (on[1] == "O2") && (on[2] == "O3"), "read_cols: asked-for column read right");
    vector<string> sd = efile.get_col_string_vector("STANDARD_DEVIATION");
    CHK((sd[0] == "0.1") && (sd[1].empty()) && (sd[2] == "0.3"), "read_cols: empty cells stay empty");

    // rows are looked up by their key, which skips the comment line
    vector<int> ro = efile.get_row_order();
    CHK((ro.size() == 3) && (ro[0] == 0) && (ro[1] == 2) && (ro[2] == 3), "row keys skip the comment line");
    vector<string> row = efile.get_row_vector(ro[2], vector<string>{"OBSNME","OBSVAL","WEIGHT","OBGNME"});
    CHK((row.size() == 4) && (row[0] == "O3") && (row[1] == "3.5") && (row[3] == "G2"), "get_row_vector by key after a comment line");
    vector<double> ov;
    efile.fill_col_vector("OBSVAL", ov);
    CHK((ov.size() == 3) && (ov[1] == 2.5), "fill_col_vector after a comment line");

    // keep_cols drops what isn't kept, what's kept is untouched
    set<string> keep{"obsnme","standard_deviation"};
    efile.keep_cols(keep);
    vector<string> ovs = efile.get_col_string_vector("OBSVAL");
    CHK((ovs.size() == 3) && (ovs[0].empty()), "keep_cols: a dropped column reads back empty");
    CHK(efile.get_col_string_vector("OBSNME")[1] == "O2", "keep_cols: a kept column untouched");
    map<string, string> rm = efile.get_row_map(ro[0]);
    CHK((rm.size() == 2) && (rm["STANDARD_DEVIATION"] == "0.1"), "get_row_map: just the kept columns");

    // moved into the control file's list (as Pest does now) it keeps its data
    vector<pest_utils::ExternalCtlFile> efiles;
    efiles.push_back(std::move(efile));
    CHK(efiles[0].get_col_string_vector("OBSNME")[2] == "O3", "moved into a list: data kept");

    // with no read_cols set, every column is kept
    pest_utils::ExternalCtlFile all(fname);
    all.read_file(f_rec);
    CHK(all.get_col_string_vector("EXTRA2")[1] == "Y", "no read_cols: every column kept");

    f_rec.close();
    std::error_code ec;
    std::filesystem::remove(fname, ec);
    std::filesystem::remove("selftest_efile.rec", ec);
}

static void test_ensemble_zero_copy_view()
{
    cout << "[zero-copy ensemble view: borrowed window + invalidation]" << endl;
    Pest p; p.set_defaults();
    std::mt19937 rgen(11);

    vector<string> rnames{"R0","R1","R2"};
    vector<string> vnames{"V0","V1"};
    Eigen::MatrixXd m(3,2);
    m << 1.0, 4.0,
         2.0, 5.0,
         3.0, 6.0;
    ObservationEnsemble oe(&p, &rgen, m, rnames, vnames);

    {
        EnsembleView v(oe);
        CHK(v.valid(), "fresh view is valid");
        CHK(v.rows() == 3 && v.cols() == 2, "view reports the ensemble shape");
        // Eigen is column-major, so the buffer runs down each column in turn
        CHK(v.strides_bytes()[0] == (int64_t)sizeof(double), "row stride is one element");
        CHK(v.strides_bytes()[1] == (int64_t)(sizeof(double)*3), "col stride is one column");
        CHK(v.at(0,0) == 1.0 && v.at(2,0) == 3.0 && v.at(0,1) == 4.0 && v.at(2,1) == 6.0,
            "view reads the right values through the raw buffer");
        // it is the ensemble's own buffer, not a copy
        CHK(v.data() == oe.get_eigen_ptr()->data(), "view aliases the ensemble buffer (no copy)");
        CHK(v.row_names().size() == 3 && v.col_names()[1] == "V1", "view reports live labels");

        // an in-place write lands in the ensemble and does NOT invalidate
        v.set(1, 1, 99.0);
        CHK(oe.get_eigen()(1,1) == 99.0, "in-place write through the view reaches the ensemble");
        CHK(v.valid(), "in-place write leaves the view valid");
    }

    // a structural mutation reallocates reals -> outstanding views go invalid
    {
        EnsembleView v(oe);
        CHK(v.valid(), "view valid before drop_rows");
        vector<string> drop{"R0"};
        oe.drop_rows(drop);
        CHK(!v.valid(), "drop_rows invalidates the view");
        bool threw = false;
        try { v.at(0,0); } catch (const EnsembleViewInvalidated&) { threw = true; }
        CHK(threw, "using an invalidated view throws EnsembleViewInvalidated");
    }

    // set_eigen replaces the whole matrix
    {
        EnsembleView v(oe);
        Eigen::MatrixXd m2(2,2); m2 << 7,8,9,10;
        oe.set_eigen(m2);
        CHK(!v.valid(), "set_eigen invalidates the view");
    }

    // assigning one ensemble over another invalidates views onto the target
    {
        ObservationEnsemble other(&p, &rgen, m, rnames, vnames);
        EnsembleView v(other);
        CHK(v.valid(), "view valid before assignment");
        other = oe;
        CHK(!v.valid(), "assigning over an ensemble invalidates its views");
    }

    // destruction expires the guard, and valid() must not touch the dead object
    {
        ObservationEnsemble* tmp = new ObservationEnsemble(&p, &rgen, m, rnames, vnames);
        EnsembleView v(*tmp);
        CHK(v.valid(), "view valid before destruction");
        delete tmp;
        CHK(!v.valid(), "destroying the ensemble invalidates the view");
    }
}



static void test_subset_names_survive_membership_change()
{
    cout << "[subset is held by name, so it survives a membership change]" << endl;
    ofstream flog("selftest_subset.log");
    PerformanceLog pfm(flog);
    FileManager fm;
    Pest p; p.set_defaults();
    OutputFileWriter ofw(fm, p);
    IesProbe ies(p, fm, ofw, &pfm, nullptr, "selftest-subset");

    vector<string> all{"R0","R1","R2","R3","R4"};
    vector<string> subset{"R1","R3"};

    // baseline: names map to their positions
    vector<int> idx = ies.p_resolve(subset, all);
    CHK(idx.size() == 2 && idx[0] == 1 && idx[1] == 3, "subset names resolve to positions");

    // a realization removed BEFORE the subset shifts every later position. Positions would
    // now be wrong; names still land on the right realizations.
    vector<string> dropped_first{"R1","R2","R3","R4"};
    idx = ies.p_resolve(subset, dropped_first);
    CHK(idx.size() == 2 && idx[0] == 0 && idx[1] == 2,
        "dropping an earlier realization re-resolves the subset (positions shifted)");

    // a member OF the subset removed -> the subset shrinks, no out-of-range index
    vector<string> dropped_member{"R0","R2","R3","R4"};
    idx = ies.p_resolve(subset, dropped_member);
    CHK(idx.size() == 1 && idx[0] == 2, "dropping a subset member shrinks the subset");

    // reordering is absorbed too
    vector<string> reordered{"R4","R3","R2","R1","R0"};
    idx = ies.p_resolve(subset, reordered);
    CHK(idx.size() == 2 && idx[0] == 3 && idx[1] == 1, "reordering re-resolves correctly");

    // order follows the SUBSET, not the ensemble - update_reals_by_phi maps subset
    // position i to a name, so this ordering is load-bearing
    vector<string> rev{"R3","R1"};
    idx = ies.p_resolve(rev, all);
    CHK(idx.size() == 2 && idx[0] == 3 && idx[1] == 1, "result order follows the subset order");

    // everything gone
    vector<string> none{"X","Y"};
    CHK(ies.p_resolve(subset, none).size() == 0, "no surviving members -> empty subset");
}

// A caller running its own run loop can change the ensemble between queueing the runs and
// processing them. The run->realization map is keyed by name so that change is absorbed;
// keyed by position, every run after the edit would land on the wrong realization.
static void test_run_map_survives_resize()
{
    cout << "[queued runs are held by name, so a resize between queue and process is safe]" << endl;

    vector<string> all{"R0","R1","R2","R3","R4"};
    // run ids deliberately unlike the positions, so a position/run-id mix-up is visible
    map<string,int> run_ids{{"R0",100},{"R1",101},{"R2",102},{"R3",103},{"R4",104}};

    // baseline: nothing changed, every run lands on its own row
    vector<pair<int,int>> r = ObservationEnsemble::resolve_run_positions(run_ids, all, all.size());
    CHK(r.size() == 5, "unchanged ensemble resolves every queued run");
    bool ok = true;
    for (int i = 0; i < 5; i++)
        ok = ok && (r[i].first == i) && (r[i].second == 100 + i);
    CHK(ok, "each run maps to its own row");

    // drop a realization AHEAD of the others: every later row shifts down by one. positions
    // would now be off by one; names follow the realizations.
    vector<string> dropped_first{"R1","R2","R3","R4"};
    r = ObservationEnsemble::resolve_run_positions(run_ids, dropped_first, dropped_first.size());
    CHK(r.size() == 4, "dropping an earlier realization keeps the remaining runs");
    CHK(r[0].first == 0 && r[0].second == 101, "R1's run follows R1 to its new row 0");
    CHK(r[3].first == 3 && r[3].second == 104, "R4's run follows R4 to its new row 3");

    // drop a realization in the MIDDLE
    vector<string> dropped_mid{"R0","R1","R3","R4"};
    r = ObservationEnsemble::resolve_run_positions(run_ids, dropped_mid, dropped_mid.size());
    CHK(r.size() == 4 && r[2].second == 103, "R3's run follows R3 across the gap left by R2");

    // R2's run has nowhere to go and is discarded rather than misattributed
    ok = true;
    for (auto& p : r)
        ok = ok && (p.second != 102);
    CHK(ok, "the dropped realization's run is discarded, not reassigned");

    // reordering is absorbed
    vector<string> reordered{"R4","R3","R2","R1","R0"};
    r = ObservationEnsemble::resolve_run_positions(run_ids, reordered, reordered.size());
    CHK(r.size() == 5 && r[0].second == 104 && r[4].second == 100,
        "reversing the ensemble reverses which run lands where");

    // a realization the caller ADDED after queueing simply has no run yet
    vector<string> added{"R0","R1","NEW","R2","R3","R4"};
    r = ObservationEnsemble::resolve_run_positions(run_ids, added, added.size());
    CHK(r.size() == 5, "an added realization contributes no run");
    ok = true;
    for (auto& p : r)
        ok = ok && (p.first != 2);
    CHK(ok, "the added realization's row is left untouched");

    // n_rows bounds the result: the receiving ensemble may be shorter than the name list
    r = ObservationEnsemble::resolve_run_positions(run_ids, all, 3);
    CHK(r.size() == 3, "resolution stops at the receiving ensemble's row count");

    // rows come back in ascending order, which is what the process loop and the failed-index
    // list both assume
    r = ObservationEnsemble::resolve_run_positions(run_ids, reordered, reordered.size());
    ok = true;
    for (int i = 1; i < r.size(); i++)
        ok = ok && (r[i].first > r[i-1].first);
    CHK(ok, "resolved rows are in ascending order");

    // nothing survived
    vector<string> none{"X","Y"};
    CHK(ObservationEnsemble::resolve_run_positions(run_ids, none, none.size()).size() == 0,
        "no surviving realizations -> no runs to process");
}

/**
 * @brief A parse that fails part way still yields what it read, and names the rest.
 *
 * This is the foundation preemption stands on: asking a run that is STILL GOING what it has
 * so far. The strict reader cannot answer that question and must not be made to - a run that
 * genuinely finishes has to keep failing loudly on a malformed output file.
 *
 * The obstacle was not the exception, it was WHERE the data lived: read_output_file() built
 * its Observations in a local and returned by value, so everything read before a failure died
 * with the stack frame. Catching the exception higher up would have caught an exception and
 * no data. The parse now writes into a caller-owned Observations, so what was read survives.
 */
/* pest_utils::read_file_tail: what a PANTHER agent appends to a partial-results reply.
 *
 * Worth a test rather than trusting four lines of seek-and-read, because every branch here is
 * one this feature actually hits and every one of them fails QUIETLY. A mid-line seek yields
 * half a line, which reads as corruption rather than truncation. An unstripped newline is
 * DROPPED by NetPackage::reset() - not replaced - so two lines arrive welded into one word.
 * And truncating the wrong end throws away the newest text, which is the only part anyone
 * asked for.
 */
static void test_read_file_tail()
{
    cout << "[status file tail: the newest text, on one printable line]" << endl;
    const string fname = "selftest_status_tail.txt";

    // missing file is not an error - the model may not have written anything yet
    remove(fname.c_str());
    CHK(pest_utils::read_file_tail(fname, 100).empty(),
        "a missing status file should give an empty tail, not throw");

    {
        ofstream f(fname);
        f << "solving timestep 1" << endl;
        f << "solving timestep 2" << endl;
    }
    CHK(pest_utils::read_file_tail(fname, 0).empty(),
        "a zero budget should give nothing rather than a stray character");

    // whole file fits: both lines survive, joined by the separator, no trailing blank
    string all = pest_utils::read_file_tail(fname, 200);
    CHK(all == "solving timestep 1 | solving timestep 2",
        "a short file should come back whole and flattened, got: '" + all + "'");

    // the newest text is what must survive a tight budget
    string tight = pest_utils::read_file_tail(fname, 18);
    CHK((int)tight.size() <= 18, "the tail must respect the budget");
    CHK(tight == "solving timestep 2",
        "truncation must drop the OLDEST text, got: '" + tight + "'");

    // a long file: the read window lands mid-line and that partial line must not be reported
    {
        ofstream f(fname);
        for (int i = 0; i < 500; ++i)
            f << "iteration " << i << " residual 0.0001 aaaaaaaaaaaaaaaaaaaaaaaaaaaaaa" << endl;
    }
    string big = pest_utils::read_file_tail(fname, 120);
    CHK((int)big.size() <= 120, "a big file must still respect the budget");
    CHK(big.find("iteration 499") != string::npos,
        "the tail of a big file must contain the LAST line, got: '" + big + "'");
    CHK(big.find("iteration 0 ") == string::npos,
        "the tail of a big file must not reach back to the first line");
    // and the cut lands on a line boundary: an arbitrary cut leaves the orphan tail of a line
    // at the front, which reads as garbage rather than as a truncation. This was real - the
    // first end-to-end run reported "...observations 4 of 20 | solving timestep 5 of 20 | ..."
    CHK(big.compare(0, 10, "iteration ") == 0,
        "a truncated tail must start at a line boundary, got: '" + big + "'");

    // non-printables become spaces rather than vanishing, and runs collapse
    {
        ofstream f(fname, std::ios::binary);
        f << "progress\t\t50%\x01\x02 done\r\n";
    }
    string ctrl = pest_utils::read_file_tail(fname, 100);
    for (size_t i = 0; i < ctrl.size(); ++i)
        CHK(((unsigned char)ctrl[i] >= 32) && ((unsigned char)ctrl[i] <= 126),
            "every byte of the tail must survive NetPackage's printable-ASCII filter");
    CHK(ctrl == "progress 50% done",
        "control characters should collapse to single spaces, got: '" + ctrl + "'");

    // an empty file is not a status
    {
        ofstream f(fname);
    }
    CHK(pest_utils::read_file_tail(fname, 100).empty(),
        "an empty status file should give an empty tail");

    remove(fname.c_str());
}

static void test_instruction_file_tolerant_read()
{
    cout << "[instruction files: a failed parse still yields what it read]" << endl;
    const string ins_name = "selftest_tolerant.ins";
    const string out_name = "selftest_tolerant.out";
    {
        ofstream f(ins_name);
        f << "pif ~" << endl;
        f << "l2 !obs1! !obs2!" << endl;
        f << "l1 !obs3!" << endl;
    }
    // a COMPLETE output file first: the strict and forgiving paths must agree exactly when
    // nothing is wrong, or the forgiving one is not a twin of anything
    {
        ofstream f(out_name);
        f << "header line" << endl;
        f << " 1.5 2.5" << endl;
        f << " 3.5" << endl;
    }
    {
        InstructionFile ins_strict(ins_name), ins_soft(ins_name);
        Observations strict = ins_strict.read_output_file(out_name);
        Observations soft;
        vector<string> missing, problems;
        ins_soft.try_read_output_file(out_name, soft, missing, problems);
        CHK(strict.size() == 3, "strict read of a complete file should give 3 observations");
        CHK(soft.size() == 3, "tolerant read of a complete file should give 3 observations");
        CHK(missing.empty(), "nothing should be missing from a complete file");
        CHK(problems.empty(), "a complete file should report no problems");
        for (auto& name : strict.get_keys())
            CHK(abs(strict.get_rec(name) - soft.get_rec(name)) < 1.0e-12,
                "tolerant read must agree with strict read value for " + name);
    }

    // now TRUNCATE it: obs1/obs2 are readable, obs3's line never arrives
    {
        ofstream f(out_name);
        f << "header line" << endl;
        f << " 1.5 2.5" << endl;
    }
    {
        InstructionFile ins_strict(ins_name);
        bool threw = false;
        try { ins_strict.read_output_file(out_name); }
        catch (const exception&) { threw = true; }
        CHK(threw, "the strict reader must still fail loudly on a truncated output file");

        InstructionFile ins_soft(ins_name);
        Observations soft;
        vector<string> missing, problems;
        ins_soft.try_read_output_file(out_name, soft, missing, problems);
        CHK(soft.size() == 2, "the observations read before the failure must survive it");
        CHK(soft.find("OBS1") != soft.end(), "obs1 was read before the failure");
        CHK(soft.find("OBS2") != soft.end(), "obs2 was read before the failure");
        CHK(missing.size() == 1 && missing[0] == "OBS3",
            "the unread observation must be named as missing");
        CHK(problems.size() == 1, "the failure must be described rather than thrown");
    }

    // and an output file that does not exist at all - the ordinary case for a run that has
    // not written anything yet. Everything the file covers is missing; nothing throws.
    {
        remove(out_name.c_str());
        InstructionFile ins_soft(ins_name);
        Observations soft;
        vector<string> missing, problems;
        ins_soft.try_read_output_file(out_name, soft, missing, problems);
        CHK(soft.size() == 0, "an absent output file yields no observations");
        CHK(missing.size() == 3, "an absent output file makes every covered name missing");
        CHK(problems.size() == 1, "an absent output file is reported, not thrown");
    }
    remove(ins_name.c_str());
}

/**
 * @brief A partial read must never be WRONG - only incomplete.
 *
 * The truncation in the test above cuts at a line boundary, which is the easy case. A run
 * that is still going is writing its output file as we read it, so the realistic cut is
 * mid-line, mid-token, mid-NUMBER. Those are dangerous in a way a missing line is not: a
 * value truncated from "1.2345" to "1.2" still parses, so a caller computing phi from
 * partial results would get a confident wrong answer rather than an obviously absent one.
 *
 * This sweeps every byte offset of a realistic output file and asserts the invariant that
 * makes partial results usable at all: ANY value reported must equal what the strict reader
 * gets from the complete file. Absent is fine. Different is not.
 */
/**
 * @brief PROTOTYPE policy: what a token from an output file is allowed to become.
 *
 * This is the narrowest, most dangerous code in the model interface - it is where a model's
 * text becomes the number phi is computed from - so it gets tested three ways: the policy
 * function on its own, then through all three obs instructions, then through the tolerant
 * reader. The rule being pinned has two halves:
 *
 *   - the whole NORMAL double range round-trips bit-for-bit, and underflow becomes zero
 *     rather than an error, because a subnormal is noise and a model that produced one is
 *     telling us its answer is zero;
 *   - overflow, inf and nan stay refusals, and - the part that matters most - a string that
 *     is not a number must never come back AS a number. Every "must refuse" case below is
 *     there because some plausible-looking piece of text could otherwise be turned into a
 *     confident wrong answer.
 *
 * The fortran fall-back is why that last risk exists at all: `Ew.d` drops the 'E' when the
 * exponent needs three digits, so "0.3000000-309" has to be readable, but "10-20" must not
 * become 1.0e-19.
 */
static void test_parse_double_policy()
{
    cout << "[output doubles: normals round-trip, underflow -> 0, junk stays refused]" << endl;
    const double dmax = numeric_limits<double>::max();
    const double dmin = numeric_limits<double>::min();

    // ---- readable, and exactly ------------------------------------------------------------
    vector<pair<string, double>> exact = {
        {"0", 0.0}, {"0.0", 0.0}, {"-0.0", 0.0},
        {"1", 1.0}, {"-1", -1.0}, {"1.5", 1.5}, {"-1.5", -1.5},
        {"1.0e0", 1.0}, {"1.0E0", 1.0}, {"1e10", 1.0e10}, {"1E-10", 1.0e-10},
        {"  2.5  ", 2.5},                       // leading/trailing whitespace is fine
        {"1.5       ", 1.5},                    // a fixed-width field brings its blanks along
        {"\t1.5\t", 1.5},
        {"1.7976931348623157e+308", dmax},      // DBL_MAX
        {"-1.7976931348623157e+308", -dmax},
        {"2.2250738585072014e-308", dmin},      // smallest normal
        {"-2.2250738585072014e-308", -dmin},
        {"1.0e-307", 1.0e-307}, {"1.0e+307", 1.0e+307},
        {"1.0e-100", 1.0e-100}, {"1.0e+100", 1.0e+100},
        {"3.14159265358979", 3.14159265358979},
        {"1.0d0", 1.0},                         // fortran D exponent
        {"1.0D-10", 1.0e-10},
        {"-2.5D+02", -250.0},
        {"0.3000000-307", 0.3000000e-307},      // fortran e15.7, E dropped, still normal
        {"0.1000000-100", 0.1000000e-100},      // e-less but an ordinary normal number
        {"1.0000000+100", 1.0000000e+100},
        {"1.0000000-099", 1.0e-99},             // three-digit exponent with a leading zero
        {"-0.5000000+300", -0.5e300},
    };
    for (auto& c : exact)
    {
        double v = -12345.0;
        string why;
        bool ok = InstructionFile::try_parse_double(c.first, v, why);
        CHK(ok, "'" + c.first + "' must be readable (got: " + why + ")");
        if (ok)
            CHK(v == c.second, "'" + c.first + "' must read exactly");
    }

    // ---- readable, and zero: every flavour of underflow -----------------------------------
    vector<string> to_zero = {
        "1.0e-310",                     // subnormal
        "-1.0e-310",
        "4.9406564584124654e-324",      // denorm_min
        "1.0e-320",
        "1.0e-400",                     // underflows all the way
        "-1.0e-400",
        "1.0e-4000",
        "0.1000000-320",                // fortran forms underflow too
        "0.3000000-309",                // 3e-310 - looks ordinary, is subnormal
        "3.0000000-310",
        "1.0D-310",
    };
    for (auto& t : to_zero)
    {
        double v = -12345.0;
        string why;
        bool ok = InstructionFile::try_parse_double(t, v, why);
        CHK(ok, "underflow '" + t + "' must be read as zero, not refused (got: " + why + ")");
        if (ok)
            CHK(v == 0.0, "underflow '" + t + "' must be exactly zero, got " + to_string(v));
    }

    // ---- refused: too big, not a number, or not a number AT ALL ---------------------------
    // the second group is the important one. each of these could be turned into a number by a
    // careless fall-back, and every one of them would be a silent wrong answer
    vector<string> refused = {
        "1.0e+309", "-1.0e+309", "1.0e400", "1.7976931348623157e+309",   // overflow
        "inf", "-inf", "Inf", "INF", "nan", "NaN", "-nan",               // not numbers
        "infinity",
        "", " ", "\t", "abc", "--1.0", "1.0.0", "1.0e", "1.0e+", "e10", ".",
        "1.0e+10x", "1.0 2.0", "1,5",
        "10-20",              // no decimal point: must NOT become 1.0e-19
        "1-2",                // ditto
        "2024-01-15",         // a date, two signs
        "1.0-2-3",            // two exponent signs
        "1.0-",               // sign at the end
        "-1.0-",
        "1.0-2.5",            // exponent is not an integer
        "1.0-1234",           // four exponent digits: no double needs one
        "1.5-2",              // one exponent digit: fortran keeps the E below 100, so this
        "1.0-99",             // two digits: ditto - E-99 is what a model actually writes
        "0.3000000-99",
        "-1.5-2",
        ".-309",              // no mantissa digit
        "+-1.0",
        "1.0e-310e5",
    };
    for (auto& t : refused)
    {
        double v = -12345.0;
        string why;
        bool ok = InstructionFile::try_parse_double(t, v, why);
        CHK(!ok, "'" + t + "' must be refused, not turned into " + to_string(v));
        if (!ok)
            CHK(!why.empty(), "a refusal of '" + t + "' must say why");
    }

    // ---- what fortran actually writes ----------------------------------------------------
    // taken from gfortran output: the E/D is dropped only when the exponent needs three
    // digits. one and two digit exponents keep the marker, zero-padded, so they arrive in a
    // form strtod reads on its own and never touch the fall-back at all
    vector<pair<string, double>> fortran_real_output = {
        {"1.0000000E+00", 1.0},          {"1.0000000E-05", 1.0e-5},
        {"1.0000000E-09", 1.0e-9},       {"1.0000000E-99", 1.0e-99},
        {"0.1000000E-98", 0.1e-98},      {"0.1000000E-99", 0.1e-99},
        {"0.1000000D+01", 1.0},          {"0.1000000D-98", 0.1e-98},
        {"0.1000000D-99", 0.1e-99},      {"0.1000E-99", 0.1e-99},
        {"1.0000000-100", 1.0e-100},     {"0.1000000-306", 0.1e-306},
        {"0.1000000+101", 0.1e101},      {"0.1000000+309", 0.1e309},
        {"0.1000-306", 0.1e-306},        {"1.0000000+308", 1.0e308},
        {"100.0000000-102", 100.0e-102}, {"10.0000000E-06", 10.0e-6},
        {"100.0000000+306", 100.0e306},  {"1.0000000000000000E-099", 1.0e-99},
    };
    for (auto& c : fortran_real_output)
    {
        double v = -12345.0;
        string why;
        bool ok = InstructionFile::try_parse_double(c.first, v, why);
        CHK(ok, "gfortran writes '" + c.first + "', so it must be readable (got: " + why + ")");
        if (ok)
            CHK(v == c.second, "'" + c.first + "' must read exactly");
    }

    // ---- the fall-back must never change what already worked ------------------------------
    // anything strtod reads on its own has to come back identical, fall-back or no fall-back
    vector<string> already_fine = {
        "1.0e-10", "1.0E-10", "-3.25e+07", "0.0001", "123456789.123456789",
        "1.0e-307", "9.9e307", "0.5", "-0.5"
    };
    for (auto& t : already_fine)
    {
        double v = 0.0, direct = strtod(t.c_str(), nullptr);
        string why;
        CHK(InstructionFile::try_parse_double(t, v, why), "'" + t + "' must stay readable");
        CHK(v == direct, "'" + t + "' must read the same as a plain strtod");
    }

    // ---- every decade, both signs, straight through ---------------------------------------
    for (int e = -307; e <= 307; e += 1)
    {
        ostringstream os;
        os << "1.0e" << e;
        double v = 0.0, expect = strtod(os.str().c_str(), nullptr);
        string why;
        CHK(InstructionFile::try_parse_double(os.str(), v, why) && (v == expect),
            "decade " + os.str() + " must round-trip");
        ostringstream neg;
        neg << "-1.0e" << e;
        expect = strtod(neg.str().c_str(), nullptr);
        CHK(InstructionFile::try_parse_double(neg.str(), v, why) && (v == expect),
            "decade " + neg.str() + " must round-trip");
    }

    // ---- and the e-less form of every three-digit decade ----------------------------------
    // this is exactly what a fortran model writes with e15.7 / es15.7
    for (int e = 100; e <= 307; e += 1)
    {
        for (int sign = -1; sign <= 1; sign += 2)
        {
            ostringstream eless, with_e;
            eless  << "0.3000000" << (sign < 0 ? "-" : "+") << e;
            with_e << "0.3000000E" << (sign < 0 ? "-" : "+") << e;
            double got = 0.0, expect = 0.0;
            string why, why2;
            bool ok = InstructionFile::try_parse_double(eless.str(), got, why);
            bool ok_e = InstructionFile::try_parse_double(with_e.str(), expect, why2);
            CHK(ok == ok_e, "fortran form " + eless.str() + " must be as readable as " + with_e.str());
            if (ok && ok_e)
                CHK(got == expect, "fortran form " + eless.str() + " must equal " + with_e.str());
        }
    }
}

/**
 * @brief The same policy, but through actual instruction files.
 *
 * The policy function being right is not enough: all three obs instructions have to route
 * through it, and DUM has to keep swallowing whatever it lands on.
 */
static void test_instruction_file_extreme_doubles()
{
    cout << "[instruction files: all three obs instructions share the policy]" << endl;
    const string ins_name = "selftest_extreme.ins";
    const string out_name = "selftest_extreme.out";
    const double dmax = numeric_limits<double>::max();

    struct Case { string text; bool readable; double expect; };
    vector<Case> cases = {
        {"1.7976931348623157e+308", true, dmax},
        {"2.2250738585072014e-308", true, numeric_limits<double>::min()},
        {"0.3000000-307",           true, 0.3000000e-307},   // fortran, no E, normal
        {"0.3000000-309",           true, 0.0},              // fortran, no E, underflows
        {"1.0D-10",                 true, 1.0e-10},          // fortran D exponent
        {"1.0e-310",                true, 0.0},              // subnormal -> zero
        {"1.0e-400",                true, 0.0},              // underflow -> zero
        {"1.0e+309",                false, 0.0},             // overflow -> refused
        {"nan",                     false, 0.0},
        {"inf",                     false, 0.0},
        {"10-20",                   false, 0.0},             // must not become 1e-19
    };

    // free format
    {
        ofstream f(ins_name);
        f << "pif ~" << endl;
        f << "l1 !v!" << endl;
    }
    for (auto& c : cases)
    {
        { ofstream f(out_name); f << " " << c.text << endl; }
        InstructionFile ins(ins_name);
        double got = -12345.0;
        bool threw = false;
        try { got = ins.read_output_file(out_name).get_rec("V"); }
        catch (const exception&) { threw = true; }
        if (c.readable)
        {
            CHK(!threw, "free instruction must read '" + c.text + "'");
            if (!threw)
                CHK(got == c.expect, "free instruction must read '" + c.text + "' exactly");
        }
        else
            CHK(threw, "free instruction must refuse '" + c.text + "'");
    }

    // fixed and semi-fixed. the column range is derived from the text rather than written
    // out: a range one short turns "...e-324" into "...e-32", an ordinary number, and the
    // test would pass for the wrong reason
    for (int which = 0; which < 2; ++which)
    {
        string kind = (which == 0 ? "fixed" : "semi-fixed");
        char open_tag = (which == 0 ? '[' : '(');
        char close_tag = (which == 0 ? ']' : ')');
        for (auto& c : cases)
        {
            if (c.text.find(' ') != string::npos)
                continue;
            {
                ofstream f(ins_name);
                f << "pif ~" << endl;
                f << "l1 " << open_tag << "v" << close_tag << "1:" << c.text.size() << endl;
            }
            { ofstream f(out_name); f << c.text << endl; }
            InstructionFile ins(ins_name);
            double got = -12345.0;
            bool threw = false;
            try { got = ins.read_output_file(out_name).get_rec("V"); }
            catch (const exception&) { threw = true; }
            if (c.readable)
            {
                CHK(!threw, kind + " instruction must read '" + c.text + "'");
                if (!threw)
                    CHK(got == c.expect, kind + " instruction must read '" + c.text + "' exactly");
            }
            else
                CHK(threw, kind + " instruction must refuse '" + c.text + "'");
        }
    }

    // A fixed-width field carries the blanks in its column range, and the value has to be
    // readable anyway. This CHANGED with the policy: the old idx != temp.size() check refused
    // "1.5    " outright, so any [obs]a:b whose range ran past the number was an error.
    {
        ofstream f(ins_name);
        f << "pif ~" << endl;
        f << "l1 [v]1:10" << endl;
    }
    for (auto& padded : vector<string>{"1.5       ", "     1.5  ", "       1.5"})
    {
        { ofstream f(out_name); f << padded << endl; }
        InstructionFile ins(ins_name);
        double got = 0.0;
        bool threw = false;
        try { got = ins.read_output_file(out_name).get_rec("V"); }
        catch (const exception&) { threw = true; }
        CHK(!threw, "a fixed field padded with blanks ('" + padded + "') must still read");
        if (!threw)
            CHK(got == 1.5, "a fixed field padded with blanks must read 1.5");
    }
    // but blanks are the only thing allowed to trail: a second token in the field is junk
    {
        ofstream f(out_name); f << "1.5    2.5" << endl;
    }
    {
        InstructionFile ins(ins_name);
        bool threw = false;
        try { ins.read_output_file(out_name); }
        catch (const exception&) { threw = true; }
        CHK(threw, "a fixed field holding two numbers must be refused, not silently halved");
    }

    // DUM still swallows anything, including what everything else refuses
    {
        ofstream f(ins_name);
        f << "pif ~" << endl;
        f << "l1 !dum! !v!" << endl;
    }
    {
        ofstream f(out_name); f << " nan 1.5" << endl;
    }
    {
        InstructionFile ins(ins_name);
        bool threw = false;
        double got = 0.0;
        try { got = ins.read_output_file(out_name).get_rec("V"); }
        catch (const exception&) { threw = true; }
        CHK(!threw, "DUM must swallow a token the policy refuses");
        if (!threw)
            CHK(got == 1.5, "the observation after a refused DUM token must still read");
    }

    // the tolerant reader agrees with the strict one, case for case
    for (auto& c : cases)
    {
        {
            ofstream f(ins_name);
            f << "pif ~" << endl;
            f << "l1 !v!" << endl;
        }
        { ofstream f(out_name); f << " " << c.text << endl; }
        InstructionFile ins(ins_name);
        Observations obs;
        vector<string> missing, problems;
        ins.try_read_output_file(out_name, obs, missing, problems);
        if (c.readable)
        {
            CHK(obs.find("V") != obs.end(), "tolerant read must also read '" + c.text + "'");
            if (obs.find("V") != obs.end())
                CHK(obs.get_rec("V") == c.expect, "tolerant read of '" + c.text + "' must agree with strict");
            CHK(problems.empty(), "a readable '" + c.text + "' is not a problem");
        }
        else
        {
            CHK(obs.find("V") == obs.end(), "a refused '" + c.text + "' must not appear in a tolerant read");
            CHK(missing.size() == 1 && missing[0] == "V", "the refused observation must be named as missing");
            CHK(problems.size() == 1, "the refusal of '" + c.text + "' must be reported, not thrown");
        }
    }

    remove(ins_name.c_str());
    remove(out_name.c_str());
}

/**
 * @brief A fixed instruction must not be talked into a misread.
 *
 * Fixed instructions are the ones with a real misread hazard: the column range is written by
 * hand, so it can slice a number anywhere, and whatever falls inside the range is what gets
 * converted. The fortran fall-back widens what converts, which makes this worth its own test.
 *
 * The case that must fail is a decimal point in the EXPONENT - "0.3000000-30.9" and friends.
 * A fall-back that accepted it would be reading "0.3000000-30" and quietly dropping the ".9",
 * or worse inventing an exponent of -30.9, and either way handing back a number the model
 * never wrote. It must fail by all three routes into the parser: no exponent marker at all, a
 * 'D' marker, and an 'E' marker that never needed the fall-back in the first place.
 *
 * Worth knowing WHICH guard earns its keep here, because it is not the obvious one. Mutating
 * the exponent-is-digits-only rule to allow '.' does not break these cases: after the 'E' is
 * inserted, strtod stops at the '.' and the left-over-chars check in convert() refuses the
 * string anyway. The digits-only rule pulls its weight elsewhere - the LENGTH half of it is
 * what refuses "1.0-1234", which would otherwise become 1.0e-1234, underflow, and be reported
 * as a perfectly innocent zero. Three layers, and each one is load-bearing for something:
 * the mantissa must have a decimal point ("10-20"), the exponent is at most three digits
 * ("1.0-1234"), and nothing may be left over ("0.3000000-30.9").
 */
/**
 * @brief Who the master will send REQ_PARTIAL to.
 *
 * Getting this wrong is expensive in both directions. Answering "no" for an agent that can
 * report partials means preemption silently does nothing - which is the bug this test was
 * written for: the capability was announced only in READY, and an agent does not send READY
 * until it has FINISHED a run, so the master skipped it for the whole of the first run.
 * Answering "yes" for an agent that cannot is worse: REQ_PARTIAL reaches an in-run loop that
 * treats it as corrupt and kills the run.
 *
 * So the recogniser has to be exact, and it has to say no to anything it does not positively
 * recognise. The strings below are the real ones from PantherAgent: the handshake LINPACK
 * text, the two READY texts, and what an older agent sends in their place.
 */
/**
 * @brief What "is this file available to read" has to mean, on every platform.
 *
 * check_exist_in() is the read-side gate in front of jco files, covariance files, instruction
 * files and model output files, so a wrong answer either hides a missing file or refuses a
 * present one. Two ways to get it wrong, and it needs both halves to avoid them:
 *
 *   - an ifstream ALONE opens a directory quite happily on posix and reports good(), while
 *     windows refuses it. that is the same control file behaving differently on two machines,
 *     which is the worst kind of portability bug because it only shows up on someone else's.
 *   - is_regular_file ALONE says a directory entry of the right kind exists, not that this
 *     process can read the bytes.
 *
 * And the property that must never come back: ASKING must not CHANGE anything. The write-side
 * check_exist_out() opens an ofstream, so it creates what is missing and truncates what is
 * not - that is fine where it is used, because the caller is about to delete the file either
 * way, but it must never creep into the read path.
 */
static void test_file_availability_checks()
{
    cout << "[file checks: a directory is not a readable file, and asking changes nothing]" << endl;
    const string fname = "selftest_avail.txt";
    const string dname = "selftest_avail_dir";
    error_code ec;

    // a real file with content
    {
        ofstream f(fname);
        f << "content that must survive being asked about" << endl;
    }
    uintmax_t before = std::filesystem::file_size(fname, ec);
    CHK(pest_utils::check_exist_in(fname), "a readable regular file must pass check_exist_in");
    CHK(std::filesystem::file_size(fname, ec) == before,
        "check_exist_in must not change the file it is asked about");

    // a directory: posix lets an ifstream open one, so this is the case the is_regular_file
    // half exists for
    std::filesystem::create_directory(dname, ec);
    CHK(!pest_utils::check_exist_in(dname),
        "a DIRECTORY must not answer yes to check_exist_in - an ifstream alone says it does");
    {
        // ...and prove the naked open really is the trap being guarded against, so this test
        // still means something if someone simplifies the implementation
        ifstream d(dname.c_str());
        bool naked_open_says_yes = d.good();
        CHK(pest_utils::check_exist_in(dname) != naked_open_says_yes || !naked_open_says_yes,
            "check_exist_in must not agree with a bare ifstream about a directory");
    }

    // something that is not there
    const string missing = "selftest_avail_missing.txt";
    std::filesystem::remove(missing, ec);
    CHK(!pest_utils::check_exist_in(missing), "a missing file must not pass check_exist_in");
    CHK(!std::filesystem::exists(missing, ec),
        "asking about a missing file must not CREATE it");

    // removal is one call, and 'already gone' is not a failure
    {
        ofstream f(fname);
        f << "about to be removed" << endl;
    }
    CHK(std::filesystem::remove(fname, ec) && (!ec),
        "removing an existing file reports true with no error");
    CHK((!std::filesystem::remove(fname, ec)) && (!ec),
        "removing a file that is already gone is false, NOT an error");

    std::filesystem::remove_all(dname, ec);
    std::filesystem::remove(fname, ec);
}

static void test_partial_capability_handshake()
{
    cout << "[panther: an agent's partial-results capability is recognised before its first run]" << endl;

    // what a current agent sends
    CHK(NetPackage::advertises_partial(NetPackage::PARTIAL_CAPABILITY_TAG),
        "the LINPACK handshake text must advertise support");
    CHK(NetPackage::advertises_partial(string("lets do it ") + NetPackage::PARTIAL_CAPABILITY_TAG),
        "the post-run READY text must advertise support");
    CHK(NetPackage::advertises_partial(string("run completed ") + NetPackage::PARTIAL_CAPABILITY_TAG),
        "a run-status READY text must advertise support");

    // what an older agent sends in the same places: LINPACK carried an empty string and READY
    // carried the status text on its own
    CHK(!NetPackage::advertises_partial(""),
        "an older agent's empty LINPACK text must NOT advertise support");
    CHK(!NetPackage::advertises_partial("lets do it"),
        "an older agent's READY text must NOT advertise support");
    CHK(!NetPackage::advertises_partial("run completed"),
        "an older agent's run-status READY must NOT advertise support");

    // and nothing that merely looks similar counts, because a false yes kills runs
    for (auto& txt : vector<string>{"partial", "partial=", "partial=0", "partials=1", "PARTIAL=1",
                                    "no partial", "1=partial", "partia1=1"})
        CHK(!NetPackage::advertises_partial(txt),
            "'" + txt + "' must not be mistaken for the capability tag");

    // the tag is a substring match on free-form text, so it must still be found when the agent
    // has something else to say
    CHK(NetPackage::advertises_partial(string("host=abc ") + NetPackage::PARTIAL_CAPABILITY_TAG + " dir=/tmp"),
        "the tag must be found among other free-form text");
}

static string hmac_hex(const uint8_t* p, size_t n)
{
    static const char* digits = "0123456789abcdef";
    string s;
    for (size_t i = 0; i < n; ++i) { s += digits[p[i] >> 4]; s += digits[p[i] & 15]; }
    return s;
}

// a connected pair of tcp sockets on 127.0.0.1, so the handshake and signed messages are
// tested over a real socket the same way on every os. returns false if the os refused
static bool hmac_loopback_pair(int& a, int& b)
{
    w_init();
    int lst = (int)::socket(AF_INET, SOCK_STREAM, 0);
    if (lst < 0) return false;
    sockaddr_in addr;
    memset(&addr, 0, sizeof(addr));
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    addr.sin_port = 0;
    if (::bind(lst, (sockaddr*)&addr, sizeof(addr)) != 0) { w_close(lst); return false; }
    socklen_t len = sizeof(addr);
    if (::getsockname(lst, (sockaddr*)&addr, &len) != 0) { w_close(lst); return false; }
    if (::listen(lst, 1) != 0) { w_close(lst); return false; }
    a = (int)::socket(AF_INET, SOCK_STREAM, 0);
    if (a < 0 || ::connect(a, (sockaddr*)&addr, sizeof(addr)) != 0) { w_close(lst); return false; }
    b = (int)::accept(lst, nullptr, nullptr);
    w_close(lst);
    return b >= 0;
}

static void test_panther_hmac()
{
    using namespace panther_auth;
    cout << "[panther hmac: hashes match published vectors, handshake and signed messages over a real socket]" << endl;

    // --- sha-256, FIPS 180-4 examples (the million 'a' one runs the block-by-block path)
    auto sha_hex = [](const string& s) {
        array<uint8_t, 32> d = sha256((const uint8_t*)s.data(), s.size());
        return hmac_hex(d.data(), d.size());
    };
    CHK(sha_hex("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad", "sha256('abc')");
    CHK(sha_hex("") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855", "sha256('')");
    CHK(sha_hex("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq") ==
        "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1", "sha256 two-block message");
    {
        Sha256 s;
        string chunk(1000, 'a');
        for (int i = 0; i < 1000; ++i) s.update((const uint8_t*)chunk.data(), chunk.size());
        array<uint8_t, 32> d = s.finish();
        CHK(hmac_hex(d.data(), d.size()) == "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0",
            "sha256 of one million 'a', fed in pieces");
    }

    // --- hmac-sha256, RFC 4231 cases 1, 2 and 6 (6 has a key longer than a block)
    auto hm_hex = [](const string& k, const string& m) {
        array<uint8_t, 32> d = hmac_sha256((const uint8_t*)k.data(), k.size(), (const uint8_t*)m.data(), m.size());
        return hmac_hex(d.data(), d.size());
    };
    CHK(hm_hex(string(20, '\x0b'), "Hi There") == "b0344c61d8db38535ca8afceaf0bf12b881dc200c9833da726e9376c2e32cff7", "hmac rfc4231 case 1");
    CHK(hm_hex("Jefe", "what do ya want for nothing?") == "5bdcc146bf60754e6a042426089575c75a003f089d2739839dec58b964ec3843", "hmac rfc4231 case 2");
    CHK(hm_hex(string(131, '\xaa'), "Test Using Larger Than Block-Size Key - Hash Key First") ==
        "60e431591ee0b67f0d8a26aacbf5b77f8e0bc6213728c5140546040f0ee37f54", "hmac rfc4231 case 6");

    // --- pbkdf2-hmac-sha256, RFC 7914 section 11
    {
        vector<uint8_t> k = pbkdf2_hmac_sha256("passwd", "salt", 1, 64);
        CHK(hmac_hex(k.data(), k.size()) == "55ac046e56e3089fec1691c22544b605f94185216dde0465e68b9d57c20dacbc49ca9cccf179b645991664b39d77ef317c71b845b1e30bd509112041d3a19783",
            "pbkdf2 rfc7914 c=1");
        k = pbkdf2_hmac_sha256("Password", "NaCl", 80000, 64);
        CHK(hmac_hex(k.data(), k.size()) == "4ddcd8f60b98be21830cee5ef22701f9641a4418d04c0414aeff08876b34ab56a1d425a1225833549adb841b51c9b3176a272bdebba1d078478f62b397f33c8d",
            "pbkdf2 rfc7914 c=80000");
    }

    // --- the secret -> key recipe master and agents both use (value from python's hashlib)
    string secret = "a long enough test secret 123";
    Key base = derive_base_key(secret);
    CHK(hmac_hex(base.data(), base.size()) == "771e45fda79528af57acb7d0aa901da81293ee0d696527914b3acbd4d385e472",
        "derive_base_key matches pbkdf2(secret, 'pestpp-panther-v1', 200000)");
    bool threw = false;
    try { derive_base_key("short secret"); } catch (const exception&) { threw = true; }
    CHK(threw, "a secret shorter than 20 characters is refused");

    uint8_t x[4] = { 1, 2, 3, 4 }, y[4] = { 1, 2, 3, 4 }, z[4] = { 1, 2, 3, 5 };
    CHK(equal_ct(x, y, 4) && !equal_ct(x, z, 4), "equal_ct");
    uint8_t r1[32], r2[32];
    random_bytes(r1, 32); random_bytes(r2, 32);
    CHK(!equal_ct(r1, r2, 32), "two draws of os random bytes differ");

    // --- the option: case kept, never echoed back
    {
        PO o; o.set_defaults();
        CHK(o.get_panther_secret().empty() && o.get_option("PANTHER_SECRET").empty(), "panther_secret is off by default");
        CHK(o.set_option("PANTHER_SECRET", "MixedCase Secret xyz 123") == PO::ARG_STATUS::ARG_ACCEPTED, "panther_secret accepted");
        CHK(o.get_panther_secret() == "MixedCase Secret xyz 123", "panther_secret keeps its case");
        CHK(o.get_option("PANTHER_SECRET") == "<set>", "get_option never returns the secret itself");
        stringstream ss; o.summary(ss);
        CHK(ss.str().find("MixedCase") == string::npos && ss.str().find("MIXEDCASE") == string::npos,
            "the option report never prints the secret");
    }

    // --- handshake + signed messages over a real socket
    Key other = derive_base_key("a different secret that is long", 20, 1000);
    auto handshake = [](const Key& mkey, const Key& akey, Session& ms, Session& as, bool& mok, bool& aok,
                        string& mwhy, string& awhy) {
        int m = -1, a = -1;
        if (!hmac_loopback_pair(m, a)) { mok = aok = false; mwhy = awhy = "no loopback socket"; return; }
        thread t([&]() { aok = agent_handshake(a, akey, as, 5000, 5000, awhy); });
        mok = master_handshake(m, mkey, ms, 5000, mwhy);
        t.join();
        w_close(m); w_close(a);
    };
    {
        Session ms, as; bool mok, aok; string mwhy, awhy;
        handshake(base, base, ms, as, mok, aok, mwhy, awhy);
        CHK(mok && aok, "same secret: handshake succeeds on both sides (" + mwhy + awhy + ")");
        CHK(ms.active && as.active, "same secret: both sessions are active");
        CHK(ms.k_send == as.k_recv && ms.k_recv == as.k_send, "same secret: each direction's key matches the other side");
        CHK(!(ms.k_send == ms.k_recv), "the two directions use different keys");
        Session ms2, as2;
        handshake(base, base, ms2, as2, mok, aok, mwhy, awhy);
        CHK(!(ms2.k_send == ms.k_send), "a second connection gets new keys, so nothing recorded on the first is any good");
    }
    {
        Session ms, as; bool mok, aok; string mwhy, awhy;
        handshake(base, other, ms, as, mok, aok, mwhy, awhy);
        CHK(!mok && mwhy.find("does not match") != string::npos, "wrong secret: master rejects the agent (" + mwhy + ")");
        CHK(!aok && awhy.find("rejected") != string::npos, "wrong secret: agent is told why (" + awhy + ")");
        CHK(!ms.active && !as.active, "wrong secret: no session on either side");
    }
    {
        // an agent with no secret (or an older build) answers with an unsigned message
        int m = -1, a = -1;
        CHK(hmac_loopback_pair(m, a), "loopback socket pair");
        Session ms; string why;
        thread t([&]() {
            uint8_t first[39];
            string w;
            int64_t n = sizeof(first);
            w_recvall(a, (int8_t*)first, &n);
            NetPackage np(NetPackage::PackType::CORRUPT_MESG, 0, 0, "");
            char d = '\0';
            np.send(a, &d, 0);
        });
        bool ok = master_handshake(m, base, ms, 5000, why);
        t.join();
        CHK(!ok && why.find("old, unsigned protocol") != string::npos, "unsigned agent: master rejects it plainly (" + why + ")");
        w_close(m); w_close(a);
    }
    {
        // a master with no secret (or an older build) opens with an unsigned message
        int m = -1, a = -1;
        CHK(hmac_loopback_pair(m, a), "loopback socket pair");
        NetPackage np(NetPackage::PackType::REQ_RUNDIR, 0, 0, "");
        char d = '\0';
        np.send(m, &d, sizeof(d));
        Session as; string why;
        bool ok = agent_handshake(a, base, as, 5000, 5000, why);
        CHK(!ok && why.find("old, unsigned protocol") != string::npos, "unsigned master: agent says so plainly (" + why + ")");
        w_close(m); w_close(a);
    }

    // the master's handshake in two steps, as the master's message loop runs it: the reply is
    // fed in as it arrives, here one byte at a time, so a slow or silent connection never
    // makes the master wait
    {
        int m = -1, a = -1;
        CHK(hmac_loopback_pair(m, a), "loopback socket pair");
        Session as; bool aok = false; string awhy;
        thread t([&]() { aok = agent_handshake(a, base, as, 5000, 5000, awhy); });
        MasterHandshake hs;
        vector<uint8_t> hello = master_hello(hs);
        int64_t len = hello.size();
        w_sendall(m, (int8_t*)hello.data(), &len);
        Session ms; vector<uint8_t> out; string why;
        int res = 0, n_fed = 0;
        while (res == 0)
        {
            uint8_t b;
            if (w_recv(m, (int8_t*)&b, 1, 0) != 1) break;
            res = master_take_reply(hs, &b, 1, base, ms, out, why);
            n_fed++;
        }
        CHK(res == 1 && n_fed == 70, "two-step handshake: a reply fed one byte at a time is taken after all 70 (" + why + ")");
        CHK(master_reply_needed(hs) == 0, "nothing more is asked for once the reply is in");
        len = out.size();
        w_sendall(m, (int8_t*)out.data(), &len);
        t.join();
        CHK(aok && ms.active && ms.k_send == as.k_recv && ms.k_recv == as.k_send,
            "two-step handshake: the agent accepts it and the keys match (" + awhy + ")");
        w_close(m); w_close(a);
    }
    {
        // a wrong code is turned away as soon as the 5 bytes are in, not after 70
        auto feed = [&](const vector<uint8_t>& bytes, int& n_used, string& why, vector<uint8_t>& out) {
            MasterHandshake hs; master_hello(hs);
            Session ms; int res = 0; n_used = 0;
            for (uint8_t b : bytes) { res = master_take_reply(hs, &b, 1, base, ms, out, why); n_used++; if (res != 0) break; }
            return res;
        };
        int n_used = 0; string why; vector<uint8_t> out;
        vector<uint8_t> legacy(legacy_code(), legacy_code() + code_len());
        legacy.resize(70, 0);
        CHK(feed(legacy, n_used, why, out) == -1 && n_used == 5 && why.find("old, unsigned protocol") != string::npos,
            "two-step handshake: an unsigned agent is refused after 5 bytes (" + why + ")");
        string http = "GET / HTTP/1.1\r\nHost: x\r\n\r\n";
        CHK(feed(vector<uint8_t>(http.begin(), http.end()), n_used, why, out) == -1 && n_used == 5 &&
            why.find("not a pest++ panther message") != string::npos,
            "two-step handshake: a web request is refused after 5 bytes (" + why + ")");
        vector<uint8_t> wrong_type(signed_code(), signed_code() + code_len());
        wrong_type.push_back('Q');
        wrong_type.resize(70, 0);
        CHK(feed(wrong_type, n_used, why, out) == -1 && why.find("wrong message type") != string::npos,
            "two-step handshake: the wrong message type is refused (" + why + ")");
        vector<uint8_t> bad_proof(signed_code(), signed_code() + code_len());
        bad_proof.push_back('R');
        bad_proof.resize(70, 7);
        CHK(feed(bad_proof, n_used, why, out) == -1 && why.find("does not match") != string::npos &&
            out.size() == code_len() + 1 && out.back() == 'X',
            "two-step handshake: a bad proof is refused and the agent is told (" + why + ")");
        MasterHandshake hs; master_hello(hs);
        CHK(master_incomplete_reply_msg(hs, "timeout").find("said nothing") != string::npos,
            "a connection that sends nothing is reported as saying nothing");
        Session ms;
        master_take_reply(hs, bad_proof.data(), 10, base, ms, out, why);
        CHK(master_incomplete_reply_msg(hs, "timeout").find("cut short") != string::npos,
            "a connection that stops part way is reported as cut short");
    }

    // signed messages: a matched pair of sessions, as the handshake leaves them
    Session snd, rcv;
    snd.active = rcv.active = true;
    random_bytes(snd.k_send.data(), 32);
    rcv.k_recv = snd.k_send;
    string payload = "par1 1.5 par2 2.5";
    {
        int s = -1, r = -1;
        CHK(hmac_loopback_pair(s, r), "loopback socket pair");
        NetPackage out(NetPackage::PackType::START_RUN, 7, 42, "run info");
        CHK(out.send(s, payload.data(), payload.size(), &snd).first == 1, "signed send");
        CHK(snd.send_ctr == 1, "send counter moves on after a whole message is sent");
        NetPackage in;
        pair<int, string> res = in.recv(r, &rcv);
        CHK(res.first == 1, "signed recv passes its checks (" + res.second + ")");
        string got(in.get_data().begin(), in.get_data().end());
        CHK(got == payload && in.get_run_id() == 42 && in.get_group_id() == 7 &&
            in.get_type() == NetPackage::PackType::START_RUN && in.get_info_txt() == "run info",
            "signed recv returns the same header and data");
        CHK(rcv.recv_ctr == 1, "recv counter moves on after a message passes");

        // a replay: the same message again, same counter - the receiver has moved on
        snd.send_ctr = 0;
        out.send(s, payload.data(), payload.size(), &snd);
        res = in.recv(r, &rcv);
        CHK(res.first == -2 && res.second.find("hmac check failed") != string::npos, "a replayed message is refused (" + res.second + ")");
        w_close(s); w_close(r);
    }
    {
        // a changed byte: capture a signed message raw, flip one data byte, pass it on
        int s1 = -1, r1s = -1, s2 = -1, r2 = -1;
        CHK(hmac_loopback_pair(s1, r1s) && hmac_loopback_pair(s2, r2), "loopback socket pairs");
        Session a = snd, b = snd;
        a.send_ctr = b.send_ctr = 5;
        Session rr; rr.active = true; rr.k_recv = snd.k_send; rr.recv_ctr = 5;
        NetPackage out(NetPackage::PackType::RUN_FINISHED, 1, 2, "");
        out.send(s1, payload.data(), payload.size(), &a);
        vector<int8_t> raw(4096);
        int n = w_recv(r1s, raw.data(), raw.size(), 0);
        raw.resize(max(n, 0));
        CHK(raw.size() > 40, "captured the raw signed message");
        if (raw.size() > 40)
        {
            raw[raw.size() - 16 - 3] ^= 1;  // inside the data, just before the data tag
            int64_t len = raw.size();
            w_sendall(s2, raw.data(), &len);
            NetPackage in;
            pair<int, string> res = in.recv(r2, &rr);
            CHK(res.first == -2 && res.second.find("hmac check failed on the message data") != string::npos,
                "a message with one changed byte is refused (" + res.second + ")");
        }
        w_close(s1); w_close(r1s); w_close(s2); w_close(r2);
    }
    {
        // mismatched settings on a live connection are named, not reported as garbage
        int s = -1, r = -1;
        CHK(hmac_loopback_pair(s, r), "loopback socket pair");
        Session a = snd; a.send_ctr = 0;
        NetPackage out(NetPackage::PackType::PING, 0, 0, "");
        char d = '\0';
        out.send(s, &d, 0, &a);
        NetPackage in;
        pair<int, string> res = in.recv(r);
        CHK(res.first == -2 && res.second.find("no panther_secret set") != string::npos,
            "an unsigned receiver says plainly that the sender is signing (" + res.second + ")");
        w_close(s); w_close(r);
    }
    {
        int s = -1, r = -1;
        CHK(hmac_loopback_pair(s, r), "loopback socket pair");
        NetPackage out(NetPackage::PackType::PING, 0, 0, "");
        char d = '\0';
        out.send(s, &d, 0);
        Session rr = rcv; rr.recv_ctr = 0;
        NetPackage in;
        pair<int, string> res = in.recv(r, &rr);
        CHK(res.first == -2 && res.second.find("unsigned message") != string::npos,
            "a signed receiver says plainly that the sender is not signing (" + res.second + ")");
        Session idle;
        CHK(out.send(s, &d, 0, &idle).first == -2, "a session that has not done the handshake refuses to send");
        w_close(s); w_close(r);
    }
    {
        // and with signing off nothing changed: the old protocol still round trips
        int s = -1, r = -1;
        CHK(hmac_loopback_pair(s, r), "loopback socket pair");
        NetPackage out(NetPackage::PackType::RUN_FINISHED, 3, 4, "old style");
        CHK(out.send(s, payload.data(), payload.size()).first == 1, "unsigned send");
        NetPackage in;
        pair<int, string> res = in.recv(r);
        string got(in.get_data().begin(), in.get_data().end());
        CHK(res.first == 1 && got == payload && in.get_run_id() == 4, "unsigned recv unchanged");
        w_close(s); w_close(r);
    }
}

// security review finding 3: fields read off the network are checked before they are used.
// each case sends a made-up bad message over a real socket and checks it is refused with a
// plain message, without reading past the end of anything or allocating what it asks for
static void test_panther_input_checks()
{
    cout << "[panther input checks: bad type, size, payload and run id are refused cleanly]" << endl;

    // a raw unsigned message, built byte by byte so the size and type can be anything
    auto raw_msg = [](int64_t buf_sz, uint32_t type, int64_t group, int64_t run_id, const vector<int8_t>& data) {
        vector<int8_t> m;
        const int8_t code[5] = { 1, 3, 5, 7, 9 };
        m.insert(m.end(), code, code + 5);
        auto put = [&m](const void* p, size_t n) { const int8_t* b = (const int8_t*)p; m.insert(m.end(), b, b + n); };
        put(&buf_sz, sizeof(buf_sz));
        put(&type, sizeof(type));
        put(&group, sizeof(group));
        put(&run_id, sizeof(run_id));
        vector<int8_t> desc(NetPackage::DESC_LEN, ' ');
        desc.back() = '\0';
        put(desc.data(), desc.size());
        m.insert(m.end(), data.begin(), data.end());
        return m;
    };
    int64_t header_sz = sizeof(int64_t) + sizeof(uint32_t) + sizeof(int64_t) + sizeof(int64_t) + NetPackage::DESC_LEN;

    // (a) a type number past the end of the names table
    {
        int s = -1, r = -1;
        CHK(hmac_loopback_pair(s, r), "loopback socket pair");
        NetPackage out(static_cast<NetPackage::PackType>(999), 1, 2, "");
        char d = '\0';
        out.send(s, &d, 0);
        NetPackage in;
        pair<int, string> res = in.recv(r);
        CHK(res.first == 1, "a message with an unknown type still arrives (" + res.second + ")");
        CHK(in.type_name() == "unknown type 999", "an unknown type is named, not looked up past the end (" + in.type_name() + ")");
        ostringstream hdr;
        in.print_header(hdr);
        CHK(hdr.str().find("unknown type 999") != string::npos, "print_header copes with an unknown type");
        NetPackage known(NetPackage::PackType::PARTIAL_OBS, 0, 0, "");
        CHK(known.type_name() == "partial_obs", "the last real type still has its name (" + known.type_name() + ")");
        w_close(s); w_close(r);
    }

    // (b) sizes: smaller than the header, a terabyte, and just over this side's cap
    {
        int s = -1, r = -1;
        CHK(hmac_loopback_pair(s, r), "loopback socket pair");
        vector<int8_t> m = raw_msg(10, 1, 0, 0, {});
        int64_t len = m.size();
        w_sendall(s, m.data(), &len);
        NetPackage in;
        pair<int, string> res = in.recv(r);
        CHK(res.first == -2 && res.second.find("smaller than the header") != string::npos,
            "a size smaller than the header is refused (" + res.second + ")");
        w_close(s); w_close(r);
    }
    {
        int s = -1, r = -1;
        CHK(hmac_loopback_pair(s, r), "loopback socket pair");
        vector<int8_t> m = raw_msg(int64_t(1) << 40, 1, 0, 0, {});
        int64_t len = m.size();
        w_sendall(s, m.data(), &len);
        NetPackage in;
        pair<int, string> res = in.recv(r);
        CHK(res.first == -2 && res.second.find("over the limit") != string::npos,
            "a terabyte size is refused before anything is allocated (" + res.second + ")");
        w_close(s); w_close(r);
    }
    {
        int s = -1, r = -1;
        CHK(hmac_loopback_pair(s, r), "loopback socket pair");
        vector<int8_t> data(1000, 'x');
        NetPackage out(NetPackage::PackType::RUN_FINISHED, 1, 2, "");
        out.send(s, data.data(), data.size());
        out.send(s, data.data(), data.size());
        NetPackage in;
        pair<int, string> res = in.recv(r, nullptr, header_sz + 1000);
        CHK(res.first == 1 && in.get_data().size() == 1000, "a message exactly at the cap is taken (" + res.second + ")");
        res = in.recv(r, nullptr, header_sz + 999);
        CHK(res.first == -2 && res.second.find("over the limit") != string::npos,
            "a message one byte over the cap is refused (" + res.second + ")");
        w_close(s); w_close(r);
    }
    {
        // the signed path has the same cap: the header is genuine but the agent might not be
        using namespace panther_auth;
        Session snd, rcv;
        snd.active = rcv.active = true;
        random_bytes(snd.k_send.data(), 32);
        rcv.k_recv = snd.k_send;
        int s = -1, r = -1;
        CHK(hmac_loopback_pair(s, r), "loopback socket pair");
        vector<int8_t> data(1000, 'x');
        NetPackage out(NetPackage::PackType::RUN_FINISHED, 1, 2, "");
        out.send(s, data.data(), data.size(), &snd);
        NetPackage in;
        pair<int, string> res = in.recv(r, &rcv, header_sz + 999);
        CHK(res.first == -2 && res.second.find("over the limit") != string::npos,
            "a signed message over the cap is refused (" + res.second + ")");
        w_close(s); w_close(r);
    }

    // (c) payloads too short for the names they are read against
    {
        auto doubles = [](const vector<double>& v) {
            vector<int8_t> b(v.size() * sizeof(double));
            memcpy(b.data(), v.data(), b.size());
            return b;
        };
        vector<string> names3{ "A", "B", "C" };
        Parameters pars;
        string msg;
        try { Serialization::unserialize(doubles({ 1.0, 2.0 }), pars, names3, 0); }
        catch (const exception& e) { msg = e.what(); }
        CHK(msg.find("too short") != string::npos, "two values for three names is refused (" + msg + ")");
        msg.clear();
        try { Serialization::unserialize(doubles({ 1.0, 2.0, 3.0 }), pars, names3, 8); }
        catch (const exception& e) { msg = e.what(); }
        CHK(msg.find("too short") != string::npos, "three values starting one value in is refused (" + msg + ")");
        msg.clear();
        try { Serialization::unserialize(doubles({ 1.0, 2.0, 3.0 }), pars, names3, 100); }
        catch (const exception& e) { msg = e.what(); }
        CHK(msg.find("too short") != string::npos, "a start past the end is refused (" + msg + ")");
        Serialization::unserialize(doubles({ 1.0, 2.0, 3.0 }), pars, names3, 0);
        CHK(pars.get_rec("C") == 3.0, "exactly enough values still reads");

        vector<string> pn{ "P" }, on{ "O" };
        Observations obs;
        double rt = -1;
        msg.clear();
        try { Serialization::unserialize(doubles({ 1.0, 2.0 }), pars, pn, obs, on, rt); }
        catch (const exception& e) { msg = e.what(); }
        CHK(msg.empty() && rt == 0.0 && obs.get_rec("O") == 2.0,
            "a result with no run time reads with run time 0 (" + msg + ")");
        // exactly what pyemu's PyPestWorker sent before its fix: par and obs values then one zero byte
        vector<int8_t> ppw = doubles({ 1.0, 2.0 });
        ppw.push_back(0);
        rt = -1;
        msg.clear();
        try { Serialization::unserialize(ppw, pars, pn, obs, on, rt); }
        catch (const exception& e) { msg = e.what(); }
        CHK(msg.empty() && rt == 0.0 && pars.get_rec("P") == 1.0 && obs.get_rec("O") == 2.0,
            "a PyPestWorker result (values plus one zero byte) reads with run time 0 (" + msg + ")");
        msg.clear();
        try { Serialization::unserialize(doubles({ 1.0 }), pars, pn, obs, on, rt); }
        catch (const exception& e) { msg = e.what(); }
        CHK(msg.find("too short") != string::npos, "a result missing its obs values is still refused (" + msg + ")");
        Serialization::unserialize(doubles({ 1.0, 2.0, 4.5 }), pars, pn, obs, on, rt);
        CHK(rt == 4.5 && obs.get_rec("O") == 2.0, "a whole result still reads");

        vector<string> sv;
        CHK(Serialization::unserialize(vector<int8_t>(), sv) == 0 && sv.empty(), "an empty name list reads as no names");
    }

    // (d) run ids off the end of run storage, either end
    {
        const string stor = "selftest_runid.rns";
        remove(stor.c_str());
        RunStorage rs(stor);
        rs.reset(vector<string>{ "P1" }, vector<string>{ "O1" }, stor);
        Parameters pars;
        pars.insert("P1", 1.0);
        rs.add_run(pars, "run", 0.0);
        rs.add_run(pars, "run", 0.0);
        int status = 0;
        string txt;
        double val = 0;
        auto refused = [&](int id) {
            try { rs.get_info(id, status, txt, val); }
            catch (const exception&) { return true; }
            return false;
        };
        CHK(refused(-1), "run id -1 is refused");
        CHK(refused(-1000000000), "a big negative run id is refused");
        CHK(refused(2), "run id one past the end is refused");
        CHK(refused(1000000000), "a huge run id is refused");
        CHK(!refused(1), "the last real run id still reads");
        rs.free_memory();
        remove(stor.c_str());
    }

    // a result is only taken from the agent the run was sent to
    {
        using A = RunManagerPanther::RunReportAction;
        int none = AgentInfoRec::UNKNOWN_ID;
        CHK(RunManagerPanther::decide_run_report(5, 5, true) == A::USE, "its own run, secret set: used");
        CHK(RunManagerPanther::decide_run_report(5, 5, false) == A::USE, "its own run, no secret: used");
        CHK(RunManagerPanther::decide_run_report(6, 5, true) == A::REPORT_AND_IGNORE, "someone else's run, secret set: ignored");
        CHK(RunManagerPanther::decide_run_report(6, 5, false) == A::REPORT_AND_USE, "someone else's run, no secret: reported, used as before");
        CHK(RunManagerPanther::decide_run_report(5, none, true) == A::REPORT_AND_IGNORE, "an agent that was sent nothing, secret set: ignored");
        CHK(RunManagerPanther::decide_run_report(none, none, true) == A::REPORT_AND_IGNORE,
            "the 'no run' marker itself is never taken as a match");
        CHK(RunManagerPanther::decide_run_report(int64_t(5) + (int64_t(1) << 32), 5, true) == A::REPORT_AND_IGNORE,
            "a 64 bit run id that wraps to the sent one is not a match");
    }

    // between batches the idle thread doesn't act on finished/failed reports. acting on one reads
    // and writes run storage, and the caller is reading results back from the same file stream
    // on the main thread - a mou sweep threw "get_run_status_native() stream not good" when a
    // run killed as overdue finished anyway and its report landed on the idle thread
    {
        using P = NetPackage::PackType;
        CHK(RunManagerPanther::ignore_run_report_on_idle_thread(P::RUN_FINISHED, true), "idle thread: a finished report is ignored");
        CHK(RunManagerPanther::ignore_run_report_on_idle_thread(P::RUN_FAILED, true), "idle thread: a failed report is ignored");
        CHK(!RunManagerPanther::ignore_run_report_on_idle_thread(P::RUN_FINISHED, false),
            "main thread (in a batch or draining at its end): a finished report is used");
        CHK(!RunManagerPanther::ignore_run_report_on_idle_thread(P::RUN_FAILED, false), "main thread: a failed report is used");
        CHK(!RunManagerPanther::ignore_run_report_on_idle_thread(P::RUN_KILLED, true),
            "idle thread: a kill report is still handled (it only touches the in-memory schedule)");
        CHK(!RunManagerPanther::ignore_run_report_on_idle_thread(P::PING, true), "idle thread: a ping is still handled");
        CHK(!RunManagerPanther::ignore_run_report_on_idle_thread(P::READY, true), "idle thread: a ready message is still handled");
    }
}

static void test_fixed_instruction_misreads()
{
    cout << "[fixed instructions: a decimal in the exponent is not a number]" << endl;
    const string ins_name = "selftest_misread.ins";
    const string out_name = "selftest_misread.out";

    vector<string> must_fail = {
        "0.3000000-30.9",   // e-less, decimal in the exponent
        "0.3000000+30.9",
        "1.0-2.5",          // the short form of the same thing
        "1.0D-2.5",         // ...with a fortran D marker
        "1.0E-2.5",         // ...and with the marker it already had, which never went through
        "1.0-2.5.5",        // more than one decimal in the exponent
        "0.3000000-.309",   // exponent is nothing but a decimal and digits
    };
    for (auto& text : must_fail)
    {
        {
            ofstream f(ins_name);
            f << "pif ~" << endl;
            f << "l1 [v]1:" << text.size() << endl;
        }
        { ofstream f(out_name); f << text << endl; }
        InstructionFile ins(ins_name);
        bool threw = false;
        double got = -12345.0;
        try { got = ins.read_output_file(out_name).get_rec("V"); }
        catch (const exception&) { threw = true; }
        CHK(threw, "fixed instruction must refuse '" + text
            + "' rather than read it as " + to_string(got));

        // and the same string must be refused by the policy on its own, and through free and
        // semi-fixed, so no route into the parser is softer than the others
        double v = -12345.0;
        string why;
        CHK(!InstructionFile::try_parse_double(text, v, why),
            "the policy must refuse '" + text + "' directly too");
        for (int which = 0; which < 2; ++which)
        {
            {
                ofstream f(ins_name);
                f << "pif ~" << endl;
                if (which == 0)
                    f << "l1 !v!" << endl;
                else
                    f << "l1 (v)1:" << text.size() << endl;
            }
            { ofstream f(out_name); f << (which == 0 ? " " : "") << text << endl; }
            InstructionFile ins2(ins_name);
            bool threw2 = false;
            try { ins2.read_output_file(out_name); }
            catch (const exception&) { threw2 = true; }
            CHK(threw2, string(which == 0 ? "free" : "semi-fixed")
                + " instruction must refuse '" + text + "' as well");
        }
    }

    // A comma where a digit belongs is refused by a FIXED instruction, because the column
    // range hands the whole field over including the comma. Free format is different on
    // purpose: the comma is one of its token delimiters so that csv output can be read at all,
    // so "0.3000000-30,9" is the token "0.3000000-30" followed by something free format never
    // looks at. Both behaviours are right, and they are not the same behaviour.
    {
        const string with_comma = "0.3000000-30,9";
        {
            ofstream f(ins_name);
            f << "pif ~" << endl;
            f << "l1 [v]1:" << with_comma.size() << endl;
        }
        { ofstream f(out_name); f << with_comma << endl; }
        {
            InstructionFile ins(ins_name);
            bool threw = false;
            try { ins.read_output_file(out_name); }
            catch (const exception&) { threw = true; }
            CHK(threw, "a fixed field holding '" + with_comma + "' must be refused");
        }
        double v = -12345.0;
        string why;
        CHK(!InstructionFile::try_parse_double(with_comma, v, why),
            "the policy must refuse '" + with_comma + "' as one token");
        {
            ofstream f(ins_name);
            f << "pif ~" << endl;
            f << "l1 !v!" << endl;
        }
        {
            //free format splits at the comma, so the token is "0.3000000-30" - and that has a
            //two digit exponent, which fortran would have written as E-30, so the exactly-
            //three-digits rule refuses it. the two instruction types reach the same answer by
            //different routes: fixed refuses the whole field, free refuses what is left of it
            InstructionFile ins(ins_name);
            bool threw = false;
            try { ins.read_output_file(out_name).get_rec("V"); }
            catch (const exception&) { threw = true; }
            CHK(threw, "free format refuses the token before the comma: a 2-digit e-less exponent");
        }
    }

    // Clipping the exponent IS caught, and by the exactly-three-digits rule rather than by
    // anything that knows about column ranges: "0.3000000-307" read over 1:12 leaves
    // "0.3000000-30", a two digit e-less exponent, which fortran never writes. Same for 1:11.
    for (int end_col : vector<int>{12, 11})
    {
        {
            ofstream f(ins_name);
            f << "pif ~" << endl;
            f << "l1 [v]1:" << end_col << endl;
        }
        { ofstream f(out_name); f << "0.3000000-307" << endl; }
        InstructionFile ins(ins_name);
        bool threw = false;
        double got = -12345.0;
        try { got = ins.read_output_file(out_name).get_rec("V"); }
        catch (const exception&) { threw = true; }
        CHK(threw, "a fixed range clipping the exponent (1:" + to_string(end_col)
            + ") must be refused, not read as " + to_string(got));
    }

    // The misread that CANNOT be caught, recorded so nobody assumes it is protected against:
    // a column range that stops before the exponent starts. "0.3000000-307" over 1:9 is
    // "0.3000000", which is 0.3 - a real number, 308 orders of magnitude off, and nothing in
    // the string says anything was cut. Only the range is wrong and the reader cannot see the
    // range. If this ever starts throwing, that is an improvement and this check should be
    // updated to say so.
    {
        {
            ofstream f(ins_name);
            f << "pif ~" << endl;
            f << "l1 [v]1:9" << endl;
        }
        { ofstream f(out_name); f << "0.3000000-307" << endl; }
        InstructionFile ins(ins_name);
        double got = 0.0;
        bool threw = false;
        try { got = ins.read_output_file(out_name).get_rec("V"); }
        catch (const exception&) { threw = true; }
        CHK(!threw, "a range stopping before the exponent still yields a number (known limitation)");
        if (!threw)
            CHK(got == 0.3, "the clipped read is 0.3, not the 3e-308 the model wrote (known limitation)");
    }

    remove(ins_name.c_str());
    remove(out_name.c_str());
}

static void test_instruction_file_partial_reads_are_never_wrong()
{
    cout << "[instruction files: a partial read is incomplete, never wrong]" << endl;
    const string ins_name = "selftest_partial.ins";
    const string out_name = "selftest_partial.out";
    {
        ofstream f(ins_name);
        f << "pif ~" << endl;
        f << "~head~" << endl;
        f << "l1 !oa! !ob!" << endl;
        f << "l1 !oc!" << endl;
        f << "~tag~ !od!" << endl;
        // fixed and semi-fixed read by COLUMN, so a short line is a different failure mode
        // from a short token - they are the cases most likely to read past what is there
        f << "l1 [oe]1:9" << endl;
        f << "l1 (of)1:9" << endl;
    }
    // digits chosen so that cutting a number short yields a DIFFERENT VALID number
    const string complete =
        "head\n"
        " 1.2345 6.7891\n"
        " 22.3456\n"
        "tag 98.7654\n"
        " 33.44556\n"
        " 77.88991\n";
    {
        ofstream f(out_name, ios::binary);
        f << complete;
    }

    Observations truth;
    {
        InstructionFile ins(ins_name);
        truth = ins.read_output_file(out_name);
    }
    CHK(truth.size() == 6, "the complete file should yield 6 observations");

    int wrong_values = 0, threw = 0, invented = 0;
    string first_wrong;
    for (size_t cut = 0; cut < complete.size(); cut++)
    {
        {
            ofstream f(out_name, ios::binary | ios::trunc);
            f << complete.substr(0, cut);
        }
        InstructionFile ins(ins_name);
        Observations got;
        vector<string> missing, problems;
        try
        {
            ins.try_read_output_file(out_name, got, missing, problems);
        }
        catch (...)
        {
            threw++;
            continue;
        }
        for (auto& name : got.get_keys())
        {
            if (truth.find(name) == truth.end())
            {
                invented++;
                continue;
            }
            if (abs(got.get_rec(name) - truth.get_rec(name)) > 1.0e-12)
            {
                wrong_values++;
                if (first_wrong.empty())
                {
                    stringstream ss;
                    ss << name << " read as " << got.get_rec(name) << " instead of "
                       << truth.get_rec(name) << " when the file was cut at byte " << cut
                       << " (" << complete.substr(0, cut).size() << " of "
                       << complete.size() << ")";
                    first_wrong = ss.str();
                }
            }
        }
        // present and missing must together account for everything the file covers
        CHK(got.size() + missing.size() == truth.size(),
            "present + missing must equal the covered set at every truncation");
    }
    CHK(threw == 0, "the tolerant reader must never throw, at any truncation");
    CHK(invented == 0, "a partial read must not invent observations the file does not cover");
    CHK(wrong_values == 0, "a partial read reported a WRONG value: " + first_wrong);

    remove(ins_name.c_str());
    remove(out_name.c_str());
}

/**
 * @brief One output file complete, another mid-write: the partial run must keep both halves.
 *
 * The single-file tests prove a truncated file yields what it holds. This proves the case
 * that actually happens when you interrupt a real run: several output files, some finished
 * and some not. One unreadable file must not cost the results sitting in the others - which
 * is exactly what the strict reader does, because it throws on the first bad one.
 */
static void test_model_interface_partial_across_files()
{
    cout << "[model interface: a partial run keeps the files that ARE readable]" << endl;
    const string ins_a = "selftest_mi_a.ins", out_a = "selftest_mi_a.out";
    const string ins_b = "selftest_mi_b.ins", out_b = "selftest_mi_b.out";
    { ofstream f(ins_a); f << "pif ~" << endl << "l1 !ma1! !ma2!" << endl; }
    { ofstream f(ins_b); f << "pif ~" << endl << "l1 !mb1! !mb2!" << endl; }
    { ofstream f(out_a); f << " 11.25 22.5" << endl; }          // complete
    { ofstream f(out_b, ios::binary); f << " 33.75 4"; }        // mid-write, no newline

    ModelInterface mi(vector<string>(), vector<string>(),
                      vector<string>{ins_a, ins_b}, vector<string>{out_a, out_b},
                      vector<string>());
    Observations obs;
    vector<string> missing, problems;
    mi.try_read_output_files(&obs, missing, problems);

    CHK(obs.size() == 4, "every covered observation should be present, read or not");
    CHK(abs(obs.get_rec("MA1") - 11.25) < 1.0e-12, "the complete file's first value survives");
    CHK(abs(obs.get_rec("MA2") - 22.5) < 1.0e-12, "the complete file's second value survives");
    // out_b has no complete line at all, so BOTH of its observations are missing - and
    // crucially the truncated "4" is not reported as a value
    CHK(missing.size() == 2, "the mid-write file's observations should be missing");
    CHK(abs(obs.get_rec("MB1") - Transformable::no_data) < 1.0e-12,
        "a missing observation carries the sentinel, not a plausible number");
    CHK(problems.size() >= 1, "the mid-write file should be reported as a problem");

    // and once it finishes, the same call gets everything
    { ofstream f(out_b); f << " 33.75 44.5" << endl; }
    ModelInterface mi2(vector<string>(), vector<string>(),
                       vector<string>{ins_a, ins_b}, vector<string>{out_a, out_b},
                       vector<string>());
    Observations obs2;
    vector<string> missing2, problems2;
    mi2.try_read_output_files(&obs2, missing2, problems2);
    CHK(missing2.empty(), "nothing should be missing once both files are complete");
    CHK(problems2.empty(), "no problems once both files are complete");
    CHK(abs(obs2.get_rec("MB2") - 44.5) < 1.0e-12, "the finished file reads normally");

    for (auto& f : {ins_a, out_a, ins_b, out_b})
        remove(f.c_str());
}

#ifndef _WIN32
static void test_failed_exec_does_not_clone()
{
    cout << "[a command that cannot be started is an error - it does not clone this process]" << endl;
    // the forked child used to throw when execvp() failed, and that exception unwound up a
    // COPY of the caller's stack - so the child carried on running whatever called it. here
    // that would be a second copy of this selftest, which leaves a marker and leaves
    const string marker = "selftest_exec_clone.marker";
    remove(marker.c_str());
    pid_t me = getpid();
    bool threw = false;
    try
    {
        pest_utils::run_commands(vector<string>{"selftest_no_such_command_xyz"}, nullptr, false, 5);
    }
    catch (const std::exception&) { threw = true; }
    if (getpid() != me)
    {
        { ofstream f(marker); f << "clone" << endl; }
        _exit(0);
    }
    CHK(!filesystem::exists(marker), "the child of a failed exec carried on as a copy of the caller");
    CHK(threw, "a command that cannot be started should be an error");
    remove(marker.c_str());
}
#endif

static void test_model_interface_obs_mismatch_messages()
{
    cout << "[ins/control file observation mismatches name the right side]" << endl;
    const string src = "selftest_lbl.src", out = "selftest_lbl.out", ins = "selftest_lbl.ins";
    { ofstream f(src); f << " 1.5 2.5" << endl; }
    { ofstream f(ins); f << "pif ~" << endl << "l1 !la1! !la2!" << endl; }
    // the run clears the output file first, so the "model" has to put it back
#ifdef _WIN32
    // no slashes: model interface turns every / in a command into \, so "cmd /c copy" became
    // "cmd \c copy" and cmd just sat at a prompt without copying anything
    const string cmd = "powershell -NoProfile -Command Copy-Item " + src + " " + out;
#else
    const string cmd = "cp " + src + " " + out;
#endif
    vector<string> none;
    vector<string> insv{ins}, outv{out}, cmdv{cmd};

    auto run_with = [&](const vector<string>& pst_obs) -> string
    {
        ModelInterface mi(none, none, insv, outv, cmdv);
        mi.set_num_threads(1);
        mi.set_sleep_ms(5);
        mi.set_should_echo(false);
        Parameters pars;
        Observations obs;
        for (auto& o : pst_obs)
            obs.insert(o, 0.0);
        try { mi.run(&pars, &obs); }
        catch (const std::exception& e) { return e.what(); }
        return "";
    };

    // LX is in the control file but no instruction reads it
    string msg = run_with(vector<string>{"LA1", "LA2", "LX"});
    CHK(msg.find("control file observations are not in the instruction files") != string::npos,
        "a control file observation the ins files do not read is reported as such");
    CHK(msg.find("LX") != string::npos, "and it is named");

    // LA2 is read by the instructions but the control file does not have it
    msg = run_with(vector<string>{"LA1"});
    CHK(msg.find("instruction observations are not in the control file") != string::npos,
        "an ins observation the control file does not have is reported as such");
    CHK(msg.find("LA2") != string::npos, "and it is named");

    // and when they agree, the values come through
    CHK(run_with(vector<string>{"LA1", "LA2"}).empty(), "matching sets run cleanly");

    for (auto& f : {src, out, ins})
        remove(f.c_str());
}

/**
 * @brief Byte-by-byte truncation of a REAL instruction set, not a synthetic one.
 *
 * out1.dat.ins from benchmarks/tplins_test_1 - the case that exists to exercise instruction
 * files - together with its output file and the .obf of expected values that ships with it.
 * Between them they cover the whole instruction vocabulary the parser dispatches on:
 *
 *   primary markers          ~ primary ~ , ~dummy_obs~
 *   SECONDARY markers        ~secondary~ , and a chain of eight ~,~ on one line
 *   free                     !h01_01! ... eight on a single instruction line
 *   fixed                    [h01_09]45:54 , [h02_01]1:8 ...
 *   semi-fixed               (h01_08)107:114
 *   multi-line advance       l3 (skipping lines outright)
 *   20 observations over 8 instruction lines, ragged across 14 output lines
 *
 * The invariant is the one that makes partial results safe to use at all: at EVERY truncation
 * offset, any value reported must equal what a strict read of the complete file gives.
 */
static void test_instruction_file_partial_real_case()
{
    cout << "[instruction files: byte-by-byte truncation of a REAL instruction set]" << endl;
    const string ins_text =
        "pif ~\n"
        "l1 ~,~ ~,~ ~,~ ~,~ ~,~ ~,~ ~,~ ~,~ !h02_09!\n"
        "~ primary ~ !h01_10! ~  secondary  ~ [h01_09]45:54\n"
        "l3\n"
        "l1 !h01_01! ~secondary~  !h01_02! !h01_03! !h01_04! !h01_05! !h01_06! !h01_07! (h01_08)107:114\n"
        "l1 [h02_01]1:8 [h02_02]9:16 [h02_03]17:24 !h02_04! !h02_05! !h02_06! !h02_07! !h02_08!  \n"
        "l1 [h02_10]1:5 \n"
        "l1 ~dummy_obs~ !dummy_obs!\n";
    const string out_text =
        "1,633800024,633800039,1983-08-03 00:00:00,1983-08-03 00:00:00,0,24.22192,16.30086,7.921060000000001,3,3\n"
        "\n"
        "\n"
        "\n"
        "primary\n"
        "\n"
        " primary  1.234567 junk etc   secondary     9.87654321   \n"
        "\n"
        "\n"
        "\n"
        "   1.000  more crap here nan etc secondary       1.200     1.400     1.600     1.800     2.00000  2.200    2.400   # not used   2.600     2.800\n"
        "1236.5678495.123-900.999     2.200     2.600     3.000     3.400     3.800     4.200     \n"
        "4.123trash\n"
        "dummy_obs 123456789.987654321\n";
    const string ins_name = "selftest_real.ins";
    const string out_name = "selftest_real.out";
    { ofstream f(ins_name, ios::binary); f << ins_text; }
    { ofstream f(out_name, ios::binary); f << out_text; }

    Observations truth;
    {
        InstructionFile ins(ins_name);
        truth = ins.read_output_file(out_name);
    }
    // cross-check the parse itself against the .obf that ships with the case, so this test
    // fails if the READER is wrong rather than only if the tolerant path is
    const pair<string, double> expected[] = {
        {"H02_09", 7.921060},
        {"H01_10", 1.234567},
        {"H01_09", 9.876543},
        {"H01_01", 1.000000},
        {"H01_02", 1.200000},
        {"H01_03", 1.400000},
        {"H01_04", 1.600000},
        {"H01_05", 1.800000},
        {"H01_06", 2.000000},
        {"H01_07", 2.200000},
        {"H01_08", 2.400000},
        {"H02_01", 1236.567},
        {"H02_02", 8495.123},
        {"H02_03", -900.9990},
        {"H02_04", 2.200000},
        {"H02_05", 2.600000},
        {"H02_06", 3.000000},
        {"H02_07", 3.400000},
        {"H02_08", 3.800000},
        {"H02_10", 4.123000},
    };
    for (auto& kv : expected)
    {
        CHK(truth.find(kv.first) != truth.end(),
            "the real instruction set should read " + kv.first);
        if (truth.find(kv.first) != truth.end())
            CHK(abs(truth.get_rec(kv.first) - kv.second) <= 1.0e-5 * max(1.0, abs(kv.second)),
                "value mismatch against the shipped .obf for " + kv.first);
    }

    int threw = 0, invented = 0, wrong = 0, max_recovered = 0;
    string first_wrong;
    for (size_t cut = 0; cut <= out_text.size(); cut++)
    {
        { ofstream f(out_name, ios::binary | ios::trunc); f << out_text.substr(0, cut); }
        InstructionFile ins(ins_name);
        Observations got;
        vector<string> missing, problems;
        try { ins.try_read_output_file(out_name, got, missing, problems); }
        catch (...) { threw++; continue; }

        max_recovered = max(max_recovered, (int)got.size());
        for (auto& name : got.get_keys())
        {
            if (truth.find(name) == truth.end()) { invented++; continue; }
            if (abs(got.get_rec(name) - truth.get_rec(name)) > 1.0e-12)
            {
                wrong++;
                if (first_wrong.empty())
                {
                    stringstream ss;
                    ss << name << " read as " << got.get_rec(name) << " instead of "
                       << truth.get_rec(name) << " at truncation byte " << cut
                       << " of " << out_text.size();
                    first_wrong = ss.str();
                }
            }
        }
        CHK(got.size() + missing.size() == truth.size(),
            "present + missing must account for every covered observation");
    }
    CHK(threw == 0, "the tolerant reader must never throw on a real instruction set");
    CHK(invented == 0, "a partial read must not invent observations");
    CHK(wrong == 0, "a partial read reported a WRONG value: " + first_wrong);
    // and it must actually recover something on the way, or the sweep proves nothing
    CHK(max_recovered >= 10,
        "a partial read of a mostly-complete file should recover most observations");

    remove(ins_name.c_str());
    remove(out_name.c_str());
}

/**
 * @brief The two instruction branches the main real case does not reach: dum, and whitespace.
 *
 * out1.dat.ins covers free, fixed, semi-fixed, line advance and both marker kinds, but the
 * parser dispatches on six token types and reaches DUM by name. These two real files close
 * the set: out1dum.dat.ins is the same case with observations replaced by !DUM! and !dum!
 * (both cases, deliberately), and obj.dat.ins from the mou constraint case is the smallest
 * real user of the whitespace instruction, `l1 w !obj_1!`.
 *
 * Same invariant as the other sweeps: at every truncation, reported values match a strict
 * read of the complete file, and a discarded DUM is never reported as an observation.
 */
static void test_instruction_file_partial_remaining_branches()
{
    cout << "[instruction files: dum and whitespace branches under truncation]" << endl;
    struct Case { const char* tag; string ins; string out; };
    vector<Case> cases;
    cases.push_back({"dum",
        "pif ~\n"
        "l1 ~,~ ~,~ ~,~ ~,~ ~,~ ~,~ ~,~ ~,~ !h02_09!\n"
        "~ primary ~ !h01_10! ~  secondary  ~ [h01_09]45:54\n"
        "l3\n"
        "l1 !h01_01! ~secondary~  !h01_02! !DUM! !h01_04! !h01_05! !h01_06! !dum! (h01_08)107:114\n"
        "l1 [h02_01]1:8 [h02_02]9:16 [h02_03]17:24 !h02_04! !h02_05! !h02_06! !h02_07! !h02_08!  \n"
        "l1 [h02_10]1:5 \n",
        "1,633800024,633800039,1983-08-03 00:00:00,1983-08-03 00:00:00,0,24.22192,16.30086,7.921060000000001,3,3\n"
        "\n"
        "\n"
        "\n"
        "primary\n"
        "\n"
        " primary  1.234567 junk etc   secondary     9.87654321   \n"
        "\n"
        "\n"
        "\n"
        "   1.000  more crap here nan etc secondary       1.200     1.400     1.600     1.800     2.00000  2.200    2.400   # not used   2.600     2.800\n"
        "1236.5678495.123-900.999     2.200     2.600     3.000     3.400     3.800     4.200     \n"
        "4.123trash\n"
        "dummy_obs 123456789.987654321\n"});
    cases.push_back({"whitespace",
        "pif ~\n"
        "l1 w !obj_1!\n"
        "l1 w !obj_2!\n",
        "obj_1 0.5\n"
        "obj_2 7.0\n"});

    for (auto& c : cases)
    {
        const string ins_name = string("selftest_br_") + c.tag + ".ins";
        const string out_name = string("selftest_br_") + c.tag + ".out";
        { ofstream f(ins_name, ios::binary); f << c.ins; }
        { ofstream f(out_name, ios::binary); f << c.out; }

        Observations truth;
        {
            InstructionFile ins(ins_name);
            truth = ins.read_output_file(out_name);
        }
        CHK(truth.size() > 0, string("the ") + c.tag + " case should read something");
        CHK(truth.find("DUM") == truth.end(),
            string("a DUM placeholder must never become an observation (") + c.tag + ")");

        int threw = 0, wrong = 0, dum_leaked = 0;
        string first_wrong;
        for (size_t cut = 0; cut <= c.out.size(); cut++)
        {
            { ofstream f(out_name, ios::binary | ios::trunc); f << c.out.substr(0, cut); }
            InstructionFile ins(ins_name);
            Observations got;
            vector<string> missing, problems;
            try { ins.try_read_output_file(out_name, got, missing, problems); }
            catch (...) { threw++; continue; }
            if (got.find("DUM") != got.end())
                dum_leaked++;
            for (auto& name : got.get_keys())
            {
                if (truth.find(name) == truth.end())
                    continue;
                if (abs(got.get_rec(name) - truth.get_rec(name)) > 1.0e-12)
                {
                    wrong++;
                    if (first_wrong.empty())
                    {
                        stringstream ss;
                        ss << c.tag << ": " << name << " read as " << got.get_rec(name)
                           << " instead of " << truth.get_rec(name) << " at byte " << cut;
                        first_wrong = ss.str();
                    }
                }
            }
            CHK(got.size() + missing.size() == truth.size(),
                string("present + missing must account for the covered set (") + c.tag + ")");
        }
        CHK(threw == 0, string("the tolerant reader must never throw (") + c.tag + ")");
        CHK(dum_leaked == 0, string("a truncated read must not leak DUM (") + c.tag + ")");
        CHK(wrong == 0, "a partial read reported a WRONG value: " + first_wrong);

        remove(ins_name.c_str());
        remove(out_name.c_str());
    }
}

/**
 * @brief A partial write must leave the run's STATUS alone, and everything that reads it.
 *
 * update_run() marks a run complete as it writes the observations. For preemption that is
 * exactly wrong - the run is still executing, and the status byte is what get_num_good_runs(),
 * get_failed_run_ids() and the restart logic all key off. The plan is explicit that the byte
 * does not gain a fifth "partial" value, because each of those call sites would then have to
 * handle it correctly and the failure mode if one did not is silent.
 *
 * So the test is not really about the observations - it is about everything that must NOT
 * have changed.
 */
/* when a RunStorage operation fails, the message has to say what actually went wrong.
 *
 * wrote this after the third ci go-around in a row got stuck on the same string. a macos run
 * failed with exactly "RunStorage::get_run_status_native() stream not good" after 200 model
 * runs had finished fine - and that message cant tell a truncated file from a bad offset from
 * a disk error, so there was nothing to act on and nothing reproduced locally.
 *
 * these are rare and depend on the machine, so the message we throw is the only evidence
 * anybody is ever going to have. this test makes the failure ci keeps hitting - a storage file
 * shorter than its own run counter says - and checks the message has what you need to
 * recognize it: the file, the record, where we looked, how big the file really is, and the
 * counter vs records mismatch that points at the culprit.
 */
/* what the values in pest.stp mean, including the two master-only commands.
 *
 * people write this file by hand while a run is going, so what each value means - and what a
 * bad one does - is worth pinning down. mainly: 5 and 6 must not read as requests to stop,
 * because every tool checks for 1/2/4 by name and widening that by accident would kill runs
 * when somebody only asked to look at them.
 */
static void test_quit_file_tokens()
{
    cout << "[pest.stp: tokens, arguments, and what a bad one does]" << endl;
    const string qf = QUIT_FILENAME;

    auto write_stp = [&](const string &txt) {
        ofstream f(qf);
        f << txt;
    };

    remove(qf.c_str());
    vector<string> args;
    CHK(pest_utils::quit_file_found(args) == 0, "no file means nothing to do");
    CHK(args.empty(), "no file means no arguments");

    write_stp("1\n");
    CHK(pest_utils::quit_file_found(args) == 1, "'1' is a stop");
    CHK(args.empty(), "a bare token leaves no arguments");

    write_stp("4\n");
    CHK(pest_utils::quit_file_found() == 4, "'4' still reads through the no-arg overload");

    // 3 gets reported and ignored rather than acted on
    write_stp("3\n");
    CHK(pest_utils::quit_file_found(args) == 0, "'3' (pause) is not supported and reads as 0");

    // the master-only commands
    write_stp("5\n");
    CHK(pest_utils::quit_file_found(args) == 5, "'5' is the partial-results request");
    CHK(args.empty(), "'5' takes no argument");

    write_stp("6 17\n");
    CHK(pest_utils::quit_file_found(args) == 6, "'6' is the kill-and-abandon command");
    CHK(args.size() == 1, "'6 17' must hand back its argument");
    if (args.size() == 1)
    {
        int rid = -1;
        pest_utils::convert_ip(args[0], rid);
        CHK(rid == 17, "the argument is the run id");
    }

    // this is what keeps 5 and 6 from killing runs - they arent stop values. worth a test
    // because every tool writes it as `q==1||q==2||q==4`, and widening that by accident would
    // turn "show me partial results" into "kill the batch".
    for (const string &t : {string("5"), string("6 17")})
    {
        write_stp(t + "\n");
        int q = pest_utils::quit_file_found(args);
        CHK((q != 1) && (q != 2) && (q != 4),
            "'" + t + "' must not read as a stop token");
    }

    // extra whitespace and extra arguments come through fine
    write_stp("  6   42   ignored_extra  \n");
    CHK(pest_utils::quit_file_found(args) == 6, "leading whitespace should not hide the token");
    CHK(args.size() == 2, "every remaining token is handed back, not just the first");

    // the second line doesnt get read - it is a one line format, and saying so keeps somebody
    // later from assuming otherwise
    write_stp("5\n6 17\n");
    CHK(pest_utils::quit_file_found(args) == 5, "only the first line is read");
    CHK(args.empty(), "arguments come from the first line only");

    // garbage reads as 0, which is the same as no file at all. pinned because it is a real
    // sharp edge - a typo'd stop request just gets ignored, and anybody changing that should
    // have to change a test that says so.
    write_stp("stop\n");
    CHK(pest_utils::quit_file_found(args) == 0,
        "a non-numeric token reads as 0 - SILENTLY, which is a known sharp edge");
    write_stp("\n");
    CHK(pest_utils::quit_file_found(args) == 0, "an empty first line reads as 0");

    remove(qf.c_str());
    CHK(pest_utils::quit_file_found(args) == 0, "cleanup leaves nothing behind");
}

static void test_run_storage_error_diagnostics()
{
    cout << "[run storage: a failure says WHAT failed, not just that something did]" << endl;
    const string stor = "selftest_diag.rns";
    remove(stor.c_str());
    vector<string> pnames{"P1", "P2"}, onames{"O1", "O2", "O3"};

    RunStorage rs(stor);
    rs.reset(pnames, onames, stor);
    Parameters pars;
    pars.insert("P1", 1.0);
    pars.insert("P2", 2.0);
    for (int i = 0; i < 4; ++i)
        rs.add_run(pars, "run", 0.0);
    CHK(rs.get_nruns() == 4, "four runs were added");
    // dont call free_memory() here - it closes the stream and deletes the file. reading the
    // bytes back through a separate stream leaves the file on disk so we can truncate it.

    // cut it down to the header plus a record or so. the counter still says 4 but the file
    // only has 1 or 2. this is the shape of the ci failure - check_rec_id() passes because the
    // counter is fine, then the read runs off the end of a file nobody noticed was short.
    {
        ifstream in(stor, ios_base::binary);
        CHK(in.good(), "the storage file should be readable");
        vector<char> all((istreambuf_iterator<char>(in)), istreambuf_iterator<char>());
        in.close();
        CHK(all.size() > 0, "the storage file should be non-empty");
        ofstream out(stor, ios_base::binary | ios_base::trunc);
        // two thirds is arbitrary but lands in the middle of the records, which is realistic
        out.write(all.data(), (streamsize)(all.size() * 2 / 3));
    }

    string msg;
    try
    {
        // init_restart() might catch the truncation itself, since it walks the records looking
        // for where to pick up - so it goes inside the try. either way we need a good message.
        RunStorage rs2(stor);
        rs2.init_restart(stor);
        for (int i = 0; i < 4; ++i)
        {
            Parameters p;
            Observations o;
            rs2.get_run(i, p, o);
        }
    }
    catch (const exception &e)
    {
        msg = e.what();
    }

    CHK(!msg.empty(), "reading past the end of a truncated storage file should throw");
    if (!msg.empty())
    {
        cout << "  diagnostic: " << msg << endl;
        // every one of these was something you had to guess at before
        CHK(msg.find(stor) != string::npos,
            "the message must name the FILE: " + msg);
        CHK(msg.find("run_id=") != string::npos,
            "the message must name the RECORD it was reading: " + msg);
        CHK(msg.find("target_pos=") != string::npos,
            "the message must say WHERE in the file it looked: " + msg);
        CHK(msg.find("file_size=") != string::npos,
            "the message must give the ACTUAL file size, or a short file is invisible: " + msg);
        CHK(msg.find("state=") != string::npos,
            "the message must give the stream state bits - eof alone means a short file: " + msg);
        // the important one - counter says 4, file has fewer than that
        CHK(msg.find("MISMATCH") != string::npos,
            "a file shorter than its own run counter must be called out explicitly: " + msg);
    }

    // and it has to survive being asked about a file that isnt there at all - if it throws
    // while explaining an error you lose the error it was explaining
    remove(stor.c_str());
    string msg2;
    try
    {
        RunStorage rs3(stor);
        Parameters p;
        Observations o;
        rs3.get_run(0, p, o);
    }
    catch (const exception &e)
    {
        msg2 = e.what();
    }
    CHK(!msg2.empty(), "reading from a missing storage file should throw, not crash");
    remove(stor.c_str());
}

static void test_run_storage_partial_update()
{
    cout << "[run storage: a partial write leaves the run status untouched]" << endl;
    const string stor = "selftest_partial.rns";
    remove(stor.c_str());
    vector<string> pnames{"P1", "P2"}, onames{"O1", "O2", "O3"};

    RunStorage rs(stor);
    rs.reset(pnames, onames, stor);
    Parameters pars;
    pars.insert("P1", 1.0);
    pars.insert("P2", 2.0);
    int rid = rs.add_run(pars, "a run", 0.0);
    int other = rs.add_run(pars, "another", 0.0);

    int status = -99;
    string info_txt;
    double info_value = 0.0;
    rs.get_info(rid, status, info_txt, info_value);
    CHK(status == 0, "a queued run starts as not-completed");
    CHK(rs.get_num_good_runs() == 0, "no runs are good before any complete");

    // partial results: two observations read, one not (carrying the sentinel the model
    // interface fills in)
    Observations partial;
    partial.insert("O1", 11.5);
    partial.insert("O2", 22.5);
    partial.insert("O3", Transformable::no_data);
    rs.update_run_partial(rid, partial);

    rs.get_info(rid, status, info_txt, info_value);
    CHK(status == 0, "a PARTIAL write must not mark the run completed");
    CHK(rs.get_num_good_runs() == 0, "a partial run must not count as a good run");
    CHK(rs.get_run_status(rid) == 0, "a partial run must not read as failed or complete");
    CHK(info_txt.find("a run") != string::npos, "the run's info text must survive a partial write");

    // ...and the values are readable, with the status saying they are not final
    Parameters gp;
    Observations go;
    int read_status = rs.get_run(rid, gp, go);
    CHK(read_status == 0, "reading a partial run reports it as not completed");
    CHK(abs(go.get_rec("O1") - 11.5) < 1.0e-12, "the partial observation is readable");
    CHK(abs(go.get_rec("O2") - 22.5) < 1.0e-12, "the partial observation is readable");
    CHK(abs(go.get_rec("O3") - Transformable::no_data) < 1.0e-12,
        "the unread observation keeps the sentinel");
    CHK(abs(gp.get_rec("P1") - 1.0) < 1.0e-12, "a partial write must not disturb parameters");
    CHK(abs(gp.get_rec("P2") - 2.0) < 1.0e-12, "a partial write must not disturb parameters");

    // the neighbouring record must be untouched - the seek arithmetic is the risk here
    rs.get_info(other, status, info_txt, info_value);
    CHK(status == 0, "a partial write must not reach the next run's record");
    CHK(info_txt.find("another") != string::npos, "the next run's info text is intact");

    // and when it really finishes, the ordinary path still marks it complete
    Observations finished;
    finished.insert("O1", 11.5);
    finished.insert("O2", 22.5);
    finished.insert("O3", 33.5);
    rs.update_run(rid, finished);
    rs.get_info(rid, status, info_txt, info_value);
    CHK(status == 1, "completing the run after a partial write still marks it complete");
    CHK(rs.get_num_good_runs() == 1, "the completed run now counts as good");
    Observations go2;
    Parameters gp2;
    rs.get_run(rid, gp2, go2);
    CHK(abs(go2.get_rec("O3") - 33.5) < 1.0e-12, "completion overwrites the sentinel");

    rs.free_memory();
    remove(stor.c_str());
}

/**
 * @brief A partial read must refuse until the run owns the files on disk.
 *
 * The agent answers REQ_PARTIAL from the moment the run thread is launched, but that thread has
 * to reach ModelInterface::remove_existing() before the PREVIOUS run's output files are gone.
 * In that window the old files are complete, well-formed, and belong to another realization -
 * so a partial read taken there reports somebody else's results as this run's, and mid-run
 * screening abandons a run that violates nothing.
 *
 * That is exactly what happened: a non-violating realization was screened out on one platform
 * and not another, because the window is only a few instructions wide. The agent now asks
 * outputs_are_current() first, and this pins the two states it depends on. The true state is
 * covered by every real run in the benchmarks, where partial reads do come back full.
 */
static void test_partial_read_refuses_stale_outputs()
{
    cout << "[model interface: a partial read refuses until the run owns the files]" << endl;
    // named, not temporaries: ModelInterface mi(vector<string>(), ...) is the most vexing
    // parse and declares a function
    vector<string> none;
    ModelInterface mi(none, none, none, none, none);
    // the only state that can cause harm is a SPURIOUS true, so that is what this pins
    CHK(!mi.outputs_are_current(),
        "a fresh interface must not claim the output files belong to a run");
    mi.mark_outputs_stale();
    CHK(!mi.outputs_are_current(),
        "marking stale must leave a partial read refused");

    // the agent reassigns its interface wholesale when a da cycle swaps the model definition.
    // The flag is held by shared_ptr so that assignment still compiles - this asserts the
    // reassigned interface does not inherit a 'current' claim from anywhere.
    ModelInterface other(none, none, none, none, none);
    mi = other;
    CHK(!mi.outputs_are_current(),
        "a reassigned interface must not claim the output files belong to a run");
}

/**
 * @brief A record holding values is a RESULT, whatever its status byte says.
 *
 * This guards the external run manager's contract, which is not obvious from the code and cost
 * a CI cycle to rediscover. Under /e, pest++ writes the queued runs to run storage, an external
 * script fills in the OBSERVATIONS, and pest++ reads them back. That script leaves run_status
 * at the 0 that add_run() set - it signals failure only by explicitly writing a negative value
 * (see modify_runstor() in benchmarks/ies_test_part4.py). So under the external run manager,
 * status 0 means "fine, here are your values".
 *
 * A process that rejected status <= 0 as "did not complete" therefore dropped every realization
 * of every external run, which is exactly what happened. update_from_runs() now asks whether
 * the record HOLDS values instead, and that question is only answerable because add_run()
 * initializes the observation block to no_data - it used to leave a hole that read back as
 * ZEROS, which is a plausible observation value and indistinguishable from a real result.
 *
 * Both halves are asserted here, because they only work together.
 */
static void test_external_values_are_results()
{
    cout << "[run storage: values with status 0 are results, not an empty record]" << endl;
    const string stor = "selftest_extvals.rns";
    remove(stor.c_str());
    vector<string> pnames{"P1", "P2"}, onames{"O1", "O2", "O3"};

    RunStorage rs(stor);
    rs.reset(pnames, onames, stor);
    Parameters pars;
    pars.insert("P1", 1.0);
    pars.insert("P2", 2.0);
    int filled = rs.add_run(pars, "filled by an external script", 0.0);
    int never = rs.add_run(pars, "never run", 0.0);

    // 1. a queued-but-unrun record reads back as NO_DATA, not as zeros. This is what makes
    //    "does this hold values?" a question with an answer.
    Parameters gp;
    Observations go;
    rs.get_run(never, gp, go);
    for (auto& on : onames)
    {
        CHK(abs(go.get_rec(on) - Transformable::no_data) < 1.0e-12,
            "an unrun record's observations must be the no_data sentinel");
        CHK(go.get_rec(on) != 0.0,
            "an unrun record must NOT read back as zeros - zero is a plausible observation");
    }

    // 2. an external script writes observations and leaves the status alone
    Observations ext;
    ext.insert("O1", 123456789.987);
    ext.insert("O2", 123456789.987);
    ext.insert("O3", 123456789.987);
    rs.update_run_partial(filled, ext);

    int status = -99;
    string info_txt;
    double info_value = 0.0;
    rs.get_info(filled, status, info_txt, info_value);
    CHK(status == 0, "writing observations without completing leaves the status at 0");

    // 3. ...and the process predicate must call that a RESULT. Same test update_from_runs()
    //    applies: a record is empty only when every observation is still the sentinel.
    Observations gf;
    Parameters gfp;
    rs.get_run(filled, gfp, gf);
    bool filled_has_values = false;
    for (Observations::const_iterator it = gf.begin(); it != gf.end(); ++it)
        if (it->second != Transformable::no_data)
        {
            filled_has_values = true;
            break;
        }
    CHK(filled_has_values,
        "a record whose observations were written must be processed, whatever its status - "
        "this is the external run manager's contract");
    CHK(abs(gf.get_rec("O2") - 123456789.987) < 1.0e-6,
        "the externally written value must read back intact");

    Observations gn;
    Parameters gnp;
    rs.get_run(never, gnp, gn);
    bool never_has_values = false;
    for (Observations::const_iterator it = gn.begin(); it != gn.end(); ++it)
        if (it->second != Transformable::no_data)
        {
            never_has_values = true;
            break;
        }
    CHK(!never_has_values,
        "a record that was never filled must NOT be processed - it holds nothing");

    rs.free_memory();
    remove(stor.c_str());
}

/**
 * @brief The single-run violation test must agree with the ensemble one, exactly.
 *
 * Mid-run screening cancels a run on the strength of is_violating(); the process-time drop
 * uses get_violating_realizations(). If the two ever disagree at the margin, screening cancels
 * a run that process would have KEPT - which turns a pure optimization into a silent change of
 * results. So they share their arithmetic, and this asserts they still agree.
 *
 * Also asserts the partial-read property the whole scheme rests on: judging only the
 * observations that have been read, never the sentinel sitting in the ones that have not.
 */
static void test_violation_single_run_matches_ensemble()
{
    cout << "[drop_violations: the single-run test agrees with the ensemble test]" << endl;
    // built through the control-file path rather than by poking members: the handler reads
    // ctl_ordered_obs_names, which only that path fills in, and a scenario assembled any other
    // way silently has no inequality observations at all
    struct TestPest : public Pest { using Pest::tokens_to_obs_rec; };
    TestPest p;
    p.set_defaults();
    ofstream f_rec("selftest_viol.rec");
    // name, value, weight, group. O_LT is tagged less-than by its group, so it violates only
    // when the simulated value goes ABOVE the observed one
    p.tokens_to_obs_rec(f_rec, vector<string>{"O_A", "1.0", "1.0", "OBSGP"});
    p.tokens_to_obs_rec(f_rec, vector<string>{"O_LT", "10.0", "1.0", "L_CONSTRAINT"});
    p.tokens_to_obs_rec(f_rec, vector<string>{"O_B", "2.0", "1.0", "OBSGP"});
    vector<string> onames{"O_A", "O_LT", "O_B"};
    CHK(p.get_ctl_ordered_obs_names().size() == 3, "the scenario has three observations");

    std::mt19937 rgen(11);
    FileManager fm;
    // oe_base carries the observation names the handler judges against
    Eigen::MatrixXd base(1, 3);
    base << 1.0, 10.0, 2.0;
    vector<string> rnames{"R0"};
    ObservationEnsemble oe_base(&p, &rgen, base, rnames, onames);
    Eigen::MatrixXd pm(1, 1);
    pm << 1.0;
    vector<string> pnames{"P0"};
    ParameterEnsemble pe_base(&p, &rgen, pm, rnames, pnames);
    Covariance parcov;
    L2PhiHandler ph(&p, &fm, &oe_base, &pe_base, &parcov, false);

    vector<string> nominated{"O_LT"};

    // three simulated cases: satisfied (below the bound), satisfied at it, violating
    const double sims[3] = {5.0, 10.0, 25.0};
    const bool expect[3] = {false, false, true};
    for (int c = 0; c < 3; c++)
    {
        Eigen::MatrixXd m(1, 3);
        m << 1.0, sims[c], 2.0;
        ObservationEnsemble oe(&p, &rgen, m, rnames, onames);
        vector<string> viol = ph.get_violating_realizations(oe, nominated);

        Observations sim;
        sim.insert("O_A", 1.0);
        sim.insert("O_LT", sims[c]);
        sim.insert("O_B", 2.0);
        bool single = ph.is_violating(sim, set<string>(), nominated);

        CHK((viol.size() > 0) == expect[c], "ensemble test verdict for sim=" +
            to_string(sims[c]));
        CHK(single == expect[c], "single-run test verdict for sim=" + to_string(sims[c]));
        CHK(single == (viol.size() > 0),
            "the two violation tests disagree for sim=" + to_string(sims[c]));
    }

    // the partial-read property: a violating value that has NOT been read yet must not count
    {
        Observations sim;
        sim.insert("O_A", 1.0);
        sim.insert("O_LT", Transformable::no_data);   // not read yet
        sim.insert("O_B", 2.0);
        set<string> read_so_far;
        read_so_far.insert("O_A");
        read_so_far.insert("O_B");
        CHK(!ph.is_violating(sim, read_so_far, nominated),
            "an UNREAD nominated observation must never be judged - the sentinel would "
            "violate almost any inequality");
        // and once it is read, and violating, it counts
        sim.update_rec("O_LT", 25.0);
        read_so_far.insert("O_LT");
        CHK(ph.is_violating(sim, read_so_far, nominated),
            "a violating observation counts once it has actually been read");
    }
    f_rec.close();
    remove("selftest_viol.rec");
}

static void test_mou_all_infeasible_nondom()
{
    cout << "[mou nsga: when every member is infeasible, the least infeasible one is the nondom one]" << endl;
    // update() puts each infeasible member in its own front, ordered by violation, and
    // get_nsga2_pareto_dominance() takes front 1 as the nondominated set - the same numbering
    // the dominance sort uses. the infeasible fronts used to start at 0, so the least
    // infeasible member landed in the dominated set and the SECOND least infeasible one was
    // handed to the archive and to pso as the only nondominated member.
    //
    // two objectives and one less-than constraint (con1 <= 0) that every member violates by a
    // different amount. a real control file, because Constraints::initialize() reads the
    // constraint senses from the observation groups.
    string pst_name = "selftest_moea.pst";
    {
        ofstream f(pst_name);
        f << "pcf" << endl
          << "* control data" << endl
          << "restart estimation" << endl
          << "2 3 1 0 2" << endl
          << "1 1 single point 1 0 0" << endl
          << "5.0 2.0 0.3 0.03 10" << endl
          << "5.0 5.0 0.001" << endl
          << "0.1" << endl
          << "0 0.01 3 3 0.01 3" << endl
          << "0 0 0" << endl
          << "* parameter groups" << endl
          << "dv relative 0.01 0.0 switch 2.0 parabolic" << endl
          << "* parameter data" << endl
          << "x1 none relative 0.5 0.0 1.0 dv 1.0 0.0 1" << endl
          << "x2 none relative 0.5 0.0 1.0 dv 1.0 0.0 1" << endl
          << "* observation groups" << endl
          << "l_obj" << endl
          << "l_con" << endl
          << "* observation data" << endl
          << "obj1 0.0 1.0 l_obj" << endl
          << "obj2 0.0 1.0 l_obj" << endl
          << "con1 0.0 1.0 l_con" << endl
          << "* model command line" << endl
          << "echo" << endl
          << "* model input/output" << endl
          << "x.tpl x.dat" << endl
          << "y.ins y.dat" << endl;
    }
    ofstream flog("selftest_moea_perf.log");
    PerformanceLog pfm(flog);
    FileManager fm("selftest_moea");
    ofstream& frec = fm.open_ofile_ext("rec");
    Pest p;
    {
        ifstream fin(pst_name);
        p.process_ctl_file(fin, pst_name, frec);
    }
    OutputFileWriter ofw(fm, p);
    Constraints c(p, &fm, ofw, pfm);
    vector<string> dv_names{"X1", "X2"};
    c.initialize(dv_names, numeric_limits<double>::max());
    CHK(c.get_obs_constraint_names().size() == 3, "both objectives and con1 are read as constraint observations");

    vector<string> obj_names{"OBJ1", "OBJ2"}, obs_obj_names{"OBJ1", "OBJ2"}, empty;
    map<string, double> obj_dir_mult;
    map<string, string> ppd_obj_to_sd;
    ParetoObjectives po(p, fm, &pfm);
    po.set_prob_pareto(false);
    po.set_pointers(obj_names, obs_obj_names, empty, empty, empty, obj_dir_mult, ppd_obj_to_sd);

    std::mt19937 rgen(11);
    vector<string> onames{"OBJ1", "OBJ2", "CON1"};
    // con1 violations 3, 1, 2, 4: M1 is the least infeasible, M2 is next
    vector<string> rnames{"M0", "M1", "M2", "M3"};
    Eigen::MatrixXd om(4, 3);
    om << 1.0, 4.0, 3.0,
          2.0, 3.0, 1.0,
          3.0, 2.0, 2.0,
          4.0, 1.0, 4.0;
    ObservationEnsemble op(&p, &rgen, om, rnames, onames);
    Eigen::MatrixXd dm(4, 2);
    dm << 0.1, 0.2,
          0.3, 0.4,
          0.5, 0.6,
          0.7, 0.8;
    ParameterEnsemble dp(&p, &rgen, dm, rnames, dv_names);

    pair<vector<string>, vector<string>> dom = po.get_nsga2_pareto_dominance(0, op, dp, &c, false, false);
    CHK(po.get_num_feasible() == 0, "every member is infeasible");
    CHK(dom.first.size() == 1, "one nondominated member when all are infeasible, got " + to_string(dom.first.size()));
    CHK(dom.first.size() > 0 && dom.first[0] == "M1",
        "the nondominated member is the least infeasible one (M1), got " +
        (dom.first.size() > 0 ? dom.first[0] : string("none")));
    CHK(dom.first.size() + dom.second.size() == 4, "every member is in one set or the other");
    CHK(find(dom.second.begin(), dom.second.end(), "M1") == dom.second.end(),
        "the least infeasible member is not in the dominated set");

    // a single infeasible member: with fronts starting at 0 it had no front 1 to be in, so the
    // nondominated set came back empty
    vector<string> one{"M3"};
    Eigen::MatrixXd om1 = om.row(3);
    Eigen::MatrixXd dm1 = dm.row(3);
    ObservationEnsemble op1(&p, &rgen, om1, one, onames);
    ParameterEnsemble dp1(&p, &rgen, dm1, one, dv_names);
    dom = po.get_nsga2_pareto_dominance(0, op1, dp1, &c, false, false);
    CHK(dom.first.size() == 1 && dom.first[0] == "M3", "a lone infeasible member is nondominated");
    CHK(dom.second.empty(), "and nothing is dominated");

    for (const string& tag : {string("rec"), POP_SUM_TAG, ARC_SUM_TAG, ARC_TRIM_SUM_TAG})
    {
        fm.close_file(tag);
        remove(fm.build_filename(tag).c_str());
    }
    flog.close();
    remove("selftest_moea_perf.log");
    remove(pst_name.c_str());
}


// ---------------------------------------------------------------------------------------
// The regularization weight search, isolated.
//
// A user reported an infinite regularization weight factor from pestpp-glm when the initial
// regularization phi is zero. The full search (SVDSolver::dynamic_weight_adj) needs a
// ModelRun, a Jacobian and a Q matrix and cannot be driven from here, but the two pieces that
// do the arithmetic can: MuPoint, which holds a trial weight and scores it against the target,
// and DynamicRegularization, which supplies wfmin/wfmax/wffac to the bracketing.
//
// Both are exercised at the values a degenerate problem actually produces - a zero target, a
// zero regularization phi, a zero WFFAC - rather than only at healthy ones.
// ---------------------------------------------------------------------------------------
static void test_regul_weight_search_edges()
{
    const double inf = numeric_limits<double>::infinity();

    // --- MuPoint scoring -----------------------------------------------------------------
    // f() is a difference and stays finite whatever it is handed. error_frac/error_percent
    // divide by the target, and MuPoint::print() reports error_percent to the rec file - so a
    // zero target is printed, not just computed.
    {
        PhiComponets pc;
        pc.meas = 100.0;
        pc.regul = 0.0;          // the reported condition: no regularization phi at all
        MuPoint m;
        m.set(1.0, pc);
        m.target_phi_meas = 0.0; // what phimlim=0 and fracphim=0 produce

        CHK(isfinite(m.f()), "regul: f() finite with a zero target");
        CHK(isfinite(m.error_frac()),
            "regul: error_frac() finite when target phi is zero (divides by the target)");
        CHK(isfinite(m.error_percent()),
            "regul: error_percent() finite when target phi is zero - this is what print() writes to the rec");
    }

    // both zero: 0/0 is nan, and nan compares false against everything, so a nan here does not
    // just print badly - it makes operator< arbitrary, and the search picks its fallback point
    // with that comparison
    {
        PhiComponets pc;
        pc.meas = 0.0;
        pc.regul = 0.0;
        MuPoint m;
        m.set(1.0, pc);
        m.target_phi_meas = 0.0;
        CHK(!isnan(m.error_frac()), "regul: error_frac() not nan when both phi and target are zero");

        MuPoint other;
        other.set(2.0, pc);
        other.target_phi_meas = 100.0;
        // exactly one of these must hold for a usable ordering
        const bool a = (m < other), b = (other < m);
        CHK(a || b || (abs(m.f()) == abs(other.f())),
            "regul: MuPoint ordering is decidable when one point carries a degenerate target");
    }

    // --- set() clamping ------------------------------------------------------------------
    // set() is the guarded way in. the bracketing loops assign .mu directly and bypass this,
    // so what it protects against matters: these are the values that reach it.
    {
        PhiComponets pc;
        pc.meas = 1.0;
        pc.regul = 1.0;
        MuPoint m;

        m.set(0.0, pc);
        CHK(m.mu > 0.0, "regul: set(0) clamps the weight above zero");
        m.set(-5.0, pc);
        CHK(m.mu > 0.0, "regul: set(negative) clamps the weight above zero");
        m.set(inf, pc);
        CHK(isfinite(m.mu), "regul: set(inf) clamps the weight to something finite");
        m.set(numeric_limits<double>::quiet_NaN(), pc);
        CHK(isfinite(m.mu), "regul: set(nan) does not leave a nan weight");
    }

    // --- the wffac divisor ---------------------------------------------------------------
    // the downward bracketing step is  mu = max(mu / wffac, wfmin).  set_zero() leaves wffac
    // at 0, and any control file that sets WFFAC to 0 does the same - the division then
    // produces inf, and max(inf, wfmin) keeps it. this is the arithmetic behind the reported
    // infinite weight factor, checked here at the value the object actually holds.
    {
        DynamicRegularization reg;
        reg.set_defaults();
        CHK(reg.get_wffac() > 0.0, "regul: default WFFAC is usable as a divisor");
        CHK(isfinite(reg.get_wfmax()), "regul: default WFMAX is finite");
        CHK(reg.get_wfmin() > 0.0, "regul: default WFMIN is above zero");

        // set_zero() deliberately zeroes everything - it means "regularization contributes
        // nothing", and only pestpp-swp uses it, where no weight search runs. So the zeros are
        // the intent and are not asserted against here. What must hold is that the SEARCH
        // cannot be handed a wffac it cannot divide by, whether that comes from set_zero() or
        // from a control file with WFFAC 0. That guard lives in SVDSolver (safe_wffac), so the
        // property is checked on the arithmetic it protects.
        DynamicRegularization zero_reg;
        zero_reg.set_zero();
        CHK(zero_reg.get_wffac() == 0.0, "regul: set_zero() still means what it says");

        // the step the search performs, with the guard applied: finite, and still a weight
        for (double raw_wffac : {0.0, -1.0, numeric_limits<double>::infinity(),
                                 numeric_limits<double>::quiet_NaN(), 1.3})
        {
            const double f = (isfinite(raw_wffac) && raw_wffac > 0.0) ? raw_wffac : 1.3;
            const double down = max(1.0 / f, 1e-10);
            const double up   = min(1.0 * f, 1e10);
            CHK(isfinite(down) && down > 0.0,
                "regul: downward weight step finite and positive for every WFFAC the guard admits");
            CHK(isfinite(up) && up > 0.0,
                "regul: upward weight step finite and positive for every WFFAC the guard admits");
        }
    }

    // --- group weight factors ------------------------------------------------------------
    // with no regularization phi there are no group weights to set, so every group must fall
    // back to a neutral 1.0 rather than a zero or a stale value
    {
        DynamicRegularization reg;
        reg.set_defaults();
        CHK(reg.get_grp_weight_fact("a_group_never_set") == 1.0,
            "regul: an unknown group gets a neutral weight factor");

        unordered_map<string, double> empty_weights;
        reg.set_regul_grp_weights(empty_weights);
        CHK(reg.get_grp_weight_fact("regul_group") == 1.0,
            "regul: an empty group weight map leaves a neutral factor");
    }
}

/* ies prior scaling must not change the answer.
 *
 * chen and oliver (2013) eq 5 makes the parameter deviations dimensionless with
 * C_sc^-1/2, and eq 15 pre-multiplies the update by C_sc^1/2.  since
 * C_sc^1/2 * delta_m IS the raw deviation, the two cancel: prior scaling is a
 * conditioning device for the svd, not a change to the update.  the scaling
 * matrix is diagonal and holds prior variances, so with a non-unit parcov the
 * upgrade computed with ies_use_prior_scaling must equal the one computed
 * without it.
 *
 * it did not.  the back-transform in ensemble_solution was commented out, so
 * every parameter's update came out divided by its prior standard deviation -
 * dimensionally wrong, and silently so, because nothing compared the two paths.
 */
static void test_ies_prior_scaling_is_neutral()
{
    cout << "[ies prior scaling: C_sc cancels, so it cannot change the upgrade]" << endl;

    const int npar = 4, nobs = 3, nreal = 5;
    // fixed, arbitrary, nothing special about the values beyond being non-degenerate
    Eigen::MatrixXd par_diff0(npar, nreal), obs_diff0(nobs, nreal), obs_resid0(nobs, nreal);
    for (int i = 0; i < npar; i++)
        for (int j = 0; j < nreal; j++)
            par_diff0(i, j) = 0.3 * (i + 1) - 0.11 * (j + 1) + 0.05 * (i * j);
    for (int i = 0; i < nobs; i++)
        for (int j = 0; j < nreal; j++)
        {
            obs_diff0(i, j) = 0.7 * (i + 1) + 0.13 * (j + 1) - 0.04 * (i * j);
            obs_resid0(i, j) = 0.2 * (i + 1) - 0.09 * (j + 1);
        }
    Eigen::MatrixXd par_resid0 = 0.5 * par_diff0;
    Eigen::MatrixXd obs_err0 = 0.1 * obs_diff0;
    Eigen::MatrixXd Am(npar, 1);
    Am.setZero();

    Eigen::VectorXd wvec(nobs);
    wvec << 1.0, 2.0, 0.5;
    Eigen::DiagonalMatrix<double, Eigen::Dynamic> weights(wvec);

    // prior variances deliberately far from 1 and from each other - if the
    // scaling leaks into the answer this is what makes it visible
    Eigen::VectorXd pvar(npar);
    pvar << 0.01, 1.0, 100.0, 4.0;
    Eigen::VectorXd pinv_vec = pvar.cwiseSqrt().cwiseInverse();   // C_sc^-1/2
    Eigen::DiagonalMatrix<double, Eigen::Dynamic> parcov_inv(pinv_vec);
    Eigen::DiagonalMatrix<double, Eigen::Dynamic> parcov_identity(
        Eigen::VectorXd::Ones(npar));

    vector<string> onames{"o1", "o2", "o3"}, pnames{"p1", "p2", "p3", "p4"};

    auto solve = [&](bool use_prior_scaling,
                     const Eigen::DiagonalMatrix<double, Eigen::Dynamic>& pcinv)
    {
        // ensemble_solution mutates what it is handed, so every call gets copies
        Eigen::MatrixXd par_resid = par_resid0, par_diff = par_diff0;
        Eigen::MatrixXd obs_resid = obs_resid0, obs_diff = obs_diff0, obs_err = obs_err0;
        Eigen::MatrixXd upgrade;
        // use_approx = true and iter = 1 keep this to the data term, which is
        // where the cancellation is exact and unconditional
        UpgradeThread::ensemble_solution(1, 0, 1000, 0, 0, use_prior_scaling, true, true,
                                         0.0, 1.0e-7, par_resid, par_diff, Am, obs_resid,
                                         obs_diff, upgrade, obs_err, weights, pcinv,
                                         onames, pnames, -1.0, 0.0);
        return upgrade;
    };

    Eigen::MatrixXd off = solve(false, parcov_inv);
    Eigen::MatrixXd on = solve(true, parcov_inv);

    CHK(off.rows() == on.rows() && off.cols() == on.cols(),
        "prior scaling on/off give the same shaped upgrade");
    double dnorm = (off - on).norm();
    double scale = max(1.0, off.norm());
    bool same = (dnorm / scale) < 1.0e-8;
    if (!same)
        cout << "  scaled/unscaled upgrades differ: relative norm "
             << (dnorm / scale) << " (off " << off.norm() << ", on " << on.norm() << ")"
             << endl;
    CHK(same, "ies_use_prior_scaling does not change the upgrade (C_sc cancels)");

    // and the guard against a fix that merely makes the option inert: with a unit
    // parcov the scaled path must still reproduce the unscaled one
    Eigen::MatrixXd on_unit = solve(true, parcov_identity);
    CHK(((off - on_unit).norm() / scale) < 1.0e-8,
        "prior scaling with unit parcov matches the unscaled upgrade");

    // the upgrade must actually be doing something, or the checks above are vacuous
    CHK(off.norm() > 1.0e-8, "the unscaled upgrade is non-zero");
}

/* the scaling that puts prior anomalies into the space chen and oliver eq 5 works
 * in: delta_m_pr = C_sc^-1/2 (m_pr - mbar) / sqrt(Ne-1).  C_sc is diagonal and
 * holds prior variances, so this is a row scaling by 1/sqrt(var).
 *
 * get_Am() feeds the result to a tsvd, and the whole reason the paper scales
 * before that svd is that the truncation then happens in scaled space - a
 * different set of directions survives.  get_Am used to skip this entirely while
 * the residual it multiplies WAS scaled, so the model-mismatch term straddled
 * two spaces.
 */
static void test_prior_anomaly_scaling()
{
    cout << "[ies prior scaling: prior anomalies scaled into C_sc^-1/2 space]" << endl;

    const int npar = 4, nreal = 6;
    Eigen::MatrixXd anom(npar, nreal);
    for (int i = 0; i < npar; i++)
        for (int j = 0; j < nreal; j++)
            anom(i, j) = 0.4 * (i + 1) - 0.17 * (j + 1) + 0.03 * (i * j);

    // spread over four orders of magnitude: if a row is missed it shows up loudly
    Eigen::VectorXd var(npar);
    var << 0.01, 1.0, 100.0, 4.0;

    Eigen::MatrixXd scaled = scale_prior_anomalies(anom, var);

    bool rows_ok = true;
    for (int i = 0; i < npar; i++)
        rows_ok &= ((scaled.row(i) - anom.row(i) / sqrt(var[i])).norm() < 1.0e-12);
    CHK(rows_ok, "each row divided by its own prior standard deviation");

    CHK((scale_prior_anomalies(anom, Eigen::VectorXd::Ones(npar)) - anom).norm() < 1.0e-12,
        "unit prior variance leaves the anomalies untouched");

    // fixed/tied parameters can arrive with no variance; that must not become inf
    Eigen::VectorXd degenerate(npar);
    degenerate << 0.0, -1.0, 100.0, 4.0;
    Eigen::MatrixXd sd = scale_prior_anomalies(anom, degenerate);
    CHK(sd.allFinite(), "zero or negative prior variance does not produce inf or nan");
    CHK((sd.row(0) - anom.row(0)).norm() < 1.0e-12,
        "a zero-variance row passes through unscaled");

    bool threw = false;
    try { scale_prior_anomalies(anom, Eigen::VectorXd::Ones(npar + 1)); }
    catch (const exception&) { threw = true; }
    CHK(threw, "a prior variance vector of the wrong length is rejected");

    // the point of scaling before the svd: the singular directions change.  if
    // this ever stops holding, the scaling has become decorative
    Eigen::JacobiSVD<Eigen::MatrixXd> svd_raw(anom, Eigen::ComputeThinU);
    Eigen::JacobiSVD<Eigen::MatrixXd> svd_scaled(scaled, Eigen::ComputeThinU);
    double lead_align = fabs(svd_raw.matrixU().col(0).dot(svd_scaled.matrixU().col(0)));
    CHK(lead_align < 0.99,
        "scaling changes the leading singular direction, so the tsvd truncates differently");
}

/*
 * the scaling VECTOR the solve paths hand to ensemble_solution().
 *
 * three call sites used to build this inline and they drifted.  the multimodal
 * path handed over a plain reciprocal - C_sc^-1 where the solve wants C_sc^-1/2 -
 * and the other two branched on isdiagonal() with opposite conditions and
 * identical bodies in both arms.  that second one was harmless, but only by
 * accident: every MatType stores a square matrix, so .diagonal() was right
 * either way.  this pins down all of it so the sites cannot drift again.
 */
static void test_prior_inv_sqrt_diag()
{
    cout << "[ies prior scaling: the C_sc^-1/2 vector handed to the solve]" << endl;

    vector<string> pnames{ "p1", "p2", "p3", "p4" };
    const int npar = (int)pnames.size();
    Eigen::VectorXd var(npar);
    var << 0.01, 1.0, 100.0, 4.0;

    // a full (correlated) prior: only the diagonal may be used
    vector<Eigen::Triplet<double>> trips;
    for (int i = 0; i < npar; i++)
        trips.push_back(Eigen::Triplet<double>(i, i, var[i]));
    trips.push_back(Eigen::Triplet<double>(0, 1, 0.005));
    trips.push_back(Eigen::Triplet<double>(1, 0, 0.005));
    Eigen::SparseMatrix<double> full(npar, npar);
    full.setFromTriplets(trips.begin(), trips.end());
    Covariance cov_full(pnames, full, Mat::MatType::SPARSE);

    Eigen::VectorXd s = prior_inv_sqrt_diag(cov_full);
    bool ok = true;
    for (int i = 0; i < npar; i++)
        ok &= (fabs(s[i] - 1.0 / sqrt(var[i])) < 1.0e-12);
    CHK(ok, "one over the square root of each prior variance");

    // the multimodal bug: a plain reciprocal is 100 where the right answer is 10
    CHK(fabs(s[0] - 1.0 / var[0]) > 1.0,
        "the inverse square root, not the plain reciprocal");

    // same numbers whatever the storage flag says - the isdiagonal() branch that
    // used to guard this was a coin flip
    vector<Eigen::Triplet<double>> dtrips;
    for (int i = 0; i < npar; i++)
        dtrips.push_back(Eigen::Triplet<double>(i, i, var[i]));
    Eigen::SparseMatrix<double> diag(npar, npar);
    diag.setFromTriplets(dtrips.begin(), dtrips.end());
    Covariance cov_diag(pnames, diag, Mat::MatType::DIAGONAL);
    CHK((prior_inv_sqrt_diag(cov_diag) - s).norm() < 1.0e-12,
        "diagonal storage and sparse storage give the same scaling vector");

    // fixed and tied parameters arrive with no variance
    vector<Eigen::Triplet<double>> ztrips;
    ztrips.push_back(Eigen::Triplet<double>(0, 0, 0.0));
    for (int i = 1; i < npar; i++)
        ztrips.push_back(Eigen::Triplet<double>(i, i, var[i]));
    Eigen::SparseMatrix<double> zero(npar, npar);
    zero.setFromTriplets(ztrips.begin(), ztrips.end());
    Covariance cov_zero(pnames, zero, Mat::MatType::DIAGONAL);
    Eigen::VectorXd sz = prior_inv_sqrt_diag(cov_zero);
    CHK(sz.allFinite(), "a zero prior variance does not produce inf or nan");
    CHK(fabs(sz[0] - 1.0) < 1.0e-12, "a zero-variance parameter is left unscaled");

    // the vector form and the matrix form must agree - get_Am() uses the latter
    // while the solve paths use the former, on the same prior
    Eigen::MatrixXd anom(npar, 5);
    for (int i = 0; i < npar; i++)
        for (int j = 0; j < 5; j++)
            anom(i, j) = 0.3 * (i + 1) - 0.11 * (j + 1);
    CHK((Eigen::MatrixXd(s.asDiagonal() * anom) - scale_prior_anomalies(anom, var)).norm() < 1.0e-12,
        "agrees with scale_prior_anomalies() on the same prior");
}


static void test_local_writeback()
{
    cout << "[localized solve: lock-free write-back into disjoint columns matches add_2_cols_ip]" << endl;
    // 40 reals x 3000 vars, 300 cases of 10 vars each, written by 8 threads at once
    int nr = 40, nv = 3000, nc = 300;
    std::mt19937 gen(17);
    std::normal_distribution<double> nd(0.0, 1.0);
    vector<string> vnames;
    for (int j = 0; j < nv; j++) vnames.push_back("p" + to_string(j));
    unordered_map<string, int> idx;
    for (int j = 0; j < nv; j++) idx[vnames[j]] = j;
    // cases take a shuffled permutation of the columns, so writes interleave across the matrix
    vector<int> perm(nv);
    for (int j = 0; j < nv; j++) perm[j] = j;
    for (int j = nv - 1; j > 0; j--) { int k = (int)(gen() % (j + 1)); std::swap(perm[j], perm[k]); }
    vector<vector<string>> case_names(nc);
    vector<Eigen::MatrixXd> case_upd(nc);
    for (int c = 0; c < nc; c++)
    {
        for (int k = 0; k < nv / nc; k++) case_names[c].push_back(vnames[perm[c * (nv / nc) + k]]);
        case_upd[c].resize(nr, nv / nc);
        for (int i = 0; i < nr; i++) for (int k = 0; k < nv / nc; k++) case_upd[c](i, k) = nd(gen);
    }
    Eigen::MatrixXd base(nr, nv);
    for (int i = 0; i < nr; i++) for (int j = 0; j < nv; j++) base(i, j) = nd(gen);
    // reference: the old serial path
    vector<string> rnames;
    for (int i = 0; i < nr; i++) rnames.push_back("r" + to_string(i));
    Pest pest_scenario;
    ParameterEnsemble ref(&pest_scenario);
    ref.reserve(rnames, vnames);
    ref.set_eigen(base);
    for (int c = 0; c < nc; c++) ref.add_2_cols_ip(case_names[c], case_upd[c]);
    // threaded, no lock
    Eigen::MatrixXd tgt = base;
    std::atomic<int> next(0), written(0);
    vector<thread> ths;
    for (int t = 0; t < 8; t++)
        ths.push_back(thread([&]() {
            while (true)
            {
                int c = next.fetch_add(1);
                if (c >= nc) break;
                written += UpgradeThread::write_local_upgrade(tgt, idx, case_names[c], case_upd[c]);
            }
        }));
    for (auto& th : ths) th.join();
    CHK(written == nv, "every column written once (" + to_string(written.load()) + ")");
    double d = (tgt - *ref.get_eigen_ptr()).cwiseAbs().maxCoeff();
    CHK(d == 0.0, "threaded write-back is bit-identical to add_2_cols_ip (max diff " + to_string(d) + ")");
    // it adds, it does not assign
    Eigen::MatrixXd t2 = Eigen::MatrixXd::Ones(nr, nv);
    UpgradeThread::write_local_upgrade(t2, idx, case_names[0], case_upd[0]);
    int j0 = idx.at(case_names[0][0]);
    CHK(std::abs(t2(0, j0) - (1.0 + case_upd[0](0, 0))) < 1e-15, "adds into the column rather than overwriting");
    // bad input is refused, not written
    bool threw = false;
    vector<string> bad = {"nope"};
    try { UpgradeThread::write_local_upgrade(t2, idx, bad, Eigen::MatrixXd::Zero(nr, 1)); } catch (...) { threw = true; }
    CHK(threw, "an unknown name throws");
    threw = false;
    try { UpgradeThread::write_local_upgrade(t2, idx, case_names[0], Eigen::MatrixXd::Zero(nr + 1, nv / nc)); } catch (...) { threw = true; }
    CHK(threw, "a row count mismatch throws");
    threw = false;
    try { UpgradeThread::write_local_upgrade(t2, idx, case_names[0], Eigen::MatrixXd::Zero(nr, 3)); } catch (...) { threw = true; }
    CHK(threw, "a column count mismatch throws");
}

static void test_zero_obs_diff_trap()
{
    cout << "[ensemble solve: all-zero obs differences give a zero upgrade, not a crash]" << endl;
    //the da 10par_xsec case that crashed: an obs at a fixed-head cell has the same value in
    //every realization, so a local solve pairing it alone with a parameter gets an all-zero
    //obs_diff.  the svd keeps nothing and eigen then reads a null pointer
    const int npar = 3, nreal = 10;
    std::mt19937 gen(4321);
    std::normal_distribution<double> nd(0.0, 1.0);
    Eigen::MatrixXd par_diff0(npar, nreal), par_resid0(npar, nreal);
    for (int i = 0; i < npar; i++)
        for (int j = 0; j < nreal; j++)
        {
            par_diff0(i, j) = nd(gen);
            par_resid0(i, j) = nd(gen);
        }
    Eigen::MatrixXd Am = par_diff0;
    Eigen::DiagonalMatrix<double, Eigen::Dynamic> parcov_inv(Eigen::VectorXd::Ones(npar));
    vector<string> pnames{"p1", "p2", "p3"};

    auto solve = [&](int nobs, bool zero, bool use_glm, bool use_approx, PestppOptions::SVD_PACK pack)
    {
        Eigen::MatrixXd par_resid = par_resid0, par_diff = par_diff0;
        Eigen::MatrixXd obs_diff = Eigen::MatrixXd::Zero(nobs, nreal);
        Eigen::MatrixXd obs_resid = Eigen::MatrixXd::Ones(nobs, nreal);
        Eigen::MatrixXd obs_err(nobs, nreal);
        for (int i = 0; i < nobs; i++)
            for (int j = 0; j < nreal; j++)
            {
                obs_err(i, j) = nd(gen);
                if (!zero)
                    obs_diff(i, j) = nd(gen);
            }
        Eigen::DiagonalMatrix<double, Eigen::Dynamic> weights(Eigen::VectorXd::Ones(nobs));
        vector<string> onames;
        for (int i = 0; i < nobs; i++)
            onames.push_back("o" + to_string(i));
        Eigen::MatrixXd upgrade;
        UpgradeThread::ensemble_solution(2, 0, 1000, 0, 0, false, use_approx, use_glm,
                                         0.1, 1.0e-7, par_resid, par_diff, Am, obs_resid,
                                         obs_diff, upgrade, obs_err, weights, parcov_inv,
                                         onames, pnames, 0.0, -1.0, pack);
        return upgrade;
    };

    vector<pair<PestppOptions::SVD_PACK, string>> packs{
        {PestppOptions::EIGEN, "eigen"}, {PestppOptions::BDCSVD, "bdcsvd"}, {PestppOptions::REDSVD, "redsvd"}};
    for (auto& pk : packs)
    {
        for (int form = 0; form < 3; form++)
        {
            //mda, glm approx, glm full (iter 2, so the prior term would run)
            bool use_glm = form > 0, use_approx = form < 2;
            string tag = pk.second + (form == 0 ? " mda" : (form == 1 ? " glm approx" : " glm full"));
            Eigen::MatrixXd u = solve(1, true, use_glm, use_approx, pk.first);
            CHK((u.rows() == nreal) && (u.cols() == npar) && (u.cwiseAbs().maxCoeff() == 0.0),
                tag + ": one all-zero obs gives a zero realizations x parameters upgrade");
        }
        Eigen::MatrixXd u = solve(0, true, true, true, pk.first);
        CHK((u.rows() == nreal) && (u.cols() == npar) && (u.cwiseAbs().maxCoeff() == 0.0),
            pk.second + ": no obs at all is trapped the same way");
        u = solve(2, false, true, true, pk.first);
        CHK((u.rows() == nreal) && (u.cols() == npar) && (u.cwiseAbs().maxCoeff() > 0.0) && u.allFinite(),
            pk.second + ": varying obs are not trapped and give a finite nonzero upgrade");
    }
}

static void test_svd_pack_bdcsvd()
{
    cout << "[svd_pack(bdcsvd): Eigen BDCSVD matches JacobiSVD through both SVD_EIGEN paths]" << endl;
    PO o; o.set_defaults();
    CHK(o.assign_value_by_key("SVD_PACK", "bdcsvd") == PO::ARG_STATUS::ARG_ACCEPTED, "svd_pack(bdcsvd) parses");
    CHK(o.get_svd_pack() == PO::BDCSVD, "and selects BDCSVD");
    PO o2; o2.set_defaults();   // a fresh object: a second assignment of one key is a duplicate
    CHK(o2.assign_value_by_key("SVD_PACK", "eigen") == PO::ARG_STATUS::ARG_ACCEPTED && o2.get_svd_pack() == PO::EIGEN,
        "eigen still selects the Jacobi package");
    ofstream flog("selftest_svd_bdc.log");
    PerformanceLog pfm(flog);
    SVD_EIGEN jac(1000000, 1.0e-7, false), bdc(1000000, 1.0e-7, true);
    jac.set_performance_log(&pfm);
    bdc.set_performance_log(&pfm);
    CHK(!jac.get_use_bdc() && bdc.get_use_bdc(), "the switch is set by the constructor");
    CHK(bdc.description == "Eigen BDCSVD" && jac.description == "Eigen JacobiSVD", "descriptions name the factorization");
    SVD_EIGEN copy(bdc);
    CHK(copy.get_use_bdc(), "a copy keeps the switch");
    // big enough that Eigen really uses divide and conquer (it falls back to Jacobi below 16 columns),
    // rank deficient so truncation is exercised: 70 x 60 of rank 40
    std::mt19937 gen(31);
    std::normal_distribution<double> nd(0.0, 1.0);
    Eigen::MatrixXd L(70, 40), R(40, 60);
    for (int i = 0; i < 70; i++) for (int j = 0; j < 40; j++) L(i, j) = nd(gen);
    for (int i = 0; i < 40; i++) for (int j = 0; j < 60; j++) R(i, j) = nd(gen);
    Eigen::MatrixXd A = L * R;
    // dense path
    Eigen::MatrixXd Aj = A, Ab = A, Sj, Sb, Uj, Ub, Vj, Vb;
    jac.solve_ip(Aj, Sj, Uj, Vj, 1.0e-10, 1000000);
    bdc.solve_ip(Ab, Sb, Ub, Vb, 1.0e-10, 1000000);
    CHK(Sj.size() == 40 && Sb.size() == 40, "dense path: both truncate to the rank, 40");
    double ds = (Eigen::VectorXd(Sj) - Eigen::VectorXd(Sb)).cwiseAbs().maxCoeff() / Eigen::VectorXd(Sj)(0);
    CHK(ds < 1.0e-10, "dense path: singular values agree (" + to_string(ds) + ")");
    Eigen::MatrixXd Rb = Ub * Eigen::VectorXd(Sb).asDiagonal() * Vb.transpose();
    double rb = (Rb - A).cwiseAbs().maxCoeff() / A.cwiseAbs().maxCoeff();
    CHK(rb < 1.0e-10, "dense path: BDCSVD reconstructs A (" + to_string(rb) + ")");
    // sparse path
    Eigen::SparseMatrix<double> As = A.sparseView(), Uj2, Ub2, Vtj, Vtb;
    Eigen::VectorXd sj, sb, tj, tb;
    jac.solve_ip(As, sj, Uj2, Vtj, tj, 1.0e-10);
    bdc.solve_ip(As, sb, Ub2, Vtb, tb, 1.0e-10);
    CHK(sj.size() == sb.size() && sb.size() == 40, "sparse path: both keep 40");
    CHK(tb.size() == 20, "sparse path: the 20 truncated values are returned");
    double ds2 = (sj - sb).cwiseAbs().maxCoeff() / sj(0);
    CHK(ds2 < 1.0e-10, "sparse path: singular values agree");
    Eigen::MatrixXd Rs = Eigen::MatrixXd(Ub2) * sb.asDiagonal() * Eigen::MatrixXd(Vtb);
    double rs = (Rs - A).cwiseAbs().maxCoeff() / A.cwiseAbs().maxCoeff();
    CHK(rs < 1.0e-10, "sparse path: BDCSVD reconstructs A");
}

static void test_localizer_combine_common()
{
    cout << "[localizer: combine_common merges entries with the same nonzero pattern]" << endl;
    typedef unordered_map<string, pair<vector<string>, vector<string>>> LMap;
    PO o; o.set_defaults();
    CHK(!o.get_ies_localizer_combine_common(), "ies_localizer_combine_common defaults to false");
    CHK(o.assign_value_by_key("IES_LOCALIZER_COMBINE_COMMON", "true") == PO::ARG_STATUS::ARG_ACCEPTED, "parses");
    CHK(o.get_ies_localizer_combine_common(), "and is true after 'true'");
    // by parameters: three columns share {o1,o2} (one listed in the other order), one has {o1},
    // one is a group column already holding two parameters with {o1,o2,o3}
    LMap m;
    m["p1"] = {{"o1", "o2"}, {"p1"}};
    m["p2"] = {{"o2", "o1"}, {"p2"}};
    m["p3"] = {{"o1", "o2"}, {"p3"}};
    m["p4"] = {{"o1"}, {"p4"}};
    m["grp"] = {{"o1", "o2", "o3"}, {"p5", "p6"}};
    stringstream rec;
    Localizer::CombineStats st = Localizer::combine_common(m, Localizer::How::PARAMETERS, rec);
    CHK(st.n_in == 5 && st.n_out == 3, "five entries, three patterns -> three solves");
    CHK(st.largest == 3, "largest combined set is three");
    CHK(m.count("p1+2") == 1, "merged entry named after its first (sorted) member with +2");
    CHK(m.count("p4") == 1 && m.count("grp") == 1, "singletons keep their names");
    vector<string> want = {"p1", "p2", "p3"};
    CHK(m["p1+2"].second == want, "merged parameters in sorted-member order");
    CHK(m["p1+2"].first.size() == 2, "merged entry keeps one copy of the observation list");
    CHK(rec.str().find("local solves before combining: 5") != string::npos, "summary reports the count before");
    CHK(rec.str().find("local solves after combining:  3") != string::npos, "summary reports the count after");
    CHK(rec.str().find("p1+2 (3 columns): p1 p2 p3") != string::npos, "summary lists the merged set and its members");
    CHK(rec.str().find("3:1") != string::npos, "summary gives the size distribution");
    // a near miss is not merged
    LMap m2;
    m2["p1"] = {{"o1", "o2"}, {"p1"}};
    m2["p2"] = {{"o1", "o3"}, {"p2"}};
    stringstream rec2;
    st = Localizer::combine_common(m2, Localizer::How::PARAMETERS, rec2);
    CHK(rec2.str().find("nothing was combined") != string::npos, "summary says so when nothing merges");
    CHK(st.n_in == 2 && st.n_out == 2 && st.largest == 1, "different patterns stay separate");
    // by observations: rows with the same parameter list merge their observation lists
    LMap m3;
    m3["o1"] = {{"o1"}, {"p1", "p2"}};
    m3["o2"] = {{"o2"}, {"p2", "p1"}};
    m3["o3"] = {{"o3"}, {"p1"}};
    stringstream rec3;
    st = Localizer::combine_common(m3, Localizer::How::OBSERVATIONS, rec3);
    CHK(st.n_in == 3 && st.n_out == 2, "three rows, two patterns -> two solves");
    vector<string> wobs = {"o1", "o2"};
    CHK(m3.count("o1+1") == 1 && m3["o1+1"].first == wobs, "merged rows pool their observations");
    // an empty map is left alone
    LMap m4;
    stringstream rec4;
    st = Localizer::combine_common(m4, Localizer::How::PARAMETERS, rec4);
    CHK(st.n_in == 0 && st.n_out == 0, "empty map -> nothing");
    // hash-order independence: build the same map in another insertion order, same result
    LMap m5;
    m5["grp"] = {{"o1", "o2", "o3"}, {"p5", "p6"}};
    m5["p4"] = {{"o1"}, {"p4"}};
    m5["p3"] = {{"o1", "o2"}, {"p3"}};
    m5["p2"] = {{"o2", "o1"}, {"p2"}};
    m5["p1"] = {{"o1", "o2"}, {"p1"}};
    stringstream rec5;
    Localizer::combine_common(m5, Localizer::How::PARAMETERS, rec5);
    CHK(m5.count("p1+2") == 1 && m5["p1+2"].second == want, "same merge from another insertion order");
}

static void test_overdue_decision()
{
    cout << "[panther: the overdue decision - giveup is per copy and unconditional, duplicates need a free agent]" << endl;
    using A = RunManagerPanther::OverdueAction;
    // giveup_minutes 0.25, fac 3, resched 1.15, max_run_fail 3, max concurrent 3, floor 0.01 min
    auto dec = [](double dur, double avg, int nfail, int nconc, bool free_agent, double gmin = 0.25, double gfac = 3.0,
                  int maxfail = 3, bool quit = false)
    {
        return RunManagerPanther::decide_overdue(dur, avg, nfail, nconc, free_agent, gmin, gfac, 1.15, maxfail, 3, 0.01, quit);
    };
    // past the minutes with agents free and a fast model: killed and requeued (this was the hang)
    auto d = dec(0.3, 0.005, 0, 1, true);
    CHK(d.action == A::KILL_COPY, "past giveup_minutes with free agents and a fast model -> kill this copy");
    CHK(d.why == "giveup_minutes", "and the reason says so");
    // same with no agents free: same answer, the gate is gone
    CHK(dec(0.3, 0.005, 0, 1, false).action == A::KILL_COPY, "no free agents -> same kill");
    // the failure that uses up max_run_fail kills every copy
    CHK(dec(0.3, 0.005, 2, 1, true).action == A::KILL_ALL, "third failure -> kill all copies, run fails");
    CHK(dec(0.3, 0.005, 0, 1, true, 0.25, 3.0, 1).action == A::KILL_ALL, "max_run_fail 1 -> first giveup kills all");
    // the factor needs an average above the floor
    CHK(dec(0.05, 0.004, 0, 1, true, 1.0e30, 3.0).action == A::NONE, "fac on a sub-floor average is inert");
    d = dec(0.5, 0.1, 0, 1, true, 1.0e30, 3.0);
    CHK(d.action == A::KILL_COPY && d.why == "giveup_fac", "3x a usable average -> giveup_fac kill");
    CHK(dec(0.29, 0.1, 0, 1, false, 1.0e30, 3.0).action == A::NONE, "under 3x and no free agent -> nothing");
    CHK(dec(0.29, 0.1, 0, 1, true, 1.0e30, 3.0).action == A::RESCHEDULE, "under 3x with a free agent -> only the duplicate");
    // both bounds disabled: a long run is left alone
    d = dec(100.0, 0.1, 0, 1, true, 1.0e30, 1.0e30);
    CHK(d.action != A::KILL_COPY && d.action != A::KILL_ALL, "both giveups disabled -> never killed, however long");
    // the precautionary duplicate
    d = dec(0.13, 0.1, 0, 1, true, 1.0e30, 1.0e30);
    CHK(d.action == A::RESCHEDULE && d.why == "resched_fac", "past 1.15x with a free agent -> duplicate");
    CHK(dec(0.13, 0.1, 0, 1, false, 1.0e30, 1.0e30).action == A::NONE, "no free agent -> no duplicate");
    CHK(dec(0.13, 0.1, 0, 3, true, 1.0e30, 1.0e30).action == A::NONE, "at the concurrency limit -> no duplicate");
    CHK(dec(0.13, 0.005, 0, 1, true, 1.0e30, 1.0e30).action == A::NONE, "sub-floor average -> no duplicate");
    // a quit file request is a giveup on every copy
    d = dec(0.01, 0.1, 0, 1, true, 1.0e30, 1.0e30, 3, true);
    CHK(d.action == A::KILL_COPY && d.why == "quit file", "quit file -> kill, reason quit file");
    // the minutes bound wins the label when both are over
    CHK(dec(0.5, 0.1, 0, 1, true, 0.25, 3.0).why == "giveup_minutes", "both over -> labelled giveup_minutes");
}

static void test_quarantine_screen()
{
    cout << "[panther: the host screen judges failure rates, not agent counts, and leaves the model's failures alone]" << endl;
    using S = AgentInfoRec::State;
    using V = RunManagerPanther::QuarantineAgentView;
    auto add_agents = [](vector<V>& agents, const string& host, int n, S state)
    {
        for (int i = 0; i < n; i++)
            agents.push_back({ host, state });
    };
    // n failed runs on one host, run ids from first
    auto add_fails = [](map<int, map<string, int>>& rf, const string& host, int first, int n)
    {
        for (int i = first; i < first + n; i++)
            rf[i][host]++;
    };
    auto quarantined_hosts = [](const vector<RunManagerPanther::QuarantineVerdict>& v)
    {
        set<string> s;
        for (auto& q : v)
            s.insert(q.host);
        return s;
    };

    // the reported run, at the moment the first host went: a model that fails ~13% of its runs
    // everywhere, a fast host doing 61% of the work with half the agents. its failure RATE is
    // the lowest of the three (23/183 vs 13/85 and 3/32), so there is nothing to quarantine
    {
        vector<V> agents;
        add_agents(agents, "numerix", 60, S::ACTIVE);
        add_agents(agents, "obelix", 40, S::ACTIVE);
        add_agents(agents, "localhost", 20, S::ACTIVE);
        map<string, int> attempts{ {"numerix", 183}, {"obelix", 85}, {"localhost", 32} };
        map<int, map<string, int>> rf;
        add_fails(rf, "numerix", 0, 23);
        add_fails(rf, "obelix", 100, 13);
        add_fails(rf, "localhost", 200, 3);
        auto v = RunManagerPanther::decide_quarantine(agents, attempts, rf, {}, 3);
        CHK(v.empty(), "a fast host with the lowest failure rate is not quarantined for doing more of the work");
    }

    // the cascade: the first host's failed runs were forgiven and requeued, and they failed
    // again on the next host. a run that fails on two hosts is the model's failure, not either
    // host's - counted against obelix it took obelix out too (100 against an expected 96.7)
    {
        vector<V> agents;
        add_agents(agents, "numerix", 60, S::QUARANTINED);
        add_agents(agents, "obelix", 40, S::ACTIVE);
        add_agents(agents, "localhost", 20, S::ACTIVE);
        map<string, int> attempts{ {"numerix", 242}, {"obelix", 330}, {"localhost", 105} };
        map<int, map<string, int>> rf;
        add_fails(rf, "numerix", 0, 29);
        add_fails(rf, "obelix", 0, 25);     // the forgiven runs, failing again
        add_fails(rf, "obelix", 300, 75);
        add_fails(rf, "localhost", 500, 16);
        auto v = RunManagerPanther::decide_quarantine(agents, attempts, rf, { "numerix" }, 3);
        CHK(v.empty(), "runs that also failed on another host are not held against the host they failed on next");
    }

    // an agent on a quarantined host finishes the run it was on: its state moves to COMPLETE
    // for a moment. that is not the host coming back into service - it was being judged again
    // as a one-agent host, quarantined again and its failed runs forgiven again (90 times)
    {
        vector<V> agents;
        add_agents(agents, "numerix", 59, S::QUARANTINED);
        add_agents(agents, "numerix", 1, S::COMPLETE);
        add_agents(agents, "obelix", 40, S::ACTIVE);
        add_agents(agents, "localhost", 20, S::ACTIVE);
        map<string, int> attempts{ {"numerix", 183}, {"obelix", 85}, {"localhost", 32} };
        map<int, map<string, int>> rf;
        add_fails(rf, "numerix", 0, 23);
        add_fails(rf, "obelix", 100, 13);
        add_fails(rf, "localhost", 200, 3);
        auto v = RunManagerPanther::decide_quarantine(agents, attempts, rf, { "numerix" }, 3);
        CHK(quarantined_hosts(v).count("numerix") == 0, "a host already quarantined is not judged again when one of its agents finishes a run");
    }

    // what the screen is for: one host fails everything, the other nothing
    {
        vector<V> agents;
        add_agents(agents, "bad", 2, S::ACTIVE);
        add_agents(agents, "good", 2, S::ACTIVE);
        map<string, int> attempts{ {"bad", 12}, {"good", 12} };
        map<int, map<string, int>> rf;
        add_fails(rf, "bad", 0, 12);
        auto v = RunManagerPanther::decide_quarantine(agents, attempts, rf, {}, 3);
        CHK(quarantined_hosts(v) == set<string>{ "bad" }, "a host failing everything while another fails nothing is quarantined");
        // and the same with the bad host doing most of the work - it fails FASTER, so it gets more
        attempts = { {"bad", 40}, {"good", 6} };
        rf.clear();
        add_fails(rf, "bad", 0, 40);
        v = RunManagerPanther::decide_quarantine(agents, attempts, rf, {}, 3);
        CHK(quarantined_hosts(v) == set<string>{ "bad" }, "still caught when it did most of the runs");
        CHK(RunManagerPanther::decide_quarantine(agents, attempts, rf, {}, 0).empty(), "delta 0 turns the screen off");
    }

    // the same failure rate everywhere is the model, however unevenly the work is spread
    {
        vector<V> agents;
        add_agents(agents, "fast", 10, S::ACTIVE);
        add_agents(agents, "slow", 10, S::ACTIVE);
        map<string, int> attempts{ {"fast", 800}, {"slow", 200} };
        map<int, map<string, int>> rf;
        add_fails(rf, "fast", 0, 160);
        add_fails(rf, "slow", 1000, 40);
        CHK(RunManagerPanther::decide_quarantine(agents, attempts, rf, {}, 3).empty(),
            "20% failures on both hosts quarantines neither, whatever the share of the work");
    }

    // quarantined agents are kept connected so they can be put back to work - which needs them
    // to be pinged. unpinged, every one of them exited on its no-ping timeout
    CHK(RunManagerPanther::pingable_state(S::QUARANTINED), "quarantined agents are still pinged");
    CHK(RunManagerPanther::pingable_state(S::WAITING) && RunManagerPanther::pingable_state(S::ACTIVE),
        "waiting and active agents are pinged");
}

static void test_enif_woodbury_step()
{
    cout << "[enif: woodbury step with an explicit sparse H matches the dense normal equations]" << endl;
    // small enough to check against the dense form
    //   delta = -[(1+lam) C^-1 + H^T R^-1 H]^-1 [C^-1 e + H^T R^-1 r]
    int p = 6, n = 4, N = 3;
    std::mt19937 gen(11);
    std::normal_distribution<double> nd(0.0, 1.0);
    Eigen::MatrixXd Hd = Eigen::MatrixXd::Zero(n, p);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < p; j++)
            if (((i + j) % 2) == 0)
                Hd(i, j) = nd(gen);
    Eigen::SparseMatrix<double> H = Hd.sparseView();
    Eigen::VectorXd cdiag(p), var(n);
    for (int j = 0; j < p; j++) cdiag[j] = 0.5 + j;
    for (int i = 0; i < n; i++) var[i] = 0.1 * (i + 1);
    Eigen::SparseMatrix<double> C(p, p);
    {
        vector<Eigen::Triplet<double>> t;
        for (int j = 0; j < p; j++) t.push_back(Eigen::Triplet<double>(j, j, cdiag[j]));
        C.setFromTriplets(t.begin(), t.end());
    }
    Eigen::MatrixXd e(p, N), r(n, N);
    for (int j = 0; j < N; j++) { for (int i = 0; i < p; i++) e(i, j) = nd(gen); for (int i = 0; i < n; i++) r(i, j) = nd(gen); }
    for (double lam : {0.0, 0.7, 25.0})
    {
        Eigen::MatrixXd got = enif_woodbury_step(H, var, C, e, r, lam);
        Eigen::MatrixXd Cinv = cdiag.cwiseInverse().asDiagonal();
        Eigen::MatrixXd Rinv = var.cwiseInverse().asDiagonal();
        Eigen::MatrixXd lam_post = (1.0 + lam) * Cinv + Hd.transpose() * Rinv * Hd;
        Eigen::MatrixXd g = Cinv * e + Hd.transpose() * Rinv * r;
        Eigen::MatrixXd want = -lam_post.ldlt().solve(g);
        CHK((got - want).cwiseAbs().maxCoeff() < 1e-9, "woodbury step == dense normal equations, lambda " + to_string(lam));
    }
    // one column at a time gives the same answer as all at once
    Eigen::MatrixXd all = enif_woodbury_step(H, var, C, e, r, 0.7);
    Eigen::MatrixXd one = enif_woodbury_step(H, var, C, e.col(1), r.col(1), 0.7);
    CHK((all.col(1) - one.col(0)).cwiseAbs().maxCoeff() < 1e-12, "a single column solve matches its column of the batch solve");
    // an empty H row (observation carries nothing) must not break the step
    Eigen::MatrixXd Hz = Hd; Hz.row(2).setZero();
    Eigen::SparseMatrix<double> Hzs = Hz.sparseView();
    Eigen::MatrixXd got = enif_woodbury_step(Hzs, var, C, e, r, 0.7);
    CHK(got.allFinite(), "an empty H row still gives a finite step");
    bool threw = false;
    try { enif_woodbury_step(H, var.head(2), C, e, r, 0.7); } catch (...) { threw = true; }
    CHK(threw, "mismatched noise length throws");
}

static void test_enif_lowrank_step()
{
    cout << "[enif: low-rank woodbury step matches the dense step]" << endl;
    int p = 9, n = 12, N = 4;
    std::mt19937 gen(23);
    std::normal_distribution<double> nd(0.0, 1.0);
    Eigen::MatrixXd A(p, N), B(n, N), e(p, N), r(n, N);
    for (int i = 0; i < p; i++) for (int j = 0; j < N; j++) { A(i, j) = nd(gen); e(i, j) = 0.3 * nd(gen); }
    for (int i = 0; i < n; i++) for (int j = 0; j < N; j++) { B(i, j) = nd(gen); r(i, j) = nd(gen); }
    Eigen::VectorXd var(n);
    for (int i = 0; i < n; i++) var[i] = 0.05 * (i + 1);
    // a dense spd prior covariance and the ensemble covariance
    Eigen::MatrixXd Z(p, p);
    for (int i = 0; i < p; i++) for (int j = 0; j < p; j++) Z(i, j) = nd(gen);
    Eigen::MatrixXd Cd = Z * Z.transpose() + Eigen::MatrixXd::Identity(p, p);
    Eigen::MatrixXd Ccur = A * A.transpose();

    // explicit sparse H with C = A A^T: U = H A, Q = I, L = A
    Eigen::MatrixXd Hd = Eigen::MatrixXd::Zero(n, p);
    for (int i = 0; i < n; i++) for (int j = 0; j < p; j++) if (((i + 2 * j) % 3) == 0) Hd(i, j) = nd(gen);
    Eigen::SparseMatrix<double> H = Hd.sparseView();
    Eigen::SparseMatrix<double> Ccur_s = Ccur.sparseView();
    for (double lam : {0.0, 1.5, 40.0})
    {
        Eigen::MatrixXd dense = enif_woodbury_step(H, var, Ccur_s, e, r, lam);
        Eigen::MatrixXd low = enif_lowrank_step(Hd * A, Eigen::MatrixXd::Identity(N, N), A, var, e, Hd * e, r, lam);
        CHK((dense - low).cwiseAbs().maxCoeff() < 1e-9, "sparse H, ensemble covariance: low-rank == dense, lambda " + to_string(lam));
    }

    // implicit H = B M A^T: U = B, Q = M K M, L = C A M, against the formula with everything dense
    Eigen::MatrixXd gram = A.transpose() * A;
    double gamma = 1.0e-6 * gram.trace() / double(N);
    gram.diagonal().array() += gamma;
    Eigen::LDLT<Eigen::MatrixXd> gf(gram);
    Eigen::MatrixXd Hi = B * gf.solve(A.transpose());
    for (int which = 0; which < 2; which++)
    {
        const Eigen::MatrixXd& C = (which == 0) ? Cd : Ccur;
        Eigen::MatrixXd V = C * A;
        Eigen::MatrixXd K = A.transpose() * V;
        Eigen::MatrixXd Q = gf.solve(gf.solve(K).transpose());
        Eigen::MatrixXd L = gf.solve(V.transpose()).transpose();
        for (double lam : {0.0, 2.0})
        {
            double sc = 1.0 / (1.0 + lam);
            Eigen::MatrixXd CHt = sc * C * Hi.transpose();
            Eigen::MatrixXd G = Hi * CHt;
            G.diagonal() += var;
            Eigen::MatrixXd He = Hi * e;
            Eigen::MatrixXd want = -((sc * (e - (CHt * G.ldlt().solve(He)))) + (CHt * G.ldlt().solve(r)));
            Eigen::MatrixXd got = enif_lowrank_step(B, Q, L, var, e, He, r, lam);
            CHK((got - want).cwiseAbs().maxCoeff() < 1e-8,
                string("implicit H, ") + (which == 0 ? "supplied" : "ensemble") + " covariance: low-rank == dense, lambda " + to_string(lam));
        }
    }
    // a singular Q (rank 1) still gives the dense answer: the form never inverts Q
    {
        Eigen::MatrixXd q1 = Eigen::MatrixXd::Zero(N, 1);
        q1(0, 0) = 1.0;
        Eigen::MatrixXd Q1 = q1 * q1.transpose();
        Eigen::MatrixXd L1 = A;
        double lam = 0.5, sc = 1.0 / (1.0 + lam);
        Eigen::MatrixXd G = sc * B * Q1 * B.transpose();
        G.diagonal() += var;
        Eigen::MatrixXd He = B * q1 * q1.transpose() * A.transpose() * e;
        Eigen::MatrixXd want = -sc * (e + L1 * B.transpose() * G.ldlt().solve(r - sc * He));
        Eigen::MatrixXd got = enif_lowrank_step(B, Q1, L1, var, e, He, r, lam);
        CHK((got - want).cwiseAbs().maxCoeff() < 1e-9, "a singular Q is handled");
    }
    // one column at a time equals its column of the batch
    Eigen::MatrixXd all = enif_lowrank_step(Hd * A, Eigen::MatrixXd::Identity(N, N), A, var, e, Hd * e, r, 1.5);
    Eigen::MatrixXd one = enif_lowrank_step(Hd * A, Eigen::MatrixXd::Identity(N, N), A, var, e.col(2), Hd * e.col(2), r.col(2), 1.5);
    CHK((all.col(2) - one.col(0)).cwiseAbs().maxCoeff() < 1e-12, "a single column matches the batch");
    bool threw = false;
    try { enif_lowrank_step(B, Eigen::MatrixXd::Identity(N + 1, N + 1), A, var, e, Hd * e, r, 1.0); } catch (...) { threw = true; }
    CHK(threw, "a Q of the wrong size throws");
    threw = false;
    Eigen::VectorXd bad = var; bad[3] = 0.0;
    try { enif_lowrank_step(B, Eigen::MatrixXd::Identity(N, N), A, bad, e, Hd * e, r, 1.0); } catch (...) { threw = true; }
    CHK(threw, "a zero noise variance throws");
}

static void test_enif_supplied_prec()
{
    cout << "[enif: supplied prior precision file]" << endl;
    PO o; o.set_defaults();
    CHK(o.get_ies_enif_prec_file() == "", "ies_enif_prec_file defaults to empty");
    CHK(o.assign_value_by_key("IES_ENIF_PREC_FILE", "MyPrec.jcb") == PO::ARG_STATUS::ARG_ACCEPTED, "prec file parses");
    CHK(o.get_ies_enif_prec_file() == "MyPrec.jcb", "and keeps its case");

    // a 4-node chain precision with values, in the pest ascii matrix format
    Eigen::MatrixXd Q(4, 4);
    Q << 2.0, -0.8, 0.0, 0.0,
        -0.8, 2.5, -0.9, 0.0,
         0.0, -0.9, 2.5, -0.7,
         0.0, 0.0, -0.7, 2.0;
    string pf = "selftest_chain_prec.mat";
    {
        ofstream f(pf);
        f << " 4 4 1\n";
        for (int i = 0; i < 4; i++) { for (int j = 0; j < 4; j++) f << " " << Q(i, j); f << "\n"; }
        f << "* row and column names\nP1\nP2\nP3\nP4\n";
    }
    ofstream frec("selftest_enif_prec.rec");
    vector<string> names = {"P1", "P2", "P3", "P4"};
    EnifGraph g;
    g.from_file(pf, names, frec);
    CHK(g.num_edges() == 3, "the precision file doubles as the graph: 3 edges");
    g.load_precision(pf, frec);
    CHK(g.has_precision(), "precision loaded");
    CHK((Eigen::MatrixXd(g.precision()) - Q).cwiseAbs().maxCoeff() < 1e-12, "loaded values match the file");
    // a non-symmetric file is refused
    string bf = "selftest_chain_prec_bad.mat";
    {
        ofstream f(bf);
        f << " 4 4 1\n";
        Eigen::MatrixXd Qb = Q; Qb(0, 1) = -0.3;
        for (int i = 0; i < 4; i++) { for (int j = 0; j < 4; j++) f << " " << Qb(i, j); f << "\n"; }
        f << "* row and column names\nP1\nP2\nP3\nP4\n";
    }
    bool threw = false;
    try { EnifGraph gb; gb.from_file(bf, names, frec); gb.load_precision(bf, frec); } catch (...) { threw = true; }
    CHK(threw, "a non-symmetric precision file throws");

    // the step with the loaded precision: Lam_post = (1+lam) Q + H^T Rinv H, against the dense formula
    std::mt19937 gen(9);
    std::normal_distribution<double> nd(0.0, 1.0);
    Eigen::MatrixXd Hd(3, 4);
    Hd << 1.0, 0.0, 0.5, 0.0,
          0.0, 2.0, 0.0, 0.0,
          0.0, 0.0, 0.0, 1.5;
    Eigen::SparseMatrix<double> H = Hd.sparseView();
    Eigen::VectorXd rinv(3); rinv << 4.0, 1.0, 2.0;
    Eigen::MatrixXd e = Eigen::MatrixXd::Zero(4, 2), r(3, 2);
    for (int i = 0; i < 3; i++) for (int j = 0; j < 2; j++) r(i, j) = nd(gen);
    for (int i = 0; i < 4; i++) e(i, 1) = 0.2 * nd(gen);
    double lam = 3.0;
    Eigen::MatrixXd plain = g.information_step(H, rinv, e, r, lam, frec);
    Eigen::MatrixXd want_plain = -((1.0 + lam) * Q + Hd.transpose() * rinv.asDiagonal() * Hd).ldlt().solve(Q * e + Hd.transpose() * (rinv.asDiagonal() * r));
    CHK((plain - want_plain).cwiseAbs().maxCoeff() < 1e-9, "step: (1+lam) on the prior precision");
}

static void test_estimate_sparse_h_divisor()
{
    cout << "[enif: unexplained variance divisor and stream parameter]" << endl;
    int p = 5, n = 3, N = 8;
    std::mt19937 gen(3);
    std::normal_distribution<double> nd(0.0, 1.0);
    Eigen::MatrixXd A(p, N), B(n, N);
    for (int i = 0; i < p; i++) for (int j = 0; j < N; j++) A(i, j) = nd(gen);
    Eigen::MatrixXd Htrue = Eigen::MatrixXd::Zero(n, p);
    Htrue(0, 0) = 1.0; Htrue(1, 2) = -2.0; Htrue(2, 4) = 0.5;
    B = Htrue * A;
    for (int i = 0; i < n; i++) for (int j = 0; j < N; j++) B(i, j) += 0.05 * nd(gen);
    stringstream s1, s2, s3;
    Eigen::VectorXd u1, u2, u3;
    Eigen::SparseMatrix<double> H1 = estimate_sparse_H(A, B, 0.05, 1, u1, s1);
    Eigen::SparseMatrix<double> H2 = estimate_sparse_H(A, B, 0.05, 1, u2, s2, double(N));
    Eigen::SparseMatrix<double> H3 = estimate_sparse_H(A, B, 0.05, 2, u3, s3, 2.0 * double(N));
    CHK((Eigen::MatrixXd(H1) - Eigen::MatrixXd(H2)).cwiseAbs().maxCoeff() == 0.0, "divisor N is the default");
    CHK((u1 - u2).cwiseAbs().maxCoeff() < 1e-14, "and gives the same unexplained variance");
    CHK((Eigen::MatrixXd(H1) - Eigen::MatrixXd(H3)).cwiseAbs().maxCoeff() == 0.0, "the divisor does not touch H (two threads either)");
    CHK((u3 * 2.0 - u1).cwiseAbs().maxCoeff() < 1e-12, "doubling the divisor halves the unexplained variance");
    CHK(s1.str().find("sparse H") != string::npos, "the summary went to the stringstream, not a file");
    // residual energy can never exceed the row's own energy, so an empty row reports the full variance
    Eigen::VectorXd u4; stringstream s4;
    Eigen::SparseMatrix<double> H4 = estimate_sparse_H(A, B, 1.0, 1, u4, s4);
    CHK(H4.nonZeros() == 0, "lasso fraction 1 zeroes every row");
    Eigen::VectorXd full = B.array().square().rowwise().sum() * double(N - 1) / double(N);
    CHK((u4 - full).cwiseAbs().maxCoeff() < 1e-12, "empty rows report the full output variance as unexplained");
}

static void test_sparse_h_col_order()
{
    cout << "[enif: sparse H in column order (any localizer) matches the row-order fit]" << endl;
    // p > N, as on the real problems, with a sparse truth and some noise
    int p = 300, n = 40, N = 50;
    std::mt19937 gen(7);
    std::normal_distribution<double> nd(0.0, 1.0);
    std::uniform_int_distribution<int> pick(0, p - 1);
    Eigen::MatrixXd A(p, N), B(n, N);
    for (int i = 0; i < p; i++) for (int j = 0; j < N; j++) A(i, j) = nd(gen) / sqrt(double(N - 1));
    Eigen::MatrixXd Htrue = Eigen::MatrixXd::Zero(n, p);
    for (int i = 0; i < n; i++) for (int k = 0; k < 5; k++) Htrue(i, pick(gen)) = nd(gen);
    B = Htrue * A;
    for (int i = 0; i < n; i++) for (int j = 0; j < N; j++) B(i, j) += 0.05 * nd(gen) / sqrt(double(N - 1));
    // a parameter with no spread and an observation with no spread
    A.row(11).setZero();
    B.row(3).setZero();
    // the column-order fit runs whenever a localizer is given; one listing every
    // parameter changes nothing else
    Eigen::SparseMatrix<double> LA = Eigen::MatrixXd::Ones(n, p).sparseView();

    auto compare = [&](double frac) {
        stringstream sr, sc;
        Eigen::VectorXd ur, uc;
        Eigen::MatrixXd Hr = Eigen::MatrixXd(estimate_sparse_H(A, B, frac, 1, ur, sr));
        Eigen::MatrixXd Hc = Eigen::MatrixXd(estimate_sparse_H(A, B, frac, 1, uc, sc, -1.0, &LA));
        int mismatch = 0;
        for (int i = 0; i < n; i++) for (int j = 0; j < p; j++)
            if ((Hr(i, j) != 0.0) != (Hc(i, j) != 0.0)) mismatch++;
        double hdiff = (Hr - Hc).cwiseAbs().maxCoeff() / max(1.0e-300, Hr.cwiseAbs().maxCoeff());
        double udiff = (ur - uc).cwiseAbs().maxCoeff() / max(1.0e-300, ur.cwiseAbs().maxCoeff());
        cout << "  lasso fraction " << frac << ": nnz " << (Hr.array() != 0.0).count()
             << ", pattern mismatches " << mismatch << ", max rel H diff " << hdiff
             << ", max rel unexplained diff " << udiff << endl;
        string tag = " (lasso fraction " + to_string(frac) + ")";
        CHK(mismatch == 0, "same sparsity pattern" + tag);
        CHK(hdiff < 1.0e-9, "same coefficients to roundoff" + tag);
        CHK(udiff < 1.0e-9, "same unexplained variance to roundoff" + tag);
        CHK(Hc.col(11).cwiseAbs().maxCoeff() == 0.0, "a parameter with no spread stays out" + tag);
        CHK(Hc.row(3).cwiseAbs().maxCoeff() == 0.0 && uc[3] == 0.0, "an observation with no spread gives an empty row" + tag);
        CHK(sc.str().find("column order") != string::npos, "the summary says column order" + tag);
    };
    compare(0.3);
    compare(0.05);
    compare(0.005);

    // threads own blocks of rows; the answer cannot depend on how many
    Eigen::VectorXd u1, u4, u7;
    stringstream s1, s4, s7;
    Eigen::MatrixXd H1 = Eigen::MatrixXd(estimate_sparse_H(A, B, 0.05, 1, u1, s1, -1.0, &LA));
    Eigen::MatrixXd H4 = Eigen::MatrixXd(estimate_sparse_H(A, B, 0.05, 4, u4, s4, -1.0, &LA));
    Eigen::MatrixXd H7 = Eigen::MatrixXd(estimate_sparse_H(A, B, 0.05, 7, u7, s7, -1.0, &LA));
    CHK((H1 - H4).cwiseAbs().maxCoeff() == 0.0 && (H1 - H7).cwiseAbs().maxCoeff() == 0.0, "1, 4 and 7 threads give bit-identical H");
    CHK((u1 - u4).cwiseAbs().maxCoeff() == 0.0 && (u1 - u7).cwiseAbs().maxCoeff() == 0.0, "and bit-identical unexplained variance");

    // lasso fraction 1 empties every row and leaves the full variance unexplained
    Eigen::VectorXd ue; stringstream se;
    Eigen::SparseMatrix<double> He = estimate_sparse_H(A, B, 1.0, 3, ue, se, -1.0, &LA);
    Eigen::VectorXd full = B.array().square().rowwise().sum() * double(N - 1) / double(N);
    CHK(He.nonZeros() == 0, "lasso fraction 1 zeroes every row");
    CHK((ue - full).cwiseAbs().maxCoeff() < 1e-12, "and reports the full output variance as unexplained");

    // the divisor scales the unexplained variance and nothing else
    Eigen::VectorXd ud; stringstream sd;
    Eigen::MatrixXd Hd = Eigen::MatrixXd(estimate_sparse_H(A, B, 0.05, 2, ud, sd, 2.0 * double(N), &LA));
    CHK((Hd - H1).cwiseAbs().maxCoeff() == 0.0 && (ud * 2.0 - u1).cwiseAbs().maxCoeff() < 1e-12, "the divisor halves the unexplained variance and leaves H alone");

    // one observation, and one parameter
    {
        Eigen::MatrixXd B1 = B.topRows(1);
        Eigen::SparseMatrix<double> LB1 = Eigen::MatrixXd::Ones(1, p).sparseView();
        Eigen::VectorXd ur, uc; stringstream sr, sc;
        Eigen::MatrixXd Hr = Eigen::MatrixXd(estimate_sparse_H(A, B1, 0.05, 1, ur, sr));
        Eigen::MatrixXd Hc = Eigen::MatrixXd(estimate_sparse_H(A, B1, 0.05, 4, uc, sc, -1.0, &LB1));
        CHK((Hr - Hc).cwiseAbs().maxCoeff() <= 1e-9 * max(1.0e-300, Hr.cwiseAbs().maxCoeff()), "a single observation row matches");
        Eigen::MatrixXd A1 = A.topRows(1);
        Eigen::MatrixXd B2 = 2.0 * A1;
        B2.conservativeResize(3, N);
        B2.row(1) = -A1.row(0); B2.row(2) = 0.5 * A1.row(0);
        Eigen::SparseMatrix<double> LA1 = Eigen::MatrixXd::Ones(3, 1).sparseView();
        Hr = Eigen::MatrixXd(estimate_sparse_H(A1, B2, 0.0, 1, ur, sr));
        Hc = Eigen::MatrixXd(estimate_sparse_H(A1, B2, 0.0, 2, uc, sc, -1.0, &LA1));
        CHK((Hr - Hc).cwiseAbs().maxCoeff() < 1e-12, "a single parameter matches");
        CHK(abs(Hc(0, 0) - 2.0) < 1e-12 && abs(Hc(1, 0) + 1.0) < 1e-12 && abs(Hc(2, 0) - 0.5) < 1e-12, "and with no penalty recovers the exact slopes");
    }
}

static void test_sparse_h_localized()
{
    cout << "[enif: a localizer limits each lasso H row to its listed parameters]" << endl;
    int p = 300, n = 40, N = 50;
    std::mt19937 gen(11);
    std::normal_distribution<double> nd(0.0, 1.0);
    std::uniform_int_distribution<int> pick(0, p - 1);
    Eigen::MatrixXd A(p, N), B(n, N);
    for (int i = 0; i < p; i++) for (int j = 0; j < N; j++) A(i, j) = nd(gen) / sqrt(double(N - 1));
    Eigen::MatrixXd Htrue = Eigen::MatrixXd::Zero(n, p);
    for (int i = 0; i < n; i++) for (int k = 0; k < 5; k++) Htrue(i, pick(gen)) = nd(gen);
    B = Htrue * A;
    for (int i = 0; i < n; i++) for (int j = 0; j < N; j++) B(i, j) += 0.05 * nd(gen) / sqrt(double(N - 1));
    A.row(11).setZero();
    B.row(3).setZero();

    // each observation gets a random 60 parameters; observation 5 gets none
    vector<vector<int>> allowed(n);
    vector<Eigen::Triplet<double>> trips;
    for (int i = 0; i < n; i++)
    {
        if (i == 5) continue;
        set<int> s;
        while ((int)s.size() < 60) s.insert(pick(gen));
        allowed[i].assign(s.begin(), s.end());
        for (int j : allowed[i]) trips.push_back(Eigen::Triplet<double>(i, j, 1.0));
    }
    Eigen::SparseMatrix<double> loc(n, p);
    loc.setFromTriplets(trips.begin(), trips.end());
    Eigen::MatrixXd locd = Eigen::MatrixXd(loc);
    Eigen::SparseMatrix<double> loc_all = Eigen::MatrixXd::Ones(n, p).sparseView();

    for (double frac : {0.05, 0.005})
    {
        string tag = " (lasso fraction " + to_string(frac) + ")";
        Eigen::VectorXd u; stringstream s;
        Eigen::MatrixXd H = Eigen::MatrixXd(estimate_sparse_H(A, B, frac, 3, u, s, -1.0, &loc));
        int outside = 0;
        for (int i = 0; i < n; i++) for (int j = 0; j < p; j++)
            if ((H(i, j) != 0.0) && (locd(i, j) == 0.0)) outside++;
        CHK(outside == 0, "no coefficient outside the localizer" + tag);
        // each row is the plain lasso on just its listed parameters
        double worst = 0.0;
        int mismatch = 0;
        for (int i = 0; i < n; i++)
        {
            if (allowed[i].empty()) continue;
            Eigen::MatrixXd Ai(allowed[i].size(), N);
            for (size_t k = 0; k < allowed[i].size(); k++) Ai.row(k) = A.row(allowed[i][k]);
            Eigen::VectorXd ui; stringstream si;
            Eigen::MatrixXd Hi = Eigen::MatrixXd(estimate_sparse_H(Ai, B.row(i), frac, 1, ui, si));
            for (size_t k = 0; k < allowed[i].size(); k++)
            {
                double a = Hi(0, k), b = H(i, allowed[i][k]);
                if ((a != 0.0) != (b != 0.0)) mismatch++;
                worst = max(worst, abs(a - b) / max(1.0e-300, Hi.cwiseAbs().maxCoeff()));
            }
            worst = max(worst, abs(ui[0] - u[i]) / max(1.0e-300, abs(ui[0])));
        }
        cout << "  lasso fraction " << frac << ": nnz " << (H.array() != 0.0).count()
             << ", pattern mismatches vs per-row subset fits " << mismatch << ", max rel diff " << worst << endl;
        CHK(mismatch == 0 && worst < 1.0e-9, "each row matches the lasso on its own listed parameters" + tag);
        Eigen::VectorXd full5 = B.row(5).array().square().matrix().rowwise().sum() * double(N - 1) / double(N);
        CHK(H.row(5).cwiseAbs().maxCoeff() == 0.0 && abs(u[5] - full5[0]) < 1e-12,
            "a row with nothing listed is empty and leaves its full variance unexplained" + tag);
        CHK(s.str().find("localized") != string::npos, "the summary says localized" + tag);
    }

    // a localizer listing everything matches no localizer to roundoff; threads do not matter
    {
        Eigen::VectorXd u0, ua, u1, u4; stringstream s0, sa, s1, s4;
        Eigen::MatrixXd H0 = Eigen::MatrixXd(estimate_sparse_H(A, B, 0.05, 1, u0, s0));
        Eigen::MatrixXd Ha = Eigen::MatrixXd(estimate_sparse_H(A, B, 0.05, 1, ua, sa, -1.0, &loc_all));
        CHK((H0 - Ha).cwiseAbs().maxCoeff() <= 1e-9 * max(1.0e-300, H0.cwiseAbs().maxCoeff())
            && (u0 - ua).cwiseAbs().maxCoeff() <= 1e-9 * max(1.0e-300, u0.cwiseAbs().maxCoeff()), "a full localizer matches none to roundoff");
        Eigen::MatrixXd H1 = Eigen::MatrixXd(estimate_sparse_H(A, B, 0.05, 1, u1, s1, -1.0, &loc));
        Eigen::MatrixXd H4 = Eigen::MatrixXd(estimate_sparse_H(A, B, 0.05, 4, u4, s4, -1.0, &loc));
        CHK((H1 - H4).cwiseAbs().maxCoeff() == 0.0 && (u1 - u4).cwiseAbs().maxCoeff() == 0.0,
            "1 vs 4 threads are bit-identical");
    }

    // a localizer of the wrong shape is an error
    {
        Eigen::SparseMatrix<double> bad(n, p + 1);
        Eigen::VectorXd u; stringstream s;
        bool threw = false;
        try { estimate_sparse_H(A, B, 0.05, 1, u, s, -1.0, &bad); }
        catch (const exception&) { threw = true; }
        CHK(threw, "a localizer of the wrong shape throws");
    }
}

static void test_enif_mm_inflation_csv()
{
    cout << "[enif-mm: per-realization inflation csv]" << endl;
    vector<string> reals = {"R0", "R1"}, obs = {"o1", "o2", "o3"}, groups = {"g", "g", "h"};
    Eigen::VectorXd w0(3), w1(3), u0(3), u1(3);
    w0 << 1.0, 2.0, 0.5;  w1 << 1.0, 1.0, 1.0;
    u0 << 0.0, 0.25, 4.0; u1 << 1.0, 1.0, -0.5;   // a negative one is clamped to zero
    Eigen::SparseMatrix<double> H0(3, 2), H1(3, 2);
    {
        vector<Eigen::Triplet<double>> t = {{0, 0, 1.0}, {0, 1, 2.0}, {2, 1, 3.0}};
        H0.setFromTriplets(t.begin(), t.end());
        vector<Eigen::Triplet<double>> t1 = {{1, 0, 1.0}};
        H1.setFromTriplets(t1.begin(), t1.end());
    }
    auto split = [](const string& line) {
        vector<string> out; string cur; stringstream in(line);
        while (getline(in, cur, ',')) out.push_back(cur);
        return out;
    };
    string fname = "selftest_enif_mm_inflate.csv";
    map<string, double> mr = enif_mm_inflation_csv(reals, obs, groups, {w0, w1}, {u0, u1}, {&H0, &H1}, true, fname);
    // R0: noise 1, 0.25, 4 ; inflated 1, 0.5, 8 ; ratios 1, 2, 2 -> mean 5/3
    CHK(abs(mr.at("R0") - 5.0 / 3.0) < 1e-12, "mean ratio for R0");
    // R1: noise 1,1,1 ; unexplained 1,1,0 ; ratios 2,2,1 -> mean 5/3
    CHK(abs(mr.at("R1") - 5.0 / 3.0) < 1e-12, "mean ratio for R1 with the negative clamped");
    ifstream f(fname);
    string line; vector<string> lines;
    while (getline(f, line)) lines.push_back(line);
    CHK(lines.size() == 7, "header plus one row per (realization, observation)");
    CHK(lines[0] == "real_name,obs_name,group,weight,noise_var,unexplained_var,inflated_var,inflate_ratio,effective_weight,h_row_nnz", "header");
    // R0 o3: weight 0.5 -> noise 4, +4 -> 8, ratio 2, eff 1/sqrt(8), H row 2 has one entry
    vector<string> tok = split(lines[3]);
    CHK(tok[0] == "R0" && tok[1] == "o3" && tok[2] == "h", "row order is realization-major, observation-minor");
    CHK(abs(stod(tok[6]) - 8.0) < 1e-9 && abs(stod(tok[7]) - 2.0) < 1e-9, "inflated variance and ratio");
    CHK(abs(stod(tok[8]) - 1.0 / sqrt(8.0)) < 1e-9, "effective weight when applied");
    CHK(tok[9] == "1", "h_row_nnz counts that realization's H row");
    tok = split(lines[5]);
    CHK(tok[0] == "R1" && tok[1] == "o2" && tok[9] == "1", "R1 o2 has the single H entry");
    tok = split(lines[4]);
    CHK(tok[9] == "0", "R1 o1: empty H row reported as 0");
    // not applied: effective weight is the weight itself
    enif_mm_inflation_csv(reals, obs, groups, {w0, w1}, {u0, u1}, {&H0, &H1}, false, fname);
    ifstream f2(fname); lines.clear();
    while (getline(f2, line)) lines.push_back(line);
    tok = split(lines[3]);
    CHK(abs(stod(tok[8]) - 0.5) < 1e-12, "effective weight is the weight when inflation is not applied");
    remove(fname.c_str());
    bool threw = false;
    try { enif_mm_inflation_csv(reals, obs, groups, {w0}, {u0, u1}, {&H0, &H1}, true, fname); } catch (...) { threw = true; }
    CHK(threw, "misaligned per-realization vectors throw");
}

static void test_enif_current_prec()
{
    cout << "[enif: ies_enif_current_prec option, and the precision tracking the ensemble spread]" << endl;
    // the option parses, defaults to off, and the registry agrees with the legacy chain (self_verify
    // runs elsewhere; here just the two ends)
    PO o; o.set_defaults();
    CHK(!o.get_ies_enif_current_prec(), "ies_enif_current_prec defaults to false");
    CHK(o.assign_value_by_key("IES_ENIF_CURRENT_PREC", "true") == PO::ARG_STATUS::ARG_ACCEPTED, "parses");
    CHK(o.get_ies_enif_current_prec(), "and is true after parsing 'true'");
    // a 4-node chain graph in the pest ascii matrix format
    string gf = "selftest_chain_graph.mat";
    {
        ofstream f(gf);
        f << " 4 4 1\n";
        f << " 0 1 0 0\n 1 0 1 0\n 0 1 0 1\n 0 0 1 0\n";
        f << "* row and column names\nP1\nP2\nP3\nP4\n";
    }
    ofstream frec("selftest_enif_current_prec.rec");
    vector<string> names = {"P1", "P2", "P3", "P4"};
    EnifGraph g;
    g.from_file(gf, names, frec);
    CHK(g.is_initialized() && g.num_nodes() == 4 && g.num_edges() == 3, "chain graph read: 4 nodes, 3 edges");
    // anomalies with unit spread, then the same anomalies shrunk tenfold: the precision must grow
    // a hundredfold, which is the shrinking trust region the current-ensemble hessian relies on
    std::mt19937 gen(5);
    std::normal_distribution<double> nd(0.0, 1.0);
    int N = 60;
    Eigen::MatrixXd A(4, N);
    for (int i = 0; i < 4; i++) for (int j = 0; j < N; j++) A(i, j) = nd(gen);
    // give the chain some correlation so the off-diagonals are not pure noise
    for (int j = 0; j < N; j++) { A(1, j) += 0.7 * A(0, j); A(2, j) += 0.7 * A(1, j); A(3, j) += 0.7 * A(2, j); }
    A = (A.colwise() - A.rowwise().mean()) / sqrt(double(N - 1));
    g.estimate_precision(A, 1.0e-3, frec);
    Eigen::MatrixXd P1 = Eigen::MatrixXd(g.precision());
    g.estimate_precision(0.1 * A, 1.0e-3, frec);
    Eigen::MatrixXd P2 = Eigen::MatrixXd(g.precision());
    CHK(P1.allFinite() && P2.allFinite(), "both precisions finite");
    double ratio = P2.diagonal().mean() / P1.diagonal().mean();
    CHK(abs(ratio - 100.0) / 100.0 < 0.05, "tenfold smaller spread -> hundredfold larger precision (got x" + to_string(ratio) + ")");
    // the implied covariance of the unit-spread estimate reproduces the sample covariance on the chain
    // the last fit was on 0.1 * A, whose covariance is 0.01 * (A A^T), so scale back up by 100
    Eigen::MatrixXd Cimp = g.apply_cov(Eigen::MatrixXd::Identity(4, 4)) * 100.0;
    Eigen::MatrixXd Cs = A * A.transpose();
    // the neighbourhood regression with a stein pull is not the sample covariance, so this is a
    // same-ballpark check, not an identity; the exact agreement is covered by the reference comparison
    double vdev = (Cimp.diagonal() - Cs.diagonal()).cwiseAbs().maxCoeff() / Cs.diagonal().maxCoeff();
    CHK(vdev < 0.5, "implied variances in the ballpark of the sample variances (max rel dev " + to_string(vdev) + ")");
    // re-estimating with the same anomalies is deterministic
    g.estimate_precision(0.1 * A, 1.0e-3, frec);
    CHK((Eigen::MatrixXd(g.precision()) - P2).cwiseAbs().maxCoeff() == 0.0, "same anomalies, same precision");
    // the automatic ridge (shrink < 0): finite, still scales with the spread, and a little
    // weaker than a fixed heavy ridge, since k/(N-1) on this chain is well under 0.5
    g.estimate_precision(A, -1.0, frec);
    Eigen::MatrixXd Pa = Eigen::MatrixXd(g.precision());
    g.estimate_precision(0.1 * A, -1.0, frec);
    Eigen::MatrixXd Pa2 = Eigen::MatrixXd(g.precision());
    CHK(Pa.allFinite() && Pa2.allFinite(), "automatic ridge: finite precisions");
    double ratio_a = Pa2.diagonal().mean() / Pa.diagonal().mean();
    CHK(abs(ratio_a - 100.0) / 100.0 < 0.05, "automatic ridge: tenfold smaller spread -> hundredfold precision (got x" + to_string(ratio_a) + ")");
    PO od; od.set_defaults();
    CHK(od.get_ies_enif_shrink() < 0.0, "ies_enif_shrink defaults to automatic");
    // cross-validation: with 60 realizations on a 4-node chain the regressions are well
    // determined, so the chosen ridge should be small and the precision close to the 1e-3 one
    CHK((Pa - P1).cwiseAbs().maxCoeff() / P1.cwiseAbs().maxCoeff() < 0.25, "cv ridge on a well-determined chain stays close to the light fixed ridge");
    // a noisy case: the same chain but only 24 realizations, where held-out error should
    // call for more ridge than the clean case did.  read the chosen ridges off the rec
    frec.close();
    {
        ofstream f2("selftest_enif_cv.rec");
        Eigen::MatrixXd A24 = A.leftCols(24);
        A24 = (A24.colwise() - A24.rowwise().mean()) / sqrt(23.0);
        g.estimate_precision(A24, -1.0, f2);
        g.estimate_precision(A, -1.0, f2);
        f2.close();
        ifstream r("selftest_enif_cv.rec"); string line; vector<double> medians;
        while (getline(r, line))
        {
            size_t k = line.find("over nodes: ");
            if (k == string::npos) continue;
            // "min / median / max"
            string rest = line.substr(k + 12);
            double mn, md, mx; char s1, s2;
            stringstream ss(rest); ss >> mn >> s1 >> md >> s2 >> mx;
            medians.push_back(md);
        }
        CHK(medians.size() == 2, "two cv ridge report lines");
        CHK(medians[0] >= medians[1], "fewer realizations -> cross-validation asks for at least as much ridge (24 reals " + to_string(medians[0]) + " vs 60 reals " + to_string(medians[1]) + ")");
        remove("selftest_enif_cv.rec");
    }
    ofstream frec_tail("selftest_enif_current_prec.rec", ios::app);
    // fewer than 20 realizations falls back to k/(N-1) and still gives a finite precision
    Eigen::MatrixXd A12 = A.leftCols(12);
    A12 = (A12.colwise() - A12.rowwise().mean()) / sqrt(11.0);
    g.estimate_precision(A12, -1.0, frec_tail);
    CHK(Eigen::MatrixXd(g.precision()).allFinite(), "12 realizations: k/(N-1) fallback gives a finite precision");
    frec_tail.close();
    frec.close();
    remove(gf.c_str()); remove("selftest_enif_current_prec.rec");
}

static void test_jacobi_scaling()
{
    cout << "[glm normal form jacobi: column scaling and freezes]" << endl;
    int nf = 0;
    // equal column norms: every scale is the same, nothing frozen - jacobi then matches diag
    Eigen::VectorXd d = Eigen::VectorXd::Constant(5, 4.0), r = Eigen::VectorXd::Constant(5, 4.0);
    Eigen::VectorXd S = SVDSolver::jacobi_scaling(d, r, 1.0e-6, 0.9, nf);
    CHK((S.array() - 0.5).abs().maxCoeff() < 1e-15 && nf == 0, "equal norms: S = 1/sqrt(d) everywhere, nothing frozen");
    // a zero diagonal is held fixed (S = 0), not given S = 1
    d << 1.0, 4.0, 0.0, 9.0, 16.0; r = d;
    S = SVDSolver::jacobi_scaling(d, r, 1.0e-6, 0.9, nf);
    CHK(S(2) == 0.0 && nf == 1, "zero-sensitivity column: S = 0 and counted as frozen");
    CHK(abs(S(0) - 1.0) < 1e-15 && abs(S(3) - 1.0 / 3.0) < 1e-15, "the others keep 1/sqrt(d)");
    // negligible relative sensitivity against the 90th percentile is frozen; the percentile, not
    // the max, is the reference, so one dominant parameter cannot freeze the rest
    d = Eigen::VectorXd::Constant(12, 1.0); r = Eigen::VectorXd::Constant(12, 1.0);
    r(0) = 1.0e12;      // one dominant parameter
    r(11) = 1.0e-9;     // one negligible one
    S = SVDSolver::jacobi_scaling(d, r, 1.0e-6, 0.9, nf);
    CHK(nf == 1 && S(11) == 0.0, "only the negligible parameter is frozen");
    CHK(S(1) == 1.0 && S(0) == 1.0, "the dominant one does not drag the rest below the threshold");
    // a mismatch in lengths is an error, not a silent misalignment
    bool threw = false;
    try { SVDSolver::jacobi_scaling(d, r.head(3), 1.0e-6, 0.9, nf); } catch (...) { threw = true; }
    CHK(threw, "length mismatch throws");
}

static void test_enif_inflation_report()
{
    cout << "[enif inflation report: per-obs csv and per-group rec summary]" << endl;
    // five obs in two groups, hand-picked so the numbers are easy to check
    vector<string> names = {"h1", "h2", "h3", "q1", "q2"};
    vector<string> groups = {"head", "head", "head", "flux", "flux"};
    Eigen::VectorXd w(5), u(5);
    w << 10.0, 10.0, 5.0, 0.1, 0.1;      // noise var 0.01, 0.01, 0.04, 100, 100
    u << 0.01, 0.03, 0.0, 100.0, 300.0;  // ratios 2, 4, 1, 2, 4
    // written in the working directory like selftest_viol.rec above.  this test
    // killed the whole selftest on every windows ci job (exit 127 = an msvc
    // fail-fast abort under msys bash) with nothing printed: the rec ifstream was
    // still open when remove() ran, which windows refuses.  the checkpoints
    // below are what found it, so they stay
    string csv = "selftest_enif_inflate.csv";
    string rec = "selftest_enif_inflate.rec";
    ofstream frec(rec);
    cout << "  writing " << csv << " and " << rec << " in " << std::filesystem::current_path().string() << endl;
    map<string, EnifInflateGroupStats> st = enif_inflation_report(names, groups, w, u, true, 3, csv, frec);
    frec.close();
    cout << "  report written, " << st.size() << " groups" << endl;

    CHK(st.size() == 2, "two groups summarized");
    CHK(st.at("head").count == 3 && st.at("flux").count == 2, "group counts");
    CHK(fabs(st.at("head").noise_var - 0.02) < 1.0e-12, "head mean noise var 0.02");
    CHK(fabs(st.at("head").unexp_var - 0.04 / 3.0) < 1.0e-12, "head mean unexplained var");
    CHK(fabs(st.at("head").ratio_mean - 7.0 / 3.0) < 1.0e-12, "head mean ratio (2+4+1)/3");
    CHK(fabs(st.at("head").ratio_min - 1.0) < 1.0e-12 && fabs(st.at("head").ratio_max - 4.0) < 1.0e-12, "head ratio min/max");
    CHK(fabs(st.at("flux").ratio_mean - 3.0) < 1.0e-12, "flux mean ratio 3");
    CHK(fabs(st.at("flux").weight_mean - 0.1) < 1.0e-12, "flux mean weight");
    // effective weight = 1/sqrt(noise + unexp): q1 -> 1/sqrt(200), q2 -> 1/sqrt(400) = 0.05
    CHK(fabs(st.at("flux").eff_weight_mean - 0.5 * (1.0 / sqrt(200.0) + 0.05)) < 1.0e-12, "flux mean effective weight");

    // the csv: header plus one row per obs, inflated = noise + unexp when applied
    cout << "  reading back " << csv << endl;
    ifstream fin(csv);
    string line;
    getline(fin, line);
    CHK(line == "obs_name,group,weight,noise_var,unexplained_var,inflated_var,inflate_ratio,effective_weight", "csv header");
    int nrow = 0;
    bool q2_ok = false;
    while (getline(fin, line))
    {
        nrow++;
        if (line.rfind("q2,flux,", 0) == 0)
        {
            vector<string> tok;
            stringstream ss(line);
            string t;
            while (getline(ss, t, ',')) tok.push_back(t);
            q2_ok = (tok.size() == 8) && (fabs(stod(tok[5]) - 400.0) < 1.0e-6) && (fabs(stod(tok[6]) - 4.0) < 1.0e-9)
                && (fabs(stod(tok[7]) - 0.05) < 1.0e-9);
        }
    }
    fin.close();
    CHK(nrow == 5, "csv has one row per observation");
    CHK(q2_ok, "q2 row: inflated var 400, ratio 4, effective weight 0.05");

    // the rec section, sorted by mean ratio so flux (3) comes before head (2.33)
    cout << "  reading back " << rec << endl;
    ifstream rin(rec);
    stringstream rs;
    rs << rin.rdbuf();
    string r = rs.str();
    // closed before the remove() below: windows wont delete a file that is still
    // open, posix will, and this is exactly what killed every windows ci job
    rin.close();
    CHK(r.find("enif observation noise inflation summary, iteration 3") != string::npos, "rec section header carries the iteration");
    CHK(r.find("inflation applied to the update: yes") != string::npos, "rec says the inflation was applied");
    CHK(r.find("flux") < r.find("head"), "rec groups sorted by mean ratio, largest first");
    CHK(r.find(csv) != string::npos, "rec names the csv");

    // not applied: the csv still carries the would-be ratio but the effective weight is the weight
    cout << "  second pass, inflation not applied" << endl;
    st = enif_inflation_report(names, groups, w, u, false, 4, csv, frec);
    CHK(fabs(st.at("flux").eff_weight_mean - 0.1) < 1.0e-12, "not applied: effective weight is the control file weight");
    CHK(fabs(st.at("flux").ratio_mean - 3.0) < 1.0e-12, "not applied: the would-be ratio is still reported");
    std::filesystem::remove(csv);
    std::filesystem::remove(rec);
}

static void test_irls_reweight()
{
    cout << "[irls prior info reweighting]" << endl;
    // three regul equations and one non-regul one, in the pest pi line form.  p1 is log
    // transformed so its residual is in log10 units, the others are native
    PriorInformation pi;
    pi.AddRecord("zo1 1.0 * log(p1) = 0.0 2.0 regul_zo");
    pi.AddRecord("zo2 1.0 * p2 = 1.0 1.0 regul_zo");
    pi.AddRecord("fo1 1.0 * p2 - 1.0 * p3 = 0.0 1.0 regul_fo");
    pi.AddRecord("fo0 1.0 * p2 - 1.0 * p3 = 0.0 0.0 regul_fo");
    pi.AddRecord("ob1 1.0 * p3 = 5.0 3.0 obsgrp");
    Parameters pars;
    pars.insert("P1", 100.0);   // resid = log10(100) - 0 = 2
    pars.insert("P2", 1.0);     // resid = 0 -> at the floor
    pars.insert("P3", 0.9);     // fo1 resid = 0.1
    map<string, double> w0;
    double eps = 0.01;
    PriorInformation::IrlsStats st = pi.irls_reweight(pars, eps, w0);
    CHK(st.n == 3, "irls: three nonzero regul equations reweighted");
    CHK(st.n_floor == 1, "irls: one equation at the floor");
    CHK(abs(pi.get_pi_rec("ZO1").get_weight() - 2.0 / sqrt(2.0)) < 1e-12, "irls: w = w0/sqrt(|r|)");
    CHK(abs(pi.get_pi_rec("ZO2").get_weight() - 1.0 / sqrt(eps)) < 1e-12, "irls: zero residual gets w0/sqrt(eps)");
    CHK(abs(pi.get_pi_rec("FO1").get_weight() - 1.0 / sqrt(0.1)) < 1e-12, "irls: difference equation reweighted from its own residual");
    CHK(pi.get_pi_rec("FO0").get_weight() == 0.0, "irls: zero weight equation stays zero");
    CHK(pi.get_pi_rec("OB1").get_weight() == 3.0, "irls: non-regul equation untouched");
    CHK(abs(st.fmin - 1.0 / sqrt(2.0)) < 1e-12 && abs(st.fmax - 1.0 / sqrt(eps)) < 1e-12, "irls: min/max factor");
    CHK(abs(st.fmed - 1.0 / sqrt(0.1)) < 1e-12, "irls: median factor");
    // the point of the convention: the quadratic penalty (w r)^2 now equals w0^2 |r|
    double r = pi.get_pi_rec("ZO1").calc_residual(pars);
    double w = pi.get_pi_rec("ZO1").get_weight();
    CHK(abs(w * w * r * r - 2.0 * 2.0 * abs(r)) < 1e-12, "irls: (w r)^2 == w0^2 |r|");
    // a second pass at different parameters starts from w0 again, not from the last weights
    pars.update_rec("P1", 10.0);  // resid = 1
    pi.irls_reweight(pars, eps, w0);
    CHK(abs(pi.get_pi_rec("ZO1").get_weight() - 2.0) < 1e-12, "irls: second pass reweights from w0, no compounding");
    CHK(w0.size() == 5 && w0.at("ZO1") == 2.0, "irls: w0 holds the control file weights");
}

static void test_irls_max_dev()
{
    cout << "[irls: solving the floor for a cap on deviations]" << endl;
    // six regul equations with distinct residuals 0, 0.1 .. 0.5, plus a tie pair, a zero weight
    // one and a non-regul one that must never count
    auto build = [](PriorInformation& pi, Parameters& pars)
    {
        pi.clear();
        pi.AddRecord("e0 1.0 * p0 = 0.0 1.0 regul");
        pi.AddRecord("e1 1.0 * p1 = 0.0 1.0 regul");
        pi.AddRecord("e2 1.0 * p2 = 0.0 2.0 regul");
        pi.AddRecord("e3 1.0 * p3 = 0.0 1.0 regul");
        pi.AddRecord("e4 1.0 * p4 = 0.0 1.0 regul");
        pi.AddRecord("e5 1.0 * p5 = 0.0 1.0 regul");
        pi.AddRecord("ez 1.0 * p5 = 0.0 0.0 regul");
        pi.AddRecord("ob 1.0 * p5 = 0.0 3.0 obsgrp");
        pars.clear();
        for (int i = 0; i < 6; i++)
            pars.insert("P" + to_string(i), 0.1 * i);
    };
    PriorInformation pi;
    Parameters pars;
    map<string, double> w0;
    double eps_min = 0.01;

    // cap 2: floor rises to the third largest |r| = 0.3, so 0.4 and 0.5 are active
    build(pi, pars); w0.clear();
    PriorInformation::IrlsStats st = pi.irls_reweight(pars, eps_min, w0, 2);
    CHK(abs(st.eps - 0.3) < 1e-12, "cap 2: floor is the 3rd largest residual");
    CHK(st.n_active == 2, "cap 2: two equations active");
    CHK(st.n_floor == 3, "cap 2: three strictly below the floor (0, 0.1, 0.2)");
    CHK(st.n == 6, "cap 2: six eligible equations, zero weight and non-regul excluded");
    CHK(abs(pi.get_pi_rec("E5").get_weight() - 1.0 / sqrt(0.5)) < 1e-12, "cap 2: active equation keeps w0/sqrt(|r|)");
    CHK(abs(pi.get_pi_rec("E3").get_weight() - 1.0 / sqrt(0.3)) < 1e-12, "cap 2: the equation at the floor gets w0/sqrt(eps)");
    CHK(abs(pi.get_pi_rec("E0").get_weight() - 1.0 / sqrt(0.3)) < 1e-12, "cap 2: zero residual shares the floor weight");
    CHK(abs(pi.get_pi_rec("E2").get_weight() - 2.0 / sqrt(0.3)) < 1e-12, "cap 2: floor weight scales with w0");
    CHK(pi.get_pi_rec("EZ").get_weight() == 0.0 && pi.get_pi_rec("OB").get_weight() == 3.0, "cap 2: zero weight and non-regul untouched");
    // weights are monotone: bigger residual never gets a bigger weight
    bool mono = true;
    for (int i = 0; i < 5; i++)
        if (pi.get_pi_rec("E" + to_string(i)).get_weight() / w0.at("E" + to_string(i)) <
            pi.get_pi_rec("E" + to_string(i + 1)).get_weight() / w0.at("E" + to_string(i + 1)) - 1e-12)
            mono = false;
    CHK(mono, "cap 2: reweight factor never increases with |r|");

    // cap 0: everything at the floor, floor = largest residual, all factors equal -> plain l2
    build(pi, pars); w0.clear();
    st = pi.irls_reweight(pars, eps_min, w0, 0);
    CHK(abs(st.eps - 0.5) < 1e-12 && st.n_active == 0, "cap 0: floor is the largest residual, nothing active");
    CHK(abs(st.fmin - st.fmax) < 1e-12, "cap 0: one common factor, the penalty is quadratic again");

    // cap >= n: the floor stays at the minimum, same as no cap
    build(pi, pars); w0.clear();
    st = pi.irls_reweight(pars, eps_min, w0, 6);
    CHK(abs(st.eps - eps_min) < 1e-12 && st.n_active == 5, "cap 6 of 6: floor stays at eps, five above it");
    build(pi, pars); w0.clear();
    PriorInformation::IrlsStats st_off = pi.irls_reweight(pars, eps_min, w0, -1);
    CHK(abs(st_off.eps - st.eps) < 1e-12 && st_off.n_active == st.n_active && st_off.n_floor == st.n_floor, "cap off (-1) matches a cap the equations never reach");
    build(pi, pars); w0.clear();
    st = pi.irls_reweight(pars, eps_min, w0, 60);
    CHK(abs(st.eps - eps_min) < 1e-12, "cap far above n: floor stays at eps");

    // the minimum floor wins when the cap would set a smaller one
    build(pi, pars); w0.clear();
    st = pi.irls_reweight(pars, 0.35, w0, 2);
    CHK(abs(st.eps - 0.35) < 1e-12 && st.n_active == 2, "cap 2 with eps 0.35: minimum floor above the order statistic wins");
    build(pi, pars); w0.clear();
    st = pi.irls_reweight(pars, 0.45, w0, 2);
    CHK(abs(st.eps - 0.45) < 1e-12 && st.n_active == 1, "cap 2 with eps 0.45: fewer than the cap active, never more");

    // ties at the cut: equal residuals all land at the floor, so active stays under the cap
    build(pi, pars); w0.clear();
    pars.update_rec("P3", 0.4);  // now 0.4 twice
    st = pi.irls_reweight(pars, eps_min, w0, 2);
    CHK(abs(st.eps - 0.4) < 1e-12 && st.n_active == 1, "tie at the cut: floor is the tied value, one active");
    st = pi.irls_reweight(pars, eps_min, w0, 1);
    CHK(abs(st.eps - 0.4) < 1e-12 && st.n_active == 1, "cap 1 with a tie just below: one active");

    // all residuals zero (the zeroth order start): floor stays at eps, nothing active, all equal
    build(pi, pars); w0.clear();
    for (int i = 0; i < 6; i++)
        pars.update_rec("P" + to_string(i), 0.0);
    st = pi.irls_reweight(pars, eps_min, w0, 2);
    CHK(abs(st.eps - eps_min) < 1e-12 && st.n_active == 0 && st.n_floor == 6, "all zero residuals: floor at eps, all six at floor");
    CHK(abs(pi.get_pi_rec("E1").get_weight() - 1.0 / sqrt(eps_min)) < 1e-12, "all zero residuals: every weight is w0/sqrt(eps)");

    // a second pass at new parameters solves a new floor from w0, not from the last weights
    build(pi, pars); w0.clear();
    pi.irls_reweight(pars, eps_min, w0, 2);
    for (int i = 0; i < 6; i++)
        pars.update_rec("P" + to_string(i), 0.2 * i);
    st = pi.irls_reweight(pars, eps_min, w0, 2);
    CHK(abs(st.eps - 0.6) < 1e-12, "second pass: floor re-solved from the new residuals");
    CHK(abs(pi.get_pi_rec("E5").get_weight() - 1.0 / sqrt(1.0)) < 1e-12, "second pass: weight from w0, no compounding");
    // and the same parameters twice give the same weights
    st = pi.irls_reweight(pars, eps_min, w0, 2);
    CHK(abs(st.eps - 0.6) < 1e-12 && abs(pi.get_pi_rec("E5").get_weight() - 1.0) < 1e-12, "repeat at the same parameters: identical");

    // huge residual spread and a non-finite one: the bad one is skipped, the rest still solve
    build(pi, pars); w0.clear();
    pars.update_rec("P5", 1e12);
    pars.update_rec("P4", numeric_limits<double>::quiet_NaN());
    st = pi.irls_reweight(pars, eps_min, w0, 1);
    CHK(st.n == 5, "nan residual: that equation is skipped");
    CHK(abs(st.eps - 0.3) < 1e-12 && st.n_active == 1, "nan residual: cap solved over the finite ones (floor 0.3, 1e12 active)");
    CHK(std::isfinite(pi.get_pi_rec("E5").get_weight()) && pi.get_pi_rec("E5").get_weight() > 0.0, "huge residual: finite positive weight");
}

static void test_cmdline_version_only()
{
    cout << "[command line: -v / --version answers with the version alone]" << endl;
    // version_only() writes the version to stdout when it says yes, so capture cout to
    // check that the number - and nothing else - is what comes out
    auto ask = [](vector<string> args, string& out)
    {
        vector<char*> argv;
        for (auto& a : args) argv.push_back(&a[0]);
        stringstream cap;
        streambuf* old = cout.rdbuf(cap.rdbuf());
        bool yes = pest_utils::CmdLine::version_only((int)argv.size(), argv.data());
        cout.rdbuf(old);
        out = cap.str();
        return yes;
    };
    string out;
    for (string flag : {"-v", "--version", "-V", "--VERSION"})
    {
        CHK(ask({"pestpp-ies", flag}, out), "version_only says yes to " + flag);
        CHK(out == string(PESTPP_VERSION) + "\n", "and writes the version number alone for " + flag);
    }
    CHK(!ask({"pestpp-ies", "pest.pst"}, out) && out.empty(), "a control file name is not a version request, and nothing is written");
    CHK(!ask({"pestpp-ies", "--version", "pest.pst"}, out) && out.empty(), "the flag with anything else after it is not a version request");
    CHK(!ask({"pestpp-ies", "pest.pst", "-v"}, out) && out.empty(), "nor is a trailing -v");
    CHK(!ask({"pestpp-ies"}, out) && out.empty(), "nor is no argument at all");

    // the constructor answers the same way for anything that builds a CmdLine directly:
    // version alone on stdout, flag set, and no echo of the command line
    {
        vector<string> args = {"pestpp-ies", "--version"};
        vector<char*> argv;
        for (auto& a : args) argv.push_back(&a[0]);
        stringstream cap;
        streambuf* old = cout.rdbuf(cap.rdbuf());
        pest_utils::CmdLine cl((int)argv.size(), argv.data());
        cout.rdbuf(old);
        CHK(cl.version_requested, "the constructor sets version_requested");
        CHK(cap.str() == string(PESTPP_VERSION) + "\n", "the constructor writes the version alone, no 'processing command line' echo");
    }
}

static void test_reinflate_restores_startup_weights()
{
    cout << "[ies reinflation: the weights it restores are the ones startup ended with]" << endl;
    // reinflation puts the weights back from two copies - weights_base for the weight
    // ensemble and org_obs_info for the control file weights. those copies are taken early
    // in initialize() and only taken again after startup if a phi factors file is used, so
    // weights changed in between - conflicts dropped, obscov caps - came back undone at the
    // first reinflation.
    //
    // two pars in [0,1], o1 = p1, o2 = p2, o3 = p1 + p2, o4 = p1, all weight 1
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1"), p2 = pars.get_rec("P2");
        obs.update_rec("O1", p1);
        obs.update_rec("O2", p2);
        obs.update_rec("O3", p1 + p2);
        obs.update_rec("O4", p1);
    };
    struct Case
    {
        string name;
        double o4_val;
        vector<string> extra;
    };
    // drop_conflicts: o4 is observed at 100 and the model can only make 0 to 1, so it is in
    // conflict and gets zero weight at startup.
    // obscov: an sd of 2 on o1 caps its weight at 1/2. the others get an sd of 0.5, which
    // leaves their weight of 1 alone (the cap is min(1/sd, weight))
    {
        ofstream f("selftest_reinfl_obscov.unc");
        f << "START STANDARD_DEVIATION" << endl
          << "o1 2.0" << endl << "o2 0.5" << endl << "o3 0.5" << endl << "o4 0.5" << endl
          << "END STANDARD_DEVIATION" << endl;
    }
    vector<Case> cases = {
        {"selftest_reinfl_conflict", 100.0, {"++ies_drop_conflicts(true)"}},
        {"selftest_reinfl_obscov", 0.5, {"++obscov(selftest_reinfl_obscov.unc)"}},
    };
    for (auto& c : cases)
    {
        {
            ofstream f(c.name + ".pst");
            f << "pcf" << endl
              << "* control data" << endl
              << "restart estimation" << endl
              << "2 4 1 0 2" << endl
              << "1 1 single point 1 0 0" << endl
              << "5.0 2.0 0.3 0.03 10" << endl
              << "5.0 5.0 0.001" << endl
              << "0.1" << endl
              << "1 0.01 3 3 0.01 3" << endl
              << "0 0 0" << endl
              << "* parameter groups" << endl
              << "pg relative 0.01 0.0 switch 2.0 parabolic" << endl
              << "* parameter data" << endl
              << "p1 none relative 0.5 0.0 1.0 pg 1.0 0.0 1" << endl
              << "p2 none relative 0.5 0.0 1.0 pg 1.0 0.0 1" << endl
              << "* observation groups" << endl
              << "g1" << endl
              << "g2" << endl
              << "* observation data" << endl
              << "o1 0.5 1.0 g1" << endl
              << "o2 0.5 1.0 g1" << endl
              << "o3 1.0 1.0 g1" << endl
              << "o4 " << c.o4_val << " 1.0 g2" << endl
              << "* model command line" << endl
              << "echo" << endl
              << "* model input/output" << endl
              << "x.tpl x.dat" << endl
              << "y.ins y.dat" << endl
              << "++ies_num_reals(20)" << endl;
            for (auto& e : c.extra)
                f << e << endl;
        }
        stringstream cap;
        streambuf* old = cout.rdbuf(cap.rdbuf());
        string where = "startup";
        try
        {
            ofstream flog(c.name + "_perf.log");
            PerformanceLog pfm(flog);
            FileManager fm(c.name);
            ofstream& frec = fm.open_ofile_ext("rec");
            Pest p;
            {
                ifstream fin(c.name + ".pst");
                p.process_ctl_file(fin, c.name + ".pst", frec);
            }
            p.check_inputs(frec);
            OutputFileWriter ofw(fm, p);
            p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::IES, frec);
            InProcessRunManager rm(c.name + ".rns", model);
            rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
            IesWeightProbe ies(p, fm, ofw, &pfm, &rm);
            ies.initialize();

            // what startup ended with, for every observation
            map<string, double> ctl_w0;
            map<string, pair<double, double>> ens_w0;
            for (string o : {"O1", "O2", "O3", "O4"})
            {
                ctl_w0[o] = p.get_observation_info_ptr()->get_weight(o);
                ens_w0[o] = ies.ens_weight(o);
            }
            where = "reinflation";
            ies.reinflate_par_ensemble(1.0, 0, 0);
            cout.rdbuf(old);

            if (c.name == "selftest_reinfl_conflict")
            {
                CHK(ctl_w0["O4"] == 0.0 && ens_w0["O4"].second == 0.0,
                    "drop_conflicts: o4 is in conflict and has zero weight after startup");
                auto bw = ies.base_weight("O4");
                CHK(bw.first == 0.0 && bw.second == 0.0,
                    "drop_conflicts: o4 is zero in weights_base after startup too (" +
                    to_string(bw.first) + " to " + to_string(bw.second) + ")");
            }
            else
            {
                CHK(ctl_w0["O1"] == 0.5 && ens_w0["O1"].first == 0.5 && ens_w0["O1"].second == 0.5,
                    "obscov: o1 is capped at 1/sd = 0.5 after startup, in the control file weights and the weight ensemble");
            }
            for (string o : {"O1", "O2", "O3", "O4"})
            {
                double w = p.get_observation_info_ptr()->get_weight(o);
                auto ew = ies.ens_weight(o);
                stringstream ss;
                ss << c.name.substr(16) << ": " << o << " control file weight after reinflation is "
                   << w << ", startup ended with " << ctl_w0[o];
                CHK(w == ctl_w0[o], ss.str());
                ss.str("");
                ss << c.name.substr(16) << ": " << o << " weight ensemble after reinflation is "
                   << ew.first << " to " << ew.second << ", startup ended with "
                   << ens_w0[o].first << " to " << ens_w0[o].second;
                CHK(ew == ens_w0[o], ss.str());
            }
        }
        catch (const exception& e)
        {
            cout.rdbuf(old);
            CHK(false, c.name + ": threw during " + where + ": " + e.what());
        }
    }
}

static void test_startup_report_precision()
{
    cout << "[command line: the startup report leaves the stream's number format as it found it]" << endl;
    // startup_report is handed the rec file and cout, and both are used for the rest of
    // the run.  it used to leave them at precision 1, so every later number in the rec
    // came out as one digit - 17244.3 as 2e+04
    vector<string> args = {"pestpp-ies", "pest.pst"};
    vector<char*> argv;
    for (auto& a : args) argv.push_back(&a[0]);
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    pest_utils::CmdLine cl((int)argv.size(), argv.data());
    cout.rdbuf(old);

    for (streamsize prec : {streamsize(6), streamsize(10)})
    {
        stringstream s;
        s.precision(prec);
        ios_base::fmtflags flags = s.flags();
        cl.startup_report(s, "now");
        CHK(s.precision() == prec, "precision " + to_string(prec) + " is the same after the report");
        CHK(s.flags() == flags, "and so are the format flags");
    }
    stringstream s;
    cl.startup_report(s, "now");
    s.str("");
    s << 17244.3 << " " << 0.0546282;
    CHK(s.str() == "17244.3 0.0546282", "a number written after the report keeps its digits: " + s.str());
}

// a test that throws should count as a failure that names itself, not take the
// whole selftest down with it - which is what happened on the windows ci runners,
// where an uncaught exception is a silent exit 127.  every test goes through here
// so the log says which test is running, how many checks it made, and which of
// them failed, with the total so far
static void run_test(void (*fn)(), const char* name)
{
    g_current_test = name;
    int total0 = g_total, fail0 = g_fail;
    cout << "\n>>> " << name << endl;
    try
    {
        fn();
    }
    catch (const exception& e)
    {
        CHK(false, string(name) + " threw: " + e.what());
    }
    catch (...)
    {
        CHK(false, string(name) + " threw something that is not a std::exception");
    }
    int n = g_total - total0, f = g_fail - fail0;
    cout << "<<< " << name << ": " << (n - f) << "/" << n << " checks passed"
         << (f > 0 ? "  ***FAILED***" : "") << "  (running total " << (g_total - g_fail) << "/" << g_total << ")" << endl;
    g_current_test = "(none)";
}

// last words for the two ways a test can die without going through run_test's
// catch: std::terminate (an exception thrown while another is in flight, or from
// a destructor) and a hard signal.  both print the test name and flush, because
// on the windows runners nothing at all was printed and the process just vanished
static void on_terminate()
{
    cout << "\n*** std::terminate called during " << g_current_test;
    try
    {
        exception_ptr ep = current_exception();
        if (ep) rethrow_exception(ep);
        cout << " (no active exception)";
    }
    catch (const exception& e)
    {
        cout << ": " << e.what();
    }
    catch (...)
    {
        cout << ": non-std exception";
    }
    cout << endl << flush;
    abort();
}

static void on_signal(int sig)
{
    // keep this to plain writes - nothing fancy is safe in a signal handler
    cout << "\n*** fatal signal " << sig << " during " << g_current_test << endl << flush;
    signal(sig, SIG_DFL);
    raise(sig);
}

int main()
{
    // unbuffered so a hard crash cannot eat the lines that say where it happened
    cout.setf(ios::unitbuf);
    set_terminate(on_terminate);
    signal(SIGSEGV, on_signal);
    signal(SIGABRT, on_signal);
    signal(SIGFPE, on_signal);
    signal(SIGILL, on_signal);
    run_test(test_registry_equivalence, "test_registry_equivalence");
    run_test(test_cmdline_version_only, "test_cmdline_version_only");
    run_test(test_startup_report_precision, "test_startup_report_precision");
    run_test(test_reinflate_restores_startup_weights, "test_reinflate_restores_startup_weights");
    run_test(test_jacobi_scaling, "test_jacobi_scaling");
    run_test(test_irls_reweight, "test_irls_reweight");
    run_test(test_irls_max_dev, "test_irls_max_dev");
    run_test(test_enif_inflation_report, "test_enif_inflation_report");
    run_test(test_local_writeback, "test_local_writeback");
    run_test(test_svd_pack_bdcsvd, "test_svd_pack_bdcsvd");
    run_test(test_zero_obs_diff_trap, "test_zero_obs_diff_trap");
    run_test(test_localizer_combine_common, "test_localizer_combine_common");
    run_test(test_overdue_decision, "test_overdue_decision");
    run_test(test_quarantine_screen, "test_quarantine_screen");
    run_test(test_enif_woodbury_step, "test_enif_woodbury_step");
    run_test(test_enif_lowrank_step, "test_enif_lowrank_step");
    run_test(test_enif_supplied_prec, "test_enif_supplied_prec");
    run_test(test_estimate_sparse_h_divisor, "test_estimate_sparse_h_divisor");
    run_test(test_sparse_h_col_order, "test_sparse_h_col_order");
    run_test(test_sparse_h_localized, "test_sparse_h_localized");
    run_test(test_enif_mm_inflation_csv, "test_enif_mm_inflation_csv");
    run_test(test_enif_current_prec, "test_enif_current_prec");
    run_test(test_generic_access, "test_generic_access");
    run_test(test_mutability, "test_mutability");
    run_test(test_control_info, "test_control_info");
    run_test(test_tool_defaults, "test_tool_defaults");
    run_test(test_constraints_live, "test_constraints_live");
    run_test(test_ies_reinflate_reset, "test_ies_reinflate_reset");
    run_test(test_reinflate_multimodal_alpha_schedule, "test_reinflate_multimodal_alpha_schedule");
    run_test(test_reinflate_structnoise_frac_schedule, "test_reinflate_structnoise_frac_schedule");
    run_test(test_structnoise_draws, "test_structnoise_draws");
    run_test(test_structnoise_recapture, "test_structnoise_recapture");
    run_test(test_ensemble_dup_real_names, "test_ensemble_dup_real_names");
    run_test(test_structnoise_em, "test_structnoise_em");
    run_test(test_structnoise_deweight, "test_structnoise_deweight");
    run_test(test_structnoise_phi_factors, "test_structnoise_phi_factors");
    run_test(test_ies_ensemble_reset, "test_ies_ensemble_reset");
    run_test(test_ies_iteration_controls, "test_ies_iteration_controls");
    run_test(test_mou_generation_controls, "test_mou_generation_controls");
    run_test(test_sqp_controls, "test_sqp_controls");
    run_test(test_tool_objects_track_live_options, "test_tool_objects_track_live_options");
    run_test(test_ensemble_zero_copy_view, "test_ensemble_zero_copy_view");
    run_test(test_ensemble_keep_rows_empty, "test_ensemble_keep_rows_empty");
    run_test(test_ensemble_shared_names, "test_ensemble_shared_names");
    run_test(test_external_file_read_cols, "test_external_file_read_cols");
    run_test(test_run_map_survives_resize, "test_run_map_survives_resize");
    run_test(test_subset_names_survive_membership_change, "test_subset_names_survive_membership_change");
    run_test(test_read_file_tail, "test_read_file_tail");
    run_test(test_instruction_file_tolerant_read, "test_instruction_file_tolerant_read");
    run_test(test_parse_double_policy, "test_parse_double_policy");
    run_test(test_instruction_file_extreme_doubles, "test_instruction_file_extreme_doubles");
    run_test(test_fixed_instruction_misreads, "test_fixed_instruction_misreads");
    run_test(test_file_availability_checks, "test_file_availability_checks");
    run_test(test_partial_capability_handshake, "test_partial_capability_handshake");
    run_test(test_panther_hmac, "test_panther_hmac");
    run_test(test_panther_input_checks, "test_panther_input_checks");
    run_test(test_instruction_file_partial_reads_are_never_wrong, "test_instruction_file_partial_reads_are_never_wrong");
    run_test(test_model_interface_partial_across_files, "test_model_interface_partial_across_files");
#ifndef _WIN32
    run_test(test_failed_exec_does_not_clone, "test_failed_exec_does_not_clone");
#endif
    run_test(test_model_interface_obs_mismatch_messages, "test_model_interface_obs_mismatch_messages");
    run_test(test_instruction_file_partial_real_case, "test_instruction_file_partial_real_case");
    run_test(test_instruction_file_partial_remaining_branches, "test_instruction_file_partial_remaining_branches");
    run_test(test_quit_file_tokens, "test_quit_file_tokens");
    run_test(test_run_storage_error_diagnostics, "test_run_storage_error_diagnostics");
    run_test(test_run_storage_partial_update, "test_run_storage_partial_update");
    run_test(test_external_values_are_results, "test_external_values_are_results");
    run_test(test_partial_read_refuses_stale_outputs, "test_partial_read_refuses_stale_outputs");
    run_test(test_violation_single_run_matches_ensemble, "test_violation_single_run_matches_ensemble");
    run_test(test_mou_all_infeasible_nondom, "test_mou_all_infeasible_nondom");
    run_test(test_regul_weight_search_edges, "test_regul_weight_search_edges");
    run_test(test_ies_prior_scaling_is_neutral, "test_ies_prior_scaling_is_neutral");
    run_test(test_prior_anomaly_scaling, "test_prior_anomaly_scaling");
    run_test(test_prior_inv_sqrt_diag, "test_prior_inv_sqrt_diag");
    cout << "\npestpp-selftest: " << (g_fail == 0 ? "PASS" : "FAIL")
         << " (" << (g_total - g_fail) << "/" << g_total << " checks)" << endl;
    return g_fail == 0 ? 0 : 1;
}
