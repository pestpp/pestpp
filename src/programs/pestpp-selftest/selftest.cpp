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
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include "../../libs/pestpp_common/Localizer.h"
#include "../../libs/pestpp_common/SVDPackage.h"
#include "../../libs/run_managers/yamr/RunManagerPanther.h"
#include "../../libs/run_managers/serial/RunManagerSerial.h"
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
#include "DaCycleDriver.h"
#include "MOEA.h"
#include "SQP.h"
#include "GPR.h"
#include "model_interface.h"
#include "network_package.h"
#include "utilities.h"
#include "RunStorage.h"
#include "Serialization.h"
#include "SVDSolver.h"
#include "SVDPackage.h"
#include "Regularization.h"
#include "GLM.h"
#include "QSqrtMatrix.h"
#include "linear_analysis.h"
#include "eigen_tools.h"
#include "system_variables.h"
#ifndef _WIN32
#include <unistd.h>
#include <sys/wait.h>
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
    // the two sbx children for one dec var, straight from the routine sbx_new uses
    pair<double, double> p_sbx_children(double p1, double p2, double lbnd, double ubnd, double eta, double rnd)
    {
        double c1 = 0.0, c2 = 0.0;
        get_sbx_child_values(p1, p2, lbnd, ubnd, eta, rnd, c1, c2);
        return make_pair(c1, c2);
    }
};

struct SqpProbe : public SeqQuadProgram
{
    using SeqQuadProgram::SeqQuadProgram;
    bool p_use_subset()         const { return get_use_subset(); }
    bool p_use_ensemble_grad()  const { return get_use_ensemble_grad(); }
};

// seek_ies, hessian and hessian_update_bfgs are private in SeqQuadProgram, so a subclass
// can't reach them.  naming a private member in an explicit template instantiation is
// allowed, so this hands back a pointer to it without touching SQP.h
template<typename Tag, typename Tag::type M>
struct SqpPrivate { friend typename Tag::type sqp_private(Tag) { return M; } };
struct SqpSeekIes { typedef bool SeqQuadProgram::* type; friend type sqp_private(SqpSeekIes); };
struct SqpHessian { typedef Covariance SeqQuadProgram::* type; friend type sqp_private(SqpHessian); };
struct SqpBfgs { typedef bool (SeqQuadProgram::* type)(Eigen::VectorXd, Eigen::VectorXd, Covariance); friend type sqp_private(SqpBfgs); };
template struct SqpPrivate<SqpSeekIes, &SeqQuadProgram::seek_ies>;
template struct SqpPrivate<SqpHessian, &SeqQuadProgram::hessian>;
template struct SqpPrivate<SqpBfgs, &SeqQuadProgram::hessian_update_bfgs>;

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

static void test_init_value_bound_rounding()
{
    cout << "[control file: an initial value outside a bound by rounding is put on the bound]" << endl;
    // an initial value and a bound written with a different number of digits can leave the par
    // just outside its bound. that used to stop the run with "initial value is less than lower
    // bound". now it is reset to the bound with a warning. a par that is really outside its
    // bound still stops the run
    auto write_pst = [](const string& name, const vector<string>& par_lines)
    {
        ofstream f(name + ".pst");
        f << "pcf" << endl
          << "* control data" << endl
          << "restart estimation" << endl
          << par_lines.size() << " 1 1 0 1" << endl
          << "1 1 single point 1 0 0" << endl
          << "5.0 2.0 0.3 0.03 10" << endl
          << "5.0 5.0 0.001" << endl
          << "0.1" << endl
          << "1 0.01 3 3 0.01 3" << endl
          << "0 0 0" << endl
          << "* parameter groups" << endl
          << "pg relative 0.01 0.0 switch 2.0 parabolic" << endl
          << "* parameter data" << endl;
        for (auto& line : par_lines)
            f << line << endl;
        f << "* observation groups" << endl
          << "g1" << endl
          << "* observation data" << endl
          << "o1 1.0 1.0 g1" << endl
          << "* model command line" << endl
          << "echo" << endl
          << "* model input/output" << endl
          << "x.tpl x.dat" << endl
          << "y.ins y.dat" << endl;
    };
    auto load_and_check = [](const string& name, Pest& p, string& rec_txt)
    {
        stringstream cap;
        streambuf* old = cout.rdbuf(cap.rdbuf());
        bool threw = false;
        {
            FileManager fm(name);
            ofstream& frec = fm.open_ofile_ext("rec");
            try
            {
                ifstream fin(name + ".pst");
                p.process_ctl_file(fin, name + ".pst", frec);
                p.check_inputs(frec);
            }
            catch (...)
            {
                threw = true;
            }
            frec.flush();
        }
        cout.rdbuf(old);
        ifstream fr(name + ".rec");
        stringstream ss;
        ss << fr.rdbuf();
        rec_txt = ss.str();
        return threw;
    };

    string name = "selftest_bnd_round";
    // up: above the upper bound in the 8th digit.  lo: below the lower bound in the 8th digit.
    // zero: just below a lower bound of zero.  logp: a log par below its lower bound.  in: inside
    // six: the initial value written with 6 significant digits, the bound with more
    // six_cut: the same but with the digits cut off, not rounded
    write_pst(name, {"six none relative 1.23457 0.0 1.234565 pg 1.0 0.0 1",
                     "six_cut none relative 1.23456 1.234569 5.0 pg 1.0 0.0 1",
                     "up none relative 5.0000001 -5.0 5.0 pg 1.0 0.0 1",
                     "lo none relative 0.09999999 0.1 5.0 pg 1.0 0.0 1",
                     "zero none relative -1.0e-9 0.0 1.0 pg 1.0 0.0 1",
                     "logp log factor 9.9999999e-5 1.0e-4 1.0 pg 1.0 0.0 1",
                     "in none relative 0.5 -5.0 5.0 pg 1.0 0.0 1"});
    {
        Pest p;
        string rec;
        bool threw = load_and_check(name, p, rec);
        CHK(!threw, "initial values outside a bound by rounding don't stop the run");
        const Parameters& pars = p.get_ctl_parameters();
        const ParameterInfo& pinfo = p.get_ctl_parameter_info();
        CHK(pars.get_rec("UP") == 5.0, "above the upper bound by rounding: reset to the upper bound");
        CHK(pars.get_rec("SIX") == 1.234565, "an initial value rounded to 6 significant digits: reset to the upper bound");
        CHK(pars.get_rec("SIX_CUT") == 1.234569, "an initial value cut to 6 significant digits: reset to the lower bound");
        CHK(pars.get_rec("LO") == 0.1, "below the lower bound by rounding: reset to the lower bound");
        CHK(pars.get_rec("ZERO") == 0.0, "below a lower bound of zero by rounding: reset to zero");
        CHK(pars.get_rec("LOGP") == 1.0e-4, "a log par below its lower bound by rounding: reset to the lower bound");
        CHK(pars.get_rec("IN") == 0.5, "a par inside its bounds is left alone");
        CHK(pinfo.get_parameter_rec_ptr("UP")->init_value == 5.0, "and the par's stored initial value is reset too");
        CHK(rec.find("within rounding") != string::npos, "the reset is reported as a warning in the rec file");
        CHK(rec.find("parameter error") == string::npos, "and nothing is reported as a parameter error");
    }
    for (auto& line : vector<string>{"five none relative 1.2346 0.0 1.23455 pg 1.0 0.0 1",
                                     "up none relative 5.001 -5.0 5.0 pg 1.0 0.0 1",
                                     "lo none relative 0.0999 0.1 5.0 pg 1.0 0.0 1",
                                     "zero none relative -1.0e-3 0.0 1.0 pg 1.0 0.0 1"})
    {
        write_pst(name, {line, "in none relative 0.5 -5.0 5.0 pg 1.0 0.0 1"});
        Pest p;
        string rec;
        bool threw = load_and_check(name, p, rec);
        CHK(threw, "an initial value really outside its bound still stops the run: " + line);
        CHK(rec.find("within rounding") == string::npos, "and it is not reset");
    }
    // a fixed par just outside its bound was only ever a warning, and it is not moved
    write_pst(name, {"fx fixed relative 5.0000001 -5.0 5.0 pg 1.0 0.0 1",
                     "in none relative 0.5 -5.0 5.0 pg 1.0 0.0 1"});
    {
        Pest p;
        string rec;
        bool threw = load_and_check(name, p, rec);
        CHK(!threw, "a fixed par just outside its bound doesn't stop the run");
        CHK(p.get_ctl_parameters().get_rec("FX") == 5.0000001, "and its value is not changed");
    }
    remove((name + ".pst").c_str());
    remove((name + ".rec").c_str());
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

// ---- mahalanobis pdc by obs group (MahaPdc.h) -------------------------------------------

// brute force versions of the three things maha_group_distances computes, with every
// covariance formed and inverted densely.  sim/noisy are nreals x nobs
static void maha_dense(const Eigen::MatrixXd& sim, const Eigen::MatrixXd& noisy, const Eigen::VectorXd& obsval,
    const Eigen::VectorXd& var, Eigen::VectorXd& data_d2, Eigen::VectorXd& ref_min, Eigen::VectorXd& z)
{
    int N = sim.rows(), n = sim.cols();
    Eigen::RowVectorXd mu = sim.colwise().mean();
    Eigen::MatrixXd D = sim.rowwise() - mu;
    Eigen::MatrixXd C = D.transpose() * D / double(N - 1);
    C.diagonal() += var;
    Eigen::MatrixXd Ci = C.inverse();
    data_d2.resize(N);
    for (int j = 0; j < N; j++)
    {
        Eigen::VectorXd r = (noisy.row(j) - sim.row(j)).transpose();
        data_d2[j] = r.dot(Ci * r);
    }
    int jn = 0;
    data_d2.minCoeff(&jn);
    Eigen::VectorXd r = (noisy.row(jn) - sim.row(jn)).transpose();
    Eigen::VectorXd cr = Ci * r;
    z.resize(n);
    for (int i = 0; i < n; i++)
        z[i] = cr[i] / sqrt(Ci(i, i));
    // pseudo-data k = s_k + e_k against s_j - e_j, k left out of the covariance
    Eigen::MatrixXd E = noisy.rowwise() - obsval.transpose();
    ref_min.resize(N);
    for (int k = 0; k < N; k++)
    {
        Eigen::MatrixXd others(N - 1, n);
        int ii = 0;
        for (int j = 0; j < N; j++)
            if (j != k)
                others.row(ii++) = sim.row(j);
        Eigen::RowVectorXd mk = others.colwise().mean();
        Eigen::MatrixXd Dk = others.rowwise() - mk;
        Eigen::MatrixXd Ck = Dk.transpose() * Dk / double(N - 2);
        Ck.diagonal() += var;
        Eigen::MatrixXd Cki = Ck.inverse();
        double mn = 1.0e300;
        for (int j = 0; j < N; j++)
        {
            if (j == k)
                continue;
            Eigen::VectorXd rr = ((sim.row(k) + E.row(k)) - (sim.row(j) - E.row(j))).transpose();
            mn = min(mn, rr.dot(Cki * rr));
        }
        ref_min[k] = mn;
    }
}

// an ensemble with AR(1) correlation along the obs (full rank, so a truth drawn from it
// has a part outside any N-member ensemble span), noise var sig^2, and the noisy obs
// built around obsval = truth + measurement error
static void maha_make_problem(std::mt19937& gen, int N, int n, double rho, double sig, double shift,
    Eigen::MatrixXd& sim, Eigen::MatrixXd& noisy, Eigen::VectorXd& obsval, Eigen::VectorXd& var)
{
    std::normal_distribution<double> nd(0.0, 1.0);
    auto draw = [&]()
    {
        Eigen::VectorXd x(n);
        x[0] = nd(gen);
        for (int i = 1; i < n; i++)
            x[i] = rho * x[i - 1] + sqrt(1.0 - rho * rho) * nd(gen);
        return x;
    };
    sim.resize(N, n);
    for (int j = 0; j < N; j++)
        sim.row(j) = draw().transpose();
    obsval = draw();
    var = Eigen::VectorXd::Constant(n, sig * sig);
    for (int i = 0; i < n; i++)
        obsval[i] += shift + sig * nd(gen);
    noisy.resize(N, n);
    for (int j = 0; j < N; j++)
        for (int i = 0; i < n; i++)
            noisy(j, i) = obsval[i] + sig * nd(gen);
}

static void test_maha_pdc_dense()
{
    cout << "[maha pdc: svd form, leave-one-out and z match the dense calc]" << endl;
    std::mt19937 gen(31);
    std::normal_distribution<double> nd(0.0, 1.0);
    // fewer obs than reals, more obs than reals, one obs
    // n <= N uses the n x n factor, n > N the woodbury one: 10 x 10 and 10 x 11 sit either side
    vector<pair<int, int>> shapes{ {12, 7}, {8, 30}, {5, 1}, {10, 10}, {10, 11} };
    for (auto& sh : shapes)
    {
        int N = sh.first, n = sh.second;
        Eigen::MatrixXd sim(N, n), noisy(N, n);
        Eigen::VectorXd obsval(n), var(n);
        for (int i = 0; i < n; i++)
        {
            obsval[i] = 3.0 + nd(gen);
            var[i] = 0.05 * (i + 1);
        }
        for (int j = 0; j < N; j++)
            for (int i = 0; i < n; i++)
            {
                sim(j, i) = 3.0 + 1.5 * nd(gen) + (i > 0 ? 0.5 * sim(j, i - 1) : 0.0);
                noisy(j, i) = obsval[i] + sqrt(var[i]) * nd(gen);
            }
        Eigen::VectorXd dd, rr, zz, wd, wr, wz;
        maha_group_distances(sim, noisy, obsval, var, dd, rr, zz, true, true);
        maha_dense(sim, noisy, obsval, var, wd, wr, wz);
        string tag = " (N=" + to_string(N) + ", n=" + to_string(n) + ")";
        CHK((dd - wd).cwiseAbs().maxCoeff() < 1e-8 * max(1.0, wd.cwiseAbs().maxCoeff()), "data distances match dense" + tag);
        CHK((rr - wr).cwiseAbs().maxCoeff() < 1e-8 * max(1.0, wr.cwiseAbs().maxCoeff()), "leave-one-out reference distances match dense" + tag);
        CHK((zz - wz).cwiseAbs().maxCoeff() < 1e-8 * max(1.0, wz.cwiseAbs().maxCoeff()), "z matches dense leave-one-out" + tag);
        // do_ref/do_z off leave the data distances the same
        Eigen::VectorXd dd2, rr2, zz2;
        maha_group_distances(sim, noisy, obsval, var, dd2, rr2, zz2, false, false);
        CHK((dd2 - dd).cwiseAbs().maxCoeff() == 0.0, "data distances do not depend on do_ref/do_z" + tag);
    }
    // a shift of all the values by a constant changes nothing (everything is centered)
    {
        Eigen::MatrixXd sim, noisy;
        Eigen::VectorXd obsval, var;
        maha_make_problem(gen, 10, 6, 0.8, 0.3, 0.0, sim, noisy, obsval, var);
        Eigen::VectorXd d1, r1, z1, d2, r2, z2;
        maha_group_distances(sim, noisy, obsval, var, d1, r1, z1, true, true);
        maha_group_distances(sim.array() + 1.0e4, noisy.array() + 1.0e4, obsval.array() + 1.0e4, var, d2, r2, z2, true, true);
        CHK((d1 - d2).cwiseAbs().maxCoeff() < 1e-6 && (r1 - r2).cwiseAbs().maxCoeff() < 1e-6, "a large common offset does not change the distances");
    }
    bool threw = false;
    Eigen::MatrixXd a(5, 3), b(5, 2);
    a.setRandom(); b.setRandom();
    Eigen::VectorXd o3 = Eigen::VectorXd::Zero(3), v3 = Eigen::VectorXd::Ones(3), dd, rr, zz;
    try { maha_group_distances(a, b, o3, v3, dd, rr, zz); } catch (...) { threw = true; }
    CHK(threw, "sim and noisy of different shape throws");
    threw = false;
    Eigen::VectorXd vbad = v3; vbad[1] = 0.0;
    try { maha_group_distances(a, a, o3, vbad, dd, rr, zz); } catch (...) { threw = true; }
    CHK(threw, "a zero noise variance throws");
    threw = false;
    try { maha_group_distances(a.topRows(2), a.topRows(2), o3, v3, dd, rr, zz); } catch (...) { threw = true; }
    CHK(threw, "fewer than 3 realizations throws");
}

static void test_maha_pdc_false_flag_rate()
{
    cout << "[maha pdc: consistent data are flagged about 1/(N+1) of the time]" << endl;
    // consistent data are exchangeable with the realizations, so the data's nearest
    // distance is the largest of N+1 about 1/(N+1) of the time.  more obs than reals and a
    // full-rank prior, which is where leaving k out of the covariance matters.  a rate over
    // many trials rather than one seed, so a different rng on another platform still passes
    int N = 30, n = 60, ntrial = 300;
    std::mt19937 gen(5);
    int nflag = 0, nflag_sd = 0;
    for (int t = 0; t < ntrial; t++)
    {
        Eigen::MatrixXd sim, noisy;
        Eigen::VectorXd obsval, var;
        maha_make_problem(gen, N, n, 0.9, 0.3, 0.0, sim, noisy, obsval, var);
        if (maha_group_pdc(sim, noisy, obsval, var, -1.0).flagged)
            nflag++;
        if (maha_group_pdc(sim, noisy, obsval, var, 3.0).flagged)
            nflag_sd++;
    }
    double rate = double(nflag) / ntrial;
    cout << "  false flag rate " << rate << " (expect about " << 1.0 / (N + 1) << "), with sigma_dist 3: "
         << double(nflag_sd) / ntrial << endl;
    CHK(rate > 0.005 && rate < 0.08, "default cutoff false flag rate near 1/(N+1): " + to_string(rate));
    CHK(nflag_sd <= nflag + 3, "sigma_dist 3 does not flag more than the whole-range cutoff");
    // a real shift is caught.  the per-realization distance has a floor of about 2*nobs,
    // so a shift along one strongly correlated direction is diluted: a dense numpy check of
    // this problem gives 90% at 4 sd, 100% at 6 and 8 sd (100 trials each).  8 sd is
    // tested so a different rng stream on another platform still passes
    int nshift = 0;
    for (int t = 0; t < 50; t++)
    {
        Eigen::MatrixXd sim, noisy;
        Eigen::VectorXd obsval, var;
        maha_make_problem(gen, N, n, 0.9, 0.3, 8.0, sim, noisy, obsval, var);
        if (maha_group_pdc(sim, noisy, obsval, var, -1.0).flagged)
            nshift++;
    }
    CHK(nshift == 50, "an 8 sd shift of the whole group is always flagged: " + to_string(nshift) + "/50");
}

static void test_maha_pdc_attribution()
{
    cout << "[maha pdc: pattern conflicts and greedy naming of obs]" << endl;
    std::mt19937 gen(17);
    std::normal_distribution<double> nd(0.0, 1.0);
    int N = 100;
    // o0 and o1 always move together in the prior; observed at +1.5 and -1.5, each well
    // inside its own simulated range, but no realization can do both.  o2..o4 are
    // independent and observed near the middle
    int n = 5;
    double sig = 0.05;
    Eigen::MatrixXd sim(N, n), noisy(N, n);
    Eigen::VectorXd obsval(n), var = Eigen::VectorXd::Constant(n, sig * sig);
    obsval << 1.5, -1.5, 0.1, -0.2, 0.0;
    for (int j = 0; j < N; j++)
    {
        double x = nd(gen);
        sim(j, 0) = x;
        sim(j, 1) = x + 0.01 * nd(gen);
        for (int i = 2; i < n; i++)
            sim(j, i) = nd(gen);
        for (int i = 0; i < n; i++)
            noisy(j, i) = obsval[i] + sig * nd(gen);
    }
    bool inside = true;
    for (int i = 0; i < 2; i++)
        inside = inside && (obsval[i] > sim.col(i).minCoeff()) && (obsval[i] < sim.col(i).maxCoeff());
    CHK(inside, "each obs of the pair is inside its own simulated range (the per-obs check passes it)");
    MahaGroupResult r = maha_group_pdc(sim, noisy, obsval, var, -1.0);
    CHK(r.flagged, "the pair conflict is flagged");
    CHK(r.conflict_idx.size() == 1, "greedy removal names one obs: " + to_string(r.conflict_idx.size()));
    CHK(r.conflict_idx.size() > 0 && r.conflict_idx[0] < 2, "the named obs is one of the pair");
    CHK(r.resolved, "the group is consistent once it is removed");

    // one obs far outside everything: named, and only it
    {
        Eigen::VectorXd ov = obsval;
        ov << 0.2, 0.2, 0.1, 8.0, 0.0;
        Eigen::MatrixXd nz(N, n);
        for (int j = 0; j < N; j++)
            for (int i = 0; i < n; i++)
                nz(j, i) = ov[i] + sig * nd(gen);
        MahaGroupResult r1 = maha_group_pdc(sim, nz, ov, var, -1.0);
        CHK(r1.flagged && r1.conflict_idx.size() == 1 && r1.conflict_idx[0] == 3, "a single outlying obs is the one named");
    }
    // the whole group biased: flagged, resolved, and the doubling keeps the steps few
    {
        int nb = 20;
        Eigen::MatrixXd sb, nb_, dummy;
        Eigen::VectorXd ob, vb;
        maha_make_problem(gen, N, nb, 0.0, 0.3, 6.0, sb, nb_, ob, vb);
        MahaGroupResult rb = maha_group_pdc(sb, nb_, ob, vb, -1.0);
        int steps = rb.conflict_step.size() > 0 ? rb.conflict_step.back() + 1 : 0;
        CHK(rb.flagged && rb.resolved, "a biased group is flagged and resolved by removal");
        CHK(steps <= 6, "doubling keeps the greedy steps to about log2(nobs): " + to_string(steps));
        cout << "  biased group: " << rb.conflict_idx.size() << " of " << nb << " named in " << steps << " steps" << endl;
    }
    // too few reals and no obs are skipped, not thrown
    MahaGroupResult rs = maha_group_pdc(sim.topRows(3), noisy.topRows(3), obsval, var, -1.0);
    CHK(rs.skipped && !rs.flagged, "fewer than min_reals realizations is skipped");
    MahaGroupResult r0 = maha_group_pdc(Eigen::MatrixXd(N, 0), Eigen::MatrixXd(N, 0), Eigen::VectorXd(0), Eigen::VectorXd(0), -1.0);
    CHK(r0.skipped, "a group with no obs is skipped");
}

// trying to break the factor with real noise: noise std tiny next to the prior spread,
// many strongly correlated obs, nreals close to nobs, and a group mixing units.  each case
// runs consistent data over a few trials; it must not throw, distances must be finite,
// and consistent data should be flagged only now and then
static void test_maha_pdc_stress()
{
    cout << "[maha pdc: stress the factor with real noise]" << endl;
    std::mt19937 gen(77);
    std::normal_distribution<double> nd(0.0, 1.0);
    struct Case { string name; int N; int n; double rho; double sig; bool mixed; };
    vector<Case> cases{
        { "noise std 1e-2 of the spread, 200 obs rho 0.99, 50 reals", 50, 200, 0.99, 1.0e-2, false },
        { "noise std 1e-4 of the spread, 200 obs rho 0.99, 50 reals", 50, 200, 0.99, 1.0e-4, false },
        { "noise std 1e-6 of the spread, 200 obs rho 0.99, 50 reals", 50, 200, 0.99, 1.0e-6, false },
        { "noise std 1e-4, 1000 obs rho 0.999, 100 reals", 100, 1000, 0.999, 1.0e-4, false },
        { "noise std 1e-4, 49 obs, 50 reals", 50, 49, 0.99, 1.0e-4, false },
        { "noise std 1e-4, 50 obs, 50 reals", 50, 50, 0.99, 1.0e-4, false },
        { "noise std 1e-4, 51 obs, 50 reals", 50, 51, 0.99, 1.0e-4, false },
        { "mixed units (1e4 and 1e-3), 100 obs, 50 reals", 50, 100, 0.9, 1.0e-2, true },
    };
    int ntrial = 10;
    for (auto& c : cases)
    {
        int nthrow = 0, nflag = 0, nbad = 0;
        string first_err;
        for (int t = 0; t < ntrial; t++)
        {
            Eigen::MatrixXd sim, noisy;
            Eigen::VectorXd obsval, var;
            maha_make_problem(gen, c.N, c.n, c.rho, c.sig, 0.0, sim, noisy, obsval, var);
            if (c.mixed)
            {
                // the same problem with half the obs in big units and half in small ones
                for (int i = 0; i < c.n; i++)
                {
                    double s = (i % 2 == 0) ? 1.0e4 : 1.0e-3;
                    sim.col(i) *= s;
                    noisy.col(i) *= s;
                    obsval[i] *= s;
                    var[i] *= s * s;
                }
            }
            try
            {
                MahaGroupResult r = maha_group_pdc(sim, noisy, obsval, var, -1.0);
                if (!(r.data_d2.allFinite() && r.ref_min_d2.allFinite()))
                    nbad++;
                if (r.flagged)
                    nflag++;
            }
            catch (exception& e)
            {
                if (nthrow == 0)
                    first_err = e.what();
                nthrow++;
            }
        }
        cout << "  " << c.name << ": threw " << nthrow << "/" << ntrial << ", flagged " << nflag
             << ", non-finite " << nbad << ((nthrow > 0) ? (" (" + first_err + ")") : "") << endl;
        CHK(nthrow == 0, c.name + ": does not throw (" + to_string(nthrow) + "/" + to_string(ntrial) + ")");
        CHK(nbad == 0, c.name + ": distances are finite");
        // consistent data: about 1/(N+1) per trial, so more than 3 of 10 is not chance
        CHK(nflag <= 3, c.name + ": consistent data rarely flagged (" + to_string(nflag) + "/" + to_string(ntrial) + ")");
    }
}

// the check needs real obs noise.  with ies_no_noise it is not done at all.  with noise,
// an obs whose obs+noise spread is just round off (as freyberg's was: 5e-13 on values near
// 3850) has no noise level and is left out of its group, with a note saying so
static void test_maha_pdc_noise_needed()
{
    cout << "[maha pdc: not done with ies_no_noise; obs with no noise spread left out]" << endl;
    struct TestPest : public Pest { using Pest::tokens_to_obs_rec; };
    TestPest p;
    p.set_defaults();
    ofstream f_rec("selftest_maha_roundoff.rec");
    int N = 10, n = 14;
    vector<string> onames;
    Eigen::VectorXd ov(n);
    for (int i = 0; i < n; i++)
    {
        onames.push_back("O" + to_string(i));
        ov[i] = 3850.0 + 10.0 * i;
        p.tokens_to_obs_rec(f_rec, vector<string>{onames[i], to_string(ov[i]), "0.5", (i == 0) ? "flux" : "head"});
    }
    std::mt19937 gen(9);
    // head obs 1..6 carry real noise (std 2, from the weight), the rest only round off
    Eigen::MatrixXd sim(N, n), rough(N, n);
    for (int j = 0; j < N; j++)
        for (int i = 0; i < n; i++)
        {
            sim(j, i) = ov[i] + 2.0 * draw_standard_normal(gen);
            if ((i >= 1) && (i <= 6))
                rough(j, i) = ov[i] + 2.0 * draw_standard_normal(gen);
            else
                rough(j, i) = ov[i] * (1.0 + 1.0e-16 * draw_standard_normal(gen)) + 1.0e-13 * draw_standard_normal(gen);
        }
    vector<string> rnames;
    for (int j = 0; j < N; j++)
        rnames.push_back("r" + to_string(j));
    std::mt19937 rgen(1);
    FileManager fm;
    Eigen::MatrixXd pm = Eigen::MatrixXd::Ones(N, 1);
    vector<string> pnames{ "P0" };
    ParameterEnsemble pe_base(&p, &rgen, pm, rnames, pnames);
    Covariance parcov;
    ObservationEnsemble oe(&p, &rgen, sim, rnames, onames);
    ObservationEnsemble base_rough(&p, &rgen, rough, rnames, onames);
    L2PhiHandler ph(&p, &fm, &base_rough, &pe_base, &parcov, false);

    p.get_pestpp_options_ptr()->set_ies_no_noise(true);
    bool threw = false;
    vector<string> named;
    try { named = ph.detect_maha_group_conflict(oe, ""); }
    catch (exception& e) { threw = true; cout << "  threw: " << e.what() << endl; }
    CHK(!threw && named.empty() && ph.get_maha_results().empty(), "with ies_no_noise the check is not done");

    p.get_pestpp_options_ptr()->set_ies_no_noise(false);
    threw = false;
    vector<MahaGroupResult> rr;
    try
    {
        ph.detect_maha_group_conflict(oe, "");
        rr = ph.get_maha_results();
    }
    catch (exception& e)
    {
        threw = true;
        cout << "  threw: " << e.what() << endl;
    }
    CHK(!threw, "round off in the obs+noise ensemble does not make the check throw");
    CHK(rr.size() == 2, "two groups reported: " + to_string(rr.size()));
    if (rr.size() == 2)
    {
        cout << "  flux: nobs " << rr[0].nobs << ", note '" << rr[0].note << "'" << endl;
        cout << "  head: nobs " << rr[1].nobs << ", note '" << rr[1].note << "'" << endl;
        CHK(rr[0].skipped && (rr[0].nobs == 0) && (rr[0].note.find("1 obs with no noise spread left out") == 0),
            "the flux obs has only round off: left out, group skipped, note says so");
        CHK((!rr[1].skipped) && (rr[1].nobs == 6) && (rr[1].note.find("7 obs with no noise spread left out") == 0),
            "head keeps its 6 noisy obs and notes the 7 left out");
    }
    f_rec.close();
    remove("selftest_maha_roundoff.rec");
}

// a whole ies startup with the check on: two obs that move together but are observed
// apart (g1), and a consistent obs (g2).  the per-obs check passes g1, the mahalanobis
// check names one obs of it, and ies_drop_conflicts drops what it names
static void maha_run_ies(const string& name, bool drop, bool use_maha, vector<string>& rows_g, vector<string>& rows_o,
    double& w_o1, double& w_o2, double& w_o3, string& pdc_csv, bool noise = true)
{
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1"), p2 = pars.get_rec("P2");
        obs.update_rec("O1", p1);
        obs.update_rec("O2", p1);
        obs.update_rec("O3", p2);
    };
    {
        ofstream f(name + ".obs_data.csv");
        f << "obsnme,obsval,weight,obgnme" << endl
          << "o1,2.5,20.0,g1" << endl
          << "o2,-1.5,20.0,g1" << endl
          << "o3,0.5,20.0,g2" << endl;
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
          << "p1 none relative 0.5 -5.0 5.0 pg 1.0 0.0 1" << endl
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
          << "++ies_pdc_maha(" << (use_maha ? "true" : "false") << ")" << endl
          << "++ies_drop_conflicts(" << (drop ? "true" : "false") << ")" << endl;
        // noise from the weights (std 0.05); without this v6 turns ies_no_noise on
        if (noise)
            f << "++ies_no_noise(false)" << endl;
    }
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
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
        w_o1 = p.get_ctl_observation_info().get_weight("O1");
        w_o2 = p.get_ctl_observation_info().get_weight("O2");
        w_o3 = p.get_ctl_observation_info().get_weight("O3");
        // reinflation does not go through end_iteration; the check has to run there too
        ies.bump_iter();
        ies.reinflate_par_ensemble(1.0, 0, 0, 0.0);
    }
    catch (exception& e)
    {
        cout.rdbuf(old);
        CHK(false, string("ies startup with ies_pdc_maha threw: ") + e.what());
        return;
    }
    cout.rdbuf(old);
    auto read_rows = [](const string& fname)
    {
        vector<string> rows;
        ifstream f(fname);
        string line;
        getline(f, line);
        while (getline(f, line))
            if (line.size() > 0)
                rows.push_back(line);
        return rows;
    };
    rows_g = read_rows(name + ".0.pdc_maha.csv");
    rows_o = read_rows(name + ".0.pdc_maha_conflict.csv");
    vector<string> pdc = read_rows(name + ".0.pdc.csv");
    pdc_csv = "";
    for (auto& r : pdc) pdc_csv += r + ";";
}

static void test_maha_pdc_ies()
{
    cout << "[maha pdc: ies startup reports, names and (optionally) drops]" << endl;
    vector<string> rows_g, rows_o;
    double w1, w2, w3;
    string pdc;
    PO dflt;
    dflt.set_defaults();
    CHK(!dflt.get_ies_pdc_maha(), "ies_pdc_maha is off by default");
    maha_run_ies("selftest_maha_pdc", false, true, rows_g, rows_o, w1, w2, w3, pdc);
    CHK(rows_g.size() == 2, "one group row each for g1 and g2: " + to_string(rows_g.size()));
    auto flagged = [](const string& row)
    {
        vector<string> tok;
        pest_utils::tokenize(row, tok, ",", false);
        return tok.size() > 11 && tok[11] == "1";
    };
    CHK(rows_g.size() == 2 && rows_g[0].rfind("g1,", 0) == 0 && flagged(rows_g[0]), "g1 is flagged");
    CHK(rows_g.size() == 2 && rows_g[1].rfind("g2,", 0) == 0 && !flagged(rows_g[1]), "g2 is not flagged");
    CHK(rows_o.size() == 1 && (rows_o[0].rfind("o1,", 0) == 0 || rows_o[0].rfind("o2,", 0) == 0), "one obs of the g1 pair is named");
    CHK(pdc.find("o1,") == string::npos && pdc.find("o2,") == string::npos, "the per-obs check does not list the pair");
    CHK(w1 > 0.0 && w2 > 0.0 && w3 > 0.0, "without ies_drop_conflicts nothing is zero weighted");
    CHK(std::filesystem::exists("selftest_maha_pdc.1.pdc_maha.csv"), "the check runs at reinflation (selftest_maha_pdc.1.pdc_maha.csv)");

    vector<string> rows_g2, rows_o2;
    maha_run_ies("selftest_maha_pdc_drop", true, true, rows_g2, rows_o2, w1, w2, w3, pdc);
    CHK(((w1 == 0.0) != (w2 == 0.0)) && (w3 > 0.0), "ies_drop_conflicts zero weights the one named obs and only it");

    // turned off: no files, and ies_drop_conflicts drops only what the per-obs check finds
    vector<string> rows_g3, rows_o3;
    remove("selftest_maha_pdc_off.0.pdc_maha.csv");
    maha_run_ies("selftest_maha_pdc_off", true, false, rows_g3, rows_o3, w1, w2, w3, pdc);
    CHK(!std::filesystem::exists("selftest_maha_pdc_off.0.pdc_maha.csv") && !std::filesystem::exists("selftest_maha_pdc_off.1.pdc_maha.csv"),
        "ies_pdc_maha(false) writes no mahalanobis files, at startup or reinflation");
    CHK(w1 > 0.0 && w2 > 0.0 && w3 > 0.0, "ies_pdc_maha(false) with ies_drop_conflicts drops nothing here");

    // on, but no noise options: v6 turns on ies_no_noise and the check is not done
    vector<string> rows_g4, rows_o4;
    remove("selftest_maha_pdc_nonoise.0.pdc_maha.csv");
    maha_run_ies("selftest_maha_pdc_nonoise", true, true, rows_g4, rows_o4, w1, w2, w3, pdc, false);
    CHK(!std::filesystem::exists("selftest_maha_pdc_nonoise.0.pdc_maha.csv") && !std::filesystem::exists("selftest_maha_pdc_nonoise.1.pdc_maha.csv"),
        "ies_pdc_maha(true) without obs noise writes no mahalanobis files");
    CHK(w1 > 0.0 && w2 > 0.0 && w3 > 0.0, "ies_pdc_maha(true) without obs noise drops nothing here");
}

// TEMP profiling sweep - not a test.  runs only when PESTPP_SELFTEST_MAHA_PROFILE is set
// in the environment, since the big cases take minutes
static void test_maha_pdc_profile_temp()
{
    if (getenv("PESTPP_SELFTEST_MAHA_PROFILE") == nullptr)
    {
        cout << "[maha pdc profile: skipped, set PESTPP_SELFTEST_MAHA_PROFILE to run]" << endl;
        return;
    }
    cout << "[maha pdc profile: wall time of detect_maha_group_conflict by nobs, nnz obs and reals]" << endl;
    ofstream pcsv("selftest_maha_profile.csv");
    pcsv << "nreals,nobs,nnz_obs,ngroups,pdc_sec,maha_sec,num_flagged_groups,num_obs_named,num_woodbury_groups" << endl;
    int ngroups = 10;
    struct Case { int N; int nobs; };
    vector<Case> cases{ {100, 2000}, {100, 20000}, {100, 100000}, {300, 2000}, {300, 20000}, {300, 100000},
        {1000, 2000}, {1000, 20000}, {1000, 100000}, {2000, 2000}, {2000, 20000}, {5000, 2000}, {5000, 20000} };
    vector<double> nnz_fracs{ 0.1, 0.5, 1.0 };
    printf("  %6s %7s %7s %9s %9s %6s %6s %8s\n", "nreals", "nobs", "nnz", "pdc_s", "maha_s", "flag_g", "named", "woodbury");
    for (auto& cs : cases)
    {
        for (double frac : nnz_fracs)
        {
            struct TestPest : public Pest { using Pest::tokens_to_obs_rec; };
            TestPest p;
            p.set_defaults();
            ofstream f_rec("selftest_maha_profile.rec");
            vector<string> onames;
            int nnz = int(frac * cs.nobs);
            std::mt19937 gen(cs.nobs + cs.N);
            std::normal_distribution<double> nd(0.0, 1.0);
            // obs spread over the groups round robin; the first nnz are weighted.  group
            // g0 observed 5 sd off so one group takes the greedy path
            Eigen::VectorXd obsval(cs.nobs);
            for (int i = 0; i < cs.nobs; i++)
            {
                string on = "o" + to_string(i);
                int g = i % ngroups;
                obsval[i] = (g == 0) ? 5.0 : 0.3 * nd(gen);
                p.tokens_to_obs_rec(f_rec, vector<string>{on, to_string(obsval[i]), (i < nnz) ? "3.0" : "0.0", "g" + to_string(g)});
                onames.push_back(on);
            }
            Eigen::MatrixXd sim(cs.N, cs.nobs), noisy(cs.N, cs.nobs);
            for (int j = 0; j < cs.N; j++)
                for (int i = 0; i < cs.nobs; i++)
                {
                    sim(j, i) = nd(gen);
                    noisy(j, i) = obsval[i] + (1.0 / 3.0) * nd(gen);
                }
            vector<string> rnames;
            for (int j = 0; j < cs.N; j++)
                rnames.push_back("r" + to_string(j));
            std::mt19937 rgen(1);
            FileManager fm;
            ObservationEnsemble oe_base(&p, &rgen, noisy, rnames, onames);
            ObservationEnsemble oe(&p, &rgen, sim, rnames, onames);
            Eigen::MatrixXd pm = Eigen::MatrixXd::Ones(cs.N, 1);
            vector<string> pnames{ "P0" };
            ParameterEnsemble pe_base(&p, &rgen, pm, rnames, pnames);
            Covariance parcov;
            L2PhiHandler ph(&p, &fm, &oe_base, &pe_base, &parcov, false);
            auto t0 = chrono::steady_clock::now();
            ph.detect_simulation_data_conflict(oe, "");
            double pdc_sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            t0 = chrono::steady_clock::now();
            vector<string> named = ph.detect_maha_group_conflict(oe, "");
            double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            int nflag = 0, nwood = 0;
            for (auto& r : ph.get_maha_results())
            {
                if (r.flagged) nflag++;
                if (r.nobs > r.nreals) nwood++;
            }
            printf("  %6d %7d %7d %9.3f %9.3f %6d %6d %8d\n", cs.N, cs.nobs, nnz, pdc_sec, sec, nflag, (int)named.size(), nwood);
            fflush(stdout);
            pcsv << cs.N << "," << cs.nobs << "," << nnz << "," << ngroups << "," << pdc_sec << "," << sec
                 << "," << nflag << "," << named.size() << "," << nwood << endl;
            f_rec.close();
        }
    }
    pcsv.close();
    remove("selftest_maha_profile.rec");
    cout << "  wrote selftest_maha_profile.csv" << endl;
}


// ---- par transform problems from the code review --------------------------------------
// each of these showed the problem before its fix, so the problem cannot come back unnoticed

// a small control file: par lines, tied lines, obs lines, obs groups, prior info lines
// and ++ options, in the usual sections
static void kt_write_pst(const string& name, const vector<string>& par_lines, const vector<string>& tied_lines,
    const vector<string>& obs_lines, const vector<string>& obs_groups, const vector<string>& pi_lines,
    const vector<string>& opts = vector<string>())
{
    ofstream f(name + ".pst");
    f << "pcf" << endl
      << "* control data" << endl
      << "restart estimation" << endl
      << par_lines.size() << " " << obs_lines.size() << " 1 " << pi_lines.size() << " " << obs_groups.size() << endl
      << "1 1 single point 1 0 0" << endl
      << "5.0 2.0 0.3 0.03 10" << endl
      << "5.0 5.0 0.001" << endl
      << "0.1" << endl
      << "0 0.01 3 3 0.01 3" << endl
      << "0 0 0" << endl
      << "* parameter groups" << endl
      << "pg relative 0.01 0.0 switch 2.0 parabolic" << endl
      << "* parameter data" << endl;
    for (auto& l : par_lines) f << l << endl;
    for (auto& l : tied_lines) f << l << endl;
    f << "* observation groups" << endl;
    for (auto& l : obs_groups) f << l << endl;
    f << "* observation data" << endl;
    for (auto& l : obs_lines) f << l << endl;
    f << "* model command line" << endl
      << "echo" << endl
      << "* model input/output" << endl
      << "x.tpl x.dat" << endl
      << "y.ins y.dat" << endl;
    if (pi_lines.size() > 0)
    {
        f << "* prior information" << endl;
        for (auto& l : pi_lines) f << l << endl;
    }
    for (auto& l : opts) f << l << endl;
}

static void kt_load(Pest& p, const string& name, ofstream& frec)
{
    ifstream fin(name + ".pst");
    p.process_ctl_file(fin, name + ".pst", frec);
}

static void kt_cleanup(const string& name)
{
    for (auto& ext : { string(".pst"), string(".rec"), string("_perf.log"), string(".csv") })
        remove((name + ext).c_str());
}

// copying a Pest (or a ParamTransformSeq) shares the transform objects, so adding a fixed
// par through the copy changes the original.  this is what SQP::seek_feasible does (it
// means to change a throwaway copy) and what pestpp-da does with par cycle table values
static void test_shared_fixed_transform()
{
    cout << "[a copied scenario shares its fixed transform with the original]" << endl;
    string name = "selftest_kt_shared";
    kt_write_pst(name, { "p1 none relative 1.0 0.1 10.0 pg 1.0 0.0 1",
                         "p2 none relative 2.0 0.1 10.0 pg 1.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og" }, { "og" }, {});
    ofstream frec(name + ".rec");
    Pest p;
    kt_load(p, name, frec);
    {
        // the seek_feasible pattern: copy the scenario, take its transform seq, fix a par
        Pest copy = p;
        ParamTransformSeq pts = copy.get_base_par_tran_seq_4_mod();
        pts.get_fixed_ptr_4_mod()->insert("P2", 2.0);
    }
    Parameters pars = p.get_ctl_parameters();
    p.get_base_par_tran_seq().ctl2numeric_ip(pars);
    CHK(pars.find("P2") != pars.end(),
        "fixing P2 in a copied scenario leaves P2 adjustable in the original (SQP.cpp:5354, DaCycleDriver.cpp:216)");
    frec.close();
    kt_cleanup(name);
}

// prior info constraints in mou (feasibility sort) and sqp (ensemble violations) are worked
// out on numeric (log10) values for log dec vars, so log is taken twice.  pi1 is
// log10(x1) <= -0.5: x1 = 0.1 is feasible, x1 = 1 and x1 = 5 are not
static void test_pi_constraint_log_dec_var()
{
    cout << "[prior info constraints on log dec vars are evaluated in numeric space]" << endl;
    string name = "selftest_kt_pilog";
    kt_write_pst(name, { "x1 log factor 1.0 0.01 100.0 pg 1.0 0.0 1",
                         "x2 none relative 0.5 0.0 1.0 pg 1.0 0.0 1" },
                 {}, { "obj1 0.0 1.0 l_obj", "obj2 0.0 1.0 l_obj" }, { "l_obj", "l_pi" },
                 { "pi1 1.0 * log(x1) = -0.5 1.0 l_pi" });
    ofstream flog(name + "_perf.log");
    PerformanceLog pfm(flog);
    FileManager fm(name);
    ofstream& frec = fm.open_ofile_ext("rec");
    Pest p;
    kt_load(p, name, frec);
    OutputFileWriter ofw(fm, p);
    Constraints c(p, &fm, ofw, pfm);
    vector<string> dv_names{ "X1", "X2" };
    c.initialize(dv_names, numeric_limits<double>::max());
    // initialize also adds the dec var bounds as prior info constraints (_lb_x1, _ub_x1, ...),
    // and they go through the same evaluation
    const vector<string>& pinames = p.get_ctl_ordered_pi_names();
    CHK(find(pinames.begin(), pinames.end(), "PI1") != pinames.end() && c.num_pi_constraints() == 5,
        "pi1 plus the four dec var bound constraints are read: " + to_string(c.num_pi_constraints()));

    std::mt19937 rgen(11);
    vector<string> rnames{ "M0", "M1", "M2" };
    vector<string> onames{ "OBJ1", "OBJ2" };
    Eigen::MatrixXd om(3, 2);
    om << -1.0, -3.0,
          -2.0, -2.0,
          -3.0, -1.0;
    Eigen::MatrixXd dm(3, 2);
    dm << 0.1, 0.5,
          1.0, 0.5,
          5.0, 0.5;

    // mou: dp is held in numeric space, as pestpp-mou holds it
    {
        vector<string> obj_names{ "OBJ1", "OBJ2" }, obs_obj_names{ "OBJ1", "OBJ2" }, empty;
        map<string, double> obj_dir_mult;
        map<string, string> ppd_obj_to_sd;
        ParetoObjectives po(p, fm, &pfm);
        po.set_prob_pareto(false);
        po.set_pointers(obj_names, obs_obj_names, empty, empty, empty, obj_dir_mult, ppd_obj_to_sd);
        ObservationEnsemble op(&p, &rgen, om, rnames, onames);
        ParameterEnsemble dp(&p, &rgen, dm, rnames, dv_names);
        dp.transform_ip(ParameterEnsemble::transStatus::NUM);
        po.get_nsga2_pareto_dominance(0, op, dp, &c, false, false);
        // in numeric space x1 = 0.1 is -1, which fails the bound constraint x1 >= 0.01, and
        // x1 = 1 is 0, so log10 gives -inf and pi1 reads as met
        CHK(po.get_num_feasible() == 1,
            "mou: only x1 = 0.1 is feasible (in bounds and meets log10(x1) <= -0.5), got " +
            to_string(po.get_num_feasible()) + " feasible (MOEA.cpp:590)");
    }
    // sqp: the ensemble violations map moves the pars to numeric space itself
    {
        ObservationEnsemble oe(&p, &rgen, om, rnames, onames);
        ParameterEnsemble pe(&p, &rgen, dm, rnames, dv_names);
        map<string, map<string, double>> vmap = c.get_ensemble_violations_map(pe, oe);
        bool m1 = (vmap.find("M1") != vmap.end()) && (vmap.at("M1").find("PI1") != vmap.at("M1").end());
        CHK(m1, "sqp: x1 = 1 violates log10(x1) <= -0.5 (constraints.cpp:4004)");
        // x1 = 0.1 is inside its bounds [0.01, 100] and meets pi1, so nothing is violated.  in
        // numeric space it is -1, which fails the bound constraint x1 >= 0.01
        bool m0_clean = (vmap.find("M0") != vmap.end());
        string m0_list;
        if (m0_clean)
            for (auto& v : vmap.at("M0"))
                if ((v.first == "PI1") || (v.first.find("_LB_") == 0) || (v.first.find("_UB_") == 0))
                {
                    m0_clean = false;
                    m0_list += " " + v.first;
                }
        CHK(m0_clean, "sqp: x1 = 0.1 violates no prior info or bound constraint, got:" + m0_list + " (constraints.cpp:4004)");
    }
    for (const string& tag : { string("rec"), POP_SUM_TAG, ARC_SUM_TAG, ARC_TRIM_SUM_TAG })
    {
        fm.close_file(tag);
        remove(fm.build_filename(tag).c_str());
    }
    flog.close();
    kt_cleanup(name);
}

// the parent's effective bounds from a tied child ignore the tie ratio.  child = ratio *
// parent, so the child's lower bound limits the parent at child_lb / ratio
static void test_tied_effective_bounds()
{
    cout << "[tied effective bounds ignore the tie ratio]" << endl;
    string name = "selftest_kt_tied";
    // p2 = 10 * p1, p2 >= 50 so p1 >= 5.  p4 = 0.1 * p3, p4 >= 0.5 so p3 >= 5
    kt_write_pst(name, { "p1 none relative 10.0 1.0 100.0 pg 1.0 0.0 1",
                         "p2 tied relative 100.0 50.0 1000.0 pg 1.0 0.0 1",
                         "p3 none relative 10.0 1.0 100.0 pg 1.0 0.0 1",
                         "p4 tied relative 1.0 0.5 10.0 pg 1.0 0.0 1" },
                 { "p2 p1", "p4 p3" }, { "o1 1.0 1.0 og" }, { "og" }, {});
    ofstream frec(name + ".rec");
    Pest p;
    kt_load(p, name, frec);
    Parameters pars = p.get_ctl_parameters();
    pair<Parameters, Parameters> b = p.get_effective_ctl_lower_upper_bnd(pars);
    double lb1 = b.first.get_rec("P1"), lb3 = b.first.get_rec("P3");
    CHK(abs(lb1 - 5.0) < 1.0e-9, "ratio 10: p1 lower bound should be 5, got " + to_string(lb1) + " (Pest.cpp:1900)");
    CHK(abs(lb3 - 5.0) < 1.0e-9, "ratio 0.1: p3 lower bound should be 5, got " + to_string(lb3) + " (Pest.cpp:1900)");
    frec.close();
    kt_cleanup(name);
}

// the change limit check in the ies lambda tests puts fixed pars back in and checks them
// too.  a fixed par at 0 gives a zero scaling factor and the upgrade throws
static void test_chglim_fixed_zero()
{
    cout << "[change limits on an ensemble with a fixed par at 0]" << endl;
    string name = "selftest_kt_chglim";
    kt_write_pst(name, { "p1 none factor 1.0 0.1 10.0 pg 1.0 0.0 1",
                         "pf fixed factor 0.0 -1.0 1.0 pg 1.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og" }, { "og" }, {});
    ofstream flog(name + "_perf.log");
    PerformanceLog pfm(flog);
    ofstream frec(name + ".rec");
    Pest p;
    kt_load(p, name, frec);
    std::mt19937 rgen(3);
    vector<string> rnames{ "R0" }, vnames{ "P1" };
    Eigen::MatrixXd up(1, 1), last(1, 1);
    up << 1.5;
    last << 1.0;
    ParameterEnsemble pe(&p, &rgen, up, rnames, vnames);
    ParameterEnsemble other(&p, &rgen, last, rnames, vnames);
    bool threw = false;
    string what;
    try { pe.enforce_change_limits_and_bounds(&pfm, other); }
    catch (exception& e) { threw = true; what = e.what(); }
    CHK(!threw, "a 1.0 -> 1.5 move of p1 should pass with fixed pf = 0 in the control file" +
        (threw ? " - threw: " + what.substr(0, 120) : string("")) + " (Pest.cpp:1664)");
    frec.close();
    flog.close();
    kt_cleanup(name);
}

// the bound scaling skips a par within an absolute 0.001 of its bound, so a par whose whole
// range is below 1e-3 is clipped alone and the rest of the upgrade is not scaled back.  the
// same move in bigger units is scaled back along the upgrade
static void test_bound_tolerance_units()
{
    cout << "[bound scaling uses an absolute 0.001 tolerance]" << endl;
    string name = "selftest_kt_bndtol";
    kt_write_pst(name, { "p1 none relative 5.0e-5 1.0e-6 1.0e-4 pg 1.0 0.0 1",
                         "p2 none relative 5.0 1.0 10.0 pg 1.0 0.0 1",
                         "p3 none relative 0.5 0.01 1.0 pg 1.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og" }, { "og" }, {});
    ofstream flog(name + "_perf.log");
    PerformanceLog pfm(flog);
    ofstream frec(name + ".rec");
    Pest p;
    kt_load(p, name, frec);
    // the move that hits the bound goes 18x past it in both cases, so the whole upgrade
    // should be scaled by (ub - last) / (proposed - last) = 1/17
    double sf = 1.0 / 17.0;
    {
        // big units: p3 goes 0.5 -> 9.0 against ub 1.0
        Parameters up, last;
        up.insert("P3", 9.0); up.insert("P2", 6.0);
        last.insert("P3", 0.5); last.insert("P2", 5.0);
        p.enforce_par_limits(&pfm, up, last, false, true);
        CHK(abs(up.get_rec("P2") - (5.0 + sf)) < 1.0e-6,
            "big units: p2 is scaled back with the rest of the upgrade, got " + to_string(up.get_rec("P2")));
    }
    {
        // small units: p1 goes 5e-5 -> 9e-4 against ub 1e-4, the same move in other units
        Parameters up, last;
        up.insert("P1", 9.0e-4); up.insert("P2", 6.0);
        last.insert("P1", 5.0e-5); last.insert("P2", 5.0);
        p.enforce_par_limits(&pfm, up, last, false, true);
        CHK(abs(up.get_rec("P2") - (5.0 + sf)) < 1.0e-6,
            "small units: p2 should be scaled back the same way, got " + to_string(up.get_rec("P2")) + " (Pest.cpp:1768)");
    }
    frec.close();
    flog.close();
    kt_cleanup(name);
}

// per-realization fixed values are held in model space (scale and offset applied), but the
// 'base' entry is put in from the control file values without them
static void test_base_fixed_model_space()
{
    cout << "[the base realization's fixed values skip scale and offset]" << endl;
    string name = "selftest_kt_basefix";
    kt_write_pst(name, { "p1 none relative 1.0 0.0 10.0 pg 1.0 0.0 1",
                         "pf fixed relative 3.0 0.0 10.0 pg 2.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og" }, { "og" }, {});
    {
        ofstream f(name + ".csv");
        f << "real_name,p1,pf" << endl << "r0,1.5,4.0" << endl << "r1,2.0,5.0" << endl;
    }
    ofstream frec(name + ".rec");
    Pest p;
    kt_load(p, name, frec);
    std::mt19937 rgen(5);
    ParameterEnsemble pe(&p, &rgen);
    pe.from_csv(name + ".csv");
    string r0 = pe.get_real_names()[0];
    double v0 = -1.0, vb = -1.0;
    bool h0 = pe.get_fixed_info().get_fixed_value("PF", r0, v0);
    bool hb = pe.get_fixed_info().get_fixed_value("PF", BASE_REAL_NAME, vb);
    CHK(h0 && abs(v0 - 8.0) < 1.0e-9, "a realization's fixed value is held in model space (4 * scale 2 = 8), got " + to_string(v0));
    CHK(hb && abs(vb - 6.0) < 1.0e-9, "base fixed value should be in model space too (3 * scale 2 = 6), got " +
        to_string(vb) + " (Ensemble.cpp:3262)");
    frec.close();
    kt_cleanup(name);
}

// replacing one fixed par's values (the pestpp-da state transfer) clears every other fixed
// par's per-realization values
static void test_replace_fixed_wipes_others()
{
    cout << "[replacing one fixed par's values wipes the other fixed pars]" << endl;
    string name = "selftest_kt_replfix";
    kt_write_pst(name, { "p1 none relative 1.0 0.0 10.0 pg 1.0 0.0 1",
                         "pf1 fixed relative 3.0 0.0 10.0 pg 1.0 0.0 1",
                         "pf2 fixed relative 4.0 0.0 10.0 pg 1.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og" }, { "og" }, {});
    {
        ofstream f(name + ".csv");
        f << "real_name,p1,pf1,pf2" << endl << "r0,1.5,3.5,5.5" << endl << "r1,2.0,3.6,6.5" << endl;
    }
    ofstream frec(name + ".rec");
    Pest p;
    kt_load(p, name, frec);
    std::mt19937 rgen(5);
    ParameterEnsemble pe(&p, &rgen);
    pe.from_csv(name + ".csv");
    string r0 = pe.get_real_names()[0];
    double v = -1.0;
    CHK(pe.get_fixed_info().get_fixed_value("PF2", r0, v) && abs(v - 5.5) < 1.0e-9, "pf2 starts with its csv value 5.5");
    Eigen::MatrixXd mat(2, 1);
    mat << 9.0, 9.5;
    bool threw = false;
    try { pe.replace_col_vals_and_fixed(vector<string>{ "PF1" }, mat); }
    catch (exception& e) { threw = true; cout << "  threw: " << e.what() << endl; }
    CHK(!threw, "replace_col_vals_and_fixed for pf1 runs");
    v = -1.0;
    bool has = pe.get_fixed_info().get_fixed_value("PF2", r0, v);
    CHK(has && abs(v - 5.5) < 1.0e-9, "pf2 should keep its value 5.5 after pf1 is replaced, got " +
        (has ? to_string(v) : string("nothing")) + " (Ensemble.cpp:3525)");
    frec.close();
    kt_cleanup(name);
}

// SCALE = 0 is accepted: the model then always gets just the offset, and every model to ctl
// back-transform divides by 0.  the scale/offset checks read the values before they are set
static void test_scale_zero_accepted()
{
    cout << "[a par with scale 0 is accepted]" << endl;
    string name = "selftest_kt_scale0";
    kt_write_pst(name, { "p1 none relative 1.0 0.1 10.0 pg 0.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og" }, { "og" }, {});
    ofstream frec(name + ".rec");
    bool threw = false;
    try
    {
        Pest p;
        kt_load(p, name, frec);
        p.check_inputs(frec);
    }
    catch (exception&) { threw = true; }
    CHK(threw, "scale 0 for an adjustable par should be an input error (Pest.cpp:2984)");
    frec.close();
    kt_cleanup(name);
}


// ---- other high findings from the code review -----------------------------------------
// each of these showed the problem before its fix, so the problem cannot come back unnoticed

// a std_multiplier line in a .unc standard_deviation block is ignored, because the
// multiplier is reset for every line.  std 1 with a multiplier of 2 is a variance of 4
static void test_unc_std_multiplier()
{
    cout << "[the std_multiplier line in a .unc standard_deviation block]" << endl;
    string fname = "selftest_kt_stdmlt.unc";
    {
        ofstream f(fname);
        f << "START STANDARD_DEVIATION" << endl
          << "std_multiplier 2.0" << endl
          << "p1 1.0" << endl
          << "p2 0.5" << endl
          << "END STANDARD_DEVIATION" << endl;
    }
    Covariance cov;
    vector<string> names;
    cov.from_uncertainty_file(fname, names);
    Eigen::MatrixXd d = cov.e_ptr()->toDense();
    CHK(d.rows() == 2, "two pars read from the std block, got " + to_string(d.rows()));
    if (d.rows() == 2)
    {
        CHK(abs(d(0, 0) - 4.0) < 1.0e-10,
            "std 1 with std_multiplier 2 should be a variance of 4, got " + to_string(d(0, 0)) + " (covariance.cpp:1626)");
        CHK(abs(d(1, 1) - 1.0) < 1.0e-10,
            "std 0.5 with std_multiplier 2 should be a variance of 1, got " + to_string(d(1, 1)) + " (covariance.cpp:1626)");
    }
    // the multiplier applies to the whole block, so it can come after the entries too
    {
        ofstream f(fname);
        f << "START STANDARD_DEVIATION" << endl
          << "p1 1.0" << endl
          << "std_multiplier 3.0" << endl
          << "p2 0.5" << endl
          << "END STANDARD_DEVIATION" << endl;
    }
    Covariance cov2;
    vector<string> names2;
    cov2.from_uncertainty_file(fname, names2);
    Eigen::MatrixXd d2 = cov2.e_ptr()->toDense();
    CHK((d2.rows() == 2) && (abs(d2(0, 0) - 9.0) < 1.0e-10) && (abs(d2(1, 1) - 2.25) < 1.0e-10),
        "std_multiplier 3 listed after p1 still applies to p1 (9) and p2 (2.25)");
    remove(fname.c_str());
}

// the empirical prior covariance (ies_use_empirical_prior) is the mean of the squared
// values, not the variance.  values 9, 10, 11 have a variance of 1 (n-1) or 2/3 (n)
static void test_empirical_prior_variance()
{
    cout << "[the empirical diagonal covariance from an ensemble]" << endl;
    string name = "selftest_kt_empvar";
    kt_write_pst(name, { "p1 none relative 10.0 0.0 20.0 pg 1.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og" }, { "og" }, {});
    ofstream frec(name + ".rec");
    Pest p;
    kt_load(p, name, frec);
    std::mt19937 rgen(1);
    Eigen::MatrixXd m(3, 1);
    m << 9.0, 10.0, 11.0;
    ParameterEnsemble pe(&p, &rgen, m, { "R0", "R1", "R2" }, { "P1" });
    Covariance cov = pe.get_diagonal_cov_matrix();
    double v = cov.e_ptr()->coeff(0, 0);
    CHK((abs(v - 1.0) < 1.0e-10) || (abs(v - 2.0 / 3.0) < 1.0e-10),
        "values 9, 10, 11 should give a variance of 1 (or 2/3), got " + to_string(v) + " (Ensemble.cpp:575)");
    frec.close();
    kt_cleanup(name);
}

// stack-based chances store the offset for a greater_than constraint with the wrong sign.
// the offset is added to the simulated value (get_constraint_map, the .rei files, opt's
// convergence check), so it has to be the shifted value minus the simulated value, as the
// fosm path stores it.  stack values 10..19, sim 15, risk 0.95: a less_than constraint
// shifts to the high end of the stack, a greater_than one to the low end (10)
static void test_stack_gt_offset_sign()
{
    cout << "[stack-based chance offset for a greater_than constraint]" << endl;
    string name = "selftest_kt_stackgt";
    kt_write_pst(name, { "x1 none relative 0.5 0.0 1.0 pg 1.0 0.0 1",
                         "u1 none relative 1.0 0.5 1.5 pu 1.0 0.0 1" },
                 {}, { "cl 20.0 1.0 l_c", "cg 0.0 1.0 g_c" }, { "l_c", "g_c" }, {},
                 { "++opt_risk(0.95)", "++opt_stack_size(5)", "++opt_dec_var_groups(pg)" });
    {
        // kt_write_pst writes one par group, so add pu by hand
        ifstream fin(name + ".pst");
        stringstream ss;
        string line;
        while (getline(fin, line))
        {
            if (line == "2 2 1 0 2")
                line = "2 2 2 0 2";
            ss << line << endl;
            if (line == "pg relative 0.01 0.0 switch 2.0 parabolic")
                ss << "pu relative 0.01 0.0 switch 2.0 parabolic" << endl;
        }
        fin.close();
        ofstream fout(name + ".pst");
        fout << ss.str();
    }
    ofstream flog(name + "_perf.log");
    PerformanceLog pfm(flog);
    FileManager fm(name);
    ofstream& frec = fm.open_ofile_ext("rec");
    Pest p;
    kt_load(p, name, frec);
    OutputFileWriter ofw(fm, p);
    Constraints c(p, &fm, ofw, pfm);
    vector<string> dv_names{ "X1" };
    c.initialize(dv_names, numeric_limits<double>::max());
    CHK(c.get_use_chance() && !c.get_use_fosm(), "stack-based chances are in use");

    std::mt19937 rgen(3);
    vector<string> rnames, onames{ "CL", "CG" };
    Eigen::MatrixXd sm(10, 2);
    for (int i = 0; i < 10; i++)
    {
        rnames.push_back("S" + to_string(i));
        sm(i, 0) = 10.0 + i;
        sm(i, 1) = 10.0 + i;
    }
    ObservationEnsemble stack(&p, &rgen, sm, rnames, onames);
    Observations sim;
    sim.insert("CL", 15.0);
    sim.insert("CG", 15.0);
    Observations shifted = c.get_chance_shifted_constraints(sim, stack, 0.95);
    CHK(abs(shifted.get_rec("CG") - 10.0) < 1.0e-10, "greater_than constraint shifts to the low end of the stack (10), got " +
        to_string(shifted.get_rec("CG")));
    // the +chance.rei file holds sim + offset for each constraint.  (get_constraint_map uses
    // the same offset, but recomputes the shift from the stack runs, which this test has none of)
    Parameters pars = p.get_ctl_parameters();
    c.write_res_files(sim, pars, "kt", 0);
    map<string, double> modelled;
    {
        ifstream fin(fm.build_filename("0.kt+chance.rei", false));
        string line;
        while (getline(fin, line))
        {
            vector<string> tokens;
            pest_utils::tokenize(pest_utils::upper_cp(line), tokens);
            if ((tokens.size() >= 4) && ((tokens[0] == "CL") || (tokens[0] == "CG")))
                pest_utils::convert_ip(tokens[3], modelled[tokens[0]]);
        }
    }
    CHK((modelled.find("CL") != modelled.end()) && (abs(modelled["CL"] - shifted.get_rec("CL")) < 1.0e-6),
        "less_than: sim + offset is the shifted value " + to_string(shifted.get_rec("CL")) + ", got " + to_string(modelled["CL"]));
    CHK((modelled.find("CG") != modelled.end()) && (abs(modelled["CG"] - 10.0) < 1.0e-6),
        "greater_than: sim + offset should be the shifted value 10, got " + to_string(modelled["CG"]) + " (constraints.cpp:1883)");
    fm.close_file("rec");
    flog.close();
    vector<string> to_remove;
    for (auto& f : filesystem::directory_iterator("."))
    {
        string fn = f.path().filename().string();
        if (fn.find(name) == 0)
            to_remove.push_back(fn);
    }
    for (auto& fn : to_remove)
        remove(fn.c_str());
}

#ifndef _WIN32
// the serial run manager: a run stopped by an observer's STOP_BATCH (or by pest.stp) is
// stored as a good run with every output at the no-data value.  and the stop is never
// cleared, so the next batch with the same observer runs nothing
static void test_serial_stopped_run()
{
    cout << "[serial run manager: a run stopped mid-run, and the batch after it]" << endl;
    const string tpl = "selftest_kt_stop.tpl", inp = "selftest_kt_stop.in", ins = "selftest_kt_stop.ins",
        out = "selftest_kt_stop.out", script = "selftest_kt_stop.sh", stor = "selftest_kt_stop.rns",
        flag = "selftest_kt_stop.flag";
    { ofstream f(tpl); f << "ptf ~" << endl << "~ p1     ~" << endl; }
    { ofstream f(ins); f << "pif ~" << endl << "l1 !o1!" << endl; }
    // the model: the first run takes long enough to be stopped, the later ones do not
    { ofstream f(script); f << "if [ ! -f " << flag << " ]; then touch " << flag << "; sleep 3; fi" << endl
                            << "cp " << inp << " " << out << endl; }
    remove(flag.c_str());
    vector<string> par_names{ "P1" }, obs_names{ "O1" };
    bool stop_now = true;
    {
        RunManagerSerial rm(vector<string>{ "sh " + script }, vector<string>{ tpl }, vector<string>{ inp },
            vector<string>{ ins }, vector<string>{ out }, stor, filesystem::current_path().string(), 1,
            false, "", 1, false, false);
        rm.initialize(par_names, obs_names);
        auto t0 = std::chrono::system_clock::now();
        rm.set_progress_observer([&](const RunProgress&)
        {
            std::chrono::duration<double> el = std::chrono::system_clock::now() - t0;
            return (stop_now && el.count() > 0.5) ? RunAction::STOP_BATCH : RunAction::CONTINUE;
        });
        Parameters pars;
        pars.insert("P1", 1.5);
        int id = rm.add_run(pars);
        rm.run();
        Parameters rp;
        Observations ro;
        bool ok = rm.get_run(id, rp, ro);
        CHK(!ok, "a run stopped before its model finished should not be a good run, got a good run with o1 = " +
            (ro.find("O1") != ro.end() ? to_string(ro.get_rec("O1")) : string("none")) + " (RunManagerSerial.cpp:217)");

        // the next batch: the observer says carry on now, but it is the same observer
        stop_now = false;
        rm.reinitialize();
        int id2 = rm.add_run(pars);
        rm.run();
        bool ok2 = rm.get_run(id2, rp, ro);
        CHK(ok2 && (ro.find("O1") != ro.end()) && (abs(ro.get_rec("O1") - 1.5) < 1.0e-6),
            "the batch after a STOP_BATCH should run when the observer says carry on (RunManagerSerial.cpp:165)");
    }
    for (const string& f : { tpl, inp, ins, out, script, stor, flag, string("run.info"), string("selftest_kt_stop.rnf") })
        remove(f.c_str());
}
#endif

// panther: a STOP_BATCH is never cleared by begin_batch() (RunManagerAbstract.h:243 says it
// is), so through the api the next run_slice() breaks before listening and the batch loop
// spins forever.  port 0 binds any free port
struct PantherStopProbe : public RunManagerPanther
{
    using RunManagerPanther::RunManagerPanther;
    void request_stop() { progress_stop_requested = true; }
    bool stop_requested() const { return progress_stop_requested; }
};
static void test_panther_stop_batch_cleared()
{
    cout << "[panther: a STOP_BATCH is cleared when the next batch begins]" << endl;
    string rmr = "selftest_kt_pstop.rmr", stor = "selftest_kt_pstop.rns";
    {
        ofstream frmr(rmr);
        PantherStopProbe pm(stor, "0", frmr, 1, 1.15, 100.0, 1.0e30, false);
        Parameters ip;
        ip.insert("P1", 1.0);
        Observations io;
        io.insert("O1", 1.0);
        pm.initialize(ip, io);
        pm.request_stop();
        pm.begin_batch();
        CHK(!pm.stop_requested(), "begin_batch() should clear an earlier STOP_BATCH (RunManagerPanther.cpp:986)");
    }
    remove(rmr.c_str());
    remove(stor.c_str()); remove("selftest_kt_pstop.rnf");
}

#ifndef _WIN32
#include <sys/resource.h>
// cpu seconds this process has used so far (user + system)
static double kt_process_cpu_sec()
{
    rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return ru.ru_utime.tv_sec + ru.ru_utime.tv_usec * 1.0e-6 + ru.ru_stime.tv_sec + ru.ru_stime.tv_usec * 1.0e-6;
}

// a free tcp port on this machine, for a master to listen on
static string kt_free_port()
{
    w_init();
    int s = (int)::socket(AF_INET, SOCK_STREAM, 0);
    sockaddr_in addr;
    memset(&addr, 0, sizeof(addr));
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_ANY);
    addr.sin_port = 0;
    ::bind(s, (sockaddr*)&addr, sizeof(addr));
    socklen_t len = sizeof(addr);
    ::getsockname(s, (sockaddr*)&addr, &len);
    w_close(s);
    return to_string(ntohs(addr.sin_port));
}

// a stand-in panther agent on its own thread. it answers the master's start-up messages the
// way a real agent does, takes the first run it is given and then goes quiet with its socket
// still open, the way an agent on a host that has frozen does. with send_partial it first
// sends part of a run-finished message, the way an agent on a host that loses power part way
// through sending its results does. it stays quiet until stop() is called
struct KtSilentAgent
{
    int sock = -1;
    atomic<bool> got_run{ false }, partial_sent{ false }, quit{ false };
    thread t;
    KtSilentAgent(const string& port, bool send_partial)
    {
        w_init();
        sock = (int)::socket(AF_INET, SOCK_STREAM, 0);
        sockaddr_in addr;
        memset(&addr, 0, sizeof(addr));
        addr.sin_family = AF_INET;
        addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
        addr.sin_port = htons((unsigned short)stoi(port));
        if (::connect(sock, (sockaddr*)&addr, sizeof(addr)) != 0) { w_close(sock); sock = -1; return; }
        t = thread([this, send_partial]()
        {
            char d = '\0';
            while (!quit)
            {
                NetPackage in;
                if (in.recv(sock).first <= 0) return;
                NetPackage::PackType ty = in.get_type();
                if (ty == NetPackage::PackType::REQ_RUNDIR)
                {
                    string dir = "kt_silent_agent";
                    NetPackage(NetPackage::PackType::RUNDIR, 0, 0, "").send(sock, dir.c_str(), dir.size());
                }
                else if (ty == NetPackage::PackType::REQ_LINPACK)
                    NetPackage(NetPackage::PackType::LINPACK, 0, 0, "").send(sock, &d, 0);
                else if (ty == NetPackage::PackType::START_RUN)
                {
                    got_run = true;
                    if (send_partial)
                    {
                        // the first 10 bytes of a run-finished message, and then nothing
                        int a = -1, b = -1;
                        if (hmac_loopback_pair(a, b))
                        {
                            vector<double> vals(10, 1.0);
                            NetPackage(NetPackage::PackType::RUN_FINISHED, in.get_group_id(), in.get_run_id(), "")
                                .send(a, vals.data(), vals.size() * sizeof(double));
                            int8_t buf[10];
                            int64_t n = 10;
                            w_recvall(b, buf, &n);
                            n = 10;
                            w_sendall(sock, buf, &n);
                            w_close(a); w_close(b);
                            partial_sent = true;
                        }
                    }
                    break;
                }
            }
            while (!quit)
                this_thread::sleep_for(chrono::milliseconds(20));
        });
    }
    void stop()
    {
        quit = true;
        if (sock >= 0) { w_close(sock); sock = -1; }
        if (t.joinable()) t.join();
    }
    ~KtSilentAgent() { stop(); }
};

// panther: an agent that stops answering mid-run, with its socket still open, has to be
// noticed by its missed pings.  the check for a missed ping looks at a copy of the master's
// fd list rather than at what select() returned, so it never fires
// (RunManagerPanther.cpp:1478).  pinged every second here, so after 5 quiet seconds at least
// 3 pings have gone unanswered.  the same batch shows how much cpu the master burns while
// it waits on the one run: the wait is a select() with a 250 microsecond timeout and a look
// for pest.stp every pass (RunManagerPanther.cpp:1540)
static void test_panther_missed_pings()
{
    cout << "[panther: an agent that goes quiet mid-run misses its pings, and the master waits without spinning]" << endl;
    string rmr = "selftest_kt_pping.rmr", stor = "selftest_kt_pping.rns";
    {
        ofstream frmr(rmr);
        string port = kt_free_port();
        RunManagerPanther pm(stor, port, frmr, 1, 1.15, 100.0, 1.0e30, false, vector<string>(), vector<string>(), 10, 10, true, 1);
        Parameters ip;
        ip.insert("P1", 1.0);
        Observations io;
        io.insert("O1", 1.0);
        pm.initialize(ip, io);
        KtSilentAgent agent(port, false);
        CHK(agent.sock >= 0, "the stand-in agent connected to the master on port " + port);
        pm.add_run(ip);
        pm.begin_batch();
        auto t0 = chrono::steady_clock::now();
        auto since = [](chrono::steady_clock::time_point t) { return chrono::duration<double>(chrono::steady_clock::now() - t).count(); };
        while ((!agent.got_run) && (since(t0) < 10.0))
            pm.run_slice(0.05);
        CHK(agent.got_run, "the stand-in agent was given the run");
        auto t1 = chrono::steady_clock::now();
        double cpu0 = kt_process_cpu_sec();
        while (since(t1) < 5.0)
            pm.run_slice(0.05);
        double wall = since(t1), cpu = kt_process_cpu_sec() - cpu0;
        cout << "  master cpu while waiting: " << cpu << " s in " << wall << " s" << endl;
        int fails = -1;
        string state;
        for (auto& ws : pm.get_worker_states())
            if (ws.work_dir == "kt_silent_agent") { fails = ws.n_failed_pings; state = ws.state; }
        CHK(fails >= 3, "an agent quiet for 5 s with a 1 s ping should have missed at least 3 pings, the master counts " +
            to_string(fails) + " (state " + state + ") (RunManagerPanther.cpp:1478)");
        CHK(cpu < 0.25 * wall, "the master waiting on one run should be mostly idle, it used " + to_string(cpu) +
            " cpu seconds in " + to_string(wall) + " s (RunManagerPanther.cpp:1540)");
        pm.end_batch();
        agent.stop();
    }
    remove(rmr.c_str());
    remove(stor.c_str()); remove("selftest_kt_pping.rnf");
}

// panther_max_missed_pings: an agent that goes quiet mid-run with its socket still open is
// dropped after that many missed pings in a row, and its run goes back in the queue without
// counting as a failure.  pinged every second and the limit set to 3, the agent here should
// be gone within a few seconds
static void test_panther_drop_after_missed_pings()
{
    cout << "[panther: an agent quiet for panther_max_missed_pings pings is dropped and its run requeued]" << endl;
    {
        PestppOptions o;
        o.set_defaults();
        CHK(o.get_panther_max_missed_pings() == 10, "panther_max_missed_pings defaults to 10, got " + to_string(o.get_panther_max_missed_pings()));
        CHK(o.set_option("PANTHER_MAX_MISSED_PINGS", "5") == PestppOptions::ARG_STATUS::ARG_ACCEPTED && o.get_panther_max_missed_pings() == 5,
            "panther_max_missed_pings(5) is accepted");
        CHK(o.set_option("PANTHER_MAX_MISSED_PINGS", "0") == PestppOptions::ARG_STATUS::ARG_INVALID,
            "panther_max_missed_pings(0) is refused");
    }
    string rmr = "selftest_kt_pdrop.rmr", stor = "selftest_kt_pdrop.rns";
    {
        ofstream frmr(rmr);
        string port = kt_free_port();
        RunManagerPanther pm(stor, port, frmr, 1, 1.15, 100.0, 1.0e30, false, vector<string>(), vector<string>(), 10, 10, true, 1);
        CHK(pm.get_max_missed_pings() == 10, "the master's missed ping limit starts at 10");
        pm.set_max_missed_pings(3);
        Parameters ip;
        ip.insert("P1", 1.0);
        Observations io;
        io.insert("O1", 1.0);
        pm.initialize(ip, io);
        KtSilentAgent agent(port, false);
        CHK(agent.sock >= 0, "the stand-in agent connected to the master on port " + port);
        int run_id = pm.add_run(ip);
        pm.begin_batch();
        auto since = [](chrono::steady_clock::time_point t) { return chrono::duration<double>(chrono::steady_clock::now() - t).count(); };
        auto t0 = chrono::steady_clock::now();
        while ((!agent.got_run) && (since(t0) < 10.0))
            pm.run_slice(0.05);
        CHK(agent.got_run, "the stand-in agent was given the run");
        auto present = [&]()
        {
            for (auto& ws : pm.get_worker_states())
                if (ws.work_dir == "kt_silent_agent") return true;
            return false;
        };
        auto t1 = chrono::steady_clock::now();
        while (present() && (since(t1) < 15.0))
            pm.run_slice(0.05);
        double took = since(t1);
        CHK(!present(), "an agent quiet for 3 pings a second apart should be dropped, it is still there after " + to_string(took) + " s");
        vector<PantherRunState> rs = pm.get_run_states(vector<int>{ run_id });
        CHK(rs.size() == 1 && rs[0].status == PantherRunStatus::QUEUED && rs[0].n_failures == 0,
            "its run is back in the queue, not counted as failed (status " + (rs.empty() ? string("none") : to_string((int)rs[0].status)) + ")");
        pm.end_batch();
        agent.stop();
    }
    remove(rmr.c_str());
    remove(stor.c_str()); remove("selftest_kt_pdrop.rnf");
}

// panther: an agent whose host dies part way through sending a message leaves the master
// in a blocking recv() (network_wrapper.cpp:399).  without a timeout the master waits for
// ever and the batch hangs.  panther_recv_timeout_secs (default 120) limits how long a recv()
// waits for the rest of a message; set to 2 s here, the master should give up on the agent
// after about 2 s, drop it and put its run back in the queue.  if the master does not come
// back, the test closes the agent's socket after 8 s, so the selftest itself never hangs
static void test_panther_partial_message()
{
    cout << "[panther: a half-sent message from one agent stops the master only for panther_recv_timeout_secs]" << endl;
    {
        PestppOptions o;
        o.set_defaults();
        CHK(o.get_panther_recv_timeout_secs() == 120, "panther_recv_timeout_secs defaults to 120, got " + to_string(o.get_panther_recv_timeout_secs()));
        CHK(o.set_option("PANTHER_RECV_TIMEOUT_SECS", "30") == PestppOptions::ARG_STATUS::ARG_ACCEPTED && o.get_panther_recv_timeout_secs() == 30,
            "panther_recv_timeout_secs(30) is accepted");
        CHK(o.set_option("PANTHER_RECV_TIMEOUT_SECS", "0") == PestppOptions::ARG_STATUS::ARG_ACCEPTED && o.get_panther_recv_timeout_secs() == 0,
            "panther_recv_timeout_secs(0) turns it off");
        CHK(o.set_option("PANTHER_RECV_TIMEOUT_SECS", "-5") == PestppOptions::ARG_STATUS::ARG_INVALID,
            "a negative panther_recv_timeout_secs is refused");
    }
    string rmr = "selftest_kt_ppart.rmr", stor = "selftest_kt_ppart.rns";
    {
        ofstream frmr(rmr);
        string port = kt_free_port();
        RunManagerPanther pm(stor, port, frmr, 1, 1.15, 100.0, 1.0e30, false, vector<string>(), vector<string>(), 10, 10, true, 1);
        Parameters ip;
        ip.insert("P1", 1.0);
        Observations io;
        io.insert("O1", 1.0);
        pm.initialize(ip, io);
        CHK(pm.get_recv_timeout_secs() == 120, "the master's recv timeout starts at 120 s");
        pm.set_recv_timeout_secs(2);
        KtSilentAgent agent(port, true);
        CHK(agent.sock >= 0, "the stand-in agent connected to the master on port " + port);
        int run_id = pm.add_run(ip);
        pm.begin_batch();
        auto since = [](chrono::steady_clock::time_point t) { return chrono::duration<double>(chrono::steady_clock::now() - t).count(); };
        // the backstop, started before the batch: 8 s after the half message goes out, close
        // the agent's socket, which lets a stuck recv() go
        atomic<bool> done{ false };
        thread backstop([&]()
        {
            auto tb = chrono::steady_clock::now();
            while (!done && !agent.partial_sent && (since(tb) < 20.0))
                this_thread::sleep_for(chrono::milliseconds(20));
            tb = chrono::steady_clock::now();
            while (!done && (since(tb) < 8.0))
                this_thread::sleep_for(chrono::milliseconds(20));
            if (!done)
                agent.stop();
        });
        // the longest single run_slice() from the moment the half message is out
        double longest = 0.0;
        bool seen_partial = false;
        auto t0 = chrono::steady_clock::now(), t1 = t0;
        while (since(t0) < 20.0)
        {
            auto ts = chrono::steady_clock::now();
            pm.run_slice(0.05);
            if (agent.partial_sent)
            {
                if (!seen_partial) { seen_partial = true; t1 = chrono::steady_clock::now(); }
                longest = max(longest, since(ts));
                if (since(t1) > 3.0) break;
            }
        }
        done = true;
        backstop.join();
        CHK(seen_partial, "the stand-in agent took the run and sent part of its results");
        CHK(longest < 4.0, "with one agent's message half sent and a 2 s timeout, the master should come back in about 2 s, the longest run_slice() took " +
            to_string(longest) + " s (network_wrapper.cpp:399)");
        bool still_there = false;
        for (auto& ws : pm.get_worker_states())
            if (ws.work_dir == "kt_silent_agent") still_there = true;
        CHK(!still_there, "the agent that went quiet part way through a message is dropped");
        vector<PantherRunState> rs = pm.get_run_states(vector<int>{ run_id });
        CHK(rs.size() == 1 && rs[0].status == PantherRunStatus::QUEUED && rs[0].n_failures == 0,
            "its run is back in the queue, not counted as failed (status " + (rs.empty() ? string("none") : to_string((int)rs[0].status)) + ")");
        pm.end_batch();
        agent.stop();
    }
    remove(rmr.c_str());
    remove(stor.c_str()); remove("selftest_kt_ppart.rnf");
}

// the serial run manager waits for each model run in a loop with no sleep in it, looking for
// pest.stp every pass (RunManagerSerial.cpp:85), so it burns a whole core for as long as
// the model runs.  the model here just sleeps for 3 s
static void test_serial_wait_cpu()
{
    cout << "[serial run manager: waiting on a model run uses little cpu]" << endl;
    const string tpl = "selftest_kt_scpu.tpl", inp = "selftest_kt_scpu.in", ins = "selftest_kt_scpu.ins",
        out = "selftest_kt_scpu.out", script = "selftest_kt_scpu.sh", stor = "selftest_kt_scpu.rns";
    { ofstream f(tpl); f << "ptf ~" << endl << "~ p1     ~" << endl; }
    { ofstream f(ins); f << "pif ~" << endl << "l1 !o1!" << endl; }
    { ofstream f(script); f << "sleep 3" << endl << "cp " << inp << " " << out << endl; }
    vector<string> par_names{ "P1" }, obs_names{ "O1" };
    {
        RunManagerSerial rm(vector<string>{ "sh " + script }, vector<string>{ tpl }, vector<string>{ inp },
            vector<string>{ ins }, vector<string>{ out }, stor, filesystem::current_path().string(), 1,
            false, "", 1, false, false);
        rm.initialize(par_names, obs_names);
        Parameters pars;
        pars.insert("P1", 1.5);
        int id = rm.add_run(pars);
        auto t0 = chrono::steady_clock::now();
        double cpu0 = kt_process_cpu_sec();
        rm.run();
        double wall = chrono::duration<double>(chrono::steady_clock::now() - t0).count(), cpu = kt_process_cpu_sec() - cpu0;
        cout << "  serial cpu while waiting: " << cpu << " s in " << wall << " s" << endl;
        Parameters rp;
        Observations ro;
        CHK(rm.get_run(id, rp, ro), "the 3 s model run finished");
        CHK(cpu < 0.25 * wall, "waiting on a 3 s model run should be mostly idle, the run manager used " + to_string(cpu) +
            " cpu seconds in " + to_string(wall) + " s (RunManagerSerial.cpp:85)");
    }
    for (const string& f : { tpl, inp, ins, out, script, stor, string("run.info"), string("selftest_kt_scpu.rnf") })
        remove(f.c_str());
}
#endif


// a secondary marker that is not on the line a line advance moved to is an error.  it used
// to start the instruction line over, so the line advance ran again and the marker was
// searched for further down the file, and a later match was read with no error
static void test_secondary_marker_after_line_advance()
{
    cout << "[instruction file: a secondary marker after a line advance searches that line only]" << endl;
    const string ins_name = "selftest_kt_secmark.ins", out_name = "selftest_kt_secmark.out";
    {
        ofstream f(out_name);
        f << "x" << endl << "a 1.0" << endl << "c" << endl << "b 2.0" << endl << "z" << endl;
    }
    auto read_o1 = [&](const string& ins_line, double& v) -> bool
    {
        { ofstream f(ins_name); f << "pif ~" << endl << ins_line << endl; }
        InstructionFile ins(ins_name);
        try { v = ins.read_output_file(out_name).get_rec("O1"); }
        catch (const exception&) { return false; }
        return true;
    };
    double v = -12345.0;
    // l2 moves to "a 1.0", which has no b on it
    bool read = read_o1("l2 ~b~ !o1!", v);
    CHK(!read, "l2 ~b~ should be an error when b is not on that line, got o1 = " + to_string(v) + " (model_interface.cpp:1648)");
    // the marker on the line the advance moved to still reads
    v = -12345.0;
    CHK(read_o1("l4 ~b~ !o1!", v) && (abs(v - 2.0) < 1.0e-10), "l4 ~b~ reads b's 2.0, got " + to_string(v));
    // and further along the same line
    v = -12345.0;
    CHK(read_o1("l2 ~a~ !o1!", v) && (abs(v - 1.0) < 1.0e-10), "l2 ~a~ reads a's 1.0, got " + to_string(v));
    // two markers at the start of the line: if the second is not on the line the first was
    // found on, the search moves on to the next line with the first (as it always has)
    { ofstream f(out_name); f << "a x" << endl << "a b 3.0" << endl; }
    v = -12345.0;
    CHK(read_o1("~a~ ~b~ !o1!", v) && (abs(v - 3.0) < 1.0e-10), "~a~ ~b~ moves on to the line with both, got " + to_string(v));
    remove(ins_name.c_str());
    remove(out_name.c_str());
}


// lets a test run the csv pre-read step, which is protected
struct CsvProbe : public ParameterEnsemble
{
    using ParameterEnsemble::ParameterEnsemble;
    pair<map<string, int>, map<string, int>> p_prepare_csv(const vector<string>& names, ifstream& csv, bool forgive)
    {
        return prepare_csv(names, csv, forgive);
    }
};

// a csv ensemble with a realization name used twice.  from_csv sizes the matrix from the
// names it found (held in a map, so the repeat counts once) and then writes every csv row
// into it, so the last row lands past the end of the matrix before the row count is checked.
// running from_csv on that file would corrupt memory, so this runs only the pre-read step
// (prepare_csv) and checks the matrix size from_csv would get from it.  the same for a
// transposed csv (ies_csv_by_reals false) with a repeated column name
static void test_csv_dup_real_names()
{
    cout << "[a csv ensemble with a repeated realization name is caught before it is read]" << endl;
    string name = "selftest_kt_csvdup";
    kt_write_pst(name, { "p1 none relative 1.0 -10.0 10.0 pg 1.0 0.0 1",
                         "p2 none relative 2.0 -10.0 10.0 pg 1.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og" }, { "og" }, {});
    ofstream frec(name + ".rec");
    Pest p;
    kt_load(p, name, frec);
    std::mt19937 rgen(1);
    string rcsv = name + ".byreal.csv", vcsv = name + ".byvar.csv";
    {
        ofstream f(rcsv);
        f << "real_name,p1,p2" << endl << "r0,1.0,2.0" << endl << "r1,1.1,2.1" << endl << "r0,1.2,2.2" << endl;
    }
    {
        ofstream f(vcsv);
        f << "name,r0,r1,r0" << endl << "p1,1.0,1.1,1.2" << endl << "p2,2.0,2.1,2.2" << endl;
    }
    // what from_csv would size the matrix to (num_reals), and how many rows / columns
    // of values it then writes
    auto pre_read = [&](const string& csv_name, bool by_reals, size_t& nmat, size_t& nreal, string& msg)
    {
        p.get_pestpp_options_ptr()->set_ies_csv_by_reals(by_reals);
        nmat = 0;
        nreal = 0;
        try
        {
            CsvProbe pe(&p, &rgen);
            ifstream csv(csv_name);
            auto info = pe.p_prepare_csv(p.get_ctl_ordered_par_names(), csv, false);
            nmat = by_reals ? info.second.size() : info.first.size();
            nreal = pe.get_real_names().size();
            return false;
        }
        catch (const exception& e)
        {
            msg = e.what();
            return true;
        }
    };
    size_t nmat_r, nreal_r, nmat_v, nreal_v;
    string msg_r, msg_v;
    bool raised_r = pre_read(rcsv, true, nmat_r, nreal_r, msg_r);
    bool raised_v = pre_read(vcsv, false, nmat_v, nreal_v, msg_v);
    p.get_pestpp_options_ptr()->set_ies_csv_by_reals(true);

    CHK(raised_r || nreal_r == 3, "by reals: the pre-read keeps all 3 realization names, got " + to_string(nreal_r));
    CHK(raised_v || nreal_v == 3, "by vars: the pre-read keeps all 3 realization names, got " + to_string(nreal_v));
    bool safe_r = raised_r || nmat_r == nreal_r;
    bool safe_v = raised_v || nmat_v == nreal_v;
    CHK(safe_r, "a csv with realization name r0 on two rows should raise an error before the rows are read; got no error "
        "and a " + to_string(nmat_r) + "-row matrix for " + to_string(nreal_r) + " csv rows, so from_csv writes a row past its end "
        "(Ensemble.cpp:3040, 2326)");
    CHK(safe_v, "a transposed csv with realization name r0 in two columns should raise an error before it is read; got no "
        "error and a " + to_string(nmat_v) + "-row matrix for " + to_string(nreal_v) + " csv columns, so from_csv writes a row "
        "past its end (Ensemble.cpp:3042, 2400)");
    // once the pre-read is safe, from_csv can be run and must raise an error
    for (auto& c : { make_pair(rcsv, safe_r), make_pair(vcsv, safe_v) })
    {
        if (!c.second)
            continue;
        p.get_pestpp_options_ptr()->set_ies_csv_by_reals(c.first == rcsv);
        bool fc_raised = false;
        try
        {
            ParameterEnsemble pe(&p, &rgen);
            pe.from_csv(c.first);
        }
        catch (const exception&)
        {
            fc_raised = true;
        }
        p.get_pestpp_options_ptr()->set_ies_csv_by_reals(true);
        CHK(fc_raised, "from_csv raises an error for a repeated realization name in " + c.first);
    }
    frec.close();
    remove(rcsv.c_str());
    remove(vcsv.c_str());
    kt_cleanup(name);
}

// a transposed par csv (ies_csv_by_reals false) with a row for a par that is not in the
// control file.  the reader looks the row name up with var_map[name], which hands back
// column 0 for a name it does not know, so that row's values are written over the first
// par's values with no error
static void test_csv_by_vars_unknown_row()
{
    cout << "[a transposed csv row for a par not in the control file does not overwrite another par]" << endl;
    string name = "selftest_kt_csvbyvar";
    kt_write_pst(name, { "p1 none relative 1.0 -1000.0 1000.0 pg 1.0 0.0 1",
                         "p2 none relative 2.0 -1000.0 1000.0 pg 1.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og" }, { "og" }, {}, { "++ies_csv_by_reals(false)" });
    ofstream frec(name + ".rec");
    Pest p;
    kt_load(p, name, frec);
    CHK(!p.get_pestpp_options().get_ies_csv_by_reals(), "++ies_csv_by_reals(false) was read");
    std::mt19937 rgen(1);
    string good_csv = name + ".good.csv", bad_csv = name + ".bad.csv";
    {
        ofstream f(good_csv);
        f << "name,r0,r1,r2" << endl << "p1,1.0,1.1,1.2" << endl << "p2,2.0,2.1,2.2" << endl;
    }
    {
        ofstream f(bad_csv);
        f << "name,r0,r1,r2" << endl << "p1,1.0,1.1,1.2" << endl << "oldpar,100.0,100.1,100.2" << endl
          << "p2,2.0,2.1,2.2" << endl;
    }
    // the largest difference between the p1 / p2 values read and the ones in the csv
    auto read_err = [&](const string& csv_name, double& p1_err, double& p1_got, string& msg)
    {
        p1_err = -1.0;
        p1_got = 0.0;
        try
        {
            ParameterEnsemble pe(&p, &rgen);
            pe.from_csv(csv_name);
            const vector<string>& vn = pe.get_var_names();
            int i1 = (int)(find(vn.begin(), vn.end(), "P1") - vn.begin());
            int i2 = (int)(find(vn.begin(), vn.end(), "P2") - vn.begin());
            const Eigen::MatrixXd& m = *pe.get_eigen_ptr();
            if ((i1 >= (int)vn.size()) || (i2 >= (int)vn.size()) || (m.rows() != 3))
                return 1.0e30;
            double p2_err = 0.0;
            p1_err = 0.0;
            for (int r = 0; r < 3; r++)
            {
                p1_err = max(p1_err, abs(m(r, i1) - (1.0 + 0.1 * r)));
                p2_err = max(p2_err, abs(m(r, i2) - (2.0 + 0.1 * r)));
            }
            p1_got = m(0, i1);
            return p2_err;
        }
        catch (const exception& e)
        {
            msg = e.what();
            return -1.0;
        }
    };
    double p1_err_good, p1_got_good, p1_err_bad, p1_got_bad;
    string msg_good, msg_bad;
    double p2_err_good = read_err(good_csv, p1_err_good, p1_got_good, msg_good);
    double p2_err_bad = read_err(bad_csv, p1_err_bad, p1_got_bad, msg_bad);
    CHK((p2_err_good >= 0.0) && (p2_err_good < 1.0e-10) && (p1_err_good < 1.0e-10),
        "transposed csv without the extra row reads p1 and p2 right" + (msg_good.empty() ? string("") : ": " + msg_good));
    // right: either an error is raised for the unknown row, or p1 and p2 keep their own values
    bool raised = p2_err_bad < 0.0;
    CHK(raised || (p2_err_bad < 1.0e-10), "the extra row leaves p2 alone");
    CHK(raised || (p1_err_bad < 1.0e-10),
        "a row 'oldpar' not in the control file should raise an error or be skipped; p1 of the first realization "
        "should be 1.0, got " + to_string(p1_got_bad) + " (oldpar's value) with no error (Ensemble.cpp:2386)");
    frec.close();
    remove(good_csv.c_str());
    remove(bad_csv.c_str());
    kt_cleanup(name);
}

// '#' comment lines are counted when working out a line's place in a section.  the control
// data lines and the par / tied split in parameter data go by that place, so a comment
// moves the noptmax line out of its slot (noptmax keeps its default) and pushes the last
// par line into the tied records
static void test_ctl_comment_line_position()
{
    cout << "[comment lines in the control file do not shift the lines read by position]" << endl;
    string name = "selftest_kt_ctlcomment";
    // ctl_comment / par_comment: put a comment just before the noptmax line, or between the
    // first and second par lines
    auto write_pst = [&](bool ctl_comment, bool par_comment)
    {
        ofstream f(name + ".pst");
        f << "pcf" << endl
          << "* control data" << endl
          << "restart estimation" << endl
          << "3 1 1 0 1" << endl
          << "1 1 single point 1 0 0" << endl
          << "5.0 2.0 0.3 0.03 10" << endl
          << "5.0 5.0 0.001" << endl
          << "0.1" << endl;
        if (ctl_comment)
            f << "# solver settings" << endl;
        f << "7 0.01 3 3 0.01 3" << endl
          << "0 0 0" << endl
          << "* parameter groups" << endl
          << "pg relative 0.01 0.0 switch 2.0 parabolic" << endl
          << "* parameter data" << endl
          << "p1 none relative 1.0 0.1 10.0 pg 1.0 0.0 1" << endl;
        if (par_comment)
            f << "# the rest of the pars" << endl;
        f << "p2 none relative 2.0 0.1 10.0 pg 1.0 0.0 1" << endl
          << "p3 none relative 3.0 0.1 10.0 pg 1.0 0.0 1" << endl
          << "* observation groups" << endl
          << "og" << endl
          << "* observation data" << endl
          << "o1 1.0 1.0 og" << endl
          << "* model command line" << endl
          << "echo" << endl
          << "* model input/output" << endl
          << "x.tpl x.dat" << endl
          << "y.ins y.dat" << endl;
    };
    // load the file: noptmax, the par names read and whether p3 was made a tied par
    auto load = [&](int& noptmax, vector<string>& pnames, bool& p3_tied, string& msg)
    {
        noptmax = -999;
        pnames.clear();
        p3_tied = false;
        stringstream cap;
        streambuf* old = cout.rdbuf(cap.rdbuf());
        try
        {
            ofstream frec(name + ".rec");
            Pest p;
            kt_load(p, name, frec);
            noptmax = p.get_control_info().noptmax;
            pnames = p.get_ctl_ordered_par_names();
            p3_tied = p.get_base_par_tran_seq().get_tied_ptr()->get_items().count("P3") > 0;
        }
        catch (const exception& e)
        {
            msg = e.what();
        }
        cout.rdbuf(old);
    };
    vector<string> want{ "P1", "P2", "P3" };
    int nopt;
    vector<string> pnames;
    bool p3_tied;
    string msg;

    write_pst(false, false);
    load(nopt, pnames, p3_tied, msg);
    CHK(nopt == 7, "no comments: noptmax read as 7, got " + to_string(nopt) + (msg.empty() ? "" : ": " + msg));
    CHK((pnames == want) && !p3_tied, "no comments: pars p1, p2, p3 read, none tied");

    msg.clear();
    write_pst(true, false);
    load(nopt, pnames, p3_tied, msg);
    CHK(nopt == 7, "a '#' line before the noptmax line in '* control data' should be skipped; noptmax should be 7, got "
        + to_string(nopt) + (msg.empty() ? "" : " (" + msg + ")") + " (Pest.cpp:600, 811)");

    msg.clear();
    write_pst(false, true);
    load(nopt, pnames, p3_tied, msg);
    string got;
    for (auto& n : pnames)
        got += n + " ";
    CHK(msg.empty() && (pnames == want) && !p3_tied,
        "a '#' line inside '* parameter data' should be skipped; pars should be P1 P2 P3 with none tied, got '" + got
        + "'" + (p3_tied ? " with P3 tied" : "") + (msg.empty() ? "" : ", error: " + msg) + " (Pest.cpp:600, 879)");
    kt_cleanup(name);
}


// mou sbx: the two children for a dec var should sit on either side of the parents'
// midpoint, one near each parent.  the second child uses the same formula as the first
// (minus betaq where it should be plus), so both land at or below the midpoint
static void test_sbx_second_child()
{
    cout << "[mou sbx puts both children below the parents' midpoint]" << endl;
    ofstream flog("selftest_kt_sbx_perf.log");
    PerformanceLog pfm(flog);
    FileManager fm;
    Pest p; p.set_defaults();
    OutputFileWriter ofw(fm, p);
    MouProbe mou(p, fm, ofw, &pfm, nullptr);

    // parents 0.4 and 0.6 in [0,1], eta 10, rnd 0.5: betaq is about 1, so the children
    // should be about 0.4 and 0.6
    pair<double, double> c = mou.p_sbx_children(0.4, 0.6, 0.0, 1.0, 10.0, 0.5);
    CHK(abs(c.first - 0.4) < 0.01, "sbx first child is near the lower parent 0.4, got " + to_string(c.first));
    CHK((c.second >= 0.0) && (c.second <= 1.0), "sbx second child is inside the bounds, got " + to_string(c.second));
    CHK(c.second > 0.5, "sbx second child should be above the parents' midpoint 0.5 (about 0.6), got "
        + to_string(c.second) + " (MOEA.cpp:6979)");

    // a smaller rnd spreads the children less, but still one each side of the midpoint
    pair<double, double> d = mou.p_sbx_children(0.4, 0.6, 0.0, 1.0, 10.0, 0.3);
    CHK(d.first < 0.5, "sbx first child with rnd 0.3 is below the midpoint, got " + to_string(d.first));
    CHK(abs((d.first + d.second) - 1.0) < 1.0e-6, "sbx children with rnd 0.3 should be symmetric about the "
        "midpoint (sum 1.0), got " + to_string(d.first) + " and " + to_string(d.second) + " (MOEA.cpp:6979)");
    flog.close();
    remove("selftest_kt_sbx_perf.log");
}

// mou simplex: the new member should be the reflection of the worst member through the
// centroid of the rest, centroid + f * (centroid - worst).  the code stores only
// f * (centroid - worst), leaving out the centroid, so the new member lands near zero and
// gets clamped to a bound.  driven through the public generation calls, so the private
// generate_simplex_population() is reached the way a real run reaches it
static void test_simplex_reflection()
{
    cout << "[mou simplex stores a step instead of a reflected point]" << endl;
    string name = "selftest_kt_simplex";
    {
        ofstream f(name + ".pst");
        f << "pcf" << endl
          << "* control data" << endl
          << "restart estimation" << endl
          << "1 2 1 0 1" << endl
          << "1 1 single point 1 0 0" << endl
          << "5.0 2.0 0.3 0.03 10" << endl
          << "5.0 5.0 0.001" << endl
          << "0.1" << endl
          << "1 0.01 3 3 0.01 3" << endl
          << "0 0 0" << endl
          << "* parameter groups" << endl
          << "pg relative 0.01 0.0 switch 2.0 parabolic" << endl
          << "* parameter data" << endl
          << "x none relative 50.0 10.0 100.0 pg 1.0 0.0 1" << endl
          << "* observation groups" << endl
          << "greater_obj" << endl
          << "* observation data" << endl
          << "o1 0.0 1.0 greater_obj" << endl
          << "o2 0.0 1.0 greater_obj" << endl
          << "* model command line" << endl
          << "echo" << endl
          << "* model input/output" << endl
          << "x.tpl x.dat" << endl
          << "y.ins y.dat" << endl
          << "++mou_generator(simplex)" << endl
          << "++mou_population_size(4)" << endl
          << "++mou_dv_population_file(" << name << ".dv_pop.csv)" << endl
          << "++mou_simplex_reflections(1)" << endl
          << "++mou_simplex_factors(1.0)" << endl
          << "++mou_simplex_mutation(false)" << endl;
        // both objectives are maximized and both just equal x, so the order is strict:
        // 40 is the worst member and the centroid of the other three is 50
        ofstream d(name + ".dv_pop.csv");
        d << "real_name,x" << endl
          << "m40,40.0" << endl
          << "m45,45.0" << endl
          << "m50,50.0" << endl
          << "m55,55.0" << endl;
    }
    auto model = [](Parameters& pars, Observations& obs)
    {
        obs.update_rec("O1", pars.get_rec("X"));
        obs.update_rec("O2", pars.get_rec("X"));
    };
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    string where = "startup";
    double got = -1.0;
    int nnew = -1;
    bool ok = false;
    string err;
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
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::MOU, frec);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        MOEA mou(p, fm, ofw, &pfm, &rm);
        where = "initialize";
        mou.initialize();
        where = "generate";
        mou.advance_generation();
        GenerationContext ctx(&p, mou.get_rand_gen_ptr());
        mou.generate_generation(ctx);
        nnew = ctx.new_dp.shape().first;
        if (nnew > 0)
        {
            ctx.new_dp.transform_ip(ParameterEnsemble::transStatus::CTL);
            got = ctx.new_dp.get_var_vector("X")[0];
        }
        ok = true;
        fm.close_file("rec");
        flog.close();
    }
    catch (const exception& e)
    {
        err = e.what();
    }
    cout.rdbuf(old);
    CHK(ok, "simplex setup ran through " + where + (err.empty() ? string() : ": " + err));
    CHK(nnew == 1, "one reflection with one factor gives one new member, got " + to_string(nnew));
    CHK(abs(got - 60.0) < 1.0e-6, "simplex member should be centroid 50 + 1.0 * (50 - worst 40) = 60, got "
        + to_string(got) + " (the step 10, clamped to the lower bound) (MOEA.cpp:5834)");

    vector<string> to_remove;
    for (auto& f : filesystem::directory_iterator("."))
    {
        string fn = f.path().filename().string();
        if (fn.find(name) == 0)
            to_remove.push_back(fn);
    }
    for (auto& fn : to_remove)
        remove(fn.c_str());
}

// a small mou problem driven through the public api only (initialize, advance_generation,
// generate_generation): two dec vars x1 and x2, one adjustable par u1 that is not a dec var
// (bounds 5 to 15) and one fixed par f1 that has a different value for each member of the dv
// population file.  the initial population is run in process, one generation of children is
// made, and the children (and any error from making them) are handed to check
static void kt_mou_one_generation(const string& name, const string& gen, const vector<string>& opts,
    std::function<void(ParameterEnsemble&, const string&)> check)
{
    int num_members = 8;
    {
        ofstream f(name + ".pst");
        f << "pcf" << endl
          << "* control data" << endl
          << "restart estimation" << endl
          << "4 2 2 0 1" << endl
          << "1 1 single point 1 0 0" << endl
          << "5.0 2.0 0.3 0.03 10" << endl
          << "5.0 5.0 0.001" << endl
          << "0.1" << endl
          << "1 0.01 3 3 0.01 3" << endl
          << "0 0 0" << endl
          << "* parameter groups" << endl
          << "dv relative 0.01 0.0 switch 2.0 parabolic" << endl
          << "pu relative 0.01 0.0 switch 2.0 parabolic" << endl
          << "* parameter data" << endl
          << "x1 none relative 0.5 0.0 1.0 dv 1.0 0.0 1" << endl
          << "x2 none relative 0.5 0.0 1.0 dv 1.0 0.0 1" << endl
          << "u1 none relative 10.0 5.0 15.0 pu 1.0 0.0 1" << endl
          << "f1 fixed relative 3.0 1.0 20.0 pu 1.0 0.0 1" << endl
          << "* observation groups" << endl
          << "l_obj" << endl
          << "* observation data" << endl
          << "obj1 0.0 1.0 l_obj" << endl
          << "obj2 0.0 1.0 l_obj" << endl
          << "* model command line" << endl
          << "echo" << endl
          << "* model input/output" << endl
          << "x.tpl x.dat" << endl
          << "y.ins y.dat" << endl
          << "++opt_dec_var_groups(dv)" << endl
          << "++mou_population_size(" << num_members << ")" << endl
          << "++mou_generator(" << gen << ")" << endl
          << "++mou_dv_population_file(" << name << ".dv.csv)" << endl;
        for (auto& o : opts)
            f << o << endl;
    }
    {
        // every member different in every column, so crossover always has something to do
        ofstream f(name + ".dv.csv");
        f << "real_name,x1,x2,u1,f1" << endl;
        for (int i = 0; i < num_members; i++)
            f << "m" << i << "," << 0.1 + 0.1 * i << "," << 0.85 - 0.1 * i << "," << 6.0 + i << "," << 2.0 + i << endl;
    }
    auto model = [](Parameters& pars, Observations& obs)
    {
        double x1 = pars.get_rec("X1"), x2 = pars.get_rec("X2");
        obs.update_rec("OBJ1", x1);
        obs.update_rec("OBJ2", 1.0 - x1 + x2);
    };
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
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
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::MOU, frec);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        MOEA mou(p, fm, ofw, &pfm, &rm);
        mou.initialize();
        // the parents must carry the per-member f1 values and the u1 column, or the
        // checks below show nothing
        ParameterEnsemble* dp = mou.get_dp_ptr();
        vector<string> dvars = dp->get_var_names();
        bool has_u1 = find(dvars.begin(), dvars.end(), "U1") != dvars.end();
        double f1_m3 = -1.0;
        bool parent_f1 = dp->get_fixed_info().get_fixed_value("F1", "M3", f1_m3);
        mou.advance_generation();
        GenerationContext ctx(&p, mou.get_rand_gen_ptr());
        string err;
        try
        {
            mou.generate_generation(ctx);
        }
        catch (const exception& e)
        {
            err = e.what();
        }
        cout.rdbuf(old);
        CHK(has_u1, name + ": the parent population holds the non dec var column u1");
        CHK(parent_f1 && (abs(f1_m3 - 5.0) < 1.0e-10),
            name + ": parent m3 carries its own fixed f1 = 5 from the dv population file, got " + to_string(f1_m3));
        check(ctx.new_dp, err);
    }
    catch (const exception& e)
    {
        cout.rdbuf(old);
        CHK(false, name + ": mou setup failed: " + string(e.what()));
    }
    cout.rdbuf(old);
    // everything the test and the library wrote starts with the name
    error_code ec;
    vector<std::filesystem::path> to_remove;
    for (auto& de : std::filesystem::directory_iterator(".", ec))
        if (de.path().filename().string().rfind(name, 0) == 0)
            to_remove.push_back(de.path());
    for (auto& pth : to_remove)
        std::filesystem::remove(pth, ec);
}

// mou children lose the per-member fixed par values.  in generate_sbx_population only the
// second child of each pair gets an entry in the fixed info, and generate_population joins the
// second and later generators with the base Ensemble::append_other_rows, which does not carry
// fixed info at all.  queueing the next generation then throws "rname ... not in fixed_info"
static void test_mou_child_fixed_info()
{
    cout << "[mou children keep the fixed par values of their parents]" << endl;
    // the children with no f1 value, and what asking for their fixed values throws
    auto missing_f1 = [](ParameterEnsemble& kids, vector<string>& missing, string& thrown)
    {
        for (auto& rname : kids.get_real_names())
        {
            double v;
            if (!kids.get_fixed_info().get_fixed_value("F1", rname, v))
                missing.push_back(rname);
        }
        // what the run queue and the shuffle step call for each member
        for (auto& rname : kids.get_real_names())
        {
            try
            {
                kids.get_fixed_info().get_real_fixed_values(rname);
            }
            catch (const exception& e)
            {
                thrown = e.what();
                break;
            }
        }
    };
    // sbx alone: one generator, so no append - this is the first child problem by itself
    kt_mou_one_generation("selftest_kt_mfix_sbx", "sbx", { "++mou_mutation_probability(0.0)" },
        [&](ParameterEnsemble& kids, const string& err)
        {
            CHK(err.empty(), "sbx: children made without an error, got: " + err);
            CHK(kids.shape().first == 8, "sbx: 8 children made, got " + to_string(kids.shape().first));
            vector<string> missing;
            string thrown;
            missing_f1(kids, missing, thrown);
            string first = missing.size() > 0 ? missing[0] : string("none");
            CHK(missing.empty(),
                "sbx: every child has a fixed f1 value from its parent, got " + to_string(missing.size()) +
                " of " + to_string(kids.shape().first) + " without one (first: " + first +
                "), and asking for its values throws: " + thrown + " (MOEA.cpp:6286)");
        });
    // pm then de: each generator fills the fixed info for all of its own children, so any
    // child left without one was lost when the de children were appended
    kt_mou_one_generation("selftest_kt_mfix_pmde", "pm,de", {},
        [&](ParameterEnsemble& kids, const string& err)
        {
            CHK(err.empty(), "pm,de: children made without an error, got: " + err);
            int n_pm = 0, n_de = 0, pm_ok = 0, de_ok = 0;
            for (auto& rname : kids.get_real_names())
            {
                double v;
                bool has = kids.get_fixed_info().get_fixed_value("F1", rname, v);
                string lname = pest_utils::lower_cp(rname);
                if (lname.find("pm") != string::npos)
                {
                    n_pm++;
                    if (has) pm_ok++;
                }
                else
                {
                    n_de++;
                    if (has) de_ok++;
                }
            }
            CHK((n_pm == 4) && (n_de == 4), "pm,de: 4 pm and 4 de children, got " + to_string(n_pm) + " and " + to_string(n_de));
            CHK(pm_ok == n_pm, "pm,de: every pm child (the first generator) has a fixed f1 value, got " +
                to_string(pm_ok) + " of " + to_string(n_pm));
            CHK(de_ok == n_de,
                "pm,de: every de child (the second generator) has a fixed f1 value, got " + to_string(de_ok) +
                " of " + to_string(n_de) + " - the base class append drops them (MOEA.cpp:4404)");
        });
}

// pm and sbx take their columns from dp, which also holds adjustable pars that are not dec
// vars, but build the bounds from the dec vars only.  Parameters operator[] gives 0 for a
// name it does not hold, so those columns get bounds of 0 and 0: pm divides by zero (nan) and
// sbx clamps to 0, which enforce_bounds then moves to the lower bound
static void test_mou_non_dec_var_bounds()
{
    cout << "[mou pm and sbx keep non dec var columns finite and off the bounds]" << endl;
    // pm with every column mutated, so u1 is always touched
    kt_mou_one_generation("selftest_kt_mbnd_pm", "pm", { "++mou_mutation_probability(1.0)" },
        [&](ParameterEnsemble& kids, const string& err)
        {
            CHK(err.empty(), "pm: children made without an error, got: " + err);
            kids.transform_ip(ParameterEnsemble::transStatus::CTL);
            Eigen::MatrixXd u = kids.get_eigen(vector<string>(), vector<string>{ "U1" });
            Eigen::MatrixXd x = kids.get_eigen(vector<string>(), vector<string>{ "X1", "X2" });
            bool x_ok = x.allFinite() && (x.minCoeff() >= 0.0) && (x.maxCoeff() <= 1.0);
            CHK(x_ok, "pm: dec vars x1 and x2 stay finite and inside 0 to 1");
            int n_bad = 0;
            for (int i = 0; i < u.rows(); i++)
                if (!std::isfinite(u(i, 0)))
                    n_bad++;
            CHK(n_bad == 0,
                "pm: the non dec var u1 stays finite in every child, got " + to_string(n_bad) + " of " +
                to_string(u.rows()) + " not finite (first value " + to_string(u(0, 0)) + ") (MOEA.cpp:6029, 6771)");
        });
    // sbx with crossover on every column and no gauss mutation after it.  the parents hold u1
    // from 6 to 13, so a proper crossover inside 5 to 15 puts no child exactly on 5
    kt_mou_one_generation("selftest_kt_mbnd_sbx", "sbx",
        { "++mou_crossover_probability(1.0)", "++mou_mutation_probability(0.0)" },
        [&](ParameterEnsemble& kids, const string& err)
        {
            CHK(err.empty(), "sbx: children made without an error, got: " + err);
            kids.transform_ip(ParameterEnsemble::transStatus::CTL);
            Eigen::MatrixXd u = kids.get_eigen(vector<string>(), vector<string>{ "U1" });
            Eigen::MatrixXd x = kids.get_eigen(vector<string>(), vector<string>{ "X1", "X2" });
            bool x_ok = x.allFinite() && (x.minCoeff() >= 0.0) && (x.maxCoeff() <= 1.0);
            CHK(x_ok, "sbx: dec vars x1 and x2 stay finite and inside 0 to 1");
            int n_on_lb = 0;
            for (int i = 0; i < u.rows(); i++)
                if (u(i, 0) == 5.0)
                    n_on_lb++;
            CHK(n_on_lb < u.rows(),
                "sbx: the non dec var u1 is crossed inside its 5 to 15 bounds, got " + to_string(n_on_lb) +
                " of " + to_string(u.rows()) + " children pinned at the lower bound 5 (crossed with bounds 0 and 0) (MOEA.cpp:6236, 6970)");
        });
}


// ---- glm problems from the code review ------------------------------------------------

// a jacobian with known values, so the upgrade can be worked out by hand
struct KtJacProbe : public Jacobian
{
    using Jacobian::Jacobian;
    void set_known(const vector<string>& obs, const vector<string>& pars, const Eigen::MatrixXd& m,
        const Parameters& base_pars)
    {
        base_sim_obs_names = obs;
        base_numeric_par_names = pars;
        matrix = m.sparseView();
        base_numeric_parameters = base_pars;
    }
};

// glm_normal_form(prior): the upgrade should solve
//   (JtQJ + Cp^-1 + lambda I) u = JtQ r - Cp^-1 (p - p0)
// with r = obs - sim.  the code adds lambda+1 to every entry of the normal matrix (a matrix of
// ones, not the identity), adds +Cp^-1 (p - p0) instead of taking it away, and scales the
// singular values by lambda again after the matrix already has it.  two pars, two obs, J and
// Cp chosen so JtQJ + Cp^-1 is diagonal: diag(4.25, 2)
static void test_glm_prior_normal_form()
{
    cout << "[glm_normal_form(prior) builds the upgrade from the right normal equations]" << endl;
    string name = "selftest_kt_glmprior";
    kt_write_pst(name, { "p1 none relative 1.0 -100.0 100.0 pg 1.0 0.0 1",
                         "p2 none relative 2.0 -100.0 100.0 pg 1.0 0.0 1" },
                 {}, { "o1 0.0 1.0 og", "o2 0.0 1.0 og" }, { "og" }, {},
                 { "++glm_normal_form(prior)", "++jac_scale(false)" });
    ofstream flog(name + "_perf.log");
    PerformanceLog pfm(flog);
    FileManager fm(name);
    ofstream& frec = fm.open_ofile_ext("rec");
    fm.open_ofile_ext("svd");
    Pest p;
    kt_load(p, name, frec);
    OutputFileWriter ofw(fm, p);
    CHK(p.get_pestpp_options().get_glm_normal_form() == PestppOptions::GLMNormalForm::PRIOR,
        "glm_normal_form(prior) is read from the control file");

    vector<string> pnames{ "P1", "P2" };
    vector<string> onames{ "O1", "O2" };
    Eigen::MatrixXd jm(2, 2);
    jm << 2.0, 0.0,
          0.0, 1.0;
    // prior variances 4 and 1, so Cp^-1 = diag(0.25, 1)
    Eigen::VectorXd var(2);
    var << 4.0, 1.0;
    Eigen::MatrixXd cpd = var.asDiagonal();
    Covariance parcov(pnames, cpd.sparseView(), Mat::MatType::DIAGONAL);
    Eigen::MatrixXd cp_inv = var.cwiseInverse().asDiagonal();
    Eigen::MatrixXd n_mat = jm.transpose() * jm + cp_inv;

    Parameters p0 = p.get_ctl_parameters();
    ObjectiveFunc obj_func(&p.get_ctl_observations(), &p.get_ctl_observation_info(), &p.get_prior_info());
    KtJacProbe jac(fm);
    std::mt19937 rgen(1);
    QSqrtMatrix q_sqrt(&p.get_ctl_observation_info(), &p.get_prior_info());
    DynamicRegularization regul;
    regul.set_defaults();

    // the upgrade the code gives for base pars, residuals (obs - sim) and lambda
    auto upgrade = [&](const Parameters& base, const Eigen::VectorXd& r, double lambda)
    {
        jac.set_known(onames, pnames, jm, base);
        SVDSolver svd(p, fm, &obj_func, p.get_base_par_tran_seq(), jac, ofw, &pfm, parcov, &rgen);
        svd.set_svd_package(PestppOptions::EIGEN);
        Parameters frozen, upgrade_pars, del_pars, grad_pars;
        svd.calc_lambda_upgrade_vec_JtQJ(jac, q_sqrt, regul, r, onames, base, frozen, lambda,
            upgrade_pars, del_pars, grad_pars);
        Eigen::VectorXd u(2);
        u << del_pars.get_rec("P1"), del_pars.get_rec("P2");
        return u;
    };
    auto vstr = [](const Eigen::VectorXd& v)
    {
        stringstream ss;
        ss << "(" << v(0) << ", " << v(1) << ")";
        return ss.str();
    };

    // 1. at p = p0, lambda 0, r = (1, 1): u = (JtQJ + Cp^-1)^-1 JtQ r = (2/4.25, 1/2).
    // no damping at all, so nothing should be added to the matrix
    {
        Eigen::VectorXd r(2);
        r << 1.0, 1.0;
        Eigen::VectorXd right = n_mat.inverse() * (jm.transpose() * r);
        Eigen::VectorXd u = upgrade(p0, r, 0.0);
        CHK(u.allFinite(), "prior form upgrade is finite at p = p0");
        CHK((u - right).cwiseAbs().maxCoeff() < 1.0e-8,
            "lambda 0 at p = p0: upgrade should be (JtQJ + Cp^-1)^-1 JtQr = " + vstr(right) +
            ", got " + vstr(u) + " (a matrix of ones is added to the normal matrix) (SVDSolver.cpp:691)");
    }

    // 2. lambda 1, r = (1, 0), p = p0: the normal matrix is diagonal, so lambda (which only
    // damps the diagonal) cannot couple the pars.  only p1 has any data pull, so p2 must not
    // move, and p1 moves 2 / (4.25 + 1)
    {
        Eigen::VectorXd r(2);
        r << 1.0, 0.0;
        double lambda = 1.0;
        Eigen::VectorXd u = upgrade(p0, r, lambda);
        CHK(abs(u(1)) < 1.0e-8,
            "lambda 1: off-diagonal entries of the normal matrix are not changed by lambda, so p2 "
            "(no data pull, at its prior mean) should not move, got " + vstr(u) + " (SVDSolver.cpp:691)");
        double right_u1 = 2.0 / (n_mat(0, 0) + lambda);
        CHK(abs(u(0) - right_u1) < 1.0e-8,
            "lambda 1: p1 upgrade should be JtQr / (4.25 + lambda) = " + to_string(right_u1) +
            " with lambda added once, got " + to_string(u(0)) + " (SVDSolver.cpp:691, 721)");
    }

    // 3. zero residual, p moved off p0 by (1, -1), lambda 0: only the prior pulls, so the
    // upgrade is -(JtQJ + Cp^-1)^-1 Cp^-1 (p - p0) and it moves p back toward p0
    {
        Parameters moved = p0;
        moved.update_rec("P1", p0.get_rec("P1") + 1.0);
        moved.update_rec("P2", p0.get_rec("P2") - 1.0);
        Eigen::VectorXd dp(2);
        dp << 1.0, -1.0;
        Eigen::VectorXd r = Eigen::VectorXd::Zero(2);
        Eigen::VectorXd right = -1.0 * (n_mat.inverse() * (cp_inv * dp));
        Eigen::VectorXd u = upgrade(moved, r, 0.0);
        CHK(u.dot(dp) < 0.0,
            "zero residual with p - p0 = (1, -1): the upgrade should move p toward p0 "
            "(u . (p - p0) < 0), got u = " + vstr(u) + " (SVDSolver.cpp:707)");
        CHK((u - right).cwiseAbs().maxCoeff() < 1.0e-8,
            "zero residual with p - p0 = (1, -1): upgrade should be -(JtQJ + Cp^-1)^-1 Cp^-1 (p - p0) = " +
            vstr(right) + ", got " + vstr(u) + " (SVDSolver.cpp:707)");
    }

    fm.close_file("svd");
    fm.close_file("rec");
    flog.close();
    remove((name + ".svd").c_str());
    kt_cleanup(name);
}

// the api's pestpp_set_par_vector goes through GlmAdapter::set_current_parameters to
// GLM::set_current_parameters, which only sets the pars on cur_run.  the outputs from the old
// pars stay marked valid, so the next jacobian_prepare() skips the base run and the jacobian
// is worked out against outputs that belong to other pars.  model: o1 = p1, o2 = p2
static void test_glm_set_pars_keeps_old_obs()
{
    cout << "[glm set_current_parameters marks the old outputs as stale]" << endl;
    string name = "selftest_kt_glmsetpar";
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
          << "p1 none relative 1.0 -100.0 100.0 pg 1.0 0.0 1" << endl
          << "p2 none relative 2.0 -100.0 100.0 pg 1.0 0.0 1" << endl
          << "* observation groups" << endl
          << "og" << endl
          << "* observation data" << endl
          << "o1 0.0 1.0 og" << endl
          << "o2 0.0 1.0 og" << endl
          << "* model command line" << endl
          << "echo" << endl
          << "* model input/output" << endl
          << "x.tpl x.dat" << endl
          << "y.ins y.dat" << endl;
    }
    // counts the model runs that really happen
    int n_model_calls = 0;
    auto model = [&n_model_calls](Parameters& pars, Observations& obs)
    {
        n_model_calls++;
        obs.update_rec("O1", pars.get_rec("P1"));
        obs.update_rec("O2", pars.get_rec("P2"));
    };
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    string where = "startup";
    try
    {
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        // the rec and the restart file, as pestpp-glm opens them
        fm.open_default_files(false);
        ofstream& frec = fm.rec_ofstream();
        Pest p;
        {
            ifstream fin(name + ".pst");
            p.process_ctl_file(fin, name + ".pst", frec);
        }
        p.check_inputs(frec);
        OutputFileWriter ofw(fm, p);
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::GLM, frec);
        InProcessRunManager rm(name + ".rns", model);
        {
            GLM glm(p, fm, ofw, &pfm, &rm);
            where = "initialize";
            glm.initialize();
            where = "first jacobian";
            n_model_calls = 0;
            glm.jacobian_prepare(false);
            glm.jacobian_run();
            glm.jacobian_process();
            int n1 = n_model_calls;
            vector<string> onames{ "O1", "O2" }, pnames{ "P1", "P2" };
            Eigen::MatrixXd j1 = glm.get_base_jacobian().get_matrix(onames, pnames).toDense();
            bool valid1 = glm.get_current_run().obs_valid();

            // what pestpp_set_par_vector does: change the current pars by name
            where = "set_current_parameters";
            Parameters moved = glm.get_current_parameters();
            moved.update_rec("P1", 5.0);
            moved.update_rec("P2", -3.0);
            glm.set_current_parameters(moved);
            bool valid2 = glm.get_current_run().obs_valid();

            // the base run is queued either way, but with the old outputs filled in, so it
            // is only really run when the outputs are marked stale (Jacobian_1to1.cpp:166)
            where = "second jacobian";
            n_model_calls = 0;
            glm.jacobian_prepare(false);
            glm.jacobian_run();
            glm.jacobian_process();
            int n2 = n_model_calls;
            Eigen::MatrixXd j2 = glm.get_base_jacobian().get_matrix(onames, pnames).toDense();

            cout.rdbuf(old);
            CHK(n1 == 3, "first jacobian runs the model for the base plus one per par, 3 runs, got " + to_string(n1));
            CHK(valid1, "after the first jacobian the current outputs are valid");
            CHK(abs(j1(0, 0) - 1.0) < 1.0e-6 && abs(j1(1, 1) - 1.0) < 1.0e-6 && abs(j1(0, 1)) < 1.0e-6,
                "first jacobian of o1 = p1, o2 = p2 is the identity");
            CHK(!valid2, "after set_current_parameters the old outputs (from p1 = 1, p2 = 2) should be "
                "marked stale, but obs_valid() is still true (GLM.h:130, ModelRunPP.cpp:118)");
            CHK(n2 == 3, "after moving the pars the next jacobian should run the model for the base again "
                "(3 model runs), got " + to_string(n2) + " model runs (SVDSolver.cpp:1285, Jacobian_1to1.cpp:166)");
            stringstream ss;
            ss << j2(0, 0) << ", " << j2(1, 1);
            CHK(abs(j2(0, 0) - 1.0) < 1.0e-6 && abs(j2(1, 1) - 1.0) < 1.0e-6,
                "after moving the pars the jacobian of o1 = p1, o2 = p2 should still be the identity, got "
                "diagonal " + ss.str() + " (worked against the old outputs) (GLM.h:130)");
            cout.rdbuf(cap.rdbuf());
        }
        fm.close_file("rec");
        flog.close();
    }
    catch (exception& e)
    {
        cout.rdbuf(old);
        CHK(false, "glm set pars test threw during " + where + ": " + e.what());
    }
    cout.rdbuf(old);
    // the glm writes a lot of files under the case name - remove all of them
    std::error_code ec;
    vector<string> to_remove;
    for (auto& entry : std::filesystem::directory_iterator(".", ec))
    {
        string fname = entry.path().filename().string();
        if (fname.rfind(name, 0) == 0)
            to_remove.push_back(fname);
    }
    for (auto& f : to_remove)
        std::filesystem::remove(f, ec);
}


#include "sequential_lp.h"
// pestpp-sen's morris code is not in a library the selftest links, so its three source
// files are compiled in here.  this needs Stats.h to have an include guard, since both
// Stats.cpp and MorrisMethod.cpp include it
#include "../gsa/Stats.cpp"
#include "../gsa/GsaAbstractBase.cpp"
#include "../gsa/MorrisMethod.cpp"

// remove every file in the current folder whose name starts with prefix
static void kt_remove_prefix(const string& prefix)
{
    vector<string> found;
    std::error_code ec;
    for (auto& e : std::filesystem::directory_iterator(".", ec))
    {
        string fn = e.path().filename().string();
        if (fn.compare(0, prefix.size(), prefix) == 0)
            found.push_back(fn);
    }
    for (auto& fn : found)
        remove(fn.c_str());
}

// opt with ++opt_ext_var_groups: the response matrix is built with the external dec vars
// left out, but its columns are then used as if they were in dv_names order, which keeps
// them.  o1 = 2 q1 must stay <= 10 and o2 = q2 must stay <= 3, so maximizing
// cost + q1 + q2 should give q1 = 5 and q2 = 3.  with cost before q1 and q2 in the control
// file, o1's sensitivity sits under cost and o2's under q1, and q2 is not held at all
static void test_opt_ext_var_column_order()
{
    cout << "[opt: external dec vars before regular ones shift the response matrix columns]" << endl;
    // one lp iteration, returns the best dec var values (empty if it threw)
    auto run_one = [](const string& name, bool cost_first, string& err) -> map<string, double>
    {
        map<string, double> res;
        {
            ofstream f(name + ".pst");
            f << "pcf" << endl
              << "* control data" << endl
              << "restart estimation" << endl
              << "3 2 2 0 1" << endl
              << "1 1 single point 1 0 0" << endl
              << "5.0 2.0 0.3 0.03 10" << endl
              << "5.0 5.0 0.001" << endl
              << "0.1" << endl
              << "1 0.01 3 3 0.01 3" << endl
              << "0 0 0" << endl
              << "* parameter groups" << endl
              << "ext absolute 0.1 0.0 switch 2.0 parabolic" << endl
              << "dv absolute 0.1 0.0 switch 2.0 parabolic" << endl
              << "* parameter data" << endl;
            string cost = "cost none relative 0.5 0.0 1.0 ext 1.0 0.0 1";
            if (cost_first)
                f << cost << endl;
            f << "q1 none relative 1.0 0.0 100.0 dv 1.0 0.0 1" << endl
              << "q2 none relative 1.0 0.0 100.0 dv 1.0 0.0 1" << endl;
            if (!cost_first)
                f << cost << endl;
            f << "* observation groups" << endl
              << "l_c" << endl
              << "* observation data" << endl
              << "o1 10.0 1.0 l_c" << endl
              << "o2 3.0 1.0 l_c" << endl
              << "* model command line" << endl
              << "echo" << endl
              << "* model input/output" << endl
              << "x.tpl x.dat" << endl
              << "y.ins y.dat" << endl
              << "++opt_dec_var_groups(dv)" << endl
              << "++opt_ext_var_groups(ext)" << endl
              << "++opt_direction(max)" << endl;
        }
        auto model = [](Parameters& pars, Observations& obs)
        {
            obs.update_rec("O1", 2.0 * pars.get_rec("Q1"));
            obs.update_rec("O2", pars.get_rec("Q2"));
        };
        stringstream cap;
        streambuf* old = cout.rdbuf(cap.rdbuf());
        try
        {
            ofstream flog(name + "_perf.log");
            PerformanceLog pfm(flog);
            FileManager fm(name);
            ofstream& frec = fm.open_ofile_ext("rec");
            // the jacobian writes restart info to the .rst file, which pestpp-opt opens
            fm.open_ofile_ext("rst");
            Pest p;
            {
                ifstream fin(name + ".pst");
                p.process_ctl_file(fin, name + ".pst", frec);
            }
            p.check_inputs(frec);
            OutputFileWriter ofw(fm, p);
            InProcessRunManager rm(name + ".rns", model);
            rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
            Covariance parcov;
            // the constructor runs initialize_and_check() itself.  the destructor frees the
            // dec var bound arrays, which are only made in the first lp solve, so if the
            // iteration throws before that the object is left alone rather than deleted
            sequentialLP* slp = new sequentialLP(p, &rm, parcov, &fm, ofw, pfm);
            slp->solve_iteration();
            for (auto& n : { string("COST"), string("Q1"), string("Q2") })
                res[n] = slp->get_best_pars().get_rec(n);
            delete slp;
        }
        catch (const exception& e)
        {
            err = e.what();
            res.clear();
        }
        cout.rdbuf(old);
        kt_remove_prefix(name);
        return res;
    };

    // normal case: the external dec var comes last, so the columns line up
    string err;
    map<string, double> last = run_one("selftest_kt_optext_last", false, err);
    CHK(last.size() == 3, "opt run with cost last should finish: " + err);
    if (last.size() == 3)
        CHK((abs(last["Q1"] - 5.0) < 1.0e-6) && (abs(last["Q2"] - 3.0) < 1.0e-6) && (abs(last["COST"] - 1.0) < 1.0e-6),
            "cost last: q1 = 5, q2 = 3, cost = 1, got q1 = " + to_string(last["Q1"]) + ", q2 = " +
            to_string(last["Q2"]) + ", cost = " + to_string(last["COST"]));

    // the problem: cost first
    err.clear();
    map<string, double> first = run_one("selftest_kt_optext_first", true, err);
    CHK(first.size() == 3, "opt run with cost first should finish: " + err);
    if (first.size() == 3)
        CHK((abs(first["Q1"] - 5.0) < 1.0e-6) && (abs(first["Q2"] - 3.0) < 1.0e-6),
            "external dec var cost listed before q1 and q2: the lp should give q1 = 5 and q2 = 3 "
            "(o1 = 2 q1 <= 10, o2 = q2 <= 3), got q1 = " + to_string(first["Q1"]) + ", q2 = " +
            to_string(first["Q2"]) + " (sequential_lp.cpp:742)");
}

// morris elementary effects are (phi1 - phi0) / delta with no sign for the direction of the
// step, so a step down gets the wrong sign.  the model gives phi = 3 p1 + p2 (each obs is
// the square root of its part, with obsval 0 and weight 1), so every elementary effect for
// p1 is 3 * (10 - 0) = 30 and for p2 is 10: sen_mean should equal sen_mean_abs and
// sen_std_dev should be 0
static void test_morris_step_direction()
{
    cout << "[morris: elementary effects keep their sign when a trajectory steps down]" << endl;
    string name = "selftest_kt_morris";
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
          << "0 0.01 3 3 0.01 3" << endl
          << "0 0 0" << endl
          << "* parameter groups" << endl
          << "pg absolute 0.1 0.0 switch 2.0 parabolic" << endl
          << "* parameter data" << endl
          << "p1 none relative 5.0 0.0 10.0 pg 1.0 0.0 1" << endl
          << "p2 none relative 5.0 0.0 10.0 pg 1.0 0.0 1" << endl
          << "* observation groups" << endl
          << "og" << endl
          << "* observation data" << endl
          << "o1 0.0 1.0 og" << endl
          << "o2 0.0 1.0 og" << endl
          << "* model command line" << endl
          << "echo" << endl
          << "* model input/output" << endl
          << "x.tpl x.dat" << endl
          << "y.ins y.dat" << endl;
    }
    auto model = [](Parameters& pars, Observations& obs)
    {
        obs.update_rec("O1", sqrt(max(0.0, 3.0 * pars.get_rec("P1"))));
        obs.update_rec("O2", sqrt(max(0.0, pars.get_rec("P2"))));
    };
    // parameter_name -> n_samples, sen_mean, sen_mean_abs, sen_std_dev from the .msn file
    map<string, vector<double>> msn;
    string err;
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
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
        ParamTransformSeq pts(p.get_base_par_tran_seq());
        ObjectiveFunc obj_func(&(p.get_ctl_observations()), &(p.get_ctl_observation_info()), &(p.get_prior_info()));
        ModelRun model_run(&obj_func, p.get_ctl_observations());
        // p = 4 levels and the usual delta p / (2 (p - 1)), 20 trajectories
        MorrisMethod m(p, fm, &obj_func, pts, 4, 20, 4.0 / 6.0, false, false,
            GsaAbstractBase::PARAM_DIST::uniform, 1);
        m.set_seed(p.get_pestpp_options().get_random_seed());
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(pts.ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        rm.reinitialize();
        m.assemble_runs(rm);
        rm.run();
        m.calc_sen(rm, model_run);
    }
    catch (const exception& e)
    {
        err = e.what();
    }
    cout.rdbuf(old);
    {
        ifstream fin(name + ".msn");
        string line;
        getline(fin, line);
        while (getline(fin, line))
        {
            vector<string> tok;
            pest_utils::tokenize(line, tok, ",");
            if (tok.size() != 5)
                continue;
            vector<double> v;
            for (int i = 1; i < 5; i++)
                v.push_back(stod(tok[i]));
            msn[tok[0]] = v;
        }
    }
    kt_remove_prefix(name);
    CHK(err.empty(), "morris run should finish: " + err);
    CHK((msn.find("p1") != msn.end()) && (msn.find("p2") != msn.end()), "the .msn file has rows for p1 and p2");
    if ((msn.find("p1") == msn.end()) || (msn.find("p2") == msn.end()))
        return;
    vector<double> s1 = msn["p1"], s2 = msn["p2"];
    // mu* (sen_mean_abs) is right as it is: the size of every effect is 30 for p1 and 10 for p2
    CHK((s1[0] == 20) && (abs(s1[2] - 30.0) < 1.0e-6) && (abs(s2[2] - 10.0) < 1.0e-6),
        "20 effects each, sen_mean_abs is 30 for p1 and 10 for p2, got n = " + to_string(s1[0]) +
        ", " + to_string(s1[2]) + " and " + to_string(s2[2]));
    CHK((abs(s1[1] - 30.0) < 1.0e-6) && (abs(s2[1] - 10.0) < 1.0e-6) && (s1[3] < 1.0e-6) && (s2[3] < 1.0e-6),
        "phi = 3 p1 + p2 is linear and rises with both: sen_mean should be 30 and 10 with sen_std_dev 0, got "
        "p1 sen_mean = " + to_string(s1[1]) + " sen_std_dev = " + to_string(s1[3]) + ", p2 sen_mean = " +
        to_string(s2[1]) + " sen_std_dev = " + to_string(s2[3]) + " (MorrisMethod.cpp:505, 521)");
}


// removes every file in the current directory whose name starts with prefix
static void kt_cleanup_prefix(const string& prefix)
{
    std::error_code ec;
    vector<std::filesystem::path> hits;
    for (auto& ent : std::filesystem::directory_iterator(".", ec))
    {
        string fn = ent.path().filename().string();
        if (fn.compare(0, prefix.size(), prefix) == 0)
            hits.push_back(ent.path());
    }
    for (auto& h : hits)
        std::filesystem::remove_all(h, ec);
}

// pestpp-da with a da_weight_cycle_table redraws the noise every cycle.  each cycle makes
// a new DataAssimilator seeded with the same random_seed and the draw copies that generator,
// so every cycle gets the same standard normal draws.  (noise - obs value) * weight, the
// z-score of each draw, should differ between cycles but comes out identical: a fixed bias
// per realization instead of independent noise.  this drives the real cycle sequence
// (DaCycleDriver begin_cycle/end_cycle) with an in-process model, no assimilation step
static void test_da_weight_table_noise()
{
    cout << "[pestpp-da weight cycle table redraws the same noise every cycle]" << endl;
    string name = "selftest_kt_danoise";
    {
        ofstream f(name + "_obs_tbl.csv");
        f << "obsnme,0,1" << endl << "h1,1.0,5.0" << endl << "h2,2.0,7.0" << endl;
    }
    {
        ofstream f(name + "_wt_tbl.csv");
        f << "obsnme,0,1" << endl << "h1,1.0,4.0" << endl << "h2,2.0,0.5" << endl;
    }
    kt_write_pst(name, { "p1 none relative 1.0 0.0 10.0 pg 1.0 0.0 1" }, {},
        { "h1 1.0 1.0 og", "h2 2.0 1.0 og" }, { "og" }, {},
        { "++ies_num_reals(10)", "++da_observation_cycle_table(" + name + "_obs_tbl.csv)",
          "++da_weight_cycle_table(" + name + "_wt_tbl.csv)",
          // noise on - without an explicit noise option it gets reset to ies_no_noise
          "++ies_no_noise(false)" });
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1");
        obs.update_rec("H1", p1);
        obs.update_rec("H2", 2.0 * p1);
    };
    vector<Eigen::MatrixXd> z;
    vector<int> cycles;
    vector<map<string, double>> cyc_obs, cyc_wt;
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
        kt_load(p, name, frec);
        // kt_write_pst writes noptmax 0, which makes da run only the base realization
        p.get_control_info_4_mod().noptmax = 1;
        p.assign_da_cycles(frec);
        p.check_inputs(frec);
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::DA, frec);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        DaCycleDriver drv(p, fm, &pfm, &rm);
        where = "initialize";
        drv.initialize();
        where = "begin_cycle";
        while (drv.begin_cycle())
        {
            Pest* c = drv.get_child_scenario();
            ObservationEnsemble n = drv.get_da()->get_noise_oe();
            vector<string> onames = n.get_var_names();
            Eigen::MatrixXd m = *n.get_eigen_ptr();
            map<string, double> ov, wv;
            for (int j = 0; j < (int)onames.size(); j++)
            {
                double o = c->get_ctl_observations().get_rec(onames[j]);
                double w = c->get_observation_info_ptr()->get_weight(onames[j]);
                ov[onames[j]] = o;
                wv[onames[j]] = w;
                m.col(j) = (m.col(j).array() - o) * w;
            }
            z.push_back(m);
            cycles.push_back(drv.get_current_cycle());
            cyc_obs.push_back(ov);
            cyc_wt.push_back(wv);
            where = "end_cycle";
            drv.end_cycle();
            where = "begin_cycle";
        }
        drv.finalize();
    }
    catch (const exception& e)
    {
        cout.rdbuf(old);
        CHK(false, "da noise: threw during " + where + ": " + e.what());
        kt_cleanup_prefix(name);
        return;
    }
    cout.rdbuf(old);
    kt_cleanup_prefix(name);

    CHK(z.size() == 2, "two cycles run (" + to_string(z.size()) + ")");
    if (z.size() != 2)
        return;
    CHK(z[0].rows() == 10 && z[0].cols() == 2 && z[1].rows() == 10 && z[1].cols() == 2,
        "each cycle has 10 noise realizations of h1 and h2 (" + to_string(z[0].rows()) + "x" + to_string(z[0].cols()) + ", " + to_string(z[1].rows()) + "x" + to_string(z[1].cols()) + ")");
    CHK(cyc_obs[0]["H1"] == 1.0 && cyc_obs[1]["H1"] == 5.0 && cyc_wt[0]["H1"] == 1.0 && cyc_wt[1]["H1"] == 4.0,
        "the cycle tables set h1's value and weight per cycle");
    // the draws are standard normal, so they should spread out
    double sd0 = sqrt((z[0].array() - z[0].mean()).square().sum() / (z[0].size() - 1));
    CHK(sd0 > 0.3, "cycle 0 noise z-scores have spread (sd " + to_string(sd0) + ")");
    double d = (z[0] - z[1]).cwiseAbs().maxCoeff();
    stringstream ss;
    ss << "noise redrawn for cycle " << cycles[1] << " should be independent of cycle " << cycles[0]
       << ", but (noise - obs) * weight is the same for every realization and obs: max difference "
       << d << ", realization 0 h1 z-score " << z[0](0, 0) << " in cycle " << cycles[0] << " and "
       << z[1](0, 0) << " in cycle " << cycles[1] << " (DaCycleDriver.cpp:312)";
    CHK(d > 1.0e-6, ss.str());
}

// ies solve probe: builds the EnsembleSolver the way generate_upgrades does, but with a
// weight ensemble passed in, so the same solve can be run with the weights the run holds
// and with the same weights lined up by name
struct IesSolveProbe : public IterEnsembleSmoother
{
    using IterEnsembleSmoother::IterEnsembleSmoother;
    ObservationEnsemble& wts() { return weights; }
    ObservationEnsemble& sim() { return oe; }
    ParameterEnsemble& pars() { return pe; }
    const vector<string>& act_obs() const { return act_obs_names; }
    std::mt19937* gen() { return &rand_gen; }
    Eigen::MatrixXd upgrade_with(ObservationEnsemble& w, double cur_lam, double mm_alpha)
    {
        ParameterEnsemble pe_upgrade(pe.get_pest_scenario_ptr(), &rand_gen,
            pe.get_eigen(vector<string>(), act_par_names, false), pe.get_real_names(), act_par_names);
        pe_upgrade.set_zeros();
        pe_upgrade.set_trans_status(pe.get_trans_status());
        ObservationEnsemble oe_upgrade(oe.get_pest_scenario_ptr(), &rand_gen,
            oe.get_eigen(vector<string>(), act_obs_names, false), oe.get_real_names(), act_obs_names);
        Eigen::MatrixXd Am;
        if (!pest_scenario.get_pestpp_options().get_ies_use_approx())
            Am = get_Am(pe.get_real_names(), pe.get_var_names());
        unordered_map<string, pair<vector<string>, vector<string>>> loc_map;
        loc_map["all"] = make_pair(act_obs_names, act_par_names);
        EnsembleSolver es(performance_log, file_manager, pest_scenario, pe, oe_upgrade, oe_base, w,
            localizer, parcov, Am, ph, use_localizer, iter, act_par_names, act_obs_names, get_reg_factor());
        if (mm_alpha > 0.0)
        {
            es.update_multimodal_components(mm_alpha);
            es.solve_multimodal(1, cur_lam, true, pe_upgrade, loc_map, mm_alpha);
        }
        else
            es.solve(1, cur_lam, true, pe_upgrade, loc_map);
        return *pe_upgrade.get_eigen_ptr();
    }
};

// ies_center_on with ies_drop_conflicts: the solve reads each obs's weight from the weight
// ensemble by the obs's position in the solve's (shortened) obs list, but the weight
// ensemble still has every obs column.  o1 is in conflict and dropped, so o2 reads o1's
// zeroed weight, o3 reads o2's and o4 reads o3's.  the upgrade should be the same as with
// the weight ensemble cut to the obs in the solve (same names, same values)
static void test_center_on_dropped_weights()
{
    cout << "[ies_center_on reads weights by position after ies_drop_conflicts]" << endl;
    string name = "selftest_kt_ctrdrop";
    kt_write_pst(name, { "p1 none relative 0.5 0.0 1.0 pg 1.0 0.0 1",
                         "p2 none relative 0.5 0.0 1.0 pg 1.0 0.0 1" }, {},
        { "o1 100.0 1.0 og", "o2 0.5 2.0 og", "o3 1.0 3.0 og", "o4 0.25 4.0 og" }, { "og" }, {},
        { "++ies_num_reals(20)", "++ies_drop_conflicts(true)", "++ies_center_on(base)",
          "++ies_num_threads(1)" });
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1"), p2 = pars.get_rec("P2");
        obs.update_rec("O1", p1);
        obs.update_rec("O2", p2);
        obs.update_rec("O3", p1 + p2);
        obs.update_rec("O4", p1 * p2);
    };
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
        kt_load(p, name, frec);
        // kt_write_pst writes noptmax 0, which makes ies run the base and stop in initialize()
        p.get_control_info_4_mod().noptmax = 1;
        p.check_inputs(frec);
        OutputFileWriter ofw(fm, p);
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::IES, frec);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        IesSolveProbe ies(p, fm, ofw, &pfm, &rm);
        ies.initialize();

        vector<string> act = ies.act_obs();
        vector<string> wnames = ies.wts().get_var_names();
        string center_on = p.get_pestpp_options().get_ies_center_on();
        vector<string> rn = ies.pars().get_real_names();
        bool has_center = find(rn.begin(), rn.end(), center_on) != rn.end();

        // the same weights, cut to the obs in the solve, by name
        ObservationEnsemble by_name(&p, ies.gen(), ies.wts().get_eigen(vector<string>(), act),
            ies.wts().get_real_names(), act);
        // what position lookup reads instead: column k of the full weight ensemble
        Eigen::MatrixXd shifted_m = ies.wts().get_eigen_ptr()->leftCols(act.size());
        ObservationEnsemble shifted(&p, ies.gen(), shifted_m, ies.wts().get_real_names(), act);

        where = "solve with the run's weights";
        Eigen::MatrixXd u_run = ies.upgrade_with(ies.wts(), 1.0, 0.0);
        where = "solve with the weights by name";
        Eigen::MatrixXd u_name = ies.upgrade_with(by_name, 1.0, 0.0);
        where = "solve with the shifted weights";
        Eigen::MatrixXd u_shift = ies.upgrade_with(shifted, 1.0, 0.0);
        cout.rdbuf(old);

        CHK(has_center, "ies_center_on names a realization in the par ensemble ('" + center_on + "')");
        CHK(find(act.begin(), act.end(), "O1") == act.end() && act.size() == 3,
            "o1 is in conflict and dropped from the obs in the solve (" + to_string(act.size()) + " left)");
        CHK(u_name.allFinite() && u_name.cwiseAbs().maxCoeff() > 0.0, "the by-name upgrade is finite and not zero");
        double d = (u_run - u_name).cwiseAbs().maxCoeff();
        double ds = (u_run - u_shift).cwiseAbs().maxCoeff();
        stringstream ss;
        ss << "center_on solve after a dropped conflict should use each obs's own weight (upgrade the same as "
           << "with the weights cut to the solve's obs by name), got a max upgrade difference of " << d
           << " (" << (d / max(1.0e-300, u_name.cwiseAbs().maxCoeff())) << " relative); it matches the "
           << "weights shifted one column (o2 gets o1's 0) to " << ds << "; the weight ensemble has "
           << wnames.size() << " columns, the solve " << act.size() << " (EnsembleMethodUtils.cpp:1134)";
        CHK(d < 1.0e-10 * max(1.0, u_name.cwiseAbs().maxCoeff()), ss.str());
    }
    catch (const exception& e)
    {
        cout.rdbuf(old);
        CHK(false, "center_on drop: threw during " + where + ": " + e.what());
    }
    kt_cleanup_prefix(name);
}

// mda has no full solution, but the localized solve thread decides whether to look up the
// full solution's Am matrix from ies_use_approx alone (EnsembleMethodUtils.cpp:2947).  Am is
// only built for a solve that is not mda (:9102), so mda with a localizer and
// ies_use_approx(false) looks up an Am that was never built and throws.  the same happens on
// an esmda cycle of ies_reinflate_solver in an ies run with ies_use_approx(false), and with a
// negative ies_reg_factor, which sets ies_use_approx false itself
static void test_mda_localizer_full_solution()
{
    cout << "[ies mda with a localizer and ies_use_approx(false) runs its upgrade]" << endl;
    string name = "selftest_kt_mdaloc";
    kt_write_pst(name, { "p1 none relative 0.5 0.0 1.0 pg 1.0 0.0 1",
                         "p2 none relative 0.5 0.0 1.0 pg 1.0 0.0 1" }, {},
        { "o1 0.3 1.0 og", "o2 0.7 1.0 og", "o3 1.0 1.0 og" }, { "og" }, {},
        { "++ies_num_reals(10)", "++ies_use_mda(true)", "++ies_use_approx(false)",
          "++ies_localizer(" + name + "_loc.csv)", "++ies_num_threads(1)" });
    {
        // each obs informs only the pars it depends on
        ofstream f(name + "_loc.csv");
        f << "obsnme,p1,p2" << endl << "o1,1.0,0.0" << endl << "o2,0.0,1.0" << endl << "o3,1.0,1.0" << endl;
    }
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1"), p2 = pars.get_rec("P2");
        obs.update_rec("O1", p1);
        obs.update_rec("O2", p2);
        obs.update_rec("O3", p1 + p2);
    };
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    string where = "startup", err;
    try
    {
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        Pest p;
        kt_load(p, name, frec);
        p.get_control_info_4_mod().noptmax = 1;
        p.check_inputs(frec);
        OutputFileWriter ofw(fm, p);
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::IES, frec);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        IterEnsembleSmoother ies(p, fm, ofw, &pfm, &rm);
        where = "initialize";
        ies.initialize();
        where = "the first mda iteration";
        ies.iterate_2_solution();
        where = "";
    }
    catch (const exception& e)
    {
        err = e.what();
    }
    cout.rdbuf(old);
    CHK(where.empty(), "mda with a localizer and ies_use_approx(false) should run (mda never uses the full solution's Am), threw during " +
        where + ": " + err + " (EnsembleMethodUtils.cpp:2947)");
    kt_cleanup_prefix(name);
}

#ifndef _WIN32
// matrix_del_rows_cols, asked to remove rows only (Jacobian::remove_rows, used when a base
// jacobian has obs or prior info that are not in the control file), builds its permutation
// from the column count (eigen_tools.cpp:139).  with more rows than columns, which is the
// usual jacobian shape, a row index >= the column count lands outside the permutation and
// the product writes outside the matrix.  run in a child process, so if it corrupts memory
// or crashes, that shows up here as a failed check instead of taking the selftest down
static void test_matrix_del_rows()
{
    cout << "[matrix_del_rows_cols removes rows from a matrix with more rows than columns]" << endl;
    // 5 rows (obs) x 2 cols (pars), entry (i, j) = 10 i + j + 1; remove rows 1 and 4
    int fd[2];
    if (pipe(fd) != 0) { CHK(false, "pipe for the child process"); return; }
    cout.flush();
    pid_t pid = fork();
    if (pid == 0)
    {
        close(fd[0]);
        Eigen::SparseMatrix<double> m(5, 2);
        for (int i = 0; i < 5; i++)
            for (int j = 0; j < 2; j++)
                m.insert(i, j) = 10.0 * i + j + 1;
        matrix_del_rows_cols(m, vector<size_t>{ 1, 4 }, true, false);
        Eigen::MatrixXd d = Eigen::MatrixXd(m);
        // what it should be: rows 0, 2 and 3
        Eigen::MatrixXd want(3, 2);
        want << 1, 2, 21, 22, 31, 32;
        string res;
        if ((d.rows() != 3) || (d.cols() != 2))
            res = "got a " + to_string(d.rows()) + " x " + to_string(d.cols()) + " matrix";
        else if ((d - want).cwiseAbs().maxCoeff() > 1.0e-12)
        {
            stringstream ss;
            ss << "got rows [" << d.row(0) << "], [" << d.row(1) << "], [" << d.row(2) << "]";
            res = ss.str();
        }
        else
            res = "ok";
        ssize_t nw = write(fd[1], res.c_str(), res.size());
        (void)nw;
        close(fd[1]);
        _exit(0);
    }
    close(fd[1]);
    string out;
    char buf[512];
    ssize_t n;
    while ((n = read(fd[0], buf, sizeof(buf))) > 0)
        out.append(buf, n);
    close(fd[0]);
    int status = 0;
    waitpid(pid, &status, 0);
    string what;
    if (WIFSIGNALED(status))
        what = "it crashed (signal " + to_string(WTERMSIG(status)) + ")";
    else
        what = out.empty() ? string("it gave no answer") : out;
    CHK(out == "ok", "removing rows 1 and 4 from a 5 x 2 matrix should leave rows 0, 2 and 3 ([1 2], [21 22], [31 32]), " +
        what + " (eigen_tools.cpp:139)");
}
#endif

// OperSys::double_is_invalid is what Ensemble::draw uses to catch nan and inf draws (for
// example from a zero variance in a .cov or .unc file).  it only tests anything with the
// intel compiler or on windows (system_variables.cpp:359), so with gcc or clang on mac and
// linux it always says the value is fine and nan draws go to the model
static void test_double_is_invalid()
{
    cout << "[double_is_invalid catches nan and inf on every platform]" << endl;
    double nan_v = numeric_limits<double>::quiet_NaN(), inf_v = numeric_limits<double>::infinity();
    CHK(OperSys::double_is_invalid(nan_v), "nan should be invalid, double_is_invalid says it is fine (system_variables.cpp:359)");
    CHK(OperSys::double_is_invalid(inf_v) && OperSys::double_is_invalid(-inf_v),
        "inf and -inf should be invalid, double_is_invalid says they are fine (system_variables.cpp:359)");
    CHK(!OperSys::double_is_invalid(1.5) && !OperSys::double_is_invalid(0.0), "ordinary numbers are fine");
}

// FileManager: an output file that fails to open (locked by another program on windows, or
// its folder not writable) is not noticed - only bad() is checked, and a failed open sets
// failbit (FileManager.cpp:162).  close_file() only forgets a stream that is open, so the
// dead stream stays, and every later open of the same file hands back that same dead
// stream, so the file is never written again even after the problem has gone.  here the
// first open fails because its folder does not exist yet; the folder is then made and the
// file opened again, the way glm and opt open and close the .par file every iteration
static void test_filemanager_failed_open()
{
    cout << "[FileManager: an output file that failed to open once can be opened again]" << endl;
    string dir = "selftest_kt_fmopen_dir", fname = dir + "/out.par";
    filesystem::remove_all(dir);
    {
        FileManager fm("selftest_kt_fmopen");
        fm.open_ofile_ext("rec");
        bool threw = false;
        try
        {
            ofstream& f1 = fm.open_ofile_absolute("par", fname);
            f1 << "first" << endl;
        }
        catch (const exception&) { threw = true; }
        fm.close_file("par");
        filesystem::create_directory(dir);
        bool threw2 = false;
        try
        {
            ofstream& f2 = fm.open_ofile_absolute("par", fname);
            f2 << "second" << endl;
            f2.flush();
        }
        catch (const exception&) { threw2 = true; }
        fm.close_file("par");
        string got;
        {
            ifstream fin(fname);
            getline(fin, got);
        }
        CHK(!threw2 && got == "second", string("once its folder exists, the file should open and be written, ") +
            (threw2 ? "the second open threw" : (filesystem::exists(fname) ? "it holds '" + got + "'" : "it was never made")) +
            (threw ? "" : "; the first, failed open said nothing either") + " (FileManager.cpp:162)");
        fm.close_file("rec");
        string rec;
        {
            ifstream fin("selftest_kt_fmopen.rec");
            stringstream ss;
            ss << fin.rdbuf();
            rec = ss.str();
        }
        CHK(rec.find("could not open file '" + fname + "'") != string::npos,
            "the failed open should be reported in the rec file, it is not");
    }
    {
        // without the rec file there is no record of the run, so a failed rec open stops it
        FileManager fm("selftest_kt_fmopen");
        bool threw = false;
        try { fm.open_ofile_absolute("rec", "selftest_kt_fmopen_missing_dir/case.rec"); }
        catch (const exception&) { threw = true; }
        CHK(threw, "a rec file that cannot be opened should stop the run, it did not");
    }
    filesystem::remove_all(dir);
    kt_cleanup_prefix("selftest_kt_fmopen");
}

// sqp with ++opt_objective_function naming a prior info equation that leaves out some dec
// vars (here x3).  the coefficients come only from the equation's terms (SQP.cpp:862), and the
// gradient and objective loops look up every dec var with .at() (SQP.cpp:3233, 3254, 2329,
// 3321), so the first gradient throws a bare 'map::at' with nothing saying which dec var
// is missing.  a dec var not in the equation has a coefficient of 0
static void test_sqp_pi_objective_subset()
{
    cout << "[sqp: a prior info objective that leaves out a dec var]" << endl;
    string name = "selftest_kt_sqppi";
    kt_write_pst(name, { "x1 none relative 1.0 0.0 10.0 pg 1.0 0.0 1",
                         "x2 none relative 1.0 0.0 10.0 pg 1.0 0.0 1",
                         "x3 none relative 1.0 0.0 10.0 pg 1.0 0.0 1" }, {},
        { "o1 100.0 1.0 l_c" }, { "l_c", "pig" },
        { "objpi 1.0 * x1 + 2.0 * x2 = 0.0 1.0 pig" },
        { "++opt_objective_function(objpi)", "++opt_direction(min)" });
    auto model = [](Parameters& pars, Observations& obs)
    {
        obs.update_rec("O1", pars.get_rec("X1") + pars.get_rec("X2") + pars.get_rec("X3"));
    };
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    string where = "startup", err;
    try
    {
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        Pest p;
        kt_load(p, name, frec);
        p.get_control_info_4_mod().noptmax = 1;
        p.check_inputs(frec);
        OutputFileWriter ofw(fm, p);
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::SQP, frec);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        SeqQuadProgram sqp(p, fm, ofw, &pfm, &rm);
        where = "initialize";
        sqp.initialize();
        where = "the first iteration";
        sqp.iterate_2_solution();
        where = "";
    }
    catch (const exception& e)
    {
        err = e.what();
    }
    cout.rdbuf(old);
    if (where == "startup")
    {
        // say why the inputs were turned down, from the rec file
        ifstream fin(name + ".rec");
        string line;
        while (getline(fin, line))
            if (line.find("error") != string::npos)
                err += " | " + line;
    }
    CHK(where.empty(), "sqp with a prior info objective that leaves out x3 should run (x3's coefficient is 0), it threw during " +
        where + ": '" + err + "' (SQP.cpp:3233)");
    kt_cleanup_prefix(name);
}

// the multimodal solve pairs weight ensemble rows with realizations by position.  a weights
// csv with its rows in a different order from the par/obs ensembles is kept in the file's
// order, so each realization's local solve uses another realization's weights.  the upgrade
// should not depend on the row order of the weights file
static void test_multimodal_weight_rows()
{
    cout << "[multimodal solve pairs weight ensemble rows by position]" << endl;
    string name = "selftest_kt_mmwrows";
    int nreal = 12;
    vector<string> onames = { "O1", "O2", "O3", "O4" };
    {
        // par and obs (noise) ensembles in realization order 0, 1, 2, ...
        std::mt19937 g(11);
        std::uniform_real_distribution<double> ud(0.05, 0.95);
        std::normal_distribution<double> nd(0.0, 0.1);
        vector<double> ovals = { 0.3, 0.6, 0.9, 0.2 };
        ofstream fp(name + "_pe.csv"), fo(name + "_oe.csv");
        fp << "real_name,p1,p2" << endl;
        fo << "real_name";
        for (auto& o : onames) fo << "," << o;
        fo << endl;
        for (int k = 0; k < nreal; k++)
        {
            fp << k << "," << ud(g) << "," << ud(g) << endl;
            fo << k;
            for (auto v : ovals) fo << "," << v + nd(g);
            fo << endl;
        }
    }
    {
        // weights rows in reverse realization order, values that differ by realization and obs
        ofstream f(name + "_wts.csv");
        f << "real_name";
        for (auto& o : onames) f << "," << o;
        f << endl;
        for (int k = nreal - 1; k >= 0; k--)
        {
            f << k;
            for (int j = 0; j < (int)onames.size(); j++) f << "," << (1.0 + ((k + 2 * j) % 5));
            f << endl;
        }
    }
    kt_write_pst(name, { "p1 none relative 0.5 0.0 1.0 pg 1.0 0.0 1",
                         "p2 none relative 0.5 0.0 1.0 pg 1.0 0.0 1" }, {},
        { "o1 0.3 1.0 og", "o2 0.6 1.0 og", "o3 0.9 1.0 og", "o4 0.2 1.0 og" }, { "og" }, {},
        { "++ies_num_reals(" + to_string(nreal) + ")", "++ies_include_base(false)",
          "++ies_par_en(" + name + "_pe.csv)", "++ies_obs_en(" + name + "_oe.csv)",
          "++ies_weights_en(" + name + "_wts.csv)", "++ies_multimodal_alpha(1.0)",
          "++ies_num_threads(1)" });
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1"), p2 = pars.get_rec("P2");
        obs.update_rec("O1", p1);
        obs.update_rec("O2", p2);
        obs.update_rec("O3", p1 + p2);
        obs.update_rec("O4", p1 * p2);
    };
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
        kt_load(p, name, frec);
        // kt_write_pst writes noptmax 0, which makes ies run the base and stop in initialize()
        p.get_control_info_4_mod().noptmax = 1;
        p.check_inputs(frec);
        OutputFileWriter ofw(fm, p);
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::IES, frec);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        IesSolveProbe ies(p, fm, ofw, &pfm, &rm);
        ies.initialize();

        vector<string> prn = ies.pars().get_real_names();
        vector<string> orn = ies.sim().get_real_names();
        vector<string> wrn = ies.wts().get_real_names();
        vector<string> act = ies.act_obs();
        // the same weights with the rows put in the par ensemble's order, by name
        ObservationEnsemble by_name(&p, ies.gen(), ies.wts().get_eigen(prn, act), prn, act);

        double mm_alpha = p.get_pestpp_options().get_ies_multimodal_alpha();
        where = "solve with the run's weights";
        Eigen::MatrixXd u_run = ies.upgrade_with(ies.wts(), 1.0, mm_alpha);
        where = "solve with the weights by name";
        Eigen::MatrixXd u_name = ies.upgrade_with(by_name, 1.0, mm_alpha);
        cout.rdbuf(old);

        CHK(prn == orn, "par and obs ensembles have the same realization order");
        CHK((int)prn.size() == nreal && (int)wrn.size() == nreal, "every realization has a weight row");
        CHK(mm_alpha == 1.0, "ies_multimodal_alpha is 1.0");
        CHK(u_name.allFinite() && u_name.cwiseAbs().maxCoeff() > 0.0, "the by-name upgrade is finite and not zero");
        double d = (u_run - u_name).cwiseAbs().maxCoeff();
        stringstream ss;
        ss << "multimodal solve should use each realization's own weight row (upgrade the same with the weights "
           << "file rows in any order), weights rows start " << wrn.front() << "," << wrn[1] << " but par rows start "
           << prn.front() << "," << prn[1] << "; max upgrade difference " << d << " ("
           << (d / max(1.0e-300, u_name.cwiseAbs().maxCoeff())) << " relative) (EnsembleMethodUtils.cpp:360)";
        CHK(d < 1.0e-10 * max(1.0, u_name.cwiseAbs().maxCoeff()), ss.str());
    }
    catch (const exception& e)
    {
        cout.rdbuf(old);
        CHK(false, "multimodal weight rows: threw during " + where + ": " + e.what());
    }
    kt_cleanup_prefix(name);
}


// pestpp-glm /r while the upgrade (lambda) runs are going: the rst file ends with
// 'upgrade_model_runs_built', so the restart is RESUME_UPGRADE_RUNS and iteration_upgrd()
// takes its restart branch.  that branch reloads the base run from the rnu file but never
// counts the lambda runs, so num_lamb_runs stays 0, the loop over the lambda runs reads
// nothing and every restart throws 'all upgrade runs failed'.  the first session here is a
// real glm iteration whose model stops on the first upgrade run (like a killed pestpp-glm),
// the second is the restart, driven the way pest++.cpp does it.  model: o1 = p1, o2 = p2
static void test_glm_restart_upgrade_runs()
{
    cout << "[glm restart during the upgrade runs finishes the iteration]" << endl;
    string name = "selftest_kt_glmrstupg";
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
          << "p1 none relative 1.0 -100.0 100.0 pg 1.0 0.0 1" << endl
          << "p2 none relative 2.0 -100.0 100.0 pg 1.0 0.0 1" << endl
          << "* observation groups" << endl
          << "og" << endl
          << "* observation data" << endl
          << "o1 0.0 1.0 og" << endl
          << "o2 0.0 1.0 og" << endl
          << "* model command line" << endl
          << "echo" << endl
          << "* model input/output" << endl
          << "x.tpl x.dat" << endl
          << "y.ins y.dat" << endl;
    }
    // the jacobian is 3 model runs (base + one per par); stop_after makes the model throw on
    // the next one, the first upgrade run, which leaves the upgrade runs outstanding in the rnu
    int n_model_calls = 0;
    int stop_after = 3;
    auto model = [&n_model_calls, &stop_after](Parameters& pars, Observations& obs)
    {
        if ((stop_after > 0) && (n_model_calls >= stop_after))
            throw runtime_error("selftest: model stopped during the upgrade runs");
        n_model_calls++;
        obs.update_rec("O1", pars.get_rec("P1"));
        obs.update_rec("O2", pars.get_rec("P2"));
    };
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    string where = "first session";
    bool first_stopped = false;
    try
    {
        // first session: a normal start, stopped on the first upgrade run
        {
            ofstream flog(name + "_perf.log");
            PerformanceLog pfm(flog);
            FileManager fm(name);
            fm.open_default_files(false);
            ofstream& frec = fm.rec_ofstream();
            Pest p;
            {
                ifstream fin(name + ".pst");
                p.process_ctl_file(fin, name + ".pst", frec);
            }
            p.check_inputs(frec);
            OutputFileWriter ofw(fm, p);
            p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::GLM, frec);
            InProcessRunManager rm(name + ".rns", model);
            RestartController rc;
            rc.get_restart_option() = RestartController::RestartOption::NONE;
            GLM glm(p, fm, ofw, &pfm, &rm, &rc, false, true);
            glm.initialize();
            try
            {
                glm.solve_iteration();
            }
            catch (exception& e)
            {
                first_stopped = string(e.what()).find("model stopped during the upgrade runs") != string::npos;
            }
            fm.close_file("rst");
            fm.close_file("rec");
        }

        // second session: /r, the way pest++.cpp restarts
        where = "restart";
        stop_after = 0;
        n_model_calls = 0;
        {
            FileManager fm(name);
            RestartController rc;
            {
                ifstream& fin_rst = fm.open_ifile_ext("rst");
                rc.process_rst_file(fin_rst);
                fm.close_file("rst");
            }
            bool on_upgrade_path = rc.get_restart_option() == RestartController::RestartOption::RESUME_UPGRADE_RUNS;
            fm.open_default_files(true);
            ofstream& frec = fm.rec_ofstream();
            ofstream flog(name + "_rst_perf.log");
            PerformanceLog pfm(flog);
            Pest p;
            {
                ifstream fin(name + ".pst");
                p.process_ctl_file(fin, name + ".pst", frec);
            }
            p.check_inputs(frec);
            OutputFileWriter ofw(fm, p, true);
            p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::GLM, frec);
            InProcessRunManager rm(name + ".rns", model);
            GLM glm(p, fm, ofw, &pfm, &rm, &rc, true, true);
            glm.initialize();
            string err;
            try
            {
                glm.solve_iteration();
            }
            catch (exception& e)
            {
                err = e.what();
            }
            int n_upgrade_runs = n_model_calls;
            int iter = glm.get_iteration_number();
            fm.close_file("rst");
            fm.close_file("rec");

            cout.rdbuf(old);
            CHK(first_stopped, "the first glm session should stop on its first upgrade run (the model throws there)");
            CHK(on_upgrade_path, "the rst file left by a glm stopped during the upgrade runs should give "
                "RESUME_UPGRADE_RUNS (RestartController.cpp:181)");
            CHK(n_upgrade_runs > 0, "the restart should run the outstanding upgrade runs, ran " +
                to_string(n_upgrade_runs));
            CHK(err.empty(), "a glm restart during the upgrade runs should finish the iteration, it threw: " + err +
                " - the restart branch never counts the lambda runs, so num_lamb_runs stays 0 and no "
                "lambda run is read (SVDSolver.cpp:1386, 1892, 2005)");
            CHK(err.empty() && iter == 1, "after the restarted iteration finishes the iteration count should be 1, got " +
                to_string(iter));
            cout.rdbuf(cap.rdbuf());
        }
    }
    catch (exception& e)
    {
        cout.rdbuf(old);
        CHK(false, "glm restart test threw during " + where + ": " + e.what());
    }
    cout.rdbuf(old);
    // the glm writes a lot of files under the case name - remove all of them
    std::error_code ec;
    vector<string> to_remove;
    for (auto& entry : std::filesystem::directory_iterator(".", ec))
    {
        string fname = entry.path().filename().string();
        if (fname.rfind(name, 0) == 0)
            to_remove.push_back(fname);
    }
    for (auto& f : to_remove)
        std::filesystem::remove(f, ec);
}



// ies_center_on names a realization, but that realization can be dropped during the run
// (its model run fails, it passes ies_bad_phi, reinflation truncation).  the center_on
// realization is only checked at initialize; the localized solve falls back to the mean
// when it is gone, but the nonlocalized solve throws.  here the base run succeeds for the
// prior and fails for every upgrade after that, so base is dropped in iteration 1 and the
// iteration 2 solve has no base to center on
static void test_center_on_real_dropped()
{
    cout << "[ies_center_on realization dropped after a failed run]" << endl;
    string name = "selftest_kt_ctrfail";
    kt_write_pst(name, { "p1 none relative 0.5 0.0 1.0 pg 1.0 0.0 1",
                         "p2 none relative 0.5 0.0 1.0 pg 1.0 0.0 1" }, {},
        { "o1 0.3 1.0 og", "o2 0.6 1.0 og", "o3 0.9 1.0 og" }, { "og" }, {},
        { "++ies_num_reals(10)", "++ies_center_on(base)", "++ies_num_threads(1)",
          "++ies_lambda_mults(1.0)", "++lambda_scale_fac(1.0)" });
    // the in-process run manager, but the base realization's run fails after its first run
    struct FailBaseRunManager : public InProcessRunManager
    {
        int base_runs = 0;
        int base_fails = 0;
        using InProcessRunManager::InProcessRunManager;
        void run() override
        {
            const vector<string>& obs_names = file_stor.get_obs_name_vec();
            int n = 0;
            for (int id : get_outstanding_run_ids())
            {
                int status;
                string info;
                double val;
                file_stor.get_info(id, status, info, val);
                // realization names are upper case in the run info
                if (info.find("realization:BASE") != string::npos)
                {
                    base_runs++;
                    if (base_runs > 1)
                    {
                        base_fails++;
                        update_run_failed(id);
                        n++;
                        continue;
                    }
                }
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
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1"), p2 = pars.get_rec("P2");
        obs.update_rec("O1", p1);
        obs.update_rec("O2", p2);
        obs.update_rec("O3", p1 + p2);
    };
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    string where = "startup";
    int base_fails = 0;
    bool base_gone = false;
    try
    {
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        Pest p;
        kt_load(p, name, frec);
        p.get_control_info_4_mod().noptmax = 2;
        p.check_inputs(frec);
        OutputFileWriter ofw(fm, p);
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::IES, frec);
        FailBaseRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        IesSolveProbe ies(p, fm, ofw, &pfm, &rm);
        where = "initialize";
        ies.initialize();
        where = "iterate_2_solution";
        ies.iterate_2_solution();
        base_fails = rm.base_fails;
        vector<string> rn = ies.pars().get_real_names();
        base_gone = find(rn.begin(), rn.end(), "BASE") == rn.end();
        where = "finalize";
        ies.finalize();
        cout.rdbuf(old);
        CHK(base_fails > 0 && base_gone, "the base run failed (" + to_string(base_fails) +
            " times) and base was dropped from the par ensemble");
        CHK(true, "ies with ies_center_on(base) carried on after the base run failed");
    }
    catch (const exception& e)
    {
        cout.rdbuf(old);
        CHK(false, string("ies with ies_center_on(base) should carry on (center on the mean, like the ") +
            "localized solve does) when the base realization is dropped after a failed run, it threw during " +
            where + ": " + e.what() + " (EnsembleMethodUtils.cpp:1086, only checked at init :5821)");
    }
    kt_cleanup_prefix(name);
}


// sqp with sqp_use_ensemble_approx_hessian in seek_ies mode: hessian_update_bfgs calls
// calc_objective_hessian, which returns an empty Covariance only when it fails.  the code
// takes empty as success and non-empty as failure, and never puts the result in hessian, so
// a good ensemble hessian is thrown away for identity under a "failed" message
static void test_sqp_seek_ies_ensemble_hessian()
{
    cout << "[sqp: ensemble hessian in seek_ies mode is used, not replaced with identity]" << endl;
    string name = "selftest_sqp_seekies_hess";
    {
        ofstream f(name + ".pst");
        f << "pcf" << endl
          << "* control data" << endl
          << "restart estimation" << endl
          << "3 2 1 0 2" << endl
          << "1 1 single point 1 0 0" << endl
          << "5.0 2.0 0.3 0.03 10" << endl
          << "5.0 5.0 0.001" << endl
          << "0.1" << endl
          << "1 0.01 3 3 0.01 3" << endl
          << "0 0 0" << endl
          << "* parameter groups" << endl
          << "dv absolute 0.1 0.0 switch 2.0 parabolic" << endl
          << "* parameter data" << endl
          << "x1 none relative 1.0 0.0 10.0 dv 1.0 0.0 1" << endl
          << "x2 none relative 2.0 0.0 10.0 dv 1.0 0.0 1" << endl
          << "x3 none relative 3.0 0.0 10.0 dv 1.0 0.0 1" << endl
          << "* observation groups" << endl
          << "obgnme" << endl
          << "l_c" << endl
          << "* observation data" << endl
          << "obj 0.0 0.0 obgnme" << endl
          << "o2 100.0 1.0 l_c" << endl
          << "* model command line" << endl
          << "echo" << endl
          << "* model input/output" << endl
          << "x.tpl x.dat" << endl
          << "y.ins y.dat" << endl
          << "++opt_dec_var_groups(dv)" << endl
          << "++opt_obj_func(obj)" << endl
          << "++opt_direction(min)" << endl
          << "++sqp_num_reals(10)" << endl
          << "++sqp_use_ensemble_approx_hessian(true)" << endl
          << "++random_seed(42)" << endl;
    }
    auto model = [](Parameters& pars, Observations& obs)
    {
        double x1 = pars.get_rec("X1"), x2 = pars.get_rec("X2"), x3 = pars.get_rec("X3");
        obs.update_rec("OBJ", (x1 - 1.0) * (x1 - 1.0) + 2.0 * (x2 - 3.0) * (x2 - 3.0) + (x3 - 2.0) * (x3 - 2.0) + x1 * x2);
        obs.update_rec("O2", x1 + x2 + x3);
    };
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    string err;
    Eigen::MatrixXd expected, got;
    bool ran = false;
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
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        SeqQuadProgram sqp(p, fm, ofw, &pfm, &rm);
        sqp.initialize();

        // the ensemble hessian calc_objective_hessian makes for this dv ensemble
        Covariance good = sqp.calc_objective_hessian();
        if (good.get_col_names().empty())
            throw runtime_error("calc_objective_hessian failed on the test ensemble");
        expected = good.e_ptr()->toDense();

        // start from something that is neither identity nor the ensemble hessian
        int n = expected.rows();
        Eigen::SparseMatrix<double> h(n, n);
        h.setIdentity();
        h *= 5.0;
        sqp.*sqp_private(SqpHessian()) = Covariance(good.get_col_names(), h);

        // seek_ies mode, and a step and gradient change big enough to get past the
        // "too small" check at the top of hessian_update_bfgs
        sqp.*sqp_private(SqpSeekIes()) = true;
        Eigen::VectorXd s_k = Eigen::VectorXd::Constant(n, 0.5);
        Eigen::VectorXd y_k = Eigen::VectorXd::Constant(n, 1.0);
        (sqp.*sqp_private(SqpBfgs()))(s_k, y_k, sqp.*sqp_private(SqpHessian()));
        got = (sqp.*sqp_private(SqpHessian())).e_ptr()->toDense();
        ran = true;
    }
    catch (const exception& e)
    {
        err = e.what();
    }
    cout.rdbuf(old);
    string rec;
    {
        ifstream fin(name + ".rec");
        stringstream ss;
        ss << fin.rdbuf();
        rec = ss.str();
    }
    kt_cleanup_prefix(name);
    // when setup throws, pull the error lines out of the rec so the log says why
    if (!ran)
    {
        istringstream in(rec);
        string ln;
        while (getline(in, ln))
            if (ln.find("rror") != string::npos)
                err += " | " + ln;
    }

    CHK(ran, "sqp setup and hessian_update_bfgs in seek_ies mode should run, it threw: " + err);
    if (!ran)
        return;
    bool is_ident = got.isApprox(Eigen::MatrixXd::Identity(got.rows(), got.cols()));
    bool is_good = (got.rows() == expected.rows()) && got.isApprox(expected, 1.0e-10);
    stringstream ss;
    ss << "got diagonal " << got.diagonal().transpose() << ", ensemble hessian diagonal " << expected.diagonal().transpose();
    CHK(is_good, "in seek_ies mode with sqp_use_ensemble_approx_hessian a good ensemble hessian should become the hessian, "
        + string(is_ident ? "the hessian was reset to identity" : "the hessian is something else") + ": " + ss.str()
        + " (SQP.cpp:2415-2437)");
    CHK(rec.find("Hessian approximation failed, falling back to identity") == string::npos,
        "a good ensemble hessian should not be reported as failed in the rec file, it says 'Hessian approximation failed, falling back to identity' (SQP.cpp:2425)");
}


// opt with ++base_jacobian, ++hotstart_resfile and stack-based chances: the hotstart branch
// queues the stack runs but never runs them, then goes straight to reading them, so every
// stack run counts as failed and opt stops with "all stack runs failed" without the model
// ever being run.  the else branch (no res file) runs the batch first.  one dec var x1, one
// stack par u1, o1 = x1 + u1 <= 10, risk 0.95, a stack of 5
static void test_opt_hotstart_stack_runs()
{
    cout << "[opt: hotstart res file with stack chances reads stack runs that were never run]" << endl;
    string name = "selftest_kt_opthot";
    {
        ofstream f(name + ".pst");
        f << "pcf" << endl
          << "* control data" << endl
          << "restart estimation" << endl
          << "2 1 2 0 1" << endl
          << "1 1 single point 1 0 0" << endl
          << "5.0 2.0 0.3 0.03 10" << endl
          << "5.0 5.0 0.001" << endl
          << "0.1" << endl
          << "1 0.01 3 3 0.01 3" << endl
          << "0 0 0" << endl
          << "* parameter groups" << endl
          << "pg absolute 0.1 0.0 switch 2.0 parabolic" << endl
          << "pu absolute 0.1 0.0 switch 2.0 parabolic" << endl
          << "* parameter data" << endl
          << "x1 none relative 0.5 0.0 1.0 pg 1.0 0.0 1" << endl
          << "u1 none relative 1.0 0.5 1.5 pu 1.0 0.0 1" << endl
          << "* observation groups" << endl
          << "l_c" << endl
          << "* observation data" << endl
          << "o1 10.0 1.0 l_c" << endl
          << "* model command line" << endl
          << "echo" << endl
          << "* model input/output" << endl
          << "x.tpl x.dat" << endl
          << "y.ins y.dat" << endl
          << "++opt_dec_var_groups(pg)" << endl
          << "++opt_risk(0.95)" << endl
          << "++opt_stack_size(5)" << endl
          << "++base_jacobian(" << name << ".base.jcb)" << endl
          << "++hotstart_resfile(" << name << ".base.res)" << endl;
    }
    {
        // d o1 / d x1 = 1
        Eigen::SparseMatrix<double> m(1, 1);
        m.insert(0, 0) = 1.0;
        pest_utils::save_binary(name + ".base.jcb", vector<string>{ "O1" }, vector<string>{ "X1" }, m);
    }
    {
        ofstream f(name + ".base.res");
        f << "name group measured modelled residual weight" << endl
          << "o1 l_c 10.0 1.5 8.5 1.0" << endl;
    }
    auto model = [](Parameters& pars, Observations& obs)
    {
        obs.update_rec("O1", pars.get_rec("X1") + pars.get_rec("U1"));
    };
    string err;
    int n_runs = -1;
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    try
    {
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        fm.open_ofile_ext("rst");
        Pest p;
        {
            ifstream fin(name + ".pst");
            p.process_ctl_file(fin, name + ".pst", frec);
        }
        p.check_inputs(frec);
        OutputFileWriter ofw(fm, p);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        Covariance parcov;
        // left alone if the iteration throws, as in test_opt_ext_var_column_order
        sequentialLP* slp = new sequentialLP(p, &rm, parcov, &fm, ofw, pfm);
        try
        {
            slp->solve_iteration();
        }
        catch (const exception& e)
        {
            err = e.what();
        }
        n_runs = rm.get_total_runs();
        if (err.empty())
            delete slp;
        fm.close_file("rst");
        fm.close_file("rec");
        flog.close();
    }
    catch (const exception& e)
    {
        err = string("setup threw: ") + e.what();
    }
    cout.rdbuf(old);
    kt_remove_prefix(name);
    CHK(err.empty() && (n_runs >= 5),
        "opt hotstart with stack chances should make the 5 stack runs before reading them, it made " +
        to_string(n_runs) + " model runs and stopped with: " + (err.empty() ? string("(no error)") : err) +
        " (sequential_lp.cpp:1278, 1303)");
}

// ---- linear algebra problems from the code review -------------------------------------

static Eigen::SparseMatrix<double> rev_sparse(const Eigen::MatrixXd& d)
{
    Eigen::SparseMatrix<double> s = d.sparseView();
    return s;
}

// maxsing is the number of singular values to keep.  the dense solve of SVD_EIGEN and
// SVD_REDSVD (the one the ensemble solves use) keeps maxsing + 1
static void test_rev_svd_maxsing()
{
    cout << "[maxsing is the number of singular values the dense svd keeps]" << endl;
    Eigen::MatrixXd A0 = Eigen::MatrixXd::Zero(3, 3);
    A0(0, 0) = 3.0; A0(1, 1) = 2.0; A0(2, 2) = 1.0;
    // the sparse solve of the same class, as the reference: it keeps maxsing values
    {
        SVD_EIGEN svd(1, 1.0e-10);
        Eigen::SparseMatrix<double> As = rev_sparse(A0), U, Vt;
        Eigen::VectorXd s, s_trunc;
        svd.solve_ip(As, s, U, Vt, s_trunc);
        CHK(s.size() == 1, "SVD_EIGEN sparse solve with maxsing 1 keeps 1 singular value, got " + to_string(s.size()));
    }
    for (int maxsing : { 1, 2 })
    {
        try
        {
            SVD_EIGEN svd;
            Eigen::MatrixXd A = A0, s, U, V;
            svd.solve_ip(A, s, U, V, 1.0e-10, (double)maxsing);
            CHK(s.size() == maxsing, "SVD_EIGEN dense solve of diag(3,2,1) with maxsing " + to_string(maxsing)
                + " should keep " + to_string(maxsing) + " singular values, got " + to_string(s.size()) + " (SVDPackage.cpp:262)");
        }
        catch (exception& e)
        {
            CHK(false, string("SVD_EIGEN dense solve threw: ") + e.what());
        }
        try
        {
            SVD_REDSVD svd;
            Eigen::MatrixXd A = A0, s, U, V;
            svd.solve_ip(A, s, U, V, 1.0e-10, maxsing);
            CHK(s.size() == maxsing, "SVD_REDSVD dense solve of diag(3,2,1) with maxsing " + to_string(maxsing)
                + " should keep " + to_string(maxsing) + " singular values, got " + to_string(s.size()) + " (SVDPackage.cpp:122)");
        }
        catch (exception& e)
        {
            CHK(false, string("SVD_REDSVD dense solve threw: ") + e.what());
        }
    }
}

// a 2 x 2 matrix file with its own names (a1, a2)
static void rev_write_mat(const string& fname, double v11, double v12, double v22)
{
    ofstream f(fname);
    f << "2 2 1" << endl
      << v11 << " " << v12 << endl
      << v12 << " " << v22 << endl
      << "* row and column names" << endl
      << "a1" << endl << "a2" << endl;
}

// the covariance_matrix block of a .unc file, as documented in the users manual (figure B.3)
static void test_rev_unc_cov_block()
{
    cout << "[the covariance_matrix block of a .unc file]" << endl;
    string unc = "selftest_rev_unc.unc", mat = "selftest_rev_unc_c.mat", lst = "selftest_rev_unc_list.dat";
    rev_write_mat(mat, 4.0, 1.0, 9.0);
    {
        ofstream f(lst);
        f << "p1" << endl << "p2" << endl;
    }
    // file, variance_multiplier, parameter_list_file - the order the manual shows
    {
        ofstream f(unc);
        f << "START COVARIANCE_MATRIX" << endl
          << "file " << mat << endl
          << "variance_multiplier 1.0" << endl
          << "parameter_list_file " << lst << endl
          << "END COVARIANCE_MATRIX" << endl;
    }
    try
    {
        Covariance cov;
        vector<string> ordered;
        cov.from_uncertainty_file(unc, ordered);
        vector<string> rn = cov.get_row_names();
        string got;
        for (auto& n : rn) got += n + " ";
        CHK((rn.size() == 2) && (rn[0] == "P1") && (rn[1] == "P2"),
            "file + parameter_list_file: names should be P1 P2 from the list file, got " + got + "(covariance.cpp:1669)");
        Eigen::MatrixXd d = cov.e_ptr()->toDense();
        CHK((d.rows() == 2) && (abs(d(0, 0) - 4.0) < 1.0e-10) && (abs(d(0, 1) - 1.0) < 1.0e-10) && (abs(d(1, 1) - 9.0) < 1.0e-10),
            "file + parameter_list_file: values are the ones in the matrix file");
    }
    catch (exception& e)
    {
        CHK(false, string("file + parameter_list_file should load with names P1 P2, but it threw: ") + e.what() + " (covariance.cpp:1669)");
    }
    // the same block with parameter_list_file listed first
    {
        ofstream f(unc);
        f << "START COVARIANCE_MATRIX" << endl
          << "parameter_list_file " << lst << endl
          << "file " << mat << endl
          << "END COVARIANCE_MATRIX" << endl;
    }
    try
    {
        Covariance cov;
        vector<string> ordered;
        cov.from_uncertainty_file(unc, ordered);
        vector<string> rn = cov.get_row_names();
        string got;
        for (auto& n : rn) got += n + " ";
        CHK((rn.size() == 2) && (rn[0] == "P1") && (rn[1] == "P2"),
            "parameter_list_file + file: names should be P1 P2 from the list file, got " + got + "(covariance.cpp:1669)");
    }
    catch (exception& e)
    {
        CHK(false, string("parameter_list_file + file should load with names P1 P2, but it threw: ") + e.what());
    }
    // a matrix file whose name has 'end' in it
    string trend = "selftest_rev_unc_trend.mat";
    rev_write_mat(trend, 4.0, 1.0, 9.0);
    {
        ofstream f(unc);
        f << "START COVARIANCE_MATRIX" << endl
          << "file " << trend << endl
          << "END COVARIANCE_MATRIX" << endl;
    }
    try
    {
        Covariance cov;
        vector<string> ordered;
        cov.from_uncertainty_file(unc, ordered);
        vector<string> rn = cov.get_row_names();
        CHK((rn.size() == 2) && (rn[0] == "A1") && (rn[1] == "A2"),
            "a matrix file named ..trend.mat loads its 2 names, got " + to_string(rn.size()));
    }
    catch (exception& e)
    {
        CHK(false, string("a matrix file named ") + trend + " should load, but it threw: " + e.what() + " (covariance.cpp:1662)");
    }
    // a keyword that is not one of the five is reported as not recognized
    {
        ofstream f(unc);
        f << "START COVARIANCE_MATRIX" << endl
          << "file " << mat << endl
          << "bogus_keyword 1.0" << endl
          << "END COVARIANCE_MATRIX" << endl;
    }
    try
    {
        Covariance cov;
        vector<string> ordered;
        cov.from_uncertainty_file(unc, ordered);
        CHK(false, "an unknown keyword in the block should be an error, but the file loaded");
    }
    catch (exception& e)
    {
        string msg = e.what();
        CHK(msg.find("unrecognized token") != string::npos,
            "an unknown keyword should be reported as an unrecognized token, got: " + msg + " (covariance.cpp:1677)");
    }
    kt_cleanup_prefix("selftest_rev_unc");
}

// the prior variance of a prediction is y^T C y with C in the order of the jacobian
// columns.  a parcov file lists its pars in any order, and Constraints::update_chance_offsets
// (constraints.cpp:1095-1102) hands the parcov from try_from() straight to LinearAnalysis
// with a jacobian in control file order.  this does the same calls
static void test_rev_prior_pred_var_order()
{
    cout << "[prior prediction variance with a parcov in a different order to the jacobian]" << endl;
    string name = "selftest_rev_lapv";
    // var(p1) = 1, var(p2) = 100, listed p2 first
    {
        ofstream f(name + ".cov");
        f << "2 2 1" << endl
          << "100.0 0.0" << endl
          << "0.0 1.0" << endl
          << "* row and column names" << endl
          << "p2" << endl << "p1" << endl;
    }
    kt_write_pst(name, { "p1 none relative 1.0 -1000.0 1000.0 pg 1.0 0.0 1",
                         "p2 none relative 1.0 -1000.0 1000.0 pg 1.0 0.0 1" },
                 {}, { "o1 1.0 0.0 og" }, { "og" }, {}, { "++parcov(" + name + ".cov)" });
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    double var = -999.0;
    string err, order;
    try
    {
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        fm.open_default_files(false);
        Pest p;
        {
            ifstream fin(name + ".pst");
            p.process_ctl_file(fin, name + ".pst", fm.rec_ofstream());
        }
        // as constraints.cpp:641-649
        Covariance parcov;
        parcov.try_from(p, fm);
        for (auto& n : parcov.get_row_names()) order += n + " ";
        // as constraints.cpp:1086-1102: the jacobian in control file order, o1 = p1
        vector<string> rows = { "O1" }, cols = p.get_ctl_ordered_adj_par_names();
        Eigen::MatrixXd jd(1, 2);
        jd << 1.0, 0.0;
        Mat jco(rows, cols, rev_sparse(jd));
        std::mt19937 rgen(1);
        LinearAnalysis la(jco, p, fm, pfm, parcov, &rgen);
        la.set_parcov(parcov);
        la.set_predictions(rows);
        map<string, double> pv = la.prior_prediction_variance();
        var = pv["O1"];
    }
    catch (exception& e)
    {
        err = e.what();
    }
    cout.rdbuf(old);
    CHK(err.empty(), "the prior prediction variance calc ran, error: " + err);
    CHK(abs(var - 1.0) < 1.0e-8, "prediction o1 = p1 with var(p1) = 1 and var(p2) = 100 has a prior variance of 1, got "
        + to_string(var) + " with the parcov from try_from() in the order " + order + "(linear_analysis.cpp:947)");
    kt_cleanup_prefix(name);
}

// a zero weight obs has no information, whatever its standard_deviation is.  the weight
// branch gives it a variance of 1e60, the standard_deviation branch gives it std^2, and
// glm fosm (linear_analysis.cpp:215-228) passes the standard_deviation map
static void test_rev_obscov_zero_weight_std()
{
    cout << "[a zero weight obs with a standard_deviation in the obs noise covariance]" << endl;
    string name = "selftest_rev_ocov";
    kt_write_pst(name, { "p1 none relative 1.0 -1000.0 1000.0 pg 1.0 0.0 1",
                         "p2 none relative 1.0 -1000.0 1000.0 pg 1.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og", "o2 1.0 0.0 og" }, { "og" }, {});
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    double v_std = -999.0, v_nostd = -999.0, post_p2 = -999.0;
    string err;
    try
    {
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        fm.open_default_files(false);
        Pest p;
        {
            ifstream fin(name + ".pst");
            p.process_ctl_file(fin, name + ".pst", fm.rec_ofstream());
        }
        vector<string> onames = { "O1", "O2" }, pnames = { "P1", "P2" };
        map<string, double> no_std, obs_std;
        obs_std["O2"] = 0.1;
        Covariance oc_nostd, oc;
        oc_nostd.from_observation_weights(fm.rec_ofstream(), onames, p.get_ctl_observation_info(), vector<string>(),
            p.get_prior_info_ptr(), no_std);
        oc.from_observation_weights(fm.rec_ofstream(), onames, p.get_ctl_observation_info(), vector<string>(),
            p.get_prior_info_ptr(), obs_std);
        v_nostd = oc_nostd.e_ptr()->toDense()(1, 1);
        v_std = oc.e_ptr()->toDense()(1, 1);
        // what it does to fosm: o1 = p1, o2 = p2, unit prior.  o2 has weight zero, so p2 is
        // not conditioned and keeps its prior variance of 1
        Mat jco(onames, pnames, rev_sparse(Eigen::MatrixXd::Identity(2, 2)));
        Covariance parcov(pnames, rev_sparse(Eigen::MatrixXd::Identity(2, 2)));
        std::mt19937 rgen(1);
        LinearAnalysis la(jco, p, fm, pfm, parcov, &rgen);
        la.set_obscov(oc);
        Mat* post = la.posterior_parameter_ptr();
        post_p2 = post->e_ptr()->toDense()(1, 1);
    }
    catch (exception& e)
    {
        err = e.what();
    }
    cout.rdbuf(old);
    CHK(err.empty(), "the obs covariance and fosm calcs ran, error: " + err);
    stringstream ss;
    ss << "weight zero obs o2: variance without a standard_deviation is " << v_nostd << " (the reference), with standard_deviation 0.1 it should be the same, got "
       << v_std << " (covariance.cpp:1933)";
    CHK(v_nostd >= 1.0e+50, "a zero weight obs without a standard_deviation has the 'no information' variance");
    CHK(v_std >= 1.0e+50, ss.str());
    ss.str("");
    ss << "posterior variance of p2, seen only by zero weight obs o2 (std 0.1), should stay at the prior 1, got " << post_p2;
    CHK(abs(post_p2 - 1.0) < 1.0e-6, ss.str());
    kt_cleanup_prefix(name);
}

// to_uncertainty_file then from_uncertainty_file should give the same covariance back
static void test_rev_to_unc_roundtrip()
{
    cout << "[a covariance written with to_uncertainty_file reads back the same]" << endl;
    string unc = "selftest_rev_tounc.unc";
    vector<string> names = { "P1", "P2" };
    // diagonal: variances 4 and 9
    {
        Eigen::MatrixXd d = Eigen::MatrixXd::Zero(2, 2);
        d(0, 0) = 4.0; d(1, 1) = 9.0;
        Covariance c(names, rev_sparse(d), Mat::MatType::DIAGONAL);
        try
        {
            c.to_uncertainty_file(unc);
            Covariance back;
            vector<string> ordered;
            back.from_uncertainty_file(unc, ordered);
            Eigen::MatrixXd b = back.e_ptr()->toDense();
            stringstream ss;
            ss << "diagonal variances 4 and 9 should read back as 4 and 9, got ";
            if (b.rows() == 2) ss << b(0, 0) << " and " << b(1, 1);
            else ss << b.rows() << " rows";
            ss << " (covariance.cpp:2049)";
            CHK((b.rows() == 2) && (abs(b(0, 0) - 4.0) < 1.0e-8) && (abs(b(1, 1) - 9.0) < 1.0e-8), ss.str());
        }
        catch (exception& e)
        {
            CHK(false, string("diagonal round trip threw: ") + e.what());
        }
    }
    // full matrix.  to_uncertainty_file writes the matrix to emu_cov.mat in the current dir
    {
        Eigen::MatrixXd d(2, 2);
        d << 4.0, 1.0, 1.0, 9.0;
        Covariance c(names, rev_sparse(d), Mat::MatType::SPARSE);
        try
        {
            c.to_uncertainty_file(unc);
            Covariance back;
            vector<string> ordered;
            back.from_uncertainty_file(unc, ordered);
            Eigen::MatrixXd b = back.e_ptr()->toDense();
            CHK((b.rows() == 2) && ((b - d).cwiseAbs().maxCoeff() < 1.0e-8), "the full matrix [[4,1],[1,9]] reads back the same");
        }
        catch (exception& e)
        {
            CHK(false, string("the full matrix [[4,1],[1,9]] should read back, but it threw: ") + e.what() + " (covariance.cpp:2056)");
        }
        remove("emu_cov.mat");
    }
    kt_cleanup_prefix("selftest_rev_tounc");
}

// a matrix written with to_ascii and read with from_ascii is the same matrix
static void test_rev_mat_ascii_roundtrip()
{
    cout << "[a matrix written with to_ascii reads back the same]" << endl;
    string fname = "selftest_rev_ascii.mat";
    vector<string> names = { "P1", "P2" };
    Eigen::MatrixXd d(2, 2);
    d << 1.23456789, 1.23456780, 1.23456780, 1.23456789;
    try
    {
        Covariance c(names, rev_sparse(d));
        c.to_ascii(fname);
        Mat back;
        back.from_ascii(fname);
        Eigen::MatrixXd b = back.e_ptr()->toDense();
        stringstream ss;
        ss.precision(12);
        double diff = (b.rows() == 2) ? (b - d).cwiseAbs().maxCoeff() : -1.0;
        double det = (b.rows() == 2) ? b.determinant() : 0.0;
        ss << "largest difference after the round trip should be < 1e-12, got " << diff << " (covariance.cpp:455)";
        CHK((b.rows() == 2) && (diff < 1.0e-12), ss.str());
        ss.str("");
        ss << "determinant should still be " << d.determinant() << ", got " << det;
        CHK((b.rows() == 2) && (abs(det - d.determinant()) < 1.0e-12), ss.str());
    }
    catch (exception& e)
    {
        CHK(false, string("ascii round trip threw: ") + e.what());
    }
    remove(fname.c_str());
}

// ---- review checks: run managers, template files and instruction files ----

// read one observation from a one-line model output file with a one-line instruction file.
// false (with the message in err) if the read threw
static bool rev_rm_ins_read(const string& tag, const string& pif_marker, const string& ins_line, const string& out_line,
    const string& oname, double& v, string& err)
{
    const string ins_name = "selftest_rev_rm_" + tag + ".ins", out_name = "selftest_rev_rm_" + tag + ".out";
    { ofstream f(ins_name); f << "pif " << pif_marker << endl << ins_line << endl; }
    { ofstream f(out_name); f << out_line << endl; }
    bool ok = true;
    try
    {
        InstructionFile ins(ins_name);
        v = ins.read_output_file(out_name).get_rec(oname);
    }
    catch (const exception& e) { ok = false; err = e.what(); }
    catch (...) { ok = false; err = "something that is not a std::exception"; }
    remove(ins_name.c_str());
    remove(out_name.c_str());
    return ok;
}

// after a fixed observation the cursor sits at the end of the columns that were read, and
// whatever comes next on the instruction line works to the right of there (manual line 1061:
// observations are read left to right, no backward movement; line 1063: a fixed observation
// is the number between columns n1 and n2; line 1117: its place on the line is set by the
// column numbers alone).  the code moves the cursor to the first place the same text shows
// up on the line instead (model_interface.cpp:1998), so with a repeated value it lands too
// far left
static void test_rev_rm_fixed_cursor()
{
    cout << "[instruction file: after a fixed observation the cursor is at the end of its columns]" << endl;
    double v = -999.0;
    string err;
    bool ok = rev_rm_ins_read("fixcur1", "~", "l1 [o1]6:9 !o2!", "0.00 0.00 5.00", "O2", v, err);
    CHK(ok, "'l1 [o1]6:9 !o2!' on '0.00 0.00 5.00' should read, it threw: " + err);
    if (ok)
        CHK(v == 5.0, "'l1 [o1]6:9 !o2!' on '0.00 0.00 5.00': o2 is the number after column 9, 5.00, got " + to_string(v) +
            " (model_interface.cpp:1998)");
    v = -999.0;
    err = "";
    ok = rev_rm_ins_read("fixcur2", "~", "l1 [o1]6:9 ~X~ !o2!", "1.00X1.00X 7.00 X 9.00", "O2", v, err);
    CHK(ok, "'l1 [o1]6:9 ~X~ !o2!' on '1.00X1.00X 7.00 X 9.00' should read 7.00 (the X after column 9 is the one in column 10), it threw: " +
        err + " (model_interface.cpp:1998)");
    if (ok)
        CHK(v == 7.0, "'l1 [o1]6:9 ~X~ !o2!' on '1.00X1.00X 7.00 X 9.00': o2 is 7.00, got " + to_string(v) + " (model_interface.cpp:1998)");
}

// the same for a semi-fixed observation: the cursor ends up at the end of the number that was
// read (manual line 1130), not at the first place the same text shows up (model_interface.cpp:2041)
static void test_rev_rm_semi_cursor()
{
    cout << "[instruction file: after a semi-fixed observation the cursor is at the end of the number read]" << endl;
    double v = -999.0;
    string err;
    bool ok = rev_rm_ins_read("semicur", "~", "l1 (o1)6:9 !o2!", "0.00 0.00 5.00", "O2", v, err);
    CHK(ok, "'l1 (o1)6:9 !o2!' on '0.00 0.00 5.00' should read, it threw: " + err);
    if (ok)
        CHK(v == 5.0, "'l1 (o1)6:9 !o2!' on '0.00 0.00 5.00': o2 is the number after the one in columns 6 to 9, 5.00, got " +
            to_string(v) + " (model_interface.cpp:2041)");
}

// a semi-fixed observation is the whole number that has a character between the two columns:
// from the first non-blank at or after n1 the number runs out to the nearest whitespace or
// comma on EITHER side, and it can be wider than the columns (manual line 1120; line 1124:
// "at least part of the number" has to fall between the columns).  the code only reads to the
// right of that character (model_interface.cpp:2029), so a number that starts left of n1
// loses its front, and it does not stop at a comma (model_interface.cpp:2035)
static void test_rev_rm_semi_whole_number()
{
    cout << "[instruction file: a semi-fixed observation reads the whole number, out to whitespace or comma on both sides]" << endl;
    double v = -999.0;
    string err;
    bool ok = rev_rm_ins_read("semiwhole1", "~", "l1 (o1)5:6", "  123.456  ", "O1", v, err);
    CHK(ok, "'l1 (o1)5:6' on '  123.456  ' should read, it threw: " + err);
    if (ok)
        CHK(v == 123.456, "'l1 (o1)5:6' on '  123.456  ': the number with characters in columns 5 to 6 is 123.456, got " +
            to_string(v) + " (model_interface.cpp:2029)");
    v = -999.0;
    err = "";
    ok = rev_rm_ins_read("semiwhole2", "~", "l1 (o1)5:9", "1.0,2.5,3.0", "O1", v, err);
    CHK(ok, "'l1 (o1)5:9' on '1.0,2.5,3.0' should read 2.5, the number between the commas either side of column 5, it threw: " +
        err + " (model_interface.cpp:2035)");
    if (ok)
        CHK(v == 2.5, "'l1 (o1)5:9' on '1.0,2.5,3.0': the number is 2.5, got " + to_string(v) + " (model_interface.cpp:2035)");
}

// a non-fixed observation ends at whitespace, a comma, the end of the line "or the first
// character of a secondary marker which follows" it on the instruction line (manual line
// 1137).  this is the manual's own example (lines 1222 to 1230): the % after the number is
// given as a secondary marker so it is kept out of the number.  the code only ends the number
// at a delimiter (model_interface.cpp:2067), so it tries to read '21.345634%'
static void test_rev_rm_free_ends_at_marker()
{
    cout << "[instruction file: a non-fixed observation ends at the secondary marker that follows it]" << endl;
    double v = -999.0;
    string err;
    bool ok = rev_rm_ins_read("freemark", "*", "l1 *=* !sws! *%*", "SOIL WATER CONTENT (NO CORRECTION)=21.345634%", "SWS", v, err);
    CHK(ok, "'l1 *=* !sws! *%*' on 'SOIL WATER CONTENT (NO CORRECTION)=21.345634%' should read 21.345634, it threw: " + err +
        " (model_interface.cpp:2067)");
    if (ok)
        CHK(v == 21.345634, "'l1 *=* !sws! *%*' should read 21.345634, got " + to_string(v) + " (model_interface.cpp:2067)");
}

// the tab instruction tn puts the cursor on column n of the line (manual lines 1049 to
// 1058).  this is the manual's example line, where the colon after TIME(3) is in column 60,
// so 't60 %=% !a3!' reads the last number.  the code has no tab instruction
// (model_interface.cpp:1508 and 1663)
static void test_rev_rm_tab_instruction()
{
    cout << "[instruction file: the tab instruction tn moves the cursor to column n]" << endl;
    const string line = "TIME(1): A = 1.34564E-04, TIME(2): A = 1.45654E-04, TIME(3): A = 1.54982E-04";
    CHK(line.size() >= 60 && line[59] == ':', "the manual's example line has the colon after TIME(3) in column 60");
    double v = -999.0;
    string err;
    bool ok = rev_rm_ins_read("tab", "%", "l1 t60 %=% !a3!", line, "A3", v, err);
    CHK(ok, "'l1 t60 %=% !a3!' should read 1.54982E-04, it threw: " + err + " (model_interface.cpp:1663)");
    if (ok)
        CHK(v == 1.54982E-04, "'l1 t60 %=% !a3!' should read 1.54982E-04, got " + to_string(v));
}

// a parameter value that does not fit its space is written with as many significant figures
// as fit (manual line 703), or it is an error - never a different number.  when squeezing,
// the code drops the second to last character if it is a 0, taking it for the leading zero of
// a 2 digit exponent (model_interface.cpp:1151).  9.96e99 rounds to 1.0e+100, where that 0 is
// a digit of the exponent, so a 7 wide space gets 1.0e+10
static void test_rev_rm_tpl_squeeze_exponent()
{
    cout << "[template file: squeezing a number into a narrow space never changes its exponent]" << endl;
    const string tpl = "selftest_rev_rm_squeeze.tpl", inp = "selftest_rev_rm_squeeze.in";
    for (double val : { 9.96e98, 9.96e99 })
    {
        { ofstream f(tpl); f << "ptf ~" << endl << "~p1   ~" << endl; }
        remove(inp.c_str());
        stringstream sv;
        sv << val;
        bool threw = false;
        string written, err;
        try
        {
            TemplateFile tf(tpl);
            Parameters pars;
            pars.insert("P1", val);
            tf.write_input_file(inp, pars);
            ifstream f(inp);
            getline(f, written);
        }
        catch (const exception& e) { threw = true; err = e.what(); }
        catch (...) { threw = true; err = "something that is not a std::exception"; }
        if (threw)
        {
            CHK(true, "refusing a value that does not fit is fine");
            continue;
        }
        double got = 0.0;
        bool parsed = true;
        try { got = stod(written); }
        catch (...) { parsed = false; }
        CHK(parsed && (abs(got - val) <= 0.1 * val), sv.str() + " written to a 7 wide space should be refused or come out within 10% of " +
            sv.str() + ", the model input file has '" + written + "' (model_interface.cpp:1151)");
    }
    remove(tpl.c_str());
    remove(inp.c_str());
}

// a run that fails for good goes in the failed run file once (RunManagerAbstract.cpp:585:
// "if this run just crossed the failure threshold").  the test is status <= -max_run_fail
// (RunManagerAbstract.cpp:586, 395), which stays true on every later call, so the same run
// is added again each time
static void test_rev_rm_failed_run_stored_once()
{
    cout << "[run manager: a run that failed for good is in the failed run file once]" << endl;
    const string stor = "selftest_rev_rm_fail1.rns", rnf = "selftest_rev_rm_fail1.rnf";
    remove(stor.c_str());
    remove(rnf.c_str());
    try
    {
        RunManagerSerial rm(vector<string>(), vector<string>(), vector<string>(), vector<string>(), vector<string>(),
            stor, filesystem::current_path().string(), 3, false, "", 1, false, false);
        vector<string> par_names{ "P1" }, obs_names{ "O1" };
        rm.initialize(par_names, obs_names);
        Parameters pars;
        pars.insert("P1", 1.5);
        int id = rm.add_run(pars);
        vector<int> n_stored;
        for (int i = 0; i < 5; i++)
        {
            rm.update_run_failed(id);
            n_stored.push_back(rm.get_num_failed_stored());
        }
        CHK(n_stored[1] == 0, "with max_run_fail 3, two failures do not put the run in the failed run file, it holds " + to_string(n_stored[1]));
        CHK(n_stored[2] == 1, "the third failure puts the run in the failed run file, it holds " + to_string(n_stored[2]));
        CHK(n_stored[4] == 1, "one run that failed 5 times with max_run_fail 3 is in the failed run file once, it holds " +
            to_string(n_stored[4]) + " runs (RunManagerAbstract.cpp:586)");
        CHK(rm.get_num_failed_runs() == 1, "and the run manager still counts 1 failed run, got " + to_string(rm.get_num_failed_runs()));
    }
    catch (const exception& e) { CHK(false, string("failed run file check threw: ") + e.what()); }
    remove(stor.c_str());
    remove(rnf.c_str());
}

#ifndef _WIN32
// restarting from a run storage file has to open the failed run file too, the way
// RunManagerAbstract::initialize_restart does (RunManagerAbstract.cpp:146) and the serial run
// manager gets by not overriding it.  the panther one only restarts the run storage file
// (RunManagerPanther.cpp:612), so the failed run file is never opened and the first run that
// fails for good throws 'stream not good' from update_run_failed (RunManagerAbstract.cpp:592)
static void test_rev_rm_panther_restart_failed_file()
{
    cout << "[panther: a restart opens the failed run file]" << endl;
    const string stor = "selftest_rev_rm_rst.rns", rnf = "selftest_rev_rm_rst.rnf", rmr = "selftest_rev_rm_rst.rmr",
        stor2 = "selftest_rev_rm_rst2.rns", rnf2 = "selftest_rev_rm_rst2.rnf";
    vector<string> par_names{ "P1" }, obs_names{ "O1" };
    // a run storage file with two runs waiting, as an interrupted batch leaves it
    auto make_stor = [&](const string& name)
    {
        remove(name.c_str());
        RunStorage rs(name);
        rs.reset(par_names, obs_names, name);
        rs.add_run(vector<double>{ 1.0 }, "run", 0.0);
        rs.add_run(vector<double>{ 2.0 }, "run", 0.0);
    };
    // the serial run manager: restart, then a run fails for good
    try
    {
        make_stor(stor2);
        remove(rnf2.c_str());
        RunManagerSerial rm(vector<string>(), vector<string>(), vector<string>(), vector<string>(), vector<string>(),
            stor2, filesystem::current_path().string(), 1, false, "", 1, false, false);
        rm.initialize_restart(stor2);
        CHK(rm.get_nruns() == 2, "the serial run manager restarted with the 2 runs in the file");
        CHK(rm.get_num_failed_stored() == 0, "after a serial restart the failed run file is open and empty");
        rm.update_run_failed(0);
        CHK(rm.get_num_failed_stored() == 1, "after a serial restart a run that fails for good goes in the failed run file");
    }
    catch (const exception& e) { CHK(false, string("serial restart threw: ") + e.what()); }
    // the panther run manager: the same restart
    try
    {
        make_stor(stor);
        remove(rnf.c_str());
        ofstream frmr(rmr);
        string port = kt_free_port();
        RunManagerPanther pm(stor, port, frmr, 1, 1.15, 100.0, 1.0e30, false, vector<string>(), vector<string>(), 10, 10, true, 1);
        pm.initialize_restart(stor);
        CHK(pm.get_nruns() == 2, "the panther run manager restarted with the 2 runs in the file");
        int n_failed = -1;
        string err;
        try { n_failed = pm.get_num_failed_stored(); }
        catch (const exception& e) { err = e.what(); }
        CHK(err.empty(), "after a panther restart the failed run file should be open, reading its run count threw: " + err +
            " (RunManagerPanther.cpp:612)");
        if (err.empty())
            CHK(n_failed == 0, "after a panther restart the failed run file is empty, it holds " + to_string(n_failed));
    }
    catch (const exception& e) { CHK(false, string("panther restart threw: ") + e.what()); }
    for (const string& f : { stor, rnf, rmr, stor2, rnf2 })
        remove(f.c_str());
}

// a stand-in panther agent on its own thread.  it answers the master's start-up messages,
// takes the first run it is given and straight away sends partial results for that run id
// under the group id of the batch before.  when told to (send_current) it sends partial
// results under the group id the run came with.  it never finishes the run
struct RevRmPartialAgent
{
    int sock = -1;
    atomic<bool> got_run{ false }, stale_sent{ false }, send_current{ false }, current_sent{ false }, quit{ false };
    thread t;
    static bool send_partial(int s, int64_t group_id, int64_t run_id, double o1, double o2)
    {
        Parameters pars;
        pars.insert("P1", 1.0);
        Observations obs;
        obs.insert("O1", o1);
        obs.insert("O2", o2);
        vector<int8_t> data = Serialization::serialize(pars, vector<string>{ "P1" }, obs, vector<string>{ "O1", "O2" }, 0.0);
        return NetPackage(NetPackage::PackType::PARTIAL_OBS, group_id, run_id, "").send(s, data.data(), data.size()).first > 0;
    }
    RevRmPartialAgent(const string& port)
    {
        w_init();
        sock = (int)::socket(AF_INET, SOCK_STREAM, 0);
        sockaddr_in addr;
        memset(&addr, 0, sizeof(addr));
        addr.sin_family = AF_INET;
        addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
        addr.sin_port = htons((unsigned short)stoi(port));
        if (::connect(sock, (sockaddr*)&addr, sizeof(addr)) != 0) { w_close(sock); sock = -1; return; }
        t = thread([this]()
        {
            char d = '\0';
            int64_t group_id = 0, run_id = 0;
            while (!quit)
            {
                NetPackage in;
                if (in.recv(sock).first <= 0) return;
                NetPackage::PackType ty = in.get_type();
                if (ty == NetPackage::PackType::REQ_RUNDIR)
                {
                    string dir = "rev_rm_partial_agent";
                    NetPackage(NetPackage::PackType::RUNDIR, 0, 0, "").send(sock, dir.c_str(), dir.size());
                }
                else if (ty == NetPackage::PackType::REQ_LINPACK)
                    NetPackage(NetPackage::PackType::LINPACK, 0, 0, "").send(sock, &d, 0);
                else if (ty == NetPackage::PackType::START_RUN)
                {
                    group_id = in.get_group_id();
                    run_id = in.get_run_id();
                    got_run = true;
                    // one of the two observations, under the group id of the batch before
                    if (send_partial(sock, group_id - 1, run_id, 777.0, Transformable::no_data))
                        stale_sent = true;
                    break;
                }
            }
            while (!quit && !send_current)
                this_thread::sleep_for(chrono::milliseconds(20));
            if (!quit && send_partial(sock, group_id, run_id, 1.0, 2.0))
                current_sent = true;
            while (!quit)
                this_thread::sleep_for(chrono::milliseconds(20));
        });
    }
    void stop()
    {
        quit = true;
        if (sock >= 0) { w_close(sock); sock = -1; }
        if (t.joinable()) t.join();
    }
    ~RevRmPartialAgent() { stop(); }
};

// run ids start again from zero every batch, so a message about a run only means something
// with its group id.  results that come in under another group id are ignored
// (RunManagerPanther.cpp:2485), but partial results are left out of that test, so partial
// results sent late for run 0 of the batch before are stored as run 0 of this batch
// (RunManagerPanther.cpp:2540).  every wait here has a time limit, about 4 s in all
static void test_rev_rm_panther_stale_partial()
{
    cout << "[panther: partial results from another batch are not stored into this batch's run]" << endl;
    string rmr = "selftest_rev_rm_ppart.rmr", stor = "selftest_rev_rm_ppart.rns";
    try
    {
        ofstream frmr(rmr);
        string port = kt_free_port();
        RunManagerPanther pm(stor, port, frmr, 1, 1.15, 100.0, 1.0e30, false, vector<string>(), vector<string>(), 10, 10, true, 1);
        Parameters ip;
        ip.insert("P1", 1.0);
        Observations io;
        io.insert("O1", 1.0);
        io.insert("O2", 1.0);
        pm.initialize(ip, io);
        RevRmPartialAgent agent(port);
        CHK(agent.sock >= 0, "the stand-in agent connected to the master on port " + port);
        int run_id = pm.add_run(ip);
        pm.begin_batch();
        auto since = [](chrono::steady_clock::time_point t) { return chrono::duration<double>(chrono::steady_clock::now() - t).count(); };
        auto t0 = chrono::steady_clock::now();
        while ((!agent.stale_sent) && (since(t0) < 10.0))
            pm.run_slice(0.05);
        CHK(agent.got_run && agent.stale_sent, "the stand-in agent was given the run and sent partial results under the last batch's group id");
        // time for the master to read the message
        auto t1 = chrono::steady_clock::now();
        while (since(t1) < 1.5)
            pm.run_slice(0.05);
        int n_rep = -1, n_tot = -1;
        bool has = pm.get_partial_info(run_id, n_rep, n_tot);
        CHK(!has, "partial results sent under the group id of the batch before should be ignored, the master stored them for run " +
            to_string(run_id) + " of this batch (" + to_string(n_rep) + " of " + to_string(n_tot) +
            " observations) (RunManagerPanther.cpp:2540)");
        // and the ones for this batch are kept
        agent.send_current = true;
        auto t2 = chrono::steady_clock::now();
        while ((!agent.current_sent) && (since(t2) < 5.0))
            pm.run_slice(0.05);
        auto t3 = chrono::steady_clock::now();
        while (since(t3) < 1.5)
            pm.run_slice(0.05);
        n_rep = -1; n_tot = -1;
        has = pm.get_partial_info(run_id, n_rep, n_tot);
        CHK(agent.current_sent && has && (n_rep == 2) && (n_tot == 2),
            "partial results sent under this batch's group id are stored, 2 of 2 observations (got " + to_string(n_rep) + " of " + to_string(n_tot) + ")");
        pm.end_batch();
        agent.stop();
    }
    catch (const exception& e) { CHK(false, string("stale partial results check threw: ") + e.what()); }
    remove(rmr.c_str());
    remove(stor.c_str()); remove("selftest_rev_rm_ppart.rnf");
}
#endif

// ---- utilities / control file reading / transforms: review findings ---------------------
// each of these checks the reference behaviour and fails on the code as it stands

// box-muller takes log(v1) with v1 in [0,1), so a generator output of 0 gives log(0).
// mt19937 with the default seed puts out a 0 after 3146916115 draws
static void test_rev_util_std_normal_zero_draw()
{
    cout << "[draw_standard_normal is finite when the generator puts out 0]" << endl;
    std::mt19937 g;
    g.discard(3146916115ULL);
    std::mt19937 peek = g;
    unsigned long first = peek();
    CHK(first == 0, "the next mt19937 output after the discard is 0 (test setup): " + to_string(first));
    double d = draw_standard_normal(g);
    CHK(std::isfinite(d), "a standard normal draw should be finite, got " + to_string(d) +
        " (pest_data_structs.cpp:3192)");
}

// ++tie_by_group works out ratio = par / tie_to with no check for a zero tie_to value.
// the explicit tied par paths use a ratio of 1.0 when both are zero
static void test_rev_util_tie_by_group_zero()
{
    cout << "[tie_by_group with pars that start at 0.0]" << endl;
    string name = "selftest_rev_util_tbg";
    kt_write_pst(name, { "p1 none relative 0.0 -10.0 10.0 pg 1.0 0.0 1",
                         "p2 none relative 0.0 -10.0 10.0 pg 1.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og" }, { "og" }, {}, { "++tie_by_group(true)" });
    ofstream frec(name + ".rec");
    try
    {
        Pest p;
        stringstream cap;
        streambuf* old = cout.rdbuf(cap.rdbuf());
        try { kt_load(p, name, frec); }
        catch (...) { cout.rdbuf(old); throw; }
        cout.rdbuf(old);
        const map<string, pair<string, double>> tied = p.get_base_par_tran_seq().get_tied_ptr()->get_items();
        CHK(tied.size() == 1, "one of the two pars is tied to the other: " + to_string(tied.size()));
        for (auto& t : tied)
            CHK(std::isfinite(t.second.second), t.first + " tied to " + t.second.first +
                " should have a finite ratio (1.0 like the explicit tied pars), got " + to_string(t.second.second) +
                " (Pest.cpp:1564)");
        // the base par values through the transform, then with the parent moved to 3
        Parameters pars = p.get_ctl_parameters();
        p.get_base_par_tran_seq().ctl2active_ctl_ip(pars);
        Parameters moved = pars;
        p.get_base_par_tran_seq().active_ctl2ctl_ip(pars);
        bool finite = true;
        string vals;
        for (auto& pv : pars)
        {
            vals += " " + pv.first + "=" + to_string(pv.second);
            if (!std::isfinite(pv.second)) finite = false;
        }
        CHK(finite, "the base par values come back from active_ctl2ctl as they went in (0.0), got:" + vals);
        for (auto& pv : moved)
            moved.update_rec(pv.first, 3.0);
        p.get_base_par_tran_seq().active_ctl2ctl_ip(moved);
        finite = true;
        vals = "";
        for (auto& pv : moved)
        {
            vals += " " + pv.first + "=" + to_string(pv.second);
            if (!std::isfinite(pv.second)) finite = false;
        }
        CHK(finite, "with the parent moved to 3.0 the tied par is a finite number, got:" + vals);
    }
    catch (const exception& e)
    {
        CHK(false, string("tie_by_group case threw: ") + e.what());
    }
    frec.close();
    kt_cleanup(name);
}

// reads a control file with the given prior info lines and reports what was read
static void rev_util_pi_case(const string& label, const vector<string>& pi_lines, const vector<string>& opts)
{
    string name = "selftest_rev_util_pi";
    kt_write_pst(name, { "p1 none relative 1.0 0.1 10.0 pg 1.0 0.0 1",
                         "p2 none relative 2.0 0.1 10.0 pg 1.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og" }, { "og", "regul" }, pi_lines, opts);
    ofstream frec(name + ".rec");
    try
    {
        Pest p;
        stringstream cap;
        streambuf* old = cout.rdbuf(cap.rdbuf());
        try { kt_load(p, name, frec); }
        catch (...) { cout.rdbuf(old); throw; }
        cout.rdbuf(old);
        const vector<string>& pinames = p.get_ctl_ordered_pi_names();
        string got;
        for (auto& n : pinames) got += " " + n;
        CHK(pinames.size() == 2 && p.get_prior_info().size() == 2,
            label + ": 2 prior info equations are read, got " + to_string(pinames.size()) + ":" + got);
        bool has2 = find(pinames.begin(), pinames.end(), "PI2") != pinames.end();
        CHK(has2, label + ": PI2 is one of them");
        if (has2)
        {
            PriorInformationRec rec = p.get_prior_info().get_pi_rec("PI2");
            vector<PIAtom> atoms = rec.get_atoms();
            string astr;
            for (auto& a : atoms) astr += " " + to_string(a.factor) + "*" + a.par_name;
            CHK(atoms.size() == 2 && atoms[0].par_name == "P1" && atoms[1].par_name == "P2" &&
                atoms[0].factor == 1.0 && atoms[1].factor == 1.0,
                label + ": PI2 is 1.0 * p1 + 1.0 * p2, got" + astr);
            CHK(rec.get_obs_value() == 2.0 && rec.get_weight() == 1.0,
                label + ": PI2 has value 2.0 and weight 1.0, got " + to_string(rec.get_obs_value()) + " and " +
                to_string(rec.get_weight()));
        }
    }
    catch (const exception& e)
    {
        CHK(false, label + ": reading the control file threw: " + e.what());
    }
    frec.close();
    kt_cleanup(name);
}

// a prior info equation can run over several lines, each continuation line starting with
// '&' and a space.  the '&' is left in the equation, and a continuation line that is the
// last line of the file is never added
static void test_rev_util_pi_continuation()
{
    cout << "[prior information '&' continuation lines]" << endl;
    vector<string> one_line{ "pi1 1.0 * p1 = 1.0 1.0 regul",
                             "pi2 1.0 * p1 + 1.0 * p2 = 2.0 1.0 regul" };
    vector<string> two_line{ "pi1 1.0 * p1 = 1.0 1.0 regul",
                             "pi2 1.0 * p1",
                             "& + 1.0 * p2 = 2.0 1.0 regul" };
    // the same equations on one line each, to show the case itself is good
    rev_util_pi_case("one line each, ++ line after", one_line, { "++max_run_fail(2)" });
    rev_util_pi_case("one line each, last line of file", one_line, {});
    rev_util_pi_case("continuation, ++ line after", two_line, { "++max_run_fail(2)" });
    rev_util_pi_case("continuation, last line of file", two_line, {});
}

// a par whose name starts with "log" is taken for log(...) in a prior info equation
static void test_rev_util_pi_log_named_par()
{
    cout << "[prior information with a par named log_k1]" << endl;
    // the control file reader
    string name = "selftest_rev_util_pilog";
    kt_write_pst(name, { "log_k1 none relative 1.0 0.1 10.0 pg 1.0 0.0 1",
                         "k2 log factor 2.0 0.1 10.0 pg 1.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og" }, { "og", "regul" },
                 { "pi1 1.0 * log_k1 = 2.0 1.0 regul", "pi2 1.0 * log(k2) = 0.3 1.0 regul" },
                 { "++max_run_fail(2)" });
    ofstream frec(name + ".rec");
    try
    {
        Pest p;
        stringstream cap;
        streambuf* old = cout.rdbuf(cap.rdbuf());
        try { kt_load(p, name, frec); }
        catch (...) { cout.rdbuf(old); throw; }
        cout.rdbuf(old);
        vector<PIAtom> a2 = p.get_prior_info().get_pi_rec("PI2").get_atoms();
        CHK(a2.size() == 1 && a2[0].par_name == "K2" && a2[0].log_trans,
            "control file: log(k2) is par K2 with the log flag (this one is right)");
        vector<PIAtom> a1 = p.get_prior_info().get_pi_rec("PI1").get_atoms();
        CHK(a1.size() == 1 && a1[0].par_name == "LOG_K1" && !a1[0].log_trans,
            "control file: '1.0 * log_k1' is par LOG_K1 with no log, got par '" +
            (a1.size() == 1 ? a1[0].par_name : string("?")) + "' log flag " +
            (a1.size() == 1 && a1[0].log_trans ? "true" : "false") + " (PriorInformation.cpp:251)");
    }
    catch (const exception& e)
    {
        CHK(false, string("control file with log_k1 in prior info threw: ") + e.what());
    }
    frec.close();
    kt_cleanup(name);

    // the external prior information file path: name, equation, weight, group
    try
    {
        PriorInformation pi;
        pi.AddRecord(vector<string>{ "PI1", "1.0 * LOG_K1 = 2.0", "1.0", "REGUL" });
        vector<PIAtom> a1 = pi.get_pi_rec("PI1").get_atoms();
        CHK(a1.size() == 1 && a1[0].par_name == "LOG_K1" && !a1[0].log_trans,
            "external file: '1.0 * log_k1' is par LOG_K1 with no log, got par '" +
            (a1.size() == 1 ? a1[0].par_name : string("?")) + "' log flag " +
            (a1.size() == 1 && a1[0].log_trans ? "true" : "false") + " (PriorInformation.cpp:318)");
    }
    catch (const exception& e)
    {
        CHK(false, string("external style record with log_k1 threw: ") + e.what());
    }
}

// the old jacobian format stores each entry's position as one 4 byte integer,
// row + 1 + col * nrow.  for nrow * ncol over 2^31 that does not fit, and the entry is
// written at a wrong position instead of the save being refused
static void test_rev_util_orgfmt_big_index()
{
    cout << "[save_binary_orgfmt with nrow * ncol > 2^31]" << endl;
    string fname = "selftest_rev_util_orgfmt.jcb";
    int n = 70000;
    vector<string> rnames, cnames;
    for (int i = 0; i < n; i++)
    {
        rnames.push_back("R" + to_string(i));
        cnames.push_back("C" + to_string(i));
    }
    Eigen::SparseMatrix<double> m(n, n);
    vector<Eigen::Triplet<double>> trips{ Eigen::Triplet<double>(5, 69999, 7.0) };
    m.setFromTriplets(trips.begin(), trips.end());
    bool saved = false;
    try
    {
        pest_utils::save_binary_orgfmt(fname, rnames, cnames, m);
        saved = true;
    }
    catch (const exception& e)
    {
        // refusing to write a matrix the format cannot hold is a fine answer
        CHK(true, string("save refused: ") + e.what());
    }
    if (saved)
    {
        try
        {
            vector<string> rn, cn;
            Eigen::SparseMatrix<double> back;
            stringstream cap;
            streambuf* old = cout.rdbuf(cap.rdbuf());
            try { pest_utils::read_binary(fname, rn, cn, back); }
            catch (...) { cout.rdbuf(old); throw; }
            cout.rdbuf(old);
            string where;
            for (int k = 0; k < back.outerSize(); ++k)
                for (Eigen::SparseMatrix<double>::InnerIterator it(back, k); it; ++it)
                    where += " (" + to_string(it.row()) + "," + to_string(it.col()) + ")=" + to_string(it.value());
            CHK(back.rows() == n && back.cols() == n && back.nonZeros() == 1 && back.coeff(5, 69999) == 7.0,
                "the entry 7.0 at (5,69999) is read back where it was saved (or the save throws), got:" + where +
                " (utilities.cpp:1741)");
        }
        catch (const exception& e)
        {
            CHK(false, string("reading the saved matrix threw: ") + e.what());
        }
    }
    remove(fname.c_str());
}

// 't', 'T' and 'tru' are read with boolalpha, which only knows "true" and "false", and
// the failed read is never checked, so they come back as false
static void test_rev_util_bool_arg_short_forms()
{
    cout << "[parse_string_arg_to_bool with t, T, tru]" << endl;
    for (const string& s : { string("true"), string("True"), string("1") })
    {
        bool r = false;
        try { r = pest_utils::parse_string_arg_to_bool(s); }
        catch (...) {}
        CHK(r, "'" + s + "' is true (this one is right)");
    }
    for (const string& s : { string("T"), string("t"), string("tru") })
    {
        bool threw = false, r = false;
        try { r = pest_utils::parse_string_arg_to_bool(s); }
        catch (...) { threw = true; }
        CHK(r || threw, "'" + s + "' should be true or be refused with an error, got a silent false (utilities.cpp:961)");
    }
    for (const string& s : { string("F"), string("f"), string("fals") })
    {
        bool threw = false, r = true;
        try { r = pest_utils::parse_string_arg_to_bool(s); }
        catch (...) { threw = true; }
        CHK(!r || threw, "'" + s + "' is false or refused");
    }
}

// check_inputs only looks at parchglim for fixed and tied pars (which never use it), so
// an adjustable par with a parchglim pest++ does not support gets through and
// enforce_par_limits throws on it later, in the middle of the run
static void test_rev_util_parchglim_check()
{
    cout << "[check_inputs and an unsupported parchglim on an adjustable par]" << endl;
    string name = "selftest_rev_util_chglim";
    for (const string& chglim : { string("relative"), string("absolute(1)") })
    {
        kt_write_pst(name, { "p1 none " + chglim + " 1.0 0.1 10.0 pg 1.0 0.0 1",
                             "p2 none relative 2.0 0.1 10.0 pg 1.0 0.0 1" },
                     {}, { "o1 1.0 1.0 og" }, { "og" }, {});
        ofstream frec(name + ".rec");
        stringstream cap;
        streambuf* old = cout.rdbuf(cap.rdbuf());
        bool loaded = false, check_threw = false;
        string enforce_msg = "did not throw";
        Pest p;
        try
        {
            kt_load(p, name, frec);
            p.get_control_info_4_mod().noptmax = 3;
            loaded = true;
            try { p.check_inputs(frec); }
            catch (const exception&) { check_threw = true; }
            // what happens later in the run if the check lets it through
            try
            {
                ofstream flog(name + "_perf.log");
                PerformanceLog pfm(flog);
                Parameters last = p.get_ctl_parameters();
                p.get_base_par_tran_seq().ctl2active_ctl_ip(last);
                Parameters upgrade = last;
                upgrade.update_rec("P1", 1.5);
                p.enforce_par_limits(&pfm, upgrade, last, true, true);
            }
            catch (const exception& e) { enforce_msg = string("threw '") + e.what() + "'"; }
        }
        catch (const exception& e)
        {
            // refusing it while reading the control file is as good as check_inputs refusing it
            check_threw = true;
            enforce_msg = string("control file read threw '") + e.what() + "'";
        }
        cout.rdbuf(old);
        if (chglim == "relative")
            CHK(loaded && !check_threw, "parchglim 'relative' on an adjustable par passes check_inputs (this one is right)");
        else
            CHK(check_threw, "parchglim '" + chglim + "' on an adjustable par should be an error in check_inputs, "
                "but it passed; enforce_par_limits then " + enforce_msg + " (Pest.cpp:246)");
        frec.close();
        kt_cleanup(name);
    }
}


// ---- glm and jacobian problems from the code review (rev_glm) --------------------------

// hands out the protected jacobian routines so they can be called with known runs
struct RevGlmJacProbe : public Jacobian
{
    using Jacobian::Jacobian;
    void set_obs_names(const vector<string>& obs) { base_sim_obs_names = obs; }
    vector<Eigen::Triplet<double> > p_calc_derivative(const string& par, double base_val, list<JacobianRun>& runs,
        const ParameterGroupInfo& gi, const PriorInformation& pi, bool splitswh)
    {
        return calc_derivative(par, base_val, 0, runs, gi, pi, splitswh);
    }
    bool p_forward_diff(const string& par, const Parameters& numeric_pars, const ParameterGroupInfo& gi,
        const ParameterInfo& ctl_par_info, const ParamTransformSeq& pts, double& new_par)
    {
        set<string> oob;
        return forward_diff(par, numeric_pars, gi, ctl_par_info, pts, new_par, oob);
    }
};

// facorig stands in for the current value b0 of a par that has become very small, in the
// change limit equations only (manual 3.2.5).  it must not replace the value the upgrade
// wants.  par none/factor, initial 1000, facorig 0.001 (so facorig * initial = 1), current
// 1.2, upgrade wants 0.01: the factor limit is 1.2 / 5 = 0.24.  the code swaps the 0.01 for
// 1.0 before testing it, sees nothing wrong and lets 0.01 through
static void test_rev_glm_facorig_proposed_value()
{
    cout << "[facorig does not hide an upgrade value that breaks the factor limit]" << endl;
    string name = "selftest_rev_glm_facorig";
    // initial 1.0 is the same move without facorig getting involved (facorig * initial = 0.001)
    for (double initial : { 1.0, 1000.0 })
    {
        stringstream pl;
        pl << "p1 none factor " << initial << " -1.0e+10 1.0e+10 pg 1.0 0.0 1";
        kt_write_pst(name, { pl.str() }, {}, { "o1 1.0 1.0 og" }, { "og" }, {});
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        ofstream frec(name + ".rec");
        try
        {
            Pest p;
            kt_load(p, name, frec);
            Parameters up, last;
            up.insert("P1", 0.01);
            last.insert("P1", 1.2);
            p.enforce_par_limits(&pfm, up, last, true, true);
            double u1 = up.get_rec("P1");
            stringstream ss;
            ss << "initial " << initial << ", facorig " << p.get_control_info().facorig
               << ": 1.2 -> 0.01 with facparmax 5 should stop at 0.24, got " << u1;
            if (initial == 1000.0)
                ss << " (Pest.cpp:1688)";
            CHK(u1 >= 0.24 - 1.0e-9, ss.str());
        }
        catch (const exception& e)
        {
            CHK(false, string("facorig change limit check threw: ") + e.what());
        }
        frec.close();
        flog.close();
        kt_cleanup(name);
    }
}

// nphinored: stop when phi has not been lowered over NPHINORED successive iterations.
// nphinored 3, phi 10, 11, 11, 11: iterations 2, 3 and 4 did not lower phi, so the fourth
// one ends the run.  the other criteria are switched off (phiredstp 0 with nphistp 10,
// relparstp 0)
static void test_rev_glm_nphinored_count()
{
    cout << "[nphinored stops after NPHINORED iterations without a lower phi]" << endl;
    try
    {
        TerminationController tc(50, 0.0, 10, 3, 0.0, 10, false, 0.0);
        vector<double> phis{ 10.0, 11.0, 11.0, 11.0 };
        vector<bool> stop;
        for (double phi : phis)
        {
            PhiComponets pc;
            pc.meas = phi;
            stop.push_back(tc.process_iteration(pc, 1.0));
        }
        CHK(!stop[0] && !stop[1] && !stop[2], "no stop in the first three iterations (two without a lower phi)");
        CHK(stop[3], "nphinored 3, phi 10, 11, 11, 11: three successive iterations without a lower phi "
            "should stop at iteration 4, got stop = " + string(stop[3] ? "true" : "false") +
            " (TerminationController.cpp:154)");
    }
    catch (const exception& e)
    {
        CHK(false, string("nphinored check threw: ") + e.what());
    }
}

// nrelpar: stop when the largest relative par change is below RELPARSTP over NRELPAR
// successive iterations.  nrelpar 3, relparstp 0.01, relative change 0.001 three times while
// phi keeps falling: the third iteration ends the run
static void test_rev_glm_nrelpar_count()
{
    cout << "[nrelpar stops after NRELPAR iterations of small par changes]" << endl;
    try
    {
        TerminationController tc(50, 0.0, 10, 10, 0.01, 3, false, 0.0);
        vector<double> phis{ 10.0, 9.0, 8.0 };
        vector<bool> stop;
        for (double phi : phis)
        {
            PhiComponets pc;
            pc.meas = phi;
            stop.push_back(tc.process_iteration(pc, 0.001));
        }
        CHK(!stop[0] && !stop[1], "no stop after one or two iterations of small par changes");
        CHK(stop[2], "nrelpar 3, relparstp 0.01, relative change 0.001 in three successive iterations "
            "should stop at iteration 3, got stop = " + string(stop[2] ? "true" : "false") +
            " (TerminationController.cpp:165)");
    }
    catch (const exception& e)
    {
        CHK(false, string("nrelpar check threw: ") + e.what());
    }
}

// phiredstp: stop when NPHISTP iterations have (phi_i - phi_min) / phi_i <= PHIREDSTP.  the
// code compares the spread of the NPHISTP lowest phis with phiredstp times the phi of the
// iteration just done, so one iteration with a very high phi ends the run.  phiredstp 0.01,
// nphistp 3, phi 12, 11, 10, 500: only the phi of 10 is within 1% of the lowest
static void test_rev_glm_phiredstp_scale()
{
    cout << "[phiredstp is relative to the low phis, not the current phi]" << endl;
    try
    {
        // three phis within 1% of the lowest: this one should stop
        {
            TerminationController tc(50, 0.01, 3, 10, 0.0, 10, false, 0.0);
            bool stop = false;
            for (double phi : { 10.02, 10.01, 10.0 })
            {
                PhiComponets pc;
                pc.meas = phi;
                stop = tc.process_iteration(pc, 1.0);
            }
            CHK(stop, "phi 10.02, 10.01, 10: three iterations within 1% of the lowest phi stop the run");
        }
        {
            TerminationController tc(50, 0.01, 3, 10, 0.0, 10, false, 0.0);
            vector<bool> stop;
            for (double phi : { 12.0, 11.0, 10.0, 500.0 })
            {
                PhiComponets pc;
                pc.meas = phi;
                stop.push_back(tc.process_iteration(pc, 1.0));
            }
            CHK(!stop[0] && !stop[1] && !stop[2], "phi 12, 11, 10 does not stop (they differ by 9% and 17%)");
            CHK(!stop[3], "phiredstp 0.01, nphistp 3, phi 12, 11, 10, 500: only one iteration is within 1% of "
                "the lowest phi so the run should go on, got stop = " + string(stop[3] ? "true" : "false") +
                " (the spread of 2 is compared with 0.01 * 500) (TerminationController.cpp:159)");
        }
    }
    catch (const exception& e)
    {
        CHK(false, string("phiredstp check threw: ") + e.what());
    }
}

// glm_normal_form(ident): the upgrade should solve (JtQJ + lambda I) u = JtQ r.  the code
// turns each singular value s of JtQJ into s (1 + sqrt(lambda)) instead of s + lambda, so
// a weakly sensitive par gets almost no damping.  J = diag(1, 0.1), unit weights, r = (1, 1)
static void test_rev_glm_ident_lambda()
{
    cout << "[glm_normal_form(ident) adds lambda to the diagonal of the normal matrix]" << endl;
    string name = "selftest_rev_glm_ident";
    kt_write_pst(name, { "p1 none relative 1.0 -100.0 100.0 pg 1.0 0.0 1",
                         "p2 none relative 2.0 -100.0 100.0 pg 1.0 0.0 1" },
                 {}, { "o1 0.0 1.0 og", "o2 0.0 1.0 og" }, { "og" }, {},
                 { "++glm_normal_form(ident)", "++jac_scale(false)" });
    ofstream flog(name + "_perf.log");
    PerformanceLog pfm(flog);
    try
    {
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        fm.open_ofile_ext("svd");
        Pest p;
        kt_load(p, name, frec);
        OutputFileWriter ofw(fm, p);
        CHK(p.get_pestpp_options().get_glm_normal_form() == PestppOptions::GLMNormalForm::IDENT,
            "glm_normal_form(ident) is read from the control file");

        vector<string> pnames{ "P1", "P2" };
        vector<string> onames{ "O1", "O2" };
        Eigen::MatrixXd jm(2, 2);
        jm << 1.0, 0.0,
              0.0, 0.1;
        Eigen::VectorXd var(2);
        var << 1.0, 1.0;
        Eigen::MatrixXd cpd = var.asDiagonal();
        Covariance parcov(pnames, cpd.sparseView(), Mat::MatType::DIAGONAL);

        Parameters p0 = p.get_ctl_parameters();
        ObjectiveFunc obj_func(&p.get_ctl_observations(), &p.get_ctl_observation_info(), &p.get_prior_info());
        KtJacProbe jac(fm);
        std::mt19937 rgen(1);
        QSqrtMatrix q_sqrt(&p.get_ctl_observation_info(), &p.get_prior_info());
        DynamicRegularization regul;
        regul.set_defaults();
        Eigen::VectorXd r(2);
        r << 1.0, 1.0;

        auto upgrade = [&](double lambda)
        {
            jac.set_known(onames, pnames, jm, p0);
            SVDSolver svd(p, fm, &obj_func, p.get_base_par_tran_seq(), jac, ofw, &pfm, parcov, &rgen);
            svd.set_svd_package(PestppOptions::EIGEN);
            Parameters frozen, upgrade_pars, del_pars, grad_pars;
            svd.calc_lambda_upgrade_vec_JtQJ(jac, q_sqrt, regul, r, onames, p0, frozen, lambda,
                upgrade_pars, del_pars, grad_pars);
            Eigen::VectorXd u(2);
            u << del_pars.get_rec("P1"), del_pars.get_rec("P2");
            return u;
        };
        auto vstr = [](const Eigen::VectorXd& v)
        {
            stringstream ss;
            ss << "(" << v(0) << ", " << v(1) << ")";
            return ss.str();
        };
        auto right_u = [&](double lambda)
        {
            Eigen::MatrixXd n_mat = jm.transpose() * jm + lambda * Eigen::MatrixXd::Identity(2, 2);
            Eigen::VectorXd u = n_mat.inverse() * (jm.transpose() * r);
            return u;
        };

        // lambda 0: plain gauss-newton, u = (1, 10)
        {
            Eigen::VectorXd u = upgrade(0.0), right = right_u(0.0);
            CHK(u.allFinite() && (u - right).cwiseAbs().maxCoeff() < 1.0e-8,
                "lambda 0: upgrade should be (JtQJ)^-1 JtQr = " + vstr(right) + ", got " + vstr(u));
        }
        // lambda 1: u = (1 / (1 + 1), 0.1 / (0.01 + 1)) = (0.5, 0.0990099)
        {
            Eigen::VectorXd u = upgrade(1.0), right = right_u(1.0);
            CHK(u.allFinite() && (u - right).cwiseAbs().maxCoeff() < 1.0e-8,
                "lambda 1: upgrade should be (JtQJ + lambda I)^-1 JtQr = " + vstr(right) + ", got " + vstr(u) +
                " (singular values are scaled by 1 + sqrt(lambda)) (SVDSolver.cpp:720)");
        }
        fm.close_file("svd");
        fm.close_file("rec");
    }
    catch (const exception& e)
    {
        CHK(false, string("glm_normal_form(ident) check threw: ") + e.what());
    }
    flog.close();
    kt_cleanup(name);
    remove((name + ".svd").c_str());
}

// split slope analysis: with three runs the two one-sided slopes are compared and, if they
// differ by more than splitreldiff (relative to the smaller one), the smaller slope is used.
// the relative difference is divided by the signed smaller slope, so it is negative whenever
// that slope is negative and the test never fires.  the same three runs with the outputs
// negated must give the same derivative with the sign changed
static void test_rev_glm_split_slope_sign()
{
    cout << "[split slope analysis treats falling and rising outputs alike]" << endl;
    string name = "selftest_rev_glm_split";
    kt_write_pst(name, { "p1 none relative 1.0 -100.0 100.0 pg 1.0 0.0 1" },
                 {}, { "o1 0.0 1.0 og" }, { "og" }, {});
    ofstream flog(name + "_perf.log");
    PerformanceLog pfm(flog);
    try
    {
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        Pest p;
        kt_load(p, name, frec);
        // splitthresh 1.0, splitreldiff 0.5
        ParameterGroupRec rec("PG", "RELATIVE", 0.1, 0.0, "ALWAYS_3", 1.0, "PARABOLIC", 1.0, 0.5);
        ParameterGroupInfo gi;
        gi.insert_group("PG", rec);
        gi.insert_parameter_link("P1", "PG");
        RevGlmJacProbe jac(fm);
        jac.set_obs_names({ "O1" });
        // runs at p = 0.9, 1.0, 1.1.  slopes are -1 (0.9 to 1.0) and -10 (1.0 to 1.1)
        vector<double> pvals{ 0.9, 1.0, 1.1 };
        vector<double> ovals{ 1.1, 1.0, 0.0 };
        auto deriv = [&](double sign)
        {
            list<JacobianRun> runs;
            for (int i = 0; i < 3; i++)
                runs.push_back(JacobianRun(vector<double>{ sign * ovals[i] }, Parameters(), pvals[i]));
            vector<Eigen::Triplet<double> > t = jac.p_calc_derivative("P1", 1.0, runs, gi, p.get_prior_info(), true);
            return t.size() == 1 ? t[0].value() : 0.0;
        };
        double d_fall = deriv(1.0), d_rise = deriv(-1.0);
        stringstream ss;
        ss << "falling output " << d_fall << ", rising output " << d_rise;
        CHK(abs(d_rise - 1.0) < 1.0e-8, "rising output: slopes 1 and 10 differ by more than splitreldiff, the smaller (1) is used: " + ss.str());
        CHK(abs(d_fall + d_rise) < 1.0e-8,
            "the same runs with the outputs negated should give equal and opposite derivatives (-1 and 1), got " +
            ss.str() + " (Jacobian.cpp:617)");
        fm.close_file("rec");
    }
    catch (const exception& e)
    {
        CHK(false, string("split slope check threw: ") + e.what());
    }
    flog.close();
    kt_cleanup(name);
}

// inctyp rel_to_max: the increment is derinc times the largest absolute value in the group.
// the control file is read without complaint but the increment code only knows absolute and
// relative, so the increment is 0 and the "perturbed" run is the base run again.  group
// rel_to_max with derinc 0.01, pars 100 and 1: the increment is 1.0 for both.  refusing the
// control file would also do
static void test_rev_glm_inctyp_rel_to_max()
{
    cout << "[inctyp rel_to_max gives a usable increment or is refused]" << endl;
    string name = "selftest_rev_glm_reltomax";
    kt_write_pst(name, { "p1 none relative 100.0 -1000.0 1000.0 pg 1.0 0.0 1",
                         "p2 none relative 1.0 -1000.0 1000.0 pg 1.0 0.0 1" },
                 {}, { "o1 0.0 1.0 og" }, { "og" }, {});
    {
        // kt_write_pst writes a relative group, so change the group line by hand
        ifstream fin(name + ".pst");
        stringstream buf;
        buf << fin.rdbuf();
        fin.close();
        string txt = buf.str();
        string from = "pg relative 0.01", to = "pg rel_to_max 0.01";
        size_t pos = txt.find(from);
        if (pos != string::npos)
            txt.replace(pos, from.size(), to);
        ofstream fout(name + ".pst");
        fout << txt;
    }
    ofstream flog(name + "_perf.log");
    PerformanceLog pfm(flog);
    bool refused = false;
    string inctyp = "?";
    double inc1 = -999.0, inc2 = -999.0;
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    try
    {
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        Pest p;
        try
        {
            kt_load(p, name, frec);
            p.check_inputs(frec);
        }
        catch (const exception&) { refused = true; }
        if (!refused)
        {
            inctyp = p.get_base_group_info().get_group_rec("P1").inctyp;
            RevGlmJacProbe jac(fm);
            Parameters numeric_pars = p.get_base_par_tran_seq().ctl2numeric_cp(p.get_ctl_parameters());
            double new_par = 0.0;
            jac.p_forward_diff("P1", numeric_pars, p.get_base_group_info(), p.get_ctl_parameter_info(),
                p.get_base_par_tran_seq(), new_par);
            inc1 = abs(new_par - numeric_pars.get_rec("P1"));
            jac.p_forward_diff("P2", numeric_pars, p.get_base_group_info(), p.get_ctl_parameter_info(),
                p.get_base_par_tran_seq(), new_par);
            inc2 = abs(new_par - numeric_pars.get_rec("P2"));
        }
        fm.close_file("rec");
        cout.rdbuf(old);
        stringstream ss;
        ss << "inctyp read as '" << inctyp << "', increments p1 (100): " << inc1 << ", p2 (1): " << inc2;
        CHK(refused || ((abs(inc1 - 1.0) < 1.0e-10) && (abs(inc2 - 1.0) < 1.0e-10)),
            "rel_to_max with derinc 0.01 and a largest group value of 100 should give an increment of 1.0 for "
            "both pars (or the control file should be refused), got " + ss.str() + " (Jacobian.cpp:824)");
    }
    catch (const exception& e)
    {
        cout.rdbuf(old);
        CHK(false, string("rel_to_max check threw: ") + e.what());
    }
    flog.close();
    kt_cleanup(name);
}

// ---- checks for the opt / constraints / sen code review findings ------------------------

// result of a small in-process pestpp-opt run
struct RevOptRes
{
    string err;
    int slp_iter = -1;
    map<string, double> best;
    // modelled column of the <case>.1.est.rei file
    map<string, double> est;
    // the convergence numbers written to the rec file, one per lp iteration
    vector<double> dv_change, con_change;
    // the rec file says the lp was infeasible
    bool infeasible = false;
};

// write the control file, run lp iterations until opt says stop, read back what the checks
// need and remove the files
static RevOptRes rev_opt_run(const string& name, const vector<string>& grp_lines, const vector<string>& par_lines,
    const vector<string>& obs_groups, const vector<string>& obs_lines, const vector<string>& opts, int noptmax,
    std::function<void(Parameters&, Observations&)> model)
{
    RevOptRes res;
    {
        ofstream f(name + ".pst");
        f << "pcf" << endl
          << "* control data" << endl
          << "restart estimation" << endl
          << par_lines.size() << " " << obs_lines.size() << " " << grp_lines.size() << " 0 " << obs_groups.size() << endl
          << "1 1 single point 1 0 0" << endl
          << "5.0 2.0 0.3 0.03 10" << endl
          << "5.0 5.0 0.001" << endl
          << "0.1" << endl
          << noptmax << " 0.01 3 3 0.01 3" << endl
          << "0 0 0" << endl
          << "* parameter groups" << endl;
        for (auto& l : grp_lines) f << l << endl;
        f << "* parameter data" << endl;
        for (auto& l : par_lines) f << l << endl;
        f << "* observation groups" << endl;
        for (auto& l : obs_groups) f << l << endl;
        f << "* observation data" << endl;
        for (auto& l : obs_lines) f << l << endl;
        f << "* model command line" << endl
          << "echo" << endl
          << "* model input/output" << endl
          << "x.tpl x.dat" << endl
          << "y.ins y.dat" << endl;
        for (auto& l : opts) f << l << endl;
    }
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    try
    {
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        fm.open_ofile_ext("rst");
        Pest p;
        {
            ifstream fin(name + ".pst");
            p.process_ctl_file(fin, name + ".pst", frec);
        }
        p.check_inputs(frec);
        OutputFileWriter ofw(fm, p);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        Covariance parcov;
        // left alone if an iteration throws, as in test_opt_ext_var_column_order
        sequentialLP* slp = new sequentialLP(p, &rm, parcov, &fm, ofw, pfm);
        try
        {
            int n = 0;
            while ((!slp->should_terminate()) && (n < noptmax + 2))
            {
                slp->solve_iteration();
                n++;
            }
            res.slp_iter = slp->get_slp_iter();
            for (auto& pn : p.get_ctl_ordered_par_names())
                res.best[pn] = slp->get_best_pars().get_rec(pn);
        }
        catch (const exception& e)
        {
            res.err = e.what();
        }
        if (res.err.empty())
            delete slp;
        fm.close_file("rst");
        fm.close_file("rec");
        flog.close();
    }
    catch (const exception& e)
    {
        res.err = string("setup threw: ") + e.what();
    }
    cout.rdbuf(old);
    {
        ifstream fin(name + ".1.est.rei");
        string line;
        while (getline(fin, line))
        {
            vector<string> tokens;
            pest_utils::tokenize(pest_utils::upper_cp(line), tokens);
            if ((tokens.size() >= 4) && ((tokens[0] == "O1") || (tokens[0] == "O2")))
            {
                double v;
                try { pest_utils::convert_ip(tokens[3], v); }
                catch (...) { continue; }
                res.est[tokens[0]] = v;
            }
        }
    }
    {
        ifstream fin(name + ".rec");
        string line;
        while (getline(fin, line))
        {
            size_t pos = line.find(':');
            if (line.find("primal solution infeasible") != string::npos)
                res.infeasible = true;
            if (pos == string::npos)
                continue;
            try
            {
                if (line.find("-->scaled max decision variable change:") != string::npos)
                    res.dv_change.push_back(stod(line.substr(pos + 1)));
                else if (line.find("scaled  max constraint change:") != string::npos)
                    res.con_change.push_back(stod(line.substr(pos + 1)));
            }
            catch (...) {}
        }
    }
    kt_remove_prefix(name);
    return res;
}

// finding 1: an equality constraint adds two entries to the lp row bound vectors (a free
// pair, then the real pair), so the equality row is left free and every row after it gets
// the bounds of the row before.  o1 = q1 + q2 must equal 6 (group e_c) and o2 = q1 <= 4
static void test_rev_opt_equality_row_bounds()
{
    cout << "[opt: an equality constraint gets one pair of lp row bounds, both at its residual]" << endl;
    string name = "selftest_rev_opteq";
    // the bound vectors themselves, at q1 = q2 = 1: o1 is 2 (residual 4), o2 is 1 (residual 3)
    try
    {
        kt_write_pst(name, { "q1 none relative 1.0 0.0 100.0 pg 1.0 0.0 1",
                             "q2 none relative 1.0 0.0 100.0 pg 1.0 0.0 1" },
                     {}, { "o1 6.0 1.0 e_c", "o2 4.0 1.0 l_c" }, { "e_c", "l_c" }, {},
                     { "++opt_dec_var_groups(pg)" });
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        Pest p;
        kt_load(p, name, frec);
        OutputFileWriter ofw(fm, p);
        Constraints c(p, &fm, ofw, pfm);
        vector<string> dv_names{ "Q1", "Q2" };
        double dbl_max = numeric_limits<double>::max();
        c.initialize(dv_names, dbl_max);
        Parameters pars = p.get_ctl_parameters();
        Observations sim;
        sim.insert("O1", 2.0);
        sim.insert("O2", 1.0);
        pair<vector<double>, vector<double>> b = c.get_constraint_bound_vectors(pars, sim, true);
        // the dec var bounds are added as prior information constraints, so there are more
        // rows than the two obs constraints: one pair of bounds for each of them
        int nrow = c.num_constraints();
        CHK((c.num_obs_constraints() == 2) && ((int)b.first.size() == nrow) && ((int)b.second.size() == nrow),
            "o1 (equality), o2 (less_than) and the dec var bound rows make " + to_string(nrow) +
            " lp rows, so there should be " + to_string(nrow) + " lower and upper row bounds, got " +
            to_string(b.first.size()) + " and " + to_string(b.second.size()) + " (constraints.cpp:1961)");
        if ((b.first.size() >= 2) && (b.second.size() >= 2))
        {
            stringstream ss;
            ss << "row 0 [" << b.first[0] << ", " << b.second[0] << "], row 1 [" << b.first[1] << ", " << b.second[1] << "]";
            CHK((b.first[0] == 4.0) && (b.second[0] == 4.0),
                "equality row o1 should have lower = upper = 4 (6 - 2), got " + ss.str());
            CHK((b.first[1] == -dbl_max) && (b.second[1] == 3.0),
                "less_than row o2 should have lower = -max and upper = 3 (4 - 1), got " + ss.str());
        }
        fm.close_file("rec");
        flog.close();
    }
    catch (const exception& e)
    {
        CHK(false, string("bound vector check threw: ") + e.what());
    }
    kt_remove_prefix(name);

    // and through one lp iteration
    auto model = [](Parameters& pars, Observations& obs)
    {
        obs.update_rec("O1", pars.get_rec("Q1") + pars.get_rec("Q2"));
        obs.update_rec("O2", pars.get_rec("Q1"));
    };
    RevOptRes r = rev_opt_run(name + "_lp", { "pg absolute 0.1 0.0 switch 2.0 parabolic" },
        { "q1 none relative 1.0 0.0 100.0 pg 1.0 0.0 1", "q2 none relative 1.0 0.0 100.0 pg 1.0 0.0 1" },
        { "e_c", "l_c" }, { "o1 6.0 1.0 e_c", "o2 4.0 1.0 l_c" },
        { "++opt_dec_var_groups(pg)", "++opt_direction(max)" }, 1, model);
    CHK(r.err.empty() && (r.best.size() == 2), "opt run with an equality constraint should finish: " + r.err);
    if (r.err.empty() && (r.best.size() == 2))
    {
        // with the row bounds shifted the lp is infeasible, opt stops and the dec vars stay at 1
        double q1 = r.best["Q1"], q2 = r.best["Q2"];
        CHK((abs(q1 + q2 - 6.0) < 1.0e-6) && (q1 <= 4.0 + 1.0e-6),
            "maximize q1 + q2 with o1 = q1 + q2 = 6 and o2 = q1 <= 4: expected q1 + q2 = 6 and q1 <= 4, got q1 = " +
            to_string(q1) + ", q2 = " + to_string(q2) + " (q1 + q2 = " + to_string(q1 + q2) + "), " +
            (r.infeasible ? "the lp was infeasible" : "the lp was feasible"));
    }
}

// finding 2: the lp solution is already the change in each dec var, but the convergence
// check uses |change - current value| as the change, so it never goes to zero and opt only
// stops on the objective stagnation check.  q1 goes 1 -> 5 in iteration 1 (o1 = q1 <= 5),
// q2 sits at its upper bound of 1000, so iteration 2 changes nothing and should converge
static void test_rev_opt_dec_var_change_convergence()
{
    cout << "[opt: convergence check uses the dec var change, not change minus current value]" << endl;
    auto model = [](Parameters& pars, Observations& obs)
    {
        obs.update_rec("O1", pars.get_rec("Q1"));
        obs.update_rec("O2", pars.get_rec("Q2"));
    };
    RevOptRes r = rev_opt_run("selftest_rev_optconv", { "pg absolute 0.1 0.0 switch 2.0 parabolic" },
        { "q1 none relative 1.0 0.0 100.0 pg 1.0 0.0 1", "q2 none relative 1000.0 0.0 1000.0 pg 1.0 0.0 1" },
        { "l_c" }, { "o1 5.0 1.0 l_c", "o2 5000.0 1.0 l_c" },
        { "++opt_dec_var_groups(pg)", "++opt_direction(max)" }, 6, model);
    CHK(r.err.empty() && (r.best.size() == 2), "opt run should finish: " + r.err);
    if ((!r.err.empty()) || (r.best.size() != 2))
        return;
    CHK((abs(r.best["Q1"] - 5.0) < 1.0e-6) && (abs(r.best["Q2"] - 1000.0) < 1.0e-6),
        "best dec vars are q1 = 5 and q2 = 1000, got " + to_string(r.best["Q1"]) + " and " + to_string(r.best["Q2"]));
    CHK(r.dv_change.size() >= 2, "the rec file has a convergence check for at least 2 iterations, found " +
        to_string(r.dv_change.size()));
    if (r.dv_change.size() >= 2)
        CHK(abs(r.dv_change[1]) < 1.0e-6,
            "iteration 2 does not move q1 or q2, so the scaled max dec var change should be 0, got " +
            to_string(r.dv_change[1]) + " (sequential_lp.cpp:1016)");
    CHK(r.slp_iter == 2, "opt should converge at lp iteration 2 (nothing changes), it stopped at iteration " +
        to_string(r.slp_iter) + " after " + to_string(r.dv_change.size()) + " convergence checks");

    // the constraint change is divided by whatever was left in a work variable by the dec
    // var loop (the current value of the last dec var), not by the size of the constraint
    // values.  same problem but o2 = q2 / 1000: o1 goes 1 -> 5 and the constraint values are
    // all <= 5, so the scaled change in iteration 1 is 4 / 5 (or 4 / 1), not 4 / 1000
    auto model2 = [](Parameters& pars, Observations& obs)
    {
        obs.update_rec("O1", pars.get_rec("Q1"));
        obs.update_rec("O2", 0.001 * pars.get_rec("Q2"));
    };
    RevOptRes r2 = rev_opt_run("selftest_rev_optconv2", { "pg absolute 0.1 0.0 switch 2.0 parabolic" },
        { "q1 none relative 1.0 0.0 100.0 pg 1.0 0.0 1", "q2 none relative 1000.0 0.0 1000.0 pg 1.0 0.0 1" },
        { "l_c" }, { "o1 5.0 1.0 l_c", "o2 5.0 1.0 l_c" },
        { "++opt_dec_var_groups(pg)", "++opt_direction(max)" }, 1, model2);
    CHK(r2.err.empty() && (r2.con_change.size() >= 1), "opt run with o2 = q2 / 1000 should finish: " + r2.err);
    if (r2.err.empty() && (r2.con_change.size() >= 1))
        CHK(r2.con_change[0] >= 0.8 - 1.0e-6,
            "o1 goes from 1 to 5 and no constraint value is above 5, so the scaled max constraint change "
            "should be at least 4 / 5 = 0.8, got " + to_string(r2.con_change[0]) + " (sequential_lp.cpp:1103)");
}

// finding 3: the estimated constraint values after the lp solve multiply the response matrix
// (regular dec var columns first, external ones as zero columns at the end) by the dec var
// changes in control file order.  with the external dec var cost before q1 and q2, q1 goes
// 1 -> 5 and q2 goes 1 -> 3, so the estimated o1 = 2 q1 is 10 and o2 = q2 is 3
static void test_rev_opt_est_obs_ext_var_order()
{
    cout << "[opt: estimated constraint values with an external dec var listed first]" << endl;
    auto model = [](Parameters& pars, Observations& obs)
    {
        obs.update_rec("O1", 2.0 * pars.get_rec("Q1"));
        obs.update_rec("O2", pars.get_rec("Q2"));
    };
    RevOptRes r = rev_opt_run("selftest_rev_optest", { "ext absolute 0.1 0.0 switch 2.0 parabolic", "dv absolute 0.1 0.0 switch 2.0 parabolic" },
        { "cost none relative 0.5 0.0 1.0 ext 1.0 0.0 1", "q1 none relative 1.0 0.0 100.0 dv 1.0 0.0 1",
          "q2 none relative 1.0 0.0 100.0 dv 1.0 0.0 1" },
        { "l_c" }, { "o1 10.0 1.0 l_c", "o2 3.0 1.0 l_c" },
        { "++opt_dec_var_groups(dv)", "++opt_ext_var_groups(ext)", "++opt_direction(max)" }, 1, model);
    CHK(r.err.empty() && (r.best.size() == 3), "opt run with cost first should finish: " + r.err);
    if ((!r.err.empty()) || (r.best.size() != 3))
        return;
    CHK((abs(r.best["Q1"] - 5.0) < 1.0e-6) && (abs(r.best["Q2"] - 3.0) < 1.0e-6),
        "the lp gives q1 = 5 and q2 = 3, got " + to_string(r.best["Q1"]) + " and " + to_string(r.best["Q2"]));
    bool found = (r.est.find("O1") != r.est.end()) && (r.est.find("O2") != r.est.end());
    CHK(found, "the .1.est.rei file has rows for o1 and o2");
    if (found)
        CHK((abs(r.est["O1"] - 10.0) < 1.0e-6) && (abs(r.est["O2"] - 3.0) < 1.0e-6),
            "estimated constraint values in the .1.est.rei file should be o1 = 10 and o2 = 3, got o1 = " +
            to_string(r.est["O1"]) + ", o2 = " + to_string(r.est["O2"]) + " (sequential_lp.cpp:1046)");
}

// finding 4: pestpp-sen's sum of products with missing values keeps a running mean, but
// divides each update by the position in the vector instead of the number of values used
// so far.  2*2 + 4*4 + 1*1 + 3*3 + 5*5 = 55 from 5 values
static void test_rev_sen_sum_of_prod_missing()
{
    cout << "[sen: sum of products skipping a missing value]" << endl;
    double missing = -9999.0;
    vector<double> y{ missing, 2.0, 4.0, 1.0, 3.0, 5.0 };
    pair<double, size_t> r = sum_of_prod_missing_data(y, y, missing);
    CHK(r.second == 5, "5 values are not missing, got n = " + to_string(r.second));
    CHK(abs(r.first - 55.0) < 1.0e-9, "sum of y*y over the 5 values present should be 55, got " +
        to_string(r.first) + " (Stats.cpp:117)");
    // nothing missing: this one is right as it is
    vector<double> y2{ 2.0, 4.0, 1.0, 3.0, 5.0 };
    r = sum_of_prod_missing_data(y2, y2, missing);
    CHK((r.second == 5) && (abs(r.first - 55.0) < 1.0e-9), "with nothing missing the sum is 55, got " + to_string(r.first));
}

// one morris trajectory for one par p1 in [0, 10] with o1 = p1 (obsval 0, weight 1), 4
// levels, pooled obs sensitivities on: two runs, 20/3 apart
struct RevMorrisRes
{
    string err;
    // p1 of the first and second run
    double p_run0 = -1.0e30, p_run1 = -1.0e30;
    // scaled_sen column of the .mos file
    string scaled_sen;
    // first data row of the .raw.csv file, under its header names
    map<string, double> raw;
};

static RevMorrisRes rev_morris_run(const string& name)
{
    RevMorrisRes res;
    kt_write_pst(name, { "p1 none relative 5.0 0.0 10.0 pg 1.0 0.0 1" }, {}, { "o1 0.0 1.0 og" }, { "og" }, {});
    auto model = [](Parameters& pars, Observations& obs)
    {
        obs.update_rec("O1", pars.get_rec("P1"));
    };
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    try
    {
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        Pest p;
        kt_load(p, name, frec);
        p.check_inputs(frec);
        ParamTransformSeq pts(p.get_base_par_tran_seq());
        ObjectiveFunc obj_func(&(p.get_ctl_observations()), &(p.get_ctl_observation_info()), &(p.get_prior_info()));
        ModelRun model_run(&obj_func, p.get_ctl_observations());
        MorrisMethod m(p, fm, &obj_func, pts, 4, 1, 4.0 / 6.0, true, false,
            GsaAbstractBase::PARAM_DIST::uniform, 1);
        // as pestpp-sen does: with no .pgp file each obs group is its own pool group
        m.process_pooled_var_file();
        m.set_seed(p.get_pestpp_options().get_random_seed());
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(pts.ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        rm.reinitialize();
        m.assemble_runs(rm);
        rm.run();
        m.calc_sen(rm, model_run);
        Parameters pars;
        Observations obs;
        if (rm.get_run(0, pars, obs))
            res.p_run0 = pars.get_rec("P1");
        if (rm.get_run(1, pars, obs))
            res.p_run1 = pars.get_rec("P1");
    }
    catch (const exception& e)
    {
        res.err = e.what();
    }
    cout.rdbuf(old);
    {
        ifstream fin(name + ".mos");
        string line;
        getline(fin, line);
        if (getline(fin, line))
        {
            vector<string> tok;
            pest_utils::tokenize(line, tok, ",");
            if (tok.size() == 7)
                res.scaled_sen = pest_utils::strip_cp(tok[6]);
        }
    }
    {
        ifstream fin(name + ".raw.csv");
        string header, line;
        getline(fin, header);
        if (getline(fin, line))
        {
            vector<string> h, tok;
            pest_utils::tokenize(header, h, ",");
            pest_utils::tokenize(line, tok, ",");
            if (h.size() == tok.size())
                for (size_t i = 1; i < h.size(); i++)
                {
                    try { res.raw[pest_utils::strip_cp(h[i])] = stod(tok[i]); }
                    catch (...) {}
                }
        }
    }
    kt_remove_prefix(name);
    return res;
}

// finding 5: after the loop over runs, the last run's outputs should be added to the obs
// statistics, but the one before it is added again.  with two runs o1 then has two equal
// samples and a standard deviation of 0, and scaled_sen (mean |sen| * par stdev / obs stdev)
// is inf.  it should be 1 * (10 / sqrt(12)) / ((20/3) / sqrt(2)) = 0.6124
static void test_rev_sen_morris_last_run_obs_stats()
{
    cout << "[morris: the last run is in the obs statistics used to scale obs sensitivities]" << endl;
    RevMorrisRes r = rev_morris_run("selftest_rev_morris5");
    CHK(r.err.empty(), "morris run should finish: " + r.err);
    CHK(!r.scaled_sen.empty(), "the .mos file has a row for p1 and o1");
    if (r.scaled_sen.empty())
        return;
    double v = numeric_limits<double>::quiet_NaN();
    try { v = stod(r.scaled_sen); }
    catch (...) {}
    double expected = (10.0 / sqrt(12.0)) / ((20.0 / 3.0) / sqrt(2.0));
    CHK(isfinite(v) && (abs(v - expected) < 1.0e-3),
        "scaled_sen for p1 and o1 in the .mos file should be " + to_string(expected) + ", got " + r.scaled_sen +
        " (MorrisMethod.cpp:537)");
}

// finding 6: the .raw.csv header says phi_0,phi_1,par_0,par_1 but each row is written as
// phi1,phi0,p1,p0.  run 0 is the start of the trajectory, so par_0 should be its p1 value
// and phi_0 its phi (p1 squared here)
static void test_rev_sen_morris_raw_column_order()
{
    cout << "[morris: raw csv columns match their header]" << endl;
    RevMorrisRes r = rev_morris_run("selftest_rev_morris6");
    CHK(r.err.empty(), "morris run should finish: " + r.err);
    bool found = (r.raw.find("par_0") != r.raw.end()) && (r.raw.find("par_1") != r.raw.end()) &&
        (r.raw.find("phi_0") != r.raw.end()) && (r.raw.find("phi_1") != r.raw.end());
    CHK(found && (r.p_run0 > -1.0e29) && (r.p_run1 > -1.0e29), "the .raw.csv file has a row with phi_0, phi_1, par_0 and par_1");
    if (!found)
        return;
    CHK(abs(r.p_run0 - r.p_run1) > 1.0, "the two runs have different p1 values: " + to_string(r.p_run0) + " and " + to_string(r.p_run1));
    CHK((abs(r.raw["par_0"] - r.p_run0) < 1.0e-4) && (abs(r.raw["par_1"] - r.p_run1) < 1.0e-4),
        "par_0 and par_1 should be p1 of the first and second run (" + to_string(r.p_run0) + ", " + to_string(r.p_run1) +
        "), got par_0 = " + to_string(r.raw["par_0"]) + ", par_1 = " + to_string(r.raw["par_1"]) + " (MorrisMethod.cpp:508)");
    CHK((abs(r.raw["phi_0"] - r.p_run0 * r.p_run0) < 1.0e-3) && (abs(r.raw["phi_1"] - r.p_run1 * r.p_run1) < 1.0e-3),
        "phi_0 and phi_1 should be phi of the first and second run (" + to_string(r.p_run0 * r.p_run0) + ", " +
        to_string(r.p_run1 * r.p_run1) + "), got phi_0 = " + to_string(r.raw["phi_0"]) + ", phi_1 = " + to_string(r.raw["phi_1"]));
}

// finding 7: the stack value used for a less_than constraint is at index int(risk * n) of the
// sorted stack and for a greater_than constraint at int((1 - risk) * n).  these are not
// mirror positions: with 20 stack values spread evenly about the simulated value and risk
// 0.95 they are 19 (the highest) and 1 (the second lowest), so the two shifts differ in size
static void test_rev_opt_stack_risk_index_mirror()
{
    cout << "[stack-based chances: less_than and greater_than shifts mirror each other]" << endl;
    string name = "selftest_rev_stackidx";
    try
    {
        kt_write_pst(name, { "x1 none relative 0.5 0.0 1.0 pg 1.0 0.0 1",
                             "u1 none relative 1.0 0.5 1.5 pu 1.0 0.0 1" },
                     {}, { "cl 20.0 1.0 l_c", "cg 0.0 1.0 g_c" }, { "l_c", "g_c" }, {},
                     { "++opt_risk(0.95)", "++opt_stack_size(20)", "++opt_dec_var_groups(pg)" });
        {
            // kt_write_pst writes one par group, so add pu by hand
            ifstream fin(name + ".pst");
            stringstream ss;
            string line;
            while (getline(fin, line))
            {
                if (line == "2 2 1 0 2")
                    line = "2 2 2 0 2";
                ss << line << endl;
                if (line == "pg relative 0.01 0.0 switch 2.0 parabolic")
                    ss << "pu relative 0.01 0.0 switch 2.0 parabolic" << endl;
            }
            fin.close();
            ofstream fout(name + ".pst");
            fout << ss.str();
        }
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        Pest p;
        kt_load(p, name, frec);
        OutputFileWriter ofw(fm, p);
        Constraints c(p, &fm, ofw, pfm);
        vector<string> dv_names{ "X1" };
        c.initialize(dv_names, numeric_limits<double>::max());
        CHK(c.get_use_chance() && !c.get_use_fosm(), "stack-based chances are in use");

        std::mt19937 rgen(3);
        vector<string> rnames, onames{ "CL", "CG" };
        Eigen::MatrixXd sm(20, 2);
        for (int i = 0; i < 20; i++)
        {
            rnames.push_back("S" + to_string(i));
            sm(i, 0) = 10.0 - 0.95 + 0.1 * i;
            sm(i, 1) = 10.0 - 0.95 + 0.1 * i;
        }
        ObservationEnsemble stack(&p, &rgen, sm, rnames, onames);
        Observations sim;
        sim.insert("CL", 10.0);
        sim.insert("CG", 10.0);
        Observations shifted = c.get_chance_shifted_constraints(sim, stack, 0.95);
        double lt_shift = shifted.get_rec("CL") - 10.0, gt_shift = shifted.get_rec("CG") - 10.0;
        CHK((lt_shift > 0.0) && (gt_shift < 0.0), "less_than shifts up and greater_than shifts down, got " +
            to_string(lt_shift) + " and " + to_string(gt_shift));
        CHK(abs(lt_shift + gt_shift) < 1.0e-9,
            "20 stack values spread evenly about the simulated value, risk 0.95: the less_than and greater_than "
            "shifts should be equal and opposite, got " + to_string(lt_shift) + " and " + to_string(gt_shift) +
            " (constraints.cpp:1806)");
        fm.close_file("rec");
        flog.close();
    }
    catch (const exception& e)
    {
        CHK(false, string("stack shift check threw: ") + e.what());
    }
    kt_remove_prefix(name);
}


// ---- review checks for pestpp-mou (MOEA.cpp) ---------------------------------------------
// each one states what the published algorithm gives for a small hand-worked case

// reach a few private MOEA members without touching MOEA.h, same trick as SqpPrivate above
template<typename Tag, typename Tag::type M>
struct MouPrivate { friend typename Tag::type mou_private(Tag) { return M; } };
struct MouSelection { typedef vector<int> (MOEA::* type)(int, ParameterEnsemble&, MouMateType); friend type mou_private(MouSelection); };
struct MouPbestDp { typedef ParameterEnsemble MOEA::* type; friend type mou_private(MouPbestDp); };
struct MouPsoLineage { typedef map<string, string> MOEA::* type; friend type mou_private(MouPsoLineage); };
template struct MouPrivate<MouSelection, &MOEA::selection>;
template struct MouPrivate<MouPbestDp, &MOEA::pso_pbest_dp>;
template struct MouPrivate<MouPsoLineage, &MOEA::current_pso_lineage_map>;

// a control file with two dec vars (x1, x2 in 0 to 10), nobj observation objectives
// obj1..objN (all minimised), optionally a less-than constraint con1 <= 0 and optionally a
// prior information objective pi_obj = x1, plus everything ParetoObjectives needs
struct RevMouFix
{
    string name;
    ofstream flog;
    PerformanceLog pfm;
    FileManager fm;
    Pest p;
    std::mt19937 rgen;
    vector<string> dv_names, onames, obj_names, obs_obj_names, pi_obj_names, empty;
    map<string, double> obj_dir_mult;
    map<string, string> ppd_obj_to_sd;

    static const string& write_pst(const string& name, int nobj, bool with_con, bool with_pi)
    {
        ofstream f(name + ".pst");
        f << "pcf" << endl
          << "* control data" << endl
          << "restart estimation" << endl
          << "2 " << nobj + (with_con ? 1 : 0) << " 1 " << (with_pi ? 1 : 0) << " " << 1 + (with_con ? 1 : 0) + (with_pi ? 1 : 0) << endl
          << "1 1 single point 1 0 0" << endl
          << "5.0 2.0 0.3 0.03 10" << endl
          << "5.0 5.0 0.001" << endl
          << "0.1" << endl
          << "0 0.01 3 3 0.01 3" << endl
          << "0 0 0" << endl
          << "* parameter groups" << endl
          << "dv relative 0.01 0.0 switch 2.0 parabolic" << endl
          << "* parameter data" << endl
          << "x1 none relative 0.5 0.0 10.0 dv 1.0 0.0 1" << endl
          << "x2 none relative 0.5 0.0 10.0 dv 1.0 0.0 1" << endl
          << "* observation groups" << endl
          << "l_obj" << endl;
        if (with_con) f << "l_con" << endl;
        if (with_pi) f << "l_pi" << endl;
        f << "* observation data" << endl;
        for (int i = 1; i <= nobj; i++)
            f << "obj" << i << " 0.0 1.0 l_obj" << endl;
        if (with_con) f << "con1 0.0 1.0 l_con" << endl;
        f << "* model command line" << endl
          << "echo" << endl
          << "* model input/output" << endl
          << "x.tpl x.dat" << endl
          << "y.ins y.dat" << endl;
        if (with_pi)
            f << "* prior information" << endl
              << "pi_obj 1.0 * x1 = 0.0 1.0 l_pi" << endl;
        return name;
    }

    RevMouFix(const string& _name, int nobj, bool with_con, bool with_pi)
        : name(_name), flog(_name + "_perf.log"), pfm(flog), fm(write_pst(_name, nobj, with_con, with_pi)), rgen(11)
    {
        ofstream& frec = fm.open_ofile_ext("rec");
        ifstream fin(name + ".pst");
        p.process_ctl_file(fin, name + ".pst", frec);
        dv_names = { "X1", "X2" };
        for (int i = 1; i <= nobj; i++)
        {
            string o = "OBJ" + to_string(i);
            onames.push_back(o);
            obj_names.push_back(o);
            obs_obj_names.push_back(o);
            obj_dir_mult[o] = 1.0;
        }
        if (with_con)
            onames.push_back("CON1");
        if (with_pi)
        {
            obj_names.push_back("PI_OBJ");
            pi_obj_names.push_back("PI_OBJ");
            obj_dir_mult["PI_OBJ"] = 1.0;
        }
    }

    void point(ParetoObjectives& po)
    {
        po.set_prob_pareto(false);
        po.set_pointers(obj_names, obs_obj_names, empty, pi_obj_names, empty, obj_dir_mult, ppd_obj_to_sd);
    }

    // rows of om are members, columns are onames.  the dec vars are filled from dvals when
    // given (one row per member), otherwise with values that differ for every member
    ObservationEnsemble make_op(const vector<string>& rnames, const Eigen::MatrixXd& om)
    {
        return ObservationEnsemble(&p, &rgen, om, rnames, onames);
    }
    ParameterEnsemble make_dp(const vector<string>& rnames, Eigen::MatrixXd dvals = Eigen::MatrixXd())
    {
        if (dvals.rows() == 0)
        {
            dvals.resize(rnames.size(), 2);
            for (int i = 0; i < (int)rnames.size(); i++)
            {
                dvals(i, 0) = 0.1 + 0.1 * i;
                dvals(i, 1) = 0.2 + 0.1 * i;
            }
        }
        return ParameterEnsemble(&p, &rgen, dvals, rnames, dv_names);
    }

    void cleanup()
    {
        flog.close();
        error_code ec;
        vector<std::filesystem::path> to_remove;
        for (auto& de : std::filesystem::directory_iterator(".", ec))
            if (de.path().filename().string().rfind(name, 0) == 0)
                to_remove.push_back(de.path());
        for (auto& pth : to_remove)
            std::filesystem::remove(pth, ec);
    }
};

// finding 1.  Zitzler et al 2001 (spea2): strength S(q) = how many members q dominates, raw
// fitness R(p) = sum of S(q) over the members q that DOMINATE p.  so a member nothing
// dominates has R = 0 and, with the density term (always < 1) added, fitness < 1.
static void test_rev_mou_spea2_raw_fitness()
{
    cout << "[rev mou 1: spea2 raw fitness is the summed strength of a member's dominators]" << endl;
    RevMouFix fx("selftest_rev_mou_f1", 2, false, false);
    try
    {
        ParetoObjectives po(fx.p, fx.fm, &fx.pfm);
        fx.point(po);
        // a chain: M1 dominates M2 and M3, M2 dominates M3.  S = 2, 1, 0 so R = 0, 2, 3
        vector<string> rnames{ "M1", "M2", "M3" };
        Eigen::MatrixXd om(3, 2);
        om << 0.0, 0.0,
              1.0, 1.0,
              2.0, 2.0;
        ObservationEnsemble op = fx.make_op(rnames, om);
        ParameterEnsemble dp = fx.make_dp(rnames);
        map<string, double> fit = po.get_spea2_fitness(0, op, dp, nullptr, false);
        CHK(fit.size() == 3, "a fitness for each of the 3 members, got " + to_string(fit.size()));
        double f1 = fit["M1"], f2 = fit["M2"], f3 = fit["M3"];
        string got = "got M1 " + to_string(f1) + ", M2 " + to_string(f2) + ", M3 " + to_string(f3);
        CHK(f1 < 1.0, "M1 (0,0) is dominated by nothing so its spea2 fitness is raw 0 + density < 1; " + got);
        CHK((f1 < f2) && (f2 < f3), "fitness gets worse down the chain M1 < M2 < M3 (raw 0, 2, 3); " + got);
        CHK((floor(f1) == 0.0) && (floor(f2) == 2.0) && (floor(f3) == 3.0),
            "raw fitness (the whole part) is 0, 2, 3 for M1, M2, M3; " + got + " (MOEA.cpp:1400)");
    }
    catch (const exception& e)
    {
        CHK(false, string("rev mou 1 threw: ") + e.what());
    }
    fx.cleanup();
}

// finding 2.  Deb et al 2002 (nsga-ii): the crowding distance of a member is summed over
// EVERY objective.  here f1 is an observation objective and f2 a prior information objective
static void test_rev_mou_crowding_pi_objective()
{
    cout << "[rev mou 2: nsga-ii crowding distance sums over prior information objectives too]" << endl;
    RevMouFix fx("selftest_rev_mou_f2", 1, false, true);
    try
    {
        ParetoObjectives po(fx.p, fx.fm, &fx.pfm);
        fx.point(po);
        // (f1, f2): M1 (0,10), M2 (2,8), M3 (1,9), M4 (3,1), M5 (10,0) - one front.
        // f2 is pi_obj = x1.  both ranges are 10.
        //   f1 order M1 M3 M2 M4 M5: M3 (2-0)/10, M2 (3-1)/10, M4 (10-2)/10
        //   f2 order M5 M4 M2 M3 M1: M4 (8-0)/10, M2 (9-1)/10, M3 (10-8)/10
        // so M2 = 0.2 + 0.8 = 1.0, M3 = 0.2 + 0.2 = 0.4, M4 = 0.8 + 0.8 = 1.6
        vector<string> rnames{ "M1", "M2", "M3", "M4", "M5" };
        Eigen::MatrixXd om(5, 1);
        om << 0.0, 2.0, 1.0, 3.0, 10.0;
        Eigen::MatrixXd dm(5, 2);
        dm << 10.0, 0.1,
              8.0, 0.2,
              9.0, 0.3,
              1.0, 0.4,
              0.0, 0.5;
        ObservationEnsemble op = fx.make_op(rnames, om);
        ParameterEnsemble dp = fx.make_dp(rnames, dm);
        map<string, map<string, double>> ms = po.get_members(op, dp);
        CHK(abs(ms["M2"]["PI_OBJ"] - 8.0) < 1.0e-10, "setup: the prior info objective of M2 is x1 = 8, got " + to_string(ms["M2"]["PI_OBJ"]));
        pair<vector<string>, vector<string>> dom = po.get_nsga2_pareto_dominance(0, op, dp, nullptr, false, false);
        CHK(dom.first.size() == 5, "setup: all 5 members are in the first front, got " + to_string(dom.first.size()));
        map<string, double> cd = po.get_cuboid_crowding_distance(rnames);
        string got = "got M2 " + to_string(cd["M2"]) + ", M3 " + to_string(cd["M3"]) + ", M4 " + to_string(cd["M4"]);
        CHK((cd["M1"] == CROWDING_EXTREME) && (cd["M5"] == CROWDING_EXTREME), "the two ends M1 and M5 get the extreme distance");
        CHK(abs(cd["M2"] - 1.0) < 1.0e-8, "crowding distance of M2 over both objectives is 1.0; " + got + " (MOEA.cpp:1112)");
        CHK(abs(cd["M3"] - 0.4) < 1.0e-8, "crowding distance of M3 over both objectives is 0.4; " + got);
        CHK(abs(cd["M4"] - 1.6) < 1.0e-8, "crowding distance of M4 over both objectives is 1.6; " + got);
        // and so the order the front is handed back in: least crowded first
        CHK((dom.first.size() == 5) && (dom.first[2] == "M4") && (dom.first[3] == "M2") && (dom.first[4] == "M3"),
            "after the two ends the front is ordered M4, M2, M3 (1.6, 1.0, 0.4), got " +
            (dom.first.size() == 5 ? dom.first[2] + ", " + dom.first[3] + ", " + dom.first[4] : string("a short front")));
    }
    catch (const exception& e)
    {
        CHK(false, string("rev mou 2 threw: ") + e.what());
    }
    fx.cleanup();
}

// finding 4.  Deb et al 2002: an objective that is the same for the whole front adds nothing
// to the crowding distance (the usual implementations skip a zero range).  dividing by the
// zero range gives nan
static void test_rev_mou_crowding_constant_objective()
{
    cout << "[rev mou 4: crowding distance stays finite when one objective is constant]" << endl;
    RevMouFix fx("selftest_rev_mou_f4", 3, false, false);
    try
    {
        ParetoObjectives po(fx.p, fx.fm, &fx.pfm);
        fx.point(po);
        // obj3 is 1 for everyone.  obj1 and obj2 both have range 3 and M2 sits between M1
        // and M3 in each, so its distance is (2-0)/3 + (3-1)/3 = 4/3
        vector<string> rnames{ "M1", "M2", "M3", "M4" };
        Eigen::MatrixXd om(4, 3);
        om << 0.0, 3.0, 1.0,
              1.0, 2.0, 1.0,
              2.0, 1.0, 1.0,
              3.0, 0.0, 1.0;
        ObservationEnsemble op = fx.make_op(rnames, om);
        ParameterEnsemble dp = fx.make_dp(rnames);
        po.update(op, dp);
        map<string, double> cd = po.get_cuboid_crowding_distance(rnames);
        string got = "got M2 " + to_string(cd["M2"]) + ", M3 " + to_string(cd["M3"]);
        CHK(std::isfinite(cd["M2"]) && std::isfinite(cd["M3"]), "the inside members M2 and M3 have a finite crowding distance; " + got + " (MOEA.cpp:1128)");
        CHK(abs(cd["M2"] - 4.0 / 3.0) < 1.0e-8, "crowding distance of M2 is 4/3 = 1.333333; " + got);
        CHK(abs(cd["M3"] - 4.0 / 3.0) < 1.0e-8, "crowding distance of M3 is 4/3 = 1.333333; " + got);
    }
    catch (const exception& e)
    {
        CHK(false, string("rev mou 4 threw: ") + e.what());
    }
    fx.cleanup();
}

// finding 5.  spea2 has no special case for members with the same objectives: B and C are
// both dominated by A (which dominates 2 members), so both have raw fitness 2.  the
// generation path reads the fitness as fit[member] < 1.0, so a member with no entry reads
// as 0, the best there is
static void test_rev_mou_spea2_duplicate_fitness()
{
    cout << "[rev mou 5: a dominated duplicate does not read as nondominated on the spea path]" << endl;
    RevMouFix fx("selftest_rev_mou_f5", 2, false, false);
    try
    {
        ParetoObjectives po(fx.p, fx.fm, &fx.pfm);
        fx.point(po);
        vector<string> rnames{ "A", "B", "C" };
        Eigen::MatrixXd om(3, 2);
        om << 0.0, 0.0,
              1.0, 1.0,
              1.0, 1.0;
        ObservationEnsemble op = fx.make_op(rnames, om);
        ParameterEnsemble dp = fx.make_dp(rnames);
        stringstream cap;
        streambuf* old = cout.rdbuf(cap.rdbuf());
        map<string, double> fit;
        try
        {
            fit = po.get_spea2_fitness(0, op, dp, nullptr, false);
        }
        catch (...)
        {
            cout.rdbuf(old);
            throw;
        }
        cout.rdbuf(old);
        set<string> dups = po.get_duplicates();
        CHK(dups.size() == 1, "setup: one of B and C is flagged as the duplicate, got " + to_string(dups.size()));
        string d = dups.size() > 0 ? *dups.begin() : string("B");
        bool has = fit.find(d) != fit.end();
        // exactly what evaluate_generation() does with the map (MOEA.cpp:4680)
        double as_read = fit[d];
        CHK(has && (as_read >= 1.0),
            "the duplicate " + d + " (1,1) is dominated by A (0,0), so the fitness the generation path reads for it "
            "is >= 1 (raw 2), got " + (has ? to_string(as_read) : "no entry, which reads as " + to_string(as_read)) +
            " - kept as nondominated (MOEA.cpp:4680)");
    }
    catch (const exception& e)
    {
        CHK(false, string("rev mou 5 threw: ") + e.what());
    }
    fx.cleanup();
}

// finding 6.  Storn and Price 1997 (de/rand/1): the base and the two difference members are
// distinct members drawn at random, so any of them can be the base.  selection() hands the
// rows back sorted, so the base is always the lowest row of the draw
static void test_rev_mou_selection_order()
{
    cout << "[rev mou 6: random selection hands back the parents in random order]" << endl;
    RevMouFix fx("selftest_rev_mou_f6", 2, false, false);
    try
    {
        OutputFileWriter ofw(fx.fm, fx.p);
        MouProbe mou(fx.p, fx.fm, ofw, &fx.pfm, nullptr);
        int n = 10;
        vector<string> rnames;
        for (int i = 0; i < n; i++)
            rnames.push_back("M" + to_string(i));
        ParameterEnsemble dp = fx.make_dp(rnames);
        int ncall = 2000, n_not_sorted = 0, n_last_is_base = 0, n_first_is_last = 0, n_bad = 0;
        for (int i = 0; i < ncall; i++)
        {
            vector<int> sel = (mou.*mou_private(MouSelection()))(3, dp, MouMateType::RANDOM);
            if ((sel.size() != 3) || (sel[0] == sel[1]) || (sel[0] == sel[2]) || (sel[1] == sel[2]))
            {
                n_bad++;
                continue;
            }
            if (!((sel[0] < sel[1]) && (sel[1] < sel[2])))
                n_not_sorted++;
            if (sel[0] == n - 1)
                n_last_is_base++;
            if (sel[2] == 0)
                n_first_is_last++;
        }
        CHK(n_bad == 0, "every call gives 3 different rows, got " + to_string(n_bad) + " that did not");
        // a random ordered triple is ascending 1 time in 6, so about 1667 of 2000 are not
        CHK(n_not_sorted > 0, "of " + to_string(ncall) + " draws of 3 from 10, about 5 in 6 should not be in ascending row order, got "
            + to_string(n_not_sorted) + " (MOEA.cpp:6193)");
        // the last row is in 3 of 10 draws and first of the three in a third of those
        CHK(n_last_is_base > 0, "the last row (9) should be the first parent (the de base) in about 1 draw in 10, got "
            + to_string(n_last_is_base) + " of " + to_string(ncall));
        CHK(n_first_is_last > 0, "the first row (0) should be the third parent in about 1 draw in 10, got "
            + to_string(n_first_is_last) + " of " + to_string(ncall));
    }
    catch (const exception& e)
    {
        CHK(false, string("rev mou 6 threw: ") + e.what());
    }
    fx.cleanup();
}

// finding 7.  Zitzler et al 2001 (spea2) archive truncation: remove the member whose
// distance to its nearest neighbour is smallest, ties broken by the second nearest, and so
// on.  five nondominated members on the line f2 = 10 - f1
static void test_rev_mou_spea2_truncation()
{
    cout << "[rev mou 7: spea2 truncation removes the member with the closest nearest neighbour]" << endl;
    RevMouFix fx("selftest_rev_mou_f7", 2, false, false);
    try
    {
        ParetoObjectives po(fx.p, fx.fm, &fx.pfm);
        fx.point(po);
        // f1 = 0, 0.1, 5, 6, 6.5.  nearest neighbour distances (in units of sqrt 2):
        // M1 0.1, M2 0.1, M3 1.0, M4 0.5, M5 0.5.  M1 and M2 tie, second nearest is 5.0 for
        // M1 and 4.9 for M2, so M2 goes
        vector<string> rnames{ "M1", "M2", "M3", "M4", "M5" };
        vector<double> f1{ 0.0, 0.1, 5.0, 6.0, 6.5 };
        Eigen::MatrixXd om(5, 2);
        for (int i = 0; i < 5; i++)
        {
            om(i, 0) = f1[i];
            om(i, 1) = 10.0 - f1[i];
        }
        ObservationEnsemble op = fx.make_op(rnames, om);
        ParameterEnsemble dp = fx.make_dp(rnames);
        vector<string> keep = rnames;
        po.get_spea2_archive_names_to_keep(4, keep, op, dp);
        string removed;
        for (auto& r : rnames)
            if (find(keep.begin(), keep.end(), r) == keep.end())
                removed += r + " ";
        CHK(keep.size() == 4, "4 members kept, got " + to_string(keep.size()));
        CHK(removed == "M2 ", "truncating 5 to 4 removes M2 (f1 = 0.1, 0.14 from M1), got removed: " + removed +
            "(M4 is f1 = 6, 0.71 from M5) (MOEA.cpp:488, 1005, 1040)");
    }
    catch (const exception& e)
    {
        CHK(false, string("rev mou 7 threw: ") + e.what());
    }
    fx.cleanup();
}

// finding 8.  Kennedy and Eberhart 1995 / Coello et al 2004 (mopso): a particle's personal
// best is the best position it has EVER held - a new position replaces it only when the
// stored personal best does not dominate the new position, and a particle that has not moved
// keeps the one it has.  driven through the public generation calls with the children's
// positions set by hand between generate and run
static void test_rev_mou_pso_pbest()
{
    cout << "[rev mou 8: a pso personal best is compared with the stored best and never gets worse]" << endl;
    string name = "selftest_rev_mou_f8";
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
          << "2 0.01 3 3 0.01 3" << endl
          << "0 0 0" << endl
          << "* parameter groups" << endl
          << "dv relative 0.01 0.0 switch 2.0 parabolic" << endl
          << "* parameter data" << endl
          << "x1 none relative 0.5 0.0 1.0 dv 1.0 0.0 1" << endl
          << "x2 none relative 0.5 0.0 1.0 dv 1.0 0.0 1" << endl
          << "* observation groups" << endl
          << "l_obj" << endl
          << "* observation data" << endl
          << "obj1 0.0 1.0 l_obj" << endl
          << "obj2 0.0 1.0 l_obj" << endl
          << "* model command line" << endl
          << "echo" << endl
          << "* model input/output" << endl
          << "x.tpl x.dat" << endl
          << "y.ins y.dat" << endl
          << "++opt_dec_var_groups(dv)" << endl
          << "++mou_population_size(4)" << endl
          << "++mou_generator(pso)" << endl
          << "++mou_env_selector(nsga)" << endl
          << "++mou_dv_population_file(" << name << ".dv.csv)" << endl;
        // both objectives minimised: obj1 = x1, obj2 = x2.  p0 dominates everything
        ofstream d(name + ".dv.csv");
        d << "real_name,x1,x2" << endl
          << "p0,0.1,0.1" << endl
          << "p1,0.9,0.8" << endl
          << "p2,0.8,0.9" << endl
          << "p3,0.95,0.95" << endl;
    }
    auto model = [](Parameters& pars, Observations& obs)
    {
        obs.update_rec("OBJ1", pars.get_rec("X1"));
        obs.update_rec("OBJ2", pars.get_rec("X2"));
    };
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    string where = "startup", err, c0, d0;
    bool ok = false, c0_survived = false;
    Eigen::VectorXd pb_c0_gen1, pb_c0_gen2, pb_d0_gen2;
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
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::MOU, frec);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        MOEA mou(p, fm, ofw, &pfm, &rm);
        where = "initialize";
        mou.initialize();
        // put each child at a set position (x1 = x2 = v), by the name of its parent
        auto place = [&](GenerationContext& ctx, const map<string, double>& parent_to_v)
        {
            map<string, string> lin = mou.*mou_private(MouPsoLineage());   // parent -> child
            for (auto& pv : parent_to_v)
            {
                Eigen::VectorXd v = Eigen::VectorXd::Constant(ctx.new_dp.shape().second, pv.second);
                ctx.new_dp.update_real_ip(lin.at(pv.first), v);
            }
            return lin;
        };

        // generation 1: the child of p0 goes to (0.3,0.3) - worse than p0 (0.1,0.1), better
        // than the other parents, so it survives and its personal best is p0's position
        where = "generation 1";
        mou.advance_generation();
        GenerationContext ctx1(&p, mou.get_rand_gen_ptr());
        mou.generate_generation(ctx1);
        map<string, string> lin1 = place(ctx1, { {"P0", 0.3}, {"P1", 0.97}, {"P2", 0.98}, {"P3", 0.99} });
        c0 = lin1.at("P0");
        mou.run_generation(ctx1);
        mou.evaluate_generation(ctx1);
        pb_c0_gen1 = (mou.*mou_private(MouPbestDp())).get_real_vector(c0);
        vector<string> survivors = mou.get_dp_ptr()->get_real_names();
        c0_survived = find(survivors.begin(), survivors.end(), c0) != survivors.end();

        // generation 2: the child of c0 goes to (0.2,0.2) - better than where c0 is now
        // (0.3,0.3) but worse than c0's personal best (0.1,0.1)
        where = "generation 2";
        mou.advance_generation();
        GenerationContext ctx2(&p, mou.get_rand_gen_ptr());
        mou.generate_generation(ctx2);
        map<string, double> spots;
        double v = 0.91;
        for (auto& s : survivors)
        {
            spots[s] = (s == c0) ? 0.2 : v;
            v += 0.01;
        }
        map<string, string> lin2 = place(ctx2, spots);
        d0 = lin2.at(c0);
        mou.run_generation(ctx2);
        mou.evaluate_generation(ctx2);
        pb_c0_gen2 = (mou.*mou_private(MouPbestDp())).get_real_vector(c0);
        pb_d0_gen2 = (mou.*mou_private(MouPbestDp())).get_real_vector(d0);
        ok = true;
        fm.close_file("rec");
        flog.close();
    }
    catch (const exception& e)
    {
        err = e.what();
    }
    cout.rdbuf(old);
    auto show = [](const Eigen::VectorXd& v)
    {
        if (v.size() < 2) return string("(nothing)");
        return "(" + to_string(v[0]) + ", " + to_string(v[1]) + ")";
    };
    CHK(ok, "pso setup ran through " + where + (err.empty() ? string() : ": " + err));
    if (ok)
    {
        CHK(c0_survived, "setup: the child of p0 at (0.3,0.3) survives generation 1");
        CHK((pb_c0_gen1.size() == 2) && ((pb_c0_gen1.array() - 0.1).abs().maxCoeff() < 1.0e-8),
            "setup: after generation 1 its personal best is its parent's position (0.1,0.1), got " + show(pb_c0_gen1));
        CHK((pb_d0_gen2.size() == 2) && ((pb_d0_gen2.array() - 0.1).abs().maxCoeff() < 1.0e-8),
            "its child moved to (0.2,0.2), which the stored personal best (0.1,0.1) dominates, so the child's "
            "personal best stays (0.1,0.1), got " + show(pb_d0_gen2) + " - compared with the parent's current "
            "position (0.3,0.3) instead (MOEA.cpp:5165)");
        CHK((pb_c0_gen2.size() == 2) && ((pb_c0_gen2.array() - 0.1).abs().maxCoeff() < 1.0e-8),
            "the member itself did not move in generation 2, so its personal best is still (0.1,0.1), got "
            + show(pb_c0_gen2) + " - reset to its own position (MOEA.cpp:5135, 5177)");
    }
    error_code ec;
    vector<std::filesystem::path> to_remove;
    for (auto& de : std::filesystem::directory_iterator(".", ec))
        if (de.path().filename().string().rfind(name, 0) == 0)
            to_remove.push_back(de.path());
    for (auto& pth : to_remove)
        std::filesystem::remove(pth, ec);
}

// finding 9.  the pareto summary csv: the value under each header is the one the header
// names.  the constrained fitness is the unconstrained one plus a penalty for the constraint
// violation, so for an infeasible member constrained > unconstrained.  (infeasible members
// are only written when every member is infeasible, so that is the case used)
static void test_rev_mou_summary_fitness_columns()
{
    cout << "[rev mou 9: pareto summary spea2 fitness columns match their headers]" << endl;
    RevMouFix fx("selftest_rev_mou_f9", 2, true, false);
    try
    {
        OutputFileWriter ofw(fx.fm, fx.p);
        Constraints c(fx.p, &fx.fm, ofw, fx.pfm);
        c.initialize(fx.dv_names, numeric_limits<double>::max());
        ParetoObjectives po(fx.p, fx.fm, &fx.pfm);
        fx.point(po);
        // con1 <= 0 violated by 1 (A) and by 2 (B)
        vector<string> rnames{ "A", "B" };
        Eigen::MatrixXd om(2, 3);
        om << 0.0, 1.0, 1.0,
              1.0, 0.0, 2.0;
        ObservationEnsemble op = fx.make_op(rnames, om);
        ParameterEnsemble dp = fx.make_dp(rnames);
        stringstream cap;
        streambuf* old = cout.rdbuf(cap.rdbuf());
        map<string, double> fit;
        try
        {
            fit = po.get_spea2_fitness(0, op, dp, &c, true, POP_SUM_TAG);
        }
        catch (...)
        {
            cout.rdbuf(old);
            throw;
        }
        cout.rdbuf(old);
        fx.fm.get_ofstream(POP_SUM_TAG).flush();
        ifstream fin(fx.name + "." + POP_SUM_TAG);
        string line;
        vector<string> header, row_b;
        auto split = [](const string& s)
        {
            vector<string> out;
            string tok;
            stringstream ss(s);
            while (getline(ss, tok, ','))
                out.push_back(tok);
            return out;
        };
        if (getline(fin, line))
            header = split(line);
        while (getline(fin, line))
        {
            vector<string> t = split(line);
            if ((t.size() > 1) && (t[1] == "b"))
                row_b = t;
        }
        int i_con = -1, i_unc = -1;
        for (int i = 0; i < (int)header.size(); i++)
        {
            if (header[i] == "spea2_constrained_fitness") i_con = i;
            if (header[i] == "spea2_unconstrained_fitness") i_unc = i;
        }
        CHK((i_con >= 0) && (i_unc >= 0), "setup: the summary has both spea2 fitness columns");
        CHK(row_b.size() == header.size(), "setup: a row for member b with a value for every header, got "
            + to_string(row_b.size()) + " values for " + to_string(header.size()) + " headers");
        if ((i_con >= 0) && (i_unc >= 0) && (row_b.size() == header.size()))
        {
            double v_con = stod(row_b[i_con]), v_unc = stod(row_b[i_unc]);
            CHK(abs(v_con - fit["B"]) < 1.0e-4, "the value under spea2_constrained_fitness for b is its constrained fitness "
                + to_string(fit["B"]) + ", got " + to_string(v_con) + " (MOEA.cpp:905 vs 949)");
            CHK(v_con > v_unc, "b is infeasible so the value under spea2_constrained_fitness is bigger than the one under "
                "spea2_unconstrained_fitness, got constrained " + to_string(v_con) + ", unconstrained " + to_string(v_unc));
        }
    }
    catch (const exception& e)
    {
        CHK(false, string("rev mou 9 threw: ") + e.what());
    }
    fx.cleanup();
}

// ---- ies / da driver checks from the code review ---------------------------------------
// each of these fails on the code as it stands and should pass once the problem is fixed

// reaches the ensembles and the mda schedule an ies run holds
struct RevIesProbe : public IterEnsembleSmoother
{
    using IterEnsembleSmoother::IterEnsembleSmoother;
    ParameterEnsemble& pars() { return pe; }
    ParameterEnsemble& prior() { return pe_base; }
    ObservationEnsemble& sim() { return oe; }
    ObservationEnsemble& noise() { return oe_base; }
    std::mt19937* gen() { return &rand_gen; }
    // the inflation factor used at each mda iteration so far
    const vector<double>& mda_facs() const { return mda_lambdas; }
    // the ies loop bumps the iteration count before each reinflation
    void bump_iter() { iter++; }
};

// start ies on the control file `name`.pst with an in-process model, run initialize(),
// then hand the run to body.  returns an empty string, or what was thrown and where
static string rev_ies_run(const string& name, int noptmax, std::function<void(Parameters&, Observations&)> model,
    std::function<void(RevIesProbe&, Pest&, string&)> body)
{
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    string where = "startup", err;
    try
    {
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        Pest p;
        kt_load(p, name, frec);
        // kt_write_pst writes noptmax 0, which makes ies run the base and stop in initialize()
        p.get_control_info_4_mod().noptmax = noptmax;
        p.check_inputs(frec);
        OutputFileWriter ofw(fm, p);
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::IES, frec);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        RevIesProbe ies(p, fm, ofw, &pfm, &rm);
        where = "initialize";
        ies.initialize();
        body(ies, p, where);
    }
    catch (const exception& e)
    {
        err = "threw during " + where + ": " + e.what();
    }
    catch (...)
    {
        err = "threw during " + where;
    }
    cout.rdbuf(old);
    return err;
}

// sample standard deviation of a column
static double rev_sd(const Eigen::VectorXd& v)
{
    if (v.size() < 2)
        return 0.0;
    return sqrt((v.array() - v.mean()).square().sum() / (double)(v.size() - 1));
}

// pestpp-da, pure state estimation without iteration: one adjustable par H that is also
// obs H (a dynamic state by shared name), one mda factor, one scale factor, noptmax 1.
// the solve takes a shortcut (EnsembleMethodUtils.cpp:9263) - it keeps the updated par
// ensemble and does not run it, so the obs ensemble still holds the forecast.  end_cycle
// then copies the simulated states from the obs ensemble into the par ensemble
// (DaCycleDriver.cpp:533, da_use_simulated_states is true by default) and the update is
// gone: cycle 1 starts from cycle 0's forecast as if nothing had been assimilated.
// model: H_out = H_in + 1, prior H ~ N(0,1), obs 5 with weight 10.  the updated H_in is
// about 4 (so that H_out is 5), so cycle 1 should start near 4 (or 5 if the updated
// state is run forward), not near the forecast mean of 1
static void test_rev_da_noniter_state_update_kept()
{
    cout << "[pestpp-da non-iterative state estimation carries the updated states to the next cycle]" << endl;
    string name = "selftest_rev_dastate";
    {
        ofstream f(name + "_obs_tbl.csv");
        f << "obsnme,0,1" << endl << "h,5.0,5.0" << endl;
    }
    // par_sigma_range 20 with bounds -10 to 10 gives a prior standard deviation of 1
    kt_write_pst(name, { "h none relative 0.0 -10.0 10.0 pg 1.0 0.0 1" }, {},
        { "h 5.0 10.0 og" }, { "og" }, {},
        { "++ies_num_reals(50)", "++par_sigma_range(20)", "++da_observation_cycle_table(" + name + "_obs_tbl.csv)",
          "++da_use_mda(true)", "++lambda_scale_fac(1.0)", "++ies_no_noise(false)", "++ies_num_threads(1)" });
    auto model = [](Parameters& pars, Observations& obs)
    {
        obs.update_rec("H", pars.get_rec("H") + 1.0);
    };
    Eigen::VectorXd prior_v, an_v, fc_v, start_v;
    vector<int> cycles;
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
        kt_load(p, name, frec);
        p.get_control_info_4_mod().noptmax = 1;
        p.assign_da_cycles(frec);
        p.check_inputs(frec);
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::DA, frec);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        DaCycleDriver drv(p, fm, &pfm, &rm);
        where = "initialize";
        drv.initialize();
        where = "begin_cycle (first)";
        if (drv.begin_cycle())
        {
            cycles.push_back(drv.get_current_cycle());
            vector<string> h{ "H" };
            ParameterEnsemble pr = drv.get_da()->get_pe();
            vector<string> rn = pr.get_real_names();
            prior_v = pr.get_eigen(rn, h).col(0);
            where = "drive_cycle (first)";
            drv.drive_cycle();
            ParameterEnsemble an = drv.get_da()->get_pe();
            ObservationEnsemble fc = drv.get_da()->get_oe();
            rn = an.get_real_names();
            an_v = an.get_eigen(rn, h).col(0);
            // the obs ensemble rows are in the same order as the par ensemble rows
            fc_v = fc.get_eigen(vector<string>(), h).col(0);
            where = "end_cycle (first)";
            drv.end_cycle();
            where = "begin_cycle (second)";
            if (drv.begin_cycle())
            {
                cycles.push_back(drv.get_current_cycle());
                ParameterEnsemble st = drv.get_da()->get_pe();
                start_v = st.get_eigen(rn, h).col(0);
            }
        }
        drv.finalize();
    }
    catch (const exception& e)
    {
        cout.rdbuf(old);
        CHK(false, "da non-iterative state estimation: threw during " + where + ": " + e.what());
        kt_cleanup_prefix(name);
        return;
    }
    cout.rdbuf(old);
    kt_cleanup_prefix(name);

    CHK(cycles.size() == 2, "two cycles set up (" + to_string(cycles.size()) + ")");
    if ((cycles.size() != 2) || (start_v.size() == 0) || (start_v.size() != fc_v.size()))
        return;
    CHK(cap.str().find("non-iterative state-estimation detected") != string::npos,
        "the solve took the non-iterative state estimation shortcut");
    stringstream ss;
    ss << "cycle 0 updates H from a prior mean of " << prior_v.mean() << " to about 4 (H + 1 = 5), got " << an_v.mean();
    CHK((an_v.mean() > 3.5) && (an_v.mean() < 4.5), ss.str());
    ss.str("");
    ss << "cycle " << cycles[1] << " should start from cycle " << cycles[0] << "'s updated states: H mean about "
       << an_v.mean() << " (the updated initial state) or about " << an_v.mean() + 1.0 << " (the updated state run forward), got "
       << start_v.mean() << "; that is cycle " << cycles[0] << "'s forecast, which was simulated before the update (forecast mean "
       << fc_v.mean() << ", largest difference between the cycle " << cycles[1] << " start and the forecast "
       << (start_v - fc_v).cwiseAbs().maxCoeff() << ") (EnsembleMethodUtils.cpp:9263, DaCycleDriver.cpp:533)";
    CHK(start_v.mean() > 3.0, ss.str());
}

// es-mda (Emerick and Reynolds 2013): the inverses of the inflation factors that are
// applied have to sum to 1, or the updates do not add up to one kalman update.  ies can
// reject an mda iteration (best mean phi not below last mean phi times ies_accept_phi_fac,
// EnsembleMethodUtils.cpp:9779); with mda nothing is salvaged from it (:9829), so the par
// ensemble does not move, but get_mda_factors (:8912) counts that iteration's 1/alpha as
// spent when it rescales the factors that are left.  four iterations, the second one
// rejected by dropping ies_accept_phi_fac for that iteration only
static void test_rev_ies_mda_rejected_alpha()
{
    cout << "[ies mda: 1/alpha of the iterations that moved the par ensemble sums to 1]" << endl;
    string name = "selftest_rev_mdarej";
    kt_write_pst(name, { "p1 none relative 0.5 0.0 1.0 pg 1.0 0.0 1",
                         "p2 none relative 0.5 0.0 1.0 pg 1.0 0.0 1" }, {},
        { "o1 0.3 10.0 og", "o2 0.7 10.0 og", "o3 1.0 10.0 og" }, { "og" }, {},
        { "++ies_num_reals(20)", "++ies_use_mda(true)", "++lambda_scale_fac(1.0)", "++ies_num_threads(1)" });
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1"), p2 = pars.get_rec("P2");
        obs.update_rec("O1", p1);
        obs.update_rec("O2", p2);
        obs.update_rec("O3", p1 + p2);
    };
    const int niter = 4;
    vector<double> alphas;
    vector<bool> moved;
    string err = rev_ies_run(name, niter, model, [&](RevIesProbe& ies, Pest& p, string& where)
    {
        for (int i = 0; i < niter; i++)
        {
            where = "mda iteration " + to_string(i + 1);
            // nothing can get phi down by ten orders of magnitude, so iteration 2 is rejected
            p.get_pestpp_options_ptr()->set_ies_accept_phi_fac(i == 1 ? 1.0e-10 : 1.05);
            Eigen::MatrixXd before = *ies.pars().get_eigen_ptr();
            vector<string> names_before = ies.pars().get_real_names();
            ies.begin_iteration();
            ies.solve_mda(false);
            alphas.push_back(ies.mda_facs().at(i));
            Eigen::MatrixXd after = *ies.pars().get_eigen_ptr();
            bool same = (names_before == ies.pars().get_real_names()) && (before.rows() == after.rows()) &&
                (before.cols() == after.cols()) && ((before - after).cwiseAbs().maxCoeff() == 0.0);
            moved.push_back(!same);
            ies.end_iteration();
        }
    });
    kt_cleanup_prefix(name);
    if (!err.empty())
    {
        CHK(false, "mda rejected iteration: " + err);
        return;
    }
    CHK((int)alphas.size() == niter, "four mda iterations run (" + to_string(alphas.size()) + ")");
    if ((int)alphas.size() != niter)
        return;
    double spent = 0.0, applied = 0.0;
    stringstream ss;
    for (int i = 0; i < niter; i++)
    {
        spent += 1.0 / alphas[i];
        if (moved[i])
            applied += 1.0 / alphas[i];
        ss << (i > 0 ? ", " : "") << alphas[i] << (moved[i] ? " (applied)" : " (rejected)");
    }
    CHK(moved[0] && !moved[1] && moved[2] && moved[3],
        "iteration 2 is rejected and leaves the par ensemble alone, the other three move it: " + ss.str());
    stringstream s2;
    s2 << "1/alpha over the mda iterations that moved the par ensemble should sum to 1, got " << applied
       << " (over all four iterations " << spent << "); inflation factors: " << ss.str()
       << " (EnsembleMethodUtils.cpp:8912, 9829)";
    CHK(abs(applied - 1.0) < 1.0e-6, s2.str());
}

// pestpp-da with a da_weight_cycle_table and no da_observation_cycle_table: the manual's
// hypothesis testing example (section 12.2.7) is exactly this, a weight cycle table on obs
// whose values stay as they are in the control file.  the weights are only applied inside
// the block that handles a cycle found in the obs cycle table (DaCycleDriver.cpp:221), so
// without that table they are never used.  this is test_da_weight_table_noise without the
// obs cycle table line
static string rev_da_cycle_tables(const string& name, const vector<string>& opts, vector<Eigen::MatrixXd>& z,
    vector<int>& cycles, vector<map<string, double>>& cyc_obs, vector<map<string, double>>& cyc_wt)
{
    kt_write_pst(name, { "p1 none relative 1.0 0.0 10.0 pg 1.0 0.0 1" }, {},
        { "h1 1.0 1.0 og", "h2 2.0 1.0 og" }, { "og" }, {}, opts);
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1");
        obs.update_rec("H1", p1);
        obs.update_rec("H2", 2.0 * p1);
    };
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    string where = "startup", err;
    try
    {
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        Pest p;
        kt_load(p, name, frec);
        // kt_write_pst writes noptmax 0, which makes da run only the base realization
        p.get_control_info_4_mod().noptmax = 1;
        p.assign_da_cycles(frec);
        p.check_inputs(frec);
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::DA, frec);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        DaCycleDriver drv(p, fm, &pfm, &rm);
        where = "initialize";
        drv.initialize();
        where = "begin_cycle";
        while (drv.begin_cycle())
        {
            Pest* c = drv.get_child_scenario();
            ObservationEnsemble n = drv.get_da()->get_noise_oe();
            vector<string> onames = n.get_var_names();
            Eigen::MatrixXd m = *n.get_eigen_ptr();
            map<string, double> ov, wv;
            for (int j = 0; j < (int)onames.size(); j++)
            {
                double o = c->get_ctl_observations().get_rec(onames[j]);
                double w = c->get_observation_info_ptr()->get_weight(onames[j]);
                ov[onames[j]] = o;
                wv[onames[j]] = w;
                m.col(j) = (m.col(j).array() - o) * w;
            }
            z.push_back(m);
            cycles.push_back(drv.get_current_cycle());
            cyc_obs.push_back(ov);
            cyc_wt.push_back(wv);
            where = "end_cycle";
            drv.end_cycle();
            where = "begin_cycle";
        }
        drv.finalize();
    }
    catch (const exception& e)
    {
        err = "threw during " + where + ": " + e.what();
    }
    cout.rdbuf(old);
    return err;
}

static void test_rev_da_weight_table_alone()
{
    cout << "[pestpp-da uses a weight cycle table given without an obs cycle table]" << endl;
    string name = "selftest_rev_dawt";
    {
        ofstream f(name + "_wt_tbl.csv");
        f << "obsnme,0,1" << endl << "h1,1.0,4.0" << endl << "h2,2.0,0.5" << endl;
    }
    vector<Eigen::MatrixXd> z;
    vector<int> cycles;
    vector<map<string, double>> cyc_obs, cyc_wt;
    string err = rev_da_cycle_tables(name, { "++ies_num_reals(10)", "++da_weight_cycle_table(" + name + "_wt_tbl.csv)",
        "++ies_no_noise(false)" }, z, cycles, cyc_obs, cyc_wt);
    kt_cleanup_prefix(name);
    if (!err.empty())
    {
        CHK(false, "da weight table alone: " + err);
        return;
    }
    CHK(cycles.size() == 2, "the weight cycle table's two cycles are run (" + to_string(cycles.size()) + ")");
    if (cycles.size() != 2)
        return;
    stringstream ss;
    ss << "weight of h1 in cycle " << cycles[1] << " should be the weight cycle table's 4, got " << cyc_wt[1]["H1"]
       << " (the control file's weight) (DaCycleDriver.cpp:221)";
    CHK(cyc_wt[1]["H1"] == 4.0, ss.str());
    ss.str("");
    ss << "weight of h2 should be the weight cycle table's 2 in cycle " << cycles[0] << " and 0.5 in cycle " << cycles[1]
       << ", got " << cyc_wt[0]["H2"] << " and " << cyc_wt[1]["H2"] << " (DaCycleDriver.cpp:221)";
    CHK((cyc_wt[0]["H2"] == 2.0) && (cyc_wt[1]["H2"] == 0.5), ss.str());
}

// pestpp-da with a da_observation_cycle_table and no weight cycle table: the noise for a
// cycle is the one global draw shifted by (cycle obs value - control file obs value)
// (DaCycleDriver.cpp:353), so realization i gets the same measurement error on h1 in
// every cycle.  the h1 measurements in different cycles are different measurements, and
// in the standard enkf their errors are drawn independently for each assimilation time.
// this is test_da_weight_table_noise without the weight cycle table line
static void test_rev_da_obs_table_noise()
{
    cout << "[pestpp-da with an obs cycle table draws independent noise for each cycle]" << endl;
    string name = "selftest_rev_danoise";
    {
        ofstream f(name + "_obs_tbl.csv");
        f << "obsnme,0,1" << endl << "h1,1.0,5.0" << endl << "h2,2.0,7.0" << endl;
    }
    vector<Eigen::MatrixXd> z;
    vector<int> cycles;
    vector<map<string, double>> cyc_obs, cyc_wt;
    string err = rev_da_cycle_tables(name, { "++ies_num_reals(10)", "++da_observation_cycle_table(" + name + "_obs_tbl.csv)",
        "++ies_no_noise(false)" }, z, cycles, cyc_obs, cyc_wt);
    kt_cleanup_prefix(name);
    if (!err.empty())
    {
        CHK(false, "da obs table noise: " + err);
        return;
    }
    CHK(z.size() == 2, "two cycles run (" + to_string(z.size()) + ")");
    if (z.size() != 2)
        return;
    CHK(z[0].rows() == 10 && z[0].cols() == 2 && z[1].rows() == 10 && z[1].cols() == 2,
        "each cycle has 10 noise realizations of h1 and h2 (" + to_string(z[0].rows()) + "x" + to_string(z[0].cols()) + ", " + to_string(z[1].rows()) + "x" + to_string(z[1].cols()) + ")");
    if (!(z[0].rows() == 10 && z[0].cols() == 2 && z[1].rows() == 10 && z[1].cols() == 2))
        return;
    CHK(cyc_obs[0]["H1"] == 1.0 && cyc_obs[1]["H1"] == 5.0, "the obs cycle table sets h1's value per cycle");
    double sd0 = sqrt((z[0].array() - z[0].mean()).square().sum() / (z[0].size() - 1));
    CHK(sd0 > 0.3, "cycle 0 noise z-scores have spread (sd " + to_string(sd0) + ")");
    double d = (z[0] - z[1]).cwiseAbs().maxCoeff();
    stringstream ss;
    ss << "the measurement noise on cycle " << cycles[1] << "'s obs values should be independent of cycle " << cycles[0]
       << "'s, but (noise - obs) * weight is the same for every realization and obs: max difference "
       << d << ", realization 0 h1 z-score " << z[0](0, 0) << " in cycle " << cycles[0] << " and "
       << z[1](0, 0) << " in cycle " << cycles[1] << " (DaCycleDriver.cpp:353)";
    CHK(d > 1.0e-6, ss.str());
    // the redraw is seeded from the random seed and the cycle number only: the same run again
    // gives the same noise in every cycle, and another seed gives other noise
    auto again = [&](const string& tag, const vector<string>& extra, vector<Eigen::MatrixXd>& z2) -> string
    {
        string name2 = name + tag;
        {
            ofstream f(name2 + "_obs_tbl.csv");
            f << "obsnme,0,1" << endl << "h1,1.0,5.0" << endl << "h2,2.0,7.0" << endl;
        }
        vector<string> opts{ "++ies_num_reals(10)", "++da_observation_cycle_table(" + name2 + "_obs_tbl.csv)",
            "++ies_no_noise(false)" };
        opts.insert(opts.end(), extra.begin(), extra.end());
        vector<int> cycles2;
        vector<map<string, double>> cyc_obs2, cyc_wt2;
        string err2 = rev_da_cycle_tables(name2, opts, z2, cycles2, cyc_obs2, cyc_wt2);
        kt_cleanup_prefix(name2);
        return err2;
    };
    vector<Eigen::MatrixXd> z_same, z_seed;
    string err_same = again("_b", {}, z_same), err_seed = again("_c", { "++rand_seed(987654)" }, z_seed);
    CHK(err_same.empty() && err_seed.empty(), "the repeat runs finish: " + err_same + " " + err_seed);
    if (err_same.empty() && err_seed.empty() && (z_same.size() == 2) && (z_seed.size() == 2))
    {
        CHK(((z[0] - z_same[0]).cwiseAbs().maxCoeff() == 0.0) && ((z[1] - z_same[1]).cwiseAbs().maxCoeff() == 0.0),
            "the same run again has exactly the same noise in both cycles");
        CHK(((z[0] - z_seed[0]).cwiseAbs().maxCoeff() > 1.0e-6) && ((z[1] - z_seed[1]).cwiseAbs().maxCoeff() > 1.0e-6),
            "another rand_seed gives other noise in both cycles");
    }
}

// L2PhiHandler::get_meas_phi_weight_ensemble returns map[weight realization][residual
// realization] = phi of that realization's residuals with that realization's weights.  the
// residuals are lined up with the noise by realization name (get_obs_resid), but row i of
// the weight ensemble is used for the i'th realization of the obs ensemble whatever its
// name (EnsembleMethodUtils.cpp:4755).  with the obs ensemble rows in another order than
// the weight ensemble rows, every entry is filed under the wrong realization's weights
static void test_rev_ies_weight_phi_by_name()
{
    cout << "[ies phi with a weight ensemble pairs weights and realizations by name]" << endl;
    string name = "selftest_rev_wtphi";
    kt_write_pst(name, { "p1 none relative 0.5 0.0 1.0 pg 1.0 0.0 1",
                         "p2 none relative 0.5 0.0 1.0 pg 1.0 0.0 1" }, {},
        { "o1 0.3 1.0 og", "o2 0.7 2.0 og", "o3 1.0 3.0 og" }, { "og" }, {},
        { "++ies_num_reals(6)", "++ies_num_threads(1)" });
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1"), p2 = pars.get_rec("P2");
        obs.update_rec("O1", p1);
        obs.update_rec("O2", p2);
        obs.update_rec("O3", p1 * p2);
    };
    vector<string> names;
    Eigen::MatrixXd want, got_same, got_rev, w_m;
    string err = rev_ies_run(name, 1, model, [&](RevIesProbe& ies, Pest& p, string& where)
    {
        where = "building the weight ensemble";
        ObservationEnsemble oe = ies.sim();
        names = oe.get_real_names();
        vector<string> onames = ies.noise().get_var_names();
        int n = (int)names.size(), no = (int)onames.size();
        // a different weight for every realization and obs
        w_m.resize(n, no);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < no; j++)
                w_m(i, j) = 1.0 + i + 0.1 * j;
        ObservationEnsemble w(&p, ies.gen(), w_m, names, onames);
        // what it should be, everything looked up by name
        Eigen::MatrixXd resid = oe.get_eigen(names, onames) - ies.noise().get_eigen(names, onames);
        want.resize(n, n);
        for (int a = 0; a < n; a++)
            for (int b = 0; b < n; b++)
                want(a, b) = (resid.row(b).array() * w_m.row(a).array()).square().sum();
        auto fill = [&](map<string, map<string, double>>& m, Eigen::MatrixXd& out)
        {
            out.resize(n, n);
            for (int a = 0; a < n; a++)
                for (int b = 0; b < n; b++)
                    out(a, b) = m.at(names[a]).at(names[b]);
        };
        where = "phi with the obs ensemble rows in the weight ensemble's order";
        map<string, map<string, double>> m1 = ies.get_phi_handler().get_meas_phi_weight_ensemble(oe, w);
        fill(m1, got_same);
        where = "phi with the obs ensemble rows reversed";
        vector<string> rev(names.rbegin(), names.rend());
        ObservationEnsemble oe_rev = oe;
        oe_rev.reorder(rev, vector<string>());
        map<string, map<string, double>> m2 = ies.get_phi_handler().get_meas_phi_weight_ensemble(oe_rev, w);
        fill(m2, got_rev);
    });
    kt_cleanup_prefix(name);
    if (!err.empty())
    {
        CHK(false, "weight ensemble phi: " + err);
        return;
    }
    int n = (int)names.size();
    CHK(n == 6, "six realizations (" + to_string(n) + ")");
    if (n < 3)
        return;
    double scale = max(1.0e-300, want.cwiseAbs().maxCoeff());
    stringstream ss;
    ss << "with the obs ensemble rows in the weight ensemble's order the phi map is the by-name one (largest difference "
       << (got_same - want).cwiseAbs().maxCoeff() << ")";
    CHK((got_same - want).cwiseAbs().maxCoeff() < 1.0e-10 * scale, ss.str());
    // what position pairing gives for [names[2]][names[0]] with the rows reversed: names[2]
    // is row n-3 of the reversed obs ensemble, so it gets weight ensemble row n-3
    double by_pos = want(n - 3, 0);
    ss.str("");
    ss << "with the obs ensemble rows reversed, phi of realization '" << names[0] << "' with the weights of realization '"
       << names[2] << "' should still be " << want(2, 0) << ", got " << got_rev(2, 0) << " (with the weights of '"
       << names[n - 3] << "', the weight ensemble row in the same position, it is " << by_pos << "); largest difference over the map "
       << (got_rev - want).cwiseAbs().maxCoeff() << " (EnsembleMethodUtils.cpp:4755)";
    CHK((got_rev - want).cwiseAbs().maxCoeff() < 1.0e-10 * scale, ss.str());
}

// reinflation with a negative ies_reinflate_num_reals makes the new realizations from the
// current ensemble's anomalies.  the manual (section 9.1.15): a negative
// ies_reinflate_factor "from less than zero to -1.0 (inclusive)" adds a scaled prior
// realization (scale = |factor|) to each new realization.  the code adds it when
// |factor| < 1 (EnsembleMethodUtils.cpp:10138), so -1.0 adds nothing and +0.5 adds half
// a prior realization.  p2 is the same in every current realization, so any spread in p2
// after the reinflation is the prior realizations that were added
static void test_rev_ies_reinflate_factor_sign()
{
    cout << "[ies reinflation from the current ensemble adds prior anomalies for a negative factor only]" << endl;
    string name = "selftest_rev_reinfsign";
    kt_write_pst(name, { "p1 none relative 0.5 -5.0 5.0 pg 1.0 0.0 1",
                         "p2 none relative 0.5 -5.0 5.0 pg 1.0 0.0 1" }, {},
        { "o1 0.3 1.0 og", "o2 0.7 1.0 og" }, { "og" }, {},
        { "++ies_num_reals(20)", "++ies_enforce_bounds(false)", "++ies_num_threads(1)" });
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1"), p2 = pars.get_rec("P2");
        obs.update_rec("O1", p1);
        obs.update_rec("O2", p1 + p2);
    };
    double sd_prior = 0.0, sd_m1 = -1.0, sd_m05 = -1.0, sd_p05 = -1.0;
    int nreal = 0;
    string err = rev_ies_run(name, 1, model, [&](RevIesProbe& ies, Pest& p, string& where)
    {
        vector<string> p2{ "P2" };
        nreal = ies.prior().shape().first;
        sd_prior = rev_sd(ies.prior().get_eigen(vector<string>(), p2).col(0));
        auto run = [&](double factor) -> double
        {
            // p2 the same in every current realization
            vector<string> vn = ies.pars().get_var_names();
            int j = (int)(find(vn.begin(), vn.end(), "P2") - vn.begin());
            ies.pars().get_eigen_ptr_4_mod()->col(j).setConstant(0.5);
            ies.bump_iter();
            ies.reinflate_par_ensemble(factor, -nreal, 0, 0.0);
            return rev_sd(ies.pars().get_eigen(vector<string>(), p2).col(0));
        };
        where = "reinflation with factor -0.5";
        sd_m05 = run(-0.5);
        where = "reinflation with factor -1.0";
        sd_m1 = run(-1.0);
        where = "reinflation with factor 0.5";
        sd_p05 = run(0.5);
    });
    kt_cleanup_prefix(name);
    if (!err.empty())
    {
        CHK(false, "reinflation factor sign: " + err);
        return;
    }
    stringstream ss;
    ss << "the prior has spread in p2 (sd " << sd_prior << " over " << nreal << " realizations)";
    CHK(sd_prior > 0.1, ss.str());
    ss.str("");
    ss << "factor -0.5 adds half a prior realization to each new realization: sd of p2 " << sd_m05
       << ", half the prior's is " << 0.5 * sd_prior;
    CHK((sd_m05 > 0.2 * sd_prior) && (sd_m05 < 0.8 * sd_prior), ss.str());
    ss.str("");
    ss << "factor -1.0 should add a whole prior realization to each new realization (sd of p2 about " << sd_prior
       << "), got an sd of " << sd_m1 << ": nothing was added (EnsembleMethodUtils.cpp:10138)";
    CHK(sd_m1 > 0.5 * sd_prior, ss.str());
    ss.str("");
    ss << "factor +0.5 is not negative, so no prior realization should be added (sd of p2 0), got an sd of " << sd_p05
       << ", half the prior's is " << 0.5 * sd_prior << " (EnsembleMethodUtils.cpp:10138)";
    CHK(sd_p05 < 1.0e-8, ss.str());
}

// reinflation with a negative ies_reinflate_num_reals is meant to keep the current
// ensemble's variances and correlations (manual section 9.1.15).  the new realizations are
// A' z with z standard normal and A the current anomalies scaled by 1/sqrt(N)
// (EnsembleMethodUtils.cpp:10123), so their variance is A'A/N; the current ensemble's
// variance is A'A/(N-1).  with N = 10 the new realizations have 0.9 of the variance.
// 10 current realizations of 12 pars, 3000 new ones: the summed variance of the new
// realizations is within about 1% of what it is drawn from, so 0.9 and 1.0 are far apart
static void test_rev_ies_reinflate_variance()
{
    cout << "[ies reinflation from the current ensemble keeps the current ensemble's variance]" << endl;
    string name = "selftest_rev_reinfvar";
    const int npar = 12, ncur = 10, nnew = 3000;
    vector<string> par_lines;
    for (int i = 1; i <= npar; i++)
        par_lines.push_back("p" + to_string(i) + " none relative 0.5 -5.0 5.0 pg 1.0 0.0 1");
    kt_write_pst(name, par_lines, {},
        { "o1 0.3 1.0 og", "o2 0.7 1.0 og" }, { "og" }, {},
        { "++ies_num_reals(" + to_string(nnew) + ")", "++ies_reinflate_num_reals(" + to_string(ncur) + ")",
          "++ies_enforce_bounds(false)", "++ies_num_threads(1)" });
    auto model = [](Parameters& pars, Observations& obs)
    {
        double s = 0.0;
        for (auto& p : pars)
            s += p.second;
        obs.update_rec("O1", pars.get_rec("P1"));
        obs.update_rec("O2", s);
    };
    auto sum_var = [](const Eigen::MatrixXd& m) -> double
    {
        double v = 0.0;
        for (int j = 0; j < m.cols(); j++)
            v += (m.col(j).array() - m.col(j).mean()).square().sum() / (double)(m.rows() - 1);
        return v;
    };
    Eigen::MatrixXd cur, nw;
    string err = rev_ies_run(name, 1, model, [&](RevIesProbe& ies, Pest& p, string& where)
    {
        cur = *ies.pars().get_eigen_ptr();
        where = "reinflation";
        ies.bump_iter();
        ies.reinflate_par_ensemble(1.0, -nnew, 0, 0.0);
        nw = *ies.pars().get_eigen_ptr();
    });
    kt_cleanup_prefix(name);
    if (!err.empty())
    {
        CHK(false, "reinflation variance: " + err);
        return;
    }
    CHK((cur.rows() == ncur) && (cur.cols() == npar), "10 current realizations of 12 pars (" + to_string(cur.rows()) + "x" + to_string(cur.cols()) + ")");
    CHK((nw.rows() == nnew) && (nw.cols() == npar), "3000 new realizations of 12 pars (" + to_string(nw.rows()) + "x" + to_string(nw.cols()) + ")");
    if ((cur.rows() != ncur) || (nw.rows() != nnew) || (cur.cols() != nw.cols()))
        return;
    double v_cur = sum_var(cur), v_new = sum_var(nw);
    double ratio = v_new / v_cur;
    stringstream ss;
    ss << "the new realizations should have the current ensemble's variance: summed over the pars " << v_cur
       << " for the " << ncur << " current realizations, " << v_new << " for the " << nnew << " new ones, ratio " << ratio
       << " (should be 1 give or take 0.01; (N-1)/N is " << (double)(ncur - 1) / (double)ncur << ") (EnsembleMethodUtils.cpp:10123)";
    CHK(abs(ratio - 1.0) < 0.05, ss.str());
}

// ---- review checks: ensemble solver maths (enif graph precision, multimodal solve, mda) ----

// one graph case for test_rev_solve_enif_graph_precision: writes the graph, hands
// estimate_precision anomalies whose A A^T is exactly the true covariance, and compares the
// precision that comes back with the true one
static void rev_solve_graph_case(const string& label, const vector<pair<int, int>>& edges, const Eigen::MatrixXd& Ptrue)
{
    int n = (int)Ptrue.rows();
    string gf = "selftest_rev_solve_graph.mat";
    string rf = "selftest_rev_solve_graph.rec";
    try
    {
        vector<string> names;
        for (int i = 0; i < n; i++) names.push_back("G" + to_string(i + 1));
        Eigen::MatrixXd adj = Eigen::MatrixXd::Zero(n, n);
        for (auto& e : edges) { adj(e.first, e.second) = 1.0; adj(e.second, e.first) = 1.0; }
        {
            ofstream f(gf);
            f << " " << n << " " << n << " 1\n";
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < n; j++) f << " " << adj(i, j);
                f << "\n";
            }
            f << "* row and column names\n";
            for (auto& nm : names) f << nm << "\n";
        }
        ofstream frec(rf);
        EnifGraph g;
        g.from_file(gf, names, frec);
        Eigen::MatrixXd Sigma = Ptrue.inverse();
        Eigen::LLT<Eigen::MatrixXd> llt(Sigma);
        Eigen::MatrixXd Lc = llt.matrixL();
        // estimate_precision takes anomalies that already carry the 1/sqrt(N-1), so A A^T is the
        // covariance.  the zero columns leave A A^T alone; they are there because the ridge floor is
        // (k/(N-1))^2 and the neighbourhood cap is (N-1)/2, both of which need a large N to get out of the way
        int N = 20000;
        Eigen::MatrixXd A = Eigen::MatrixXd::Zero(n, N);
        A.leftCols(n) = Lc;
        g.estimate_precision(A, 1.0e-12, frec);
        Eigen::MatrixXd P = Eigen::MatrixXd(g.precision());
        Eigen::MatrixXd C = g.apply_cov(Eigen::MatrixXd::Identity(n, n));
        frec.close();
        double offg = 0.0;
        int ioff = 0, joff = 0;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if ((i != j) && (adj(i, j) == 0.0) && (abs(P(i, j)) > offg)) { offg = abs(P(i, j)); ioff = i; joff = j; }
        double relp = (P - Ptrue).cwiseAbs().maxCoeff() / Ptrue.cwiseAbs().maxCoeff();
        double relc = (C - Sigma).cwiseAbs().maxCoeff() / Sigma.cwiseAbs().maxCoeff();
        stringstream ss;
        ss << label << ": with the exact covariance the estimated precision should be zero off the graph, largest off-graph entry is "
           << offg << " at (" << names[ioff] << "," << names[joff] << "), expected < 1e-3 (EnifGraph.cpp:116-125)";
        CHK(offg < 1.0e-3, ss.str());
        ss.str("");
        ss << label << ": with the exact covariance the estimated precision should be the true precision, max abs difference / max abs true is "
           << relp << ", expected < 1e-3; diagonal got [" << P.diagonal().head(min(n, 4)).transpose() << "] true ["
           << Ptrue.diagonal().head(min(n, 4)).transpose() << "]";
        CHK(relp < 1.0e-3, ss.str());
        ss.str("");
        ss << label << ": apply_cov(I) should give back the covariance the anomalies were built from, max abs difference / max abs true is "
           << relc << ", expected < 1e-3";
        CHK(relc < 1.0e-3, ss.str());
    }
    catch (const exception& e)
    {
        CHK(false, label + ": threw: " + e.what());
    }
    remove(gf.c_str()); remove(rf.c_str());
}

// the enif graph precision regresses each node on the nodes its ROW of the cholesky factor
// pattern touches (earlier nodes in the elimination order).  in a standard factor
// P A P^T = L L^T, column c holds node c regressed on the LATER nodes, so the row pattern
// is the wrong set: on a star with the centre eliminated last the centre is regressed on the
// leaves and the leaves on nothing, which says the leaves are independent of each other
// (they are only independent given the centre).  given the exact covariance the estimate
// should be the exact precision for any graph and any ordering
static void test_rev_solve_enif_graph_precision()
{
    cout << "[enif graph precision is exact when given the exact covariance]" << endl;
    {
        // 4-node star, centre first in the file
        Eigen::MatrixXd P(4, 4);
        P << 3.0, -0.9, -0.9, -0.9,
            -0.9, 1.0, 0.0, 0.0,
            -0.9, 0.0, 1.0, 0.0,
            -0.9, 0.0, 0.0, 1.0;
        rev_solve_graph_case("4-node star", { {0, 1}, {0, 2}, {0, 3} }, P);
    }
    // 3-node chains, the middle node in each file position
    for (int mid = 0; mid < 3; mid++)
    {
        int a = (mid + 1) % 3, b = (mid + 2) % 3;
        Eigen::MatrixXd P = Eigen::MatrixXd::Zero(3, 3);
        P(mid, mid) = 2.5; P(a, a) = 1.5; P(b, b) = 1.5;
        P(mid, a) = -1.0; P(a, mid) = -1.0; P(mid, b) = -1.0; P(b, mid) = -1.0;
        rev_solve_graph_case("3-node chain, middle node in file position " + to_string(mid), { {mid, a}, {mid, b} }, P);
    }
    {
        // 8 x 8 rook grid
        int nx = 8, n = nx * nx;
        vector<pair<int, int>> edges;
        for (int i = 0; i < nx; i++)
            for (int j = 0; j < nx; j++)
            {
                if (j + 1 < nx) edges.push_back(make_pair(i * nx + j, i * nx + j + 1));
                if (i + 1 < nx) edges.push_back(make_pair(i * nx + j, (i + 1) * nx + j));
            }
        Eigen::MatrixXd P = Eigen::MatrixXd::Zero(n, n);
        for (auto& e : edges)
        {
            P(e.first, e.second) = -1.0; P(e.second, e.first) = -1.0;
            P(e.first, e.first) += 1.0; P(e.second, e.second) += 1.0;
        }
        P.diagonal().array() += 0.5;
        rev_solve_graph_case("8x8 rook grid", edges, P);
    }
}

// multimodal realization weights: the callers scale each realization's anomaly column by
// sqrt(w) and pass sum(w) so the 1/sqrt(n - 1) in the glm form becomes 1/sqrt(sum(w) - 1).
// the branch in ensemble_solution is (mm_weight_sum > 0) & (mm_weight_sum < 1); the centre
// realization always has weight 1, so the sum is never under 1 and the num_reals branch
// always runs (EnsembleMethodUtils.cpp:2333)
static void test_rev_solve_mm_weight_sum_scale()
{
    cout << "[multimodal weighted solve uses 1/sqrt(sum(w) - 1)]" << endl;
    int npar = 3, nobs = 4, nreal = 6;
    std::mt19937 gen(7);
    std::normal_distribution<double> nd(0.0, 1.0);
    Eigen::MatrixXd pd(npar, nreal), od(nobs, nreal), ores(nobs, nreal);
    for (int j = 0; j < nreal; j++)
    {
        for (int i = 0; i < npar; i++) pd(i, j) = nd(gen);
        for (int i = 0; i < nobs; i++) { od(i, j) = nd(gen); ores(i, j) = nd(gen); }
    }
    // deviations from the realization being upgraded: its own column is zero, its weight is 1
    pd.col(0).setZero(); od.col(0).setZero();
    Eigen::VectorXd w(nreal);
    w << 1.0, 0.5, 0.4, 0.3, 0.2, 0.1;
    double wsum = w.sum();
    for (int j = 0; j < nreal; j++) { pd.col(j) *= sqrt(w[j]); od.col(j) *= sqrt(w[j]); }
    Eigen::VectorXd q(nobs);
    q << 1.0, 2.0, 0.5, 1.5;
    Eigen::DiagonalMatrix<double, Eigen::Dynamic> wts(q), pinv(Eigen::VectorXd::Ones(npar));
    double lam = 1.0;
    // glm approx upgrade, chen and oliver: -dm dd^T (dd dd^T + (lam + 1) I)^-1 W r, with dm and dd
    // the anomalies times the scale and dd weighted
    auto ref = [&](double scale)
    {
        Eigen::MatrixXd dd = scale * (q.asDiagonal() * od);
        Eigen::MatrixXd dm = scale * pd;
        Eigen::MatrixXd M = dd * dd.transpose() + (lam + 1.0) * Eigen::MatrixXd::Identity(nobs, nobs);
        Eigen::MatrixXd rhs = q.asDiagonal() * ores;
        Eigen::MatrixXd u = -dm * dd.transpose() * M.ldlt().solve(rhs);
        return Eigen::MatrixXd(u.transpose());
    };
    auto code = [&](double mm_weight_sum)
    {
        Eigen::MatrixXd pr = Eigen::MatrixXd::Zero(npar, nreal), pdc = pd, odc = od, orc = ores;
        Eigen::MatrixXd oerr = Eigen::MatrixXd::Zero(nobs, nreal), Am, up;
        vector<string> on, pn;
        UpgradeThread::ensemble_solution(1, 0, 100, 0, 0, false, true, true, lam, 1.0e-12, pr, pdc, Am, orc, odc, up, oerr,
            wts, pinv, on, pn, 0.0, mm_weight_sum, PestppOptions::EIGEN);
        return up;
    };
    try
    {
        Eigen::MatrixXd u_w = code(wsum), u_unw = code(-1.0);
        Eigen::MatrixXd r_w = ref(1.0 / sqrt(wsum - 1.0)), r_n = ref(1.0 / sqrt(double(nreal - 1)));
        double un = r_n.cwiseAbs().maxCoeff();
        bool shape_ok = (u_w.rows() == r_w.rows()) && (u_w.cols() == r_w.cols()) && (u_unw.rows() == r_n.rows()) && (u_unw.cols() == r_n.cols());
        CHK(shape_ok, "upgrade is realizations x pars");
        if (!shape_ok) return;
        stringstream ss;
        ss << "no realization weights (mm_weight_sum -1): upgrade matches the reference with 1/sqrt(num_reals - 1), relative difference "
           << ((u_unw - r_n).cwiseAbs().maxCoeff() / un);
        CHK((u_unw - r_n).cwiseAbs().maxCoeff() < 1.0e-8 * un, ss.str());
        double d_w = (u_w - r_w).cwiseAbs().maxCoeff() / r_w.cwiseAbs().maxCoeff();
        double d_n = (u_w - r_n).cwiseAbs().maxCoeff() / un;
        double d_same = (u_w - u_unw).cwiseAbs().maxCoeff();
        ss.str("");
        ss << "realization weights summing to " << wsum << " over " << nreal << " realizations: upgrade should use 1/sqrt(sum(w) - 1) = "
           << (1.0 / sqrt(wsum - 1.0)) << ", relative difference from that reference is " << d_w << " (expected < 1e-8); from the reference with 1/sqrt(num_reals - 1) = "
           << (1.0 / sqrt(double(nreal - 1))) << " it is " << d_n << "; max difference between the call with mm_weight_sum " << wsum
           << " and the call with -1 is " << d_same << "; second realization, first par got " << u_w(1, 0) << " expected " << r_w(1, 0)
           << " (EnsembleMethodUtils.cpp:2333, the branch asks for mm_weight_sum < 1.0)";
        CHK(d_w < 1.0e-8, ss.str());
    }
    catch (const exception& e)
    {
        CHK(false, string("mm weight sum scale: threw: ") + e.what());
    }
}

// the ies solve probe, with the localizer's own case map when a localizer is in use
struct RevSolveProbe : public IesSolveProbe
{
    using IesSolveProbe::IesSolveProbe;
    bool loc_on() const { return use_localizer; }
    int n_cases = 0;
    Eigen::MatrixXd upgrade_rev(double cur_lam, double mm_alpha)
    {
        ParameterEnsemble pe_upgrade(pe.get_pest_scenario_ptr(), &rand_gen,
            pe.get_eigen(vector<string>(), act_par_names, false), pe.get_real_names(), act_par_names);
        pe_upgrade.set_zeros();
        pe_upgrade.set_trans_status(pe.get_trans_status());
        ObservationEnsemble oe_upgrade(oe.get_pest_scenario_ptr(), &rand_gen,
            oe.get_eigen(vector<string>(), act_obs_names, false), oe.get_real_names(), act_obs_names);
        Eigen::MatrixXd Am;
        unordered_map<string, pair<vector<string>, vector<string>>> loc_map;
        if (use_localizer)
            loc_map = localizer.get_localanalysis_case_map(iter, act_obs_names, act_par_names, oe_upgrade, pe,
                performance_log, file_manager.rec_ofstream());
        else
            loc_map["all"] = make_pair(act_obs_names, act_par_names);
        n_cases = (int)loc_map.size();
        EnsembleSolver es(performance_log, file_manager, pest_scenario, pe, oe_upgrade, oe_base, weights,
            localizer, parcov, Am, ph, use_localizer, iter, act_par_names, act_obs_names, get_reg_factor());
        if (mm_alpha > 0.0)
        {
            es.update_multimodal_components(mm_alpha);
            es.solve_multimodal(1, cur_lam, true, pe_upgrade, loc_map, mm_alpha);
        }
        else
            es.solve(1, cur_lam, true, pe_upgrade, loc_map);
        return *pe_upgrade.get_eigen_ptr();
    }
};

// localized multimodal solve: a localizer where every obs informs every par takes nothing
// away, so the upgrade should be the non-localized multimodal upgrade.  the non-localized
// multimodal solve centres the anomalies on the realization being upgraded; the localized
// one re-initializes with an empty center_on (EnsembleMethodUtils.cpp:1064), which centres
// on the mean of the local group
static void test_rev_solve_mm_localized_centering()
{
    cout << "[localized multimodal solve with an all-ones localizer matches the non-localized one]" << endl;
    string name = "selftest_rev_solve_mmloc";
    int nreal = 12;
    vector<string> onames = { "O1", "O2", "O3", "O4" };
    {
        std::mt19937 g(11);
        std::uniform_real_distribution<double> ud(0.05, 0.95);
        std::normal_distribution<double> nd(0.0, 0.1);
        vector<double> ovals = { 0.3, 0.6, 0.9, 0.2 };
        ofstream fp(name + "_pe.csv"), fo(name + "_oe.csv");
        fp << "real_name,p1,p2" << endl;
        fo << "real_name";
        for (auto& o : onames) fo << "," << o;
        fo << endl;
        for (int k = 0; k < nreal; k++)
        {
            fp << k << "," << ud(g) << "," << ud(g) << endl;
            fo << k;
            for (auto v : ovals) fo << "," << v + nd(g);
            fo << endl;
        }
        ofstream fl(name + "_loc.csv");
        fl << "obsnme,p1,p2" << endl;
        for (auto& o : onames) fl << pest_utils::lower_cp(o) << ",1.0,1.0" << endl;
    }
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1"), p2 = pars.get_rec("P2");
        obs.update_rec("O1", p1);
        obs.update_rec("O2", p2);
        obs.update_rec("O3", p1 + p2);
        obs.update_rec("O4", p1 * p2);
    };
    // u[0] standard solve, u[1] multimodal alpha 1.0, u[2] multimodal alpha 0.5
    vector<double> alphas = { 0.0, 1.0, 0.5 };
    vector<Eigen::MatrixXd> u_noloc, u_loc;
    bool loc_used = false, noloc_used = true;
    int loc_cases = 0;
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    string where = "startup";
    try
    {
        for (int with_loc = 0; with_loc < 2; with_loc++)
        {
            string cname = name + (with_loc ? "_b" : "_a");
            vector<string> opts = { "++ies_num_reals(" + to_string(nreal) + ")", "++ies_include_base(false)",
                "++ies_par_en(" + name + "_pe.csv)", "++ies_obs_en(" + name + "_oe.csv)", "++ies_num_threads(1)" };
            if (with_loc)
                opts.push_back("++ies_localizer(" + name + "_loc.csv)");
            kt_write_pst(cname, { "p1 none relative 0.5 0.0 1.0 pg 1.0 0.0 1",
                                  "p2 none relative 0.5 0.0 1.0 pg 1.0 0.0 1" }, {},
                { "o1 0.3 1.0 og", "o2 0.6 2.0 og", "o3 0.9 0.5 og", "o4 0.2 1.5 og" }, { "og" }, {}, opts);
            where = string("startup ") + (with_loc ? "with" : "without") + " the localizer";
            ofstream flog(cname + "_perf.log");
            PerformanceLog pfm(flog);
            FileManager fm(cname);
            ofstream& frec = fm.open_ofile_ext("rec");
            Pest p;
            kt_load(p, cname, frec);
            p.get_control_info_4_mod().noptmax = 1;
            p.check_inputs(frec);
            OutputFileWriter ofw(fm, p);
            p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::IES, frec);
            InProcessRunManager rm(cname + ".rns", model);
            rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
            RevSolveProbe ies(p, fm, ofw, &pfm, &rm);
            ies.initialize();
            if (with_loc) loc_used = ies.loc_on(); else noloc_used = ies.loc_on();
            for (double a : alphas)
            {
                where = string("solve ") + (with_loc ? "with" : "without") + " the localizer, multimodal alpha " + to_string(a);
                Eigen::MatrixXd u = ies.upgrade_rev(1.0, a);
                (with_loc ? u_loc : u_noloc).push_back(u);
            }
            if (with_loc) loc_cases = ies.n_cases;
        }
        cout.rdbuf(old);
        CHK(loc_used && !noloc_used, "the localizer is in use in the second run only (" + to_string(loc_cases) + " localizer cases)");
        CHK(u_noloc[0].allFinite() && u_noloc[0].cwiseAbs().maxCoeff() > 0.0, "the standard upgrade is finite and not zero");
        double d0 = (u_loc[0] - u_noloc[0]).cwiseAbs().maxCoeff() / u_noloc[0].cwiseAbs().maxCoeff();
        stringstream ss;
        ss << "standard solve: an all-ones localizer gives the non-localized upgrade (relative difference " << d0 << ")";
        CHK(d0 < 1.0e-8, ss.str());
        for (int k = 1; k < (int)alphas.size(); k++)
        {
            double d = (u_loc[k] - u_noloc[k]).cwiseAbs().maxCoeff() / u_noloc[k].cwiseAbs().maxCoeff();
            ss.str("");
            ss << "multimodal solve, ies_multimodal_alpha " << alphas[k] << ": an all-ones localizer should give the non-localized "
               << "multimodal upgrade (anomalies centred on the realization being upgraded), relative difference is " << d
               << ", expected < 1e-8; first realization p1 upgrade " << u_loc[k](0, 0) << " with the localizer, "
               << u_noloc[k](0, 0) << " without (EnsembleMethodUtils.cpp:1064 centres on the mean of the local group)";
            // with every realization in the local group and the same weights, mean centring is the standard solve
            if (alphas[k] == 1.0)
                ss << "; the localized multimodal upgrade differs from the standard (mean centred) upgrade by "
                   << ((u_loc[k] - u_noloc[0]).cwiseAbs().maxCoeff() / u_noloc[0].cwiseAbs().maxCoeff()) << " relative";
            CHK(d < 1.0e-8, ss.str());
        }
    }
    catch (const exception& e)
    {
        cout.rdbuf(old);
        CHK(false, "mm localized centering: threw during " + where + ": " + e.what());
    }
    kt_cleanup_prefix(name);
}

// mda noise: emerick and reynolds 2013 perturb the obs at each iteration with noise of
// variance alpha * C_d, the same variance the gain uses.  the code inflates C_d by alpha in
// the gain (sqrt(cur_lam) * obs_err) but the residual is sim - (obs + base noise) with the
// base noise at variance C_d every iteration (L2PhiHandler::get_obs_resid_subset).  scalar
// linear case d = m, prior N(0,1), obs 1, noise variance 1, two iterations with alpha 2, 2:
// after iteration 1 the ensemble variance is 4/9 + 2/9 = 2/3 and after iteration 2 the mean
// is 0.5 (the bayes posterior).  with noise of variance 1 in the residual the variance after
// iteration 1 is 4/9 + 1/9 = 5/9 and the final mean is 33/69 = 0.478
static void test_rev_solve_mda_noise_scale()
{
    cout << "[mda residual noise has variance alpha * C_d]" << endl;
    string name = "selftest_rev_solve_mdanoise";
    int nreal = 2000;
    {
        // prior and noise realizations with zero mean, unit variance and no cross correlation
        std::mt19937 g(3);
        std::normal_distribution<double> nd(0.0, 1.0);
        Eigen::VectorXd m(nreal), e(nreal);
        for (int k = 0; k < nreal; k++) { m[k] = nd(g); e[k] = nd(g); }
        m.array() -= m.mean();
        e.array() -= e.mean();
        e -= (e.dot(m) / m.squaredNorm()) * m;
        m *= sqrt(double(nreal - 1)) / m.norm();
        e *= sqrt(double(nreal - 1)) / e.norm();
        ofstream fp(name + "_pe.csv"), fo(name + "_oe.csv");
        fp << setprecision(17) << "real_name,p1" << endl;
        fo << setprecision(17) << "real_name,o1" << endl;
        for (int k = 0; k < nreal; k++)
        {
            fp << k << "," << m[k] << endl;
            fo << k << "," << 1.0 + e[k] << endl;
        }
    }
    kt_write_pst(name, { "p1 none relative 0.0 -50.0 50.0 pg 1.0 0.0 1" }, {},
        { "o1 1.0 1.0 og" }, { "og" }, {},
        { "++ies_num_reals(" + to_string(nreal) + ")", "++ies_include_base(false)",
          "++ies_par_en(" + name + "_pe.csv)", "++ies_obs_en(" + name + "_oe.csv)",
          "++ies_use_mda(true)", "++ies_mda_init_fac(2.0)", "++ies_mda_dec_fac(1.0)",
          "++lambda_scale_fac(1.0)", "++ies_num_threads(1)" });
    auto model = [](Parameters& pars, Observations& obs)
    {
        obs.update_rec("O1", pars.get_rec("P1"));
    };
    auto stats = [](const Eigen::VectorXd& v, double& mean, double& var)
    {
        mean = v.mean();
        var = (v.array() - mean).square().sum() / double(v.size() - 1);
    };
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
        kt_load(p, name, frec);
        p.get_control_info_4_mod().noptmax = 2;
        p.check_inputs(frec);
        OutputFileWriter ofw(fm, p);
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::IES, frec);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        IesSolveProbe ies(p, fm, ofw, &pfm, &rm);
        where = "initialize";
        ies.initialize();
        double m0, v0, m1 = 0.0, v1 = 0.0, m2, v2;
        stats(ies.pars().get_eigen_ptr()->col(0), m0, v0);
        where = "the two mda iterations";
        ies.iterate_2_solution();
        stats(ies.pars().get_eigen_ptr()->col(0), m2, v2);
        int n2 = ies.pars().shape().first;
        // the par ensemble after the first iteration, from the file the run saves
        int n1 = 0;
        {
            ifstream f(name + ".1.par.csv");
            string line;
            getline(f, line);
            vector<double> vals;
            while (getline(f, line))
            {
                size_t k = line.find(',');
                if (k == string::npos) continue;
                vals.push_back(stod(line.substr(k + 1)));
            }
            n1 = (int)vals.size();
            if (n1 > 1)
            {
                Eigen::VectorXd v = Eigen::Map<Eigen::VectorXd>(vals.data(), n1);
                stats(v, m1, v1);
            }
        }
        cout.rdbuf(old);
        stringstream ss;
        ss << "prior ensemble has mean 0 and variance 1 (got " << m0 << ", " << v0 << ")";
        CHK(abs(m0) < 1.0e-8 && abs(v0 - 1.0) < 1.0e-8, ss.str());
        CHK(n1 == nreal && n2 == nreal, "every realization is in the par ensemble after both iterations (" + to_string(n1) + ", " + to_string(n2) + ")");
        ss.str("");
        ss << "mda iteration 1 (alpha 2): the ensemble mean should be 1/3, got " << m1;
        CHK(abs(m1 - 1.0 / 3.0) < 0.015, ss.str());
        ss.str("");
        ss << "mda iteration 1 (alpha 2): the ensemble variance should be 2/3 = 0.6667 (noise of variance alpha * C_d in the residual), got "
           << v1 << "; noise of variance C_d gives 5/9 = 0.5556 (EnsembleMethodUtils.cpp:2252, the residual uses the unscaled base noise)";
        CHK(abs(v1 - 2.0 / 3.0) < 0.08, ss.str());
        ss.str("");
        ss << "mda after 2 iterations (alpha 2, 2): the ensemble mean should be the bayes posterior mean 0.5, got " << m2
           << " (variance " << v2 << ", should be 0.5); noise of variance C_d in the residual gives 33/69 = 0.4783";
        CHK(abs(m2 - 0.5) < 0.02, ss.str());
        // the same noise scaled by sqrt(alpha) but not redrawn gets the mean right and leaves the variance at 0.75
        ss.str("");
        ss << "mda after 2 iterations (alpha 2, 2): the ensemble variance should be the bayes posterior variance 0.5, got " << v2;
        CHK(abs(v2 - 0.5) < 0.05, ss.str());
    }
    catch (const exception& e)
    {
        cout.rdbuf(old);
        CHK(false, "mda noise scale: threw during " + where + ": " + e.what());
    }
    kt_cleanup_prefix(name);
}


// ---- ensemble class findings from the code review (rev_ens) ----------------------------
// each check states what the result should be, so it fails until the problem is fixed

// ies_save_rescov: the residual covariance has no division by the number of reals, and the
// shrinkage factor comes out thousands of times too small so the shrunk matrix is the same
// as the unshrunk one
static void test_rev_ens_rescov_scaling()
{
    cout << "[the residual covariance and its shrunk form (ies_save_rescov)]" << endl;
    string name = "selftest_rev_ens_rescov";
    kt_write_pst(name, { "p1 none relative 1.0 0.0 10.0 pg 1.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og", "o2 1.0 1.0 og", "o3 1.0 1.0 og" }, { "og" }, {});
    ofstream frec(name + ".rec");
    try
    {
        Pest p;
        kt_load(p, name, frec);
        std::mt19937 rgen(1);
        int n = 5;
        // every column has a mean of zero, so centring makes no difference
        Eigen::MatrixXd x(n, 3);
        x << -2.0, -2.0, -1.0,
             -1.0, -1.0, -2.0,
              0.0,  0.0,  1.0,
              1.0,  2.0,  0.0,
              2.0,  1.0,  2.0;
        ObservationEnsemble res(&p, &rgen, x, { "R0", "R1", "R2", "R3", "R4" }, { "O1", "O2", "O3" });
        pair<Covariance, Covariance> rc = res.get_empirical_cov_matrices(nullptr);
        Eigen::MatrixXd first = rc.first.e_ptr()->toDense(), second = rc.second.e_ptr()->toDense();
        double ss00 = x.col(0).squaredNorm();
        // the manual does not say n or n-1, so either is taken as right
        CHK((abs(first(0, 0) - ss00 / double(n - 1)) < 1.0e-10) || (abs(first(0, 0) - ss00 / double(n)) < 1.0e-10),
            "o1 residuals -2,-1,0,1,2 should give a variance of " + to_string(ss00 / double(n - 1)) + " (n-1) or " +
            to_string(ss00 / double(n)) + " (n), got " + to_string(first(0, 0)) + " (Ensemble.cpp:518)");
        // the schafer-strimmer shrinkage factor, worked out here from the same residuals
        double num = 0.0, den = 0.0;
        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
            {
                if (i == j) continue;
                Eigen::VectorXd w = x.col(i).cwiseProduct(x.col(j));
                double sij = w.sum() / double(n - 1);
                num += (double(n) / pow(double(n - 1), 3)) * (w.array() - w.mean()).square().sum();
                den += sij * sij;
            }
        double lam = min(1.0, max(0.0, num / den));
        double ratio = second(0, 1) / first(0, 1);
        CHK(abs(ratio - (1.0 - lam)) < 1.0e-6,
            "shrunk / unshrunk for the o1,o2 term should be 1 - shrinkage = " + to_string(1.0 - lam) +
            " (shrinkage " + to_string(lam) + "), got " + to_string(ratio) + " (Ensemble.cpp:521-547)");
    }
    catch (exception& e) { CHK(false, string("rescov check threw: ") + e.what()); }
    frec.close();
    kt_cleanup(name);
}

// the value of fixed par pf for realization r0 in a par ensemble file
static double rev_ens_read_fixed(const string& fname, const string& pname, const string& rname)
{
    vector<string> rows, cols;
    Eigen::MatrixXd m;
    pest_utils::read_binary(fname, rows, cols, m);
    int ir = -1, ic = -1;
    for (int i = 0; i < (int)rows.size(); i++)
        if (pest_utils::upper_cp(rows[i]) == rname) ir = i;
    for (int i = 0; i < (int)cols.size(); i++)
        if (pest_utils::upper_cp(cols[i]) == pname) ic = i;
    if ((ir < 0) || (ic < 0))
        throw runtime_error("could not find " + pname + "," + rname + " in " + fname);
    return m(ir, ic);
}

// the unordered binary and dense par ensemble writers save a realization's fixed par value
// with scale and offset applied, the ordered writers save the control file value
static void test_rev_ens_unordered_fixed_scale()
{
    cout << "[fixed par values in the unordered binary and dense par ensemble files]" << endl;
    string name = "selftest_rev_ens_unordfix";
    kt_write_pst(name, { "p1 none relative 1.0 0.0 10.0 pg 1.0 0.0 1",
                         "pf fixed relative 3.0 0.0 10.0 pg 2.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og" }, { "og" }, {});
    {
        ofstream f(name + ".csv");
        f << "real_name,p1,pf" << endl << "r0,1.5,4.0" << endl << "r1,2.0,5.0" << endl;
    }
    ofstream frec(name + ".rec");
    try
    {
        Pest p;
        kt_load(p, name, frec);
        std::mt19937 rgen(5);
        ParameterEnsemble pe(&p, &rgen);
        pe.from_csv(name + ".csv");
        string r0 = pest_utils::upper_cp(pe.get_real_names()[0]);
        double v;
        pe.to_binary_ordered(name + "_ord.jcb");
        v = rev_ens_read_fixed(name + "_ord.jcb", "PF", r0);
        CHK(abs(v - 4.0) < 1.0e-9, "ordered binary: pf for r0 is the csv value 4, got " + to_string(v));
        pe.to_dense_ordered(name + "_ord.bin");
        v = rev_ens_read_fixed(name + "_ord.bin", "PF", r0);
        CHK(abs(v - 4.0) < 1.0e-9, "ordered dense: pf for r0 is the csv value 4, got " + to_string(v));
        pe.to_binary_unordered(name + "_unord.jcb");
        v = rev_ens_read_fixed(name + "_unord.jcb", "PF", r0);
        CHK(abs(v - 4.0) < 1.0e-9, "unordered binary: pf for r0 should be the csv value 4, got " + to_string(v) +
            " (Ensemble.cpp:3694)");
        pe.to_dense_unordered(name + "_unord.bin");
        v = rev_ens_read_fixed(name + "_unord.bin", "PF", r0);
        CHK(abs(v - 4.0) < 1.0e-9, "unordered dense: pf for r0 should be the csv value 4, got " + to_string(v) +
            " (Ensemble.cpp:4177)");
    }
    catch (exception& e) { CHK(false, string("unordered fixed par check threw: ") + e.what()); }
    frec.close();
    kt_cleanup_prefix(name);
}

// the change limit enforcement reports a shrink ratio of 0 for every realization, because
// the bounds part returns an empty map (enforce_tied_bounds is false by default) and the
// lookup makes a 0 for each name
static void test_rev_ens_chglim_norm_map()
{
    cout << "[the shrink ratio reported by the change limit enforcement]" << endl;
    string name = "selftest_rev_ens_chgnorm";
    kt_write_pst(name, { "p1 none factor 1.0 0.1 10.0 pg 1.0 0.0 1",
                         "pf fixed factor 2.0 -1.0 3.0 pg 1.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og" }, { "og" }, {});
    ofstream flog(name + "_perf.log");
    PerformanceLog pfm(flog);
    ofstream frec(name + ".rec");
    try
    {
        Pest p;
        kt_load(p, name, frec);
        std::mt19937 rgen(3);
        vector<string> rnames{ "R0" }, vnames{ "P1" };
        Eigen::MatrixXd up(1, 1), last(1, 1);
        up << 1.5;
        last << 1.0;
        ParameterEnsemble pe(&p, &rgen, up, rnames, vnames);
        ParameterEnsemble other(&p, &rgen, last, rnames, vnames);
        map<string, double> norm_map = pe.enforce_change_limits_and_bounds(&pfm, other);
        CHK(abs((*pe.get_eigen_ptr())(0, 0) - 1.5) < 1.0e-12, "a 1.0 -> 1.5 move of p1 is inside the change limit and the bounds, so it is kept");
        double r = (norm_map.find("R0") != norm_map.end()) ? norm_map["R0"] : -999.0;
        CHK(abs(r - 1.0) < 1.0e-12, "nothing was shrunk, so the ratio for r0 should be 1, got " + to_string(r) +
            " (Ensemble.cpp:3357)");
    }
    catch (exception& e) { CHK(false, string("change limit ratio check threw: ") + e.what()); }
    frec.close();
    flog.close();
    kt_cleanup(name);
}

// fill_moment_maps divides by n for the standard deviation, get_diagonal_cov_matrix by n-1
static void test_rev_ens_moment_std()
{
    cout << "[the standard deviation from fill_moment_maps]" << endl;
    string name = "selftest_rev_ens_momstd";
    kt_write_pst(name, { "p1 none relative 10.0 0.0 20.0 pg 1.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og" }, { "og" }, {});
    ofstream frec(name + ".rec");
    try
    {
        Pest p;
        kt_load(p, name, frec);
        std::mt19937 rgen(1);
        Eigen::MatrixXd m(3, 1);
        m << 9.0, 10.0, 11.0;
        ParameterEnsemble pe(&p, &rgen, m, { "R0", "R1", "R2" }, { "P1" });
        map<string, double> mean_map, std_map;
        pe.fill_moment_maps(mean_map, std_map);
        CHK(abs(mean_map["P1"] - 10.0) < 1.0e-12, "values 9, 10, 11 have a mean of 10");
        double var = pe.get_diagonal_cov_matrix().e_ptr()->coeff(0, 0);
        CHK(abs(std_map["P1"] - sqrt(var)) < 1.0e-10,
            "values 9, 10, 11: the std should be 1 (n-1), the same as sqrt of get_diagonal_cov_matrix (" +
            to_string(sqrt(var)) + "), got " + to_string(std_map["P1"]) + " (Ensemble.cpp:735)");
    }
    catch (exception& e) { CHK(false, string("moment std check threw: ") + e.what()); }
    frec.close();
    kt_cleanup(name);
}

// the autoadaloc csv (ies_verbose_level > 1) has n-1 background correlation columns that are
// never filled in.  the manual says they are the correlations with the obs ensemble
// circularly shifted 1 to n-1 places
static void test_rev_ens_autoadaloc_bg_columns()
{
    cout << "[the background correlation columns of the autoadaloc csv]" << endl;
    string name = "selftest_rev_ens_aal";
    kt_write_pst(name, { "p1 none relative 1.0 -10.0 10.0 pg 1.0 0.0 1",
                         "p2 none relative 1.0 -10.0 10.0 pg 1.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og", "o2 1.0 1.0 og" }, { "og" }, {},
                 { "++ies_autoadaloc(true)", "++ies_verbose_level(2)" });
    ofstream flog(name + "_perf.log");
    PerformanceLog pfm(flog);
    ofstream frec(name + ".rec");
    try
    {
        Pest p;
        kt_load(p, name, frec);
        std::mt19937 rgen(1);
        int n = 6;
        Eigen::MatrixXd pm(n, 2), om(n, 2);
        pm << 1.0, 0.3,
              2.0, -1.2,
              3.5, 0.8,
              4.0, 2.1,
              5.5, -0.4,
              7.0, 1.0;
        // o1 follows p1 closely so at least one entry is kept
        om << 1.1, 2.0,
              2.3, 0.5,
              3.2, -1.0,
              4.4, 0.7,
              5.1, 1.9,
              7.2, -0.6;
        vector<string> rnames{ "R0", "R1", "R2", "R3", "R4", "R5" }, pnames{ "P1", "P2" }, onames{ "O1", "O2" };
        ParameterEnsemble pe(&p, &rgen, pm, rnames, pnames);
        ObservationEnsemble oe(&p, &rgen, om, rnames, onames);
        Localizer loc(&p);
        loc.initialize(&pfm, frec);
        loc.get_localanalysis_case_map(1, onames, pnames, oe, pe, &pfm, frec);
        // the reference background correlations of p1 with o1
        Eigen::VectorXd pa = pm.col(0).array() - pm.col(0).mean(), oa = om.col(0).array() - om.col(0).mean();
        double sp = sqrt(pa.squaredNorm() / double(n - 1)), so = sqrt(oa.squaredNorm() / double(n - 1));
        vector<double> ref;
        for (int k = 1; k < n; k++)
        {
            double s = 0.0;
            for (int i = 0; i < n; i++)
                s += pa[i] * oa[(i + k) % n];
            ref.push_back(s / (double(n - 1) * sp * so));
        }
        sort(ref.begin(), ref.end());
        ifstream f(name + ".1.autoadaloc.csv");
        CHK(f.good(), "the autoadaloc csv was written");
        string line;
        vector<double> got;
        bool found = false, parsed = true;
        string raw;
        while (getline(f, line))
        {
            vector<string> t;
            pest_utils::tokenize(line, t, ",", false);
            if ((t.size() < 7) || (pest_utils::upper_cp(t[0]) != "O1") || (pest_utils::upper_cp(t[1]) != "P1"))
                continue;
            found = true;
            for (size_t i = 7; i < t.size(); i++)
            {
                raw += " " + t[i];
                try { got.push_back(stod(t[i])); }
                catch (...) { parsed = false; }
            }
        }
        f.close();
        CHK(found && ((int)got.size() == n - 1) && parsed, "the o1,p1 row has " + to_string(n - 1) + " background columns, got " + to_string(got.size()));
        bool in_range = parsed && ((int)got.size() == n - 1);
        for (auto& g : got)
            if (!(isfinite(g) && (abs(g) <= 1.0 + 1.0e-8))) in_range = false;
        CHK(in_range, "background correlations should all be between -1 and 1, the file has:" + raw + " (Localizer.cpp:1048,1167)");
        sort(got.begin(), got.end());
        bool same = ((int)got.size() == n - 1);
        string refs;
        for (int i = 0; i < n - 1; i++)
        {
            refs += " " + to_string(ref[i]);
            if (same && !(abs(got[i] - ref[i]) < 1.0e-4)) same = false;
        }
        CHK(same, "background correlations of p1 with o1 shifted 1 to 5 places should be (sorted)" + refs +
            ", the file has:" + raw + " (Localizer.cpp:1048,1167)");
    }
    catch (exception& e) { CHK(false, string("autoadaloc csv check threw: ") + e.what()); }
    frec.close();
    flog.close();
    kt_cleanup_prefix(name);
}

// append_other_rows checks the other ensemble has the same column names as a set, then
// copies its rows by position
static void test_rev_ens_append_rows_col_order()
{
    cout << "[append_other_rows with the other ensemble's columns in another order]" << endl;
    string name = "selftest_rev_ens_append";
    kt_write_pst(name, { "p1 none relative 1.0 0.0 10.0 pg 1.0 0.0 1",
                         "p2 none relative 1.0 0.0 10.0 pg 1.0 0.0 1" },
                 {}, { "o1 1.0 1.0 og" }, { "og" }, {});
    ofstream frec(name + ".rec");
    try
    {
        Pest p;
        kt_load(p, name, frec);
        std::mt19937 rgen(1);
        Eigen::MatrixXd a(1, 2), b(1, 2);
        a << 1.0, 2.0;   // p1 = 1, p2 = 2
        b << 5.0, 7.0;   // p2 = 5, p1 = 7
        ParameterEnsemble pa(&p, &rgen, a, { "R0" }, { "P1", "P2" });
        ParameterEnsemble pb(&p, &rgen, b, { "R1" }, { "P2", "P1" });
        bool threw = false;
        try { pa.append_other_rows(pb); }
        catch (exception&) { threw = true; }
        // refusing the mixed order would be fine too, a silent swap is not
        if (!threw)
        {
            Eigen::MatrixXd m = pa.get_eigen(vector<string>{ "R1" }, vector<string>{ "P1", "P2" });
            CHK((abs(m(0, 0) - 7.0) < 1.0e-12) && (abs(m(0, 1) - 5.0) < 1.0e-12),
                "appended r1 has p1 = 7 and p2 = 5, got p1 = " + to_string(m(0, 0)) + ", p2 = " + to_string(m(0, 1)) +
                " (Ensemble.cpp:1781)");
        }
        else
            CHK(true, "append_other_rows refuses columns in another order");
    }
    catch (exception& e) { CHK(false, string("append column order check threw: ") + e.what()); }
    frec.close();
    kt_cleanup(name);
}

// ---- sqp problems from the code review -------------------------------------------------
// each of these checks the textbook (nocedal and wright) behaviour and fails on the code
// as it stands.  the kkt solvers, the trust region solvers and the bfgs update are private,
// so more tags for the SqpPrivate trick above
struct SqpDvNames { typedef vector<string> SeqQuadProgram::* type; friend type sqp_private(SqpDvNames); };
struct SqpIter { typedef int SeqQuadProgram::* type; friend type sqp_private(SqpIter); };
struct SqpStepK { typedef Eigen::VectorXd SeqQuadProgram::* type; friend type sqp_private(SqpStepK); };
struct SqpSearchDEn { typedef map<string, Eigen::VectorXd> SeqQuadProgram::* type; friend type sqp_private(SqpSearchDEn); };
struct SqpCnamesEn { typedef map<string, vector<string>> SeqQuadProgram::* type; friend type sqp_private(SqpCnamesEn); };
struct SqpCurDv { typedef Parameters SeqQuadProgram::* type; friend type sqp_private(SqpCurDv); };
struct SqpPrevDv { typedef Parameters SeqQuadProgram::* type; friend type sqp_private(SqpPrevDv); };
struct SqpGoodSearch { typedef bool SeqQuadProgram::* type; friend type sqp_private(SqpGoodSearch); };
struct SqpKktNull { typedef pair<Eigen::VectorXd, Eigen::VectorXd> (SeqQuadProgram::* type)(const Eigen::MatrixXd&, Eigen::MatrixXd&, Eigen::VectorXd&, Eigen::VectorXd&, vector<string>*); friend type sqp_private(SqpKktNull); };
struct SqpKktDirect { typedef pair<Eigen::VectorXd, Eigen::VectorXd> (SeqQuadProgram::* type)(const Eigen::MatrixXd&, Eigen::MatrixXd&, Eigen::VectorXd&, Eigen::VectorXd&, vector<string>*); friend type sqp_private(SqpKktDirect); };
struct SqpDogleg { typedef Eigen::VectorXd (SeqQuadProgram::* type)(const Eigen::MatrixXd&, const Eigen::VectorXd&, double); friend type sqp_private(SqpDogleg); };
struct SqpConTr { typedef Eigen::VectorXd (SeqQuadProgram::* type)(const Eigen::MatrixXd&, const Eigen::VectorXd&, const Eigen::MatrixXd&, double); friend type sqp_private(SqpConTr); };
template struct SqpPrivate<SqpDvNames, &SeqQuadProgram::dv_names>;
template struct SqpPrivate<SqpIter, &SeqQuadProgram::iter>;
template struct SqpPrivate<SqpStepK, &SeqQuadProgram::step_k>;
template struct SqpPrivate<SqpSearchDEn, &SeqQuadProgram::search_d_en>;
template struct SqpPrivate<SqpCnamesEn, &SeqQuadProgram::cnames_en>;
template struct SqpPrivate<SqpCurDv, &SeqQuadProgram::current_ctl_dv_values>;
template struct SqpPrivate<SqpPrevDv, &SeqQuadProgram::prev_ctl_dv_values>;
template struct SqpPrivate<SqpGoodSearch, &SeqQuadProgram::is_good_search>;
template struct SqpPrivate<SqpKktNull, &SeqQuadProgram::_kkt_null_space>;
template struct SqpPrivate<SqpKktDirect, &SeqQuadProgram::_kkt_direct>;
template struct SqpPrivate<SqpDogleg, &SeqQuadProgram::solve_trust_region_subproblem_dogleg>;
template struct SqpPrivate<SqpConTr, &SeqQuadProgram::solve_constrained_trust_region_step>;

static string rev_vec(const Eigen::VectorXd& v)
{
    stringstream ss;
    ss << "(" << setprecision(8);
    for (int i = 0; i < v.size(); i++)
        ss << (i ? ", " : "") << v[i];
    ss << ")";
    return ss.str();
}

// an sqp object that has not been initialized, with ndv dec vars x1..xn and an identity
// hessian, for calling the private solvers on small hand-made matrices.  no runs are made
struct RevSqpUnit
{
    string name;
    ofstream flog;
    PerformanceLog pfm;
    FileManager fm;
    Pest p;
    unique_ptr<OutputFileWriter> ofw;
    unique_ptr<SeqQuadProgram> sqp;
    RevSqpUnit(const string& _name, int ndv) : name(_name), flog(_name + "_perf.log"), pfm(flog), fm(_name)
    {
        vector<string> par_lines, dvn;
        for (int i = 0; i < ndv; i++)
        {
            par_lines.push_back("x" + to_string(i + 1) + " none relative 1.0 -10.0 10.0 pg 1.0 0.0 1");
            dvn.push_back("X" + to_string(i + 1));
        }
        kt_write_pst(name, par_lines, {}, { "o1 0.0 0.0 obgnme" }, { "obgnme" }, {});
        ofstream& frec = fm.open_ofile_ext("rec");
        kt_load(p, name, frec);
        ofw.reset(new OutputFileWriter(fm, p));
        sqp.reset(new SeqQuadProgram(p, fm, *ofw, &pfm, nullptr));
        (*sqp).*sqp_private(SqpDvNames()) = dvn;
        (*sqp).*sqp_private(SqpIter()) = 5;
        set_hessian(Eigen::MatrixXd::Identity(ndv, ndv));
    }
    void set_hessian(const Eigen::MatrixXd& h)
    {
        (*sqp).*sqp_private(SqpHessian()) = Covariance((*sqp).*sqp_private(SqpDvNames()), h.sparseView());
    }
    Eigen::MatrixXd get_hessian()
    {
        return ((*sqp).*sqp_private(SqpHessian())).e_ptr()->toDense();
    }
    pair<Eigen::VectorXd, Eigen::VectorXd> kkt(bool null_space, const Eigen::MatrixXd& G, Eigen::MatrixXd A, Eigen::VectorXd c, Eigen::VectorXd g)
    {
        vector<string> cn;
        for (int i = 0; i < A.rows(); i++)
            cn.push_back("C" + to_string(i + 1));
        if (null_space)
            return ((*sqp).*sqp_private(SqpKktNull()))(G, A, c, g, &cn);
        return ((*sqp).*sqp_private(SqpKktDirect()))(G, A, c, g, &cn);
    }
};

// runs fn with cout captured, and hands back what it threw (empty for nothing)
static string rev_guard(const string& name, std::function<void()> fn)
{
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    string err;
    try { fn(); }
    catch (const exception& e) { err = string("threw: ") + e.what(); }
    catch (...) { err = "threw something that is not a std::exception"; }
    cout.rdbuf(old);
    kt_cleanup_prefix(name);
    return err;
}

// a whole sqp run with the model in the test: obj is the objective obs, o2 is a constraint
// obs the model should keep far from its limit of 1000 unless the test wants it active
struct RevSqpRun
{
    bool ran = false;
    string err, rec;
    int n_iter = 0;
    Eigen::MatrixXd hess;
    Eigen::VectorXd step_k, sd_base, x_cur, x_prev;
    vector<string> cn_base;
    bool good_search = false;
};

static RevSqpRun rev_sqp_run(const string& name, const vector<string>& par_lines, const vector<string>& pi_lines,
    const vector<string>& extra_groups, vector<string> opts, std::function<void(Parameters&, Observations&)> model, int niter,
    const string& obj_name = "obj", bool cleanup = true)
{
    RevSqpRun r;
    vector<string> groups = { "obgnme", "l_c" };
    groups.insert(groups.end(), extra_groups.begin(), extra_groups.end());
    opts.push_back("++opt_obj_func(" + obj_name + ")");
    bool has_num_reals = false;
    for (auto& o : opts)
        if (o.find("sqp_num_reals") != string::npos)
            has_num_reals = true;
    if (!has_num_reals)
        opts.push_back("++sqp_num_reals(10)");
    opts.push_back("++random_seed(42)");
    kt_write_pst(name, par_lines, {}, { "obj 0.0 0.0 obgnme", "o2 1000.0 1.0 l_c" }, groups, pi_lines, opts);
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    try
    {
        ofstream flog(name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(name);
        ofstream& frec = fm.open_ofile_ext("rec");
        Pest p;
        kt_load(p, name, frec);
        p.get_control_info_4_mod().noptmax = niter;
        p.check_inputs(frec);
        OutputFileWriter ofw(fm, p);
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::SQP, frec);
        InProcessRunManager rm(name + ".rns", model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        SeqQuadProgram sqp(p, fm, ofw, &pfm, &rm);
        sqp.initialize();
        for (int i = 0; i < niter; i++)
        {
            bool accept = false;
            bool keep_going = sqp.solve_iteration(accept);
            r.n_iter++;
            if (!keep_going)
                break;
        }
        vector<string> dvn = sqp.*sqp_private(SqpDvNames());
        r.hess = (sqp.*sqp_private(SqpHessian())).e_ptr()->toDense();
        r.step_k = sqp.*sqp_private(SqpStepK());
        r.x_cur = (sqp.*sqp_private(SqpCurDv())).get_data_eigen_vec(dvn);
        r.x_prev = (sqp.*sqp_private(SqpPrevDv())).get_data_eigen_vec(dvn);
        r.good_search = sqp.*sqp_private(SqpGoodSearch());
        auto& sd = sqp.*sqp_private(SqpSearchDEn());
        if (sd.find(BASE_REAL_NAME) != sd.end())
            r.sd_base = sd.at(BASE_REAL_NAME);
        auto& cn = sqp.*sqp_private(SqpCnamesEn());
        if (cn.find(BASE_REAL_NAME) != cn.end())
            r.cn_base = cn.at(BASE_REAL_NAME);
        r.ran = true;
    }
    catch (const exception& e)
    {
        r.err = e.what();
    }
    cout.rdbuf(old);
    {
        ifstream fin(name + ".rec");
        stringstream ss;
        ss << fin.rdbuf();
        r.rec = ss.str();
    }
    if (!r.ran)
    {
        istringstream in(r.rec);
        string ln;
        while (getline(in, ln))
            if (ln.find("rror") != string::npos)
                r.err += " | " + ln;
    }
    //a test that wants to look at the files the run wrote does its own clean up
    if (cleanup)
        kt_cleanup_prefix(name);
    return r;
}

// reads a par or obs ensemble file sqp wrote, whatever the extension, and hands back the
// values with the rows and columns in the order asked for
template <typename EnsembleType>
static Eigen::MatrixXd sqp_fmt_read(Pest& p, const string& fname, vector<string>& real_names, vector<string>& var_names)
{
    if (fname.substr(fname.size() - 3) != "csv")
    {
        std::mt19937 rgen(5);
        EnsembleType en(&p, &rgen);
        en.from_binary(fname);
        if (real_names.size() == 0)
            real_names = en.get_real_names();
        if (var_names.size() == 0)
            var_names = en.get_var_names();
        return en.get_eigen(real_names, var_names);
    }
    //the csv is read as plain text, one realization per row.  ObservationEnsemble::from_csv
    //only fills the non-zero weighted obs, and the objective obs here has zero weight
    ifstream f(fname);
    string line, tok;
    vector<string> rn, vn;
    vector<vector<double>> rows;
    getline(f, line);
    {
        stringstream ls(line);
        getline(ls, tok, ',');
        while (getline(ls, tok, ','))
            vn.push_back(pest_utils::upper_cp(pest_utils::strip_cp(tok)));
    }
    while (getline(f, line))
    {
        if (pest_utils::strip_cp(line).size() == 0)
            continue;
        stringstream ls(line);
        getline(ls, tok, ',');
        rn.push_back(pest_utils::upper_cp(pest_utils::strip_cp(tok)));
        vector<double> vals;
        while (getline(ls, tok, ','))
            vals.push_back(stod(tok));
        if (vals.size() != vn.size())
            throw runtime_error("sqp_fmt_read: row '" + rn.back() + "' of " + fname + " has " + to_string(vals.size())
                + " values, the header has " + to_string(vn.size()));
        rows.push_back(vals);
    }
    if (real_names.size() == 0)
        real_names = rn;
    if (var_names.size() == 0)
        var_names = vn;
    Eigen::MatrixXd m(real_names.size(), var_names.size());
    for (int i = 0; i < real_names.size(); i++)
    {
        auto ir = find(rn.begin(), rn.end(), real_names[i]);
        if (ir == rn.end())
            throw runtime_error("sqp_fmt_read: realization '" + real_names[i] + "' not in " + fname);
        for (int j = 0; j < var_names.size(); j++)
        {
            auto jv = find(vn.begin(), vn.end(), var_names[j]);
            if (jv == vn.end())
                throw runtime_error("sqp_fmt_read: column '" + var_names[j] + "' not in " + fname);
            m(i, j) = rows[ir - rn.begin()][jv - vn.begin()];
        }
    }
    return m;
}

// the ensembles sqp writes follow save_dense and save_binary: dense (.bin) wins, then
// .jcb, then .csv.  the same run done each way should write the same set of files, each
// with the one extension asked for and the same values in it.  the .bin files should then
// work as the dv ensemble and the restart obs ensemble of a new run
static void test_sqp_ensemble_file_formats()
{
    cout << "[sqp ensemble files follow save_dense and save_binary]" << endl;
    auto model = [](Parameters& pars, Observations& obs)
    {
        double x1 = pars.get_rec("X1"), x2 = pars.get_rec("X2");
        obs.update_rec("OBJ", (x1 - 2.0) * (x1 - 2.0) + (x2 - 3.0) * (x2 - 3.0));
        obs.update_rec("O2", x1 + x2);
    };
    vector<string> par_lines = { "x1 none relative 5.0 0.0 10.0 pg 1.0 0.0 1", "x2 none relative 5.0 0.0 10.0 pg 1.0 0.0 1" };
    vector<string> stems = { ".0.par", ".0.obs", ".1.par", ".1.obs", ".1.dv_candidates", ".1.oe_candidates" };
    vector<string> exts = { ".csv", ".jcb", ".bin" };
    vector<string> tags = { "csv", "jcb", "bin", "both" };
    vector<vector<string>> tag_opts = { {}, { "++save_binary(true)" }, { "++save_dense(true)" },
        { "++save_binary(true)", "++save_dense(true)" } };
    vector<string> tag_ext = { ".csv", ".jcb", ".bin", ".bin" };
    string keep_dv = "selftest_sqp_fmtkeep_dv.bin", keep_oe = "selftest_sqp_fmtkeep_oe.bin";
    vector<string> dv_reals, dv_vars, oe_reals, oe_vars;
    Eigen::MatrixXd dv_csv, oe_csv, dv_jcb, oe_jcb;
    for (int ic = 0; ic < tags.size(); ic++)
    {
        string name = "selftest_sqp_fmt_" + tags[ic];
        string want = tag_ext[ic];
        RevSqpRun r = rev_sqp_run(name, par_lines, {}, {}, tag_opts[ic], model, 2, "obj", false);
        CHK(r.ran, "sqp run for the " + tags[ic] + " case should run, it threw: " + r.err);
        if (!r.ran)
        {
            kt_cleanup_prefix(name);
            continue;
        }
        bool all_there = true;
        for (auto& stem : stems)
            for (auto& ext : exts)
            {
                bool there = std::filesystem::exists(name + stem + ext);
                if (ext == want)
                {
                    CHK(there, tags[ic] + " case: " + name + stem + ext + " should have been written");
                    all_there = all_there && there;
                }
                else
                    CHK(!there, tags[ic] + " case: " + name + stem + ext + " should not have been written, only " + want);
            }
        if (all_there)
        {
            ofstream frec(name + "_read.rec");
            Pest p;
            kt_load(p, name, frec);
            Eigen::MatrixXd dv = sqp_fmt_read<ParameterEnsemble>(p, name + ".1.par" + want, dv_reals, dv_vars);
            Eigen::MatrixXd oe = sqp_fmt_read<ObservationEnsemble>(p, name + ".1.obs" + want, oe_reals, oe_vars);
            CHK((dv.rows() > 1) && (dv.cols() == 2), tags[ic] + " case: the iteration 1 dv ensemble should have 2 columns and more than 1 row, got "
                + to_string(dv.rows()) + " by " + to_string(dv.cols()));
            if (ic == 0)
            {
                dv_csv = dv;
                oe_csv = oe;
            }
            else if ((dv.rows() == dv_csv.rows()) && (oe.rows() == oe_csv.rows()) && (dv_csv.size() > 0))
            {
                //the csv is text, so it only agrees to the digits it was written with
                double d = (dv - dv_csv).cwiseAbs().maxCoeff();
                CHK(d < 1.0e-5, tags[ic] + " case: iteration 1 dv ensemble differs from the csv one by " + to_string(d));
                d = ((oe - oe_csv).cwiseAbs().array() / (1.0 + oe_csv.cwiseAbs().array())).maxCoeff();
                CHK(d < 1.0e-5, tags[ic] + " case: iteration 1 obs ensemble differs from the csv one by " + to_string(d) + " (relative)");
            }
            else
                CHK(false, tags[ic] + " case: iteration 1 ensembles are not the size of the csv ones");
            if (tags[ic] == "jcb")
            {
                dv_jcb = dv;
                oe_jcb = oe;
            }
            if ((tags[ic] == "bin") && (dv_jcb.rows() == dv.rows()) && (oe_jcb.rows() == oe.rows()))
            {
                //both binary, so these should be the same numbers
                CHK((dv - dv_jcb).cwiseAbs().maxCoeff() < 1.0e-12, "iteration 1 dv ensemble: the .bin and .jcb values should be the same");
                CHK((oe - oe_jcb).cwiseAbs().maxCoeff() < 1.0e-12, "iteration 1 obs ensemble: the .bin and .jcb values should be the same");
            }
            if (tags[ic] == "bin")
            {
                std::error_code ec;
                std::filesystem::copy_file(name + ".0.par.bin", keep_dv, std::filesystem::copy_options::overwrite_existing, ec);
                std::filesystem::copy_file(name + ".0.obs.bin", keep_oe, std::filesystem::copy_options::overwrite_existing, ec);
            }
        }
        kt_cleanup_prefix(name);
    }

    //a new run started from the two .bin files
    if (std::filesystem::exists(keep_dv) && std::filesystem::exists(keep_oe))
    {
        string name = "selftest_sqp_fmt_restart";
        //the files hold the 10 drawn realizations plus base.  sqp_num_reals is set to all 11
        //because sqp cuts the dv ensemble to sqp_num_reals but not the restart obs ensemble,
        //and then stops because the two don't line up
        RevSqpRun r = rev_sqp_run(name, par_lines, {}, {},
            { "++sqp_dv_en(" + keep_dv + ")", "++sqp_restart_obs_en(" + keep_oe + ")", "++sqp_num_reals(11)" }, model, 1, "obj", false);
        CHK(r.ran, "sqp run started from a .bin dv ensemble and a .bin restart obs ensemble should run, it threw: " + r.err);
        CHK(r.rec.find("loading dv ensemble from binary file") != string::npos, "the rec file should say the dv ensemble was loaded from a binary file");
        CHK(r.rec.find("loading restart obs ensemble from binary file") != string::npos, "the rec file should say the restart obs ensemble was loaded from a binary file");
        if (r.ran && std::filesystem::exists(name + ".0.par.csv"))
        {
            ofstream frec(name + "_read.rec");
            Pest p;
            kt_load(p, name, frec);
            vector<string> rn, vn;
            Eigen::MatrixXd dv_src = sqp_fmt_read<ParameterEnsemble>(p, keep_dv, rn, vn);
            Eigen::MatrixXd dv_new = sqp_fmt_read<ParameterEnsemble>(p, name + ".0.par.csv", rn, vn);
            double d = (dv_new - dv_src).cwiseAbs().maxCoeff();
            CHK(d < 1.0e-5, "the restarted run's initial dv ensemble should be the one in the .bin file, max difference " + to_string(d));
        }
        else
            CHK(false, "the restarted run should have written " + name + ".0.par.csv");
        kt_cleanup_prefix(name);
    }
    else
        CHK(false, "the save_dense run did not leave .0.par.bin and .0.obs.bin to restart from");
    kt_cleanup_prefix("selftest_sqp_fmtkeep");
}

// finding 1: a maximise run should step uphill.  the objective is the linear obs 2*x1, so
// the gradient is 2 whatever the ensemble looks like, and the search direction for the
// base realization has to be positive
static void test_rev_sqp_maximize_direction()
{
    cout << "[rev sqp 1: maximise should give an ascent search direction]" << endl;
    auto model = [](Parameters& pars, Observations& obs)
    {
        obs.update_rec("OBJ", 2.0 * pars.get_rec("X1"));
        obs.update_rec("O2", 0.0);
    };
    RevSqpRun r = rev_sqp_run("selftest_rev_sqp_max", { "x1 none relative 5.0 0.0 10.0 pg 1.0 0.0 1" }, {}, {},
        { "++opt_direction(max)" }, model, 1);
    CHK(r.ran, "maximise run of obj = 2*x1 should run, it threw: " + r.err);
    if (!r.ran)
        return;
    CHK(r.sd_base.size() == 1, "the base realization should have a search direction");
    if (r.sd_base.size() != 1)
        return;
    double p_dot_g = r.sd_base[0] * 2.0;
    stringstream ss;
    ss << "maximising obj = 2*x1 (gradient 2, hessian I): search direction for the base realization is " << r.sd_base[0]
       << ", p.g = " << p_dot_g << ", should be > 0 (uphill) (SQP.cpp:4930-4945)";
    CHK(p_dot_g > 0.0, ss.str());
    stringstream ss2;
    ss2 << "maximising obj = 2*x1 from x1 = 5 (bounds 0 to 10): x1 after one iteration is " << r.x_cur[0] << ", should not be below 5";
    CHK(r.x_cur[0] >= 5.0 - 1.0e-10, ss2.str());
}

// finding 2: two working constraints that are not at right angles, so A*Y is not symmetric.
// the range space step has to put every row on its constraint (|A p| = |c|, sign left to
// finding 3) and the multipliers have to satisfy A^T lm = g + G p
static void test_rev_sqp_null_space_two_constraints()
{
    cout << "[rev sqp 2: null space solve with two working constraints]" << endl;
    string name = "selftest_rev_sqp_ns2";
    Eigen::MatrixXd A(2, 3), G = Eigen::MatrixXd::Identity(3, 3);
    A << 1.0, 0.0, 0.0,
         0.6, 0.8, 0.0;
    Eigen::VectorXd c(2), g(3), p, lm;
    c << 1.0, 1.0;
    g << 1.0, 2.0, 0.0;
    string err = rev_guard(name, [&]()
    {
        RevSqpUnit u(name, 3);
        auto x = u.kkt(true, G, A, c, g);
        p = x.first;
        lm = x.second;
    });
    CHK(err.empty(), "_kkt_null_space with two working constraints should run, it " + err);
    if (!err.empty())
        return;
    Eigen::VectorXd Ap = A * p;
    CHK((Ap.cwiseAbs() - c.cwiseAbs()).norm() < 1.0e-8,
        "null space solve, A = [[1,0,0],[0.6,0.8,0]], c = (1,1): A p is " + rev_vec(Ap) +
        ", each row should be 1 in size (SQP.cpp:3528-3541, LDLT on A*Y which is not symmetric)");
    Eigen::VectorXd lhs = A.transpose() * lm, rhs = g + G * p;
    CHK(lm.size() == 2 && (lhs - rhs).norm() < 1.0e-8,
        "null space solve, same case: A^T lm is " + rev_vec(lhs) + " but g + G p is " + rev_vec(rhs) +
        " (lm = " + rev_vec(lm) + ") (SQP.cpp:3657-3667)");
}

// finding 3: constraints are held as c(x) >= 0 with A its gradient (calc_search_direction_vector
// flips less_than rows and their residuals), so the step has to satisfy A p = -c (n&w 18.9).
// c = -0.05 means the constraint is violated by 0.05 and the step should move 0.05 back in
static void test_rev_sqp_null_space_range_sign()
{
    cout << "[rev sqp 3: null space range step sign]" << endl;
    string name = "selftest_rev_sqp_nssign";
    Eigen::MatrixXd A(1, 2), G = Eigen::MatrixXd::Identity(2, 2);
    A << 1.0, 0.0;
    Eigen::VectorXd c(1), g(2), p_null, p_direct;
    c << -0.05;
    g << 0.95, 0.0;
    string err = rev_guard(name, [&]()
    {
        RevSqpUnit u(name, 2);
        p_null = u.kkt(true, G, A, c, g).first;
        p_direct = u.kkt(false, G, A, c, g).first;
    });
    CHK(err.empty(), "_kkt_null_space and _kkt_direct with one constraint should run, it " + err);
    if (!err.empty())
        return;
    stringstream ss;
    ss << setprecision(8) << "null space solve, A = [1 0], c = -0.05: A p is " << (A * p_null)[0]
       << ", should be -c = 0.05 (SQP.cpp:3534 solves (A Y) p_y = +c)";
    CHK(abs((A * p_null)[0] - 0.05) < 1.0e-8, ss.str());
    CHK((p_null - p_direct).norm() < 1.0e-8,
        "the null space and direct solves of the same problem should give the same step: null space " +
        rev_vec(p_null) + ", direct " + rev_vec(p_direct) + " (SQP.cpp:3534 vs 3729)");
}

// finding 4: with c(x) >= 0 the multipliers satisfy A^T lm = g + G p and are >= 0 when the
// constraint should stay (n&w 16.5, 18.9).  reduce_working_set drops the most negative one.
// here the objective pushes straight into the constraint, so lm is +1 and it should stay
static void test_rev_sqp_direct_multiplier_sign()
{
    cout << "[rev sqp 4: direct solve multiplier sign]" << endl;
    string name = "selftest_rev_sqp_dirlm";
    Eigen::MatrixXd A(1, 2), G = Eigen::MatrixXd::Identity(2, 2);
    A << 1.0, 0.0;
    Eigen::VectorXd c(1), g(2), lm_null, lm_direct, p_direct;
    c << 0.0;
    g << 1.0, 0.0;
    string err = rev_guard(name, [&]()
    {
        RevSqpUnit u(name, 2);
        lm_null = u.kkt(true, G, A, c, g).second;
        auto x = u.kkt(false, G, A, c, g);
        p_direct = x.first;
        lm_direct = x.second;
    });
    CHK(err.empty(), "_kkt_null_space and _kkt_direct with one constraint should run, it " + err);
    if (!err.empty())
        return;
    CHK(lm_direct.size() == 1 && abs(lm_direct[0] - 1.0) < 1.0e-8,
        "direct solve, G = I, A = [1 0], c = 0, g = (1,0): lm is " + rev_vec(lm_direct) +
        ", should be +1 so that A^T lm = g + G p (step " + rev_vec(p_direct) + ") (SQP.cpp:3721-3749)");
    CHK(lm_direct.size() == lm_null.size() && (lm_direct - lm_null).norm() < 1.0e-8,
        "the null space and direct solves of the same problem should give the same multipliers: null space " +
        rev_vec(lm_null) + ", direct " + rev_vec(lm_direct));
}

// finding 5: the first bfgs update scales the starting hessian.  for the hessian B (not its
// inverse) the factor is y.y / s.y (n&w 6.20 is s.y / y.y for the inverse).  s = (0.1,0),
// y = (10,0) says the curvature is 100, so the direction the update cannot see should get 100.
// (the reviewer's s = (0.01,0), y = (1,0) is skipped by the code as 's^T H s too small',
// because of the same wrong scale)
static void test_rev_sqp_bfgs_initial_scale()
{
    cout << "[rev sqp 5: bfgs first update scaling]" << endl;
    string name = "selftest_rev_sqp_bfgsscale";
    Eigen::MatrixXd B;
    bool updated = false;
    string err = rev_guard(name, [&]()
    {
        RevSqpUnit u(name, 2);
        Eigen::VectorXd s(2), y(2);
        s << 0.1, 0.0;
        y << 10.0, 0.0;
        updated = ((*u.sqp).*sqp_private(SqpBfgs()))(s, y, (*u.sqp).*sqp_private(SqpHessian()));
        B = u.get_hessian();
    });
    CHK(err.empty() && updated, "hessian_update_bfgs from identity with s = (0.1,0), y = (10,0) should update, it " +
        (err.empty() ? string("skipped the update") : err));
    if (!err.empty() || !updated)
        return;
    stringstream ss;
    ss << setprecision(8) << "bfgs from B = I with s = (0.1,0), y = (10,0): B diagonal is (" << B(0, 0) << ", " << B(1, 1)
       << "), should be (100, 100): the scale for B is y.y/s.y = 100, the code uses s.y/y.y = 0.01 (SQP.cpp:2484-2496)";
    CHK(abs(B(0, 0) - 100.0) < 1.0e-6 && abs(B(1, 1) - 100.0) < 1.0e-6, ss.str());
}

// finding 5, second part: powell damping (n&w procedure 18.2) applies when s.y < 0.2 sBs.
// B = 2I, s = (1,0), y = (0.1,0): s.y = 0.1 < 0.4, so y is replaced with r where s.r = 0.4,
// and the updated B has B s = r, so B(0,0) = 0.4
static void test_rev_sqp_bfgs_powell_damping()
{
    cout << "[rev sqp 5b: powell damping threshold]" << endl;
    string name = "selftest_rev_sqp_bfgsdamp";
    Eigen::MatrixXd B;
    bool updated = false;
    string err = rev_guard(name, [&]()
    {
        RevSqpUnit u(name, 2);
        u.set_hessian(2.0 * Eigen::MatrixXd::Identity(2, 2));
        Eigen::VectorXd s(2), y(2);
        s << 1.0, 0.0;
        y << 0.1, 0.0;
        updated = ((*u.sqp).*sqp_private(SqpBfgs()))(s, y, (*u.sqp).*sqp_private(SqpHessian()));
        B = u.get_hessian();
    });
    CHK(err.empty() && updated, "hessian_update_bfgs from 2I with s = (1,0), y = (0.1,0) should update, it " +
        (err.empty() ? string("skipped the update") : err));
    if (!err.empty() || !updated)
        return;
    stringstream ss;
    ss << setprecision(8) << "bfgs from B = 2I with s = (1,0), y = (0.1,0): s.y = 0.1 is below 0.2 sBs = 0.4 so the update should be damped to B(0,0) = 0.4, got "
       << B(0, 0) << " (SQP.cpp:2455 damps only when s.y <= 1e-5 |s||y|)";
    CHK(abs(B(0, 0) - 0.4) < 1.0e-8, ss.str());
}

// finding 6: the trust region step with a working constraint should stay on the constraint
static void test_rev_sqp_constrained_trust_region()
{
    cout << "[rev sqp 6: constrained trust region step]" << endl;
    string name = "selftest_rev_sqp_contr";
    Eigen::MatrixXd A(1, 2), B = Eigen::MatrixXd::Identity(2, 2);
    A << 1.0, 0.0;
    Eigen::VectorXd g(2), p;
    g << 1.0, 1.0;
    string err = rev_guard(name, [&]()
    {
        RevSqpUnit u(name, 2);
        p = ((*u.sqp).*sqp_private(SqpConTr()))(B, g, A, 10.0);
    });
    CHK(err.empty(), "solve_constrained_trust_region_step should run, it " + err);
    if (!err.empty())
        return;
    stringstream ss;
    ss << setprecision(8) << "trust region step with B = I, g = (1,1), A = [1 0], radius 10: step is " << rev_vec(p)
       << ", A p is " << (p.size() == 2 ? (A * p)[0] : std::numeric_limits<double>::quiet_NaN())
       << ", should be 0 with step (0,-1) (SQP.cpp:5564-5580, matrixZ() is not a null space basis)";
    CHK(p.size() == 2 && abs((A * p)[0]) < 1.0e-8 && abs(p[1] + 1.0) < 1.0e-8, ss.str());
}

// finding 7: dogleg (n&w 4.16).  the steepest descent minimiser is p_u = -(g.g / g.B.g) g =
// (-1.98,-1.98), which is outside radius 2, so the answer is the steepest descent direction
// cut at the radius
static void test_rev_sqp_dogleg_cauchy()
{
    cout << "[rev sqp 7: dogleg cauchy step]" << endl;
    string name = "selftest_rev_sqp_dogleg";
    Eigen::MatrixXd B = Eigen::MatrixXd::Zero(2, 2);
    B(0, 0) = 1.0;
    B(1, 1) = 0.01;
    Eigen::VectorXd g(2), p;
    g << 1.0, 1.0;
    string err = rev_guard(name, [&]()
    {
        RevSqpUnit u(name, 2);
        p = ((*u.sqp).*sqp_private(SqpDogleg()))(B, g, 2.0);
    });
    CHK(err.empty(), "solve_trust_region_subproblem_dogleg should run, it " + err);
    if (!err.empty())
        return;
    Eigen::VectorXd want(2);
    want << -sqrt(2.0), -sqrt(2.0);
    CHK(p.size() == 2 && (p - want).norm() < 1.0e-5,
        "dogleg with B = diag(1,0.01), g = (1,1), radius 2: step is " + rev_vec(p) + ", should be " + rev_vec(want) +
        " (SQP.cpp:4249-4258 uses |g|^3/(radius g.B.g) as the step length along -g)");
}

// finding 7, second part: the trust region search compares the actual drop in the objective
// with the predicted one.  with an observation objective both objective values are read from
// the same obs, so the ratio is always 0 and the radius shrinks on every accepted step
static void test_rev_sqp_trust_region_rho()
{
    cout << "[rev sqp 7b: trust region reduction ratio with an obs objective]" << endl;
    auto model = [](Parameters& pars, Observations& obs)
    {
        double x1 = pars.get_rec("X1"), x2 = pars.get_rec("X2");
        obs.update_rec("OBJ", (x1 - 3.0) * (x1 - 3.0) + (x2 - 4.0) * (x2 - 4.0));
        obs.update_rec("O2", 0.0);
    };
    RevSqpRun r = rev_sqp_run("selftest_rev_sqp_trrho", { "x1 none relative 8.0 0.0 10.0 pg 1.0 0.0 1",
        "x2 none relative 8.0 0.0 10.0 pg 1.0 0.0 1" }, {}, {}, { "++sqp_search_method(TR)" }, model, 1);
    CHK(r.ran, "trust region run should run, it threw: " + r.err);
    if (!r.ran)
        return;
    // the rho the run reported for its accepted step
    size_t pos = r.rec.find("rho=");
    CHK(pos != string::npos, "test setup: the trust region run should accept a step and report rho in the rec file");
    if (pos == string::npos)
        return;
    double rho = atof(r.rec.substr(pos + 4, 20).c_str());
    double f0 = 25.0 + 16.0;
    double f1 = (r.x_cur[0] - 3.0) * (r.x_cur[0] - 3.0) + (r.x_cur[1] - 4.0) * (r.x_cur[1] - 4.0);
    stringstream ss;
    ss << setprecision(8) << "trust region step took the objective from " << f0 << " to " << f1 << " (x = " << rev_vec(r.x_cur)
       << "), the reported reduction ratio rho is " << rho << ", should not be 0 when the objective changed (SQP.cpp:4200-4201)";
    CHK(abs(f0 - f1) < 1.0e-10 || rho != 0.0, ss.str());
}

// finding 8: the null space solve scales each constraint row to unit length, solves, then
// has to scale the multipliers back.  A = [2 0] is scaled by 0.5, the scaled multiplier is 2,
// and the multiplier of the real constraint is 2 * 0.5 = 1 (A^T lm = g)
static void test_rev_sqp_null_space_multiplier_scale()
{
    cout << "[rev sqp 8: null space multiplier un-scaling]" << endl;
    string name = "selftest_rev_sqp_nslm";
    Eigen::MatrixXd A(1, 2), G = Eigen::MatrixXd::Identity(2, 2);
    A << 2.0, 0.0;
    Eigen::VectorXd c(1), g(2), p, lm;
    c << 0.0;
    g << 2.0, 0.0;
    string err = rev_guard(name, [&]()
    {
        RevSqpUnit u(name, 2);
        auto x = u.kkt(true, G, A, c, g);
        p = x.first;
        lm = x.second;
    });
    CHK(err.empty(), "_kkt_null_space with one constraint should run, it " + err);
    if (!err.empty())
        return;
    CHK(lm.size() == 1 && abs(lm[0] - 1.0) < 1.0e-8,
        "null space solve, G = I, A = [2 0], c = 0, g = (2,0): lm is " + rev_vec(lm) + ", should be 1 so that A^T lm = g + G p = " +
        rev_vec(g + G * p) + " (SQP.cpp:3669-3670 divides by the row scale, should multiply)");
}

// finding 9: the step kept for the bfgs update should be the step that was taken.  the
// objective pulls x1 far past its upper bound of 2, so the winning candidate is clipped
static void test_rev_sqp_step_after_bounds()
{
    cout << "[rev sqp 9: bfgs step when the candidate is clipped to a bound]" << endl;
    auto model = [](Parameters& pars, Observations& obs)
    {
        double x1 = pars.get_rec("X1");
        obs.update_rec("OBJ", (x1 - 20.0) * (x1 - 20.0));
        obs.update_rec("O2", 0.0);
    };
    RevSqpRun r = rev_sqp_run("selftest_rev_sqp_stepk", { "x1 none relative 1.5 0.0 2.0 pg 1.0 0.0 1" }, {}, {},
        { "++opt_direction(min)" }, model, 1);
    CHK(r.ran, "the bounded 1 dec var run should run, it threw: " + r.err);
    if (!r.ran)
        return;
    stringstream s0;
    s0 << setprecision(8) << "test setup: the first step should be accepted and end on the upper bound of 2, x1 went from "
       << (r.x_prev.size() ? r.x_prev[0] : -999.0) << " to " << (r.x_cur.size() ? r.x_cur[0] : -999.0) << ", good search " << r.good_search
       << ", step_k size " << r.step_k.size();
    bool hit = r.good_search && r.step_k.size() == 1 && r.x_cur.size() == 1 && abs(r.x_cur[0] - 2.0) < 1.0e-10;
    CHK(hit, s0.str());
    if (!hit)
        return;
    double taken = r.x_cur[0] - r.x_prev[0];
    stringstream ss;
    ss << setprecision(8) << "x1 went from " << r.x_prev[0] << " to " << r.x_cur[0] << " (clipped at the bound), a step of " << taken
       << ", but the step kept for the bfgs update is " << r.step_k[0] << " (SQP.cpp:4458-4475 stores it before enforce_bounds, used at 5301)";
    CHK(abs(r.step_k[0] - taken) < 1.0e-8, ss.str());
}

// finding 10: sqp_reset_hessian_every(100) should reset the hessian on iteration 99, 199...
// and leave the bfgs update alone in between.  two iterations with and without it should
// end with the same hessian
static void test_rev_sqp_reset_hessian_every()
{
    cout << "[rev sqp 10: bfgs update with sqp_reset_hessian_every]" << endl;
    auto model = [](Parameters& pars, Observations& obs)
    {
        double x1 = pars.get_rec("X1"), x2 = pars.get_rec("X2");
        obs.update_rec("OBJ", (x1 - 3.0) * (x1 - 3.0) + 2.0 * (x2 - 4.0) * (x2 - 4.0) + x1 * x2);
        obs.update_rec("O2", 0.0);
    };
    vector<string> pars = { "x1 none relative 8.0 0.0 10.0 pg 1.0 0.0 1", "x2 none relative 8.0 0.0 10.0 pg 1.0 0.0 1" };
    RevSqpRun r0 = rev_sqp_run("selftest_rev_sqp_reset0", pars, {}, {}, {}, model, 2);
    RevSqpRun r1 = rev_sqp_run("selftest_rev_sqp_reset1", pars, {}, {}, { "++sqp_reset_hessian_every(100)" }, model, 2);
    CHK(r0.ran && r1.ran, "the two runs should run, they threw: '" + r0.err + "' and '" + r1.err + "'");
    if (!r0.ran || !r1.ran)
        return;
    Eigen::MatrixXd I = Eigen::MatrixXd::Identity(2, 2);
    stringstream s0;
    s0 << "test setup: without sqp_reset_hessian_every two iterations should move the hessian off identity, diagonal is "
       << rev_vec(r0.hess.diagonal());
    bool base_updated = r0.hess.rows() == 2 && !r0.hess.isApprox(I, 1.0e-10);
    CHK(base_updated, s0.str());
    if (!base_updated)
        return;
    bool said = r1.rec.find("starting BFGS hessian update") != string::npos;
    stringstream ss;
    ss << "with sqp_reset_hessian_every(100) two iterations should give the same hessian as without it (diagonal "
       << rev_vec(r0.hess.diagonal()) << "), got diagonal " << rev_vec(r1.hess.diagonal())
       << (said ? "" : "; the rec file never says 'starting BFGS hessian update'")
       << " (SQP.cpp:3055-3068, the update is the else of the reset test)";
    CHK(r1.hess.rows() == 2 && r1.hess.isApprox(r0.hess, 1.0e-10), ss.str());
}

// finding 11: a candidate is acceptable to the filter when no member dominates it (n&w
// definition 15.2).  the tolerance is meant to ask for a bit more than that.  it multiplies
// the objective, so for a negative objective it asks for less: a candidate that is worse
// than a member in the objective and no better in violation gets in
static void test_rev_sqp_filter_negative_objective()
{
    cout << "[rev sqp 11: filter margin with a negative objective]" << endl;
    Parameters p;
    Observations o;
    {
        // the same thing with a positive objective is turned down, as it should be
        SqpFilter f(true, 0.001, 0.001);
        f.accept(100.0, 0.0, 0.0, p, o, "a", 0, true);
        CHK(!f.accept(100.05, 0.0, 0.0, p, o, "b"), "minimise, filter holds (obj 100, viol 0): a candidate (100.05, 0) should be turned down");
    }
    {
        SqpFilter f(true, 0.001, 0.001);
        f.accept(-100.05, 0.0, 0.0, p, o, "a", 0, true);
        bool acc = f.accept(-100.0, 0.0, 0.0, p, o, "b");
        CHK(!acc, "minimise, filter holds (obj -100.05, viol 0): a candidate (-100, 0) is worse in the objective and no better in violation, it should be turned down, it was accepted (SQP.cpp:51-55, -100 * 1.001 = -100.1 beats -100.05)");
    }
    {
        SqpFilter f(false, 0.001, 0.001);
        f.accept(-100.0, 0.0, 0.0, p, o, "a", 0, true);
        bool acc = f.accept(-100.05, 0.0, 0.0, p, o, "b");
        CHK(!acc, "maximise, filter holds (obj -100, viol 0): a candidate (-100.05, 0) is worse in the objective and no better in violation, it should be turned down, it was accepted (SQP.cpp:51-55, -100.05 * 0.999 = -99.95 beats -100)");
    }
}

// finding 12: a prior information constraint that is in the working set should get a row in
// the constraint jacobian.  x1 + x2 <= 2 is exactly on its limit at the starting point (1,1)
// and the objective pushes into it, so it should be a working constraint for the base
static void test_rev_sqp_pi_constraint_in_working_set()
{
    cout << "[rev sqp 12: prior information constraint in the working set]" << endl;
    auto model = [](Parameters& pars, Observations& obs)
    {
        double x1 = pars.get_rec("X1"), x2 = pars.get_rec("X2");
        obs.update_rec("OBJ", (x1 - 3.0) * (x1 - 3.0) + (x2 - 4.0) * (x2 - 4.0));
        obs.update_rec("O2", 0.0);
    };
    RevSqpRun r = rev_sqp_run("selftest_rev_sqp_pic", { "x1 none relative 1.0 0.0 10.0 pg 1.0 0.0 1",
        "x2 none relative 1.0 0.0 10.0 pg 1.0 0.0 1" }, { "pic 1.0 * x1 + 1.0 * x2 = 2.0 1.0 l_pi" }, { "l_pi" },
        { "++opt_direction(min)" }, model, 1);
    CHK(r.ran, "the run with a prior information constraint should run, it threw: " + r.err);
    if (!r.ran)
        return;
    bool listed = r.rec.find("PIC") != string::npos || r.rec.find("pic") != string::npos;
    CHK(listed, "test setup: the prior information constraint pic should be named in the rec file as a constraint");
    string got;
    for (auto& n : r.cn_base)
        got += " " + n;
    CHK(find(r.cn_base.begin(), r.cn_base.end(), "PIC") != r.cn_base.end(),
        "pic (x1 + x2 <= 2) is on its limit at the base point (1,1) so it should be in the base working set with a row in the constraint jacobian, the working set is:" +
        (got.empty() ? string(" (empty)") : got) + " (constraints.cpp:4426-4429, augment_constraint_mat_with_pi is empty)");
}

// ---- the localized multimodal solve: localization and multimodal working together ------
// the multimodal solve upgrades each realization from its local group of realizations, with
// the anomalies centred on that realization.  a localizer then limits which obs each par can
// see.  these check the two together against cases where the answer is known another way

// hands back one upgrade from the ies solver, with a thread count
struct MmLocProbe : public IesSolveProbe
{
    using IesSolveProbe::IesSolveProbe;
    bool loc_on() const { return use_localizer; }
    vector<string> par_names() const { return act_par_names; }
    vector<string> real_names() { return pe.get_real_names(); }
    Eigen::MatrixXd upgrade(double cur_lam, double mm_alpha, int nthreads)
    {
        ParameterEnsemble pe_upgrade(pe.get_pest_scenario_ptr(), &rand_gen,
            pe.get_eigen(vector<string>(), act_par_names, false), pe.get_real_names(), act_par_names);
        pe_upgrade.set_zeros();
        pe_upgrade.set_trans_status(pe.get_trans_status());
        ObservationEnsemble oe_upgrade(oe.get_pest_scenario_ptr(), &rand_gen,
            oe.get_eigen(vector<string>(), act_obs_names, false), oe.get_real_names(), act_obs_names);
        Eigen::MatrixXd Am;
        unordered_map<string, pair<vector<string>, vector<string>>> loc_map;
        if (use_localizer)
            loc_map = localizer.get_localanalysis_case_map(iter, act_obs_names, act_par_names, oe_upgrade, pe,
                performance_log, file_manager.rec_ofstream());
        else
            loc_map["all"] = make_pair(act_obs_names, act_par_names);
        EnsembleSolver es(performance_log, file_manager, pest_scenario, pe, oe_upgrade, oe_base, weights,
            localizer, parcov, Am, ph, use_localizer, iter, act_par_names, act_obs_names, get_reg_factor());
        if (mm_alpha > 0.0)
        {
            es.update_multimodal_components(mm_alpha);
            es.solve_multimodal(nthreads, cur_lam, true, pe_upgrade, loc_map, mm_alpha);
        }
        else
            es.solve(nthreads, cur_lam, true, pe_upgrade, loc_map);
        return *pe_upgrade.get_eigen_ptr();
    }
};

// the model the upgrade checks use: two pars, four obs, one of them not linear
static void mmloc_model(Parameters& pars, Observations& obs)
{
    double p1 = pars.get_rec("P1"), p2 = pars.get_rec("P2");
    obs.update_rec("O1", p1);
    obs.update_rec("O2", p2);
    obs.update_rec("O3", p1 + p2);
    obs.update_rec("O4", p1 * p2);
}

// what one upgrade case needs
struct MmLocCase
{
    string name;
    // weights of o1..o4
    vector<double> weights = { 1.0, 2.0, 0.5, 1.5 };
    // the localizer file, or empty for none
    string loc_file;
    string pe_file, oe_file;
    int nreal = 12;
    double alpha = 1.0;
    int nthreads = 1;
    vector<string> extra_opts;
};

struct MmLocResult
{
    string err;
    bool loc_on = false;
    vector<string> pnames, rnames;
    Eigen::MatrixXd u;
    // the upgrade of one par, by name
    Eigen::VectorXd col(const string& pname) const
    {
        for (int i = 0; i < (int)pnames.size(); i++)
            if (pnames[i] == pname)
                return u.col(i);
        return Eigen::VectorXd();
    }
};

static MmLocResult mmloc_upgrade(const MmLocCase& c)
{
    MmLocResult r;
    stringstream cap;
    streambuf* old = cout.rdbuf(cap.rdbuf());
    string where = "startup";
    try
    {
        vector<string> opts = { "++ies_num_reals(" + to_string(c.nreal) + ")", "++ies_include_base(false)",
            "++ies_par_en(" + c.pe_file + ")", "++ies_obs_en(" + c.oe_file + ")",
            "++ies_num_threads(" + to_string(c.nthreads) + ")" };
        if (!c.loc_file.empty())
            opts.push_back("++ies_localizer(" + c.loc_file + ")");
        opts.insert(opts.end(), c.extra_opts.begin(), c.extra_opts.end());
        vector<double> ovals = { 0.3, 0.6, 0.9, 0.2 };
        vector<string> obs_lines;
        for (int i = 0; i < 4; i++)
        {
            stringstream ss;
            ss << "o" << i + 1 << " " << ovals[i] << " " << c.weights[i] << " og";
            obs_lines.push_back(ss.str());
        }
        kt_write_pst(c.name, { "p1 none relative 0.5 0.0 1.0 pg 1.0 0.0 1",
                               "p2 none relative 0.5 0.0 1.0 pg 1.0 0.0 1" }, {}, obs_lines, { "og" }, {}, opts);
        ofstream flog(c.name + "_perf.log");
        PerformanceLog pfm(flog);
        FileManager fm(c.name);
        ofstream& frec = fm.open_ofile_ext("rec");
        Pest p;
        kt_load(p, c.name, frec);
        p.get_control_info_4_mod().noptmax = 1;
        p.check_inputs(frec);
        OutputFileWriter ofw(fm, p);
        p.get_pestpp_options_ptr()->apply_tool_defaults(PestppOptions::ToolType::IES, frec);
        InProcessRunManager rm(c.name + ".rns", mmloc_model);
        rm.initialize(p.get_base_par_tran_seq().ctl2model_cp(p.get_ctl_parameters()), p.get_ctl_observations());
        MmLocProbe ies(p, fm, ofw, &pfm, &rm);
        where = "initialize";
        ies.initialize();
        r.loc_on = ies.loc_on();
        r.pnames = ies.par_names();
        r.rnames = ies.real_names();
        where = "the upgrade";
        r.u = ies.upgrade(1.0, c.alpha, c.nthreads);
    }
    catch (const exception& e)
    {
        r.err = "threw during " + where + ": " + e.what();
    }
    catch (...)
    {
        r.err = "threw during " + where;
    }
    cout.rdbuf(old);
    return r;
}

// the par and obs+noise ensembles the upgrade checks start from.  clusters false: pars spread
// over 0.05 to 0.95.  clusters true: the first half of the realizations near (0.2, 0.25) and
// the second half near (0.8, 0.75), far apart next to their own spread.  keep limits the
// files to those realizations (all of them if empty)
static void mmloc_write_ensembles(const string& pe_file, const string& oe_file, int nreal, bool clusters,
    const vector<int>& keep = vector<int>())
{
    std::mt19937 g(11);
    std::uniform_real_distribution<double> ud(0.05, 0.95), us(-0.05, 0.05);
    std::normal_distribution<double> nd(0.0, 0.1);
    vector<double> ovals = { 0.3, 0.6, 0.9, 0.2 };
    set<int> skeep(keep.begin(), keep.end());
    ofstream fp(pe_file), fo(oe_file);
    fp << "real_name,p1,p2" << endl;
    fo << "real_name,o1,o2,o3,o4" << endl;
    fp << setprecision(17);
    fo << setprecision(17);
    for (int k = 0; k < nreal; k++)
    {
        // every draw is made for every realization, so a kept realization is the same
        // whichever others are kept
        double p1 = ud(g), p2 = ud(g), s1 = us(g), s2 = us(g);
        vector<double> noise;
        for (int i = 0; i < 4; i++)
            noise.push_back(nd(g));
        if (clusters)
        {
            p1 = (k < nreal / 2 ? 0.2 : 0.8) + s1;
            p2 = (k < nreal / 2 ? 0.25 : 0.75) + s2;
        }
        if ((!skeep.empty()) && (skeep.find(k) == skeep.end()))
            continue;
        fp << "r" << k << "," << p1 << "," << p2 << endl;
        fo << "r" << k;
        for (int i = 0; i < 4; i++)
            fo << "," << ovals[i] + noise[i];
        fo << endl;
    }
}

// a localizer file: rows are obs, columns are pars, in the order given
static void mmloc_write_loc(const string& fname, const vector<string>& pars, const vector<string>& obs,
    const map<pair<string, string>, double>& vals)
{
    ofstream f(fname);
    f << "obsnme";
    for (auto& p : pars) f << "," << p;
    f << endl;
    for (auto& o : obs)
    {
        f << o;
        for (auto& p : pars)
        {
            auto it = vals.find(make_pair(o, p));
            f << "," << (it == vals.end() ? 0.0 : it->second);
        }
        f << endl;
    }
}

static double mmloc_rel_diff(const Eigen::MatrixXd& a, const Eigen::MatrixXd& b)
{
    if ((a.rows() != b.rows()) || (a.cols() != b.cols()) || (a.size() == 0))
        return 1.0e30;
    double scale = max(b.cwiseAbs().maxCoeff(), 1.0e-300);
    return (a - b).cwiseAbs().maxCoeff() / scale;
}

// a block localizer: p1 sees o1 and o3 only, p2 sees o2 and o4 only.  each par's localized
// upgrade is then the non-localized upgrade from a control file where the obs it cannot see
// have zero weight.  the local group is the whole ensemble (alpha 1), so which realizations
// are in it does not depend on the weights
static void test_ies_mm_loc_block_matches_restricted_obs()
{
    cout << "[localized multimodal solve: a block localizer matches solving each block on its own]" << endl;
    string name = "selftest_mmloc_block";
    mmloc_write_ensembles(name + "_pe.csv", name + "_oe.csv", 12, false);
    mmloc_write_loc(name + "_loc.csv", { "p1", "p2" }, { "o1", "o2", "o3", "o4" },
        { { { "o1", "p1" }, 1.0 }, { { "o3", "p1" }, 1.0 }, { { "o2", "p2" }, 1.0 }, { { "o4", "p2" }, 1.0 } });
    for (double alpha : { 0.0, 1.0 })
    {
        string label = (alpha > 0.0) ? "multimodal (alpha 1.0)" : "standard";
        MmLocCase c;
        c.pe_file = name + "_pe.csv";
        c.oe_file = name + "_oe.csv";
        c.alpha = alpha;
        MmLocCase c_loc = c, c_p1 = c, c_p2 = c;
        c_loc.name = name + "_a";
        c_loc.loc_file = name + "_loc.csv";
        c_p1.name = name + "_b";
        c_p1.weights = { 1.0, 0.0, 0.5, 0.0 };
        c_p2.name = name + "_c";
        c_p2.weights = { 0.0, 2.0, 0.0, 1.5 };
        MmLocResult r_loc = mmloc_upgrade(c_loc), r_p1 = mmloc_upgrade(c_p1), r_p2 = mmloc_upgrade(c_p2);
        CHK(r_loc.err.empty() && r_p1.err.empty() && r_p2.err.empty(),
            label + ": the three solves run: " + r_loc.err + " " + r_p1.err + " " + r_p2.err);
        if (!(r_loc.err.empty() && r_p1.err.empty() && r_p2.err.empty()))
            continue;
        CHK(r_loc.loc_on && !r_p1.loc_on && !r_p2.loc_on, label + ": the localizer is in use in the first solve only");
        CHK(r_loc.u.allFinite() && r_loc.u.cwiseAbs().maxCoeff() > 0.0, label + ": the localized upgrade is finite and not zero");
        double d1 = mmloc_rel_diff(r_loc.col("P1"), r_p1.col("P1")), d2 = mmloc_rel_diff(r_loc.col("P2"), r_p2.col("P2"));
        stringstream ss;
        ss << label << ": p1 (sees o1, o3) should get the upgrade of a solve with only o1 and o3 weighted, relative difference " << d1;
        CHK(d1 < 1.0e-8, ss.str());
        ss.str("");
        ss << label << ": p2 (sees o2, o4) should get the upgrade of a solve with only o2 and o4 weighted, relative difference " << d2;
        CHK(d2 < 1.0e-8, ss.str());
        // and the block localizer is doing something: it is not the all-obs upgrade
        MmLocCase c_all = c;
        c_all.name = name + "_d";
        MmLocResult r_all = mmloc_upgrade(c_all);
        if (r_all.err.empty())
            CHK(mmloc_rel_diff(r_loc.u, r_all.u) > 1.0e-4, label + ": the block localizer changes the upgrade from the one with no localizer");
    }
    kt_cleanup_prefix(name);
}

// a par the localizer cuts off from every obs is not moved, and the par next to it gets the
// same upgrade as it does without the cut-off par's column being zero
static void test_ies_mm_loc_cut_off_par_unmoved()
{
    cout << "[localized multimodal solve: a par with no obs in the localizer does not move]" << endl;
    string name = "selftest_mmloc_cut";
    mmloc_write_ensembles(name + "_pe.csv", name + "_oe.csv", 12, false);
    map<pair<string, string>, double> ones, cut;
    for (string o : { "o1", "o2", "o3", "o4" })
    {
        ones[make_pair(o, string("p1"))] = 1.0;
        ones[make_pair(o, string("p2"))] = 1.0;
        cut[make_pair(o, string("p1"))] = 1.0;
    }
    mmloc_write_loc(name + "_ones.csv", { "p1", "p2" }, { "o1", "o2", "o3", "o4" }, ones);
    mmloc_write_loc(name + "_cut.csv", { "p1", "p2" }, { "o1", "o2", "o3", "o4" }, cut);
    for (double alpha : { 1.0, 0.5 })
    {
        stringstream lab;
        lab << "multimodal alpha " << alpha;
        MmLocCase c;
        c.pe_file = name + "_pe.csv";
        c.oe_file = name + "_oe.csv";
        c.alpha = alpha;
        MmLocCase c_ones = c, c_cut = c;
        c_ones.name = name + "_a";
        c_ones.loc_file = name + "_ones.csv";
        c_cut.name = name + "_b";
        c_cut.loc_file = name + "_cut.csv";
        MmLocResult r_ones = mmloc_upgrade(c_ones), r_cut = mmloc_upgrade(c_cut);
        CHK(r_ones.err.empty() && r_cut.err.empty(), lab.str() + ": both solves run: " + r_ones.err + " " + r_cut.err);
        if (!(r_ones.err.empty() && r_cut.err.empty()))
            continue;
        Eigen::VectorXd p2 = r_cut.col("P2");
        stringstream ss;
        ss << lab.str() << ": p2 has no obs in the localizer, its upgrade should be zero for every realization, largest is "
           << (p2.size() ? p2.cwiseAbs().maxCoeff() : -1.0);
        CHK((p2.size() == 12) && (p2.cwiseAbs().maxCoeff() == 0.0), ss.str());
        double d1 = mmloc_rel_diff(r_cut.col("P1"), r_ones.col("P1"));
        ss.str("");
        ss << lab.str() << ": p1 still sees every obs, so its upgrade is the one it gets with an all-ones localizer, relative difference " << d1;
        CHK(d1 < 1.0e-8, ss.str());
    }
    kt_cleanup_prefix(name);
}

// local groups and a localizer together.  12 realizations in two clusters of 6 that are far
// apart in par space, local groups picked by par distance only (ies_multimodal_phi_weight 0).
// a local group is the realization itself and its int(alpha * 12) nearest others, so with
// alpha 0.42 that is itself and 5 others: its own cluster.  so its localized upgrade from the
// whole ensemble should be the localized upgrade it gets from an ensemble that only has its
// cluster in it (alpha 1, itself and the 5 others)
static void test_ies_mm_loc_local_group_is_own_cluster()
{
    cout << "[localized multimodal solve: a realization is upgraded from its own cluster]" << endl;
    string name = "selftest_mmloc_clus";
    int nreal = 12;
    mmloc_write_loc(name + "_loc.csv", { "p1", "p2" }, { "o1", "o2", "o3", "o4" },
        { { { "o1", "p1" }, 1.0 }, { { "o3", "p1" }, 1.0 }, { { "o2", "p2" }, 1.0 }, { { "o4", "p2" }, 1.0 }, { { "o3", "p2" }, 1.0 } });
    mmloc_write_ensembles(name + "_pe.csv", name + "_oe.csv", nreal, true);
    vector<int> first, second;
    for (int k = 0; k < nreal; k++)
        (k < nreal / 2 ? first : second).push_back(k);
    mmloc_write_ensembles(name + "_pe1.csv", name + "_oe1.csv", nreal, true, first);
    mmloc_write_ensembles(name + "_pe2.csv", name + "_oe2.csv", nreal, true, second);
    for (int with_loc = 0; with_loc < 2; with_loc++)
    {
        string label = with_loc ? "with a localizer" : "without a localizer";
        MmLocCase c_all, c_1, c_2;
        c_all.name = name + "_a";
        c_all.pe_file = name + "_pe.csv";
        c_all.oe_file = name + "_oe.csv";
        c_all.alpha = 0.42;
        c_all.extra_opts = { "++ies_multimodal_phi_weight(0.0)" };
        c_1 = c_all;
        c_1.name = name + "_b";
        c_1.pe_file = name + "_pe1.csv";
        c_1.oe_file = name + "_oe1.csv";
        c_1.nreal = nreal / 2;
        c_1.alpha = 1.0;
        c_2 = c_1;
        c_2.name = name + "_c";
        c_2.pe_file = name + "_pe2.csv";
        c_2.oe_file = name + "_oe2.csv";
        if (with_loc)
        {
            c_all.loc_file = name + "_loc.csv";
            c_1.loc_file = name + "_loc.csv";
            c_2.loc_file = name + "_loc.csv";
        }
        MmLocResult r_all = mmloc_upgrade(c_all), r_1 = mmloc_upgrade(c_1), r_2 = mmloc_upgrade(c_2);
        CHK(r_all.err.empty() && r_1.err.empty() && r_2.err.empty(),
            label + ": the three solves run: " + r_all.err + " " + r_1.err + " " + r_2.err);
        if (!(r_all.err.empty() && r_1.err.empty() && r_2.err.empty()))
            continue;
        CHK((r_all.u.rows() == nreal) && (r_1.u.rows() == nreal / 2) && (r_2.u.rows() == nreal / 2),
            label + ": 12 realizations in the whole ensemble and 6 in each cluster");
        if (!((r_all.u.rows() == nreal) && (r_1.u.rows() == nreal / 2) && (r_2.u.rows() == nreal / 2)))
            continue;
        Eigen::MatrixXd by_cluster(nreal, r_all.u.cols());
        by_cluster.topRows(nreal / 2) = r_1.u;
        by_cluster.bottomRows(nreal / 2) = r_2.u;
        CHK(r_all.u.allFinite() && r_all.u.cwiseAbs().maxCoeff() > 0.0, label + ": the upgrade is finite and not zero");
        double d = mmloc_rel_diff(r_all.u, by_cluster);
        stringstream ss;
        ss << label << ": each realization's upgrade from the whole ensemble (alpha 0.42) should be its upgrade from its own "
           << "cluster alone (alpha 1.0), relative difference " << d;
        CHK(d < 1.0e-8, ss.str());
        // the clusters matter: the whole-ensemble local group (alpha 1) gives another answer
        MmLocCase c_whole = c_all;
        c_whole.name = name + "_d";
        c_whole.alpha = 1.0;
        MmLocResult r_whole = mmloc_upgrade(c_whole);
        if (r_whole.err.empty())
            CHK(mmloc_rel_diff(r_whole.u, by_cluster) > 1.0e-3,
                label + ": using the whole ensemble as the local group gives a different upgrade, so the check above means something");
    }
    kt_cleanup_prefix(name);
}

// the same localized multimodal upgrade whatever the thread count, the order of the rows and
// columns in the localizer file, and whether pars with the same obs are solved together
// (ies_localizer_combine_common)
static void test_ies_mm_loc_threads_order_combine()
{
    cout << "[localized multimodal solve: threads, localizer file order and combine_common do not change the upgrade]" << endl;
    string name = "selftest_mmloc_same";
    mmloc_write_ensembles(name + "_pe.csv", name + "_oe.csv", 12, false);
    map<pair<string, string>, double> vals = { { { "o1", "p1" }, 1.0 }, { { "o3", "p1" }, 1.0 }, { { "o4", "p1" }, 1.0 },
        { { "o1", "p2" }, 1.0 }, { { "o3", "p2" }, 1.0 }, { { "o4", "p2" }, 1.0 } };
    mmloc_write_loc(name + "_loc.csv", { "p1", "p2" }, { "o1", "o2", "o3", "o4" }, vals);
    mmloc_write_loc(name + "_loc_rev.csv", { "p2", "p1" }, { "o4", "o3", "o2", "o1" }, vals);
    for (double alpha : { 1.0, 0.5 })
    {
        stringstream lab;
        lab << "multimodal alpha " << alpha;
        MmLocCase base;
        base.pe_file = name + "_pe.csv";
        base.oe_file = name + "_oe.csv";
        base.alpha = alpha;
        base.loc_file = name + "_loc.csv";
        base.name = name + "_a";
        MmLocResult r0 = mmloc_upgrade(base);
        CHK(r0.err.empty() && r0.loc_on && r0.u.allFinite() && (r0.u.size() > 0) && (r0.u.cwiseAbs().maxCoeff() > 0.0),
            lab.str() + ": the reference solve (1 thread) runs and gives a finite upgrade: " + r0.err);
        if (!r0.err.empty())
            continue;
        MmLocCase c_thr = base;
        c_thr.name = name + "_b";
        c_thr.nthreads = 4;
        MmLocResult r_thr = mmloc_upgrade(c_thr);
        stringstream ss;
        double d = r_thr.err.empty() ? mmloc_rel_diff(r_thr.u, r0.u) : 1.0e30;
        ss << lab.str() << ": 4 threads should give the 1 thread upgrade, relative difference " << d << " " << r_thr.err;
        CHK(d < 1.0e-10, ss.str());
        MmLocCase c_rev = base;
        c_rev.name = name + "_c";
        c_rev.loc_file = name + "_loc_rev.csv";
        MmLocResult r_rev = mmloc_upgrade(c_rev);
        d = r_rev.err.empty() ? mmloc_rel_diff(r_rev.u, r0.u) : 1.0e30;
        ss.str("");
        ss << lab.str() << ": the localizer file with its rows and columns in another order should give the same upgrade, relative difference "
           << d << " " << r_rev.err;
        CHK(d < 1.0e-10, ss.str());
        MmLocCase c_comb = base;
        c_comb.name = name + "_d";
        c_comb.extra_opts = { "++ies_localizer_combine_common(true)" };
        MmLocResult r_comb = mmloc_upgrade(c_comb);
        d = r_comb.err.empty() ? mmloc_rel_diff(r_comb.u, r0.u) : 1.0e30;
        ss.str("");
        ss << lab.str() << ": ies_localizer_combine_common(true) should give the same upgrade, relative difference " << d << " " << r_comb.err;
        CHK(d < 1.0e-8, ss.str());
    }
    kt_cleanup_prefix(name);
}

// what a whole localized run ends with
struct MmLocRun
{
    string err;
    double phi0 = -1.0, phi1 = -1.0;
    vector<string> pnames;
    Eigen::MatrixXd prior, post;
    Eigen::VectorXd col(const Eigen::MatrixXd& m, const string& pname) const
    {
        for (int i = 0; i < (int)pnames.size(); i++)
            if (pnames[i] == pname)
                return m.col(i);
        return Eigen::VectorXd();
    }
};

// a whole ies run with the model in the test: iterations of begin_iteration, solve_glm,
// end_iteration, the way the ies loop does them
static MmLocRun mmloc_run(const string& name, int niter, std::function<void(Parameters&, Observations&)> model)
{
    MmLocRun r;
    r.err = rev_ies_run(name, niter, model, [&](RevIesProbe& ies, Pest& p, string& where)
    {
        r.pnames = ies.pars().get_var_names();
        r.prior = *ies.pars().get_eigen_ptr();
        r.phi0 = ies.get_phi_handler().get_representative_phi(L2PhiHandler::phiType::ACTUAL);
        for (int i = 0; i < niter; i++)
        {
            where = "iteration " + to_string(i + 1);
            ies.begin_iteration();
            ies.solve_glm();
            ies.end_iteration();
        }
        // same rows as the prior, in case realizations were dropped
        r.post = ies.pars().get_eigen(ies.pars().get_real_names(), r.pnames);
        r.prior = ies.prior().get_eigen(ies.pars().get_real_names(), r.pnames);
        r.phi1 = ies.get_phi_handler().get_representative_phi(L2PhiHandler::phiType::ACTUAL);
    });
    return r;
}

// a whole run of a problem with two answers: o1 = p1^2 and o2 = p2^2, both measured as 1, so
// each par can be -1 or +1.  the localizer lets p1 see o1 only and p2 see o2 only, and p3 see
// nothing.  with the multimodal solve each realization should go to the answer on its own
// side of zero.  the standard solve works from the mean, where p and p^2 are not correlated.
// the local groups are picked by par distance only (ies_multimodal_phi_weight 0): p and -p
// have the same phi, so phi cannot tell the two sides apart
static void test_ies_mm_loc_two_answer_run()
{
    cout << "[localized multimodal run: a problem with two answers, a par cut off by the localizer]" << endl;
    string name = "selftest_mmloc_run";
    int nreal = 40;
    {
        std::mt19937 g(5);
        std::uniform_real_distribution<double> ud(-2.0, 2.0);
        ofstream fp(name + "_pe.csv");
        fp << setprecision(17) << "real_name,p1,p2,p3" << endl;
        for (int k = 0; k < nreal; k++)
        {
            double p1 = ud(g), p2 = ud(g), p3 = ud(g);
            // each side runs from 0.5 to 2, so the two sides are 1.0 apart and a local group
            // picked by par distance is all on one side
            p1 = (p1 < 0.0 ? -1.0 : 1.0) * (0.5 + 0.75 * abs(p1));
            p2 = (p2 < 0.0 ? -1.0 : 1.0) * (0.5 + 0.75 * abs(p2));
            fp << "r" << k << "," << p1 << "," << p2 << "," << p3 << endl;
        }
    }
    mmloc_write_loc(name + "_loc.csv", { "p1", "p2", "p3" }, { "o1", "o2" }, { { { "o1", "p1" }, 1.0 }, { { "o2", "p2" }, 1.0 } });
    auto model = [](Parameters& pars, Observations& obs)
    {
        double p1 = pars.get_rec("P1"), p2 = pars.get_rec("P2");
        obs.update_rec("O1", p1 * p1);
        obs.update_rec("O2", p2 * p2);
    };
    auto run = [&](const string& cname, double alpha, double phi_weight = 0.0)
    {
        vector<string> opts = { "++ies_num_reals(" + to_string(nreal) + ")", "++ies_include_base(false)",
            "++ies_par_en(" + name + "_pe.csv)", "++ies_no_noise(true)", "++ies_num_threads(1)",
            "++ies_localizer(" + name + "_loc.csv)", "++ies_subset_size(-10)", "++ies_enforce_bounds(true)" };
        if (alpha > 0.0)
        {
            stringstream ss;
            ss << "++ies_multimodal_alpha(" << alpha << ")";
            opts.push_back(ss.str());
            stringstream sw;
            sw << "++ies_multimodal_phi_weight(" << phi_weight << ")";
            opts.push_back(sw.str());
        }
        kt_write_pst(cname, { "p1 none relative 0.5 -3.0 3.0 pg 1.0 0.0 1",
                              "p2 none relative 0.5 -3.0 3.0 pg 1.0 0.0 1",
                              "p3 none relative 0.5 -3.0 3.0 pg 1.0 0.0 1" }, {},
            { "o1 1.0 10.0 og", "o2 1.0 10.0 og" }, { "og" }, {}, opts);
        return mmloc_run(cname, 8, model);
    };
    MmLocRun mm = run(name + "_a", 0.25), st = run(name + "_b", 0.0);
    CHK(mm.err.empty(), "the localized multimodal run finishes: " + mm.err);
    CHK(st.err.empty(), "the localized standard run finishes: " + st.err);
    if (!mm.err.empty())
    {
        kt_cleanup_prefix(name);
        return;
    }
    stringstream ss;
    ss << "localized multimodal: mean phi " << mm.phi0 << " at the start, " << mm.phi1 << " after 8 iterations";
    CHK(mm.post.allFinite() && (mm.phi1 < 0.2 * mm.phi0), ss.str() + " (should fall by more than 5 times)");
    // p3 is cut off: exactly where it started
    Eigen::VectorXd d3 = mm.col(mm.post, "P3") - mm.col(mm.prior, "P3");
    ss.str("");
    ss << "localized multimodal: p3 has no obs in the localizer, so it stays at its prior values, largest move " << (d3.size() ? d3.cwiseAbs().maxCoeff() : -1.0);
    CHK((d3.size() > 0) && (d3.cwiseAbs().maxCoeff() == 0.0), ss.str());
    // p1 and p2: each realization on its own side of zero, close to -1 or +1, and both sides in use
    for (string pn : { "P1", "P2" })
    {
        Eigen::VectorXd a = mm.col(mm.prior, pn), b = mm.col(mm.post, pn);
        int n = (int)b.size(), same_side = 0, n_near = 0, neg = 0, pos = 0, closer = 0;
        for (int i = 0; i < n; i++)
        {
            if ((a[i] < 0.0) == (b[i] < 0.0)) same_side++;
            if (abs(abs(b[i]) - 1.0) < 0.5) n_near++;
            if (abs(abs(b[i]) - 1.0) <= abs(abs(a[i]) - 1.0) + 1.0e-12) closer++;
            if (b[i] < 0.0) neg++; else pos++;
        }
        ss.str("");
        ss << "localized multimodal, " << pn << ": of " << n << " realizations " << same_side << " stay on their side of zero, "
           << n_near << " end within 0.5 of -1 or +1, " << closer << " end no further from their answer than they started, "
           << neg << " end negative and " << pos << " positive";
        CHK((n > 0) && (same_side == n) && (n_near >= (int)(0.8 * n)) && (closer >= (int)(0.8 * n)) && (neg >= n / 4) && (pos >= n / 4), ss.str());
    }
    if (st.err.empty())
    {
        ss.str("");
        ss << "the multimodal solve does better here than the standard solve: mean phi " << mm.phi1 << " against " << st.phi1
           << " (both started at " << mm.phi0 << ")";
        CHK(mm.phi1 < st.phi1, ss.str());
    }
    // for the record, not checked: the same run with the local groups picked half and all by phi
    auto report = [&](const string& label, const MmLocRun& r)
    {
        cout << "  note: " << label << ": ";
        if (!r.err.empty())
        {
            cout << r.err << endl;
            return;
        }
        cout << "mean phi " << r.phi0 << " -> " << r.phi1;
        for (string pn : { "P1", "P2" })
        {
            Eigen::VectorXd a = r.col(r.prior, pn), b = r.col(r.post, pn);
            int n = (int)b.size(), same_side = 0, n_near = 0, neg = 0;
            for (int i = 0; i < n; i++)
            {
                if ((a[i] < 0.0) == (b[i] < 0.0)) same_side++;
                if (abs(abs(b[i]) - 1.0) < 0.5) n_near++;
                if (b[i] < 0.0) neg++;
            }
            cout << "; " << pn << ": " << same_side << " of " << n << " on their own side, " << n_near << " within 0.5 of an answer, "
                 << neg << " negative / " << n - neg << " positive";
        }
        cout << endl;
    };
    report("ies_multimodal_phi_weight 0.0 (par distance only)", mm);
    report("ies_multimodal_phi_weight 0.5 (the default)", run(name + "_c", 0.25, 0.5));
    report("ies_multimodal_phi_weight 1.0 (phi only)", run(name + "_d", 0.25, 1.0));
    if (st.err.empty())
        report("standard solve, no multimodal", st);
    kt_cleanup_prefix(name);
}

// a whole run with autoadaloc and the multimodal solve together, on a problem where each par
// sets one obs (o_i = p_i), so the right par-obs pairs are plain to see
static void test_ies_mm_autoadaloc_run()
{
    cout << "[autoadaloc and the multimodal solve in one run]" << endl;
    string name = "selftest_mmloc_aal";
    int nreal = 40;
    auto model = [](Parameters& pars, Observations& obs)
    {
        obs.update_rec("O1", pars.get_rec("P1"));
        obs.update_rec("O2", pars.get_rec("P2"));
        obs.update_rec("O3", pars.get_rec("P3"));
    };
    kt_write_pst(name, { "p1 none relative 0.0 -5.0 5.0 pg 1.0 0.0 1",
                         "p2 none relative 0.0 -5.0 5.0 pg 1.0 0.0 1",
                         "p3 none relative 0.0 -5.0 5.0 pg 1.0 0.0 1" }, {},
        { "o1 1.0 5.0 og", "o2 -1.0 5.0 og", "o3 2.0 5.0 og" }, { "og" }, {},
        { "++ies_num_reals(" + to_string(nreal) + ")", "++ies_include_base(false)", "++ies_no_noise(true)",
          "++ies_num_threads(1)", "++ies_autoadaloc(true)", "++ies_multimodal_alpha(0.5)", "++ies_subset_size(-10)" });
    MmLocRun r = mmloc_run(name, 4, model);
    CHK(r.err.empty(), "the autoadaloc multimodal run finishes: " + r.err);
    if (r.err.empty())
    {
        stringstream ss;
        ss << "autoadaloc with multimodal: mean phi " << r.phi0 << " at the start, " << r.phi1 << " after 4 iterations";
        CHK(r.post.allFinite() && (r.phi1 < 0.1 * r.phi0), ss.str() + " (should fall by more than 10 times)");
        vector<double> want = { 1.0, -1.0, 2.0 };
        vector<string> pn = { "P1", "P2", "P3" };
        for (int i = 0; i < 3; i++)
        {
            Eigen::VectorXd b = r.col(r.post, pn[i]);
            ss.str("");
            ss << "autoadaloc with multimodal: " << pn[i] << " should end near " << want[i] << ", its mean is " << (b.size() ? b.mean() : -999.0);
            CHK((b.size() > 0) && (abs(b.mean() - want[i]) < 0.25), ss.str());
        }
    }
    kt_cleanup_prefix(name);
}

// ---- sqp linear algebra: the pieces on their own and working together --------------------
// the kkt solves, the bfgs update and the trust region steps are checked against a plain
// dense solve or the textbook property they should have (nocedal and wright), on small
// made-up problems.  no model runs

struct SqpPredRed { typedef double (SeqQuadProgram::* type)(const Eigen::VectorXd&, const Eigen::VectorXd&); friend type sqp_private(SqpPredRed); };
template struct SqpPrivate<SqpPredRed, &SeqQuadProgram::compute_predicted_reduction>;

// repeatable made-up numbers in -1 to 1, the same on every platform
struct SqpLaRand
{
    std::mt19937 g;
    SqpLaRand(unsigned seed) : g(seed) {}
    double u() { return 2.0 * ((double)g() / 4294967296.0) - 1.0; }
    Eigen::VectorXd vec(int n)
    {
        Eigen::VectorXd v(n);
        for (int i = 0; i < n; i++) v[i] = u();
        return v;
    }
    Eigen::MatrixXd mat(int r, int c)
    {
        Eigen::MatrixXd m(r, c);
        for (int i = 0; i < r; i++)
            for (int j = 0; j < c; j++) m(i, j) = u();
        return m;
    }
    // symmetric positive definite, eigenvalues from about 1 up
    Eigen::MatrixXd spd(int n)
    {
        Eigen::MatrixXd m = mat(n, n);
        return m * m.transpose() + Eigen::MatrixXd::Identity(n, n);
    }
};

// the step and multipliers of: minimise g.p + 0.5 p.G.p with A p = -c, by one dense solve.
// the multipliers satisfy A^T lm = g + G p
static pair<Eigen::VectorXd, Eigen::VectorXd> sqp_la_dense_kkt(const Eigen::MatrixXd& G, const Eigen::MatrixXd& A,
    const Eigen::VectorXd& c, const Eigen::VectorXd& g)
{
    int n = (int)G.rows(), m = (int)A.rows();
    Eigen::MatrixXd K = Eigen::MatrixXd::Zero(n + m, n + m);
    K.topLeftCorner(n, n) = G;
    K.topRightCorner(n, m) = -A.transpose();
    K.bottomLeftCorner(m, n) = A;
    Eigen::VectorXd rhs(n + m);
    rhs.head(n) = -g;
    rhs.tail(m) = -c;
    Eigen::VectorXd x = K.fullPivLu().solve(rhs);
    return make_pair(Eigen::VectorXd(x.head(n)), Eigen::VectorXd(x.tail(m)));
}

static string sqp_la_num(double v)
{
    stringstream ss;
    ss << setprecision(4) << v;
    return ss.str();
}

// the checks of a test are worked out with cout captured, and reported after it is put back
typedef vector<pair<bool, string>> SqpLaChecks;
static void sqp_la_report(const SqpLaChecks& checks, const string& what, const string& err)
{
    CHK(err.empty(), what + " run: " + err);
    for (auto& c : checks)
        CHK(c.first, c.second);
}

// both kkt solves against the dense solve, over several sizes: one constraint, several, and
// as many constraints as dec vars (no null space left)
static void test_sqp_la_kkt_matches_dense()
{
    cout << "[sqp kkt: null space and direct solves match a dense solve]" << endl;
    string name = "selftest_sqp_la_kkt";
    vector<pair<int, int>> sizes = { { 3, 1 }, { 5, 2 }, { 8, 3 }, { 6, 5 }, { 4, 4 } };
    SqpLaChecks chk;
    string err = rev_guard(name, [&]()
    {
        unsigned seed = 100;
        for (auto& nm : sizes)
        {
            int n = nm.first, m = nm.second;
            SqpLaRand r(seed++);
            Eigen::MatrixXd G = r.spd(n), A = r.mat(m, n);
            Eigen::VectorXd c = r.vec(m), g = r.vec(n);
            auto ref = sqp_la_dense_kkt(G, A, c, g);
            RevSqpUnit u(name, n);
            string label = to_string(n) + " dec vars, " + to_string(m) + " constraints";
            for (int null_space = 1; null_space >= 0; null_space--)
            {
                string how = null_space ? "null space" : "direct";
                auto x = u.kkt(null_space == 1, G, A, c, g);
                double scale_p = max(ref.first.norm(), 1.0), scale_l = max(ref.second.norm(), 1.0);
                bool sized = (x.first.size() == n) && (x.second.size() == m);
                double dp = sized ? (x.first - ref.first).norm() / scale_p : 1.0e30;
                double dl = sized ? (x.second - ref.second).norm() / scale_l : 1.0e30;
                double feas = sized ? (A * x.first + c).norm() : 1.0e30;
                double stat = sized ? (A.transpose() * x.second - g - G * x.first).norm() : 1.0e30;
                chk.push_back({ dp < 1.0e-8, label + ", " + how + ": the step matches the dense solve (relative difference " + sqp_la_num(dp) + ")" });
                chk.push_back({ dl < 1.0e-8, label + ", " + how + ": the multipliers match the dense solve (relative difference " + sqp_la_num(dl) + ")" });
                chk.push_back({ feas < 1.0e-8, label + ", " + how + ": A p = -c (size of A p + c is " + sqp_la_num(feas) + ")" });
                chk.push_back({ stat < 1.0e-8, label + ", " + how + ": A^T lm = g + G p (size of the difference is " + sqp_la_num(stat) + ")" });
            }
        }
    });
    sqp_la_report(chk, "the kkt solves", err);
}

// scaling a constraint (its row of A and its residual by the same number) is the same
// constraint: the step does not change and its multiplier is divided by that number.  and
// with no constraints both solves give the newton step
static void test_sqp_la_kkt_scaling_and_unconstrained()
{
    cout << "[sqp kkt: constraint scaling, and the unconstrained step]" << endl;
    string name = "selftest_sqp_la_kktscale";
    SqpLaChecks chk;
    string err = rev_guard(name, [&]()
    {
        int n = 6, m = 3;
        SqpLaRand r(7);
        Eigen::MatrixXd G = r.spd(n), A = r.mat(m, n);
        Eigen::VectorXd c = r.vec(m), g = r.vec(n);
        Eigen::VectorXd d(m);
        d << 1000.0, 1.0e-3, -5.0;
        Eigen::MatrixXd As = d.asDiagonal() * A;
        Eigen::VectorXd cs = d.cwiseProduct(c);
        RevSqpUnit u(name, n);
        for (int null_space = 1; null_space >= 0; null_space--)
        {
            string how = null_space ? "null space" : "direct";
            auto x = u.kkt(null_space == 1, G, A, c, g);
            auto xs = u.kkt(null_space == 1, G, As, cs, g);
            bool sized = (xs.first.size() == n) && (xs.second.size() == m) && (x.second.size() == m);
            double dp = sized ? (xs.first - x.first).norm() / max(x.first.norm(), 1.0) : 1.0e30;
            Eigen::VectorXd want = sized ? Eigen::VectorXd(x.second.cwiseQuotient(d)) : Eigen::VectorXd();
            double dl = sized ? (xs.second - want).norm() / max(want.norm(), 1.0) : 1.0e30;
            chk.push_back({ dp < 1.0e-7, how + ": rows scaled by 1000, 0.001 and -5 give the same step (relative difference " + sqp_la_num(dp) + ")" });
            chk.push_back({ dl < 1.0e-7, how + ": each multiplier is divided by its row's scale (relative difference " + sqp_la_num(dl) + ")" });
        }
        // no constraints
        Eigen::VectorXd newton = -G.ldlt().solve(g);
        Eigen::MatrixXd A0(0, n);
        Eigen::VectorXd c0(0);
        for (int null_space = 1; null_space >= 0; null_space--)
        {
            string how = null_space ? "null space" : "direct";
            auto x = u.kkt(null_space == 1, G, A0, c0, g);
            double dp = (x.first.size() == n) ? (x.first - newton).norm() / max(newton.norm(), 1.0) : 1.0e30;
            chk.push_back({ (dp < 1.0e-8) && (x.second.size() == 0), how + ": with no constraints the step is the newton step -G^-1 g (relative difference " + sqp_la_num(dp) + ")" });
        }
    });
    sqp_la_report(chk, "the scaled kkt solves", err);
}

// the same constraint listed twice is one constraint.  the null space solve drops the copy
// and gives the step of the problem without it
static void test_sqp_la_kkt_repeated_constraint()
{
    cout << "[sqp kkt: a repeated constraint]" << endl;
    string name = "selftest_sqp_la_kktrep";
    SqpLaChecks chk;
    string err = rev_guard(name, [&]()
    {
        int n = 5;
        SqpLaRand r(21);
        Eigen::MatrixXd G = r.spd(n), A = r.mat(2, n);
        Eigen::VectorXd c = r.vec(2), g = r.vec(n);
        Eigen::MatrixXd A3(3, n);
        A3.row(0) = A.row(0);
        A3.row(1) = A.row(1);
        A3.row(2) = 2.0 * A.row(0);
        Eigen::VectorXd c3(3);
        c3 << c[0], c[1], 2.0 * c[0];
        auto ref = sqp_la_dense_kkt(G, A, c, g);
        RevSqpUnit u(name, n);
        vector<string> cn = { "C1", "C2", "C3" };
        auto x = ((*u.sqp).*sqp_private(SqpKktNull()))(G, A3, c3, g, &cn);
        double dp = (x.first.size() == n) ? (x.first - ref.first).norm() / max(ref.first.norm(), 1.0) : 1.0e30;
        chk.push_back({ dp < 1.0e-7, "null space: with constraint 1 listed again (times 2) the step is the step without the copy (relative difference " + sqp_la_num(dp) + ")" });
        chk.push_back({ (cn.size() == 2) && (x.second.size() == 2), "null space: 2 constraints and 2 multipliers are left, got " + to_string(cn.size()) + " and " + to_string(x.second.size()) });
        double feas = (x.first.size() == n) ? (A * x.first + c).norm() : 1.0e30;
        chk.push_back({ feas < 1.0e-7, "null space: the step puts both constraints on their limits (size of A p + c is " + sqp_la_num(feas) + ")" });
    });
    sqp_la_report(chk, "the repeated constraint solve", err);
}

// the sign of a multiplier says whether its constraint should stay in the working set.  the
// constraint is x1 >= 0, on its limit.  an objective that pulls x1 down pushes into it
// (multiplier positive, the step stays on it); one that pulls x1 up wants to leave it
// (multiplier negative, and the free step moves off it the allowed way)
static void test_sqp_la_multiplier_sign()
{
    cout << "[sqp kkt: the multiplier sign says whether a constraint should stay]" << endl;
    string name = "selftest_sqp_la_lmsign";
    SqpLaChecks chk;
    string err = rev_guard(name, [&]()
    {
        Eigen::MatrixXd G = Eigen::MatrixXd::Identity(2, 2), A(1, 2), A0(0, 2);
        A << 1.0, 0.0;
        Eigen::VectorXd c(1), c0(0), g_in(2), g_out(2);
        c << 0.0;
        g_in << 2.0, 1.0;
        g_out << -2.0, 1.0;
        RevSqpUnit u(name, 2);
        for (int null_space = 1; null_space >= 0; null_space--)
        {
            string how = null_space ? "null space" : "direct";
            auto x_in = u.kkt(null_space == 1, G, A, c, g_in), x_out = u.kkt(null_space == 1, G, A, c, g_out);
            auto free_out = u.kkt(null_space == 1, G, A0, c0, g_out);
            bool sized = (x_in.second.size() == 1) && (x_out.second.size() == 1) && (free_out.first.size() == 2);
            chk.push_back({ sized && (abs(x_in.second[0] - 2.0) < 1.0e-8), how + ": gradient (2,1) pushes into x1 >= 0, the multiplier should be +2, got " + (sized ? sqp_la_num(x_in.second[0]) : string("nothing")) });
            chk.push_back({ sized && (abs(x_out.second[0] + 2.0) < 1.0e-8), how + ": gradient (-2,1) pulls away from x1 >= 0, the multiplier should be -2, got " + (sized ? sqp_la_num(x_out.second[0]) : string("nothing")) });
            chk.push_back({ sized && (abs(x_in.first[0]) < 1.0e-8) && (abs(x_out.first[0]) < 1.0e-8), how + ": with the constraint held, x1 does not move either way" });
            chk.push_back({ sized && (free_out.first[0] > 0.0), how + ": with the constraint let go (as the negative multiplier says), x1 moves up into the allowed side: " + (sized ? sqp_la_num(free_out.first[0]) : string("nothing")) });
        }
    });
    sqp_la_report(chk, "the multiplier sign solves", err);
}

// the bfgs update: what it has to satisfy for any step s and gradient change y with s.y > 0
// (nocedal and wright 6.6, 6.19): the new matrix is symmetric, positive definite, and maps
// s to y.  with damping (s.y too small or negative) it stays positive definite
static void test_sqp_la_bfgs_properties()
{
    cout << "[sqp bfgs: symmetric, positive definite, and B s = y]" << endl;
    string name = "selftest_sqp_la_bfgs";
    SqpLaChecks chk;
    string err = rev_guard(name, [&]()
    {
        int n = 5;
        RevSqpUnit u(name, n);
        for (unsigned seed = 1; seed <= 4; seed++)
        {
            SqpLaRand r(40 + seed);
            Eigen::MatrixXd Q = r.spd(n), B0 = r.spd(n);
            Eigen::VectorXd s = r.vec(n);
            // curvature along s that is at least as big as B0 has, so there is no damping
            Eigen::VectorXd y = Q * s + B0 * s;
            u.set_hessian(B0);
            bool ok = ((*u.sqp).*sqp_private(SqpBfgs()))(s, y, (*u.sqp).*sqp_private(SqpHessian()));
            Eigen::MatrixXd B = u.get_hessian();
            string label = "case " + to_string(seed);
            double sym = (B - B.transpose()).cwiseAbs().maxCoeff();
            double secant = (B * s - y).norm() / y.norm();
            Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig(0.5 * (B + B.transpose()));
            chk.push_back({ ok, label + ": the update is made" });
            chk.push_back({ sym < 1.0e-10, label + ": the new matrix is symmetric (largest difference " + sqp_la_num(sym) + ")" });
            chk.push_back({ secant < 1.0e-8, label + ": B s = y (relative difference " + sqp_la_num(secant) + ")" });
            chk.push_back({ eig.eigenvalues().minCoeff() > 0.0, label + ": the new matrix is positive definite (smallest eigenvalue " + sqp_la_num(eig.eigenvalues().minCoeff()) + ")" });
            // what the update leaves alone: a direction z with z.B0.s = 0 and z.y = 0 keeps z.B.z
            Eigen::MatrixXd two(2, n);
            two.row(0) = (B0 * s).transpose();
            two.row(1) = y.transpose();
            Eigen::MatrixXd kern = two.fullPivLu().kernel();
            Eigen::VectorXd z = kern.col(0);
            double keep = abs(z.dot(B * z) - z.dot(B0 * z)) / abs(z.dot(B0 * z));
            chk.push_back({ keep < 1.0e-8, label + ": a direction the update cannot see keeps its curvature (relative change " + sqp_la_num(keep) + ")" });
        }
        // negative curvature: damping has to keep the matrix positive definite, with
        // s.B.s for the damped update at the damping factor (0.2) times what it was
        for (unsigned seed = 1; seed <= 3; seed++)
        {
            SqpLaRand r(60 + seed);
            Eigen::MatrixXd B0 = r.spd(n);
            Eigen::VectorXd s = r.vec(n);
            Eigen::VectorXd y = -1.0 * (B0 * s) + 0.1 * r.vec(n);
            double sBs0 = s.dot(B0 * s);
            u.set_hessian(B0);
            bool ok = ((*u.sqp).*sqp_private(SqpBfgs()))(s, y, (*u.sqp).*sqp_private(SqpHessian()));
            Eigen::MatrixXd B = u.get_hessian();
            Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig(0.5 * (B + B.transpose()));
            string label = "negative curvature case " + to_string(seed);
            chk.push_back({ ok && (s.dot(y) < 0.0), label + ": s.y is negative (" + sqp_la_num(s.dot(y)) + ") and the damped update is made" });
            chk.push_back({ eig.eigenvalues().minCoeff() > 0.0, label + ": the damped matrix is positive definite (smallest eigenvalue " + sqp_la_num(eig.eigenvalues().minCoeff()) + ")" });
            double ratio = s.dot(B * s) / sBs0;
            chk.push_back({ abs(ratio - 0.2) < 1.0e-8, label + ": s.B.s after damping is 0.2 of what it was (ratio " + sqp_la_num(ratio) + ")" });
        }
    });
    sqp_la_report(chk, "the bfgs updates", err);
}

// the dogleg step (nocedal and wright 4.3): never longer than the radius, the newton step
// when that fits, straight down the gradient when the radius is very small, and a bigger
// radius never gives a worse value of the model g.p + 0.5 p.B.p
static void test_sqp_la_dogleg_properties()
{
    cout << "[sqp dogleg: inside the radius, newton when it fits, better with a bigger radius]" << endl;
    string name = "selftest_sqp_la_dogleg";
    SqpLaChecks chk;
    string err = rev_guard(name, [&]()
    {
        int n = 4;
        RevSqpUnit u(name, n);
        for (unsigned seed = 1; seed <= 3; seed++)
        {
            SqpLaRand r(80 + seed);
            Eigen::MatrixXd B = r.spd(n);
            Eigen::VectorXd g = r.vec(n);
            Eigen::VectorXd newton = -B.ldlt().solve(g);
            auto model = [&](const Eigen::VectorXd& p) { return g.dot(p) + 0.5 * p.dot(B * p); };
            string label = "case " + to_string(seed);
            vector<double> radii = { 1.0e-3, 0.05, 0.2, 0.5, 1.0, 2.0, 10.0 };
            double last = 1.0e300, worst_len = 0.0, worst_rise = -1.0e300;
            bool sized = true;
            Eigen::VectorXd p_small, p_big;
            for (double rad : radii)
            {
                Eigen::VectorXd p = ((*u.sqp).*sqp_private(SqpDogleg()))(B, g, rad);
                if (p.size() != n) { sized = false; break; }
                worst_len = max(worst_len, p.norm() / rad);
                double mv = model(p);
                worst_rise = max(worst_rise, mv - last);
                last = mv;
                if (rad == radii.front()) p_small = p;
                if (rad == radii.back()) p_big = p;
            }
            chk.push_back({ sized, label + ": a step comes back for every radius" });
            if (!sized)
                continue;
            chk.push_back({ worst_len <= 1.0 + 1.0e-10, label + ": no step is longer than its radius (longest is " + sqp_la_num(worst_len) + " of it)" });
            chk.push_back({ worst_rise <= 1.0e-12, label + ": the model value never gets worse as the radius grows (largest rise " + sqp_la_num(worst_rise) + ")" });
            double dn = (p_big - newton).norm() / newton.norm();
            chk.push_back({ (newton.norm() < 10.0) && (dn < 1.0e-8), label + ": radius 10 holds the newton step (length " + sqp_la_num(newton.norm()) + "), and that is the step (relative difference " + sqp_la_num(dn) + ")" });
            Eigen::VectorXd down = -1.0e-3 * g / g.norm();
            double ds = (p_small - down).norm() / down.norm();
            chk.push_back({ ds < 1.0e-8, label + ": radius 0.001 gives a step of that length straight down the gradient (relative difference " + sqp_la_num(ds) + ")" });
        }
    });
    sqp_la_report(chk, "the dogleg steps", err);
}

// the constrained trust region step stays on the working constraints (A p = 0) and inside
// the radius.  with a radius that holds it, it is the kkt step for the same problem with the
// constraints already met (c = 0): the trust region and kkt solves agree
static void test_sqp_la_constrained_tr_matches_kkt()
{
    cout << "[sqp trust region with constraints: on the constraints, and the kkt step when it fits]" << endl;
    string name = "selftest_sqp_la_contr";
    SqpLaChecks chk;
    string err = rev_guard(name, [&]()
    {
        vector<pair<int, int>> sizes = { { 4, 1 }, { 6, 2 }, { 5, 4 } };
        unsigned seed = 120;
        for (auto& nm : sizes)
        {
            int n = nm.first, m = nm.second;
            SqpLaRand r(seed++);
            Eigen::MatrixXd B = r.spd(n), A = r.mat(m, n);
            Eigen::VectorXd g = r.vec(n), c0 = Eigen::VectorXd::Zero(m);
            RevSqpUnit u(name, n);
            string label = to_string(n) + " dec vars, " + to_string(m) + " constraints";
            auto kkt = u.kkt(true, B, A, c0, g);
            Eigen::VectorXd p_big = ((*u.sqp).*sqp_private(SqpConTr()))(B, g, A, 100.0);
            Eigen::VectorXd p_small = ((*u.sqp).*sqp_private(SqpConTr()))(B, g, A, 0.01);
            bool sized = (p_big.size() == n) && (p_small.size() == n) && (kkt.first.size() == n);
            chk.push_back({ sized, label + ": steps come back" });
            if (!sized)
                continue;
            chk.push_back({ (A * p_big).norm() < 1.0e-8, label + ": radius 100, the step stays on the constraints (size of A p is " + sqp_la_num((A * p_big).norm()) + ")" });
            chk.push_back({ (A * p_small).norm() < 1.0e-8, label + ": radius 0.01, the step stays on the constraints (size of A p is " + sqp_la_num((A * p_small).norm()) + ")" });
            chk.push_back({ p_small.norm() <= 0.01 * (1.0 + 1.0e-10), label + ": radius 0.01, the step is no longer than the radius (" + sqp_la_num(p_small.norm()) + ")" });
            double d = (p_big - kkt.first).norm() / max(kkt.first.norm(), 1.0e-12);
            chk.push_back({ d < 1.0e-7, label + ": radius 100, the step is the kkt step with the constraints met (relative difference " + sqp_la_num(d) + ")" });
        }
    });
    sqp_la_report(chk, "the constrained trust region steps", err);
}

// the predicted reduction of a step is minus the model value, -(g.p + 0.5 p.B.p), and for
// the newton step that is 0.5 g.B^-1.g
static void test_sqp_la_predicted_reduction()
{
    cout << "[sqp trust region: the predicted reduction of a step]" << endl;
    string name = "selftest_sqp_la_pred";
    SqpLaChecks chk;
    string err = rev_guard(name, [&]()
    {
        int n = 5;
        SqpLaRand r(150);
        Eigen::MatrixXd B = r.spd(n);
        Eigen::VectorXd g = r.vec(n), p = r.vec(n);
        RevSqpUnit u(name, n);
        u.set_hessian(B);
        double pred = ((*u.sqp).*sqp_private(SqpPredRed()))(p, g);
        double want = -(g.dot(p) + 0.5 * p.dot(B * p));
        chk.push_back({ abs(pred - want) < 1.0e-10 * max(1.0, abs(want)), "a made-up step: predicted reduction " + sqp_la_num(pred) + " should be " + sqp_la_num(want) });
        Eigen::VectorXd newton = -B.ldlt().solve(g);
        pred = ((*u.sqp).*sqp_private(SqpPredRed()))(newton, g);
        want = 0.5 * g.dot(B.ldlt().solve(g));
        chk.push_back({ abs(pred - want) < 1.0e-10 * max(1.0, abs(want)), "the newton step: predicted reduction " + sqp_la_num(pred) + " should be 0.5 g.B^-1.g = " + sqp_la_num(want) });
        chk.push_back({ pred > 0.0, "the newton step is predicted to lower the objective" });
    });
    sqp_la_report(chk, "the predicted reductions", err);
}

// the kkt solve and the bfgs update working together, the way an sqp run chains them, on a
// problem with a known answer: minimise 0.5 x.Q.x - b.x with two linear constraints.
//   with the true hessian Q, one kkt step from any start lands on the answer, with its multipliers
//   with a hessian built by bfgs from the steps taken (starting at identity), full steps get there too
static void test_sqp_la_kkt_and_bfgs_together()
{
    cout << "[sqp kkt and bfgs together: a constrained quadratic with a known answer]" << endl;
    string name = "selftest_sqp_la_chain";
    SqpLaChecks chk;
    string err = rev_guard(name, [&]()
    {
        int n = 5, m = 2;
        SqpLaRand r(200);
        Eigen::MatrixXd Q = r.spd(n), A = r.mat(m, n);
        Eigen::VectorXd b = r.vec(n), d = r.vec(m);
        // the answer: Q x - b = A^T lm, A x = d
        Eigen::MatrixXd K = Eigen::MatrixXd::Zero(n + m, n + m);
        K.topLeftCorner(n, n) = Q;
        K.topRightCorner(n, m) = -A.transpose();
        K.bottomLeftCorner(m, n) = A;
        Eigen::VectorXd rhs(n + m);
        rhs.head(n) = b;
        rhs.tail(m) = d;
        Eigen::VectorXd sol = K.fullPivLu().solve(rhs);
        Eigen::VectorXd x_star = sol.head(n), lm_star = sol.tail(m);
        auto grad = [&](const Eigen::VectorXd& x) { return Eigen::VectorXd(Q * x - b); };
        auto con = [&](const Eigen::VectorXd& x) { return Eigen::VectorXd(A * x - d); };
        RevSqpUnit u(name, n);
        for (int null_space = 1; null_space >= 0; null_space--)
        {
            string how = null_space ? "null space" : "direct";
            // the true hessian: one step
            Eigen::VectorXd x0 = r.vec(n);
            auto step = u.kkt(null_space == 1, Q, A, con(x0), grad(x0));
            bool sized = (step.first.size() == n) && (step.second.size() == m);
            double dx = sized ? (x0 + step.first - x_star).norm() / max(x_star.norm(), 1.0) : 1.0e30;
            double dl = sized ? (step.second - lm_star).norm() / max(lm_star.norm(), 1.0) : 1.0e30;
            chk.push_back({ dx < 1.0e-8, how + ", true hessian: one step from a made-up start lands on the answer (relative difference " + sqp_la_num(dx) + ")" });
            chk.push_back({ dl < 1.0e-8, how + ", true hessian: the multipliers of that step are the answer's (relative difference " + sqp_la_num(dl) + ")" });
            // a bfgs hessian, built from the steps as they are taken
            u.set_hessian(Eigen::MatrixXd::Identity(n, n));
            Eigen::VectorXd x = x0;
            int n_iter = 0, max_iter = 40;
            double dist = 1.0e30, worst_con = 0.0;
            for (; n_iter < max_iter; n_iter++)
            {
                Eigen::MatrixXd B = u.get_hessian();
                auto st = u.kkt(null_space == 1, B, A, con(x), grad(x));
                if (st.first.size() != n)
                    break;
                Eigen::VectorXd x_new = x + st.first;
                // the constraints are linear, so every full step lands on them
                worst_con = max(worst_con, con(x_new).norm());
                // the change in the gradient of the lagrangian is the change in the objective
                // gradient here, because the constraint gradients do not change
                Eigen::VectorXd s = st.first, y = grad(x_new) - grad(x);
                x = x_new;
                dist = (x - x_star).norm() / max(x_star.norm(), 1.0);
                if (dist < 1.0e-8)
                {
                    n_iter++;
                    break;
                }
                ((*u.sqp).*sqp_private(SqpBfgs()))(s, y, (*u.sqp).*sqp_private(SqpHessian()));
            }
            chk.push_back({ worst_con < 1.0e-8, how + ", bfgs hessian: every step lands on the constraints (worst miss " + sqp_la_num(worst_con) + ")" });
            chk.push_back({ dist < 1.0e-8, how + ", bfgs hessian: full steps reach the answer, in " + to_string(n_iter) + " steps (relative difference " + sqp_la_num(dist) + ", limit of " + to_string(max_iter) + " steps)" });
        }
    });
    sqp_la_report(chk, "the chained kkt and bfgs solves", err);
}

// a maximise run is handled as minimising minus the objective, so maximising -f has to take
// the same path as minimising f: the gradient, the hessian update, the filter and the trust
// region ratio all have to turn over together.  two runs from the same start and seed
static void test_sqp_la_maximise_mirrors_minimise()
{
    cout << "[sqp: maximising -f takes the same path as minimising f]" << endl;
    vector<string> pars = { "x1 none relative 8.0 0.0 10.0 pg 1.0 0.0 1", "x2 none relative 7.0 0.0 10.0 pg 1.0 0.0 1" };
    auto f = [](double x1, double x2) { return (x1 - 3.0) * (x1 - 3.0) + 2.0 * (x2 - 4.0) * (x2 - 4.0) + 0.5 * x1 * x2; };
    auto model_min = [f](Parameters& p, Observations& obs)
    {
        obs.update_rec("OBJ", f(p.get_rec("X1"), p.get_rec("X2")));
        obs.update_rec("O2", 0.0);
    };
    auto model_max = [f](Parameters& p, Observations& obs)
    {
        obs.update_rec("OBJ", -f(p.get_rec("X1"), p.get_rec("X2")));
        obs.update_rec("O2", 0.0);
    };
    for (string method : { string("LS"), string("TR") })
    {
        vector<string> opts_min = { "++opt_direction(min)" }, opts_max = { "++opt_direction(max)" };
        if (method == "TR")
        {
            opts_min.push_back("++sqp_search_method(TR)");
            opts_max.push_back("++sqp_search_method(TR)");
        }
        string label = (method == "TR") ? "trust region" : "line search";
        RevSqpRun r_min = rev_sqp_run("selftest_sqp_la_mirror_a", pars, {}, {}, opts_min, model_min, 3);
        RevSqpRun r_max = rev_sqp_run("selftest_sqp_la_mirror_b", pars, {}, {}, opts_max, model_max, 3);
        CHK(r_min.ran && r_max.ran, label + ": both runs finish: '" + r_min.err + "' '" + r_max.err + "'");
        if (!(r_min.ran && r_max.ran))
            continue;
        double f0 = f(8.0, 7.0), f_min = f(r_min.x_cur[0], r_min.x_cur[1]), f_max = f(r_max.x_cur[0], r_max.x_cur[1]);
        stringstream ss;
        ss << setprecision(8) << label << ": minimising f goes from " << f0 << " to " << f_min << ", it should go down";
        CHK(f_min < f0, ss.str());
        ss.str("");
        ss << setprecision(8) << label << ": maximising -f ends at " << rev_vec(r_max.x_cur) << ", minimising f at " << rev_vec(r_min.x_cur)
           << ", they should be the same point";
        CHK((r_max.x_cur - r_min.x_cur).norm() < 1.0e-8, ss.str());
        ss.str("");
        ss << label << ": both runs end with the same hessian, diagonals " << rev_vec(r_min.hess.diagonal()) << " and " << rev_vec(r_max.hess.diagonal());
        CHK((r_min.hess.rows() == 2) && (r_max.hess.rows() == 2) && ((r_min.hess - r_max.hess).norm() < 1.0e-8 * max(1.0, r_min.hess.norm())), ss.str());
    }
}

// a prior information constraint with a log term on a dec var is not linear in the dec vars,
// so its row of the constraint jacobian cannot be its factors.  pestpp-sqp has to refuse it
// while it is starting up, naming the constraint and the dec var, not later when the
// constraint first joins the working set.  the same constraint without the log is fine
static void test_sqp_pi_constraint_log_term_refused_at_start()
{
    cout << "[sqp: a prior information constraint with a log term on a dec var is refused at the start]" << endl;
    auto model = [](Parameters& pars, Observations& obs)
    {
        double x1 = pars.get_rec("X1"), x2 = pars.get_rec("X2");
        obs.update_rec("OBJ", (x1 - 3.0) * (x1 - 3.0) + (x2 - 4.0) * (x2 - 4.0));
        obs.update_rec("O2", 0.0);
    };
    vector<string> pars = { "x1 log factor 1.0 0.1 10.0 pg 1.0 0.0 1", "x2 none relative 1.0 0.0 10.0 pg 1.0 0.0 1" };
    RevSqpRun r_log = rev_sqp_run("selftest_sqp_pilog_a", pars, { "pic 1.0 * log(x1) + 1.0 * x2 = 2.0 1.0 l_pi" }, { "l_pi" },
        { "++opt_direction(min)" }, model, 1);
    CHK(!r_log.ran, "the run with 'pic 1.0 * log(x1) + 1.0 * x2 <= 2' should be refused, it ran");
    string rec_lower = pest_utils::lower_cp(r_log.rec);
    bool named = (rec_lower.find("prior information constraint 'pic'") != string::npos) && (rec_lower.find("log term for dec var 'x1'") != string::npos);
    CHK(named, "the rec file names the constraint (pic) and the dec var (x1) with the log term");
    CHK(rec_lower.find("starting solve for iteration") == string::npos, "it is refused before the first iteration starts");
    RevSqpRun r_lin = rev_sqp_run("selftest_sqp_pilog_b", pars, { "pic 1.0 * x1 + 1.0 * x2 = 2.0 1.0 l_pi" }, { "l_pi" },
        { "++opt_direction(min)" }, model, 1);
    CHK(r_lin.ran, "the same constraint without the log runs: " + r_lin.err);
}

// maximise against minimise, over the solver's options.  a maximise run is handled as
// minimising minus the objective, so maximising -f and minimising f have to do the same
// thing whichever parts of the solver are in use: same dec vars at the end, same hessian,
// same working set.  anything that still treats the two directions differently shows up
// as a mismatch.  f = (x1 - 3)^2 + 2 (x2 - 4)^2 + 0.5 x1 x2, lowest near (2.07, 3.74)
struct SqpMirrorCase
{
    string label;
    vector<string> opts;
    // obs constraint o2 = 1000 (x1 + x2) / con_rhs <= 1000, that is x1 + x2 <= con_rhs.
    // a huge con_rhs leaves it out of the way.  (sqp takes a constraint as met when it is
    // within sqp_filter_tol, 0.001, of its limit as a fraction of the limit, so the obs is
    // scaled this way to make that 0.1 percent of con_rhs)
    double con_rhs = 1.0e6;
    // a prior information constraint x1 + x2 <= pi_rhs, or none if negative
    double pi_rhs = -1.0;
    // the objective is a prior information equation (its factors are the coefficients)
    bool pi_obj = false;
    vector<double> start = { 1.0, 1.0 };
    int niter = 3;
};

static void test_sqp_la_maximise_mirrors_minimise_grid()
{
    cout << "[sqp: maximising -f does what minimising f does, across the solver's options]" << endl;
    auto f = [](double x1, double x2) { return (x1 - 3.0) * (x1 - 3.0) + 2.0 * (x2 - 4.0) * (x2 - 4.0) + 0.5 * x1 * x2; };
    vector<SqpMirrorCase> cases;
    auto add = [&](const string& label, const vector<string>& opts, double con_rhs, double pi_rhs, bool pi_obj, const vector<double>& start)
    {
        SqpMirrorCase c;
        c.label = label;
        c.opts = opts;
        c.con_rhs = con_rhs;
        c.pi_rhs = pi_rhs;
        c.pi_obj = pi_obj;
        c.start = start;
        cases.push_back(c);
    };
    // an obs constraint that starts slack and is met on the way: both kkt solves, both searches
    for (string solve : { "NULL", "DIRECT" })
        for (string search : { "LINE", "TR" })
            add("obs constraint x1 + x2 <= 4 reached on the way, solve " + solve + ", search " + search,
                { "++sqp_solve_method(" + solve + ")", "++sqp_search_method(" + search + ")" }, 4.0, -1.0, false, { 1.0, 1.0 });
    // an obs constraint that is on its limit at the start
    for (string solve : { "NULL", "DIRECT" })
        add("obs constraint x1 + x2 <= 2 on its limit at the start, solve " + solve,
            { "++sqp_solve_method(" + solve + ")" }, 2.0, -1.0, false, { 1.0, 1.0 });
    // a prior information constraint in the working set
    for (string solve : { "NULL", "DIRECT" })
        add("prior information constraint x1 + x2 <= 2 on its limit at the start, solve " + solve,
            { "++sqp_solve_method(" + solve + ")" }, 1.0e6, 2.0, false, { 1.0, 1.0 });
    // the hessian updates, and the reset
    for (string hess : { "BFGS", "SR1", "STOSAG" })
        add("no constraints, hessian update " + hess, { "++sqp_hessian_update_method(" + hess + ")" }, 1.0e6, -1.0, false, { 8.0, 7.0 });
    add("no constraints, sqp_reset_hessian_every(2)", { "++sqp_reset_hessian_every(2)" }, 1.0e6, -1.0, false, { 8.0, 7.0 });
    // each first-update scaling of the bfgs hessian, and 'auto' which tries them and picks
    for (string scaling : { "yy_sy", "sy_ss", "sy_yy", "identity", "auto" })
        add("no constraints, sqp_bfgs_initial_scaling(" + scaling + ")", { "++sqp_bfgs_initial_scaling(" + scaling + ")" }, 1.0e6, -1.0, false, { 8.0, 7.0 });
    add("obs constraint x1 + x2 <= 4 reached on the way, sqp_bfgs_initial_scaling(auto)", { "++sqp_bfgs_initial_scaling(auto)" }, 4.0, -1.0, false, { 1.0, 1.0 });
    // an objective given by coefficients (a prior information equation), with the obs constraint
    add("objective from coefficients x1 + 2 x2, obs constraint x1 + x2 <= 12", {}, 12.0, -1.0, true, { 5.0, 5.0 });

    int icase = 0;
    for (auto& c : cases)
    {
        icase++;
        vector<RevSqpRun> runs;
        for (int imax = 0; imax < 2; imax++)
        {
            double sign = imax ? -1.0 : 1.0, con_rhs = c.con_rhs;
            auto model = [f, sign, con_rhs](Parameters& p, Observations& obs)
            {
                double x1 = p.get_rec("X1"), x2 = p.get_rec("X2");
                obs.update_rec("OBJ", sign * f(x1, x2));
                obs.update_rec("O2", 1000.0 * (x1 + x2) / con_rhs);
            };
            vector<string> opts = c.opts, pi_lines, groups;
            opts.push_back(imax ? "++opt_direction(max)" : "++opt_direction(min)");
            if (c.pi_rhs >= 0.0)
            {
                stringstream ss;
                ss << "pic 1.0 * x1 + 1.0 * x2 = " << c.pi_rhs << " 1.0 l_pi";
                pi_lines.push_back(ss.str());
                groups.push_back("l_pi");
            }
            if (c.pi_obj)
            {
                // minimise x1 + 2 x2, or maximise -x1 - 2 x2
                pi_lines.push_back(imax ? "piobj -1.0 * x1 - 2.0 * x2 = 0.0 0.0 objgp" : "piobj 1.0 * x1 + 2.0 * x2 = 0.0 0.0 objgp");
                groups.push_back("objgp");
            }
            stringstream p1, p2;
            p1 << "x1 none relative " << c.start[0] << " 0.0 10.0 pg 1.0 0.0 1";
            p2 << "x2 none relative " << c.start[1] << " 0.0 10.0 pg 1.0 0.0 1";
            string name = "selftest_sqp_mirror_" + to_string(icase) + (imax ? "_b" : "_a");
            runs.push_back(rev_sqp_run(name, { p1.str(), p2.str() }, pi_lines, groups, opts, model, c.niter, c.pi_obj ? "piobj" : "obj"));
        }
        RevSqpRun& r_min = runs[0];
        RevSqpRun& r_max = runs[1];
        CHK(r_min.ran && r_max.ran, c.label + ": both runs finish: '" + r_min.err + "' '" + r_max.err + "'");
        if (!(r_min.ran && r_max.ran))
            continue;
        // the minimise run does its job: it moves, and stays inside the constraint
        Eigen::VectorXd x0(2);
        x0 << c.start[0], c.start[1];
        double obj0 = c.pi_obj ? (x0[0] + 2.0 * x0[1]) : f(x0[0], x0[1]);
        double obj1 = c.pi_obj ? (r_min.x_cur[0] + 2.0 * r_min.x_cur[1]) : f(r_min.x_cur[0], r_min.x_cur[1]);
        stringstream ss;
        ss << setprecision(8) << c.label << ": the minimise run takes the objective from " << obj0 << " to " << obj1 << " at " << rev_vec(r_min.x_cur);
        CHK(obj1 < obj0, ss.str() + ", it should go down");
        double con_lim = min(c.con_rhs, (c.pi_rhs >= 0.0) ? c.pi_rhs : 1.0e30);
        ss.str("");
        ss << setprecision(8) << c.label << ": the minimise run ends with x1 + x2 = " << r_min.x_cur.sum() << ", limit " << con_lim;
        // the filter can take a point that is a little outside a constraint when it is better
        // in the objective, so after 3 iterations this is "close to", not "inside": the
        // furthest out seen here is 0.45 percent
        CHK(r_min.x_cur.sum() <= con_lim * 1.02, ss.str() + " (should be within 2 percent)");
        // and the maximise run mirrors it
        ss.str("");
        ss << setprecision(8) << c.label << ": maximising -f ends at " << rev_vec(r_max.x_cur) << ", minimising f at " << rev_vec(r_min.x_cur)
           << ", they should be the same point";
        CHK((r_max.x_cur - r_min.x_cur).norm() < 1.0e-8, ss.str());
        ss.str("");
        ss << c.label << ": both runs end with the same hessian, diagonals " << rev_vec(r_min.hess.diagonal()) << " and " << rev_vec(r_max.hess.diagonal());
        CHK((r_min.hess.rows() == 2) && (r_max.hess.rows() == 2) && ((r_min.hess - r_max.hess).norm() < 1.0e-8 * max(1.0, r_min.hess.norm())), ss.str());
        string ws_min, ws_max;
        for (auto& n : r_min.cn_base) ws_min += n + " ";
        for (auto& n : r_max.cn_base) ws_max += n + " ";
        CHK(r_min.cn_base == r_max.cn_base, c.label + ": both runs end with the same working set for the base: '" + ws_min + "' and '" + ws_max + "'");
        CHK(r_min.n_iter == r_max.n_iter, c.label + ": both runs do the same number of iterations: " + to_string(r_min.n_iter) + " and " + to_string(r_max.n_iter));
    }
}

// sqp_bfgs_initial_scaling: the number the hessian is multiplied by before the first bfgs
// update.  from an identity start the updated hessian keeps that number in any direction
// the update cannot see (at right angles to s and to y), so it can be read straight off.
// s = (0.1, 0.2, 0), y = (10, 2, 0): s.y = 1.4, y.y = 104, s.s = 0.05
static void test_sqp_bfgs_initial_scaling_values()
{
    cout << "[sqp_bfgs_initial_scaling: the scale each choice puts on the first bfgs update]" << endl;
    string name = "selftest_sqp_bfgsmode";
    Eigen::VectorXd s(3), y(3);
    s << 0.1, 0.2, 0.0;
    y << 10.0, 2.0, 0.0;
    double sy = s.dot(y), yy = y.squaredNorm(), ss_ = s.squaredNorm();
    vector<pair<string, double>> modes = { { "yy_sy", yy / sy }, { "sy_ss", sy / ss_ }, { "sy_yy", sy / yy }, { "identity", 1.0 }, { "YY_SY", yy / sy } };
    SqpLaChecks chk;
    string default_mode;
    string err = rev_guard(name, [&]()
    {
        for (auto& m : modes)
        {
            RevSqpUnit u(name, 3);
            if (default_mode.empty())
                default_mode = u.p.get_pestpp_options().get_sqp_bfgs_initial_scaling();
            u.p.get_pestpp_options_ptr()->set_sqp_bfgs_initial_scaling(m.first);
            bool ok = ((*u.sqp).*sqp_private(SqpBfgs()))(s, y, (*u.sqp).*sqp_private(SqpHessian()));
            Eigen::MatrixXd B = u.get_hessian();
            // the textbook update of scale * identity
            Eigen::MatrixXd want = m.second * Eigen::MatrixXd::Identity(3, 3);
            Eigen::VectorXd Bs = want * s;
            want = want - (Bs * Bs.transpose()) / s.dot(Bs) + (y * y.transpose()) / sy;
            chk.push_back({ ok, m.first + ": the update is made" });
            chk.push_back({ abs(B(2, 2) - m.second) < 1.0e-10 * max(1.0, m.second), m.first + ": the direction the update cannot see has the scale " + sqp_la_num(m.second) + ", got " + sqp_la_num(B(2, 2)) });
            chk.push_back({ (B - want).norm() < 1.0e-9 * max(1.0, want.norm()), m.first + ": the hessian is the bfgs update of that scale times identity (difference " + sqp_la_num((B - want).norm()) + ")" });
            chk.push_back({ (B * s - y).norm() < 1.0e-9 * y.norm(), m.first + ": B s = y whatever the scale (difference " + sqp_la_num((B * s - y).norm()) + ")" });
        }
    });
    sqp_la_report(chk, "the first bfgs updates", err);
    CHK(pest_utils::upper_cp(default_mode) == "YY_SY", "the default sqp_bfgs_initial_scaling is yy_sy, got '" + default_mode + "'");
    CHK(sy / ss_ <= yy / sy, "s.y / s.s is never bigger than y.y / s.y (cauchy-schwarz): " + sqp_la_num(sy / ss_) + " and " + sqp_la_num(yy / sy));
}

// a value that is not one of the five is refused while sqp is starting up, and 'auto' tries
// the scalings and says which it chose.  once chosen, the run is the same as a run that was
// given that scaling to begin with: the trial runs are only for choosing
static void test_sqp_bfgs_initial_scaling_auto()
{
    cout << "[sqp_bfgs_initial_scaling: a bad value is refused, and 'auto' picks one and carries on with it]" << endl;
    vector<string> pars = { "x1 none relative 8.0 0.0 10.0 pg 1.0 0.0 1", "x2 none relative 7.0 0.0 10.0 pg 1.0 0.0 1" };
    auto f = [](double x1, double x2) { return (x1 - 3.0) * (x1 - 3.0) + 2.0 * (x2 - 4.0) * (x2 - 4.0) + 0.5 * x1 * x2; };
    auto model = [f](Parameters& p, Observations& obs)
    {
        obs.update_rec("OBJ", f(p.get_rec("X1"), p.get_rec("X2")));
        obs.update_rec("O2", 0.0);
    };
    RevSqpRun r_bad = rev_sqp_run("selftest_sqp_bfgsauto_a", pars, {}, {}, { "++sqp_bfgs_initial_scaling(bogus)" }, model, 1);
    CHK(!r_bad.ran, "sqp_bfgs_initial_scaling(bogus) is refused");
    string rec_bad = pest_utils::lower_cp(r_bad.rec);
    CHK((rec_bad.find("sqp_bfgs_initial_scaling") != string::npos) && (rec_bad.find("bogus") != string::npos) &&
        (rec_bad.find("starting solve for iteration") == string::npos),
        "the rec file names the option and the bad value, and no iteration started");

    int niter = 4;
    RevSqpRun r_auto = rev_sqp_run("selftest_sqp_bfgsauto_b", pars, {}, {}, { "++sqp_bfgs_initial_scaling(auto)" }, model, niter);
    CHK(r_auto.ran, "the run with sqp_bfgs_initial_scaling(auto) finishes: " + r_auto.err);
    if (!r_auto.ran)
        return;
    string rec = pest_utils::lower_cp(r_auto.rec);
    string tag = "bfgs initial scaling chosen: ";
    size_t pos = rec.find(tag);
    CHK(pos != string::npos, "the rec file says which scaling was chosen");
    if (pos == string::npos)
        return;
    string picked;
    for (size_t i = pos + tag.size(); (i < rec.size()) && (isalnum((unsigned char)rec[i]) || (rec[i] == '_')); i++)
        picked += rec[i];
    set<string> known = { "yy_sy", "sy_ss", "sy_yy", "identity" };
    CHK(known.find(picked) != known.end(), "the chosen scaling is one of the four: '" + picked + "'");
    int n_listed = 0;
    size_t tbl = rec.find("bfgs initial scaling trials");
    if (tbl != string::npos)
        for (auto& k : known)
            if (rec.find("\n   " + k, tbl) != string::npos)
                n_listed++;
    CHK(n_listed == 4, "the rec file lists a trial result for each of the four scalings, found " + to_string(n_listed));
    CHK(rec.find(tag, pos + 1) == string::npos, "the scalings are tried once in this run (only the first update scales)");
    double f0 = f(8.0, 7.0), f1 = f(r_auto.x_cur[0], r_auto.x_cur[1]);
    stringstream ss;
    ss << setprecision(8) << "the auto run takes the objective from " << f0 << " to " << f1;
    CHK(f1 < f0, ss.str());
    if (known.find(picked) == known.end())
        return;
    RevSqpRun r_fix = rev_sqp_run("selftest_sqp_bfgsauto_c", pars, {}, {}, { "++sqp_bfgs_initial_scaling(" + picked + ")" }, model, niter);
    CHK(r_fix.ran, "the run with sqp_bfgs_initial_scaling(" + picked + ") finishes: " + r_fix.err);
    if (!r_fix.ran)
        return;
    ss.str("");
    ss << setprecision(8) << "auto chose " << picked << " and ends at " << rev_vec(r_auto.x_cur) << "; a run given " << picked
       << " from the start ends at " << rev_vec(r_fix.x_cur) << ", they should be the same point";
    CHK((r_auto.x_cur - r_fix.x_cur).norm() < 1.0e-8, ss.str());
    CHK((r_auto.hess - r_fix.hess).norm() < 1.0e-8 * max(1.0, r_fix.hess.norm()),
        "and with the same hessian, diagonals " + rev_vec(r_auto.hess.diagonal()) + " and " + rev_vec(r_fix.hess.diagonal()));
}

// a small design for the gp checks: n points in m inputs in [0, 1], and a response that
// depends on the first two inputs only
static void gpsep_data(int n, int m, unsigned int seed, Eigen::MatrixXd& X, Eigen::VectorXd& Z, Eigen::MatrixXd& Xref)
{
    mt19937 rng(seed);
    auto u = [&rng]() { return (double)rng() / 4294967296.0; };
    X.resize(n, m);
    Z.resize(n);
    for (int i = 0; i < n; i++)
    {
        for (int j = 0; j < m; j++)
            X(i, j) = u();
        Z[i] = sin(4.0 * X(i, 0)) + X(i, 1) * X(i, 1) + 0.02 * (u() - 0.5);
    }
    Xref.resize(5, m);
    for (int i = 0; i < 5; i++)
        for (int j = 0; j < m; j++)
            Xref(i, j) = u();
}

// with the same lengthscale on every input, the per-input gp is the single lengthscale gp:
// same mean, variance and gradients, for all four kernels
static void test_gpsep_equal_lengthscales_match_single()
{
    cout << "[gp with a lengthscale per input: equal lengthscales give the single lengthscale gp]" << endl;
    Eigen::MatrixXd X, Xref;
    Eigen::VectorXd Z;
    gpsep_data(30, 3, 11, X, Z, Xref);
    for (GPKernel k : { GPKernel::SquaredExponential, GPKernel::Exponential, GPKernel::Matern32, GPKernel::Matern52 })
    {
        double dval = 0.4, g = 1.0e-3;
        GP one;
        one.build(X, Z, dval, g, k);
        Eigen::VectorXd m1, s1, m2, s2;
        Eigen::MatrixXd dm1, ds1, dm2, ds2;
        one.predict_lite(Xref, m1, s1, &dm1, &ds1);
        GPSep sep;
        sep.build(X, Z, k, Eigen::VectorXd::Constant(3, dval), g, vector<int>(), GPSepOptions());
        sep.predict(Xref, m2, s2, &dm2, &ds2);
        double e_mean = (m1 - m2).cwiseAbs().maxCoeff();
        double e_s2 = (s1 - s2).cwiseAbs().maxCoeff() / s1.cwiseAbs().maxCoeff();
        double e_dm = (dm1 - dm2).cwiseAbs().maxCoeff() / (1.0 + dm1.cwiseAbs().maxCoeff());
        double e_ds = (ds1 - ds2).cwiseAbs().maxCoeff() / (1.0e-6 + ds1.cwiseAbs().maxCoeff());
        stringstream ss;
        ss << gpr_kernel_to_string(k) << ": largest difference in mean " << e_mean << ", variance (relative) " << e_s2
           << ", mean gradient " << e_dm << ", variance gradient " << e_ds;
        CHK((e_mean < 1.0e-7) && (e_s2 < 1.0e-7) && (e_dm < 1.0e-6) && (e_ds < 1.0e-6), ss.str());
        CHK(!sep.get_fit().estimated, gpr_kernel_to_string(k) + ": given lengthscales are reported as not estimated");
    }
}

// the gradient the search uses, against central differences of the same function, for every
// kernel and every prior
static void test_gpsep_likelihood_gradient()
{
    cout << "[gp with a lengthscale per input: likelihood gradient matches finite differences]" << endl;
    Eigen::MatrixXd X, Xref;
    Eigen::VectorXd Z;
    gpsep_data(25, 3, 5, X, Z, Xref);
    Eigen::VectorXd t(3);
    for (GPKernel k : { GPKernel::SquaredExponential, GPKernel::Exponential, GPKernel::Matern32, GPKernel::Matern52 })
        for (GPSepPrior pr : { GPSepPrior::None, GPSepPrior::Gamma, GPSepPrior::Shrink })
        {
            GPSepOptions opts;
            opts.prior = pr;
            opts.shrink = 2.0;
            opts.max_iter = 1;
            GPSep sep;
            // one search iteration, so the priors are set up; the point checked is our own
            sep.build(X, Z, k, Eigen::VectorXd(), 1.0e-3, vector<int>(), opts);
            t << log(0.3), log(0.8), log(1.5);
            Eigen::VectorXd grad, none;
            sep.objective(t, &grad);
            // central differences at three step sizes, keeping the closest for each lengthscale.
            // the exponential kernel needs the larger steps: round-off in a point's distance to
            // itself moves its likelihood by about 1e-9, which a step of 1e-5 turns into 1e-4
            double worst = 0.0;
            for (int j = 0; j < 3; j++)
            {
                double best = numeric_limits<double>::max();
                for (double h : { 1.0e-5, 1.0e-4, 1.0e-3 })
                {
                    Eigen::VectorXd tp = t, tm = t;
                    tp[j] += h;
                    tm[j] -= h;
                    double fd = (sep.objective(tp, nullptr) - sep.objective(tm, nullptr)) / (2.0 * h);
                    best = min(best, fabs(fd - grad[j]) / (1.0 + fabs(fd)));
                }
                worst = max(worst, best);
            }
            stringstream ss;
            ss << gpr_kernel_to_string(k) << ", prior " << gpr_sep_prior_to_string(pr)
               << ": largest gradient mismatch " << worst;
            // measured: 1.2e-5 at worst for the exponential kernel (the round-off above), under 1e-5 for the rest
            CHK(worst < ((k == GPKernel::Exponential) ? 1.0e-4 : 1.0e-5), ss.str());
        }
}

// the response uses inputs 1 and 2 only.  the estimated lengthscale of input 3 comes out far
// longer than the other two, and the fit is at least as good as the single lengthscale fit
static void test_gpsep_unused_input_gets_long_lengthscale()
{
    cout << "[gp with a lengthscale per input: an input the response does not use gets a long lengthscale]" << endl;
    Eigen::MatrixXd X, Xref;
    Eigen::VectorXd Z;
    gpsep_data(60, 3, 3, X, Z, Xref);
    for (GPSepPrior pr : { GPSepPrior::None, GPSepPrior::Gamma, GPSepPrior::Shrink })
    {
        GPSepOptions opts;
        opts.prior = pr;
        GPSep sep;
        sep.build(X, Z, GPKernel::SquaredExponential, Eigen::VectorXd(), 0.0, vector<int>(), opts);
        const GPSepFit& f = sep.get_fit();
        Eigen::VectorXd d = sep.get_d();
        Eigen::VectorXd mean, s2;
        sep.predict(Xref, mean, s2);
        stringstream ss;
        ss << "prior " << gpr_sep_prior_to_string(pr) << ": lengthscales " << d[0] << ", " << d[1] << ", " << d[2]
           << "; log likelihood " << f.llik << " (single lengthscale " << f.llik_iso << "), " << f.n_iter
           << " iterations, " << f.n_eval << " evaluations, nugget " << sep.get_g();
        CHK(f.estimated && f.converged && mean.allFinite() && s2.allFinite(), ss.str() + " - estimated and converged");
        // the gamma prior pulls long lengthscales back: 5.2 against 2.5 for the next longest here,
        // where the other two priors give more than 5 times
        double fac = (pr == GPSepPrior::Gamma) ? 1.5 : 5.0;
        ss << " - input 3 at least " << fac << " times longer";
        CHK(d[2] > fac * max(d[0], d[1]), ss.str());
        CHK(f.llik > f.llik_iso, "prior " + gpr_sep_prior_to_string(pr) + ": better than the single lengthscale fit");
    }
}

// a category input: for a 0/1 input the flag changes nothing, and for an input with three
// levels only "same or different" matters, so renaming the levels changes nothing
// bounds given for the single lengthscale replace the ones from the design, the prior follows
// the upper bound, and leaving them out changes nothing
static void test_gp_lengthscale_bounds()
{
    cout << "[gp: bounds given for the single lengthscale]" << endl;
    Eigen::MatrixXd X, Xref;
    Eigen::VectorXd Z;
    gpsep_data(40, 3, 11, X, Z, Xref);
    for (GPKernel k : { GPKernel::SquaredExponential, GPKernel::Matern52 })
    {
        string kn = gpr_kernel_to_string(k);
        GPPrior base = GPutils::darg(0.0, X, k);
        GPPrior same = GPutils::darg(0.0, X, k, 1000, 0.0, 0.0);
        CHK(same.min == base.min && same.max == base.max && same.start == base.start && same.ab1 == base.ab1,
            kn + ": no bounds given is the same as before");

        GPPrior wide = GPutils::darg(0.0, X, k, 1000, 0.0, 4.0 * base.max);
        CHK(wide.max == 4.0 * base.max && wide.min == base.min, kn + ": d_max replaces the upper bound only");
        CHK(abs(wide.ab1 * wide.max - base.ab1 * base.max) < 1.0e-12 * base.ab1 * base.max,
            kn + ": the prior rate follows the upper bound");
        GPPrior lo = GPutils::darg(0.0, X, k, 1000, 2.0 * base.start, 0.0);
        CHK(lo.min == 2.0 * base.start && lo.max == base.max && lo.start == lo.min,
            kn + ": d_min replaces the lower bound and the start moves inside it");

        bool threw = false;
        try { GPutils::darg(0.0, X, k, 1000, 2.0 * base.max, 0.0); }
        catch (const exception&) { threw = true; }
        CHK(threw, kn + ": a lower bound above the upper bound is refused");

        // the estimate with the design's bounds, then with an upper bound below that estimate
        GPPrior gpri = GPutils::garg(1.0e-3, Z);
        GP free_gp;
        free_gp.build(X, Z, base.start, gpri.start, k);
        GPutils::optimize_parameters(free_gp, base, gpri, 0);
        double d_free = free_gp.get_d();
        double cap = 0.5 * d_free;
        if (cap > base.min)
        {
            GPPrior tight = GPutils::darg(0.0, X, k, 1000, 0.0, cap);
            GP capped;
            capped.build(X, Z, tight.start, gpri.start, k);
            GPutils::optimize_parameters(capped, tight, gpri, 0);
            stringstream ss;
            ss << kn << ": the estimate stays at or below a d_max of " << cap << " (free estimate " << d_free
               << "), got " << capped.get_d();
            CHK(capped.get_d() <= cap * (1.0 + 1.0e-10) && capped.get_d() >= tight.min, ss.str());
        }
        else
            CHK(false, kn + ": test setup: the free estimate is too close to the lower bound to cap");
    }
}

static void test_gpsep_category_input()
{
    cout << "[gp with a lengthscale per input: category inputs]" << endl;
    Eigen::MatrixXd X, Xref;
    Eigen::VectorXd Z;
    gpsep_data(30, 2, 7, X, Z, Xref);
    Eigen::VectorXd dfix(2);
    dfix << 0.5, 0.7;
    for (GPKernel k : { GPKernel::SquaredExponential, GPKernel::Matern52 })
    {
        // input 2 as 0/1
        Eigen::MatrixXd Xb = X, Xrb = Xref;
        for (int i = 0; i < Xb.rows(); i++)
            Xb(i, 1) = (X(i, 1) > 0.5) ? 1.0 : 0.0;
        for (int i = 0; i < Xrb.rows(); i++)
            Xrb(i, 1) = (Xref(i, 1) > 0.5) ? 1.0 : 0.0;
        GPSep plain, flagged;
        plain.build(Xb, Z, k, dfix, 1.0e-3, vector<int>(), GPSepOptions());
        flagged.build(Xb, Z, k, dfix, 1.0e-3, vector<int>{ 0, 1 }, GPSepOptions());
        Eigen::VectorXd m1, s1, m2, s2;
        Eigen::MatrixXd dm2, ds2;
        plain.predict(Xrb, m1, s1);
        flagged.predict(Xrb, m2, s2, &dm2, &ds2);
        stringstream ss;
        ss << gpr_kernel_to_string(k) << ": 0/1 input, flagged against not flagged, largest difference in mean "
           << (m1 - m2).cwiseAbs().maxCoeff() << ", variance " << (s1 - s2).cwiseAbs().maxCoeff();
        CHK(((m1 - m2).cwiseAbs().maxCoeff() < 1.0e-8) && ((s1 - s2).cwiseAbs().maxCoeff() < 1.0e-8), ss.str());
        CHK((dm2.col(1).cwiseAbs().maxCoeff() == 0.0) && (ds2.col(1).cwiseAbs().maxCoeff() == 0.0) &&
            (dm2.col(0).cwiseAbs().maxCoeff() > 0.0),
            gpr_kernel_to_string(k) + ": gradients are zero for the category input and not for the other");

        // input 2 with three levels, under two sets of names
        Eigen::MatrixXd Xa = X, Xc = X, Xra = Xref, Xrc = Xref;
        auto level = [](double v) { return (v < 0.33) ? 0 : ((v < 0.66) ? 1 : 2); };
        double names_a[3] = { 0.0, 1.0, 5.0 }, names_c[3] = { 7.0, 3.0, 9.0 };
        for (int i = 0; i < X.rows(); i++)
        {
            Xa(i, 1) = names_a[level(X(i, 1))];
            Xc(i, 1) = names_c[level(X(i, 1))];
        }
        for (int i = 0; i < Xref.rows(); i++)
        {
            Xra(i, 1) = names_a[level(Xref(i, 1))];
            Xrc(i, 1) = names_c[level(Xref(i, 1))];
        }
        GPSep ga, gc;
        ga.build(Xa, Z, k, dfix, 1.0e-3, vector<int>{ 0, 1 }, GPSepOptions());
        gc.build(Xc, Z, k, dfix, 1.0e-3, vector<int>{ 0, 1 }, GPSepOptions());
        ga.predict(Xra, m1, s1);
        gc.predict(Xrc, m2, s2);
        ss.str("");
        ss << gpr_kernel_to_string(k) << ": three levels renamed, largest difference in mean "
           << (m1 - m2).cwiseAbs().maxCoeff() << ", variance " << (s1 - s2).cwiseAbs().maxCoeff();
        CHK(((m1 - m2).cwiseAbs().maxCoeff() < 1.0e-8) && ((s1 - s2).cwiseAbs().maxCoeff() < 1.0e-8), ss.str());
    }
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
    run_test(test_init_value_bound_rounding, "test_init_value_bound_rounding");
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
    run_test(test_maha_pdc_dense, "test_maha_pdc_dense");
    run_test(test_maha_pdc_false_flag_rate, "test_maha_pdc_false_flag_rate");
    run_test(test_maha_pdc_attribution, "test_maha_pdc_attribution");
    run_test(test_maha_pdc_stress, "test_maha_pdc_stress");
    run_test(test_maha_pdc_noise_needed, "test_maha_pdc_noise_needed");
    run_test(test_maha_pdc_ies, "test_maha_pdc_ies");
    run_test(test_maha_pdc_profile_temp, "test_maha_pdc_profile_temp");
    run_test(test_shared_fixed_transform, "test_shared_fixed_transform");
    run_test(test_pi_constraint_log_dec_var, "test_pi_constraint_log_dec_var");
    run_test(test_tied_effective_bounds, "test_tied_effective_bounds");
    run_test(test_chglim_fixed_zero, "test_chglim_fixed_zero");
    run_test(test_bound_tolerance_units, "test_bound_tolerance_units");
    run_test(test_base_fixed_model_space, "test_base_fixed_model_space");
    run_test(test_replace_fixed_wipes_others, "test_replace_fixed_wipes_others");
    run_test(test_scale_zero_accepted, "test_scale_zero_accepted");
    run_test(test_unc_std_multiplier, "test_unc_std_multiplier");
    run_test(test_empirical_prior_variance, "test_empirical_prior_variance");
    run_test(test_stack_gt_offset_sign, "test_stack_gt_offset_sign");
#ifndef _WIN32
    run_test(test_serial_stopped_run, "test_serial_stopped_run");
#endif
    run_test(test_panther_stop_batch_cleared, "test_panther_stop_batch_cleared");
#ifndef _WIN32
    run_test(test_panther_missed_pings, "test_panther_missed_pings");
    run_test(test_panther_drop_after_missed_pings, "test_panther_drop_after_missed_pings");
    run_test(test_panther_partial_message, "test_panther_partial_message");
    run_test(test_serial_wait_cpu, "test_serial_wait_cpu");
#endif
    run_test(test_secondary_marker_after_line_advance, "test_secondary_marker_after_line_advance");
    run_test(test_csv_dup_real_names, "test_csv_dup_real_names");
    run_test(test_csv_by_vars_unknown_row, "test_csv_by_vars_unknown_row");
    run_test(test_ctl_comment_line_position, "test_ctl_comment_line_position");
    run_test(test_sbx_second_child, "test_sbx_second_child");
    run_test(test_simplex_reflection, "test_simplex_reflection");
    run_test(test_mou_child_fixed_info, "test_mou_child_fixed_info");
    run_test(test_mou_non_dec_var_bounds, "test_mou_non_dec_var_bounds");
    run_test(test_glm_prior_normal_form, "test_glm_prior_normal_form");
    run_test(test_glm_set_pars_keeps_old_obs, "test_glm_set_pars_keeps_old_obs");
    run_test(test_opt_ext_var_column_order, "test_opt_ext_var_column_order");
    run_test(test_morris_step_direction, "test_morris_step_direction");
    run_test(test_da_weight_table_noise, "test_da_weight_table_noise");
    run_test(test_center_on_dropped_weights, "test_center_on_dropped_weights");
    run_test(test_mda_localizer_full_solution, "test_mda_localizer_full_solution");
    run_test(test_multimodal_weight_rows, "test_multimodal_weight_rows");
#ifndef _WIN32
    run_test(test_matrix_del_rows, "test_matrix_del_rows");
#endif
    run_test(test_double_is_invalid, "test_double_is_invalid");
    run_test(test_filemanager_failed_open, "test_filemanager_failed_open");
    run_test(test_sqp_pi_objective_subset, "test_sqp_pi_objective_subset");
    run_test(test_opt_hotstart_stack_runs, "test_opt_hotstart_stack_runs");
    run_test(test_glm_restart_upgrade_runs, "test_glm_restart_upgrade_runs");
    run_test(test_center_on_real_dropped, "test_center_on_real_dropped");
    run_test(test_sqp_seek_ies_ensemble_hessian, "test_sqp_seek_ies_ensemble_hessian");
    run_test(test_rev_svd_maxsing, "test_rev_svd_maxsing");
    run_test(test_rev_unc_cov_block, "test_rev_unc_cov_block");
    run_test(test_rev_prior_pred_var_order, "test_rev_prior_pred_var_order");
    run_test(test_rev_obscov_zero_weight_std, "test_rev_obscov_zero_weight_std");
    run_test(test_rev_to_unc_roundtrip, "test_rev_to_unc_roundtrip");
    run_test(test_rev_mat_ascii_roundtrip, "test_rev_mat_ascii_roundtrip");
    run_test(test_rev_rm_fixed_cursor, "test_rev_rm_fixed_cursor");
    run_test(test_rev_rm_semi_cursor, "test_rev_rm_semi_cursor");
    run_test(test_rev_rm_semi_whole_number, "test_rev_rm_semi_whole_number");
    run_test(test_rev_rm_free_ends_at_marker, "test_rev_rm_free_ends_at_marker");
    run_test(test_rev_rm_tab_instruction, "test_rev_rm_tab_instruction");
    run_test(test_rev_rm_tpl_squeeze_exponent, "test_rev_rm_tpl_squeeze_exponent");
    run_test(test_rev_rm_failed_run_stored_once, "test_rev_rm_failed_run_stored_once");
#ifndef _WIN32
    run_test(test_rev_rm_panther_restart_failed_file, "test_rev_rm_panther_restart_failed_file");
    run_test(test_rev_rm_panther_stale_partial, "test_rev_rm_panther_stale_partial");
#endif
    run_test(test_rev_util_std_normal_zero_draw, "test_rev_util_std_normal_zero_draw");
    run_test(test_rev_util_tie_by_group_zero, "test_rev_util_tie_by_group_zero");
    run_test(test_rev_util_pi_continuation, "test_rev_util_pi_continuation");
    run_test(test_rev_util_pi_log_named_par, "test_rev_util_pi_log_named_par");
    run_test(test_rev_util_orgfmt_big_index, "test_rev_util_orgfmt_big_index");
    run_test(test_rev_util_bool_arg_short_forms, "test_rev_util_bool_arg_short_forms");
    run_test(test_rev_util_parchglim_check, "test_rev_util_parchglim_check");
    run_test(test_rev_glm_facorig_proposed_value, "test_rev_glm_facorig_proposed_value");
    run_test(test_rev_glm_nphinored_count, "test_rev_glm_nphinored_count");
    run_test(test_rev_glm_nrelpar_count, "test_rev_glm_nrelpar_count");
    run_test(test_rev_glm_phiredstp_scale, "test_rev_glm_phiredstp_scale");
    run_test(test_rev_glm_ident_lambda, "test_rev_glm_ident_lambda");
    run_test(test_rev_glm_split_slope_sign, "test_rev_glm_split_slope_sign");
    run_test(test_rev_glm_inctyp_rel_to_max, "test_rev_glm_inctyp_rel_to_max");
    run_test(test_rev_opt_equality_row_bounds, "test_rev_opt_equality_row_bounds");
    run_test(test_rev_opt_dec_var_change_convergence, "test_rev_opt_dec_var_change_convergence");
    run_test(test_rev_opt_est_obs_ext_var_order, "test_rev_opt_est_obs_ext_var_order");
    run_test(test_rev_sen_sum_of_prod_missing, "test_rev_sen_sum_of_prod_missing");
    run_test(test_rev_sen_morris_last_run_obs_stats, "test_rev_sen_morris_last_run_obs_stats");
    run_test(test_rev_sen_morris_raw_column_order, "test_rev_sen_morris_raw_column_order");
    run_test(test_rev_opt_stack_risk_index_mirror, "test_rev_opt_stack_risk_index_mirror");
    run_test(test_rev_mou_spea2_raw_fitness, "test_rev_mou_spea2_raw_fitness");
    run_test(test_rev_mou_crowding_pi_objective, "test_rev_mou_crowding_pi_objective");
    run_test(test_rev_mou_crowding_constant_objective, "test_rev_mou_crowding_constant_objective");
    run_test(test_rev_mou_spea2_duplicate_fitness, "test_rev_mou_spea2_duplicate_fitness");
    run_test(test_rev_mou_selection_order, "test_rev_mou_selection_order");
    run_test(test_rev_mou_spea2_truncation, "test_rev_mou_spea2_truncation");
    run_test(test_rev_mou_pso_pbest, "test_rev_mou_pso_pbest");
    run_test(test_rev_mou_summary_fitness_columns, "test_rev_mou_summary_fitness_columns");
    run_test(test_rev_da_noniter_state_update_kept, "test_rev_da_noniter_state_update_kept");
    run_test(test_rev_ies_mda_rejected_alpha, "test_rev_ies_mda_rejected_alpha");
    run_test(test_rev_da_weight_table_alone, "test_rev_da_weight_table_alone");
    run_test(test_rev_ies_weight_phi_by_name, "test_rev_ies_weight_phi_by_name");
    run_test(test_rev_ies_reinflate_factor_sign, "test_rev_ies_reinflate_factor_sign");
    run_test(test_rev_ies_reinflate_variance, "test_rev_ies_reinflate_variance");
    run_test(test_rev_da_obs_table_noise, "test_rev_da_obs_table_noise");
    run_test(test_rev_solve_enif_graph_precision, "test_rev_solve_enif_graph_precision");
    run_test(test_rev_solve_mm_weight_sum_scale, "test_rev_solve_mm_weight_sum_scale");
    run_test(test_rev_solve_mm_localized_centering, "test_rev_solve_mm_localized_centering");
    run_test(test_ies_mm_loc_block_matches_restricted_obs, "test_ies_mm_loc_block_matches_restricted_obs");
    run_test(test_ies_mm_loc_cut_off_par_unmoved, "test_ies_mm_loc_cut_off_par_unmoved");
    run_test(test_ies_mm_loc_local_group_is_own_cluster, "test_ies_mm_loc_local_group_is_own_cluster");
    run_test(test_ies_mm_loc_threads_order_combine, "test_ies_mm_loc_threads_order_combine");
    run_test(test_ies_mm_loc_two_answer_run, "test_ies_mm_loc_two_answer_run");
    run_test(test_ies_mm_autoadaloc_run, "test_ies_mm_autoadaloc_run");
    run_test(test_rev_ens_rescov_scaling, "test_rev_ens_rescov_scaling");
    run_test(test_rev_ens_unordered_fixed_scale, "test_rev_ens_unordered_fixed_scale");
    run_test(test_rev_ens_chglim_norm_map, "test_rev_ens_chglim_norm_map");
    run_test(test_rev_ens_moment_std, "test_rev_ens_moment_std");
    run_test(test_rev_ens_autoadaloc_bg_columns, "test_rev_ens_autoadaloc_bg_columns");
    run_test(test_rev_ens_append_rows_col_order, "test_rev_ens_append_rows_col_order");
    run_test(test_rev_sqp_maximize_direction, "test_rev_sqp_maximize_direction");
    run_test(test_rev_sqp_null_space_two_constraints, "test_rev_sqp_null_space_two_constraints");
    run_test(test_rev_sqp_null_space_range_sign, "test_rev_sqp_null_space_range_sign");
    run_test(test_rev_sqp_direct_multiplier_sign, "test_rev_sqp_direct_multiplier_sign");
    run_test(test_rev_sqp_bfgs_initial_scale, "test_rev_sqp_bfgs_initial_scale");
    run_test(test_rev_sqp_bfgs_powell_damping, "test_rev_sqp_bfgs_powell_damping");
    run_test(test_rev_sqp_constrained_trust_region, "test_rev_sqp_constrained_trust_region");
    run_test(test_rev_sqp_dogleg_cauchy, "test_rev_sqp_dogleg_cauchy");
    run_test(test_rev_sqp_trust_region_rho, "test_rev_sqp_trust_region_rho");
    run_test(test_rev_sqp_null_space_multiplier_scale, "test_rev_sqp_null_space_multiplier_scale");
    run_test(test_rev_sqp_step_after_bounds, "test_rev_sqp_step_after_bounds");
    run_test(test_rev_sqp_reset_hessian_every, "test_rev_sqp_reset_hessian_every");
    run_test(test_rev_sqp_filter_negative_objective, "test_rev_sqp_filter_negative_objective");
    run_test(test_rev_sqp_pi_constraint_in_working_set, "test_rev_sqp_pi_constraint_in_working_set");
    run_test(test_sqp_ensemble_file_formats, "test_sqp_ensemble_file_formats");
    run_test(test_sqp_la_kkt_matches_dense, "test_sqp_la_kkt_matches_dense");
    run_test(test_sqp_la_kkt_scaling_and_unconstrained, "test_sqp_la_kkt_scaling_and_unconstrained");
    run_test(test_sqp_la_kkt_repeated_constraint, "test_sqp_la_kkt_repeated_constraint");
    run_test(test_sqp_la_multiplier_sign, "test_sqp_la_multiplier_sign");
    run_test(test_sqp_la_bfgs_properties, "test_sqp_la_bfgs_properties");
    run_test(test_sqp_la_dogleg_properties, "test_sqp_la_dogleg_properties");
    run_test(test_sqp_la_constrained_tr_matches_kkt, "test_sqp_la_constrained_tr_matches_kkt");
    run_test(test_sqp_la_predicted_reduction, "test_sqp_la_predicted_reduction");
    run_test(test_sqp_la_kkt_and_bfgs_together, "test_sqp_la_kkt_and_bfgs_together");
    run_test(test_sqp_la_maximise_mirrors_minimise, "test_sqp_la_maximise_mirrors_minimise");
    run_test(test_sqp_la_maximise_mirrors_minimise_grid, "test_sqp_la_maximise_mirrors_minimise_grid");
    run_test(test_sqp_pi_constraint_log_term_refused_at_start, "test_sqp_pi_constraint_log_term_refused_at_start");
    run_test(test_sqp_bfgs_initial_scaling_values, "test_sqp_bfgs_initial_scaling_values");
    run_test(test_sqp_bfgs_initial_scaling_auto, "test_sqp_bfgs_initial_scaling_auto");
    run_test(test_gpsep_equal_lengthscales_match_single, "test_gpsep_equal_lengthscales_match_single");
    run_test(test_gpsep_likelihood_gradient, "test_gpsep_likelihood_gradient");
    run_test(test_gpsep_unused_input_gets_long_lengthscale, "test_gpsep_unused_input_gets_long_lengthscale");
    run_test(test_gpsep_category_input, "test_gpsep_category_input");
    run_test(test_gp_lengthscale_bounds, "test_gp_lengthscale_bounds");
    cout << "\npestpp-selftest: " << (g_fail == 0 ? "PASS" : "FAIL")
         << " (" << (g_total - g_fail) << "/" << g_total << " checks)" << endl;
    return g_fail == 0 ? 0 : 1;
}
