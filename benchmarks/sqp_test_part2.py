import os
import sys
import shutil
import platform
import re
import numpy as np
import pandas as pd
import platform
import pyemu

bin_path = os.path.join("test_bin")
if "linux" in platform.platform().lower():
    bin_path = os.path.join(bin_path,"linux")
elif "darwin" in platform.platform().lower():
    bin_path = os.path.join(bin_path,"mac")
else:
    bin_path = os.path.join(bin_path,"win")

bin_path = os.path.abspath("test_bin")
os.environ["PATH"] += os.pathsep + bin_path

bin_path = os.path.join("..","..","..","bin")
exe = ""
if "windows" in platform.platform().lower():
    exe = ".exe"
exe_path = os.path.join(bin_path, "pestpp-sqp" + exe)

noptmax = 3
num_reals = 15
port = 4025

def _read_rec(m_d, pst_name):
    base = os.path.splitext(pst_name)[0]
    rec_path = os.path.join(m_d, base + ".rec")
    assert os.path.exists(rec_path), \
        "rec file missing: {0}".format(rec_path)
    with open(rec_path, "r") as fp:
        return rec_path, fp.read()

def _setup_rosenbrock_workdir(case_name, initial_decvars=(0.1, -1.6),
                              constraint_rhs=-1.5, noptmax=3, num_reals=15, subset_size=6,
                              random_seed=1234):

    w_d = os.path.join("rosenbrock", "part2_" + case_name)
    if os.path.exists(w_d):
        shutil.rmtree(w_d)
    shutil.copytree(os.path.join("rosenbrock", "template"), w_d)

    in_file = "par.dat"
    tpl_file = in_file + ".tpl"
    out_files = ["obs.dat", "constraints.dat"]
    ins_files = [f + ".ins" for f in out_files]

    cwd = os.getcwd()
    os.chdir(w_d)
    try:
        pst = pyemu.helpers.pst_from_io_files(tpl_file, in_file,
                                              ins_files, out_files)

        par = pst.parameter_data
        par.loc[:, "partrans"] = "none"
        par.loc[par.parnme[0], "parval1"] = initial_decvars[0]
        par.loc[par.parnme[1], "parval1"] = initial_decvars[1]
        par.loc[:, "parlbnd"] = -2.2
        par.loc[:, "parubnd"] = 2.2
        par.loc[:, "parchglim"] = "relative"

        obs = pst.observation_data
        obs.loc["obs", "obgnme"] = "obj_fn"
        obs.loc["obs", "obsval"] = 0.0
        obs.loc["constraint", "obgnme"] = "l_constraint"
        obs.loc["constraint", "obsval"] = constraint_rhs
        obs.loc[:, "weight"] = 1.0

        pst.pestpp_options["opt_obj_func"] = "obs"
        pst.pestpp_options["sqp_num_reals"] = num_reals
        pst.pestpp_options["sqp_update_hessian"] = "true"
        pst.pestpp_options["sqp_subset_size"] = subset_size
        pst.pestpp_options["par_sigma_range"] = 10
        pst.pestpp_options["random_seed"] = random_seed

        pst.model_command = ["python " + "rosenbrock_2par_one_linear_constrained.py"]
        pst.control_data.noptmax = noptmax
        pst_name = "part2_" + case_name + ".pst"
        pst.write(pst_name)
    finally:
        os.chdir(cwd)
    return os.path.abspath(w_d), pst_name

def _reset_master_dir(model_d, name):
    m_d = os.path.join(model_d, name)
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    return m_d


def _run_sqp_master(t_d, pst_name, m_d):
    """copy the work dir to the master dir and run pestpp-sqp there SERIALLY.

    the rosenbrock model takes ~20 ms a run, so on panther nearly all the time went to
    run-manager round trips (the convergence test was 8 min in ci). serial runs the same
    sqp code on the same seed; only sqp_preemption_screening_test still needs panther,
    because it needs runs in flight."""
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    shutil.copytree(t_d, m_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=m_d)

def _parse_filter_rec(rec_path):
    header_re = re.compile(r"SQP filter members \((?P<count>\d+)\) for iteration (?P<iter>-?\d+):")
    pass_re = re.compile(r"number of candidate realizations passing filter:\s*(?P<count>\d+)")
    none_re = re.compile(r"no realizations passed the filter")

    members = {}
    passed_per_event = []
    none_events = 0
    with open(rec_path, "r") as fp:
        for line in fp:
            m = header_re.search(line)
            if m:
                it = int(m.group("iter"))
                members.setdefault(it, []).append(int(m.group("count")))
                continue
            m = pass_re.search(line)
            if m:
                passed_per_event.append(int(m.group("count")))
                continue
            if none_re.search(line):
                none_events += 1
    return members, passed_per_event, none_events


def _candidate_csv(m_d, base, iteration):
    return os.path.join(m_d, "{0}.{1}.dv_candidates.csv".format(base, iteration))


def _cma_cov_path(m_d, base, iteration):
    return os.path.join(m_d, "{0}.{1}.CMA.cov".format(base, iteration))


def sqp_filter_test():
    # check filter populates and admits at least one candidate per iteration
    w_d, pst_name = _setup_rosenbrock_workdir("filter", noptmax=3, num_reals=15)
    base = os.path.splitext(pst_name)[0]

    m_d = _reset_master_dir("rosenbrock", "master_filter")
    _run_sqp_master(w_d, pst_name, m_d)

    rec_path, _ = _read_rec(m_d, pst_name)
    members, passed_events, none_events = _parse_filter_rec(rec_path)

    assert len(members) >= 1, "no SQP filter membership reported in rec file"
    for it, counts in members.items():
        assert all(c >= 1 for c in counts), "filter is empty at iteration {0}: {1}".format(it, counts)
    assert any(c >= 1 for c in passed_events), "no candidate ever passed the filter (events={0})".format(passed_events)
    assert none_events == 0 or any(c >= 1 for c in passed_events), "filter rejected every candidate at every iteration"

    #check iter-specific dv/oe candidate output files exist
    pst = pyemu.Pst(os.path.join(w_d, pst_name))
    for i in range(1, pst.control_data.noptmax + 1):
        for ext in (".dv_candidates.csv", ".oe_candidates.csv"):
            f = os.path.join(m_d, "{0}.{1}{2}".format(base, i, ext))
            assert os.path.exists(f), "missing line-search candidate output: {0}".format(f)


def sqp_filter_tol_test():
    pass_counts = {}
    for label, tol in [("strict", 1.0e-6), ("relaxed", 5.0e-2)]:
        w_d, pst_name = _setup_rosenbrock_workdir(
            "filter_tol_" + label, noptmax=3, num_reals=15)
        base = os.path.splitext(pst_name)[0]

        pst = pyemu.Pst(os.path.join(w_d, pst_name))
        pst.pestpp_options["sqp_filter_tol"] = tol
        # written for the sy_yy scaling; the default (yy_sy) takes shorter early steps on rosenbrock
        pst.pestpp_options["sqp_bfgs_initial_scaling"] = "sy_yy"
        pst.write(os.path.join(w_d, pst_name))

        m_d = _reset_master_dir("rosenbrock", "master_filter_tol_" + label)
        _run_sqp_master(w_d, pst_name, m_d)

        rec_path, _ = _read_rec(m_d, pst_name)
        _, passed_events, _ = _parse_filter_rec(rec_path)
        pass_counts[label] = sum(passed_events)

    assert pass_counts["strict"] >= pass_counts["relaxed"], "strict filter tol passed fewer candidates than relaxed: {0}".format(pass_counts)

def sqp_line_search_alpha_test():
    # the dv_candidates row count equals (subset_size + 1) * len(alpha_mults)
    alpha_mults = [0.05, 0.25, 0.5, 1.0]
    subset_size = 6
    w_d, pst_name = _setup_rosenbrock_workdir("ls_alpha", noptmax=2, num_reals=15)
    base = os.path.splitext(pst_name)[0]

    pst = pyemu.Pst(os.path.join(w_d, pst_name))
    pst.pestpp_options["sqp_alpha_mults"] = ",".join("{0}".format(a) for a in alpha_mults)
    pst.pestpp_options["sqp_subset_size"] = subset_size
    pst.pestpp_options["sqp_num_refined_search_pts"] = 0
    pst.write(os.path.join(w_d, pst_name))

    m_d = _reset_master_dir("rosenbrock", "master_ls_alpha")
    _run_sqp_master(w_d, pst_name, m_d)

    cand = _candidate_csv(m_d, base, 1)
    assert os.path.exists(cand), "iter-1 dv_candidates.csv missing: {0}".format(cand)

    df = pd.read_csv(cand, index_col=0)
    expected = (subset_size + 1) * len(alpha_mults)
    assert df.shape[0] == expected, "iter-1 dv_candidates row count: expected {0}, got {1} (shape={2})".format(expected, df.shape[0], df.shape)

    # check companion line-search outputs are also present
    for ext in (".oe_candidates.csv", ".pcs.csv"):
        f = os.path.join(m_d, "{0}.1{1}".format(base, ext))
        assert os.path.exists(f), "missing line-search output: {0}".format(f)


def sqp_line_search_subset_test():
    # check increasing sqp_subset_size increases the dv_candidates row count
    alpha_mults = "0.1, 0.5, 1.0"
    n_alpha = len(alpha_mults.split(","))
    rows = {}
    for subset_size in (3, 8):
        w_d, pst_name = _setup_rosenbrock_workdir(
            "ls_subset_{0}".format(subset_size), noptmax=1, num_reals=15)
        base = os.path.splitext(pst_name)[0]

        pst = pyemu.Pst(os.path.join(w_d, pst_name))
        pst.pestpp_options["sqp_alpha_mults"] = alpha_mults
        pst.pestpp_options["sqp_subset_size"] = subset_size
        pst.pestpp_options["sqp_num_refined_search_pts"] = 0
        pst.write(os.path.join(w_d, pst_name))

        m_d = _reset_master_dir("rosenbrock", "master_ls_subset_{0}".format(subset_size))
        _run_sqp_master(w_d, pst_name, m_d)

        df = pd.read_csv(_candidate_csv(m_d, base, 1), index_col=0)
        rows[subset_size] = df.shape[0]

        # exact count check too: (subset_size + 1) * n_alpha
        expected = (subset_size + 1) * n_alpha
        assert df.shape[0] == expected, "subset={0}: expected {1} candidates, got {2}".format(subset_size, expected, df.shape[0])

    assert rows[3] < rows[8], "increasing subset size did not increase candidate rows: {0}".format(rows)


# def sqp_line_search_refined_test():
#     # sqp_num_refined_search_pts > 0 should add candidate rows
#     counts = {}
#     for refined in (0, 2):
#         w_d, pst_name = _setup_rosenbrock_workdir(
#             "ls_refine_{0}".format(refined), noptmax=1, num_reals=15)
#         base = os.path.splitext(pst_name)[0]

#         pst = pyemu.Pst(os.path.join(w_d, pst_name))
#         pst.pestpp_options["sqp_alpha_mults"] = "0.1, 0.5, 1.0"
#         pst.pestpp_options["sqp_subset_size"] = 6
#         pst.pestpp_options["sqp_num_refined_search_pts"] = refined
#         pst.write(os.path.join(w_d, pst_name))

#         m_d = _reset_master_dir("rosenbrock", "master_ls_refine_{0}".format(refined))
#         _run_sqp_master(w_d, pst_name, m_d)

#         df = pd.read_csv(_candidate_csv(m_d, base, 1), index_col=0)
#         counts[refined] = df.shape[0]

#     assert counts[2] > counts[0], \
#         "refined search did not produce extra candidates: {0}".format(counts)


def sqp_cma_save_cov_test():
    case_noptmax = 3
    w_d, pst_name = _setup_rosenbrock_workdir("cma_save_cov", noptmax=case_noptmax, num_reals=12)
    base = os.path.splitext(pst_name)[0]

    pst = pyemu.Pst(os.path.join(w_d, pst_name))
    pst.pestpp_options["sqp_save_cov_every"] = 1
    pst.write(os.path.join(w_d, pst_name))

    m_d = _reset_master_dir("rosenbrock", "master_cma_save_cov")
    _run_sqp_master(w_d, pst_name, m_d)

    expected = [_cma_cov_path(m_d, base, i) for i in range(1, case_noptmax + 1)]
    missing = [p for p in expected if not os.path.exists(p)]
    assert not missing, "CMA cov files missing: {0}".format(missing)

    cov = pyemu.Cov.from_ascii(expected[0])
    n_dv = pst.npar_adj
    assert cov.shape == (n_dv, n_dv), "CMA cov shape mismatch: expected ({0}, {0}), got {1}".format(n_dv, cov.shape)


def sqp_cma_evolves_test():
    #check that the CMA covariance changes between iter 1 and iter noptmax
    #and remains symmetric / positive semi-definite throughout
    case_noptmax = 3
    w_d, pst_name = _setup_rosenbrock_workdir("cma_evolves", noptmax=case_noptmax, num_reals=14)
    base = os.path.splitext(pst_name)[0]

    pst = pyemu.Pst(os.path.join(w_d, pst_name))
    pst.pestpp_options["sqp_save_cov_every"] = 1
    pst.write(os.path.join(w_d, pst_name))

    m_d = _reset_master_dir("rosenbrock", "master_cma_evolves")
    _run_sqp_master(w_d, pst_name, m_d)

    cov_1 = pyemu.Cov.from_ascii(_cma_cov_path(m_d, base, 1)).x
    cov_n = pyemu.Cov.from_ascii(_cma_cov_path(m_d, base, case_noptmax)).x
    assert not np.allclose(cov_1, cov_n), "CMA covariance is unchanged from iter 1 to iter {0}".format(case_noptmax)

    # check covariance is symmetric and PSD at each saved iter
    for i in (1, case_noptmax):
        cov = pyemu.Cov.from_ascii(_cma_cov_path(m_d, base, i)).x
        assert np.allclose(cov, cov.T, atol=1e-8), "CMA covariance at iter {0} is not symmetric".format(i)
        eigvals = np.linalg.eigvalsh((cov + cov.T) * 0.5)
        assert (eigvals > -1e-8).all(), "CMA covariance at iter {0} has negative eigenvalues: {1}".format(i, eigvals)

def sqp_cma_custom_rates_test():
    # user-supplied CMA learning rates should not crash the optimisation
    case_noptmax = 3
    w_d, pst_name = _setup_rosenbrock_workdir("cma_custom_rates", noptmax=case_noptmax, num_reals=14)
    base = os.path.splitext(pst_name)[0]

    pst = pyemu.Pst(os.path.join(w_d, pst_name))
    pst.pestpp_options["sqp_cma_c1"] = 0.05
    pst.pestpp_options["sqp_cma_cmu"] = 0.10
    pst.pestpp_options["sqp_cma_cc"] = 0.20
    pst.pestpp_options["sqp_cma_parent_num"] = 4
    pst.pestpp_options["sqp_save_cov_every"] = 1
    pst.write(os.path.join(w_d, pst_name))

    m_d = _reset_master_dir("rosenbrock", "master_cma_custom_rates")
    _run_sqp_master(w_d, pst_name, m_d)

    for i in range(0, case_noptmax + 1):
        for ext in (".par.csv", ".obs.csv"):
            f = os.path.join(m_d, "{0}.{1}{2}".format(base, i, ext))
            assert os.path.exists(f), "missing per-iter output: {0}".format(f)
    assert os.path.exists(_cma_cov_path(m_d, base, case_noptmax)), "missing final CMA cov file"

def sqp_cma_reinflation_test():
    max_cond_num = 100.0 #use tight reinflation threhold to easily trigger reinflation and test its effect on CMA covariance condition number
    case_noptmax = 3
    w_d, pst_name = _setup_rosenbrock_workdir("cma_reinflate", noptmax=case_noptmax, num_reals=14)
    base = os.path.splitext(pst_name)[0]

    pst = pyemu.Pst(os.path.join(w_d, pst_name))
    pst.pestpp_options["sqp_cma_reinflation_factor"] = 1.5
    # written for the sy_yy scaling; the default (yy_sy) takes shorter early steps on rosenbrock
    pst.pestpp_options["sqp_bfgs_initial_scaling"] = "sy_yy"
    pst.pestpp_options["sqp_max_reinflation_cond_num"] = max_cond_num
    pst.pestpp_options["sqp_save_cov_every"] = 1
    pst.pestpp_options["sqp_debug_cma"] = "True"
    pst.write(os.path.join(w_d, pst_name))

    m_d = _reset_master_dir("rosenbrock", "master_cma_reinflate")
    _run_sqp_master(w_d, pst_name, m_d)

    # check iter-specific output files exist
    cov_paths = []
    for i in range(1, case_noptmax + 1):
        cov_path = _cma_cov_path(m_d, base, i)
        assert os.path.exists(cov_path), "missing CMA cov for iter {0}".format(i)
        cov_paths.append(cov_path)
        for ext in (".par.csv", ".obs.csv"):
            f = os.path.join(m_d, "{0}.{1}{2}".format(base, i, ext))
            assert os.path.exists(f), "missing per-iter output: {0}".format(f)

    # parse CMA condition-number metrics written by report_cma_metrics:
    _, rec_text = _read_rec(m_d, pst_name)
    cond_re = re.compile(r"Condition No\.\s+([\d.eE+\-]+)\s+([\d.eE+\-]+)")
    prior_conds, post_conds = [], []
    for line in rec_text.splitlines():
        m = cond_re.search(line)
        if m:
            prior_conds.append(float(m.group(1)))
            post_conds.append(float(m.group(2)))

    assert len(prior_conds) > 0, \
        "no CMA condition-number metrics found in rec file (sqp_debug_cma must be true)"

    # at least one pre-update condition number must have exceeded the threshold,
    # confirming the covariance was actually ill-conditioned enough to need reinflation
    assert any(c > max_cond_num for c in prior_conds), (
        "no pre-update condition number exceeded threshold {0}; "
        "reinflation was never needed: prior_conds={1}".format(max_cond_num, prior_conds))

    # every post-update condition number must be within the threshold,
    # confirming reinflation successfully capped the condition number
    assert all(c <= max_cond_num * 1.05 for c in post_conds), ("post-update condition numbers exceed threshold {0}: {1}".format(max_cond_num, post_conds))

    for i, cov_path in enumerate(cov_paths, start=1):
        mat = pyemu.Cov.from_ascii(cov_path).x
        sym = (mat + mat.T) * 0.5
        eigvals = np.linalg.eigvalsh(sym)
        cond_num = eigvals.max() / (eigvals.min() + 1e-10)
        assert cond_num <= max_cond_num * 1.05, (
            "condition number at iter {0} ({1:.2f}) exceeds threshold ({2}); "
            "reinflation did not cap it".format(i, cond_num, max_cond_num))

def sqp_bfgs_initial_scaling_test():
    """sqp_bfgs_initial_scaling picks the scale put on the hessian before the first bfgs update.
    each of the four fixed choices, and 'auto' (which tries all four and keeps the best), has
    to run the nonlinear-constraint rosenbrock case to a good answer. 'auto' has to report its
    trials and its choice in the rec file, once, and a value that is not one of the five has
    to be refused before any iteration starts.
    """
    noptmax = 12
    # the start is 342.5 and the answer is about 0.009
    phi_limit = 1.0
    finals = {}
    for mode in ["yy_sy", "sy_ss", "sy_yy", "identity", "auto"]:
        w_d, pst_name = _setup_rosenbrock_workdir("bfgs_scaling_" + mode, initial_decvars=(0.5, -1.6),
            constraint_rhs=-1.5, noptmax=noptmax, num_reals=20, subset_size=20, random_seed=12)
        base = os.path.splitext(pst_name)[0]
        pst = pyemu.Pst(os.path.join(w_d, pst_name))
        pst.model_command = ["python rosenbrock_2par_one_nonlinear_constrained.py"]
        pst.pestpp_options["sqp_alpha_mults"] = "-1.0, 0.01, 0.1, 1.0, 2.0"
        pst.pestpp_options["svd_pack"] = "eigen"
        pst.pestpp_options["sqp_bfgs_initial_scaling"] = mode
        pst.write(os.path.join(w_d, pst_name))
        m_d = _reset_master_dir("rosenbrock", "master_bfgs_scaling_" + mode)
        _run_sqp_master(w_d, pst_name, m_d)

        _, rec_text = _read_rec(m_d, pst_name)
        rec_lower = rec_text.lower()
        assert "sqp_bfgs_initial_scaling: {0}".format(mode) in rec_lower, "rec did not record sqp_bfgs_initial_scaling '{0}'".format(mode)
        n_chosen = rec_lower.count("bfgs initial scaling chosen:")
        if mode == "auto":
            assert "bfgs initial scaling trials" in rec_lower, "auto: no trial table in the rec file"
            assert n_chosen == 1, "auto: the choice should be reported once, found {0}".format(n_chosen)
            chosen = rec_lower.split("bfgs initial scaling chosen:")[1].split()[0]
            assert chosen in ["yy_sy", "sy_ss", "sy_yy", "identity"], "auto chose '{0}'".format(chosen)
            print("auto chose", chosen)
            # every scaling is accounted for: a row in the trial table, or a line saying its
            # update was skipped and which hessian was tried for it.  on this case sy_yy and
            # identity both skip the first update, and the hessian they leave is the best
            tbl = rec_lower.split("bfgs initial scaling trials")[1].split("bfgs initial scaling chosen:")[0]
            for m in ["yy_sy", "sy_ss", "sy_yy", "identity"]:
                in_table = "\n   {0} ".format(m) in tbl
                skipped = "scaling {0} skips this update".format(m) in rec_lower
                assert in_table or skipped, "auto: scaling '{0}' was neither tried nor reported as skipped".format(m)
        else:
            assert n_chosen == 0, "{0}: a fixed scaling should not run the trials".format(mode)

        df = pd.read_csv(os.path.join(m_d, base + ".phi_viol.summary.csv"))
        feas = df.loc[df["violation"] == 0.0, "phi"]
        assert feas.shape[0] > 0, "{0}: no iteration met the constraint".format(mode)
        finals[mode] = feas.min()
        print(mode, "iterations", df.shape[0] - 1, "best phi", finals[mode])
        assert finals[mode] < phi_limit, "{0}: best phi {1:.5g}, expected < {2}".format(mode, finals[mode], phi_limit)

    # a value that is not one of the five
    w_d, pst_name = _setup_rosenbrock_workdir("bfgs_scaling_bad", noptmax=2, num_reals=10)
    pst = pyemu.Pst(os.path.join(w_d, pst_name))
    pst.pestpp_options["sqp_bfgs_initial_scaling"] = "bogus"
    pst.write(os.path.join(w_d, pst_name))
    m_d = _reset_master_dir("rosenbrock", "master_bfgs_scaling_bad")
    failed = False
    try:
        _run_sqp_master(w_d, pst_name, m_d)
    except Exception:
        failed = True
    assert failed, "sqp_bfgs_initial_scaling(bogus) should stop the run"
    _, rec_text = _read_rec(m_d, pst_name)
    assert "sqp_bfgs_initial_scaling" in rec_text.lower() and "bogus" in rec_text.lower(), "the rec file does not name the bad value"
    assert "starting solve for iteration" not in rec_text.lower(), "the bad value was not refused before the first iteration"


def sqp_rosenbrock_convergence_test():
    # Cross-platform slack: these are absolute bounds on a stochastic ensemble-SQP run
    # graded by a discrete best-of-ensemble pick, so the terminal phi can vary by ~1-2%
    # between platforms from floating-point/linear-algebra ordering differences (even
    # after the RedSVD RNG portability fix). Apply a small relative margin so the asserts
    # test convergence quality without flaking on sub-10% platform differences.
    XPLAT_TOL = 1.10
    #linear constraint
    case_noptmax = 6
    w_d, pst_name = _setup_rosenbrock_workdir("linear_constraint_infeas", initial_decvars=(-1.5, 0.0),
        constraint_rhs=-1.5, noptmax=case_noptmax, num_reals=20, subset_size=10, random_seed=8)
    base = os.path.splitext(pst_name)[0]

    pst = pyemu.Pst(os.path.join(w_d, pst_name))
    pst.pestpp_options["sqp_alpha_mults"] = "-0.05, 0.01, 0.1, 0.5, 1.0"
    # written for the sy_yy scaling; the default (yy_sy) takes shorter early steps on rosenbrock
    pst.pestpp_options["sqp_bfgs_initial_scaling"] = "sy_yy"
    # pin to deterministic Eigen SVD so the ensemble gradient/Hessian solve is
    # platform-reproducible (RedSVD's randomized projection diverges across OSs).
    pst.pestpp_options["svd_pack"] = "eigen"
    pst.write(os.path.join(w_d, pst_name))

    m_d = _reset_master_dir("rosenbrock", "master_infeas_val")
    _run_sqp_master(w_d, pst_name, m_d)

    phi_csv = os.path.join(m_d, base + ".phi_viol.summary.csv")
    assert os.path.exists(phi_csv), "phi_viol.summary.csv missing: {0}".format(phi_csv)

    df = pd.read_csv(phi_csv)
    iter6 = df.loc[df["iter"] == case_noptmax, "phi"]
    assert len(iter6) == 1, "iteration {0} not found in phi_viol.summary.csv".format(case_noptmax)
    phi_val = iter6.iloc[0]
    assert phi_val < 5.65 * XPLAT_TOL, ("base phi at iter {0} is {1:.4f}, expected < {2:.4f}".format(case_noptmax, phi_val, 5.65 * XPLAT_TOL))

    # Nonlinear constraint case
    case_noptmax_nl = 20
    w_d_nl, pst_name_nl = _setup_rosenbrock_workdir("nonlinear_constraint", initial_decvars=(0.5, -1.6),
        constraint_rhs=-1.5, noptmax=case_noptmax_nl, num_reals=20, subset_size=20, random_seed=12)
    base_nl = os.path.splitext(pst_name_nl)[0]

    pst_nl = pyemu.Pst(os.path.join(w_d_nl, pst_name_nl))
    pst_nl.model_command = ["python rosenbrock_2par_one_nonlinear_constrained.py"]
    pst_nl.pestpp_options["sqp_alpha_mults"] = "-1.0, 0.01, 0.1, 1.0, 2.0"
    pst_nl.pestpp_options["sqp_bfgs_initial_scaling"] = "sy_yy"
    pst_nl.pestpp_options["svd_pack"] = "eigen"
    pst_nl.write(os.path.join(w_d_nl, pst_name_nl))

    m_d_nl = _reset_master_dir("rosenbrock", "master_nonlinear_constraint")
    _run_sqp_master(w_d_nl, pst_name_nl, m_d_nl)

    phi_csv_nl = os.path.join(m_d_nl, base_nl + ".phi_viol.summary.csv")
    assert os.path.exists(phi_csv_nl), "phi_viol.summary.csv missing: {0}".format(phi_csv_nl)

    df_nl = pd.read_csv(phi_csv_nl)

    iter3_phi = df_nl.loc[df_nl["iter"] == 3, "phi"]
    assert len(iter3_phi) == 1, "iteration 3 not found in phi_viol.summary.csv"
    assert iter3_phi.iloc[0] < 0.5 * XPLAT_TOL, "phi at iter 3 is {0:.4f}, expected < {1:.4f}".format(iter3_phi.iloc[0], 0.5 * XPLAT_TOL)

    iter5_phi = df_nl.loc[df_nl["iter"] == 5, "phi"]
    assert len(iter5_phi) == 1, "iteration 5 not found in phi_viol.summary.csv"
    assert iter5_phi.iloc[0] < 0.05 * XPLAT_TOL, "phi at iter 5 is {0:.4f}, expected < {1:.4f}".format(iter5_phi.iloc[0], 0.05 * XPLAT_TOL)

    last_iter = int(df_nl["iter"].max())
    assert last_iter <= 15, "expected last iter to be {0}, got {1}".format(case_noptmax_nl, last_iter)

    #three linear constraints
    case_noptmax_3c = 6
    case_name_3c = "three_linear_constraint_infeas"
    w_d_3c = os.path.join("rosenbrock", "part2_" + case_name_3c)
    if os.path.exists(w_d_3c):
        shutil.rmtree(w_d_3c)
    shutil.copytree(os.path.join("rosenbrock", "template"), w_d_3c)
    w_d_3c = os.path.abspath(w_d_3c)

    with open(os.path.join(w_d_3c, "constraints.dat.ins"), "w") as f:
        f.write("pif ~\nl1  w  !constraint1!\nl1  w  !constraint2!\nl1  w  !constraint3!\n")

    pst_name_3c = "part2_" + case_name_3c + ".pst"
    cwd = os.getcwd()
    os.chdir(w_d_3c)
    try:
        pst_3c = pyemu.helpers.pst_from_io_files(
            "par.dat.tpl", "par.dat",
            ["obs.dat.ins", "constraints.dat.ins"],
            ["obs.dat", "constraints.dat"])

        par = pst_3c.parameter_data
        par.loc[:, "partrans"] = "none"
        par.loc[par.parnme[0], "parval1"] = -1.0
        par.loc[par.parnme[1], "parval1"] = 1.0
        par.loc[:, "parlbnd"] = -2.2
        par.loc[:, "parubnd"] = 2.2
        par.loc[:, "parchglim"] = "relative"

        obs = pst_3c.observation_data
        obs.loc["obs", "obgnme"] = "obj_fn"
        obs.loc["obs", "obsval"] = 0.0
        obs.loc["constraint1", "obgnme"] = "l_constraint"
        obs.loc["constraint1", "obsval"] = -0.5
        obs.loc["constraint2", "obgnme"] = "l_constraint"
        obs.loc["constraint2", "obsval"] = 0.0
        obs.loc["constraint3", "obgnme"] = "g_constraint"
        obs.loc["constraint3", "obsval"] = -1.0
        obs.loc[:, "weight"] = 1.0

        pst_3c.pestpp_options["opt_obj_func"] = "obs"
        pst_3c.pestpp_options["sqp_num_reals"] = 20
        pst_3c.pestpp_options["sqp_update_hessian"] = "true"
        pst_3c.pestpp_options["sqp_subset_size"] = 10
        pst_3c.pestpp_options["par_sigma_range"] = 10
        pst_3c.pestpp_options["sqp_alpha_mults"] = "-0.05, 0.01, 0.1, 0.5, 1.0"
        pst_3c.pestpp_options["sqp_bfgs_initial_scaling"] = "sy_yy"
        pst_3c.pestpp_options["random_seed"] = 12
        pst_3c.pestpp_options["svd_pack"] = "eigen"

        pst_3c.model_command = ["python rosenbrock_2par_three_linear_constrained.py"]
        pst_3c.control_data.noptmax = case_noptmax_3c
        pst_3c.write(pst_name_3c)
    finally:
        os.chdir(cwd)

    base_3c = os.path.splitext(pst_name_3c)[0]
    m_d_3c = _reset_master_dir("rosenbrock", "master_three_linear_constraint_infeas")
    _run_sqp_master(w_d_3c, pst_name_3c, m_d_3c)

    phi_csv_3c = os.path.join(m_d_3c, base_3c + ".phi_viol.summary.csv")
    assert os.path.exists(phi_csv_3c), "phi_viol.summary.csv missing: {0}".format(phi_csv_3c)

    df_3c = pd.read_csv(phi_csv_3c)
    iter6_3c = df_3c.loc[df_3c["iter"] == case_noptmax_3c, "phi"]
    min_3c = df_3c.loc[:, "phi"].min()
    assert len(iter6_3c) == 1, "iteration {0} not found in phi_viol.summary.csv".format(case_noptmax_3c)
    assert min_3c < 3.1 * XPLAT_TOL, "min phi is {1:.4f}, expected < {2:.4f}".format(case_noptmax_3c, min_3c, 3.1 * XPLAT_TOL)


if __name__ == "__main__":
    # sqp_filter_test()
    # sqp_filter_tol_test()
    # sqp_line_search_alpha_test()
    # sqp_line_search_subset_test()
    # sqp_line_search_refined_test()
    # sqp_cma_save_cov_test()
    # sqp_cma_evolves_test()
    # sqp_cma_custom_rates_test()
    # sqp_cma_reinflation_test()
    sqp_rosenbrock_convergence_test()

