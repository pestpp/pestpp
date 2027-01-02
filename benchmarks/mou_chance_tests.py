"""chance tests for pestpp-mou on the analytical benchmark problems in opt_test_suite_helper.py.

the problems are run through the external run manager ("pestpp-mou case.pst /e"): the model
command is called once for each batch of runs and the problem function is called once for the
whole batch, so a run with thousands of stack runs takes seconds.

because the problems are just functions, the right chance value of any objective or constraint
at any dec var solution is known - run that solution with every realization of the par stack
and take the value at the risk level.  so what mou reports can be checked exactly, for any way
of sharing or reusing stacks.

run from the pestpp-mou_benchmarks folder, the same as mou_tests_2.py
"""
import os
import sys
import shutil
import subprocess
import numpy as np
import pandas as pd
import pyemu
sys.path.append(os.path.join("..", "benchmarks"))
import opt_test_suite_helper as mou_suite_helper


def _chance_names():
    """the ways the uncertain pars can reach the objectives and constraints - see chance_term()
    in opt_test_suite_helper.py"""
    return ["additive", "scaled", "curved", "skewed"]


def _setup(case, chance=None, external=True):
    """set up one of the benchmark problems. chance is None (the uncertain pars are fixed) or one
    of _chance_names(). returns the template folder"""
    kwargs = {}
    if chance is not None:
        assert chance in _chance_names(), chance
        kwargs[chance + "_chance"] = True
    return mou_suite_helper.setup_problem(case, external=external, **kwargs)


def _run(t_d, case, tag, options, noptmax):
    """write the control file in the template folder with these options, copy the template to
    its own master folder and run pestpp-mou there with the external run manager. returns the
    master folder"""
    pst = pyemu.Pst(os.path.join(t_d, case + ".pst"))
    # start from the options the setup wrote, so one run's options never leak into the next
    keep = ["opt_dec_var_groups", "mou_objectives"]
    pst.pestpp_options = {k: v for k, v in pst.pestpp_options.items() if k in keep}
    for key, val in options.items():
        pst.pestpp_options[key] = val
    pst.control_data.noptmax = noptmax
    pst.write(os.path.join(t_d, case + ".pst"))
    m_d = os.path.join(os.path.dirname(t_d), "chance_{0}_{1}_master".format(case, tag))
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    shutil.copytree(t_d, m_d)
    pyemu.os_utils.run("{0} {1}.pst /e".format(mou_suite_helper.exe_path, case), cwd=m_d)
    return m_d


def _problem_info(m_d, case):
    """what is needed to call the problem function for a run in m_d: the dec var names in
    order, the uncertain par names in the order the forward run uses them, the bounds of the
    first dec var and the upper bounds of the uncertain pars"""
    pst = pyemu.Pst(os.path.join(m_d, case + ".pst"))
    par = pst.parameter_data
    dv_names = [n for n in pst.par_names if n.startswith("dv_")]
    dv_names.sort(key=lambda n: int(n.split("_")[1]))
    with open(os.path.join(m_d, "additive_par.dat.tpl"), "r") as f:
        add_names = [line.split()[0].lower() for line in f.readlines()[1:] if len(line.split()) > 0]
    obs = pst.observation_data
    obs = obs.loc[obs.weight > 0, :]
    objs = [o.strip().lower() for o in pst.pestpp_options["mou_objectives"].split(",")]
    return dict(pst=pst, dv_names=dv_names, add_names=add_names,
                dv0_bnds=(float(par.loc["dv_0", "parlbnd"]), float(par.loc["dv_0", "parubnd"])),
                theta_ubnd=par.loc[add_names, "parubnd"].values.astype(float),
                obs_names=list(obs.index), objs=[o for o in objs if o in obs.index],
                cons=[o for o in obs.index if o not in objs],
                greater=[o for o in obs.index if obs.loc[o, "obgnme"].lower().startswith("g")],
                limits=obs.obsval.to_dict())


def _evaluate(case, info, chance, dv, theta=None):
    """call the problem function for every row of dv (a dataframe of dec var values). theta is
    (number of uncertain pars, number of rows) or None for the uncertain pars at zero. returns
    a dataframe of the objectives and constraints"""
    x = dv.loc[:, info["dv_names"]].values.T
    if theta is None:
        theta = np.zeros((len(info["add_names"]), dv.shape[0]))
    objs, cons = mou_suite_helper.evaluate(getattr(mou_suite_helper, case), x, theta,
                                           "additive" if chance is None else chance,
                                           info["dv0_bnds"], info["theta_ubnd"])
    d = {"obj_{0}".format(i + 1): v for i, v in enumerate(objs)}
    d.update({"const_{0}".format(i + 1): v for i, v in enumerate(cons)})
    return pd.DataFrame(d, index=dv.index).loc[:, info["obs_names"]]


def _load_pop(m_d, fname):
    df = pd.read_csv(os.path.join(m_d, fname), index_col=0)
    df.index = df.index.map(str).str.lower()
    df.columns = df.columns.str.lower()
    return df


def _own_stack_truth(m_d, case, chance, dv, risk):
    """the right chance value of every objective and constraint at each row of dv: the member
    run with every realization of the par stack, sorted, and the value at the risk level taken
    with the same index rule mou uses. also returns the stdev of each member's own stack"""
    info = _problem_info(m_d, case)
    stack = _load_pop(m_d, case + ".0.par_stack.csv")
    nmem, nstack = dv.shape[0], stack.shape[0]
    # every member with every stack realization: the members are repeated, the stack is tiled
    dv_rep = pd.DataFrame(np.repeat(dv.loc[:, info["dv_names"]].values, nstack, axis=0), columns=info["dv_names"])
    theta = np.tile(stack.loc[:, info["add_names"]].values.T, (1, nmem))
    vals = _evaluate(case, info, chance, dv_rep, theta)
    lt_idx = min(int(risk * nstack), nstack - 1)
    gt_idx = (nstack - 1) - lt_idx
    truth, stdev = {}, {}
    for name in info["obs_names"]:
        v = np.sort(vals.loc[:, name].values.reshape(nmem, nstack), axis=1)
        truth[name] = v[:, gt_idx if name in info["greater"] else lt_idx]
        stdev[name] = v.std(axis=1, ddof=1)
    return pd.DataFrame(truth, index=dv.index), pd.DataFrame(stdev, index=dv.index), info


def _own_stack_members(m_d, case, gen):
    """the members that used their own stack in generation gen, from the stack summary file"""
    df = pd.read_csv(os.path.join(m_d, "{0}.{1}.population_stack_summary.csv".format(case, gen)))
    df.columns = df.columns.str.strip().str.lower()
    df = df.loc[df.member.str.lower() == df.map_to_member.str.lower(), :]
    return set(df.member.str.lower())


def _archive_check(m_d, case, chance, risk, members=None):
    """compare the chance values mou wrote for the archive to the right ones. the error of
    each value is in units of that member's own stack stdev. members: only look at these
    archive members"""
    dv = _load_pop(m_d, case + ".archive.dv_pop.csv")
    op = _load_pop(m_d, case + ".archive.obs_pop.csv")
    assert dv.index.tolist() == op.index.tolist(), "archive dv and obs populations don't line up"
    if members is not None:
        keep = [m for m in dv.index if m in members]
        dv, op = dv.loc[keep, :], op.loc[keep, :]
    if dv.shape[0] == 0:
        return dict(archive=0)
    truth, stdev, info = _own_stack_truth(m_d, case, chance, dv, risk)
    err = (op.loc[:, info["obs_names"]] - truth).abs() / stdev.where(stdev > 0.0, 1.0)
    said_feas = pd.Series(True, index=dv.index)
    true_feas = pd.Series(True, index=dv.index)
    for name in info["cons"]:
        if name in info["greater"]:
            said_feas &= op.loc[:, name] >= info["limits"][name]
            true_feas &= truth.loc[:, name] >= info["limits"][name]
        else:
            said_feas &= op.loc[:, name] <= info["limits"][name]
            true_feas &= truth.loc[:, name] <= info["limits"][name]
    # how many stacks were run, from the rec file
    nstacks = 0
    held = []
    with open(os.path.join(m_d, case + ".rec"), "r") as f:
        for line in f:
            if line.startswith("...added") and "runs for decision variable solution" in line:
                nstacks += 1
            if "'mou_cumulative_stack': holding" in line:
                held.append(int(line.split("holding")[1].split()[0]))
    # how far the mean of the par stack is from the control file values of the uncertain pars,
    # in stack stdevs - the largest over the uncertain pars
    stack = _load_pop(m_d, case + ".0.par_stack.csv").loc[:, info["add_names"]]
    parval = info["pst"].parameter_data.loc[info["add_names"], "parval1"].values.astype(float)
    stack_offset = float(((stack.mean() - parval).abs() / stack.std(ddof=1)).max())
    r = dict(archive=dv.shape[0], stacks_run=nstacks, held=held, stack_offset=stack_offset,
             mean_err=float(err.values.mean()), max_err=float(err.values.max()),
             said_feasible=int(said_feas.sum()), said_but_not=int((said_feas & ~true_feas).sum()),
             really_feasible=int(true_feas.sum()))
    if len(info["cons"]) > 0:
        r["con_mean_err"] = float(err.loc[:, info["cons"]].values.mean())
        r["con_max_err"] = float(err.loc[:, info["cons"]].values.max())
    r["obj_mean_err"] = float(err.loc[:, info["objs"]].values.mean())
    r["obj_max_err"] = float(err.loc[:, info["objs"]].values.max())
    return r


def chance_external_batch_test():
    """the problem functions called once for a whole batch of runs give the same values as the
    forward run script called once for each run, for every problem and every chance relation,
    and pestpp-mou with the external run manager gets those same values back"""
    cases = ["zdt1", "zdt2", "zdt3", "zdt4", "zdt6", "constr", "constroc", "srn", "sch", "water", "rosen",
             "rosenc", "ackley", "tkn", "fon", "kur", "binh", "hosaki"]
    rng = np.random.default_rng(11)
    for case in cases:
        # 1. one run at a time through forward_run.py vs the batch call, for each relation
        for chance in _chance_names():
            t_d = _setup(case, chance)
            info = _problem_info(t_d, case)
            par = info["pst"].parameter_data
            n = 5
            dv = pd.DataFrame({name: rng.uniform(par.loc[name, "parlbnd"], par.loc[name, "parubnd"], n)
                               for name in info["dv_names"]})
            theta = np.array([rng.uniform(-ub, ub, n) for ub in info["theta_ubnd"]])
            batch = _evaluate(case, info, chance, dv, theta)
            assert np.isfinite(batch.values).all(), "{0} {1}: batch values not finite".format(case, chance)
            for i in range(n):
                with open(os.path.join(t_d, "dv.dat"), "w") as f:
                    for name in info["dv_names"]:
                        f.write("{0} {1:.17g}\n".format(name, dv.loc[i, name]))
                with open(os.path.join(t_d, "additive_par.dat"), "w") as f:
                    for j, name in enumerate(info["add_names"]):
                        f.write("{0} {1:.17g}\n".format(name, theta[j, i]))
                subprocess.run([sys.executable, "forward_run.py"], cwd=t_d, check=True)
                with open(os.path.join(t_d, "obj.dat"), "r") as f:
                    single = {line.split()[0].replace("constr_", "const_"): float(line.split()[1]) for line in f}
                for name in info["obs_names"]:
                    # the same to rounding: summing over the dec vars one run at a time and for
                    # a whole batch can differ in the last digit
                    assert abs(single[name] - batch.loc[i, name]) <= 1.0e-12 * max(1.0, abs(single[name])), \
                        "{0} {1} {2}: one run {3} vs batch {4}".format(case, chance, name, single[name],
                                                                       batch.loc[i, name])
            if chance != "additive":
                # the relation has to do something: not the same values as additive
                add = _evaluate(case, info, "additive", dv, theta)
                assert np.abs(add.values - batch.values).max() > 0.0, "{0} {1} same as additive".format(case, chance)
        # 2. mou's first population through the external run manager, no chance
        t_d = _setup(case)
        m_d = _run(t_d, case, "batch", {"mou_population_size": 20}, 1)
        info = _problem_info(m_d, case)
        dv = _load_pop(m_d, case + ".0.dv_pop.csv")
        op = _load_pop(m_d, case + ".0.obs_pop.csv")
        assert dv.index.tolist() == op.index.tolist()
        ours = _evaluate(case, info, None, dv)
        d = (op.loc[:, info["obs_names"]] - ours).abs() / ours.abs().clip(lower=1.0)
        print("chance_external_batch_test", case, "largest difference", d.values.max())
        assert d.values.max() < 1.0e-10, "{0}: mou's values differ from the function by {1}".format(case, d.values.max())


def chance_relations_own_stack_test():
    """a member that has its own stack gets the right chance values, for every chance relation.
    this is the check on the check: the same comparison is used for the sharing options below.

    run with opt_chance_points all and recalc every generation. each generation's new members
    get a stack, but the members carried over from earlier generations don't have one any more
    and share the new ones - so only the archive members that used their own stack in the last
    generation have to be right. with mou_cumulative_stack every member keeps its own stack, so
    then the whole archive has to be right"""
    risk = 0.95
    noptmax = 3
    # tkn is not used here or in the sweep: with the uncertain pars on its constraints nothing
    # is feasible at this risk in a few generations
    for case in ["zdt1", "zdt3", "srn", "constroc", "binh"]:
        for chance in _chance_names():
            t_d = _setup(case, chance)
            options = {"mou_population_size": 30, "opt_risk": risk, "opt_stack_size": 30,
                       "opt_chance_points": "all", "opt_recalc_chance_every": 1}
            m_d = _run(t_d, case, "own_" + chance, options, noptmax)
            own = _own_stack_members(m_d, case, noptmax)
            r = _archive_check(m_d, case, chance, risk, members=own)
            print("chance_relations_own_stack_test", case, chance, r)
            # the archive can be all members from earlier generations, then there is nothing to check
            if r["archive"] > 0:
                assert r["max_err"] < 1.0e-6, "{0} {1}: archive chance values off by {2} stack stdevs".format(
                    case, chance, r["max_err"])
                assert r["said_but_not"] == 0

            options["mou_cumulative_stack"] = True
            m_d = _run(t_d, case, "own_cum_" + chance, options, noptmax)
            r = _archive_check(m_d, case, chance, risk)
            print("chance_relations_own_stack_test cumulative", case, chance, r)
            assert r["archive"] > 0
            assert r["max_err"] < 1.0e-6, "{0} {1} cumulative: archive chance values off by {2} stack stdevs".format(
                case, chance, r["max_err"])
            assert r["said_but_not"] == 0


def _sharing_option_sets():
    """the ways of sharing and reusing stacks that are compared. each is a name and the options
    that go on top of the base options"""
    return [["pareto_5", {"opt_chance_points": "pareto", "opt_num_chance_points": 5}],
            ["pareto_5_cum", {"opt_chance_points": "pareto", "opt_num_chance_points": 5,
                              "mou_cumulative_stack": True}],
            ["all_5", {"opt_chance_points": "all", "opt_num_chance_points": 5}],
            ["all_5_cum", {"opt_chance_points": "all", "opt_num_chance_points": 5,
                           "mou_cumulative_stack": True}],
            ["pareto_5_archeval", {"opt_chance_points": "pareto", "opt_num_chance_points": 5,
                                   "mou_archive_stack_eval": True}],
            ["all_5_cum_archeval", {"opt_chance_points": "all", "opt_num_chance_points": 5,
                                    "mou_cumulative_stack": True, "mou_archive_stack_eval": True}]]


def chance_sharing_sweep(cases=("zdt1", "srn", "constroc", "binh"), chances=None, option_sets=None,
                         pop_size=40, noptmax=8, stack_size=30, risk=0.95, summary_file=None):
    """run each problem with each chance relation and each way of sharing stacks, and compare
    the archive's chance values to the right ones. returns a dataframe with one row for each
    run, also saved to summary_file if that is given.  the errors are in units of each archive
    member's own stack stdev.  not collected by pytest - chance_sharing_options_test() calls it"""
    if chances is None:
        chances = _chance_names()
    if option_sets is None:
        option_sets = _sharing_option_sets()
    rows = []
    for case in cases:
        for chance in chances:
            t_d = _setup(case, chance)
            for tag, opts in option_sets:
                options = {"mou_population_size": pop_size, "opt_risk": risk, "opt_stack_size": stack_size,
                           "opt_recalc_chance_every": 1}
                options.update(opts)
                m_d = _run(t_d, case, "{0}_{1}".format(chance, tag), options, noptmax)
                r = _archive_check(m_d, case, chance, risk)
                r.update({"case": case, "chance": chance, "options": tag})
                r["held_last"] = r["held"][-1] if len(r["held"]) > 0 else 0
                rows.append(r)
                print("chance_sharing_sweep", {k: v for k, v in r.items() if k != "held"}, flush=True)
    df = pd.DataFrame(rows)
    first = ["case", "chance", "options"]
    df = df.loc[:, first + [c for c in df.columns if c not in first]]
    if summary_file is not None:
        df.drop(columns="held").to_csv(summary_file, index=False)
    return df


def chance_sharing_options_test():
    """the stack sharing and reuse options on a range of problems and chance relations. checks
    only what has to hold exactly:
      - mou_archive_stack_eval: every archive member gets its own stack at the end, so the
        archive's chance values are the right ones for every relation
      - additive: the stack is the same at every member, so the only way a shared stack can be
        off is the centring. a member with its own stack gets the value of its stack at the
        risk level. a member that shares gets its own run plus how far the shared stack's value
        at the risk level is from that stack's mean. the two differ by how far the mean of the
        par stack is from the control file values of the uncertain pars, and by nothing else
      - mou_cumulative_stack: stacks are held across generations
    how far off sharing is for the other relations is written to chance_sharing_summary.csv"""
    df = chance_sharing_sweep(summary_file=os.path.join(mou_suite_helper.test_root, "chance_sharing_summary.csv"))
    with pd.option_context("display.width", 250, "display.max_columns", 30, "display.max_rows", 200):
        print(df.drop(columns="held"))
    assert (df.archive > 0).all()
    for _, r in df.iterrows():
        label = "{0} {1} {2}".format(r["case"], r["chance"], r["options"])
        if "archeval" in r["options"]:
            assert r["max_err"] < 1.0e-6, "{0}: archive chance values off by {1} stack stdevs".format(label, r["max_err"])
            assert r["said_but_not"] == 0, label
        elif r["chance"] == "additive":
            assert r["max_err"] < r["stack_offset"] + 1.0e-6, \
                "{0}: archive chance values off by {1} stack stdevs, more than the par stack mean is off ({2})".format(
                    label, r["max_err"], r["stack_offset"])
        if "cum" in r["options"]:
            # never fewer stacks held than the generation before, and more than one generation's worth
            held = r["held"]
            assert len(held) > 0, label + ": no cumulative stack message in the rec file"
            assert all(b >= a for a, b in zip(held[:-1], held[1:])), "{0}: held stacks went down: {1}".format(label, held)
            assert held[-1] > 5, "{0}: only {1} stacks held by the last generation".format(label, held[-1])
        else:
            assert len(r["held"]) == 0, label


if __name__ == "__main__":
    chance_external_batch_test()
    chance_relations_own_stack_test()
    chance_sharing_options_test()
