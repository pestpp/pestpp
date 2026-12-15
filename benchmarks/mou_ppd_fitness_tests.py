import os
import sys
import shutil
import platform
import numpy as np
import pandas as pd
import platform
import pyemu
from fixture_utils import scratch_template
sys.path.append(os.path.join("..","benchmarks"))
import opt_test_suite_helper as mou_suite_helper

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
exe_path = os.path.join(bin_path, "pestpp-mou" + exe)

port = 4055
num_workers = 10



def ppd_part1_test():
    test_d = "ppd_fitness_test"
    parsum1 = ppd_fitness(ppd_beta = 0.5, master_dir = "master1",test_d=test_d)
    parsum2 = ppd_fitness(ppd_beta = 0.7, master_dir = "master2",test_d=test_d)

    pcloud1 = parsum1.loc[(parsum1['nsga2_front']==1) & (parsum1['generation']==0)]
    pcloud2 = parsum2.loc[(parsum2['nsga2_front']==1) & (parsum2['generation']==0)]

    #starting from the same deterministic population...cloud should be the same at generation 0
    assert pcloud1.shape[0] == pcloud2.shape[0]

    #minimium artificial variance value check
    sd_syn = (pcloud1['obj_1'].max() - pcloud1['obj_1'].min())/pcloud1.shape[0]
    print(sd_syn)
    print(pcloud1['obj_1_sd_syn'].max())
    print(pcloud1['obj_1_sd_syn'].min())
    assert abs(pcloud1['obj_1_sd_syn'].max() - sd_syn) < 1e-6
    assert abs(pcloud1['obj_1_sd_syn'].min() - sd_syn) < 1e-6

    pcloud1 = parsum1.loc[(parsum1['nsga2_front']==1) & (parsum1['generation']==1)]
    pcloud2 = parsum2.loc[(parsum2['nsga2_front']==1) & (parsum2['generation']==1)]
    #pareto cloud with tighter beta should be smaller/narrower
    assert pcloud1.shape[0] < pcloud2.shape[0]

    max_nn = pcloud2['nn_count'].max()
    min_nn = pcloud2['nn_count'].min()
    pcloud2 = pcloud2.loc[pcloud2['nsga2_crowding_distance']!=1]
    pcloud2.sort_values(by='obj_1', inplace=True)
    fitness = 1 - (pcloud2['nn_count'] - min_nn)/(max_nn - min_nn + 1)
    #crowding distance fitness value check
    assert np.all(abs(fitness.values - pcloud2['nsga2_crowding_distance'].values) <= 1e-6)

    pcloud1 = parsum1.loc[parsum1['generation']==1]
    pcloud2 = parsum2.loc[parsum2['generation']==1]
    #there should be more fronts when beta is tighter
    assert pcloud1['nsga2_front'].max() > pcloud2['nsga2_front'].max()


def _risk_ppw_worker(pst_name, host, port):
    """the template's ppw worker, minus the _risk_ dec var and the uncertain par u, which the
    model knows nothing about"""
    import pyemu
    from forward_gprun import emulate
    ppw = pyemu.os_utils.PyPestWorker(pst_name, host, port, verbose=False)
    pvals = ppw.get_parameters()
    if pvals is None:
        return
    obs = ppw._pst.observation_data.copy()
    obs = obs.loc[ppw.obs_names, "obsval"]
    while True:
        sim = emulate(pvals=pvals.drop(["_risk_", "u"]))
        obs.update(sim)
        ppw.send_observations(obs.values)
        pvals = ppw.get_parameters()
        if pvals is None:
            break


def _ppd_pst(t_d):
    """the benchmark control file with the objective sd obs linked and zero weighted - sd obs
    describe the objectives, they are not fit or used as constraints/objectives"""
    pst = pyemu.Pst(os.path.join(t_d, "pest.pst"))
    obs = pst.observation_data
    obs["link_to"] = np.nan
    obs.loc["obj_1","link_to"] = "obj_1_stdev"
    obs.loc["obj_2","link_to"] = "obj_2_stdev"
    obs.loc[obs.obsnme.str.endswith(("_sd", "_stdev")), "weight"] = 0.0
    return pst


def ppd_fitness(ppd_beta = 0.5, master_dir = "master",test_d="ppd_fitness_test_sklearn", risk_objective=False,
                pi_objective=False, no_objectives=False):

    t_d = scratch_template(os.path.join(test_d, "template"))
    m_d = None
    if master_dir is not None:
        m_d = os.path.join(test_d, master_dir)

    if m_d is not None and os.path.exists(m_d):
        shutil.rmtree(m_d)
    pst = _ppd_pst(t_d)

    pst.control_data.noptmax = 1
    if risk_objective:
        # _risk_ as a third objective (mou adds it as a prior info objective). it has no sd,
        # so the dominance probability has to treat it as known exactly - looking up its sd
        # used to throw std::out_of_range
        # risk needs chance constraints, and those need an uncertain par: u, which the model
        # ignores, so the stack has no spread and only the risk objective itself matters
        with open(os.path.join(t_d, "risk.dat.tpl"), "w") as f:
            f.write("ptf ~\n~   _risk_   ~\n~   u   ~\n")
        with open(os.path.join(t_d, "risk.dat"), "w") as f:
            f.write("0.5\n0.0\n")
        pst.add_parameters(os.path.join(t_d, "risk.dat.tpl"), pst_path=".")
        par = pst.parameter_data
        par.loc["_risk_", ["parval1", "parlbnd", "parubnd", "pargp", "partrans"]] = \
            [0.5, 0.01, 0.99, "decvar", "none"]
        par.loc["u", ["parval1", "parlbnd", "parubnd", "pargp", "partrans"]] = \
            [0.0, -1.0, 1.0, "unc", "none"]
        pst.pestpp_options["opt_dec_var_groups"] = "decvar"
        pst.pestpp_options["opt_stack_size"] = 5
        pst.pestpp_options["opt_chance_points"] = "single"
        # mou adds _risk_ to the objectives itself - it isn't listed in mou_objectives
        pst.pestpp_options["mou_risk_objective"] = True
        # the starting dv population needs a _risk_ column - spread it over the bounds
        dv = pd.read_csv(os.path.join(t_d, "fitness_test.dv_pop.csv"), index_col=0)
        dv["_risk_"] = np.linspace(0.05, 0.95, dv.shape[0])
        dv["u"] = 0.0
        dv.to_csv(os.path.join(t_d, "fitness_test.dv_pop.csv"))

    if pi_objective:
        # a prior info objective (minimize x2) next to the two obs objectives. prior info has
        # no uncertainty, so there is no pi_x2_sd output - mou used to need one anyway
        pst.add_pi_equation(["x2"], pilbl="pi_x2", rhs=0.0, weight=1.0, obs_group="less_piobj")
        pst.pestpp_options["mou_objectives"] = "obj_1,obj_2,pi_x2"

    if no_objectives:
        # mou picks the objectives itself (every nonzero weighted obs/pi eq in a less/greater
        # group) and then finds their sd obs the same way
        pst.pestpp_options.pop("mou_objectives", None)

    pst.pestpp_options['mou_generator'] = 'pso'
    pst.pestpp_options['mou_env_selector'] = 'NSGA_PPD'
    pst.pestpp_options['mou_ppd_beta'] = ppd_beta
    pst.pestpp_options['mou_dv_population_file'] = 'fitness_test.dv_pop.csv'
    pst.pestpp_options['mou_obs_population_restart_file'] = 'fitness_test.obs_pop.csv'
    if risk_objective:
        # chance constraints can't restart from an obs population - run generation 0 instead
        pst.pestpp_options.pop('mou_obs_population_restart_file')

    pst.write(os.path.join(t_d, "pest_ppd_fitness.pst"),version=2)
    
    sys.path.insert(0, t_d)
    from forward_gprun import ppw_worker as ppw_function
    if risk_objective:
        ppw_function = _risk_ppw_worker
    pyemu.os_utils.start_workers(t_d, exe_path, "pest_ppd_fitness.pst", master_dir=m_d,
                                worker_root='.', port=port, num_workers=num_workers, 
                                ppw_function = ppw_function)
    sys.path.remove(t_d)

    return pd.read_csv(os.path.join(m_d, "pest_ppd_fitness.pareto.summary.csv"))


def ppd_part2():
    test_d = "ppd_fitness_test_sklearn"
    parsum1 = ppd_fitness(ppd_beta = 0.5, master_dir = "master1",test_d=test_d)
    parsum2 = ppd_fitness(ppd_beta = 0.8, master_dir = "master2",test_d=test_d)

    pcloud1 = parsum1.loc[(parsum1['nsga2_front']==1) & (parsum1['generation']==0)]
    pcloud2 = parsum2.loc[(parsum2['nsga2_front']==1) & (parsum2['generation']==0)]

    #starting from the same deterministic population...cloud should be the same at generation 0
    assert pcloud1.shape[0] == pcloud2.shape[0]

    #minimium artificial variance value check
    sd_syn = (pcloud1['obj_1'].max() - pcloud1['obj_1'].min())/pcloud1.shape[0]
    assert abs(pcloud1['obj_1_sd_syn'].max() - sd_syn) < 1e-6
    assert abs(pcloud1['obj_1_sd_syn'].min() - sd_syn) < 1e-6

    sd_syn = (pcloud1['obj_2'].max() - pcloud1['obj_2'].min())/pcloud1.shape[0]
    assert abs(pcloud1['obj_2_sd_syn'].max() - sd_syn) < 1e-6
    assert abs(pcloud1['obj_2_sd_syn'].min() - sd_syn) < 1e-6

    sd_syn = (pcloud2['obj_1'].max() - pcloud2['obj_1'].min())/pcloud2.shape[0]
    assert abs(pcloud2['obj_1_sd_syn'].max() - sd_syn) < 1e-6
    assert abs(pcloud2['obj_1_sd_syn'].min() - sd_syn) < 1e-6

    sd_syn = (pcloud2['obj_2'].max() - pcloud2['obj_2'].min())/pcloud2.shape[0]
    assert abs(pcloud2['obj_2_sd_syn'].max() - sd_syn) < 1e-6
    assert abs(pcloud2['obj_2_sd_syn'].min() - sd_syn) < 1e-6

    pcloud1 = parsum1.loc[(parsum1['nsga2_front']==1) & (parsum1['generation']==1)]
    pcloud2 = parsum2.loc[(parsum2['nsga2_front']==1) & (parsum2['generation']==1)]
    #pareto cloud with tighter beta should be smaller/narrower
    assert pcloud1.shape[0] < pcloud2.shape[0]

    max_nn = pcloud2['nn_count'].max()
    min_nn = pcloud2['nn_count'].min()
    pcloud2 = pcloud2.loc[pcloud2['nsga2_crowding_distance']!=1]
    pcloud2.sort_values(by='obj_1', inplace=True)
    fitness = 1 - (pcloud2['nn_count'] - min_nn)/(max_nn - min_nn + 1)
    #crowding distance fitness value check
    assert np.all(abs(fitness.values - pcloud2['nsga2_crowding_distance'].values) <= 1e-6)

    pcloud1 = parsum1.loc[parsum1['generation']==1]
    pcloud2 = parsum2.loc[parsum2['generation']==1]
    #there should be more fronts when beta is tighter
    assert pcloud1['nsga2_front'].max() > pcloud2['nsga2_front'].max()



def ppd_part3():
    test_d = "ppd_fitness_test_obslink"
    parsum1 = ppd_fitness(ppd_beta = 0.5, master_dir = "master1",test_d=test_d)
    parsum2 = ppd_fitness(ppd_beta = 0.8, master_dir = "master2",test_d=test_d)

    pcloud1 = parsum1.loc[(parsum1['nsga2_front']==1) & (parsum1['generation']==0)]
    pcloud2 = parsum2.loc[(parsum2['nsga2_front']==1) & (parsum2['generation']==0)]

    #starting from the same deterministic population...cloud should be the same at generation 0
    assert pcloud1.shape[0] == pcloud2.shape[0]

    #minimium artificial variance value check
    sd_syn = (pcloud1['obj_1'].max() - pcloud1['obj_1'].min())/pcloud1.shape[0]
    assert abs(pcloud1['obj_1_stdev_syn'].max() - sd_syn) < 1e-6
    assert abs(pcloud1['obj_1_stdev_syn'].min() - sd_syn) < 1e-6

    sd_syn = (pcloud1['obj_2'].max() - pcloud1['obj_2'].min())/pcloud1.shape[0]
    assert abs(pcloud1['obj_2_stdev_syn'].max() - sd_syn) < 1e-6
    assert abs(pcloud1['obj_2_stdev_syn'].min() - sd_syn) < 1e-6

    sd_syn = (pcloud2['obj_1'].max() - pcloud2['obj_1'].min())/pcloud2.shape[0]
    assert abs(pcloud2['obj_1_stdev_syn'].max() - sd_syn) < 1e-6
    assert abs(pcloud2['obj_1_stdev_syn'].min() - sd_syn) < 1e-6

    sd_syn = (pcloud2['obj_2'].max() - pcloud2['obj_2'].min())/pcloud2.shape[0]
    assert abs(pcloud2['obj_2_stdev_syn'].max() - sd_syn) < 1e-6
    assert abs(pcloud2['obj_2_stdev_syn'].min() - sd_syn) < 1e-6

    pcloud1 = parsum1.loc[(parsum1['nsga2_front']==1) & (parsum1['generation']==1)]
    pcloud2 = parsum2.loc[(parsum2['nsga2_front']==1) & (parsum2['generation']==1)]
    #pareto cloud with tighter beta should be smaller/narrower
    assert pcloud1.shape[0] < pcloud2.shape[0]

    max_nn = pcloud2['nn_count'].max()
    min_nn = pcloud2['nn_count'].min()
    pcloud2 = pcloud2.loc[pcloud2['nsga2_crowding_distance']!=1]
    pcloud2.sort_values(by='obj_1', inplace=True)
    fitness = 1 - (pcloud2['nn_count'] - min_nn)/(max_nn - min_nn + 1)
    #crowding distance fitness value check
    assert np.all(abs(fitness.values - pcloud2['nsga2_crowding_distance'].values) <= 1e-6)

    pcloud1 = parsum1.loc[parsum1['generation']==1]
    pcloud2 = parsum2.loc[parsum2['generation']==1]
    #there should be more fronts when beta is tighter
    assert pcloud1['nsga2_front'].max() > pcloud2['nsga2_front'].max()

def ppd_part_2_3_test():
    ppd_part2()
    #ppd_part3()

    # arc2 = pd.read_csv(os.path.join("ppd_fitness_test_sklearn","master1","pest_ppd_fitness.pareto.archive.summary.csv"))
    # arc3 = pd.read_csv(os.path.join("ppd_fitness_test_obslink","master1","pest_ppd_fitness.pareto.archive.summary.csv"))
    # assert arc2.shape == arc3.shape
    # for col in ["obj_1","obj_2"]:
    #     diff = np.abs(arc2[col] - arc3[col])
    #     print(diff.max())
    #     assert diff.max() < 1e-6
    # diff = np.abs(arc2["obj_2_sd"].values - arc3["obj_2_stdev"].values)
    # print(diff.max())
    # assert diff.max() < 1e-6
    

def ppd_risk_objective_test():
    """NSGA_PPD with _risk_ as an objective alongside the two obs objectives (with sd). _risk_
    has no sd, so it is treated as known exactly in the dominance probability.
    """
    test_d = "ppd_fitness_test"
    parsum = ppd_fitness(ppd_beta=0.5, master_dir="master_risk", test_d=test_d, risk_objective=True)
    parsum.columns = parsum.columns.str.lower()
    assert "_risk_" in parsum.columns, "risk objective missing from the pareto summary"
    assert parsum["generation"].max() == 1, "the run should finish generation 1"
    gen1 = parsum.loc[parsum["generation"] == 1]
    front = gen1.loc[gen1["nsga2_front"] == 1]
    assert front.shape[0] > 0
    # risk is maximized and known exactly, so the member with the highest risk can't be
    # dominated - it has to be on the first front
    assert front["_risk_"].max() >= gen1["_risk_"].max() - 1.0e-10


def ppd_pi_objective_test():
    """NSGA_PPD with a prior info objective in mou_objectives and no sd output for it. prior
    info has no uncertainty, so mou takes its sd as zero and says so in the rec file
    """
    test_d = "ppd_fitness_test"
    m_d = os.path.join(test_d, "master_pi")
    parsum = ppd_fitness(ppd_beta=0.5, master_dir="master_pi", test_d=test_d, pi_objective=True)
    parsum.columns = parsum.columns.str.lower()
    assert "pi_x2" in parsum.columns, "prior info objective missing from the pareto summary"
    assert parsum["generation"].max() == 1, "the run should finish generation 1"
    with open(os.path.join(m_d, "pest_ppd_fitness.rec"), "r") as f:
        rec = f.read().lower()
    assert "prior information objective 'pi_x2' has no uncertainty" in rec
    gen1 = parsum.loc[parsum["generation"] == 1]
    front = gen1.loc[gen1["nsga2_front"] == 1]
    assert front.shape[0] > 0
    # pi_x2 is minimized and known exactly (every member is feasible - this problem has no
    # constraints), so the member with the lowest pi_x2 can't be dominated - it has to be on
    # the first front
    assert front["pi_x2"].min() <= gen1["pi_x2"].min() + 1.0e-10


def ppd_no_objectives_test():
    """NSGA_PPD without mou_objectives: mou takes obj_1 and obj_2 as objectives (the only
    nonzero weighted obs in a less/greater group) and finds their sd obs as usual. this used to
    stop with map::at because the sd lookup only ran for mou_objectives
    """
    test_d = "ppd_fitness_test"
    m_d = os.path.join(test_d, "master_noobj")
    parsum = ppd_fitness(ppd_beta=0.5, master_dir="master_noobj", test_d=test_d, no_objectives=True)
    parsum.columns = parsum.columns.str.lower()
    assert parsum["generation"].max() == 1, "the run should finish generation 1"
    with open(os.path.join(m_d, "pest_ppd_fitness.rec"), "r") as f:
        rec = f.read().lower()
    assert "'mou_objectives' not passed" in rec
    for o in ["obj_1", "obj_2"]:
        assert "found ppd standard deviation observation: '{0}_sd' for objective: '{0}'".format(o) in rec, o
    # the sd obs are zero weighted, so mou never lists them as objectives
    for line in rec.split("\n"):
        if ("minimize" in line) or ("maximize" in line):
            assert "_sd" not in line, line


def ppd_sd_obs_weight_test():
    """an objective's sd obs with a nonzero weight stops mou at setup, both with and without
    mou_objectives
    """
    test_d = "ppd_fitness_test"
    for no_objectives in [False, True]:
        t_d = scratch_template(os.path.join(test_d, "template"))
        pst = _ppd_pst(t_d)
        pst.observation_data.loc["obj_2_sd", "weight"] = 1.0
        pst.control_data.noptmax = 1
        pst.pestpp_options['mou_env_selector'] = 'NSGA_PPD'
        pst.pestpp_options['mou_dv_population_file'] = 'fitness_test.dv_pop.csv'
        pst.pestpp_options['mou_obs_population_restart_file'] = 'fitness_test.obs_pop.csv'
        if no_objectives:
            pst.pestpp_options.pop("mou_objectives", None)
        pst.write(os.path.join(t_d, "pest_ppd_fitness.pst"), version=2)
        # the error comes before any runs, so no workers are needed
        try:
            pyemu.os_utils.run("{0} pest_ppd_fitness.pst".format(exe_path), cwd=t_d)
        except Exception:
            pass
        else:
            raise Exception("mou should have stopped on the nonzero weighted sd obs")
        with open(os.path.join(t_d, "pest_ppd_fitness.rec"), "r") as f:
            rec = f.read().lower()
        assert "ppd standard deviation observation 'obj_2_sd' for objective 'obj_2' has a nonzero weight" in rec, no_objectives


def mou_zero_weight_pi_objective_test():
    """a zero weighted prior info eq listed in mou_objectives stops mou at setup - it can't be
    an objective. (zero weighted obs in mou_objectives already stopped mou.) not ppd specific
    """
    test_d = "ppd_fitness_test"
    t_d = scratch_template(os.path.join(test_d, "template"))
    pst = _ppd_pst(t_d)
    pst.add_pi_equation(["x3"], pilbl="pi_x3", rhs=0.0, weight=0.0, obs_group="less_piobj")
    pst.pestpp_options["mou_objectives"] = "obj_1,obj_2,pi_x3"
    pst.control_data.noptmax = 1
    pst.pestpp_options['mou_dv_population_file'] = 'fitness_test.dv_pop.csv'
    pst.pestpp_options['mou_obs_population_restart_file'] = 'fitness_test.obs_pop.csv'
    pst.write(os.path.join(t_d, "pest_ppd_fitness.pst"), version=2)
    # the error comes before any runs, so no workers are needed
    try:
        pyemu.os_utils.run("{0} pest_ppd_fitness.pst".format(exe_path), cwd=t_d)
    except Exception:
        pass
    else:
        raise Exception("mou should have stopped on the zero weighted prior info objective")
    with open(os.path.join(t_d, "pest_ppd_fitness.rec"), "r") as f:
        rec = f.read().lower()
    assert "zero weighted prior information equations, which can't be objectives: pi_x3" in rec


def mou_zero_weight_obs_objective_test():
    """a zero weighted obs listed in mou_objectives stops mou at setup, with the same kind of
    message as a zero weighted prior info eq. not ppd specific
    """
    test_d = "ppd_fitness_test"
    t_d = scratch_template(os.path.join(test_d, "template"))
    pst = _ppd_pst(t_d)
    pst.observation_data.loc["obj_2", "weight"] = 0.0
    pst.pestpp_options["mou_objectives"] = "obj_1,obj_2"
    pst.control_data.noptmax = 1
    pst.pestpp_options['mou_dv_population_file'] = 'fitness_test.dv_pop.csv'
    pst.pestpp_options['mou_obs_population_restart_file'] = 'fitness_test.obs_pop.csv'
    pst.write(os.path.join(t_d, "pest_ppd_fitness.pst"), version=2)
    try:
        pyemu.os_utils.run("{0} pest_ppd_fitness.pst".format(exe_path), cwd=t_d)
    except Exception:
        pass
    else:
        raise Exception("mou should have stopped on the zero weighted obs objective")
    with open(os.path.join(t_d, "pest_ppd_fitness.rec"), "r") as f:
        rec = f.read().lower()
    assert "zero weighted observations, which can't be objectives: obj_2" in rec


if __name__ == "__main__":
    #test_d = "ppd_fitness_test_sklearn"
    #parsum1 = ppd_fitness(ppd_beta = 0.5, master_dir = None,test_d=test_d)
    #ppd_part2()
    ppd_part1_test()
    ppd_part_2_3_test()


