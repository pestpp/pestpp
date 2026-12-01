# TODO: test variance and mean of draws, add chenoliver and test approx and full solution
import os
import shutil
import platform
import numpy as np
import scipy.linalg
import pandas as pd
import platform
import matplotlib.pyplot as plt
import pyemu


from fixture_utils import scratch_template
# the old path system before moving to separate benchmarks repo
# intel = False
# if "windows" in platform.platform().lower():
#     if intel:
#         exe_path = os.path.join("..", "..", "..", "bin", "iwin", "ipestpp-ies.exe")
#     else:
#         exe_path = os.path.join("..", "..", "..", "bin", "win", "pestpp-ies.exe")
# elif "darwin" in platform.platform().lower():
#     exe_path = os.path.join("..", "..", "..", "bin", "mac", "pestpp-ies")
# else:
#     exe_path = os.path.join("..", "..", "..", "bin", "linux", "pestpp-ies")

bin_path = os.path.join("test_bin")
if "linux" in platform.platform().lower():
    bin_path = os.path.join(bin_path, "linux")
elif "darwin" in platform.platform().lower() or "macos" in platform.platform().lower():
    bin_path = os.path.join(bin_path, "mac")
else:
    bin_path = os.path.join(bin_path, "win")

bin_path = os.path.abspath("test_bin")
os.environ["PATH"] += os.pathsep + bin_path

# case of either appveyor, travis or local
if os.path.exists(os.path.join("pestpp", "bin")):
    bin_path = os.path.join("..", "..", "pestpp", "bin")
else:
    bin_path = os.path.join("..", "..", "..", "..", "pestpp", "bin")

if "windows" in platform.platform().lower():
    exe_path = os.path.join(bin_path, "win", "pestpp-ies.exe")
elif "darwin" in platform.platform().lower() or "macos" in platform.platform().lower():
    exe_path = os.path.join(bin_path, "mac", "pestpp-ies")
else:
    exe_path = os.path.join(bin_path, "linux", "pestpp-ies")

noptmax = 3

compare_files = ["pest.phi.actual.csv", "pest.phi.meas.csv", "pest.phi.regul.csv",
                 "pest.{0}.par.csv".format(noptmax), "pest.{0}.obs.csv".format(noptmax),
                 "pest.{0}.par.csv".format(0), "pest.obs+noise.csv"]
diff_tol = 1.0e-6
port = 4016
num_reals = 10


def tenpar_xsec_aal_sigma_dist_test():
    """testing what happens with really large sigma dist for aal"""

    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_aal_sigma_dist_test")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pst.pestpp_options = {}
    pst.pestpp_options["ies_num_reals"] = 50
    pst.pestpp_options["ies_autoadaloc_sigma_dist"] = 2.0
    pst.pestpp_options["ies_autoadaloc"] = True
    pst.pestpp_options["ies_verbose_level"] = 4
    pst.control_data.noptmax = 4
    pst.write(os.path.join(template_d, "pest_aal_sigma_dist.pst"))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)


    # pyemu.os_utils.start_workers(template_d, exe_path, "pest_aal_sigma_dist.pst", num_workers=10,
    #                              master_dir=test_d, verbose=True, worker_root=model_d,
    #                             port=port)
    pyemu.os_utils.run("{0} pest_aal_sigma_dist.pst".format(exe_path),cwd=test_d)


    df = pd.read_csv(os.path.join(test_d, "pest_aal_sigma_dist.1.autoadaloc.csv"))
    df.loc[:, "parnme"] = df.parnme.str.lower()
    df.loc[:, "obsnme"] = df.obsnme.str.lower()
    print(df.iloc[0, :])

    test_d = test_d+"_dummy"
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    with open(os.path.join(test_d,"dummy.dat.tpl"),'w') as f:
        f.write("ptf ~\n")
        f.write(" ~ dummy1  ~\n ~ dummy2   ~\n~   dummy3    ~\n ~    dummy4   ~\n")
    df = pst.add_parameters(os.path.join(test_d,"dummy.dat.tpl"),os.path.join(test_d,"dummy.dat"),pst_path=".")
    pst.parameter_data.loc[df.parnme,"pargp"] = "dummy"
    pst.pestpp_options["ies_autoadaloc_indicator_pars"] = df.parnme.tolist()
    pst.write(os.path.join(test_d, "pest_aal_sigma_dist_indicator.pst"))
    pyemu.os_utils.run("{0} pest_aal_sigma_dist_indicator.pst".format(exe_path),cwd=test_d)

    phi = pd.read_csv(os.path.join(test_d,"pest_aal_sigma_dist_indicator.phi.actual.csv"))
    pcs = pd.read_csv(os.path.join(test_d,"pest_aal_sigma_dist_indicator.{0}.pcs.csv".format(phi.iteration.max())),index_col=0)
    print(pcs.loc["dummy","mean_change"])
    assert np.abs(pcs.loc["dummy","mean_change"]) < 1e-7
    print(pcs.loc["dummy","std_change"])
    assert np.abs(pcs.loc["dummy","std_change"]) < 1e-7
    


    # fig,axes = plt.subplots(pst.npar_adj,pst.nnz_obs,figsize=(6.5,11))

    # for i,pname in enumerate(pst.adj_par_names):
    #     for j,oname in enumerate(pst.nnz_obs_names):
    #         ddf = df.loc[df.apply(lambda x: x.parnme==pname and x.obsnme==oname,axis=1),:].iloc[0,:]
    #         ax = axes[i,j]
    #         print(ddf.iloc[6:])
    #         ddf.iloc[6:].apply(np.float).hist(ax=ax,bins=10,facecolor='b',alpha=0.5)
    #         ylim = ax.get_ylim()
    #         ylim = [0,ylim[1]*1.5]
    #         ax.plot([ddf.loc["correlation_coeff"],ddf.loc["correlation_coeff"]],ylim,"r",label="estimate")
    #         mn,std = ddf.loc["background_mean"], ddf.loc["background_stdev"]
    #         ax.plot([mn,mn],ylim,"b-", label="bg mean")
    #         for m,c in zip([1,2,3],["--","-.",":"]):
    #             ax.plot([mn+(m*std),mn+(m*std)],ylim,color="b",ls=c,label="{0} bg std".format(m))
    #             ax.plot([mn - (m * std), mn - (m * std)], ylim, color="b",ls=c)
    #         ax.grid()
    #         ax.set_ylim(ylim)
    #         ax.set_xlim(-1,1)
    #         ax.set_yticks([])
    #         kept = bool(ddf.loc["kept"])
    #         ax.set_title("{0} - {1}, kept: {2}".format(pname,oname,kept),loc="left")
    # ax.legend()
    # plt.tight_layout()
    # plt.savefig("aal_10par_2sigma.pdf")
    # plt.show()


def tenpar_xsec_aal_invest():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_aal_test")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pst.pestpp_options = {}
    pst.pestpp_options["ies_num_reals"] = 100
    pst.pestpp_options["ies_lambda_mults"] = 0.0000001
    pst.pestpp_options["lambda_scale_fac"] = 0.00001
    # pst.pestpp_options["ies_autoadaloc"] = True
    pe = pyemu.ParameterEnsemble.from_gaussian_draw(pst=pst, cov=pyemu.Cov.from_parameter_data(pst), num_reals=100)
    pe.loc[:, pst.adj_par_names[:2]] = pst.parameter_data.loc[pst.adj_par_names[0], "parlbnd"]

    pe.to_csv(os.path.join(template_d, "bound_par.csv"))
    pst.pestpp_options["ies_par_en"] = "bound_par.csv"
    pst.pestpp_options["ies_enforce_bounds"] = False
    pst.pestpp_options["ies_verbose_level"] = 3
    pst.control_data.noptmax = 1
    pst.write(os.path.join(template_d, "pest_aal.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_aal.pst", num_workers=30,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)

    # pst.pestpp_options = {}
    # pst.control_data.noptmax = -1
    # pst.write(os.path.join(test_d, "pest_aal_jco.pst"))
    # pyemu.os_utils.run("{0} pest_aal_jco.pst".format(exe_path.replace("-ies","-glm")),cwd=test_d)

    # df = pd.read_csv(os.path.join(test_d,"pest_aal."))


def tenpar_base_run_test():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_base_test")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.pestpp_options = {}
    pst.pestpp_options["ies_num_reals"] = 10
    pst.pestpp_options["ies_include_base"] = True
    pst.control_data.noptmax = -1

    pst.write(os.path.join(template_d, "pest_base.pst"))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} pest_base.pst".format(exe_path), cwd=test_d)

    pst.control_data.noptmax = 0
    pst.write(os.path.join(template_d, "pest_base.pst"))
    pyemu.os_utils.run("{0} pest_base.pst".format(exe_path.replace("-ies", "-glm")), cwd=test_d)

    oe = pd.read_csv(os.path.join(test_d, "pest_base.0.obs.csv"), index_col=0)
    pst = pyemu.Pst(os.path.join(test_d, "pest_base.pst"))
    print(oe.loc["base", :])
    print(pst.res.modelled)
    d = oe.loc["base", :] - pst.res.modelled
    assert d.sum() == 0.0, d

    pst.control_data.noptmax = 0
    pst.observation_data.loc[:, "weight"] = 0.0
    pst.write(os.path.join(test_d, "pest_base.pst"))
    pyemu.os_utils.run("{0} pest_base.pst".format(exe_path), cwd=test_d)


def tenpar_base_par_file_test():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_parfile1")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.pestpp_options = {}
    pst.pestpp_options["ies_num_reals"] = 10
    pst.pestpp_options["ies_lambda_mults"] = 1.0
    pst.pestpp_options["lambda_scale_fac"] = 1.0
    pst.pestpp_options["ies_include_base"] = True
    pst.control_data.noptmax = 2

    pst.write(os.path.join(template_d, "pest_base.pst"))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} pest_base.pst".format(exe_path), cwd=test_d)
    assert os.path.exists(os.path.join(test_d, "pest_base.1.base.par"))
    assert os.path.exists(os.path.join(test_d, "pest_base.2.base.par"))

    pe = pd.read_csv(os.path.join(test_d, "pest_base.1.par.csv"), index_col=0)
    pvals = pyemu.pst_utils.read_parfile(os.path.join(test_d, "pest_base.1.base.par"))
    d = pe.loc["base", pvals.index.values].values - pvals.parval1.values
    print(d)
    assert np.abs(d).max() < 1.0e-5
    pe = pd.read_csv(os.path.join(test_d, "pest_base.2.par.csv"), index_col=0)
    pvals = pyemu.pst_utils.read_parfile(os.path.join(test_d, "pest_base.2.base.par"))
    d = pe.loc["base", pvals.index.values].values - pvals.parval1.values
    print(d)
    assert np.abs(d).max() < 1.0e-5


def tenpar_xsec_combined_autoadaloc_test():
    """testing combined matrix + autoadaloc"""
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_comb_aal_test1")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pst.pestpp_options = {}
    pst.pestpp_options["ies_num_reals"] = 50
    pst.control_data.noptmax = -1
    pst.write(os.path.join(template_d, "pest_aal.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_aal.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)

    mat = pyemu.Matrix.from_names(pst.nnz_obs_names, pst.adj_par_names).to_dataframe()
    mat.loc[:, :] = 1
    mat.loc[:, pst.adj_par_names[::2]] = 0
    pyemu.Matrix.from_dataframe(mat).to_ascii(os.path.join(template_d, "loc.mat"))

    pst.pestpp_options["ies_localizer"] = "loc.mat"
    pst.pestpp_options["ies_par_en"] = "pest_aal.0.par.csv"
    pst.pestpp_options["ies_obs_en"] = "pest_aal.obs+noise.csv"
    pst.pestpp_options["ies_restart_obs_en"] = "pest_aal.0.obs.csv"
    pst.pestpp_options["ies_autoadaloc"] = True
    pst.pestpp_options["ies_verbose_level"] = 3
    pst.control_data.noptmax = 1

    pe = pyemu.ParameterEnsemble.from_dataframe(df=pd.read_csv(os.path.join(test_d, "pest_aal.0.par.csv"), index_col=0),
                                                pst=pst)

    oe = pyemu.ObservationEnsemble.from_dataframe(
        df=pd.read_csv(os.path.join(test_d, "pest_aal.0.obs.csv"), index_col=0), pst=pst)

    for f in ["pest_aal.0.par.csv", "pest_aal.obs+noise.csv", "pest_aal.0.obs.csv"]:
        shutil.copy2(os.path.join(test_d, f), os.path.join(template_d, f))

    pst.write(os.path.join(template_d, "pest_aal_restart.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_aal_restart.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    df = pyemu.Matrix.from_ascii(os.path.join(test_d, "pest_aal_restart.1.autoadaloc.tCC.mat")).to_dataframe()
    print(df.loc[:, pst.adj_par_names[::2]].sum())
    pe2 = pd.read_csv(os.path.join(test_d, "pest_aal_restart.0.par.csv"))
    diff = pe - pe2
    print(diff.loc[:, pst.adj_par_names[::2]].sum())
    assert df.loc[:, pst.adj_par_names[::2]].sum().sum() == 0.0
    assert diff.loc[:, pst.adj_par_names[::2]].sum().sum() == 0.0


def freyberg_aal_test():
    import flopy
    model_d = "ies_freyberg"
    test_d = os.path.join(model_d, "master_aal_test")
    template_d = scratch_template(os.path.join(model_d, "template"))
    m = flopy.modflow.Modflow.load("freyberg.nam", model_ws=template_d, load_only=[], check=False)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # print("loading pst")
    pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))

    par = pst.parameter_data

    par = pst.parameter_data
    par.loc[:, "partrans"] = "fixed"
    par.loc[par.pargp == "hk", "partrans"] = "log"

    pst.pestpp_options = {}
    pst.pestpp_options["ies_num_reals"] = 10
    pst.pestpp_options["ies_subset_size"] = 10
    pst.pestpp_options["ies_num_threads"] = 20
    pst.pestpp_options["ies_lambda_mults"] = [1.0]
    pst.pestpp_options["lambda_scale_fac"] = 1.0
    # pst.pestpp_options["ies_include_base"] = False
    # pst.pestpp_options["ies_par_en"] = "par_local.csv"
    pst.pestpp_options["ies_use_approx"] = False
    pst.pestpp_options["ies_use_prior_scaling"] = True
    # pst.pestpp_options["ies_localizer"] = "localizer.mat"
    pst.pestpp_options["ies_localize_how"] = "par"
    pst.pestpp_options["ies_verbose_level"] = 2
    pst.pestpp_options["ies_save_lambda_en"] = True
    pst.pestpp_options["ies_subset_how"] = "random"
    pst.pestpp_options["ies_accept_phi_fac"] = 1000.0
    pst.pestpp_options["overdue_giveup_fac"] = 10.0
    pst.pestpp_options["ies_autoadaloc"] = True
    pst.pestpp_options["ies_autoadaloc_sigma_dist"] = 1.0
    pst.control_data.noptmax = 1
    pst.write(os.path.join(template_d, "pest_aal.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_aal.pst", num_workers=30, master_dir=test_d,
                                 worker_root=model_d, port=port)

    # autoadaloc ran: with ies_verbose_level > 1 it writes the per-pair correlation screen
    aal_file = os.path.join(test_d, "pest_aal.1.autoadaloc.csv")
    assert os.path.exists(aal_file), aal_file
    assert os.path.exists(os.path.join(test_d, "pest_aal.1.autoadaloc.tCC.mat"))
    aal = pd.read_csv(aal_file)
    # one row per nonzero-weight obs : adjustable par pair, and it kept some but not all of them
    assert aal.shape[0] == pst.nnz_obs * len(pst.adj_par_names), aal.shape
    nkept = aal.kept.sum()
    print("autoadaloc kept", nkept, "of", aal.shape[0])
    assert 0 < nkept < aal.shape[0]
    # kept means the correlation got past the threshold
    k = aal.loc[aal.kept == 1, :]
    assert (k.correlation_coeff.abs() >= k.threshold.abs()).all()

    # ies_save_lambda_en: the par and obs ensembles for the one lambda tested
    phi = pd.read_csv(os.path.join(test_d, "pest_aal.phi.actual.csv"))
    assert phi.iteration.max() == 1
    lam_files = [f for f in os.listdir(test_d) if f.startswith("pest_aal.1.") and ".lambda." in f]
    print(lam_files)
    for tag in [".scale.par.csv", ".scale.obs.csv"]:
        fs = [f for f in lam_files if f.endswith(tag)]
        assert len(fs) == 1, (tag, lam_files)
        df = pd.read_csv(os.path.join(test_d, fs[0]), index_col=0)
        assert df.shape[0] == pd.read_csv(os.path.join(test_d, "pest_aal.0.par.csv"), index_col=0).shape[0]


def freyberg_combined_aal_test():
    import flopy
    model_d = "ies_freyberg"
    test_d = os.path.join(model_d, "master_combined_aal_test")
    template_d = scratch_template(os.path.join(model_d, "template"))
    m = flopy.modflow.Modflow.load("freyberg.nam", model_ws=template_d, load_only=[], check=False)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # print("loading pst")
    pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))

    m = flopy.modflow.Modflow.load("freyberg.nam", model_ws=template_d, load_only=[], check=False)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # print("loading pst")

    par = pst.parameter_data
    par.loc[:, "partrans"] = "fixed"
    par.loc[par.pargp == "hk", "partrans"] = "log"

    par_adj = par.loc[pst.adj_par_names, :].copy()
    par_adj.loc[:, "i"] = par_adj.parnme.apply(lambda x: int(x.split('_')[1][1:]))
    par_adj.loc[:, "j"] = par_adj.parnme.apply(lambda x: int(x.split('_')[2][1:]))
    par_adj.loc[:, "x"] = par_adj.apply(lambda x: m.modelgrid.xcellcenters[x.i, x.j], axis=1)
    par_adj.loc[:, "y"] = par_adj.apply(lambda x: m.modelgrid.ycellcenters[x.i, x.j], axis=1)

    pst.observation_data.loc["flx_river_l_19700102", "weight"] = 0.0
    obs_nz = pst.observation_data.loc[pst.nnz_obs_names, :].copy()
    obs_nz.loc[:, "i"] = obs_nz.obsnme.apply(lambda x: int(x[6:8]))
    obs_nz.loc[:, "j"] = obs_nz.obsnme.apply(lambda x: int(x[9:11]))
    obs_nz.loc[:, 'x'] = obs_nz.apply(lambda x: m.modelgrid.xcellcenters[x.i, x.j], axis=1)
    obs_nz.loc[:, 'y'] = obs_nz.apply(lambda x: m.modelgrid.ycellcenters[x.i, x.j], axis=1)

    dfs = []
    v = pyemu.geostats.ExpVario(contribution=1.0, a=1000)
    for name in pst.nnz_obs_names:
        x, y = obs_nz.loc[name, ['x', 'y']].values
        # print(name,x,y)
        p = par_adj.copy()
        # p.loc[:,"dist"] = p.apply(lambda xx: np.sqrt((xx.x - x)**2 + (xx.y - y)**2),axis=1)
        # print(p.dist.max(),p.dist.min())
        cc = v.covariance_points(x, y, p.x, p.y)
        # print(cc.min(),cc.max())
        dfs.append(cc)

    df = pd.concat(dfs, axis=1)
    df.columns = pst.nnz_obs_names

    mat = pyemu.Matrix.from_dataframe(df.T)
    tol = 0.35

    mat.x[mat.x < tol] = 0.0
    mat.to_ascii(os.path.join(template_d, "localizer.mat"))
    df_tol = mat.to_dataframe()
    par_sum = df_tol.sum(axis=0)

    zero_cond_pars = list(par_sum.loc[par_sum == 0.0].index)
    print(zero_cond_pars)

    par = pst.parameter_data

    pst.pestpp_options = {}
    pst.pestpp_options["ies_num_reals"] = 10
    pst.pestpp_options["ies_subset_size"] = 10
    pst.pestpp_options["ies_num_threads"] = 20
    pst.pestpp_options["ies_lambda_mults"] = [1.0]
    pst.pestpp_options["lambda_scale_fac"] = 1.0
    # pst.pestpp_options["ies_include_base"] = False
    # pst.pestpp_options["ies_par_en"] = "par_local.csv"
    pst.pestpp_options["ies_use_approx"] = False
    pst.pestpp_options["ies_use_prior_scaling"] = True
    pst.pestpp_options["ies_localizer"] = "localizer.mat"
    pst.pestpp_options["ies_localize_how"] = "par"
    pst.pestpp_options["ies_verbose_level"] = 2
    pst.pestpp_options["ies_save_lambda_en"] = True
    pst.pestpp_options["ies_subset_how"] = "random"
    pst.pestpp_options["ies_accept_phi_fac"] = 1000.0
    pst.pestpp_options["overdue_giveup_fac"] = 10.0
    pst.pestpp_options["ies_autoadaloc"] = True
    pst.pestpp_options["ies_autoadaloc_sigma_dist"] = 1.0
    pst.control_data.noptmax = 1
    pst.write(os.path.join(template_d, "pest_aal.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_aal.pst", num_workers=30, master_dir=test_d,
                                 worker_root=model_d, port=port)

    pr = pd.read_csv(os.path.join(test_d, "pest_aal.0.par.csv")).loc[:, zero_cond_pars]
    pt = pd.read_csv(os.path.join(test_d, "pest_aal.{0}.par.csv".format(pst.control_data.noptmax))).loc[:,
         zero_cond_pars]

    diff = pr - pt
    print(diff.apply(lambda x: np.abs(x)).max().max())
    assert diff.apply(lambda x: np.abs(x)).max().max() == 0.0


def freyberg_aal_invest():
    import flopy
    model_d = "ies_freyberg"
    test_d = os.path.join(model_d, "master_aal_glm_jco")
    template_d = scratch_template(os.path.join(model_d, "template"))
    jco_file = os.path.join(test_d, "pest_aal_jco.jcb")
    if not os.path.exists(jco_file):
        pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))
        pst.control_data.noptmax = -1
        pst.write(os.path.join(template_d, "pest_aal_jco.pst"))
        pyemu.os_utils.start_workers(template_d, exe_path.replace("-ies", "-glm"), "pest_aal_jco.pst", 30,
                                     worker_root=model_d, master_dir=test_d, port=port, verbose=True)
    jco = pyemu.Jco.from_binary(jco_file).to_dataframe()

    test_d = os.path.join(model_d, "master_combined_aal_test")
    m = flopy.modflow.Modflow.load("freyberg.nam", model_ws=template_d, load_only=[], check=False)
    tcc = pyemu.Matrix.from_ascii(os.path.join(test_d, "pest_aal.1.autoadaloc.tCC.mat")).to_dataframe()
    pnames = pd.DataFrame({"name": tcc.columns.values})
    pnames.loc[:, "i"] = pnames.name.apply(lambda x: int(x.split('_')[1][1:]))
    pnames.loc[:, "j"] = pnames.name.apply(lambda x: int(x.split('_')[2][1:]))
    pdict = {n: (i, j) for n, i, j in zip(pnames.name, pnames.i, pnames.j)}

    test_d = os.path.join(model_d, "master_aal_test")
    tcc2 = pyemu.Matrix.from_ascii(os.path.join(test_d, "pest_aal.1.autoadaloc.tCC.mat")).to_dataframe()
    pnames2 = pd.DataFrame({"name": tcc2.columns.values})
    pnames2.loc[:, "i"] = pnames2.name.apply(lambda x: int(x.split('_')[1][1:]))
    pnames2.loc[:, "j"] = pnames2.name.apply(lambda x: int(x.split('_')[2][1:]))
    pdict2 = {n: (i, j) for n, i, j in zip(pnames2.name, pnames2.i, pnames2.j)}

    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(os.path.join(test_d, "compare_sens_cc.pdf")) as pdf:
        for obs in tcc.index:
            i, j = None, None
            if obs.startswith("c00"):
                # continue
                i = int(obs[6:8])
                j = int(obs[9:11])
            tcc_obs = tcc.loc[obs, :].apply(lambda x: np.abs(x))
            jco_obs = jco.loc[obs, :].apply(lambda x: np.abs(x))
            print(tcc_obs)
            arr_cc = np.zeros((m.nrow, m.ncol))
            arr_jco = np.zeros((m.nrow, m.ncol))

            tcc_obs2 = tcc2.loc[obs, :].apply(lambda x: np.abs(x))
            arr_cc2 = np.zeros((m.nrow, m.ncol))

            for n, v, v2 in zip(tcc_obs.index, tcc_obs.values, tcc_obs2.values):
                if not "hk" in n:
                    continue
                arr_cc[pdict[n][0], pdict[n][1]] = v
                arr_jco[pdict[n][0], pdict[n][1]] = jco_obs[n]
                arr_cc2[pdict2[n][0], pdict2[n][1]] = v2
            fig = plt.figure(figsize=(13, 6))

            ax = plt.subplot(131, aspect="equal")
            ax2 = plt.subplot(132, aspect="equal")
            ax3 = plt.subplot(133, aspect="equal")

            arr_cc = arr_cc / arr_cc.max()
            arr_jco = arr_jco / arr_jco.max()
            arr_cc2 = arr_cc2 / arr_cc2.max()
            arr_cc = np.ma.masked_where(arr_cc < 1.0e-6, arr_cc)
            arr_jco = np.ma.masked_where(arr_jco < 1.0e-6, arr_jco)
            c = ax.pcolormesh(m.modelgrid.xcellcenters, m.modelgrid.ycellcenters, arr_cc2, alpha=0.5, vmin=0, vmax=1)
            # plt.colorbar(c,ax=ax)
            c1 = ax2.pcolormesh(m.modelgrid.xcellcenters, m.modelgrid.ycellcenters, arr_cc, alpha=0.5, vmin=0, vmax=1)
            c2 = ax3.pcolormesh(m.modelgrid.xcellcenters, m.modelgrid.ycellcenters, arr_jco, alpha=0.5, vmin=0, vmax=1)

            # plt.colorbar(c2,ax=ax2,fraction=0.046, pad=0.04)
            if i is not None:
                ax.scatter([m.modelgrid.xcellcenters[i, j]], [m.modelgrid.ycellcenters[i, j]], marker='.', s=50)
                ax2.scatter([m.modelgrid.xcellcenters[i, j]], [m.modelgrid.ycellcenters[i, j]], marker='.', s=50)
                ax3.scatter([m.modelgrid.xcellcenters[i, j]], [m.modelgrid.ycellcenters[i, j]], marker='.', s=50)

            ax.set_title("A.) estimated CC".format(obs), fontsize=12, loc="left")
            ax2.set_title("B.) distance loc + estimated CC".format(obs), fontsize=12, loc="left")
            ax3.set_title("C.) normalized JCO row".format(obs), fontsize=12, loc="left")
            for ax in [ax, ax2, ax3]:
                ax.set_xticks([])
                ax.set_yticks([])

            plt.tight_layout()
            pdf.savefig()
            plt.close(fig)


def tenpar_high_phi_test():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_high_phi_test")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # shutil.copytree(template_d, test_d)
    pst.pestpp_options = {}
    pst.pestpp_options["ies_num_reals"] = 10
    pst.pestpp_options["ies_lambda_mults"] = 1.0
    pst.pestpp_options["lambda_scale_fac"] = [0.9, 1.0]
    pst.pestpp_options['ies_subset_size'] = 10
    pst.pestpp_options["ies_debug_high_subset_phi"] = True
    pst.pestpp_options["ies_update_by_reals"] = False
    pst.control_data.noptmax = 1
    pst.write(os.path.join(template_d, "pest_high_phi.pst"))
    #pyemu.os_utils.start_workers(template_d, exe_path, "pest_high_phi.pst", num_workers=10,
    #                             master_dir=test_d, verbose=True, worker_root=model_d,
    #                             port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path,"pest_high_phi.pst"),cwd=test_d)
    phi1 = pd.read_csv(os.path.join(test_d, "pest_high_phi.phi.actual.csv"), index_col=0)
    pst.pestpp_options = {}
    pst.pestpp_options["ies_num_reals"] = 10
    pst.pestpp_options["ies_lambda_mults"] = 1.0
    pst.pestpp_options["lambda_scale_fac"] = [0.9, 1.0]
    pst.pestpp_options['ies_subset_size'] = 10
    pst.pestpp_options["ies_update_by_reals"] = False
    # pst.pestpp_options["ies_debug_high_subset_phi"] =True
    pst.control_data.noptmax = 1
    pst.write(os.path.join(template_d, "pest_high_phi.pst"))
    #pyemu.os_utils.start_workers(template_d, exe_path, "pest_high_phi.pst", num_workers=10,
    #                             master_dir=test_d, verbose=True, worker_root=model_d,
    #                             port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path,"pest_high_phi.pst"),cwd=test_d)  
    phi2 = pd.read_csv(os.path.join(test_d, "pest_high_phi.phi.actual.csv"), index_col=0)
    diff = phi1 - phi2
    print(diff)
    assert diff.max().max() == 0.0

    pst.pestpp_options = {}
    pst.pestpp_options["ies_num_reals"] = 10
    pst.pestpp_options["ies_lambda_mults"] = 1.0
    pst.pestpp_options["lambda_scale_fac"] = [0.9, 1.0]
    pst.pestpp_options['ies_subset_size'] = 10
    pst.pestpp_options["ies_debug_high_upgrade_phi"] = True
    pst.pestpp_options["ies_update_by_reals"] = False
    pst.control_data.noptmax = 1
    pst.write(os.path.join(template_d, "pest_high_phi.pst"))
    #pyemu.os_utils.start_workers(template_d, exe_path, "pest_high_phi.pst", num_workers=10,
    #                             master_dir=test_d, verbose=True, worker_root=model_d,
    #                             port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path,"pest_high_phi.pst"),cwd=test_d)
    phi3 = pd.read_csv(os.path.join(test_d, "pest_high_phi.phi.actual.csv"), index_col=0)
    diff = phi3 - phi2
    assert diff.max().max() == 0.0

    pst.pestpp_options = {}
    pst.pestpp_options["ies_num_reals"] = 10
    pst.pestpp_options["ies_lambda_mults"] = [0.5, 1.0]
    pst.pestpp_options["lambda_scale_fac"] = [0.9, 1.0]
    pst.pestpp_options['ies_subset_size'] = 5
    pst.pestpp_options["ies_debug_high_upgrade_phi"] = True
    pst.pestpp_options["ies_debug_fail_subset"] = True
    pst.pestpp_options["ies_debug_fail_remainder"] = True
    pst.pestpp_options["ies_debug_bad_phi"] = True
    pst.control_data.noptmax = 3
    pst.write(os.path.join(template_d, "pest_high_phi.pst"))
    #pyemu.os_utils.start_workers(template_d, exe_path, "pest_high_phi.pst", num_workers=10,
    #                             master_dir=test_d, verbose=True, worker_root=model_d,
    #                             port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path,"pest_high_phi.pst"),cwd=test_d)
    phi4 = pd.read_csv(os.path.join(test_d, "pest_high_phi.phi.actual.csv"), index_col=0)
    assert os.path.exists(os.path.join(test_d, "pest_high_phi.3.obs.csv"))

    pst.pestpp_options = {}
    pst.pestpp_options["ies_num_reals"] = 10
    pst.pestpp_options["ies_lambda_mults"] = [0.5, 1.0]
    pst.pestpp_options["lambda_scale_fac"] = [0.9, 1.0]
    pst.pestpp_options['ies_subset_size'] = 5
    pst.pestpp_options["ies_debug_high_subset_phi"] = True
    pst.pestpp_options["ies_debug_fail_subset"] = True
    pst.pestpp_options["ies_debug_fail_remainder"] = True
    pst.pestpp_options["ies_debug_bad_phi"] = True
    pst.pestpp_options["ies_center_on"] = "base"
    pst.control_data.noptmax = 3
    pst.write(os.path.join(template_d, "pest_high_phi.pst"))
    #pyemu.os_utils.start_workers(template_d, exe_path, "pest_high_phi.pst", num_workers=10,
    #                             master_dir=test_d, verbose=True, worker_root=model_d,
    #                             port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path,"pest_high_phi.pst"),cwd=test_d)
    phi5 = pd.read_csv(os.path.join(test_d, "pest_high_phi.phi.actual.csv"), index_col=0)
    assert os.path.exists(os.path.join(test_d, "pest_high_phi.3.obs.csv"))



    pst.pestpp_options = {}
    pst.pestpp_options["ies_num_reals"] = 10
    pst.pestpp_options["ies_lambda_mults"] = [0.5, 1.0]
    pst.pestpp_options["lambda_scale_fac"] = [0.9, 1.0]
    pst.pestpp_options['ies_subset_size'] = 5
    #pst.pestpp_options["ies_debug_high_subset_phi"] = True
    #pst.pestpp_options["ies_debug_fail_subset"] = True
    #pst.pestpp_options["ies_debug_fail_remainder"] = True
    #pst.pestpp_options["ies_debug_bad_phi"] = True
    pst.pestpp_options["ies_debug_high_upgrade_phi"] = True
    pst.pestpp_options["ies_center_on"] = "base"
    pst.pestpp_options["ies_no_noise"] = False
    pst.control_data.noptmax = 3
    pst.write(os.path.join(template_d, "pest_high_phi.pst"))
    #pyemu.os_utils.start_workers(template_d, exe_path, "pest_high_phi.pst", num_workers=10,
    #                             master_dir=test_d, verbose=True, worker_root=model_d,
    #                             port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path,"pest_high_phi.pst"),cwd=test_d)
    phi5 = pd.read_csv(os.path.join(test_d, "pest_high_phi.phi.actual.csv"), index_col=0)
    
    assert os.path.exists(os.path.join(test_d, "pest_high_phi.3.obs.csv"))
    for i in range(2):
        rpe_file = os.path.join(test_d,"pest_high_phi.rejected.{0}.par.csv".format(i+1))
        roe_file = os.path.join(test_d,"pest_high_phi.rejected.{0}.obs.csv".format(i+1))
        assert os.path.exists(rpe_file),rpe_file
        assert os.path.exists(roe_file),roe_file
        roe = pd.read_csv(roe_file,index_col=0)
        rpe = pd.read_csv(rpe_file,index_col=0)
        assert roe.shape[0] == rpe.shape[0]

def freyberg_svd_draws_invest():
    import flopy
    model_d = "ies_freyberg"
    test_d = os.path.join(model_d, "master_svd_draws_test")
    template_d = scratch_template(os.path.join(model_d, "template"))
    m = flopy.modflow.Modflow.load("freyberg.nam", model_ws=template_d, load_only=[], check=False)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # print("loading pst")
    pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))
    par = pst.parameter_data

    print(par.pargp.value_counts().sort_values())
    pnames = par.loc[par.pargp == "hk", "parnme"].tolist()
    par.loc[par.pargp != "hk", "partrans"] = "fixed"
    cov = pyemu.Cov.from_binary(os.path.join(template_d, "prior.jcb"))
    pcov = cov.get(pnames, pnames)
    ev, ew = np.linalg.eigh(pcov.as_2d)
    u, s, v = np.linalg.svd(pcov.as_2d, full_matrices=True)
    print(np.sqrt(s))
    print(ev)

    s = np.diag(s)
    eproj = np.dot(ew, np.sqrt(np.diag(ev)))
    sproj = np.dot(u, s)
    # print(eproj.shape,sproj.shape,s.shape)
    diff = u - ew

    # pe = pyemu.ParameterEnsemble.from_gaussian_draw(pst=pst,cov=cov,num_reals=10000)
    # pe = pe.loc[:,pnames]
    # pmat = pe.as_pyemu_matrix()
    # pmat =pmat.get(col_names=pnames)
    # ecov = pmat.T * pmat
    # print(ecov.shape)


def freyberg_center_on_test():
    import flopy
    model_d = "ies_freyberg"
    test_d = os.path.join(model_d, "master_center_on1")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # print("loading pst")
    pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))
    pst.pestpp_options = {"ies_num_reals": 5}
    pst.pestpp_options["ies_lambda_mults"] = 1.0
    pst.pestpp_options["lambda_scale_fac"] = 1.0
    pst.pestpp_options["ies_subset_size"] = 10
    pst.control_data.nphinored = 20
    pst.control_data.noptmax = 6
    pst.write(os.path.join(template_d, "pest_base.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_base.pst", num_workers=5, master_dir=test_d,
                                 worker_root=model_d, port=port)

    base_phi = pd.read_csv(os.path.join(test_d, "pest_base.phi.actual.csv"), index_col=0)
    shutil.copy2(os.path.join(test_d, "pest_base.0.par.csv"), os.path.join(template_d, "par.csv"))
    shutil.copy2(os.path.join(test_d, "pest_base.0.obs.csv"), os.path.join(template_d, "obs.csv"))
    # shutil.copy2(os.path.join(test_d,"pest_base.obs+noise.csv"),os.path.join(template_d,"noise.csv"))
    pst.pestpp_options["ies_par_en"] = "par.csv"
    # pst.pestpp_options["ies_obs_en"] = "noise.csv"
    pst.pestpp_options["ies_restart_obs_en"] = "obs.csv"

    pst.pestpp_options["ies_center_on"] = "base"
    pst.write(os.path.join(template_d, "pest_center_on.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_center_on.pst", num_workers=5, master_dir=test_d,
                                 worker_root=model_d, port=port)
    center_phi = pd.read_csv(os.path.join(test_d, "pest_center_on.phi.actual.csv"), index_col=0)
    print(base_phi.loc[:, "base"])
    print(center_phi.loc[:, "base"])
    check_center_on(test_d, "pest_center_on", "centering on realization: 'base'", base_phi, center_phi)

    pst.pestpp_options["ies_center_on"] = "_median_"
    pst.write(os.path.join(template_d, "pest_center_on.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_center_on.pst", num_workers=5,
                                 master_dir=test_d + "_median",
                                 worker_root=model_d, port=port)
    median_phi = pd.read_csv(os.path.join(test_d + "_median", "pest_center_on.phi.actual.csv"), index_col=0)
    print(median_phi.loc[:, "base"])
    check_center_on(test_d + "_median", "pest_center_on", "centering on ensemble median value", base_phi, median_phi)
    # the two centerings are different upgrades too
    assert not np.allclose(center_phi.loc[1, "mean"], median_phi.loc[1, "mean"])


def check_center_on(m_d, case, center_msg, base_phi, center_phi):
    """check an ies_center_on run against the default (mean-centered) run it restarted from"""
    with open(os.path.join(m_d, case + ".rec"), 'r') as f:
        rec = f.read()
    # pest++ upper-cases realization names in the rec
    assert center_msg.lower() in rec.lower(), "'{0}' not in {1}.rec".format(center_msg, case)
    assert "centering on ensemble mean vector" not in rec
    # restarted from the default run's prior par and obs ensembles, so the prior phi is the same
    cols = [c for c in base_phi.columns if c not in ["total_runs"]]
    d = np.abs(base_phi.loc[0, cols].values.astype(float) - center_phi.loc[0, cols].values.astype(float))
    assert d.max() < 1.0e-6 * max(1.0, np.abs(base_phi.loc[0, "mean"])), d
    # and the centering changed the upgrade
    assert not np.allclose(base_phi.loc[1, "mean"], center_phi.loc[1, "mean"]), \
        "center_on had no effect on the first upgrade"
    # and it still fit
    last = center_phi.index.max()
    assert center_phi.loc[last, "mean"] < center_phi.loc[0, "mean"]


def freyberg_pdc_test():
    import flopy
    model_d = "ies_freyberg"
    test_d = os.path.join(model_d, "master_pdc")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # print("loading pst")
    pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))
    pst.observation_data.loc[pst.nnz_obs_names[0], "obsval"] += 20
    pst.pestpp_options = {"ies_num_reals": 5}
    pst.pestpp_options["ies_lambda_mults"] = 1.0
    pst.pestpp_options["lambda_scale_fac"] = 1.0
    pst.pestpp_options["ies_subset_size"] = 10
    pst.pestpp_options["ies_drop_conflicts"] = True
    pst.pestpp_options["ies_autoadaloc"] = True
    pst.control_data.nphinored = 20
    pst.control_data.noptmax = 1
    pst.write(os.path.join(template_d, "pest_base.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_base.pst", num_workers=5, master_dir=test_d,
                                 worker_root=model_d, port=port)
    
    phi_csv = os.path.join(test_d, "pest_base.phi.actual.csv")
    assert os.path.exists(phi_csv), phi_csv
    pdc_phi = pd.read_csv(phi_csv, index_col=0)
    print(pdc_phi.shape)
    assert pdc_phi.shape[0] == pst.control_data.noptmax + 1
    
    

def freyberg_rcov_test():
    import flopy
    model_d = "ies_freyberg"
    test_d = os.path.join(model_d, "master_rcov")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # print("loading pst")
    pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))
    pst.observation_data.loc[pst.nnz_obs_names[0], "obsval"] += 20
    pst.pestpp_options = {"ies_num_reals": 8}
    pst.pestpp_options["ies_debug_fail_remainder"] = True
    # pst.pestpp_options["ies_lambda_mults"] = 1.0
    # pst.pestpp_options["lambda_scale_fac"] = 1.0
    pst.pestpp_options["ies_subset_size"] = 3
    pst.pestpp_options["ies_drop_conflicts"] = True
    pst.pestpp_options["ies_autoadaloc"] = True
    pst.pestpp_options["ies_save_rescov"] = True
    pst.pestpp_options["ies_verbose_level"] = 1
    pst.control_data.nphinored = 20
    pst.control_data.noptmax = 2
    pst.write(os.path.join(template_d, "pest_rescov.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_rescov.pst", num_workers=8, master_dir=test_d,
                                 worker_root=model_d, port=port)
    # check that the shrunk res cov has the same diag as the org res cov
    org_rescov = pyemu.Cov.from_ascii(os.path.join(test_d, "pest_rescov.2.res.cov"))
    shrunk_rescov = pyemu.Cov.from_ascii(os.path.join(test_d, "pest_rescov.2.shrunk_res.cov"))
    diff = np.abs(np.diag(org_rescov.x) - np.diag(shrunk_rescov.x))
    print(diff)
    assert diff.sum() < 1.0e-6, diff.sum()
    shutil.copy2(os.path.join(test_d, "pest_rescov.2.shrunk_res.cov"), os.path.join(template_d, "post_obs.cov"))
    pst.pestpp_options["obscov"] = "post_obs.cov"
    pst.pestpp_options["ies_drop_conflicts"] = False
    
    pst.write(os.path.join(template_d, "pest_bmw.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_bmw.pst", num_workers=8, master_dir=test_d,
                                 worker_root=model_d, port=port)
    org_rescov = pyemu.Cov.from_ascii(os.path.join(test_d, "pest_bmw.2.res.cov"))
    shrunk_rescov = pyemu.Cov.from_ascii(os.path.join(test_d, "pest_bmw.2.shrunk_res.cov"))
    diff = np.abs(np.diag(org_rescov.x) - np.diag(shrunk_rescov.x))
    print(diff)
    assert diff.sum() < 1.0e-6, diff.sum()


def tenpar_align_test():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_align_test")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    np.random.seed(1234)
    oe = pyemu.ObservationEnsemble.from_gaussian_draw(pst, num_reals=9)
    oe.loc["base", pst.nnz_obs_names] = pst.observation_data.loc[pst.nnz_obs_names, "obsval"]
    oe.loc[:, "new_index"] = list(oe.index.map(lambda x: str(x)))
    oe.set_index("new_index", inplace=True)
    oe.sort_index(inplace=True, ascending=False)
    oe.to_csv(os.path.join(template_d, "out_of_order_oe.csv"))
    pst.pestpp_options["ies_obs_en"] = "out_of_order_oe.csv"
    pst.pestpp_options["ies_debug_fail_remainder"] = True
    pst.pestpp_options["ies_num_reals"] = 10
    pst.control_data.noptmax = 1
    pst_name = "pest_align.pst"
    pst.write(os.path.join(template_d, pst_name))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path,pst_name),cwd=test_d)
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8, master_dir=test_d,
    #                             worker_root=model_d, port=port)
    pe_file = os.path.join(test_d, pst_name.replace(".pst", ".1.par.csv"))
    oe_file = os.path.join(test_d, pst_name.replace(".pst", ".1.obs.csv"))
    assert os.path.exists(pe_file), pe_file
    assert os.path.exists(oe_file), oe_file
    pe = pd.read_csv(pe_file)
    oe1 = pd.read_csv(oe_file)
    print(pe.columns)
    print(oe1.columns)
    for i in pe.index:
        pr = pe.loc[i, "real_name"]
        or1 = oe1.loc[i, "real_name"]
        print(pr, or1)
        if (pr != or1):
            raise Exception("real names differ " + pr + "," + or1)
    oe1.index = oe1.pop("real_name")
    oe1.to_csv(os.path.join(template_d, "align_obs_restart.csv"))
    shutil.copy2(os.path.join(test_d, pst_name.replace(".pst", ".0.par.csv")),
                 os.path.join(template_d, "align_par.csv"))
    pst.pestpp_options["ies_restart_obs_en"] = "align_obs_restart.csv"
    pst.pestpp_options["ies_par_en"] = "align_par.csv"
    pst.write(os.path.join(template_d, pst_name))
    # pyemu.os_utils.run("{0} {1}".format(exe_path,pst_name),cwd=test_d)
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8, master_dir=test_d,
    #                             worker_root=model_d, port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path,pst_name),cwd=test_d)
    pe_file = os.path.join(test_d, pst_name.replace(".pst", ".1.par.csv"))
    oe_file = os.path.join(test_d, pst_name.replace(".pst", ".1.obs.csv"))
    assert os.path.exists(pe_file), pe_file
    assert os.path.exists(oe_file), oe_file
    pe = pd.read_csv(pe_file)
    oe1 = pd.read_csv(oe_file)
    print(pe.columns)
    print(oe1.columns)
    for i in pe.index:
        pr = pe.loc[i, "real_name"]
        or1 = oe1.loc[i, "real_name"]
        print(pr, or1)
        if (pr != or1):
            raise Exception("real names differ " + pr + "," + or1)


def tenpar_align_test_2():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_align_test_2")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pst.pestpp_options["ies_num_reals"] = 10
    pst.control_data.noptmax = 2
    pst_name = "pest_align.pst"
    pst.write(os.path.join(test_d, pst_name))
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)
    shutil.copy2(os.path.join(test_d, pst_name.replace(".pst", ".0.par.csv")), os.path.join(test_d, "restart.csv"))
    pst.pestpp_options["ies_par_en"] = "restart.csv"
    pst.write(os.path.join(test_d, pst_name))
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)

    pe = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".0.par.csv")), index_col=0)
    oe = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".0.obs.csv")), index_col=0)
    assert pe.shape[0] == oe.shape[0], "shape mismatch: {0} vs {1}".format(pe.shape[0], oe.shape[0])
    for i, (p, o) in enumerate(zip(pe.index, oe.index)):
        if p != o:
            raise Exception("misaligned indices in row {0}: {1} vs {2}".format(i, p, o))




def tenpar_upgrade_on_disk_test():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_upgrade_1")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pst.pestpp_options["ies_num_reals"] = 10
    pst.pestpp_options["ies_no_noise"] = True
    pst.pestpp_options["ies_lambda_mults"] = [0.1, 1.0]
    pst.pestpp_options["lambda_scale_fac"] = [0.7, 1.0]
    pst.pestpp_options["ies_accept_phi_fac"] = 1000

    par = pst.parameter_data
    par.loc[:,"partrans"] = "log"

    pe = pyemu.ParameterEnsemble.from_gaussian_draw(pst=pst,cov=pyemu.Cov.from_parameter_data(pst),num_reals=10)
    
    fixed = pst.par_names[0:2]
    par.loc[fixed,"partrans"] = "fixed"
    adj= pst.adj_par_names
    pe = pe.loc[:,adj]
    print(pe)
    pe.to_binary(os.path.join(template_d,"prior.jcb"))
    
    pst.pestpp_options["ies_par_en"] = "prior.jcb"
    pst.control_data.noptmax = 2
    pst_name = "pest_upgrade.pst"
    pst.write(os.path.join(template_d, pst_name))
    # pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
    #                             master_dir=test_d, worker_root=model_d, port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path,pst_name),cwd=test_d)
    phi1 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".phi.actual.csv")))
    pe1 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".{0}.par.csv". \
                                                            format(pst.control_data.noptmax))), index_col=0)
    oe1 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".{0}.obs.csv". \
                                                            format(pst.control_data.noptmax))), index_col=0)

    pst.pestpp_options["ies_upgrades_in_memory"] = False
    pst.write(os.path.join(template_d, pst_name))
    test_d = os.path.join(model_d, "master_upgrade_2")
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)

    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
    #                             master_dir=test_d, worker_root=model_d, port=port)
    pyemu.os_utils.run("{0} {1}".format(exe_path,pst_name),cwd=test_d)
    
    phi2 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".phi.actual.csv")))
    pe2 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".{0}.par.csv". \
                                                            format(pst.control_data.noptmax))), index_col=0)
    oe2 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".{0}.obs.csv". \
                                                            format(pst.control_data.noptmax))), index_col=0)

    d = (phi1 - phi2).apply(lambda x: np.abs(x))
    print(d.max())
    print(d.max().max())
    assert d.max().max() < 1.0e-6

    d = (pe1 - pe2).apply(lambda x: np.abs(x))
    print(d.max())
    print(d.max().max())
    assert d.max().max() < 1.0e-6

    d = (oe1 - oe2).apply(lambda x: np.abs(x))
    print(d.max())
    print(d.max().max())
    assert d.max().max() < 1.0e-6


def multimodal_test(num_reals=100):
    noptmax = 1
    # can be "circle" or "h"
    func = "circle"
    model_d = "mm1"
    test_d = os.path.join(model_d, "template")
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    os.makedirs(test_d)
    tpl_file = os.path.join(test_d, "par.dat.tpl")
    with open(tpl_file, 'w') as f:
        f.write("ptf ~\n")
        f.write("par1  ~   par1   ~\n")
        f.write("par2  ~   par2   ~\n")
    ins_file = os.path.join(test_d, "obs.dat.ins")
    with open(ins_file, 'w') as f:
        f.write("pif ~\n")
        f.write("l1 !obs1!\n")
        f.write("l1 !par1!\n")
        f.write("l1 !par2!\n")
        
        
    # math, not numpy: this runs once per model run (thousands of times), and a numpy import
    # on every python start is most of the cost of the whole test
    with open(os.path.join(test_d, "run.py"), 'w') as f:
        f.write("import math\n")
        f.write("lines =  open('par.dat','r').readlines()\n")
        if func == "circle":
            f.write("p1 = float(lines[0].strip().split()[-1])\n")
            f.write("p2 = float(lines[1].strip().split()[-1])\n")
            f.write("result =  math.sqrt(p1**2 + p2**2)\n")
        else:
            f.write("p1 = float(lines[0].strip().split()[-1])\n")
            f.write("p2 = float(lines[1].strip().split()[-1])\n")
            f.write("result = ((p1**2 + p2 - 11)**2 + (p1 + p2**2 -7)**2)\n")
        f.write("with open('obs.dat','w') as f:\n")
        f.write("    f.write('{0:15.6E}\\n'.format(result))\n")
        f.write("    f.write('{0:15.6E}\\n'.format(p1))\n")
        f.write("    f.write('{0:15.6E}\\n'.format(p2))\n")
        
    pst = pyemu.Pst.from_io_files(tpl_file, tpl_file.replace(".tpl", ""), ins_file, ins_file.replace(".ins", ""),
                                  pst_path=".")
    pst.model_command = "python run.py"
    pst.parameter_data.loc[:, "partrans"] = "none"
    pst.parameter_data.loc[:, "parval1"] = 0
    if func == "circle":
        pst.parameter_data.loc[:, "parubnd"] = 2
        pst.parameter_data.loc[:, "parlbnd"] = -2

        pst.observation_data.loc[:, "obsval"] = 1
    else:
        pst.parameter_data.loc[:, "parubnd"] = 5
        pst.parameter_data.loc[:, "parlbnd"] = -5
        pst.observation_data.loc[:, "obsval"] = 0

    pst.parameter_data.loc[:, "parchglim"] = "relative"

    pst.observation_data.loc[:, "weight"] = 0
    pst.observation_data.loc["obs1", "weight"] = 100.0
    pst.observation_data.loc[:,"obgnme"] = pst.observation_data.obsnme.values
 
    pst.control_data.noptmax = 0
    pst.write(os.path.join(test_d, "mm1.pst"))
    pyemu.os_utils.run("{0} mm1.pst".format(exe_path), cwd=test_d)
    pst.control_data.noptmax = noptmax
    pst.pestpp_options["ies_num_reals"] = num_reals
    #pst.pestpp_options["ies_lambda_mults"] = 1.0
    #pst.pestpp_options["lambda_scale_fac"] = 1.0
    pst.pestpp_options["ies_subset_size"] = -10
    pst.pestpp_options["ies_multimodal_alpha"] = 0.1
    pst.pestpp_options["ies_verbose_level"] = 3
    pst.pestpp_options["ies_include_base"] = False
    pst.pestpp_options["ies_use_approx"] = True
    pst.pestpp_options["ies_save_lambda_en"] = True
    pst.pestpp_options["ies_num_threads"] = 3
    pst.pestpp_options["ies_debug_bad_phi"] = True
    pst.pestpp_options["ies_debug_fail_remainder"] = True
    pst.pestpp_options["ies_debug_fail_subset"] = True


    #pst.pestpp_options["ies_bad_phi_sigma"] = 1.25
    pst.pestpp_options["ies_use_mda"] = False


    #pst.pestpp_options["ies_no_noise"] = True
    pst.write(os.path.join(test_d, "mm1.pst"))

    if False:
        par = pst.parameter_data
        p1,p2 = par.parnme.iloc[0],par.parnme.iloc[1]
        runs = {p1:[],p2:[]}
        steps = 100
        for i in np.linspace(par.parlbnd.iloc[0],par.parubnd.iloc[0],steps):
            for j in np.linspace(par.parlbnd.iloc[1],par.parubnd.iloc[1],steps):
                runs[p1].append(i)
                runs[p2].append(j)

        df = pd.DataFrame(runs)
        df.to_csv(os.path.join(test_d,"sweep_in.csv"))
        m_d = os.path.join(model_d, "master_sweep_{0}".format(func))
        pyemu.os_utils.start_workers(test_d, exe_path.replace("ies","swp"), "mm1.pst", worker_root=model_d, num_workers=35, master_dir=m_d)
    

    # the threaded multimodal solve is covered (with checks) by the weight exponent arms below
    pst.pestpp_options["ies_num_threads"] = 1
    pst.write(os.path.join(test_d, "mm1.pst"))
    m_d = os.path.join(model_d, "master_mm_{0}_single".format(func))
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    shutil.copytree(test_d,m_d)
    pyemu.os_utils.run("{0} mm1.pst".format(exe_path),cwd=m_d)
    
    #pyemu.os_utils.start_workers(test_d, exe_path, "mm1.pst", worker_root=model_d, num_workers=35, master_dir=m_d)
    phidf = pd.read_csv(os.path.join(m_d,"mm1.phi.actual.csv"))
    assert phidf.iteration.max() == pst.control_data.noptmax
    assert phidf.loc[phidf.index[-1],"min"] < 0.1

    pst.pestpp_options["ies_multimodal_alpha"] = 1.0
    pst.write(os.path.join(test_d, "mm1.pst"))
    m_d = os.path.join(model_d, "master_allreals_{0}".format(func))
    #pyemu.os_utils.start_workers(test_d, exe_path, "mm1.pst", worker_root=model_d, num_workers=35, master_dir=m_d)
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    shutil.copytree(test_d,m_d)
    pyemu.os_utils.run("{0} mm1.pst".format(exe_path),cwd=m_d)

    phidf1 = pd.read_csv(os.path.join(m_d,"mm1.phi.actual.csv"))
    assert phidf1.iteration.max() == pst.control_data.noptmax

    # --- multimodal realization weighting: alpha=1.0 + neighborhood-ranking weight exponent ---
    # exercise all three multimodal solve paths (multithreaded, single-threaded, localized).
    # use a clean (no debug-fail) config so beta=0 vs beta>0 is a clean comparison
    pst.pestpp_options["ies_multimodal_alpha"] = 1.0
    pst.pestpp_options["ies_num_threads"] = 3
    pst.pestpp_options["ies_debug_bad_phi"] = False
    pst.pestpp_options["ies_debug_fail_remainder"] = False
    pst.pestpp_options["ies_debug_fail_subset"] = False

    # beta = 0 (default) -> equal weighting (must reproduce the plain alpha=1.0 behavior)
    pst.pestpp_options["ies_multimodal_weight_exponent"] = 0.0
    pst.write(os.path.join(test_d, "mm1.pst"))
    m_d = os.path.join(model_d, "master_mmweight_beta0_{0}".format(func))
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    shutil.copytree(test_d, m_d)
    pyemu.os_utils.run("{0} mm1.pst".format(exe_path), cwd=m_d)
    phidf_b0 = pd.read_csv(os.path.join(m_d, "mm1.phi.actual.csv"))
    assert phidf_b0.iteration.max() == pst.control_data.noptmax

    # beta > 0 -> distance/rank-weighted realization contributions
    pst.pestpp_options["ies_multimodal_weight_exponent"] = 2.0
    pst.write(os.path.join(test_d, "mm1.pst"))
    m_d = os.path.join(model_d, "master_mmweight_beta2_{0}".format(func))
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    shutil.copytree(test_d, m_d)
    pyemu.os_utils.run("{0} mm1.pst".format(exe_path), cwd=m_d)
    phidf_b2 = pd.read_csv(os.path.join(m_d, "mm1.phi.actual.csv"))
    assert phidf_b2.iteration.max() == pst.control_data.noptmax

    # a positive weight exponent must change the alpha=1.0 update relative to equal weighting
    wdiff = np.abs(phidf_b0["mean"].iloc[-1] - phidf_b2["mean"].iloc[-1])
    print("mm weight exponent mean-phi diff (threaded, beta0 vs beta2):", wdiff)
    assert wdiff > 1e-8, "ies_multimodal_weight_exponent > 0 did not change the threaded multimodal result"

    # single-threaded multimodal path (num_threads=1) must also apply weighting
    pst.pestpp_options["ies_num_threads"] = 1
    pst.pestpp_options["ies_multimodal_weight_exponent"] = 0.0
    pst.write(os.path.join(test_d, "mm1.pst"))
    m_d = os.path.join(model_d, "master_mmweight_st_beta0_{0}".format(func))
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    shutil.copytree(test_d, m_d)
    pyemu.os_utils.run("{0} mm1.pst".format(exe_path), cwd=m_d)
    phidf_st0 = pd.read_csv(os.path.join(m_d, "mm1.phi.actual.csv"))
    assert phidf_st0.iteration.max() == pst.control_data.noptmax
    pst.pestpp_options["ies_multimodal_weight_exponent"] = 2.0
    pst.write(os.path.join(test_d, "mm1.pst"))
    m_d = os.path.join(model_d, "master_mmweight_st_beta2_{0}".format(func))
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    shutil.copytree(test_d, m_d)
    pyemu.os_utils.run("{0} mm1.pst".format(exe_path), cwd=m_d)
    phidf_st2 = pd.read_csv(os.path.join(m_d, "mm1.phi.actual.csv"))
    assert phidf_st2.iteration.max() == pst.control_data.noptmax
    wdiff_st = np.abs(phidf_st0["mean"].iloc[-1] - phidf_st2["mean"].iloc[-1])
    print("mm weight exponent mean-phi diff (single-thread, beta0 vs beta2):", wdiff_st)
    assert wdiff_st > 1e-8, "weight exponent did not change the single-threaded multimodal result"

    # localized multimodal path: an all-ones localizer routes through LocalAnalysisUpgradeThread
    mat = pyemu.Matrix.from_names(pst.nnz_obs_names, pst.adj_par_names).to_dataframe()
    mat.loc[:, :] = 1.0
    pyemu.Matrix.from_dataframe(mat).to_ascii(os.path.join(test_d, "mm_localizer.mat"))
    pst.pestpp_options["ies_localizer"] = "mm_localizer.mat"
    pst.pestpp_options["ies_num_threads"] = 3
    pst.pestpp_options["ies_multimodal_weight_exponent"] = 0.0
    pst.write(os.path.join(test_d, "mm1.pst"))
    m_d = os.path.join(model_d, "master_mmweight_loc_beta0_{0}".format(func))
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    shutil.copytree(test_d, m_d)
    pyemu.os_utils.run("{0} mm1.pst".format(exe_path), cwd=m_d)
    phidf_loc0 = pd.read_csv(os.path.join(m_d, "mm1.phi.actual.csv"))
    assert phidf_loc0.iteration.max() == pst.control_data.noptmax
    pst.pestpp_options["ies_multimodal_weight_exponent"] = 2.0
    pst.write(os.path.join(test_d, "mm1.pst"))
    m_d = os.path.join(model_d, "master_mmweight_loc_beta2_{0}".format(func))
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    shutil.copytree(test_d, m_d)
    pyemu.os_utils.run("{0} mm1.pst".format(exe_path), cwd=m_d)
    phidf_loc2 = pd.read_csv(os.path.join(m_d, "mm1.phi.actual.csv"))
    assert phidf_loc2.iteration.max() == pst.control_data.noptmax
    wdiff_loc = np.abs(phidf_loc0["mean"].iloc[-1] - phidf_loc2["mean"].iloc[-1])
    print("mm weight exponent mean-phi diff (localized, beta0 vs beta2):", wdiff_loc)
    assert wdiff_loc > 1e-8, "weight exponent did not change the localized multimodal result"
    pst.pestpp_options.pop("ies_localizer")

    # ies_multimodal_phi_weight: phi-vs-par-distance proportion in the neighborhood score.
    # only matters when the composite score is used (here via the weight exponent).  the
    # default is 0.5, which is what phidf_b2 ran with, so the 0.0 (pure distance) and 1.0
    # (pure phi) end members are compared against that run - each must change the result and
    # they must differ from one another.
    pst.pestpp_options["ies_num_threads"] = 3
    pst.pestpp_options["ies_multimodal_weight_exponent"] = 2.0
    phi_w = {0.5: phidf_b2["mean"].iloc[-1]}
    for pw in [0.0, 1.0]:
        pst.pestpp_options["ies_multimodal_phi_weight"] = pw
        pst.write(os.path.join(test_d, "mm1.pst"))
        m_d = os.path.join(model_d, "master_mmphiw_{0}_{1}".format(func, str(pw).replace(".", "p")))
        if os.path.exists(m_d):
            shutil.rmtree(m_d)
        shutil.copytree(test_d, m_d)
        pyemu.os_utils.run("{0} mm1.pst".format(exe_path), cwd=m_d)
        phidf_pw = pd.read_csv(os.path.join(m_d, "mm1.phi.actual.csv"))
        assert phidf_pw.iteration.max() == pst.control_data.noptmax
        phi_w[pw] = phidf_pw["mean"].iloc[-1]
    print("mm phi_weight mean-phi (0.0, 0.5, 1.0):", phi_w[0.0], phi_w[0.5], phi_w[1.0])
    assert np.abs(phi_w[0.0] - phi_w[0.5]) > 1e-8, "phi_weight=0.0 did not change the result"
    assert np.abs(phi_w[1.0] - phi_w[0.5]) > 1e-8, "phi_weight=1.0 did not change the result"
    assert np.abs(phi_w[0.0] - phi_w[1.0]) > 1e-8, "phi_weight end members should differ from each other"
    pst.pestpp_options.pop("ies_multimodal_phi_weight")

    # restore options for the remainder of the test
    pst.pestpp_options["ies_multimodal_weight_exponent"] = 0.0
    pst.pestpp_options["ies_debug_bad_phi"] = True
    pst.pestpp_options["ies_debug_fail_remainder"] = True
    pst.pestpp_options["ies_debug_fail_subset"] = True
    pst.pestpp_options["ies_num_threads"] = 1

    pst.pestpp_options["ies_multimodal_alpha"] = 0.99
    pst.write(os.path.join(test_d, "mm1.pst"))
    m_d = os.path.join(model_d, "master_almostallreals_{0}".format(func))
    #pyemu.os_utils.start_workers(test_d, exe_path, "mm1.pst", worker_root=model_d, num_workers=35, master_dir=m_d)
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    shutil.copytree(test_d,m_d)
    pyemu.os_utils.run("{0} mm1.pst".format(exe_path),cwd=m_d)
    phidf2 = pd.read_csv(os.path.join(m_d,"mm1.phi.actual.csv"))
    assert phidf2.iteration.max() == pst.control_data.noptmax

    diff = np.abs(phidf1["mean"].iloc[-1] - phidf2["mean"].iloc[-1])
    print(diff)
    assert diff < 1e-6

    pst.pestpp_options["ies_multimodal_alpha"] = 0.1
    pst.pestpp_options["ies_num_threads"] = 4
    pst.pestpp_options["ies_include_base"] = True
    pst.pestpp_options["ies_center_on"] = "base"

    pst.write(os.path.join(test_d, "mm1.pst"))
    m_d = os.path.join(model_d, "master_mm_centeron_{0}".format(func))
    #pyemu.os_utils.start_workers(test_d, exe_path, "mm1.pst", worker_root=model_d, num_workers=35, master_dir=m_d)
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    shutil.copytree(test_d,m_d)
    pyemu.os_utils.run("{0} mm1.pst".format(exe_path),cwd=m_d)
    
    phidf = pd.read_csv(os.path.join(m_d,"mm1.phi.actual.csv"))
    assert phidf.iteration.max() == pst.control_data.noptmax
    assert phidf.loc[phidf.index[-1],"min"] < 0.1

    pst.observation_data.loc["par1", "weight"] = 100.0
    pst.observation_data.loc["par1","obsval"] = pst.parameter_data.loc["par1","parubnd"]
    pst.observation_data.loc["obs1", "weight"] = 100.0

    with open(os.path.join(test_d,"phi_facs.dat"),'w') as f:
        f.write("obs1 0.5\n")
        f.write("par1 0.5\n")
    pst.pestpp_options["ies_phi_factor_file"] = "phi_facs.dat"
    pst.write(os.path.join(test_d, "mm1.pst"))
    m_d = os.path.join(model_d, "master_mm_centeron_phifac_{0}".format(func))
    #pyemu.os_utils.start_workers(test_d, exe_path, "mm1.pst", worker_root=model_d, num_workers=35, master_dir=m_d)
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    shutil.copytree(test_d,m_d)
    pyemu.os_utils.run("{0} mm1.pst".format(exe_path),cwd=m_d)
    
    phidf = pd.read_csv(os.path.join(m_d,"mm1.phi.actual.csv"))
    assert phidf.iteration.max() == pst.control_data.noptmax
    
    df = pd.DataFrame(index=np.arange(num_reals),columns=["par1","obs1"])
    df.loc[:,:] = 100
    df.iloc[:int(df.shape[0]/3),0] = 1e-10
    df.iloc[-int(df.shape[0]/3):,1] = 1e-10
    df.to_csv(os.path.join(test_d,"phi_fac.csv"))
    pst.pestpp_options["ies_phi_factor_file"] = "phi_fac.csv"
    pst.pestpp_options["ies_phi_factors_by_real"] = True

    pst.write(os.path.join(test_d, "mm1.pst"))
    m_d = os.path.join(model_d, "master_mm_phifac_byreal_{0}".format(func))
    #pyemu.os_utils.start_workers(test_d, exe_path, "mm1.pst", worker_root=model_d, num_workers=35, master_dir=m_d)
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    shutil.copytree(test_d,m_d)
    pyemu.os_utils.run("{0} mm1.pst".format(exe_path),cwd=m_d)
    
    phidf = pd.read_csv(os.path.join(m_d,"mm1.phi.actual.csv"))
    assert phidf.iteration.max() == pst.control_data.noptmax
    assert phidf.loc[phidf.index[-1],"min"] < 0.1


def mm_weight_beta_experiment(num_reals_list=None, beta_list=None, phi_weight_list=None, noptmax=15, num_threads=1):
    """EXPERIMENT (not a test): how the multimodal realization-weighting exponent (beta,
    ies_multimodal_weight_exponent) influences the 'circle' problem posterior for varying
    ensemble sizes.  The circle problem (obs = sqrt(p1^2+p2^2), obsval=1) has a degenerate
    solution set on the unit circle, so it is a clean probe of multimodal coverage vs collapse.

    Runs pestpp-ies at ies_multimodal_alpha=1.0 over a grid of (ensemble size, beta, phi_weight),
    collects posterior metrics (mean phi, how tightly reals sit on the unit ring, and angular
    coverage of the ring), writes a results csv, and produces the plots via
    plot_mm_weight_beta_experiment().  phi_weight_list defaults to both end members (0.0 = pure
    par-space distance, 1.0 = pure phi) plus the 0.5 equal baseline.  Returns the results dataframe."""
    import itertools
    if num_reals_list is None:
        num_reals_list = [10, 20, 50]
    if beta_list is None:
        beta_list = [0.0, 1.0, 4.0, 8.0,16]
    if phi_weight_list is None:
        phi_weight_list = [0.0,0.25, 0.5, 0.75,1.0]

    model_d = "mm_beta_exp"
    test_d = os.path.join(model_d, "template")
    if os.path.exists(model_d):
        shutil.rmtree(model_d)
    os.makedirs(test_d)

    # build the 'circle' forward model (same as multimodal_test)
    tpl_file = os.path.join(test_d, "par.dat.tpl")
    with open(tpl_file, 'w') as f:
        f.write("ptf ~\npar1  ~   par1   ~\npar2  ~   par2   ~\n")
    ins_file = os.path.join(test_d, "obs.dat.ins")
    with open(ins_file, 'w') as f:
        f.write("pif ~\nl1 !obs1!\nl1 !par1!\nl1 !par2!\n")
    with open(os.path.join(test_d, "run.py"), 'w') as f:
        f.write("import numpy as np\n")
        f.write("lines = open('par.dat','r').readlines()\n")
        f.write("p1 = float(lines[0].strip().split()[-1])\n")
        f.write("p2 = float(lines[1].strip().split()[-1])\n")
        f.write("result = np.sqrt(p1**2 + p2**2)\n")
        f.write("with open('obs.dat','w') as f:\n")
        f.write("    f.write('{0:15.6E}\\n'.format(result))\n")
        f.write("    f.write('{0:15.6E}\\n'.format(p1))\n")
        f.write("    f.write('{0:15.6E}\\n'.format(p2))\n")

    pst = pyemu.Pst.from_io_files(tpl_file, tpl_file.replace(".tpl", ""), ins_file,
                                  ins_file.replace(".ins", ""), pst_path=".")
    pst.model_command = "python run.py"
    pst.parameter_data.loc[:, "partrans"] = "none"
    pst.parameter_data.loc[:, "parval1"] = 0
    pst.parameter_data.loc[:, "parubnd"] = 2
    pst.parameter_data.loc[:, "parlbnd"] = -2
    pst.parameter_data.loc[:, "parchglim"] = "relative"
    pst.observation_data.loc[:, "obsval"] = 1
    pst.observation_data.loc[:, "weight"] = 0
    pst.observation_data.loc["obs1", "weight"] = 100.0
    pst.observation_data.loc[:, "obgnme"] = pst.observation_data.obsnme.values
    pst.control_data.noptmax = 0
    pst.write(os.path.join(test_d, "mm1.pst"))
    pyemu.os_utils.run("{0} mm1.pst".format(exe_path), cwd=test_d)

    nbins = 36  # angular bins for the ring-coverage metric
    records = []
    for num_reals, beta, phi_weight in itertools.product(num_reals_list, beta_list, phi_weight_list):
        pst.control_data.noptmax = noptmax
        pst.pestpp_options = {}
        pst.pestpp_options["ies_num_reals"] = num_reals
        pst.pestpp_options["ies_multimodal_alpha"] = 1.0
        pst.pestpp_options["ies_multimodal_weight_exponent"] = beta
        pst.pestpp_options["ies_multimodal_phi_weight"] = phi_weight
        pst.pestpp_options["ies_num_threads"] = num_threads
        pst.pestpp_options["ies_include_base"] = False
        pst.pestpp_options["ies_use_approx"] = True
        pst.pestpp_options["ies_no_noise"] = True
        pst.pestpp_options["ies_subset_size"] = -10
        pst.pestpp_options["ies_lambda_mults"] = 1.0
        pst.pestpp_options["lambda_scale_fac"] = 1.0
        pst.pestpp_options["ies_n_iter_reinflate"] = 999
        pst.pestpp_options["ies_save_lambda_en"] = True
        pst.pestpp_options["ies_verbose_level"] = 4

        tag = "n{0}_b{1}_pw{2}".format(num_reals, str(beta).replace(".", "p"), str(phi_weight).replace(".", "p"))
        pst.write(os.path.join(test_d, "mm1.pst"))
        m_d = os.path.join(model_d, "master_" + tag)
        if os.path.exists(m_d):
            shutil.rmtree(m_d)
        shutil.copytree(test_d, m_d)
        print("running", tag)
        pyemu.os_utils.run("{0} mm1.pst".format(exe_path), cwd=m_d)

        pe = pd.read_csv(os.path.join(m_d, "mm1.{0}.par.csv".format(noptmax)), index_col=0)
        pe.columns = pe.columns.str.lower()
        p1 = pe.loc[:, "par1"].values
        p2 = pe.loc[:, "par2"].values
        radius = np.sqrt(p1**2 + p2**2)
        angle = np.arctan2(p2, p1)
        occupied = np.unique(np.clip(np.floor((angle + np.pi) / (2*np.pi) * nbins).astype(int), 0, nbins-1))
        phidf = pd.read_csv(os.path.join(m_d, "mm1.phi.actual.csv"))
        records.append({"num_reals": num_reals, "beta": beta, "phi_weight": phi_weight,
                        "phi_mean": phidf["mean"].iloc[-1], "phi_min": phidf["min"].iloc[-1],
                        "radius_mean": radius.mean(), "radius_std": radius.std(),
                        "ring_resid_mean": np.abs(radius - 1.0).mean(),
                        "coverage": len(occupied) / float(nbins)})

    df = pd.DataFrame.from_records(records)
    csv_name = os.path.join(model_d, "mm_weight_beta_experiment.csv")
    df.to_csv(csv_name, index=False)
    print("saved results to", csv_name)
    plot_mm_weight_beta_experiment(model_d=model_d, noptmax=noptmax)
    return df


def plot_mm1_sweep_results():

    import matplotlib.pyplot as plt

    mm_d = os.path.join("mm1", "master_sweep_circle")
    pst = pyemu.Pst(os.path.join(mm_d, "mm1.pst"))
    pe = pd.read_csv(os.path.join(mm_d,"sweep_in.csv"))
    oe = pd.read_csv(os.path.join(mm_d,"sweep_out.csv"))
    pe.loc[:,"obj"] = oe.phi.values
    X = pe.par1.values.reshape(100,100)
    Y = pe.par2.values.reshape(100,100)
    Z = oe.phi.values.reshape(100,100)

    

    fig, ax = plt.subplots(subplot_kw={"projection": "3d"})
    surf = ax.plot_surface(X, Y, Z, cmap="jet",
                       linewidth=0, antialiased=False,alpha=0.75)
    ax.set_xlabel("par1")
    ax.set_ylabel("par2")
    ax.set_zlabel("phi")
    plt.show()




def plot_mm1_results(noptmax=None, func="circle", show_info=False,mm_d = None):
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle

    base_d = os.path.join("mm1", "master_base_{0}".format(func))
    if mm_d is None:
        mm_d = os.path.join("mm1", "master_mm_{0}_mt".format(func))
    pst = pyemu.Pst(os.path.join(base_d, "mm1.pst"))
    if noptmax is None:
        noptmax = pst.control_data.noptmax
    org_noptmax = noptmax + 1
    for noptmax in range(org_noptmax):
        fname = os.path.join(base_d, "mm1.{0}.par.csv".format(noptmax))
        for i in range(noptmax):
            if os.path.exists(fname):
                break
            fname = os.path.join(base_d, "mm1.{0}.par.csv".format(noptmax - i))

        pe_pt_base = pd.read_csv(fname)
        oe_pt_base = pyemu.ObservationEnsemble(pst=pst, df=pd.read_csv(fname.replace(".par.", ".obs."), index_col=0))
        base_pv = oe_pt_base.phi_vector

        fname = os.path.join(mm_d, "mm1.{0}.par.csv".format(noptmax))
        for i in range(noptmax):
            if os.path.exists(fname):
                break
            fname = os.path.join(mm_d, "mm1.{0}.par.csv".format(noptmax - i))
        pe_pt_mm = pd.read_csv(fname)
        oe_pt_mm = pyemu.ObservationEnsemble.from_dataframe(pst=pst,
                                                            df=pd.read_csv(fname.replace(".par.", ".obs."), index_col=0))
        mm_pv = oe_pt_mm.phi_vector
        pe_pr = pd.read_csv(os.path.join(mm_d, "mm1.0.par.csv"))
        pe_pt_mm.index = pe_pt_mm.index.map(lambda x: str(int(float(x))))
        pe_pr.index = pe_pr.index.map(lambda x: str(int(float(x))))
        pe_pr.index = pe_pr.index.map(lambda x: str(x))

        if show_info and noptmax > 0:
            mm_info_fname = [f for f in os.listdir(mm_d) if "mm1.{0}.".format(noptmax) in f and f.endswith(".mm.info.csv")][0]
            print(mm_info_fname)
            mm_df = pd.read_csv(os.path.join(mm_d, mm_info_fname))
            mm_df.index = np.arange(mm_df.shape[0])
            mm_df.loc[:, "pe_real_name"] = mm_df.pe_real_name.apply(lambda x: str(x))
            nei_cols = mm_df.columns[mm_df.columns.map(lambda x: "neighbor" in x)]
            mm_rnames = set(pe_pr.index.tolist())
            df = mm_df.iloc[1, :]
            print(df)
            mm_rname = df.pe_real_name
            neis = df.loc[nei_cols].apply(str)
            neis = neis.loc[neis.apply(lambda x: x in mm_rnames)]
            df = df.loc[neis.index]
            print(neis)
            # print(pe_pt_mm.index)
            pe_pr_nei = pe_pr.loc[neis, :]
            print(mm_rname, pe_pr.loc[mm_rname, :], pe_pt_mm.loc[mm_rname, :])

        fig, axes = plt.subplots(1, 2, figsize=(6, 3))

        axes[1].scatter(pe_pr.par1.values, pe_pr.par2.values, marker=".", color="0.5", alpha=0.5)
        if noptmax != 0:
            axes[1].scatter(pe_pt_mm.par1.values, pe_pt_mm.par2.values, marker=".", c="b", alpha=0.75)
        if show_info and noptmax > 0:
            axes[1].scatter(pe_pr_nei.par1.values, pe_pr_nei.par2.values, marker=".", color="c", s=100)
            #for rname, p1, p2 in zip(pe_pr_nei.index, pe_pr_nei.par1.values, pe_pr_nei.par2.values):
            #    axes[1].text(p1 + 0.025, p2, rname)

            axes[1].scatter([pe_pr.loc[mm_rname, "par1"]], [pe_pr.loc[mm_rname, "par2"]], marker=".", color="r", s=200)
            if noptmax != 0:
                axes[1].scatter([pe_pt_mm.loc[mm_rname, "par1"]], [pe_pt_mm.loc[mm_rname, "par2"]], marker=".", color="m",
                                s=200)

        axes[1].set_title("multimodal upgrade")
        axes[1].set_ylabel("par2")
        axes[1].set_xlabel("par1")

        c = Circle([0,0],1,edgecolor="r",facecolor="none")
        axes[1].add_patch(c)
        
        axes[0].scatter(pe_pr.par1.values, pe_pr.par2.values, marker=".", color="0.5", alpha=0.5)
        if noptmax != 0:
            axes[0].scatter(pe_pt_base.par1.values, pe_pt_base.par2.values, marker=".", c="b", alpha=0.5)

        c = Circle([0,0],1,edgecolor="r",facecolor="none")
        axes[0].add_patch(c)


        axes[0].set_title("unimodal upgrade")
        axes[0].set_ylabel("par2")
        axes[0].set_xlabel("par1")
        if func == "circle":
            fig.suptitle("iteration {0}, model: $obs1 = par1^2 + par2^2$, truth: $obs1 = 1$".format(noptmax))
        else:
            fig.suptitle("iteration {0}: model: Himmelblau's function: $obs1 = (par1^2 + par2 - 11)^2 + (par1 + par2^2 - 7)^2$, truth: $obs1 = 0$".format(noptmax))

            def h(x, y):
                return (x ** 2 + y - 11) ** 2 + (x + y ** 2 - 7) ** 2

            x = np.linspace(-4, 4, 100)
            y = x.copy()

            X, Y = np.meshgrid(x, y)

            H = np.flipud(h(X, Y))
            axes[0].imshow(H,alpha=0.7,extent=(-4,4,-4,4),cmap="jet")
            axes[1].imshow(H, alpha=0.7,extent=(-4,4,-4,4),cmap="jet")
            H = np.flipud(H)
            #axes[0].contour(X,Y,H,color="0.5",linestyles="dashed")
        plt.tight_layout()
        plt.savefig(os.path.join(mm_d, "compare_{0:02d}.png".format(noptmax)),dpi=1000)
        plt.close(fig)

    pyemu.os_utils.run("ffmpeg -i compare_00.png -vf palettegen=16 -y palette.png",
                       cwd=mm_d)
    cmd = "ffmpeg -i compare_%02d.png -i palette.png -y -filter_complex "
    cmd += "\"fps=10,scale=720:-1:flags=lanczos[x];[x][1:v]paletteuse\" -y  -final_delay 150 compare.gif"
    pyemu.os_utils.run(cmd, cwd=mm_d)


def plot_mm1_results_seq(noptmax=1, func="circle",mm_d = None):
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle

    base_d = os.path.join("mm1", "master_base_{0}".format(func))
    if mm_d is None:
        mm_d = os.path.join("mm1", "master_mm_{0}_mt".format(func))
    pst = pyemu.Pst(os.path.join(base_d, "mm1.pst"))
    if noptmax is None:
        noptmax = pst.control_data.noptmax
    org_noptmax = noptmax + 1
    figcount = 0
    for noptmax in [1]:
        fname = os.path.join(base_d, "mm1.{0}.par.csv".format(noptmax))
        for i in range(noptmax):
            if os.path.exists(fname):
                break
            fname = os.path.join(base_d, "mm1.{0}.par.csv".format(noptmax - i))

        pe_pt_base = pd.read_csv(fname)
        oe_pt_base = pyemu.ObservationEnsemble(pst=pst, df=pd.read_csv(fname.replace(".par.", ".obs."), index_col=0))
        base_pv = oe_pt_base.phi_vector

        fname = os.path.join(mm_d, "mm1.{0}.par.csv".format(noptmax))
        for i in range(noptmax):
            if os.path.exists(fname):
                break
            fname = os.path.join(mm_d, "mm1.{0}.par.csv".format(noptmax - i))
        pe_pt_mm = pd.read_csv(fname,index_col=0)
        pe_pt_mm.index = pe_pt_mm.index.astype(str)
        oe_pt_mm = pyemu.ObservationEnsemble.from_dataframe(pst=pst,
                                                            df=pd.read_csv(fname.replace(".par.", ".obs."), index_col=0))
        oe_pt_mm.index = oe_pt_mm.index.astype(str)
        mm_pv = oe_pt_mm.phi_vector
        mm_pv.index = mm_pv.index.astype(str)
        #mm_pv.sort_values(inplace=True,ascending=False)
        pe_pr = pd.read_csv(os.path.join(mm_d, "mm1.0.par.csv"),index_col=0)
        pe_pr.index = pe_pr.index.astype(str)
        #pe_pt_mm.index = pe_pt_mm.index.map(lambda x: str(int(float(x))))
        #pe_pr.index = pe_pr.index.map(lambda x: str(int(float(x))))
        #pe_pr.index = pe_pr.index.map(lambda x: str(x))
        mm_info_fname = [f for f in os.listdir(mm_d) if "mm1.{0}.".format(noptmax) in f and f.endswith(".mm.info.csv")][0]
        print(mm_info_fname)
        
        mm_df = pd.read_csv(os.path.join(mm_d, mm_info_fname))
        #mm_df.index = np.arange(mm_df.shape[0])
        mm_df.loc[:, "pe_real_name"] = mm_df.pe_real_name.apply(lambda x: str(x))
        mm_df.index = mm_df.pe_real_name
        mm_df = mm_df.loc[mm_pv.index]
        print(mm_df.index)

        fig, ax = plt.subplots(1, 1, figsize=(6, 6))
        c = Circle([0,0],1,edgecolor="r",facecolor="none")
        ax.add_patch(c)

        ax.scatter(pe_pr.par1.values, pe_pr.par2.values, marker=".", color="0.5", alpha=0.5)
        ax.set_title("prior")
        ax.set_ylabel("par2")
        ax.set_xlabel("par1")
        plt.tight_layout()
        plt.savefig(os.path.join(mm_d, "prior.png"),dpi=1000)
        ax.scatter(pe_pt_base.par1.values, pe_pt_base.par2.values, marker=".", color="b", alpha=0.5)
        ax.set_title("posterior")
        
        plt.tight_layout()
        plt.savefig(os.path.join(mm_d, "standard_solution.png"),dpi=1000)
        plt.close(fig)

        previous_pvals = [[],[]]
        ireal = 0
        for mm_rname in mm_df.index:
            if mm_rname not in pe_pt_mm.index:
                print("missing",mm_rname)
                continue
            if np.abs(pe_pr.loc[mm_rname,"par1"]) < 1 and np.abs(pe_pr.loc[mm_rname,"par2"]) < 1:
                print("skipping",mm_rname)
                continue
            nei_cols = mm_df.columns[mm_df.columns.map(lambda x: "neighbor" in x)]
            mm_rnames = set(pe_pr.index.tolist())
            df = mm_df.loc[mm_rname, :]
            neis = df.loc[nei_cols].apply(str)
            neis = neis.loc[neis.apply(lambda x: x in mm_rnames)]
            df = df.loc[neis.index]
            print(neis)
            # print(pe_pt_mm.index)
            pe_pr_nei = pe_pr.loc[neis, :]
            #print(mm_rname, pe_pr.loc[mm_rname, :], pe_pt_mm.loc[mm_rname, :])

            fig, ax = plt.subplots(1, 1, figsize=(6, 6))
            c = Circle([0,0],1,edgecolor="r",facecolor="none")
            ax.add_patch(c)

            ax.scatter(pe_pr.par1.values, pe_pr.par2.values, marker=".", color="0.5", alpha=0.5)

            #if len(previous_pvals[0]) > 0:
            #    ax.scatter(previous_pvals[0],previous_pvals[1],marker='.',color="b",alpha=0.5)

            ax.scatter([pe_pr.loc[mm_rname, "par1"]], [pe_pr.loc[mm_rname, "par2"]], marker="^", color="0.5", s=50)
            ax.set_title("multimodal upgrade realization {0}".format(mm_rname))
            ax.set_ylabel("par2")
            ax.set_xlabel("par1")
            plt.tight_layout()
            plt.savefig(os.path.join(mm_d, "seqcompare_{0:02d}.png".format(figcount)),dpi=1000)
            figcount += 1

            
            ax.scatter(pe_pr_nei.par1.values, pe_pr_nei.par2.values, marker=".", color="c", s=100)
            plt.tight_layout()
            plt.savefig(os.path.join(mm_d, "seqcompare_{0:02d}.png".format(figcount)),dpi=1000)
            figcount += 1
            
            ax.scatter([pe_pt_mm.loc[mm_rname, "par1"]], [pe_pt_mm.loc[mm_rname, "par2"]], marker="^", color="b",
                            s=50)
            previous_pvals[0].append(pe_pt_mm.loc[mm_rname, "par1"])
            previous_pvals[1].append(pe_pt_mm.loc[mm_rname, "par2"])
            
            ax.plot([pe_pr.loc[mm_rname, "par1"],pe_pt_mm.loc[mm_rname, "par1"]],[pe_pr.loc[mm_rname, "par2"],pe_pt_mm.loc[mm_rname, "par2"]],
                "b--",dashes=(1,1),lw=1.5)  
            plt.tight_layout()
            plt.savefig(os.path.join(mm_d, "seqcompare_{0:02d}.png".format(figcount)),dpi=1000)
            plt.close(fig)
            figcount += 1
            ireal += 1
            if ireal > 10:
                break

    fig, ax = plt.subplots(1, 1, figsize=(6, 6))
    c = Circle([0,0],1,edgecolor="r",facecolor="none")
    ax.add_patch(c)

    ax.scatter(pe_pr.par1.values, pe_pr.par2.values, marker=".", color="0.5", alpha=0.5)
    ax.scatter(pe_pt_mm.par1.values, pe_pt_mm.par2.values, marker=".", color="b", alpha=0.5)
    ax.set_title("posterior")
    ax.set_ylabel("par2")
    ax.set_xlabel("par1")
    plt.tight_layout()
    plt.savefig(os.path.join(mm_d, "seqcompare_{0:02d}.png".format(figcount)),dpi=1000)
    plt.close(fig)
    figcount += 1

    pyemu.os_utils.run("ffmpeg -i seqcompare_02.png -vf palettegen=16 -y palette.png",
                       cwd=mm_d)
    cmd = "ffmpeg -framerate 1  -i seqcompare_%02d.png -i palette.png -y -filter_complex  "
    cmd += "\"scale=720:-1:flags=lanczos[x];[x][1:v]paletteuse\" -y  -final_delay 250 seqcompare.gif"
    pyemu.os_utils.run(cmd, cwd=mm_d)

def mm_invest():
    # model_d = "mm1"
    # test_d = os.path.join(model_d,"template")
    # m_d = os.path.join(model_d,"master_mm_circle")
    # pyemu.os_utils.start_workers(test_d, exe_path, "mm1.pst", worker_root=model_d, num_workers=25, master_dir=m_d)

    def h(x,y):
        return (x**2 + y - 11)**2 + (x + y**2 - 7)**2

    x = np.linspace(-4,4,100)
    y = x.copy()

    X,Y = np.meshgrid(x,y)

    H = h(X,Y)

    import matplotlib.pyplot as plt

    fig,ax = plt.subplots(1,1,figsize=(10,10))

    ax.imshow(H)
    plt.show()


def zdt1_ppw_worker(pst_name,host,port,helper=None):
    import pyemu
    ppw = pyemu.os_utils.PyPestWorker(pst_name,host,port,verbose=False)
    pvals = ppw.get_parameters()
    if pvals is None:
        return
    pvals.sort_index(inplace=True)
    #print(pvals)
    while True:

        sim = helper(pdf=pvals.values)
        sim = {n:s for n,s in zip(ppw._pst.obs_names,sim)}
        sim = [sim[o] for o in ppw.obs_names]
        #print(sim,np.array(sim).shape)
        ppw.send_observations(np.array(sim))
        pvals = ppw.get_parameters()
        if pvals is None:
            break
        pvals.sort_index(inplace=True)



def zdt1_weight_test():
    model_d = "zdt1"
    t_d = scratch_template(os.path.join(model_d,"zdt1_template"))
    import sys
    sys.path.insert(0,t_d)
    
    from forward_run import helper 
    pst = pyemu.Pst(os.path.join(t_d,"zdt1.pst"))
    num_reals = 100
    np.random.seed(123331)
    pe = pyemu.ParameterEnsemble.from_uniform_draw(pst,num_reals=num_reals)
    oe = pyemu.ObservationEnsemble.from_gaussian_draw(pst,pyemu.Cov.from_observation_data(pst),num_reals=num_reals)
    for oname in pst.obs_names:
        oe.loc[:,oname] = 0.0
        pst.observation_data.loc[oname,"obgnme"] = oname # remove the ineq tag
        pst.observation_data.loc[oname, "obsval"] = 0.0  # remove the ineq tag

    weights = oe.copy()
    wseq = np.linspace(0.05,20,num_reals)
    weights.iloc[:,0] = wseq
    weights.iloc[:,1] = np.flipud(wseq)
    #print(weights)
    pst.pestpp_options = {}
    pst.pestpp_options["ies_par_en"] = "par.csv"
    pe.to_csv(os.path.join(t_d,"par.csv"))
    pst.pestpp_options["ies_obs_en"] = "obs.csv"
    oe.to_csv(os.path.join(t_d, "obs.csv"))
    
    df = pd.DataFrame(index=oe.index,columns=["obj_1","obj_2"])
    #wseq = np.linspace(0.01,0.99,num_reals)
    #df.loc[:,"obj_1"] = wseq
    #df.loc[:,"obj_2"] = np.flipud(wseq)
    
    first_third = np.arange(0,int(num_reals/3))
    middle_third = np.arange(int(first_third[-1]),int((num_reals*2)/3))
    last_third = np.arange(int(middle_third[-1]),num_reals)
    df.iloc[first_third,0] = 0.01
    df.iloc[first_third,1] = 0.99
    df.iloc[middle_third,0] = 0.5
    df.iloc[middle_third,1] = 0.5
    df.iloc[last_third,0] = 0.99
    df.iloc[last_third,1] = 0.01 
    df.to_csv(os.path.join(t_d,"phi_facs.csv"))
    

    pst.control_data.noptmax = 3


    #pst.write(os.path.join(t_d,"zdt1_ies.pst"))
    #m_d = os.path.join(model_d,"zdt1_master1_base")
    #pyemu.os_utils.start_workers(t_d,exe_path,"zdt1_ies.pst",num_workers=30,worker_root=model_d, verbose=True,master_dir=m_d,
    #    port=4200)

    pst.pestpp_options["ies_phi_factor_file"] = "phi_facs.csv"
    pst.pestpp_options["ies_phi_factors_by_real"] = True
    pst.pestpp_options["ies_weights_en"] = "weights.csv"
    pst.pestpp_options["ies_multimodal_alpha"] = .2
    pst.pestpp_options["ies_lambda_mults"] = 1.0
    pst.pestpp_options["lambda_scale_fac"] = 1.0
    #pst.pestpp_options["panther_agent_freeze_on_fail"] = True
    #pst.pestpp_options["ies_subset_size"] = -20
    weights.to_csv(os.path.join(t_d, "weights.csv"))
    pst.write(os.path.join(t_d, "zdt1_ies.pst"))
    m_d = os.path.join(model_d, "zdt1_master1")
    pyemu.os_utils.start_workers(t_d, exe_path, "zdt1_ies.pst", num_workers=10, worker_root=model_d, verbose=True,
                                 master_dir=m_d,port=4200,ppw_function=zdt1_ppw_worker,ppw_kwargs={"helper":helper})
    oe_file = os.path.join(m_d,"zdt1_ies.{0}.obs.csv".format(pst.control_data.noptmax))
    assert os.path.exists(oe_file)
    oe = pd.read_csv(oe_file,index_col=0)
    print(oe.min())
    print(oe.max())
    #assert oe.loc[:,"obj_1"].min() <= 0.2
    #assert oe.loc[:,"obj_2"].min() <= 2.0
    #assert oe.loc[:,"obj_1"].max() >= 0.5
    #assert oe.loc[:,"obj_2"].max() >= 4.0

def plot_zdt1_results(noptmax=None):
    import matplotlib.pyplot as plt
    m_d = os.path.join("zdt1","zdt1_master1")
    pst = pyemu.Pst(os.path.join(m_d,"zdt1_ies.pst"))
    if noptmax is None:
        noptmax = pst.control_data.noptmax
    
    for i in range(0,noptmax+1):
        oe_pt_base = pd.read_csv(os.path.join(m_d+"_base","zdt1_ies.{0}.obs.csv".format(i)),index_col=0)
        oe_pt = pd.read_csv(os.path.join(m_d,"zdt1_ies.{0}.obs.csv".format(i)),index_col=0)
        oe_pr = pd.read_csv(os.path.join(m_d,"zdt1_ies.0.obs.csv"),index_col=0)
        fig,ax = plt.subplots(1,1,figsize=(5,5))

        ax.scatter(oe_pr.iloc[:,0],oe_pr.iloc[:,1], marker=".",c="0.5", alpha=0.5,label="prior")
        ax.scatter(oe_pt.iloc[:, 0], oe_pt.iloc[:, 1], marker=".", c="b",label="fancy-sauce posterior")
        ax.scatter(oe_pt_base.iloc[:, 0], oe_pt_base.iloc[:, 1], marker=".", c="m", label="standard IES posterior")
        ax.legend(loc="upper right",fontsize=10)
        #ax.set_title("bi-objective zdt1 optimization benchmark",loc="left",fontsize=10)
        ax.tick_params(axis='both', which='major', labelsize=10)
        ax.set_xlabel("obs group 1",fontsize=12)
        ax.set_ylabel("obs group  2",fontsize=12)
        ax.set_xlim(0,1)
        ax.set_ylim(0,7)
        ax.set_title("iteration: {0}".format(i),loc="left",fontsize=12)
        ax.grid()
        plt.tight_layout()
        plt.savefig(os.path.join(m_d,"compare_{0:03d}.png".format(i)))
        plt.close(fig)
    fps = 3

    pyemu.os_utils.run("ffmpeg -y -i compare_{0:03d}.png -vf palettegen=256 palette.png".format(i),cwd=m_d)
    pyemu.os_utils.run("ffmpeg -r {0} -y -s 1920X1080 -i compare_%03d.png -i palette.png -filter_complex \"scale=720:-1:flags=lanczos[x];[x][1:v]paletteuse\" -final_delay 150 logo.gif".format(fps),
            cwd=m_d)


def tenpar_upgrade_on_disk_test_with_fixed():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_upgrade_1_fixed")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)

    pst.parameter_data.loc[:,"partrans"] = "log"
    cov = pyemu.Cov.from_parameter_data(pst)
    pe = pyemu.ParameterEnsemble.from_gaussian_draw(pst=pst,cov=cov,num_reals=10)
    pe.to_csv(os.path.join(template_d,"prior_all.csv"))
    pst.parameter_data.loc[pst.par_names[:-1],"partrans"] = "fixed"

    pst.pestpp_options = {}
    pst.pestpp_options.pop("ies_bad_phi",None)
    pst.pestpp_options.pop("ies_bad_phi_sigma", None)

    pst.pestpp_options["ies_no_noise"] = True
    pst.pestpp_options["ies_lambda_mults"] = [0.1, 1.0]
    pst.pestpp_options["lambda_scale_fac"] = [0.7, 1.0]
    pst.pestpp_options["ies_save_lambda_en"] = True
    #pst.pestpp_options["ies_subset_size"] = 1000
    pst.pestpp_options["ies_par_en"] = "prior_all.csv"
    pst.control_data.noptmax = 2
    pst_name = "pest_upgrade.pst"
    pst.write(os.path.join(template_d, pst_name))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)
    
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
    #                             master_dir=test_d, worker_root=model_d, port=port)
    phi1 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".phi.actual.csv")))
    pe1 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".{0}.par.csv". \
                                                            format(pst.control_data.noptmax))), index_col=0)
    oe1 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".{0}.obs.csv". \
                                                            format(pst.control_data.noptmax))), index_col=0)

    pst.pestpp_options["ies_upgrades_in_memory"] = False
    pst_name = "pest_upgrade_2.pst"
    pst.write(os.path.join(template_d, pst_name))
    test_d = os.path.join(model_d, "master_upgrade_2_fixed")
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
    #                             master_dir=test_d, worker_root=model_d, port=port)

    phi2 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".phi.actual.csv")))
    pe2 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".{0}.par.csv". \
                                                            format(pst.control_data.noptmax))), index_col=0)
    oe2 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".{0}.obs.csv". \
                                                            format(pst.control_data.noptmax))), index_col=0)

    d = (phi1 - phi2).apply(lambda x: np.abs(x))
    print(d.max())
    print(d.max().max())
    assert d.max().max() < 1.0e-6

    d = (pe1 - pe2).apply(lambda x: np.abs(x))
    print(d.max())
    print(d.max().max())
    assert d.max().max() < 1.0e-6

    d = (oe1 - oe2).apply(lambda x: np.abs(x))
    print(d.max())
    print(d.max().max())
    assert d.max().max() < 1.0e-6


def tenpar_upgrade_on_disk_test_with_fixed2():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_upgrade_1_fixed")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    #shutil.copytree(template_d, test_d)

    #add a mess of fake pars
    fake_tpl = os.path.join(template_d,"fake.dat.tpl")
    with open(fake_tpl,'w') as f:
        f.write("ptf ~\n")
        for i in range(100):
            f.write("fake_{0} ~  fake_{0}   ~\n".format(i))
    pst.add_parameters(fake_tpl,pst_path=".")

    pst.parameter_data.loc[:,"partrans"] = "log"
    cov = pyemu.Cov.from_parameter_data(pst)
    pe = pyemu.ParameterEnsemble.from_gaussian_draw(pst=pst,cov=cov,num_reals=10)
    pe.to_csv(os.path.join(template_d,"prior_all.csv"))
    pst.parameter_data.loc[pst.par_names[1:],"partrans"] = "fixed"



    pst.pestpp_options["ies_no_noise"] = True
    pst.pestpp_options["ies_lambda_mults"] = [0.1, 1.0]
    pst.pestpp_options["lambda_scale_fac"] = [0.7, 1.0]
    pst.pestpp_options["ies_save_lambda_en"] = True
    pst.pestpp_options["ies_par_en"] = "prior_all.csv"
    pst.control_data.noptmax = 2
    pst_name = "pest_upgrade.pst"
    pst.write(os.path.join(template_d, pst_name))
    # pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
    #                             master_dir=test_d, worker_root=model_d, port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)
    phi1 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".phi.actual.csv")))
    pe1 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".{0}.par.csv". \
                                                            format(pst.control_data.noptmax))), index_col=0)
    oe1 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".{0}.obs.csv". \
                                                            format(pst.control_data.noptmax))), index_col=0)

    pst.pestpp_options["ies_upgrades_in_memory"] = False
    pst.write(os.path.join(template_d, pst_name))
    test_d = os.path.join(model_d, "master_upgrade_2_fixed")
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
    #                             master_dir=test_d, worker_root=model_d, port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)

    phi2 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".phi.actual.csv")))
    pe2 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".{0}.par.csv". \
                                                            format(pst.control_data.noptmax))), index_col=0)
    oe2 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".{0}.obs.csv". \
                                                            format(pst.control_data.noptmax))), index_col=0)

    d = (phi1 - phi2).apply(lambda x: np.abs(x))
    print(d.max())
    print(d.max().max())
    assert d.max().max() < 1.0e-6

    d = (pe1 - pe2).apply(lambda x: np.abs(x))
    print(d.max())
    print(d.max().max())
    assert d.max().max() < 1.0e-6

    d = (oe1 - oe2).apply(lambda x: np.abs(x))
    print(d.max())
    print(d.max().max())
    assert d.max().max() < 1.0e-6


def tenpar_upgrade_on_disk_test_weight_ensemble_test():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_upgrade_weight_1")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    if os.path.exists(test_d):
        shutil.rmtree(test_d)

    pst.pestpp_options["ies_no_noise"] = True
    pst.pestpp_options["ies_lambda_mults"] = [0.1, 1.0]
    pst.pestpp_options["lambda_scale_fac"] = [0.7, 1.0]
    pst.pestpp_options["ies_save_lambda_en"] = True
    pst.pestpp_options["ies_upgrades_in_memory"] = False
    pst.pestpp_options["ies_debug_fail_remainder"] = True
    pst.pestpp_options["ies_num_reals"] = 10
    pst.pestpp_options["save_binary"] = True

    pst.control_data.noptmax = -1
    pst_name = "pest_weight.pst"
    pst.write(os.path.join(template_d, pst_name))
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
    #                             master_dir=test_d, worker_root=model_d, port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)

    phi1 = pd.read_csv(os.path.join(test_d, pst_name.replace(".pst", ".phi.actual.csv")))

    oe1 = pyemu.ObservationEnsemble.from_binary(pst=pst,filename=os.path.join(test_d, pst_name.replace(".pst", ".0.obs.jcb")))
    pv = oe1.phi_vector
    pst = pyemu.Pst(os.path.join(test_d,pst_name))
    weights = {}
    for real,phi in zip(oe1.index.values,pv):
        pst = pyemu.Pst(os.path.join(test_d,pst_name))
        pst.res.loc[pst.obs_names,"modelled"] = oe1._df.loc[real,pst.obs_names].values
        print(real,phi,pst.phi)
        d = {n:0.5 for n in pst.nnz_obs_names}
        pst.adjust_weights(obs_dict=d)
        print("...",pst.phi)
        weights[real] = pst.observation_data.loc[pst.nnz_obs_names,"weight"].values

    wdf = pd.DataFrame(weights,index=pst.nnz_obs_names).T

    #print(wdf)

    wdf = pyemu.ObservationEnsemble(df=wdf,pst=pst)
    wdf.to_binary(os.path.join(template_d,"weights.jcb"))
    pst.pestpp_options["ies_weights_en"] = "weights.jcb"
    pst.pestpp_options["ies_par_en"] = "par1.jcb"
    pst.pestpp_options["ies_obs_en"] = "noise1.jcb"
    pst.pestpp_options["ies_restart_obs_en"] = "obs1.jcb"
    pst.pestpp_options.pop("ies_no_noise",None)
    shutil.copy2(os.path.join(test_d,"pest_weight.0.par.jcb"),os.path.join(template_d,"par1.jcb"))
    shutil.copy2(os.path.join(test_d,"pest_weight.0.obs.jcb"),os.path.join(template_d,"obs1.jcb"))
    #shutil.copy2(os.path.join(test_d,"pest_weight.obs+noise.jcb"),os.path.join(template_d,"noise.jcb"))
    noise = pyemu.ObservationEnsemble.from_binary(pst=pst,filename=os.path.join(test_d,"pest_weight.obs+noise.jcb"))
    noise = noise.loc[oe1.index,:]
    noise.to_binary(os.path.join(template_d,"noise1.jcb"))
    pst.control_data.noptmax = 3
    pst_name = "pest_weight_restart.pst"
    pst.write(os.path.join(template_d,pst_name))
    test_d = os.path.join(model_d, "master_upgrade_weight_2")
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
    #                             master_dir=test_d, worker_root=model_d, port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)

    oe = pyemu.ObservationEnsemble.from_binary(pst=pst,filename=os.path.join(test_d,"pest_weight_restart.0.obs.jcb"))
    print(oe.shape)
    assert oe.shape[1] == pst.nobs
    pe = pyemu.ParameterEnsemble.from_binary(pst=pst,filename=os.path.join(test_d,"pest_weight_restart.0.par.jcb"))
    pe = pe.iloc[:-1,:]
    pe.to_binary(os.path.join(template_d,"par1.jcb"))
    noise = noise.iloc[:-1,:]
    noise.to_binary(os.path.join(template_d,"noise1.jcb"))
    wdf = wdf.iloc[:-1,:]
    wdf.to_binary(os.path.join(template_d,"weights.jcb"))
    pst.pestpp_options.pop("ies_restart_obs_en")
    pst.write(os.path.join(template_d, pst_name))
    test_d = os.path.join(model_d, "master_upgrade_weight_3")
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
    #                            master_dir=test_d, worker_root=model_d, port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)
    


def tenpar_extra_binary_vars_test():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_extra_vars")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    if os.path.exists(test_d):
        shutil.rmtree(test_d)

    pst.pestpp_options["ies_no_noise"] = False
    pst.pestpp_options["ies_lambda_mults"] = [0.1, 1.0]
    pst.pestpp_options["lambda_scale_fac"] = [0.7, 1.0]
    pst.pestpp_options["ies_save_lambda_en"] = True
    pst.pestpp_options["ies_upgrades_in_memory"] = False
    pst.pestpp_options["ies_debug_fail_remainder"] = True
    pst.pestpp_options["ies_num_reals"] = 10
    pst.pestpp_options["save_binary"] = True

    pe = pyemu.ParameterEnsemble.from_gaussian_draw(pst=pst,cov=pyemu.Cov.from_parameter_data(pst))
    pe.loc[:,"pextra1"] = 1.0
    pe.loc[:,"pextra2"] = 2.0
    pe.to_binary(os.path.join(template_d, "extra_par.jcb"))
    pst.pestpp_options["ies_par_en"] = "extra_par.jcb"

    oe = pyemu.ObservationEnsemble.from_gaussian_draw(pst=pst, cov=pyemu.Cov.from_observation_data(pst))
    oe.loc[:, "oextra1"] = 1.0
    oe.loc[:, "oextra2"] = 2.0
    oe.to_binary(os.path.join(template_d, "extra_noise.jcb"))
    pst.pestpp_options["ies_obs_en"] = "extra_noise.jcb"

    pst.control_data.noptmax = 1
    pst_name = "pest_extra.pst"
    pst.write(os.path.join(template_d,pst_name))
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
    #                             master_dir=test_d, worker_root=model_d, port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)


def tenpar_adjust_weights_test():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_adjust_weights")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    if os.path.exists(test_d):
        shutil.rmtree(test_d)


    obs = pst.observation_data
    obs.loc[pst.obs_names[:4],"obgnme"] = "og1a"
    obs.loc[pst.obs_names[:4],"weight"] = 10 + 3.*(np.random.random(4))
    obs.loc[pst.obs_names[4:8],"obgnme"] = "og1b"
    obs.loc[pst.obs_names[4:8],"weight"] = 5
    obs.loc[pst.obs_names[8:12],"obgnme"] = "og3blahblah"
    obs.loc[pst.obs_names[8:12],"weight"] = 1
    obs.loc[pst.obs_names[12:],"obgnme"] = "og4yadayada"
    obs.loc[pst.obs_names[12:],"weight"] = 1.0

    obs.loc[:,"standard_deviation"] = 0.1
    obs.loc[pst.obs_names[12:],"standard_deviation"] = 1e-11
    obs.loc[pst.obs_names[12:],"obsval"] = 1e-9
    #these values are hard coded later...
    with open(os.path.join(template_d,"phi.csv"),'w') as f:
        f.write("og1,0.333333\n")
        f.write("og3,0.333333\n")
        f.write("og4,0.333333\n")
        

    pst.pestpp_options["ies_no_noise"] = False
    pst.pestpp_options["ies_lambda_mults"] = [0.1, 1.0]
    pst.pestpp_options["lambda_scale_fac"] = [0.7, 1.0]
    pst.pestpp_options["ies_save_lambda_en"] = True
    pst.pestpp_options["ies_upgrades_in_memory"] = False
    pst.pestpp_options["ies_debug_fail_remainder"] = False
    pst.pestpp_options["ies_num_reals"] = 10
    pst.pestpp_options["save_binary"] = True
    
    
    pst.pestpp_options['ies_verbose_level'] = 4
    pst.pestpp_options["ies_bad_phi_sigma"] = -1.5

    pst.control_data.noptmax = 0
    pst.pestpp_options["ies_drop_conflicts"] = False
    pst.pestpp_options["ies_phi_factor_file"] = "phi.csv"
    pst_name = "pest_adj.pst"
    pst.write(os.path.join(template_d,pst_name),version=2)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)
    pst.set_res(os.path.join(test_d,pst_name.replace(".pst",".base.rei")))
    print(pst.phi_components)
    obs = pst.observation_data
    aobs = pd.read_csv(os.path.join(test_d,pst_name.replace(".pst",".0.adjusted.obs_data.csv")),index_col=0)
    obs.loc[aobs.index,"weight"] = aobs.weight.values
    print(pst.phi_components)
    print(pst.phi_components_normalized)
    pcn = pst.phi_components_normalized
    assert np.isclose(pcn["og3blahblah"],0.33333,1e-3)
    assert np.isclose(pcn["og4yadayada"],0.33333,1e-3)
    

    pst.pestpp_options.pop("ies_phi_factor_file")

    
    pst.control_data.noptmax = 2
    pst.pestpp_options["ies_drop_conflicts"] = False
    pst_name = "pest_adj.pst"
    pst.write(os.path.join(template_d,pst_name),version=2)
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
    #                             master_dir=test_d, worker_root=model_d, port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)

    noise_file = os.path.join(test_d,"pest_adj.obs+noise.jcb")
    noise = pyemu.ObservationEnsemble.from_binary(pst=pst,filename=noise_file)
    print(noise)
    
    wdf_file = os.path.join(test_d,"pest_adj.weights.jcb")
    wdf = pyemu.ObservationEnsemble.from_binary(pst=pst,filename=wdf_file)
    print(wdf)
    for oname,weight in zip(obs.obsnme,obs.weight):
        print(oname,weight)
        print(wdf.loc[:,oname])
        assert wdf.loc[:,oname].std() < 1.0e-6
        assert np.abs(wdf.loc[:,oname].mean() - weight) < 1.0e-6

    wdf_file = os.path.join(test_d,"pest_adj.adjusted.weights.jcb")
    wdf = pyemu.ObservationEnsemble.from_binary(pst=pst,filename=wdf_file)
    adf_file = os.path.join(test_d,"pest_adj.adjusted.obs_data.csv")
    rei_file = os.path.join(test_d,"pest_adj.0.base.rei")
    pst.set_res(rei_file)
    assert os.path.exists(adf_file)
    adf = pd.read_csv(adf_file,index_col=0)
    for oname,weight in zip(adf.index,adf.weight):
        print(oname,weight)
        print(wdf.loc[:,oname])
        print(pst.res.loc[oname,"weight"])
        assert wdf.loc[:,oname].std() < 1.0e-6
        assert np.abs(wdf.loc[:,oname].mean() - weight) < 1.0e-3 #precision issues...
        assert np.abs(pst.res.loc[oname,"weight"] - weight) < 1.0e-3 #precision issues...


    
    
    pst.pestpp_options["ies_phi_factor_file"] = "phi.csv"
    pst.control_data.noptmax = 2
    pst_name = "pest_adj.pst"
    pst.write(os.path.join(template_d,pst_name),version=2)
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
    #                             master_dir=test_d, worker_root=model_d, port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)

    wdf_file = os.path.join(test_d,"pest_adj.weights.jcb")
    wdf = pyemu.ObservationEnsemble.from_binary(pst=pst,filename=wdf_file)
    print(wdf)
    adf_file = os.path.join(test_d,"pest_adj.adjusted.obs_data.csv")
    assert os.path.exists(adf_file)
    adf = pd.read_csv(adf_file,index_col=0)
    rei_file = os.path.join(test_d,"pest_adj.0.base.rei")
    pst.set_res(rei_file)

    # for oname,weight in zip(obs.index,obs.weight):
    #     print(oname,weight)
    #     print(wdf.loc[:,oname])
    #     assert wdf.loc[:,oname].std() < 1.0e-6
    #     assert np.abs(wdf.loc[:,oname].mean() - weight) < 1.0e-3 #precision issues...
    
    wdf_file = os.path.join(test_d,"pest_adj.adjusted.weights.jcb")
    wdf = pyemu.ObservationEnsemble.from_binary(pst=pst,filename=wdf_file)
    print(wdf)
    for oname,weight in zip(adf.index,adf.weight):
        print(oname,weight)
        print(wdf.loc[:,oname])
        assert wdf.loc[:,oname].std() < 1.0e-6
        assert np.abs(wdf.loc[:,oname].mean() - weight) < 1.0e-3 #precision issues...
        assert np.abs(pst.res.loc[oname,"weight"] - weight) < 1.0e-3 #precision issues...


    sumfile = os.path.join(test_d,"pest_adj.0.obsgroupadj.summary.csv")
    assert os.path.exists(sumfile),sumfile
    ogdf = pd.read_csv(sumfile)
    phidf = pd.read_csv(os.path.join(test_d,"pest_adj.phi.meas.csv"),index_col=0)
    print(phidf.loc[0,"mean"])
    print(ogdf.adjusted_phi.sum())
    assert np.abs(ogdf.adjusted_phi.sum() - phidf.loc[0,"mean"]) < 1e-3
    assert phidf.loc[0,"mean"] > phidf.loc[2,"mean"]

    with open(os.path.join(template_d,"phi.csv"),'w') as f:
        f.write("og1,-999\n")
        f.write("og3,-999\n")
        f.write("og4,-999\n")

    pst.control_data.noptmax = 2
    pst.pestpp_options["ies_drop_conflicts"] = False
    pst_name = "pest_adj.pst"
    pst.write(os.path.join(template_d,pst_name),version=2)
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
    #                             master_dir=test_d, worker_root=model_d, port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)

    wdf_file = os.path.join(test_d,"pest_adj.weights.jcb")
    wdf = pyemu.ObservationEnsemble.from_binary(pst=pst,filename=wdf_file)
    print(wdf)
    adf_file = os.path.join(test_d,"pest_adj.adjusted.obs_data.csv")
    assert os.path.exists(adf_file)
    adf = pd.read_csv(adf_file,index_col=0)
    rei_file = os.path.join(test_d,"pest_adj.0.base.rei")
    pst.set_res(rei_file)

    for oname,weight in zip(obs.index,obs.weight):
        print(oname,weight)
        print(wdf.loc[:,oname])
        assert wdf.loc[:,oname].std() < 1.0e-6
        assert np.abs(wdf.loc[:,oname].mean() - weight) < 1.0e-3 #precision issues...
        assert np.abs(pst.res.loc[oname,"weight"] - weight) < 1.0e-3 #precision issues...
    
    wdf_file = os.path.join(test_d,"pest_adj.adjusted.weights.jcb")
    wdf = pyemu.ObservationEnsemble.from_binary(pst=pst,filename=wdf_file)
    print(wdf)
    for oname,weight in zip(adf.index,adf.weight):
        print(oname,weight)
        print(wdf.loc[:,oname])
        assert wdf.loc[:,oname].std() < 1.0e-6
        assert np.abs(wdf.loc[:,oname].mean() - weight) < 1.0e-3 #precision issues...

    pst.set_res(os.path.join(test_d,"pest_adj.0.base.rei"))
    print(pst.phi)
    phidf = pd.read_csv(os.path.join(test_d,"pest_adj.phi.meas.csv"),index_col=0)
    print(phidf.loc[phidf.index[0],"base"])
    d = np.abs(pst.phi - phidf.loc[phidf.index[0],"base"])
    print(d)
    assert d < 0.01

    

def tenpar_adjust_weights_test_by_real():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_adjust_weights_by_real")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    if os.path.exists(test_d):
        shutil.rmtree(test_d)


    obs = pst.observation_data
    obs.loc[pst.obs_names[:4],"obgnme"] = "og1a"
    obs.loc[pst.obs_names[:4],"weight"] = 10 + 3.*(np.random.random(4))
    obs.loc[pst.obs_names[4:8],"obgnme"] = "og1b"
    obs.loc[pst.obs_names[4:8],"weight"] = 5
    obs.loc[pst.obs_names[8:12],"obgnme"] = "og3"
    obs.loc[pst.obs_names[8:12],"weight"] = 1
    obs.loc[pst.obs_names[12:],"obgnme"] = "og4"
    obs.loc[pst.obs_names[12:],"weight"] = 0.00001
    obs.loc[:,"standard_deviation"] = 0.1
    #with open(os.path.join(template_d,"phi.csv"),'w') as f:
    #    f.write("og1,0.333333\n")
    #    f.write("og3,0.333333\n")
    #    f.write("og4,0.333333\n")
    gdict = {}
    for g in pst.nnz_obs_groups:
        gdict[g] = obs.loc[obs.obgnme==g,"obsnme"].to_list()

    df = pd.DataFrame(columns=["og1","og3","og4"],index=np.arange(12))
    df.loc[:,:] = 0.33333
    df.loc[np.arange(3),["og1"]] = 0.9
    df.loc[np.arange(3),["og3"]] = 0.05
    df.loc[np.arange(3),["og4"]] = 0.05

    df.loc[np.arange(3,6),["og1"]] = 0.05
    df.loc[np.arange(3,6),["og3"]] = 0.9
    df.loc[np.arange(3,6),["og4"]] = 0.05

    df.loc[np.arange(6,11),["og1"]] = 0.05
    df.loc[np.arange(6,11),["og3"]] = 0.05
    df.loc[np.arange(6,11),["og4"]] = 0.09

    df.to_csv(os.path.join(template_d,"phi.csv"))

    pst.pestpp_options["ies_no_noise"] = False
    pst.pestpp_options["ies_lambda_mults"] = [0.1, 1.0]
    pst.pestpp_options["lambda_scale_fac"] = [0.7, 1.0]
    pst.pestpp_options["ies_save_lambda_en"] = True
    pst.pestpp_options["ies_upgrades_in_memory"] = False
    pst.pestpp_options["ies_debug_fail_remainder"] = True
    pst.pestpp_options["ies_num_reals"] = 10
    pst.pestpp_options["save_binary"] = True
    pst.pestpp_options["ies_phi_factor_file"] = "phi.csv"
    pst.pestpp_options["ies_phi_factors_by_real"] = True
    pst.pestpp_options["ies_drop_conflicts"] = True
    pst.pestpp_options['ies_verbose_level'] = 4
    pst.pestpp_options["ies_bad_phi_sigma"] = -1.5

    
    pst.control_data.noptmax = 2
    pst_name = "pest_adj.pst"
    pst.write(os.path.join(template_d,pst_name),version=2)
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
    #                             master_dir=test_d, worker_root=model_d, port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)

    sumfile = os.path.join(test_d,"pest_adj.0.obsgroupadj.summary.csv")
    assert os.path.exists(sumfile),sumfile
    ogdf = pd.read_csv(sumfile)
    phidf = pd.read_csv(os.path.join(test_d,"pest_adj.phi.actual.csv"),index_col=0)
    #print(phidf.loc[0,"mean"])
    #print(ogdf.adjusted_phi.sum())
    #assert np.abs(ogdf.adjusted_phi.sum() - phidf.loc[0,"mean"]) < 1e-3
    #assert phidf.loc[0,"mean"] > phidf.loc[2,"mean"]

    wdf_file = os.path.join(test_d,"pest_adj.weights.jcb")
    wdf = pyemu.ObservationEnsemble.from_binary(pst=pst,filename=wdf_file)
    #print(wdf)
    for oname,weight in zip(obs.index,obs.weight):
        print(oname,weight)
        print(wdf.loc[:,oname])
        assert wdf.loc[:,oname].std() < 1.0e-6
        assert np.abs(wdf.loc[:,oname].mean() - weight) < 1.0e-3 #precision issues...

    adf_file = os.path.join(test_d,"pest_adj.adjusted.obs_data.csv")
    assert os.path.exists(adf_file)
    adf = pd.read_csv(adf_file,index_col=0)
    wdf_file = os.path.join(test_d,"pest_adj.adjusted.weights.jcb")
    wdf = pyemu.ObservationEnsemble.from_binary(pst=pst,filename=wdf_file)
    print(wdf)
    for oname,weight in zip(adf.index,adf.weight):
        
        print(wdf.loc[:,oname])
        print(oname,weight)
        if weight == 0.0:

            assert wdf.loc[:,oname].std() < 1.0e-6
            assert wdf.loc[:,oname].max() == 0.0
            assert np.abs(wdf.loc[:,oname].mean() - weight) < 1.0e-3 #precision issues...

        else:

            assert wdf.loc[:,oname].std() > 0.1
            assert np.abs(wdf.loc[:,oname].mean() - weight) > 1.0e-3 #precision issues...

    shutil.copy2(os.path.join(test_d,"pest_adj.0.obs.jcb"),os.path.join(template_d,"restart.jcb"))
    shutil.copy2(os.path.join(test_d,"pest_adj.0.par.jcb"),os.path.join(template_d,"par.jcb"))
    shutil.copy2(os.path.join(test_d,"pest_adj.obs+noise.jcb"),os.path.join(template_d,"noise.jcb"))
    pst.pestpp_options["ies_par_en"] = "par.jcb"
    pst.pestpp_options["ies_obs_en"] = "noise.jcb"
    pst.pestpp_options["ies_restart_obs_en"] = "restart.jcb"

    pst.control_data.noptmax = 1
    pst_name = "pest_adj.pst"
    pst.write(os.path.join(template_d,pst_name),version=2)
    
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
    #                             master_dir=test_d, worker_root=model_d, port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)

    sumfile = os.path.join(test_d,"pest_adj.0.obsgroupadj.summary.csv")
    assert os.path.exists(sumfile),sumfile
    ogdf = pd.read_csv(sumfile)
    adf_file = os.path.join(test_d,"pest_adj.adjusted.obs_data.csv")
    assert os.path.exists(adf_file)
    adf = pd.read_csv(adf_file,index_col=0)
    wdf_file = os.path.join(test_d,"pest_adj.adjusted.weights.jcb")
    wdf = pyemu.ObservationEnsemble.from_binary(pst=pst,filename=wdf_file)
    ndf = pyemu.ObservationEnsemble.from_binary(pst=pst,filename=os.path.join(test_d,"pest_adj.obs+noise.jcb"))
    odf = pyemu.ObservationEnsemble.from_binary(pst=pst,filename=os.path.join(test_d,"pest_adj.0.obs.jcb"))
    print(wdf)
    for real in odf.index:
        n = ndf.loc[real,:]
        o = odf.loc[real,:]
        w = wdf.loc[real,:]
        swr = (w * (n-o))**2
        #print(swr)
        for g,onames in gdict.items():
            phi = swr.loc[onames].sum()
            #print(real,g,phi)
            try:
                ophi = ogdf.loc[ogdf.apply(lambda x: str(x.realization).upper() ==str(real).upper() and x.group.upper()==g.upper(),axis=1),"adjusted_phi"].values[0]
            except Exception as e:
                print('error',real,g,e)
                continue
            d = np.abs((phi-ophi)/phi)
            print(real,g,phi,ophi,d)
            assert d < 1e-5
            

    pst.control_data.noptmax = 1
    pst.pestpp_options.pop("ies_obs_en")
    pst.pestpp_options.pop("ies_restart_obs_en")
    pst.pestpp_options.pop("ies_par_en")
    
    pst.pestpp_options["ies_num_reals"] = 20
    pst_name = "pest_adj.pst"
    pst.write(os.path.join(template_d,pst_name),version=2)
    try:
        pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
                                     master_dir=test_d, worker_root=model_d, port=port)
    except Exception as e:
        pass
    else:
        raise Exception("should have failed")


def tenpar_drop_violations_test():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_drop_violations")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    if os.path.exists(test_d):
        shutil.rmtree(test_d)


    obs = pst.observation_data
    obs.loc[:,"drop_violations"] = False

    obs.loc[pst.obs_names[0],"obgnme"] = "less_than"
    obs.loc[pst.obs_names[1],"obgnme"] = "less_than"
    obs.loc[pst.obs_names[0],"weight"] = 1.0
    obs.loc[pst.obs_names[1],"weight"] = 1.0
    obs.loc[pst.obs_names[1],"obgnme"] = "less_than"
    obs.loc[pst.obs_names[1],"drop_violations"] = True
    obs.loc[pst.obs_names[2],"weight"] = 1.0
    obs.loc[pst.obs_names[2],"obgnme"] = "less_than"
    obs.loc[pst.obs_names[2],"drop_violations"] = True
    obs.loc[pst.obs_names[2],"obsval"] = -10000.0


    obs.loc[pst.obs_names[-1],"obgnme"] = "greater_than"
    obs.loc[pst.obs_names[-1],"weight"] = 1.0
    obs.loc[pst.obs_names[-2],"weight"] = 1.0
    obs.loc[pst.obs_names[-2],"obgnme"] = "greater_than"
    obs.loc[pst.obs_names[-2],"drop_violations"] = True
    obs.loc[pst.obs_names[-3],"weight"] = 0.0
    obs.loc[pst.obs_names[-3],"obgnme"] = "greater_than"
    obs.loc[pst.obs_names[-3],"drop_violations"] = True
    obs.loc[pst.obs_names[-3],"obsval"] = 100000



    pst.pestpp_options["ies_no_noise"] = False
    pst.pestpp_options["ies_lambda_mults"] = [0.1, 1.0]
    pst.pestpp_options["lambda_scale_fac"] = [0.7, 1.0]
    pst.pestpp_options["ies_save_lambda_en"] = True
    pst.pestpp_options["ies_upgrades_in_memory"] = False
    pst.pestpp_options["ies_num_reals"] = 20
    pst.pestpp_options["ies_num_threads"] = 4
    pst.pestpp_options["save_binary"] = False
    
    
    pst.pestpp_options['ies_verbose_level'] = 4
    pst.pestpp_options["ies_bad_phi_sigma"] = -1.5
    pst.pestpp_options["ies_autoadaloc"] = True

    
    pst.control_data.noptmax = 4
    pst.pestpp_options["ies_drop_conflicts"] = True
    pst_name = "pest_viol.pst"
    pst.write(os.path.join(template_d,pst_name),version=2)
    try:
        pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
                                     master_dir=test_d, worker_root=model_d, port=port)
    except Exception as e:
        pass
    else:
        raise Exception("should have failed")

    obs.loc[pst.obs_names[2],"weight"] = 0.0
    pst_name = "pest_viol.pst"
    pst.write(os.path.join(template_d,pst_name),version=2)
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
    #                             master_dir=test_d, worker_root=model_d, port=port)
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)

    for i in range(1,pst.control_data.noptmax+1):
        oe = pd.read_csv(os.path.join(test_d,"pest_viol.{0}.obs.csv".format(i)),index_col=0)
        oe = oe.loc[oe.index.map(lambda x: x != "base"),:]
        print(oe.loc[:,pst.obs_names[1]],obs.loc[pst.obs_names[1],"obsval"])
        assert np.all(oe.loc[:,pst.obs_names[1]]<obs.loc[pst.obs_names[1],"obsval"])
        print(oe.loc[:,pst.obs_names[-2]],obs.loc[pst.obs_names[-2],"obsval"])
        assert np.all(oe.loc[:,pst.obs_names[-2]]>obs.loc[pst.obs_names[-2],"obsval"])

        print(oe.loc[:,pst.obs_names[2]],obs.loc[pst.obs_names[2],"obsval"])
        assert np.any(oe.loc[:,pst.obs_names[2]]>=obs.loc[pst.obs_names[2],"obsval"])
        print(oe.loc[:,pst.obs_names[-3]],obs.loc[pst.obs_names[-3],"obsval"])
        assert np.any(oe.loc[:,pst.obs_names[-3]]<=obs.loc[pst.obs_names[-3],"obsval"])


def tenpar_mean_iter_test():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_mean_iter")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    pst_name = "pest.pst"
    pst = pyemu.Pst(os.path.join(template_d,pst_name))
    pst.pestpp_options["ies_n_iter_mean"] = 3
    pst.pestpp_options["ies_initial_lambda"] = -100
    pst.control_data.noptmax = 21 # hard coded to test results below
    pst.pestpp_options["ies_num_reals"] = 50
    pst.pestpp_options["ies_debug_fail_remainder"] = True
    pst.pestpp_options["ies_debug_fail_subset"] = True

    
    pst.write(os.path.join(test_d,pst_name))
    pyemu.os_utils.run("{0} {1}".format(exe_path,pst_name),cwd=test_d)
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=5,
    #                                 master_dir=test_d, worker_root=model_d, port=port)
    test_d1 = test_d + "_base"
    if os.path.exists(test_d1):
        shutil.rmtree(test_d1)
    shutil.copytree(template_d,test_d1)
    
    phidf = pd.read_csv(os.path.join(test_d,"pest.phi.actual.csv"),index_col=0)
    print(phidf.loc[:,"mean"])
    print(phidf.shape)
    assert phidf.shape[0] == 29 #hard coded to noptmax above
    assert phidf.shape[1] == 55 #50 reals + summary stats

    for i in phidf.index.values:
        oe = pd.read_csv(os.path.join(test_d,"pest.{0}.obs.csv".format(i)),index_col=0)
        assert oe.shape[1] == pst.nobs

def tenpar_mean_iter_test_sched():

    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_mean_iter_sched")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    pst_name = "pest.pst"
    pst = pyemu.Pst(os.path.join(template_d,pst_name))
    pst.pestpp_options = {}
    
    pst.pestpp_options["ies_n_iter_mean"] = [-1,-2,999]
    #pst.pestpp_options["ies_reinflate_factor"] = [1.0,0.9,0.8,0.7]
    
    pst.pestpp_options["ies_initial_lambda"] = -100
    pst.control_data.noptmax = 7 # hard coded to test results below
    pst.pestpp_options["ies_num_reals"] = 30
    pst.pestpp_options["ies_debug_fail_remainder"] = True
    pst.pestpp_options["ies_debug_fail_subset"] = True
    pst.pestpp_options["ies_no_noise"] = False
    

    
    pst.write(os.path.join(test_d,pst_name))
    pyemu.os_utils.run("{0} {1}".format(exe_path,pst_name),cwd=test_d)
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=5,
    #                                 master_dir=test_d, worker_root=model_d, port=port)
    test_d1 = test_d + "_base"
    if os.path.exists(test_d1):
        shutil.rmtree(test_d1)
    shutil.copytree(template_d,test_d1)
    
    phidf = pd.read_csv(os.path.join(test_d,"pest.phi.actual.csv"),index_col=0)
    print(phidf.loc[:,"mean"])
    print(phidf.shape)
    assert phidf.shape[0] == 10 #hard coded to noptmax above
    assert phidf.shape[1] == 35 #50 reals + summary stats

    for i in phidf.index.values:
        oe = pd.read_csv(os.path.join(test_d,"pest.{0}.obs.csv".format(i)),index_col=0)
        assert oe.shape[1] == pst.nobs

    count = 0
    with open(os.path.join(test_d,"pest.rec"),'r') as f:
        for line in f:
            if "running new reinflated realizations" in line:
                count += 1
    print(count)
    assert count == 2
    


    test_d = os.path.join(model_d, "master_mean_iter_sched_facs")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    pst_name = "pest.pst"
    pst = pyemu.Pst(os.path.join(template_d,pst_name))
    pst.pestpp_options = {}
    
    pst.pestpp_options["ies_n_iter_mean"] = [-1,-2,999]
    pst.pestpp_options["ies_reinflate_factor"] = [1.0,0.2,1.0]
    
    pst.pestpp_options["ies_initial_lambda"] = -100
    pst.control_data.noptmax = 7 # hard coded to test results below
    pst.pestpp_options["ies_num_reals"] = 30
    pst.pestpp_options["ies_debug_fail_remainder"] = True
    pst.pestpp_options["ies_debug_fail_subset"] = True
    pst.pestpp_options["ies_no_noise"] = False

    
    pst.write(os.path.join(test_d,pst_name))
    pyemu.os_utils.run("{0} {1}".format(exe_path,pst_name),cwd=test_d)
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=5,
    #                                 master_dir=test_d, worker_root=model_d, port=port)
    test_d1 = test_d + "_base"
    if os.path.exists(test_d1):
        shutil.rmtree(test_d1)
    shutil.copytree(template_d,test_d1)
    
    phidf = pd.read_csv(os.path.join(test_d,"pest.phi.actual.csv"),index_col=0)
    print(phidf.loc[:,"mean"])
    print(phidf.shape)
    assert phidf.shape[0] == 10 #hard coded to noptmax above
    assert phidf.shape[1] == 35 #50 reals + summary stats

    for i in phidf.index.values:
        oe = pd.read_csv(os.path.join(test_d,"pest.{0}.obs.csv".format(i)),index_col=0)
        assert oe.shape[1] == pst.nobs

    count = 0
    facs = []
    with open(os.path.join(test_d,"pest.rec"),'r') as f:
        for line in f:
            if "running new reinflated realizations" in line:
                count += 1
            elif "reinflation factor:" in line:
                facs.append(float(line.split("reinflation factor:")[1]))

    print(count)
    assert count == 2
    print(facs)
    assert len(facs) == 2
    ffacs = pst.pestpp_options["ies_reinflate_factor"][:-1]

    print(ffacs)
    diff = np.array(facs) - ffacs
    print(diff)
    assert diff.sum() == 0.0

    pst.pestpp_options["save_binary"] = True
    pst.pestpp_options["save_dense"]= True
    test_d = os.path.join(model_d, "master_mean_iter_sched_facs_dense")
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    
    pst.write(os.path.join(test_d,pst_name))
    pyemu.os_utils.run("{0} {1}".format(exe_path,pst_name),cwd=test_d)

    phidf = pd.read_csv(os.path.join(test_d,"pest.phi.actual.csv"),index_col=0)
    print(phidf.loc[:,"mean"])
    print(phidf.shape)
    assert phidf.shape[0] == 10 #hard coded to noptmax above
    assert phidf.shape[1] == 35 #50 reals + summary stats

    pst.pestpp_options["ies_par_en"] = "pest.9.par.bin"
    pst.pestpp_options["ies_restart_obs_en"] = "pest.9.obs.bin"
    pst.pestpp_options["ies_obs_en"] = "pest.obs+noise.bin"
    pst.pestpp_options["ies_weight_en"] = "pest.weights.bin"

    pst.write(os.path.join(test_d,"test.pst"))
    pyemu.os_utils.run("{0} {1}".format(exe_path,"test.pst"),cwd=test_d)

    phidf2 = pd.read_csv(os.path.join(test_d,"test.phi.actual.csv"),index_col=0)
    print(phidf2.loc[:,"mean"])
    print(phidf2.shape)
    assert phidf2.shape[0] == 10 #hard coded to noptmax above
    # 31, not 29, since ies subset selection was moved onto its own random stream
    # (subset_rand_gen, which had been declared and seeded but never read - the draw
    # came from rand_gen).  A different subset means a different set of realizations
    # survives the restart.  Verified identical on macos, linux and windows.
    assert phidf2.shape[1] == 31 #restart + summary stats
    
    pst.pestpp_options.pop("save_dense")

    pst.write(os.path.join(test_d,"test2.pst"))
    pyemu.os_utils.run("{0} {1}".format(exe_path,"test2.pst"),cwd=test_d)

    phidf2 = pd.read_csv(os.path.join(test_d,"test2.phi.actual.csv"),index_col=0)
    print(phidf2.loc[:,"mean"])
    print(phidf2.shape)
    assert phidf2.shape[0] == 10 #hard coded to noptmax above
    # 31, not 29 - same reason as the first restart assertion above: ies subset selection
    # moved onto its own random stream, so a different set of realizations survives.
    # Measured identical on macos, linux and windows.
    assert phidf2.shape[1] == 31 #restart + summary stats
    


def tenpar_mean_iter_sched_phifac_test():

    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_mean_iter_sched_phifac_single")
    template_d = scratch_template(os.path.join(model_d, "test_template"))
    
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    pst_name = "pest.pst"
    pst = pyemu.Pst(os.path.join(template_d,pst_name))
    pst.pestpp_options["ies_n_iter_mean"] = [-1,-1,1,999]
    #pst.pestpp_options["ies_reinflate_factor"] = [1.0,0.9,0.8,0.7]
    
    pst.pestpp_options["ies_initial_lambda"] = -100
    pst.control_data.noptmax = 10 # hard coded to test results below
    pst.pestpp_options["ies_num_reals"] = 50
    pst.pestpp_options["ies_debug_fail_remainder"] = True
    pst.pestpp_options["ies_debug_fail_subset"] = True
    pst.pestpp_options["ies_no_noise"] = False
    onames = pst.obs_names
    obs = pst.observation_data
    obs.loc[:,"weight"] = 1.0
    
    obs.loc[onames[:3],"obgnme"] = "less_than"
    obs.loc[onames[:3],"obsval"] = obs.loc[onames[:3],"obsval"] + 0.1
    obs.loc[onames[3:5],"obgnme"] = "first_group"
    obs.loc[onames[5:10],"obgnme"] = "second_group"
    obs.loc[onames[10:],"obgnme"] = "greater_than"
    obs.loc[onames[10:],"obsval"] = obs.loc[onames[10:],"obsval"] 
    
    facs = {"tag":["less_than","first_group","second_group","greater_than"], "prop":[0.2,0.2,0.1,0.5]}

    df = pd.DataFrame(data=facs)
    df.to_csv(os.path.join(test_d,"phi.csv"),index=False,header=False)
    pst.pestpp_options["ies_phi_factor_file"] = "phi.csv"
    #pst.pestpp_options["debug_parse_only"] = True
    pst.pestpp_options["ies_verbose_level"] = 2
    pst.control_data.noptmax = 10
    
    pst.write(os.path.join(test_d,pst_name),version=2)
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=test_d)



    test_d = os.path.join(model_d, "master_mean_iter_sched_phifac_multiple")
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)

    facs = {"less_than":0.2,"first_group":0.3,"second_group":0.3,"greater_than":0.2}
    df = pd.DataFrame(data=facs,index=np.arange(pst.pestpp_options["ies_num_reals"]))
    df.to_csv(os.path.join(test_d,"phi.csv"))
    pst.pestpp_options["ies_phi_factor_file"] = "phi.csv"
    pst.pestpp_options["ies_phi_factors_by_real"] = True
    pst.pestpp_options["debug_parse_only"] = True
    pst.control_data.noptmax = -2
    
    pst.write(os.path.join(test_d,pst_name),version=2)
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=test_d)
    
    pst.control_data.noptmax = -1
    pst.write(os.path.join(test_d,pst_name),version=2)
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=test_d)

    pst.control_data.noptmax = 0
    pst.write(os.path.join(test_d,pst_name),version=2)
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=test_d)
    
    pst.control_data.noptmax = 7
    pst.write(os.path.join(test_d,pst_name),version=2)
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=test_d)

    pst.pestpp_options.pop("debug_parse_only")
    
    pst.write(os.path.join(test_d,pst_name))
    pyemu.os_utils.run("{0} {1}".format(exe_path,pst_name),cwd=test_d)
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=5,
    #                                 master_dir=test_d, worker_root=model_d, port=port)
    test_d1 = test_d + "_base"
    if os.path.exists(test_d1):
        shutil.rmtree(test_d1)
    shutil.copytree(template_d,test_d1)
    
    phidf = pd.read_csv(os.path.join(test_d,"pest.phi.actual.csv"),index_col=0)
    print(phidf.loc[:,"mean"])
    print(phidf.shape)
    assert phidf.shape[0] == 11 #hard coded to noptmax above
    assert phidf.shape[1] == 55 #50 reals + summary stats

    for i in phidf.index.values:
        oe = pd.read_csv(os.path.join(test_d,"pest.{0}.obs.csv".format(i)),index_col=0)
        assert oe.shape[1] == pst.nobs

    count = 0
    adj_count = 0
    with open(os.path.join(test_d,"pest.rec"),'r') as f:
        for line in f:
            if "running new reinflated realizations" in line:
                count += 1
            elif "adjusting weights using phi factors in file" in line:
                adj_count += 1
    print(count)
    assert count == 3
    assert adj_count == 1
    

    test_d = os.path.join(model_d, "master_mean_iter_sched_facs")
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    pst_name = "pest.pst"
    pst = pyemu.Pst(os.path.join(template_d,pst_name))
    pst.pestpp_options["ies_n_iter_mean"] = [-1,-1,1,999]
    pst.pestpp_options["ies_reinflate_factor"] = [1.0,0.9,0.8,0.7]
    
    pst.pestpp_options["ies_initial_lambda"] = -100
    pst.control_data.noptmax = 7 # hard coded to test results below
    pst.pestpp_options["ies_num_reals"] = 50
    pst.pestpp_options["ies_debug_fail_remainder"] = True
    pst.pestpp_options["ies_debug_fail_subset"] = True
    pst.pestpp_options["ies_debug_high_upgrade_phi"] = True
    pst.pestpp_options["ies_no_noise"] = False

    onames = pst.obs_names
    obs = pst.observation_data
    obs.loc[:,"weight"] = 1.0
    
    obs.loc[onames[:3],"obgnme"] = "less_than"
    obs.loc[onames[:3],"obsval"] = obs.loc[onames[:3],"obsval"] + 0.1
    obs.loc[onames[3:5],"obgnme"] = "first_group"
    obs.loc[onames[5:10],"obgnme"] = "second_group"
    obs.loc[onames[10:],"obgnme"] = "greater_than"
    obs.loc[onames[10:],"obsval"] = obs.loc[onames[10:],"obsval"] - 1.5
    
    facs = {"less_than":0.2,"first_group":0.3,"second_group":0.3,"greater_than":0.2}
    df = pd.DataFrame(data=facs,index=np.arange(pst.pestpp_options["ies_num_reals"]))
    df.to_csv(os.path.join(test_d,"phi.csv"))
    pst.pestpp_options["ies_phi_factor_file"] = "phi.csv"
    pst.pestpp_options["ies_phi_factors_by_real"] = True
    
    pst.write(os.path.join(test_d,pst_name))
    pyemu.os_utils.run("{0} {1}".format(exe_path,pst_name),cwd=test_d)
    #pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=5,
    #                                 master_dir=test_d, worker_root=model_d, port=port)
    test_d1 = test_d + "_base"
    if os.path.exists(test_d1):
        shutil.rmtree(test_d1)
    shutil.copytree(template_d,test_d1)
    
    phidf = pd.read_csv(os.path.join(test_d,"pest.phi.actual.csv"),index_col=0)
    print(phidf.loc[:,"mean"])
    print(phidf.shape)
    assert phidf.shape[0] == 11 #hard coded to noptmax above
    assert phidf.shape[1] == 55 #50 reals + summary stats

    for i in phidf.index.values:
        oe = pd.read_csv(os.path.join(test_d,"pest.{0}.obs.csv".format(i)),index_col=0)
        assert oe.shape[1] == pst.nobs

    count = 0
    facs = []
    adj_count = 0
    with open(os.path.join(test_d,"pest.rec"),'r') as f:
        for line in f:
            if "running new reinflated realizations" in line:
                count += 1
            elif "reinflation factor:" in line:
                facs.append(float(line.split("reinflation factor:")[1]))
            elif "adjusting weights using phi factors in file" in line:
                adj_count += 1

    print(count)
    assert count == 3
    print(facs)
    assert len(facs) == 3
    assert adj_count == 1
    ffacs = pst.pestpp_options["ies_reinflate_factor"][:-1]
    diff = np.array(facs) - ffacs
    print(diff)
    assert diff.sum() == 0.0


def twopar_freyberg_resp_surface_invest():
    model_d = "twopar_freyberg"
    resp_d = os.path.join(model_d, "master_resp_surface")
    template_d = scratch_template(os.path.join(model_d, "template"))
    pst_path = os.path.join(template_d,"freyberg.pst")
    pst = pyemu.Pst(pst_path)
    # if os.path.exists(resp_d):
    #    shutil.rmtree(resp_d)
    # shutil.copytree(template_d,resp_d)
    # hk1_vals,rch0_vals = [],[]
    # par = pst.parameter_data
    # for hinc in np.linspace(par.loc["hk1","parlbnd"],par.loc["hk1","parubnd"],40):
    #     for rinc in np.linspace(par.loc["rch0","parlbnd"],par.loc["rch0","parubnd"],40):
    #         hk1_vals.append(hinc)
    #         rch0_vals.append(rinc)
    # df = pd.DataFrame({"hk1":hk1_vals,"rch0":rch0_vals})
    # for pname in pst.par_names:
    #     if pname in ["hk1","rch0"]:
    #         continue
    #     df[pname] = par.loc[pname,"parval1"]
    # df.to_csv(os.path.join(resp_d,"sweep_in.csv"))
    # pyemu.os_utils.run("{0} freyberg.pst".format(exe_path.replace("-ies","-swp")),cwd=resp_d)
    
    #if not os.path.exists(resp_d):
    #    pyemu.os_utils.start_workers(template_d,exe_path.replace("-ies","-swp"),"freyberg.pst",master_dir=resp_d,num_workers=20,worker_root=model_d)
    
    pst.control_data.noptmax = 6
    pst.pestpp_options = {"par_sigma_range":2}
    pst.write(pst_path)
    m_d_base = os.path.join(model_d,"master_base")
    if os.path.exists(m_d_base):
        shutil.rmtree(m_d_base)
    shutil.copytree(template_d,m_d_base)
    pyemu.os_utils.run("{0} freyberg.pst".format(exe_path),cwd=m_d_base)
    #yemu.os_utils.start_workers(template_d,exe_path,"freyberg.pst",master_dir=m_d_base,num_workers=20,worker_root=model_d)
    pst.pestpp_options = {"ies_n_iter_mean":pst.control_data.noptmax-1,"par_sigma_range":2}
    pst.write(pst_path)
    m_d_allmean = os.path.join(model_d,"master_allmean")
    if os.path.exists(m_d_allmean):
        shutil.rmtree(m_d_allmean)
    shutil.copytree(template_d,m_d_allmean)
    pyemu.os_utils.run("{0} freyberg.pst".format(exe_path),cwd=m_d_allmean)
    
    #pyemu.os_utils.start_workers(template_d,exe_path,"freyberg.pst",master_dir=m_d_allmean,num_workers=20,worker_root=model_d)
    pst.pestpp_options = {"ies_n_iter_mean":int(pst.control_data.noptmax/2),"par_sigma_range":2}
    pst.write(pst_path)
    m_d_somemean = os.path.join(model_d,"master_somemean")
    if os.path.exists(m_d_somemean):
        shutil.rmtree(m_d_somemean)
    shutil.copytree(template_d,m_d_somemean)
    pyemu.os_utils.run("{0} freyberg.pst".format(exe_path),cwd=m_d_somemean)
    
    #pyemu.os_utils.start_workers(template_d,exe_path,"freyberg.pst",master_dir=m_d_somemean,num_workers=20,worker_root=model_d)
    
def plot_twopar_resp_results():
    model_d = "twopar_freyberg"
    resp_d = os.path.join(model_d, "master_resp_surface")
    template_d = scratch_template(os.path.join(model_d, "template"))
    pst_path = os.path.join(template_d,"freyberg.pst")
    pst = pyemu.Pst(pst_path)
    #m_ds = [os.path.join(model_d,d) for d in os.listdir(model_d) if os.path.isdir(os.path.join(model_d,d)) and d.startswith("master") and "resp" not in d]
    m_ds = ["master_base","master_allmean","master_somemean"]
    labels = ["A) standard iters","B) mean shift iter 6","C) mean shift iter 4"]
    plabels = ["D) phi sequence","E) phi sequence","F) phi sequence"]
    
    m_ds = [os.path.join(model_d,m_d) for m_d in m_ds]
    fig,axes = plt.subplots(2,len(m_ds),figsize=(3*len(m_ds),5.5))
    for im_d,(m_d,ax,label,pax,plabel) in enumerate(zip(m_ds,axes[0,:],labels,axes[1,:],plabels)):
        ax,resp_surf = plot_response_surface(WORKING_DIR=resp_d,ax=ax)
        ax.set_title(label,loc="left")#os.path.split(m_d)[1].replace("master_",""),loc="left")
        phidf = pd.read_csv(os.path.join(m_d,"freyberg.phi.actual.csv"))
        print(phidf)
        iters = phidf.iteration.values
        [pax.plot(iters,vals,lw=0.1,color="0.5",alpha=0.5) for vals in np.log10(phidf.iloc[:,6:].values.T)]
        pax.set_title(plabel,loc="left")
        pax.set_xlabel("iteration")
        pax.set_ylabel("$log_{10} \\phi$")
        pax.set_xlim(0,pst.control_data.noptmax+1)
        iiter = phidf.iteration.max()
        pes = []
        for i in range(iiter+1):
            fname = os.path.join(m_d,"freyberg.{0}.par.csv".format(i))
            if not os.path.exists(fname):
                break
            pe = pd.read_csv(fname,index_col=0)    
            pes.append(pe)
        for ireal,real in enumerate(pes[-1].index):
            xvals  = [pe.loc[real,"hk1"] for pe in pes]
            yvals  = [pe.loc[real,"rch0"] for pe in pes]
            if ireal == 0:
                ax.plot(xvals,yvals,marker=".",c="k",lw=0.4,alpha=0.2,label="realization trajectory")
            else:
                ax.plot(xvals,yvals,marker=".",c="k",lw=0.4,alpha=0.2)

        xvals  = [pe.loc[:,"hk1"].values.mean() for pe in pes]
        yvals  = [pe.loc[:,"rch0"].values.mean() for pe in pes]
        ax.plot(xvals,yvals,marker="^",c="k",lw=1.5,dashes=(1,1),zorder=10,label="mean trajectory")
        ax.set_xlabel("hydraulic conductivity")
        ax.set_ylabel("recharge")
        xvals = pes[-1].loc[:,"hk1"].values
        yvals = pes[-1].loc[:,"rch0"].values
        ax.scatter(xvals,yvals,marker=".",c="b",alpha=0.5,zorder=10,label="posterior")
        if im_d == 0:
            ax.legend(loc="upper left")
        
    plt.tight_layout()
    plt.savefig("mean_iter_compare.pdf")
    print(m_ds)

def plot_response_surface(parnames=['hk1','rch0'], pstfile='freyberg.pst', WORKING_DIR='freyberg_mf6',
                          nanthresh=None,alpha=0.5, label=True, maxresp=None,
                          figsize=(5,5),levels=None, cmap="nipy_spectral",ax=None):
    NUM_STEPS_RESPSURF = 40
    p1,p2 = parnames
    df_in = pd.read_csv(os.path.join(WORKING_DIR, "sweep_in.csv"))
    df_out = pd.read_csv(os.path.join(WORKING_DIR, "sweep_out.csv"))
    resp_surf = np.zeros((NUM_STEPS_RESPSURF, NUM_STEPS_RESPSURF))
    p1_values = df_in[p1].unique()
    p2_values = df_in[p2].unique()
    c = 0
    for i, v1 in enumerate(p1_values):
        for j, v2 in enumerate(p2_values):
            resp_surf[j, i] = df_out.loc[c, "phi"]
            c += 1
    if ax is None:
        fig = plt.figure(figsize=figsize)
        ax = plt.subplot(111)
    X, Y = np.meshgrid(p1_values, p2_values)
    if nanthresh is not None:
        resp_surf = np.ma.masked_where(resp_surf > nanthresh, resp_surf)
    if maxresp is None:
        maxresp = np.max(resp_surf)
    if levels is None:
        levels = np.array([0.001, 0.01, 0.02, 0.05, .1, .2, .5])*maxresp
    
    import matplotlib.colors as colors
    vmin=np.min(resp_surf)
    vmax=maxresp
    p = ax.pcolor(X, Y, resp_surf, alpha=alpha, cmap=cmap,# vmin=vmin, vmax=vmax,
                norm=colors.LogNorm(vmin=vmin, vmax=vmax))
    plt.colorbar(p,label="$log_{10} \\phi$")
    c = ax.contour(X, Y, resp_surf,
                   levels=levels,
                   colors='k', alpha=0.5)
    #plt.title('min $\\Phi$ = {0:.2f}'.format(np.nanmin(resp_surf)))
    #if label:
    plt.clabel(c)
    ax.set_xlim(p1_values.min(), p1_values.max())
    ax.set_ylim(p2_values.min(), p2_values.max())
    ax.set_xlabel(p1)
    ax.set_ylabel(p2)
    return ax, resp_surf



def tenpar_noise_invest():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_noise_invest")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    # if os.path.exists(test_d):
    #     shutil.rmtree(test_d)
    pst.parameter_data.loc[:,"partrans"] = "log"
    pst.parameter_data.loc[:,"pargp"] = pst.par_names

    obs = pst.observation_data
    # obs.loc[pst.obs_names[:4],"obgnme"] = "og1a"
    # obs.loc[pst.obs_names[:4],"weight"] = 10 + 3.*(np.random.random(4))
    # obs.loc[pst.obs_names[4:8],"obgnme"] = "og1b"
    # obs.loc[pst.obs_names[4:8],"weight"] = 5
    # obs.loc[pst.obs_names[8:12],"obgnme"] = "og3"
    # obs.loc[pst.obs_names[8:12],"weight"] = 1
    # obs.loc[pst.obs_names[12:],"obgnme"] = "og4"
    # obs.loc[pst.obs_names[12:],"weight"] = 0.00001
    # obs.loc[:,"standard_deviation"] = 0.1
    # #with open(os.path.join(template_d,"phi.csv"),'w') as f:
    # #    f.write("og1,0.333333\n")
    # #    f.write("og3,0.333333\n")
    # #    f.write("og4,0.333333\n")
    # gdict = {}
    # for g in pst.nnz_obs_groups:
    #     gdict[g] = obs.loc[obs.obgnme==g,"obsnme"].to_list()

    # df = pd.DataFrame(columns=["og1","og3","og4"],index=np.arange(12))
    # df.loc[:,:] = 0.33333
    # df.loc[np.arange(3),["og1"]] = 0.9
    # df.loc[np.arange(3),["og3"]] = 0.05
    # df.loc[np.arange(3),["og4"]] = 0.05

    # df.loc[np.arange(3,6),["og1"]] = 0.05
    # df.loc[np.arange(3,6),["og3"]] = 0.9
    # df.loc[np.arange(3,6),["og4"]] = 0.05

    # df.loc[np.arange(6,11),["og1"]] = 0.05
    # df.loc[np.arange(6,11),["og3"]] = 0.05
    # df.loc[np.arange(6,11),["og4"]] = 0.09

    # df.to_csv(os.path.join(template_d,"phi.csv"))

    print(pst.nnz_obs_names)
    noise_adds = np.linspace(-1.0,1.0,100)
    noise_arr = np.zeros((len(noise_adds),pst.nnz_obs))
    for j,val in enumerate(obs.loc[pst.nnz_obs_names,"obsval"]):
        noise_arr[:,j] = val + noise_adds


    print(noise_arr)
    df = pd.DataFrame(noise_arr,columns=pst.nnz_obs_names)
    df.to_csv(os.path.join(template_d,"noise.csv"))


    pst.pestpp_options["ies_no_noise"] = False
    pst.pestpp_options["ies_obs_en"] = "noise.csv"

    pst.pestpp_options["ies_num_reals"] = df.shape[0]
    pst.pestpp_options['ies_verbose_level'] = 4
    pst.pestpp_options["ies_bad_phi_sigma"] = -1.2
    #pst.pestpp_options["ies_multimodal_alpha"] = 0.25
    #pst.pestpp_options["ies_n_iter_mean"] = 3
    
    
    
    pst.control_data.noptmax = 12
    pst_name = "pest_adj.pst"
    pst.write(os.path.join(template_d,pst_name),version=2)
    
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)
    pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)


    noise = pd.read_csv(os.path.join(test_d,"pest_adj.obs+noise.csv"),index_col=0)
    meas = pd.read_csv(os.path.join(test_d,"pest_adj.phi.meas.csv"))
    actual = pd.read_csv(os.path.join(test_d,"pest_adj.phi.actual.csv"))
    meas.index = meas.iteration
    actual.index = actual.iteration

    obs_dfs = []
    for itr in meas.iteration:
        obs_dfs.append(pd.read_csv(os.path.join(test_d,"pest_adj.{0}.obs.csv".format(itr)),index_col=0))

    last_df = obs_dfs[-1]
    for i,df in enumerate(obs_dfs):
        obs_dfs[i] = df.loc[last_df.index,:]

    fig,axes = plt.subplots(1,3,figsize=(30,10))

    ax = axes[0]
    o1,o2 = pst.nnz_obs_names
    cmap = plt.get_cmap("jet")
    for ireal,real in enumerate(last_df.index):
        c = cmap(float(ireal)/float(last_df.shape[0]))
        
        ax.scatter(noise.loc[real,o1],noise.loc[real,o2],marker='^',s=30,c=c,zorder=10)
        v1 = [odf.loc[real,o1] for odf in obs_dfs]
        v2 = [odf.loc[real,o2] for odf in obs_dfs]
        ax.plot(v1,v2,marker="x",color=c,lw=0.1,alpha=0.25)
        ax.scatter(last_df.loc[real,o1],last_df.loc[real,o2],marker='o',s=30,c=c,zorder=10)
        ax.annotate("{0:3.3f}".format(meas.loc[:,real].values[-1]),
            (last_df.loc[real,o1],last_df.loc[real,o2]),xytext=(0,-4),textcoords="offset pixels",va="top",ha="center")

        ax.annotate("{0:3.3f}".format(actual.loc[:,real].values[-1]),
            (last_df.loc[real,o1],last_df.loc[real,o2]),xytext=(0,4),textcoords="offset pixels",va="bottom",ha="center")
    ax = axes[1]
    ax.hist(np.log10(meas.iloc[0,6:].values),facecolor="0.5",alpha=0.5)
    ax.hist(np.log10(meas.iloc[-1,6:].values),facecolor="b",alpha=0.5)
    
    ax = axes[2]
    ax.hist(np.log10(actual.iloc[0,6:].values),facecolor="0.5",alpha=0.5)
    ax.hist(np.log10(actual.iloc[-1,6:].values),facecolor="b",alpha=0.5)
    

    plt.tight_layout()
    plt.savefig("noise_compare.pdf")
    

    plt.close(fig)

def poly_n_iter_mean_invest(b_d="poly",use_ineq=False,n_iter_mean=3):
    port = 4343
    if os.path.exists(b_d):
        shutil.rmtree(b_d)
    os.makedirs(b_d)
    t_d = os.path.join(b_d,"template")
    if os.path.exists(t_d):
        shutil.rmtree(t_d)
    os.makedirs(t_d)
    pd.DataFrame({"parval1":1.0},index=["par"]).to_csv(os.path.join(t_d,"par.csv"))
    with open(os.path.join(t_d,"par.csv.tpl"),'w') as f:
        f.write("ptf ~\n")
        f.write("parnme,parval1\n")
        f.write("par,~ par   ~\n")

    with open(os.path.join(t_d,"forward_run.py"),'w') as f:
        f.write("import pandas as pd\n")
        f.write("pdf = pd.read_csv('par.csv')\n")
        f.write("pval = float(pdf.iloc[0,1])\n")
        f.write("sim = pval**4 + pval**3 - pval**2 + 1\n")
        f.write("with open('sim.csv','w') as f:\n")
        f.write("    f.write('obsnme,obsval\\n')\n")
        f.write("    f.write('sim,'+str(sim)+'\\n')\n")
    pyemu.os_utils.run("python forward_run.py",cwd=t_d)
    with open(os.path.join(t_d,"sim.csv.ins"),'w') as f:
        f.write("pif ~\n")
        f.write("l1\n")
        f.write("l1 ~,~ !sim!\n")

    pst = pyemu.Pst.from_io_files([os.path.join(t_d,"par.csv.tpl")],
                                  [os.path.join(t_d,"par.csv")],
                                  [os.path.join(t_d,"sim.csv.ins")],
                                  [os.path.join(t_d,"sim.csv")],
                                  pst_path=".")
    pst.model_command = "python forward_run.py"
    par = pst.parameter_data
    par.loc[:,"parval1"] = 1.0
    par.loc[:,"parlbnd"] = 0.0
    par.loc[:,"parubnd"] = 1.8
    par.loc[:,"partrans"] = "none"

    obs = pst.observation_data
    obs.loc[:,"obsval"] = -0.1
    if use_ineq:
        obs.loc[:,"obsval"] = 0.7
        obs.loc[:,"weight"] = 100.0
        obs.loc[:,"obgnme"] = "less_than"

    pst.control_data.noptmax = 0
    pst.control_data.nphinored = 1000
    #pst.pestpp_options["ies_update_by_reals"] = False
    pst.pestpp_options["ies_bad_phi_sigma"] = 1.75
    pst.write(os.path.join(t_d,"pest.pst"))
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=t_d)
    
    num_reals = 50
    num_workers = 50
    noptmax = 25
    np.random.seed(11233442)
    pe = pyemu.ParameterEnsemble.from_gaussian_draw(pst=pst,cov=pyemu.Cov.from_parameter_data(pst),num_reals=num_reals)
    pe.enforce()
    pe.to_csv(os.path.join(t_d,"narrow_prior.csv"))

    

    #pst.pestpp_options["ies_initial_lambda"] = 1000
    #pst.pestpp_options["ies_lambda_dec_fac"] = 1.0
    pst.pestpp_options["ies_update_by_reals"] = True
    #pst.pestpp_options["ies_use_mda"] = True
    
    pst.pestpp_options["ies_par_en"] = "narrow_prior.csv"
    pst.control_data.noptmax = noptmax
    pst.write(os.path.join(t_d,"pest.pst"))
    test1_d = os.path.join(b_d,"narrow_base")
    pyemu.os_utils.start_workers(t_d,exe_path,"pest.pst",
                                 num_workers=num_workers,
                                 master_dir=test1_d,worker_root=b_d,
                                 port=port)
    
    par = pst.parameter_data
    par.loc[:,"parval1"] = 0.2
    par.loc[:,"parlbnd"] = -2.0
    pe = pyemu.ParameterEnsemble.from_gaussian_draw(pst=pst,cov=pyemu.Cov.from_parameter_data(pst),num_reals=num_reals)
    pe.enforce()
    pe.to_csv(os.path.join(t_d,"wide_prior.csv"))

    pst.pestpp_options["ies_par_en"] = "wide_prior.csv"
    pst.write(os.path.join(t_d,"pest.pst"))
    test2_d = os.path.join(b_d,"wide_base")
    pyemu.os_utils.start_workers(t_d,exe_path,"pest.pst",num_workers=num_workers,
                                 master_dir=test2_d,worker_root=b_d,port=port)


    pst.pestpp_options["ies_par_en"] = "narrow_prior.csv"
    pst.pestpp_options["ies_n_iter_mean"] = n_iter_mean
    pst.write(os.path.join(t_d,"pest.pst"))
    test3_d = os.path.join(b_d,"narrow_nim")
    pyemu.os_utils.start_workers(t_d,exe_path,"pest.pst",num_workers=num_workers,
                                 master_dir=test3_d,worker_root=b_d,port=port)
    
    pst.pestpp_options["ies_multimodal_alpha"] = 0.99
    pst.write(os.path.join(t_d,"pest.pst"))
    test8_d = os.path.join(b_d,"narrow_nim_mm99")
    pyemu.os_utils.start_workers(t_d,exe_path,"pest.pst",num_workers=num_workers,
                                 master_dir=test8_d,worker_root=b_d,port=port)
    
    pst.pestpp_options["ies_multimodal_alpha"] = 0.99
    pst.pestpp_options["ies_n_iter_mean"] = 0
    pst.write(os.path.join(t_d,"pest.pst"))
    test4_d = os.path.join(b_d,"narrow_mm99")
    pyemu.os_utils.start_workers(t_d,exe_path,"pest.pst",num_workers=num_workers,
                                 master_dir=test4_d,worker_root=b_d,port=port)
    
    pst.pestpp_options["ies_par_en"] = "wide_prior.csv"
    pst.write(os.path.join(t_d,"pest.pst"))
    test5_d = os.path.join(b_d,"wide_mm99")
    pyemu.os_utils.start_workers(t_d,exe_path,"pest.pst",num_workers=num_workers,
                                 master_dir=test5_d,worker_root=b_d,port=port)
    
    pst.pestpp_options["ies_n_iter_mean"] = n_iter_mean
    pst.write(os.path.join(t_d,"pest.pst"))
    test6_d = os.path.join(b_d,"wide_nim_mm99")
    pyemu.os_utils.start_workers(t_d,exe_path,"pest.pst",num_workers=num_workers,
                                 master_dir=test6_d,worker_root=b_d,port=port)
    
    pst.pestpp_options["ies_par_en"] = "wide_prior.csv"
    pst.pestpp_options["ies_n_iter_mean"] = n_iter_mean
    pst.pestpp_options["ies_multimodal_alpha"] = 1.0
    pst.write(os.path.join(t_d,"pest.pst"))
    test7_d = os.path.join(b_d,"wide_nim")
    pyemu.os_utils.start_workers(t_d,exe_path,"pest.pst",num_workers=num_workers,
                                 master_dir=test7_d,worker_root=b_d,port=port)


def plot_poly(b_d="poly"):
    
    m_ds = [os.path.join(b_d,d) for d in os.listdir(b_d) if os.path.isdir(os.path.join(b_d,d)) and d not in ["template","plot"]]

    def plot_iter(pes,oes,colors,ax,xmin,xmax,ymin,ymax,ineq_level=None):
        x = np.linspace(xmin,xmax,300)

        y = x**4 + x**3 - x**2 + 1
        idx = np.where(y==y.min())
        xmin = x[idx]
        ax.plot(x,y,"k",lw=2.0,alpha=0.5,label="response surface")
        if ineq_level is None:
            ax.scatter(x[idx],y[idx],marker="*",s=70,c='r',zorder=10,label="optimum")
        for oe,pe,color in zip(oes,pes,colors):
            ax.scatter(pe.values,oe.values,marker=".",s=40,c=color,label="realization")
        if ineq_level is not None:
            ineq_idxs = np.where(y<=ineq_level)
            yineq = y[ineq_idxs]
            xineq = x[ineq_idxs]
            
            ineq_level = np.zeros_like(xineq) + ineq_level
            #print(xineq.shape,yineq.shape,ineq_level.shape)
            ax.fill_between(xineq,yineq,ineq_level,facecolor="r",alpha=0.75,label="ineq satisfied")
        ax.set_xlim(x.min(),x.max())
        ax.set_ylim(ymin,ymax)
        ax.legend(loc="upper left")
        ax.set_ylabel("objective function")
        ax.set_xlabel("parameter")
        ax.grid()
        
    results = {}
    m_ds.sort()
    reorder_m_ds = []
    for m_d in m_ds:
        if "narrow_" in os.path.split(m_d)[-1]:
            reorder_m_ds.append(m_d)
    i = 1
    for m_d in m_ds:
        if "wide_" in os.path.split(m_d)[-1]:
            reorder_m_ds.insert(i,m_d)
            i += 2
    #print(m_ds)
    m_ds = reorder_m_ds
    #print(m_ds)
    omin,omax = 1e30,-1e30
    for m_d in m_ds:
        oes,pes = [],[]
        phidf = pd.read_csv(os.path.join(m_d,"pest.phi.actual.csv"))
        pst = pyemu.Pst(os.path.join(m_d,"pest.pst"))
        for i in range(phidf.iteration.max()+1):
            oe = pd.read_csv(os.path.join(m_d,"pest.{0}.obs.csv".format(i)),index_col=0)
            omin = min(oe.values.min(),omin)
            omax = max(oe.values.max(),omax)
            oes.append(oe)
            pes.append(pd.read_csv(os.path.join(m_d,"pest.{0}.par.csv".format(i)),index_col=0))
           
        results[os.path.split(m_d)[-1]] = [pes,oes,phidf]
    
    par = pst.parameter_data
    pmin = par.loc["par","parlbnd"]
    pmax = par.loc["par","parubnd"]
    omin,omax = -0.5,14
    pmin,pmax = -2,2
    plt_d = os.path.join(b_d,"plot")
    if os.path.exists(plt_d):
        shutil.rmtree(plt_d)
    os.makedirs(plt_d)

    ineq_level = None
    obs = pst.observation_data
    if obs.obgnme.iloc[0].startswith("less"):
        ineq_level = obs.obsval.iloc[0]
    def get_tag(_m_d):
        tag = ""
        if "nim" in _m_d:
            tag += "cov re-inflation, "
        if "mm" in _m_d:
            tag += "realization loc"
        return tag
    m_ds = [os.path.split(m_d)[-1] for m_d in m_ds]
    fig,axes = plt.subplots(int(len(m_ds)/2),2,figsize=(6,8))
    axes = axes.flatten()
    mx = -1e30
    for m_d,ax in zip(m_ds,axes):
        phidf = results[m_d][2]
        vals = phidf.iloc[:,6:].values
        navals = vals.copy()
        navals[navals==0] = np.nan
        vals[vals==0] = np.nanmin(navals)
        vals = np.log10(vals)
        itr = phidf.iteration.values
        #print(vals)
        [ax.plot(itr,vals[:,i],"0.5",alpha=0.5,lw=0.5) for i in range(vals.shape[1])]
        tag = get_tag(m_d)
        label = "{1} prior ensemble\n{2}".format(i,m_d.split('_')[0],tag)
        ax.set_title(label,loc="left")
        mx = max(ax.get_ylim()[1],mx)
    for ax in axes:
        ax.set_ylim(0,mx)
        ax.set_xlabel("iteration")
        ax.set_ylabel("$log_{10} \\phi$")
    plt.tight_layout()
    plt.savefig(os.path.join(plt_d,"phi.pdf"))
    plt.close(fig)

    iplt = 0
    for i in range(pst.control_data.noptmax):
        fig,axes = plt.subplots(int(len(m_ds)/2),2,figsize=(6,8))
        axes = axes.flatten()
        for m_d,ax in zip(m_ds,axes):
            #print(i,m_d)
            try:
                pe,oe = results[m_d][0][i],results[m_d][1][i]
            except Exception as e:
                pe = results[m_d][0][results[m_d][2].iteration.max()]
                oe = results[m_d][1][results[m_d][2].iteration.max()]
                
            #    shutil.copy2(os.path.join(plt_d,"fig_{0:03d}.png".format(i-1)),
            #        os.path.join(plt_d,"fig_{0:03d}.png".format(i)))
            #else:
                pass
            plot_iter([pe],[oe],["b"],ax,pmin,pmax,omin,omax,ineq_level=ineq_level)
            tag = get_tag(m_d)
            label = "iteration {0}, {1} prior ensemble\n{2}".format(i,m_d.split('_')[0],tag)
            ax.set_title(label,loc="left")
            # if ineq_level is not None:
            #     xlim = ax.get_xlim()
            #     ax.plot(xlim,[ineq_level,ineq_level],"r--",label="less than")
            #     ax.legend(loc="upper left")
        plt.tight_layout()
        plt.savefig(os.path.join(plt_d,"fig_{0:03d}.png".format(iplt)),dpi=500)
        iplt += 1
        if i == 0:
            for ii in range(5):
                plt.savefig(os.path.join(plt_d,"fig_{0:03d}.png".format(iplt)),dpi=500)
                iplt += 1
        plt.close(fig)
    fps = 1

    pyemu.os_utils.run("ffmpeg -y -i fig_{0:03d}.png -vf palettegen=256 palette.png".format(i),cwd=plt_d)
    pyemu.os_utils.run("ffmpeg -r {0} -y -s 1920X1080 -i fig_%03d.png -i palette.png -filter_complex \"scale=720:-1:flags=lanczos[x];[x][1:v]paletteuse\" -final_delay 150 logo.gif".format(fps),
            cwd=plt_d)


def hosaki_invest(b_d="hosaki",use_ineq=False,n_iter_mean=3,bad_phi_sigma=None):
    port = 4343
    #if os.path.exists(b_d):
    #    shutil.rmtree(b_d)
    #os.makedirs(b_d)
    if not os.path.exists(b_d):
        os.makedirs(b_d)
    t_d = os.path.join(b_d,"template")
    if os.path.exists(t_d):
        shutil.rmtree(t_d)
    os.makedirs(t_d)
    pd.DataFrame({"parval1":[4,2]},index=["par1","par2"]).to_csv(os.path.join(t_d,"par.csv"))
    with open(os.path.join(t_d,"par.csv.tpl"),'w') as f:
        f.write("ptf ~\n")
        f.write("parnme,parval1\n")
        f.write("par1,~   par1   ~\n")
        f.write("par2,~   par2   ~\n")

    with open(os.path.join(t_d,"forward_run.py"),'w') as f:
        f.write("import pandas as pd\n")
        f.write("import numpy as np\n")
        f.write("pdf = pd.read_csv('par.csv')\n")
        f.write("pval1 = float(pdf.iloc[0,1])\n")
        f.write("pval2 = float(pdf.iloc[1,1])\n")
        f.write("term1 = (pval2**2)*np.e**(-pval2)\n")
        f.write("term2 = 1. - (8.*(pval1)) + (7.*(pval1**2))\n")
        f.write("term3 = (-(7./3.)*(pval1**3)) + (0.25*(pval1**4))\n")
        f.write("sim = (term2 + term3) * term1\n")
        f.write("with open('sim.csv','w') as f:\n")
        f.write("    f.write('obsnme,obsval\\n')\n")
        f.write("    f.write('sim,'+str(sim)+'\\n')\n")
    pyemu.os_utils.run("python forward_run.py",cwd=t_d)
    with open(os.path.join(t_d,"sim.csv.ins"),'w') as f:
        f.write("pif ~\n")
        f.write("l1\n")
        f.write("l1 ~,~ !sim!\n")

    pst = pyemu.Pst.from_io_files([os.path.join(t_d,"par.csv.tpl")],
                                  [os.path.join(t_d,"par.csv")],
                                  [os.path.join(t_d,"sim.csv.ins")],
                                  [os.path.join(t_d,"sim.csv")],
                                  pst_path=".")
    pst.model_command = "python forward_run.py"
    par = pst.parameter_data
    par.loc[:,"parval1"] = 1.0
    par.loc[:,"parlbnd"] = 0.0
    par.loc[:,"parubnd"] = 5.0
    par.loc[:,"partrans"] = "none"

    obs = pst.observation_data
    obs.loc[:,"obsval"] = -2.345811576101292
    obs.loc[:,"weight"] = 100
    
    if use_ineq:
        obs.loc[:,"obsval"] = -1.5
        obs.loc[:,"weight"] = 100.0
        obs.loc[:,"obgnme"] = "less_than"

    pst.control_data.noptmax = 0
    pst.control_data.nphinored = 1000
    #pst.pestpp_options["ies_update_by_reals"] = False
    if bad_phi_sigma is not None:
        pst.pestpp_options["ies_bad_phi_sigma"] = 1.75
    pst.write(os.path.join(t_d,"pest.pst"))
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=t_d)
    
    par.loc[:,"parval1"] = [4,2]
    pst.write(os.path.join(t_d,"pest.pst"))
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=t_d)
    pst = pyemu.Pst(os.path.join(t_d,"pest.pst"))
    print(pst.phi)
    assert pst.phi < 1e-10
   
    pvals = []
    for p1 in np.linspace(0,5,100):
        for p2 in np.linspace(0,5,100):
            pvals.append([p1,p2])
    pvals = pd.DataFrame(pvals,columns=["par1","par2"])
    pvals.to_csv(os.path.join(t_d,"sweep_in.csv"))
    pst.pestpp_options["ies_par_en"] = "sweep_in.csv"
    pst.control_data.noptmax = -1
    sweep_d = os.path.join(b_d,"sweep")
    pst.pestpp_options["ies_include_base"] = False

    pst.write(os.path.join(t_d,"pest.pst"))
    
    if not os.path.exists(sweep_d):
        num_workers = 200

        pyemu.os_utils.start_workers(t_d,exe_path,"pest.pst",
                                     num_workers=num_workers,
                                     master_dir=sweep_d,worker_root=b_d,
                                     port=port)

    par = pst.parameter_data
    par.loc["par1",["parlbnd","parubnd"]] = [0,2]
    par.loc["par2",["parlbnd","parubnd"]] = [2,5]
    par.loc[:,"parval1"] = [1.,3.5]


    num_reals = 50
    num_workers = 50
    noptmax = 25
    np.random.seed(11233442)
    pe = pyemu.ParameterEnsemble.from_gaussian_draw(pst=pst,cov=pyemu.Cov.from_parameter_data(pst),num_reals=num_reals)
    pe.enforce()
    pe.to_csv(os.path.join(t_d,"narrow_prior.csv"))

    par = pst.parameter_data
    par.loc["par1",["parlbnd","parubnd"]] = [0,5]
    par.loc["par2",["parlbnd","parubnd"]] = [0,5]
    par.loc[:,"parval1"] = [2.5,2.5]

    #pst.pestpp_options["ies_initial_lambda"] = 1000
    #pst.pestpp_options["ies_lambda_dec_fac"] = 1.0
    pst.pestpp_options["ies_update_by_reals"] = False
    #pst.pestpp_options["ies_use_mda"] = True
    
    pst.pestpp_options["ies_par_en"] = "narrow_prior.csv"

    pst.control_data.noptmax = noptmax
    pst.write(os.path.join(t_d,"pest.pst"))
    test1_d = os.path.join(b_d,"narrow_base")
    pyemu.os_utils.start_workers(t_d,exe_path,"pest.pst",
                                 num_workers=num_workers,
                                 master_dir=test1_d,worker_root=b_d,
                                 port=port)
    
    
    pe = pyemu.ParameterEnsemble.from_gaussian_draw(pst=pst,cov=pyemu.Cov.from_parameter_data(pst),num_reals=num_reals)
    pe.enforce()
    pe.to_csv(os.path.join(t_d,"wide_prior.csv"))

    pst.pestpp_options["ies_par_en"] = "wide_prior.csv"
    pst.write(os.path.join(t_d,"pest.pst"))
    test2_d = os.path.join(b_d,"wide_base")
    pyemu.os_utils.start_workers(t_d,exe_path,"pest.pst",num_workers=num_workers,
                                 master_dir=test2_d,worker_root=b_d,port=port)


    pst.pestpp_options["ies_par_en"] = "narrow_prior.csv"
    pst.pestpp_options["ies_n_iter_mean"] = n_iter_mean
    pst.write(os.path.join(t_d,"pest.pst"))
    test3_d = os.path.join(b_d,"narrow_nim")
    pyemu.os_utils.start_workers(t_d,exe_path,"pest.pst",num_workers=num_workers,
                                 master_dir=test3_d,worker_root=b_d,port=port)
    
    pst.pestpp_options["ies_multimodal_alpha"] = 0.99
    pst.write(os.path.join(t_d,"pest.pst"))
    test8_d = os.path.join(b_d,"narrow_nim_mm99")
    pyemu.os_utils.start_workers(t_d,exe_path,"pest.pst",num_workers=num_workers,
                                 master_dir=test8_d,worker_root=b_d,port=port)
    
    pst.pestpp_options["ies_multimodal_alpha"] = 0.99
    pst.pestpp_options["ies_n_iter_mean"] = 0
    pst.write(os.path.join(t_d,"pest.pst"))
    test4_d = os.path.join(b_d,"narrow_mm99")
    pyemu.os_utils.start_workers(t_d,exe_path,"pest.pst",num_workers=num_workers,
                                 master_dir=test4_d,worker_root=b_d,port=port)
    
    pst.pestpp_options["ies_par_en"] = "wide_prior.csv"
    pst.write(os.path.join(t_d,"pest.pst"))
    test5_d = os.path.join(b_d,"wide_mm99")
    pyemu.os_utils.start_workers(t_d,exe_path,"pest.pst",num_workers=num_workers,
                                 master_dir=test5_d,worker_root=b_d,port=port)
    
    pst.pestpp_options["ies_n_iter_mean"] = n_iter_mean
    pst.write(os.path.join(t_d,"pest.pst"))
    test6_d = os.path.join(b_d,"wide_nim_mm99")
    pyemu.os_utils.start_workers(t_d,exe_path,"pest.pst",num_workers=num_workers,
                                 master_dir=test6_d,worker_root=b_d,port=port)
    
    pst.pestpp_options["ies_par_en"] = "wide_prior.csv"
    pst.pestpp_options["ies_n_iter_mean"] = n_iter_mean
    pst.pestpp_options["ies_multimodal_alpha"] = 1.0
    pst.write(os.path.join(t_d,"pest.pst"))
    test7_d = os.path.join(b_d,"wide_nim")
    pyemu.os_utils.start_workers(t_d,exe_path,"pest.pst",num_workers=num_workers,
                                 master_dir=test7_d,worker_root=b_d,port=port)


def plot_hosaki(b_d="hosaki",steps=100):
    sweep_d = os.path.join(b_d,"sweep")
    assert os.path.exists(sweep_d)
    sweep_oe = pd.read_csv(os.path.join(sweep_d,"pest.0.obs.csv"),index_col=0)
    sweep_pe = pd.read_csv(os.path.join(sweep_d,"pest.0.par.csv"),index_col=0)
    
    sweep_x = sweep_pe.loc[:,"par1"].values.reshape(steps,steps)
    sweep_y = sweep_pe.loc[:,"par2"].values.reshape(steps,steps)
    sweep_z = sweep_oe.loc[:,"sim"].values.reshape(steps,steps)

    m_ds = [os.path.join(b_d,d) for d in os.listdir(b_d) if os.path.isdir(os.path.join(b_d,d)) and "narrow" in d]
    results = {}
    narrow_m_ds = []
    for m_d in m_ds:
        phidf = pd.read_csv(os.path.join(m_d,"pest.phi.actual.csv"))
        pes = []
        for i in range(phidf.iteration.max()+1):
            pe = pd.read_csv(os.path.join(m_d,"pest.{0}.par.csv".format(i)),index_col=0)
            pes.append(pe)
        results[m_d] = [pes,phidf]
        narrow_m_ds.append(m_d)
        m_d = m_d.replace("narrow","wide")
        print(m_d)
        assert os.path.exists(m_d)
        phidf = pd.read_csv(os.path.join(m_d,"pest.phi.actual.csv"))
        pes = []
        for i in range(phidf.iteration.max()):
            pe = pd.read_csv(os.path.join(m_d,"pest.{0}.par.csv".format(i)),index_col=0)
            pes.append(pe)
        results[m_d] = [pes,phidf]

    narrow_m_ds.sort()

    for m_d in narrow_m_ds:
        plt_d = os.path.join("plot",b_d,os.path.split(m_d)[-1])
        if os.path.exists(plt_d):
            shutil.rmtree(plt_d)
        os.makedirs(plt_d)

        npes,nphidf = results[m_d]
        wpes,wphidf = results[m_d.replace("narrow","wide")]
        itrs = max(nphidf.iteration.max(),wphidf.iteration.max())
        iplt = 0
        for i in range(itrs+1):
            tag = os.path.split(m_d)[-1].split("_")[0]
            if "nim" in m_d:
                tag += ", re-inflation"
            if "mm" in m_d:
                tag += ", realization local"
            tag += "\n iteration {0}".format(i)
            fig,axes = plt.subplots(1,2,figsize=(9,4))
            cb = axes[0].pcolormesh(sweep_x,sweep_y,sweep_z,alpha=0.5,cmap="magma")
            axes[0].contour(sweep_x,sweep_y,sweep_z,levels=[-2,-1],colors='k',linewidths=0.25,linestyles="solid")
            plt.colorbar(cb,ax=axes[0],label="objective function")
            if i >= len(npes):
                pe = npes[-1]
            else:
                pe = npes[i]
            axes[0].scatter(pe.par1.values,pe.par2.values,marker=".",s=10,c="w")
            axes[0].set_title(tag,loc="left")
            cb = axes[1].pcolormesh(sweep_x,sweep_y,sweep_z,alpha=0.5,cmap="magma")
            plt.colorbar(cb,ax=axes[1],label="objective function")
            if i >= len(wpes):
                pe = wpes[-1]
            else:
                pe = wpes[i]
            axes[1].contour(sweep_x,sweep_y,sweep_z,levels=[-2,-1],colors='k',linewidths=0.25,linestyles="solid")   
            axes[1].scatter(pe.par1.values,pe.par2.values,marker=".",s=10,c="w")
            axes[1].set_title(tag.replace("narrow","wide"),loc="left")
            for ax in axes:
                ax.set_yticks([])
                ax.set_xticks([])
                ax.set_aspect("equal")
            
            plt.tight_layout()
            if i == 0:
                for _ in range(4):
                    plt.savefig(os.path.join(plt_d,"fig_{0:03d}.png".format(iplt)),dpi=500)
                    iplt += 1
            plt.savefig(os.path.join(plt_d,"fig_{0:03d}.png".format(iplt)),dpi=500)
            iplt += 1
            plt.close(fig)
        fps = 2
        pyemu.os_utils.run("ffmpeg -y -i fig_{0:03d}.png -vf palettegen=256 palette.png".format(i),cwd=plt_d)
        pyemu.os_utils.run("ffmpeg -r {0} -y -s 1920X1080 -i fig_%03d.png -i palette.png -filter_complex \"scale=720:-1:flags=lanczos[x];[x][1:v]paletteuse\" -final_delay 150 logo.gif".format(fps),
            cwd=plt_d)




def tenpar_fixed_restart_test():

    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_restart_fixed")
    template_d = scratch_template(os.path.join(model_d, "test_template"))
    
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    pst_name = "pest.pst"
    pst = pyemu.Pst(os.path.join(template_d,pst_name))
    pst.pestpp_options["ies_n_iter_mean"] = [-1,-3,5,999]
    #pst.pestpp_options["ies_reinflate_factor"] = [1.0,0.9,0.8,0.7]
    
    pst.pestpp_options["ies_initial_lambda"] = -100
    pst.control_data.noptmax = 21 # hard coded to test results below
    pst.pestpp_options["ies_num_reals"] = 50
    pst.pestpp_options["ies_debug_fail_remainder"] = True
    #pst.pestpp_options["ies_debug_fail_subset"] = True
    pst.pestpp_options["ies_no_noise"] = False

    par = pst.parameter_data
    par.loc[pst.par_names[0],"partrans"] = "fixed"

    onames = pst.obs_names
    obs = pst.observation_data
    obs.loc[:,"weight"] = 1.0
    
    obs.loc[onames[:3],"obgnme"] = "less_than"
    obs.loc[onames[:3],"obsval"] = obs.loc[onames[:3],"obsval"] + 0.1
    obs.loc[onames[3:5],"obgnme"] = "first_group"
    obs.loc[onames[5:10],"obgnme"] = "second_group"
    obs.loc[onames[10:],"obgnme"] = "greater_than"
    obs.loc[onames[10:],"obsval"] = obs.loc[onames[10:],"obsval"] 
    
    facs = {"tag":["less_than","first_group","second_group","greater_than"], "prop":[0.2,0.2,0.1,0.5]}

    df = pd.DataFrame(data=facs)
    df.to_csv(os.path.join(test_d,"phi.csv"),index=False,header=False)
    pst.pestpp_options["ies_phi_factor_file"] = "phi.csv"
    #pst.pestpp_options["debug_parse_only"] = True
    pst.pestpp_options["ies_verbose_level"] = 2
    #pst.pestpp_options["ies_include_base"] = False
    pst.control_data.noptmax = 1
    
    pst.write(os.path.join(test_d,pst_name),version=2)
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=test_d)

    #shutil.copy2(os.path.join(test_d,"pest.1.par.csv"),os.path.join(test_d,"pest.1.par.csv"))
    #pst.pestpp_options["ies_restart_par_en"] = "pest.1.par.csv"
    #shutil.copy2(os.path.join(test_d,"pest.0.par.csv"),os.path.join(test_d,"pest.0.par.csv"))
    pst.pestpp_options["ies_par_en"] = "pest.1.par.csv"
    #shutil.copy2(os.path.join(test_d,"pest.1.obs.csv"),os.path.join(test_d,"pest.1.obs.csv"))
    #pst.pestpp_options["ies_restart_obs_en"] = "pest.1.obs.csv"
    #shutil.copy2(os.path.join(test_d,"pest.obs+noise.csv"),os.path.join(test_d,"pest.obs+noise.csv"))
    #pst.pestpp_options["ies_obs_en"] = "pest.obs+noise.csv"

    pst.parameter_data.loc[pst.adj_par_names[0],"partrans"] = "fixed"
    
    pst.control_data.noptmax = 1
    pst.write(os.path.join(test_d,"pest1.pst"),version=2)
    pyemu.os_utils.run("{0} pest1.pst".format(exe_path),cwd=test_d)

    oetest1 = pd.read_csv(os.path.join(test_d,"pest.1.obs.csv"),index_col=0)
    oetest1.index = [str(i) for i in oetest1.index]
    oetest2 = pd.read_csv(os.path.join(test_d,"pest1.0.obs.csv"),index_col=0)
    oetest2.index = [str(i) for i in oetest2.index]
    #print(oetest1)
    #print(oetest2)
    diff = np.abs((oetest1 - oetest2).dropna().values)
    #print(diff)
    assert diff.sum() < 1e-6

    it0_base_par = pyemu.pst_utils.read_parfile(os.path.join(test_d,"pest1.0.base.par"))
    pe = pd.read_csv(os.path.join(test_d,"pest.1.par.csv"),index_col=0)
    
    print(pe.loc["base",:])
    diff = (it0_base_par["parval1"] - pe.loc["base",:])
    print(diff)
    assert np.abs(diff.values).max() < 1e-6

    it1_base_par = pyemu.pst_utils.read_parfile(os.path.join(test_d,"pest1.1.base.par"))
    fpars = par.loc[par.partrans=="fixed","parnme"].values
    diff = (it1_base_par.loc[fpars,"parval1"] - pe.loc["base",fpars])
    print(diff)
    assert np.abs(diff.values).max() < 1e-6

    #oe = pd.read_csv(os.path.join(test_d,"restart_obs.csv"),index_col=0)
    oe = pd.read_csv(os.path.join(test_d,"pest1.1.obs.csv"),index_col=0)
    oe.index = [str(i) for i in oe.index]
    r48_ovals = oe.loc["46",pst.obs_names]

    pst.control_data.noptmax = -2
    pst.pestpp_options.pop("ies_restart_obs_en",None)
    pst.pestpp_options.pop("ies_restart_par_en",None)
    pst.pestpp_options.pop("ies_obs_en",None)
    pst.pestpp_options["ies_par_en"] = "pest1.1.par.csv"
    pst.pestpp_options["ies_run_realname"] = "46"
    pst.write(os.path.join(test_d,"pest2.pst"),version=2)
    pyemu.os_utils.run("{0} pest2.pst".format(exe_path),cwd=test_d)
    pst.set_res(os.path.join(test_d,"pest2.46.rei"))

    d1 = r48_ovals - pst.res.modelled.loc[pst.obs_names]
    print(d1)
    assert np.abs(d1.values).sum() < 1.e-7


    

def tenpar_consistency_test():

    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_consist1")
    template_d = scratch_template(os.path.join(model_d, "test_template"))
    
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    pst_name = "pest.pst"
    pst = pyemu.Pst(os.path.join(template_d,pst_name))
    #pst.pestpp_options["ies_n_iter_mean"] = [-1,-3,5,999]
    #pst.pestpp_options["ies_reinflate_factor"] = [1.0,0.9,0.8,0.7]
    pst.pestpp_options = {}
    pst.pestpp_options["ies_initial_lambda"] = -100
    pst.control_data.noptmax = 6 # hard coded to test results below
    pst.pestpp_options["ies_num_reals"] = 50
    pst.pestpp_options["ies_debug_fail_remainder"] = True
    pst.pestpp_options["ies_debug_fail_subset"] = True
    pst.pestpp_options["ies_no_noise"] = False
    pst.pestpp_options["save_binary"] = True
    pst.pestpp_options["ies_save_lambda_en"] = True
    pst.pestpp_options["overdue_giveup_fac"] = 10000

    par = pst.parameter_data
    par.loc[pst.par_names[0],"partrans"] = "fixed"

    onames = pst.obs_names
    obs = pst.observation_data
    obs.loc[:,"weight"] = 1.0
    
    obs.loc[onames[:3],"obgnme"] = "less_than"
    obs.loc[onames[:3],"obsval"] = obs.loc[onames[:3],"obsval"] + 0.1
    obs.loc[onames[3:5],"obgnme"] = "first_group"
    obs.loc[onames[5:10],"obgnme"] = "second_group"
    obs.loc[onames[10:],"obgnme"] = "greater_than"
    obs.loc[onames[10:],"obsval"] = obs.loc[onames[10:],"obsval"] 
    
    facs = {"tag":["less_than","first_group","second_group","greater_than"], "prop":[0.2,0.2,0.1,0.5]}

    df = pd.DataFrame(data=facs)
    df.to_csv(os.path.join(test_d,"phi.csv"),index=False,header=False)
    #pst.pestpp_options["ies_phi_factor_file"] = "phi.csv"
    #pst.pestpp_options["debug_parse_only"] = True
    pst.pestpp_options["ies_verbose_level"] = 2
    pst.control_data.noptmax = 6
    
    pst.write(os.path.join(test_d,pst_name),version=2)
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=test_d)

    new_test_d = os.path.join(model_d, "template_consist2")
    if os.path.exists(new_test_d):
        shutil.rmtree(new_test_d)
    shutil.copytree(test_d,new_test_d)
    m_d = new_test_d.replace("template","master")
    #pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=new_test_d)
    pyemu.os_utils.start_workers(new_test_d,exe_path,"pest.pst",worker_root=model_d,num_workers=10,
        master_dir=m_d)
    new_test_d = m_d

    jcb_files = [f for f in os.listdir(test_d) if f.endswith(".jcb")]

    for jcb_file in jcb_files:
        m1 = pyemu.Matrix.from_binary(os.path.join(test_d,jcb_file)).to_dataframe()
        m2 = pyemu.Matrix.from_binary(os.path.join(new_test_d,jcb_file)).to_dataframe()
        m1.loc[:,:] = np.abs(m1.values)
        m2.loc[:,:] = np.abs(m2.values)
        
        diff = m1 - m2
        print(diff.values.sum())
        assert diff.values.sum() == 0.0

def tenpar_uniformdist_invest():

    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_unidist")
    template_d = scratch_template(os.path.join(model_d, "test_template"))
    
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    pst_name = "pest.pst"
    pst = pyemu.Pst(os.path.join(template_d,pst_name))
    #pst.pestpp_options["ies_n_iter_mean"] = [-1,-3,5,999]
    #pst.pestpp_options["ies_reinflate_factor"] = [1.0,0.9,0.8,0.7]
        
    #pst.pestpp_options["ies_initial_lambda"] = -100
    pst.pestpp_options["ies_num_reals"] = 200
    pst.pestpp_options["ies_bad_phi_sigma"] = 1.5
    pst.pestpp_options["ies_use_approx"] = False
    
    
    par = pst.parameter_data
    par.loc[:,"partrans"] = "none"
    
    draws = []
    for lb,ub in zip(par.parlbnd,par.parubnd):
        vals = np.random.uniform(lb,ub,pst.pestpp_options["ies_num_reals"])
        draws.append(vals)
    pe = pd.DataFrame(data=draws,index=par.parnme.values).T
    pe.to_csv(os.path.join(test_d,"uni_prior.csv"))
    pst.pestpp_options["ies_par_en"] = "uni_prior.csv"

    onames = pst.obs_names
    obs = pst.observation_data
    std = 0.25
    obs.loc[:,"weight"] = 1.0/std
    draws = np.random.normal(0.0,std,pst.pestpp_options["ies_num_reals"])
    vals = pst.observation_data.loc[pst.nnz_obs_names,"obsval"].values
    obsnoise = np.array([vals for _ in range(pst.pestpp_options["ies_num_reals"])])
    for i, d in enumerate(draws):
        obsnoise[i,:] += d
    noise = pd.DataFrame(obsnoise,columns=pst.nnz_obs_names)
    noise.to_csv(os.path.join(test_d,"noise.csv"))
    pst.pestpp_options["ies_obs_en"] = "noise.csv"
    

    pst.pestpp_options["ies_verbose_level"] = 2
    pst.control_data.noptmax = 20
    
    pst.write(os.path.join(test_d,pst_name),version=2)
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=test_d)

    test_d2 = test_d +"_reinflatemm"
    if os.path.exists(test_d2):
        shutil.rmtree(test_d2)
    shutil.copytree(test_d,test_d2)

    pst.pestpp_options["ies_n_iter_reinflate"] = [-2,-2,-2,-2,999]
    pst.pestpp_options["ies_multimodal_alpha"] = 0.99
    pst.write(os.path.join(test_d2,pst_name),version=2)
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=test_d2)



def temp_plot():
    from matplotlib.backends.backend_pdf import PdfPages
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_unidist")
    test_d2 = test_d +"_reinflatemm"
    test_d3 = test_d +"_mda"


    m_ds = [test_d,test_d2]
    phidfs = []
    pardfs = []
    for m_d in m_ds:
        phidf = pd.read_csv(os.path.join(m_d,"pest.phi.actual.csv"))
        phidfs.append(phidf)
        pardf = pd.read_csv(os.path.join(m_d,"pest.{0}.par.csv".format(phidf.iteration.max())),index_col=0)
        pardfs.append(pardf)

    with PdfPages("compare.pdf") as pdf:
        fig,axes = plt.subplots(3,1,figsize=(8,8))
        for ax,m_d,phidf,color in zip(axes,m_ds,phidfs,["m","c","g"]):
            vals = np.log10(phidf.iloc[:,6:].values)
            itrs = phidf.iteration.values
            print(vals.shape)
            [ax.plot(itrs,vals[:,i],lw=0.05,color=color) for i in range(vals.shape[1])]
            ax.plot(itrs,vals[:,-1],lw=0.1,color=color,label=m_d)
        #ax.legend(loc="upper right")
            ax.set_title("phi "+m_d,loc="left")
        ymax = 0
        for ax in axes:
            ymax = max(ymax,ax.get_ylim()[1])
        for ax in axes:
            ax.set_ylim(0,ymax)
        plt.tight_layout()
        pdf.savefig()
        plt.close(fig)

        fig,ax = plt.subplots(1,1,figsize=(10,6))
        for m_d,phidf,color in zip(m_ds,phidfs,["m","c","g"]):
            vals = np.log10(phidf.iloc[-1,6:].values)
            ax.hist(vals,bins=30,alpha=0.3,facecolor=color,label=m_d)
        ax.legend(loc="upper right")
        ax.set_title("posterior phi")
        plt.tight_layout()
        pdf.savefig()
        plt.close(fig)

        pnames = pardf.columns.values
        for pname in pnames:
            fig,ax = plt.subplots(1,1,figsize=(8,8))
            for m_d,pardf,color in zip(m_ds,pardfs,["m","c","g"]):
                ax.hist(pardf.loc[:,pname].values,alpha=0.3,bins=30,facecolor=color,label=m_d)
            ax.set_title(pname,loc="left")
            ax.legend(loc="upper right")
            plt.tight_layout()
            pdf.savefig()
            plt.close(fig)



def freyberg_mean_invest():
    import flopy
    model_d = "ies_freyberg"
    
    template_d = scratch_template(os.path.join(model_d, "template"))
    # print("loading pst")
    pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))
    pst.pestpp_options = {"ies_num_reals": 30}
    
    pst.control_data.noptmax = 3
    pst.observation_data.loc[:,"weight"] = 1.0
    pst.write(os.path.join(template_d, "pest.pst"))

    test_d = os.path.join(model_d, "master_mean_small")
    if os.path.exists(test_d):
       shutil.rmtree(test_d)
    pyemu.os_utils.start_workers(template_d, exe_path, "pest.pst", num_workers=10, master_dir=test_d,
                                worker_root=model_d, port=port)

    pst.pestpp_options["ies_num_reals"] = 300
    pst.write(os.path.join(template_d, "pest.pst"))

    test_d = os.path.join(model_d, "master_mean_bug")
    if os.path.exists(test_d):
       shutil.rmtree(test_d)
    pyemu.os_utils.start_workers(template_d, exe_path, "pest.pst", num_workers=20, master_dir=test_d,
                                worker_root=model_d, port=port)





    

def freyberg_stacked_pe_invest():
    import flopy
    model_d = "ies_freyberg"
    test_d = os.path.join(model_d, "master_stacked_pe")
    template_d = scratch_template(os.path.join(model_d, "template"))
    # print("loading pst")
    pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))
    pst.pestpp_options = {"ies_num_reals": 100}
    pst.pestpp_options["ies_save_lambda_en"] = True
    pst.pestpp_options["save_dense"] = True
    pst.pestpp_options["ies_no_noise"] = True
    pst.pestpp_options["ies_initial_lambda"] = 1000.0
    pst.control_data.noptmax = 2
    pst.observation_data.loc[:,"weight"] = 1.0
    pst.write(os.path.join(template_d, "pest.pst"))
    if os.path.exists(test_d):
       shutil.rmtree(test_d)
    pyemu.os_utils.start_workers(template_d, exe_path, "pest.pst", num_workers=10, master_dir=test_d,
                                worker_root=model_d, port=port)


    pelam_files = [f for f in os.listdir(test_d) if "lambda" in f and "par" in f and f.endswith(".bin")]
    assert len(pelam_files) > 0
    pes = [pyemu.ParameterEnsemble.from_binary(pst=None,filename=os.path.join(test_d,f))._df for f in pelam_files]
    pelam = pd.concat(pes)
    pelam.index = ["lambreal{0}".format(real) for real in range(pelam.index.shape[0])]
    
    pst = pyemu.Pst(os.path.join(test_d,"pest.pst"),result_dir=test_d)
    phidf1 = pst.ies.phiactual
    pe = pst.ies.paren
    pe = pe.loc[pe.index.get_level_values(0)<pst.control_data.noptmax,:]
    rnames = ["real{0}-iter{1}".format(rname,itr) for rname,itr in zip(pe.index.get_level_values(1),pe.index.get_level_values(0))]
    pe.index = rnames
    pe = pd.concat([pe,pelam])
    #print(pe)
   
    pyemu.ParameterEnsemble(df=pe,pst=pst).to_dense(os.path.join(template_d,"comb_pe.bin"))
    pst.pestpp_options["ies_par_en"] = "comb_pe.bin"
    pst.pestpp_options.pop("ies_num_reals")
    pst.control_data.noptmax = 1
    pst.write(os.path.join(template_d, "pest.pst"))
    test_d += "comb1"
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    pyemu.os_utils.start_workers(template_d, exe_path, "pest.pst", num_workers=30, master_dir=test_d,
                                 worker_root=model_d, port=port)
    pst = pyemu.Pst(os.path.join(test_d,"pest.pst"),result_dir=test_d)
    phidf2 = pst.ies.phiactual
    p1 = phidf1.loc[phidf1.iteration==phidf1.iteration.max(),:]
    rnames = ["real{0}-iter{1}".format(realname,p1.iteration.values[0]-1) for realname in p1.columns.values[6:]]
    rnames[-1] = "base"
    #print(rnames)
    #print(phidf2.columns.tolist())
    p1 = p1.iloc[:,6:]
    print(p1)
    print(rnames)
    p2 = phidf2.loc[phidf2.iteration==1,rnames]
    print(p2)
    
   
    fig,ax = plt.subplots(1,1)
    #print(p1)
    #print(p2)
    
    #ax.hist(p1.values,alpha=0.5,fc="0.5")
    #ax.hist(p2.values,alpha=0.5,fc="b")
    ax.scatter(p1.values,p2.values)
    #mn = min(ax.get_xlim()[0],ax.get_ylim()[0])
    #mx = max(ax.get_xlim()[1],ax.get_ylim()[1])
    #ax.semilogx()
    #ax.semilogy()
    #ax.set_xlim(mn,mx)
    #ax.set_ylim(mn,mx)
    ax.grid()
    plt.show()


def tenpar_iqr_bad_phi_sigma_test():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_badphi")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    if os.path.exists(test_d):
        shutil.rmtree(test_d)


    try:
        pst.pestpp_options.pop("ies_bad_phi")
    except KeyError:
        pass
    try:
        pst.pestpp_options.pop("ies_bad_phi_sigma")
    except KeyError:
        pass
    

    
    pst.control_data.noptmax = 1

    pst_name = "base.pst"
    pst.write(os.path.join(template_d,pst_name),version=2)
    pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
                                 master_dir=test_d, worker_root=model_d, port=port)
    
    df0 = pd.read_csv(os.path.join(test_d, "base.phi.actual.csv"),index_col=0)

    pst.pestpp_options["ies_bad_phi_sigma"] = -1.5
    pst_name = "iqr.pst"
    pst.write(os.path.join(template_d,pst_name),version=2)
    pyemu.os_utils.start_workers(template_d, exe_path, pst_name, num_workers=8,
                                 master_dir=test_d, worker_root=model_d, port=port)
    # check bad phi is correct 
    df1 = pd.read_csv(os.path.join(test_d, "iqr.phi.actual.csv"))
    vals = df0.iloc[0,5:].values
    vals.sort()
    n = len(vals)
    q1 = vals[int(0.25 * n)]
    q3 = vals[int(0.75 * n)]
    iqr = q3 - q1
    f = pst.pestpp_options["ies_bad_phi_sigma"]
    badphi = q3 + -f*iqr  
    assert df1.iloc[0,5:].max() < badphi


def tenpar_reg_factor_test():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_regfac")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    #reg_factors = np.arange(-2.0,-0.01,0.1)
    reg_factors = [-10.0,-5,-1.0,0.0]
    results = []
    # how far each final ensemble moved from its prior (mean over reals of the summed squared
    # log10 change) and the final mean actual phi, per reg factor
    moved = []
    final_phi = []
    base_d = test_d
    for reg_factor in reg_factors:
        test_d = base_d + str(reg_factor)
        if os.path.exists(test_d):
            shutil.rmtree(test_d)
        shutil.copytree(template_d,test_d)
        pst_name = os.path.join(test_d, "pest.pst")
        pst = pyemu.Pst(pst_name)
        pst.pestpp_options["ies_use_approx"] = False
        pst.control_data.noptmax = 10
        pst.control_data.nphinored = 1000
        # all four run the same number of iterations - the strongest pull stalls early otherwise
        pst.control_data.nphistp = 1000
        # this was 10000, which swamps the prior term: -10 and -5 then agree to 6 digits and
        # the test cant see the factor at all. at 10 the prior and the (biased) obs compete
        pst.observation_data.loc[pst.nnz_obs_names,"weight"] = 10
        pst.observation_data.loc[pst.nnz_obs_names,"obsval"] += 2

        pst.pestpp_options["ies_reg_factor"] = reg_factor
        pst.write(os.path.join(pst_name),version=2)
        pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=test_d)
        pst = pyemu.Pst(os.path.join(pst_name))
        phi = pd.read_csv(os.path.join(test_d,"pest.phi.actual.csv"))
        results.append(phi)
        last = int(phi.iteration.max())
        assert last == pst.control_data.noptmax, "reg factor {0} stopped at iteration {1}".format(reg_factor,last)
        pr = pd.read_csv(os.path.join(test_d,"pest.0.par.csv"),index_col=0)
        pt = pd.read_csv(os.path.join(test_d,"pest.{0}.par.csv".format(last)),index_col=0)
        pr.columns = pr.columns.str.lower()
        pt.columns = pt.columns.str.lower()
        adj = pst.adj_par_names
        common = [r for r in pt.index if r in pr.index]
        d = (np.log10(pt.loc[common,adj]) - np.log10(pr.loc[common,adj]))**2
        moved.append(d.sum(axis=1).mean())
        final_phi.append(phi.loc[phi.iteration==last,"mean"].values[0])
    print("reg factors:",reg_factors)
    print("moved from prior:",moved)
    print("final mean phi:",final_phi)

    # |ies_reg_factor| weights the prior pull in the full solution and 0 means a weight of 1,
    # so -1 and 0 are the same upgrade - and since neither adds the regul term to phi (a
    # negative factor is left out of phi, 0 is 0) the two runs should match exactly
    r1 = results[reg_factors.index(-1.0)]
    r0 = results[reg_factors.index(0.0)]
    assert r1.shape == r0.shape
    assert np.allclose(r1.loc[:,"mean"].values,r0.loc[:,"mean"].values),\
        "reg factor -1 and 0 should be the same upgrade"
    # a bigger pull back to the prior fits the biased obs worse. (the distance moved from the
    # prior is printed but not checked: it is not monotone in the factor - at weight 1 a factor
    # of 10 ends further from the prior than 5 does, so the bigger pull-back step overshoots)
    p10,p5,p1 = [final_phi[reg_factors.index(r)] for r in [-10.0,-5,-1.0]]
    assert p10 > p5 > p1, "stronger prior pull should fit worse: {0}".format(final_phi)

    colors = ['b','m','g','r']
    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(os.path.join(test_d,"results.pdf")) as pdf:
        itrs = pst.ies.phiactual.iteration.values
        for itr in itrs:
            fig,ax = plt.subplots(1,1)
            for rf,c,result in zip(reg_factors,colors,results):
                ptvals = result.iloc[min(int(itr),result.iteration.max()),6:].values
                ptvals[ptvals<1e-10] = 1e-10
                ptvals = np.log10(ptvals)

                ptvals = ptvals[~np.isnan(ptvals)]
                prvals = np.log10(result.iloc[0,6:].values)
                #[ax.plot(itrs,vals[:,i],color=c,alpha=0.5) for i in range(vals.shape[1])]
                
                ax.hist(prvals,bins=20,fc="0.5",alpha=0.1)
                ax.hist(ptvals,bins=20,fc=c,alpha=0.25,label=rf)
            ax.legend(loc="upper left")
            plt.tight_layout()
            pdf.savefig()
            plt.close(fig)


def freyberg_regfac_invest():
    import flopy
    model_d = "ies_freyberg"
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    #reg_factors = np.arange(-2.0,-0.01,0.1)
    reg_factors = [-10.0,-1.0,0.5,0.0]
    results = []
    port = 4269
    for reg_factor in reg_factors:
        
        
        test_d = template_d+str(reg_factor)
        if os.path.exists(test_d):
            shutil.rmtree(test_d)
        shutil.copytree(template_d,test_d)
        pst_name = os.path.join(test_d, "pest.pst")
        pst = pyemu.Pst(pst_name)
        pst.pestpp_options["ies_num_reals"] = 50
        pst.control_data.noptmax = 3
        pst.control_data.nphinored = 1000
        pst.observation_data.loc[pst.nnz_obs_names,"weight"] = 10000
        pst.observation_data.loc[pst.nnz_obs_names,"obsval"] += 2
        
        pst.pestpp_options["ies_reg_factor"] = reg_factor
        pst.write(os.path.join(pst_name),version=2)
        m_d = test_d.replace("template","master")
        #pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=test_d)
        pyemu.os_utils.start_workers(test_d, exe_path, "pest.pst", num_workers=20, master_dir=m_d,
                                worker_root=model_d, port=port)


        pst = pyemu.Pst(os.path.join(m_d,"pest.pst"))
        oe,pe = pst.ies.obsen,pst.ies.paren
        results.append(pst.ies.phiactual)
    
    colors = ['b','m','g','r']
    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(os.path.join(test_d,"results.pdf")) as pdf:
        itrs = pst.ies.phiactual.iteration.values
        for itr in itrs:
            fig,ax = plt.subplots(1,1)
            for rf,c,result in zip(reg_factors,colors,results):
                ptvals = result.iloc[min(int(itr),result.iteration.max()),6:].values
                ptvals[ptvals<1e-10] = 1e-10
                ptvals = np.log10(ptvals)

                ptvals = ptvals[~np.isnan(ptvals)]
                prvals = np.log10(result.iloc[0,6:].values)
                #[ax.plot(itrs,vals[:,i],color=c,alpha=0.5) for i in range(vals.shape[1])]
                
                ax.hist(prvals,bins=20,fc="0.5",alpha=0.1)
                ax.hist(ptvals,bins=20,fc=c,alpha=0.25,label=rf)
            ax.legend(loc="upper left")
            plt.tight_layout()
            pdf.savefig()
            plt.close(fig)

    
def tenpar_relaxation_invest():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_base")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))


    num_reals = 100
    std = 0.25
    noptmax = 10
    dialate_factor = 1.25
    par_sigma_range = 6
    obs_bias = 0.0


    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    pst_name = os.path.join(test_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.observation_data["weight"] = 1.0
    pst.observation_data["obsval"] += obs_bias
    pst.parameter_data["partrans"] = "log"
    pst.parameter_data["parval1"] = pst.parameter_data["parubnd"]
    #pst.parameter_data.loc[pst.par_names[::2],"parval1"] = pst.parameter_data.loc[pst.par_names[::2],"parubnd"]
    pst.parameter_data.loc[pst.par_names,"parval1"] = pst.parameter_data.loc[pst.par_names,"parubnd"]
    #pst.parameter_data.loc[pst.par_names[1::2],"parval1"] = pst.parameter_data.loc[pst.par_names[1::2],"parlbnd"]
    pst.control_data.noptmax = noptmax
    pst.pestpp_options["ies_num_reals"] = num_reals
    #pst.pestpp_options["ies_multimodal_alpha"] = 0.99
    #pst.pestpp_options["ies_n_iter_reinflate"] = [4,4,999]
    pst.pestpp_options["ies_use_approx"] = False
    #pst.pestpp_options["ies_use_mda"] = True
    pst.observation_data["obgnme"] = pst.obs_names
    pst.parameter_data["pargp"] = pst.par_names
    pst.observation_data.loc[pst.nnz_obs_names,"weight"] = 1./std
    pst.observation_data["standard_deviation"] = std
    draws = np.random.normal(0.0,std,num_reals)
    vals = pst.observation_data.loc[pst.nnz_obs_names,"obsval"].values
    obsnoise = np.array([vals for _ in range(num_reals)])
    for i, d in enumerate(draws):
        obsnoise[i,:] += d
    noise = pd.DataFrame(obsnoise,columns=pst.nnz_obs_names)
    noise.to_csv(os.path.join(test_d,"noise.csv"))
    pst.pestpp_options["ies_obs_en"] = "noise.csv"

    pst.write(os.path.join(pst_name),version=2)
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=test_d)
    pst = pyemu.Pst(os.path.join(pst_name))
    oe1,pe1 = pst.ies.obsen,pst.ies.paren
    phi1 = pst.ies.phimeas
    keep1 = phi1.iloc[-1,6:] <= pst.nnz_obs
    print(keep1)
    #exit()

    test_d = test_d.replace("base","dialated")
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    pst_name = os.path.join(test_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    pst.observation_data["weight"] = 1.0/std
    pst.observation_data["obsval"] += obs_bias
    pst.parameter_data["partrans"] = "log"
    #pst.parameter_data["parval1"] = pst.parameter_data["parubnd"]
    #pst.parameter_data.loc[pst.par_names[::2],"parval1"] = pst.parameter_data.loc[pst.par_names[::2],"parubnd"]
    #pst.parameter_data.loc[pst.par_names[1::2],"parval1"] = pst.parameter_data.loc[pst.par_names[1::2],"parlbnd"]
    pst.parameter_data.loc[pst.par_names,"parval1"] = pst.parameter_data.loc[pst.par_names,"parubnd"]
    
    pst.observation_data["standard_deviation"] = std
    #pst.observation_data.loc[pst.nnz_obs_names,"weight"] = 0
    pst.add_pars_as_obs(pst_path=test_d,par_sigma_range=par_sigma_range)
    pst.pestpp_options["ies_use_approx"] = False
    pst.dialate_par_bounds(dialate_factor)
    #pst.pestpp_options["ies_multimodal_alpha"] = 0.99
    pst.pestpp_options["ies_num_reals"] = num_reals
    pst.pestpp_options["ies_lambda_dec_fac"] = 1.0
    pst.pestpp_options["ies_n_iter_reinflate"] = [3,999]
    pst.observation_data["obgnme"] = pst.obs_names
    pst.parameter_data["pargp"] = pst.par_names
    pst.control_data.noptmax = noptmax
    noise.loc[:,pst.par_names] = 1.0
    noise.to_csv(os.path.join(test_d,"noise.csv"))
    pst.pestpp_options["ies_obs_en"] = "noise.csv"
    
    pst.write(os.path.join(pst_name),version=2)
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=test_d)
    pst = pyemu.Pst(os.path.join(pst_name))
    oe2,pe2 = pst.ies.obsen,pst.ies.paren
    phi2 = pst.ies.phimeas
    keep2 = phi2.iloc[-1,6:] <= pst.nnz_obs
    print(keep2)



    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(os.path.join(model_d,"dialate_compare.pdf")) as pdf:
        fig,ax = plt.subplots(1,1,figsize=(10,5))
        itrs = phi1.iteration.values

        vals = np.log10(phi1.iloc[:,6:].values)
        [ax.plot(itrs,vals[:,i],"m") for i in range(vals.shape[1])]
        ax.plot(itrs,vals[:,0],"m",label="strict enforcement")
        
        itrs = phi2.iteration.values
        vals = np.log10(phi2.iloc[:,6:].values)
        print(vals)
        [ax.plot(itrs,vals[:,i],"c") for i in range(vals.shape[1])]
        ax.plot(itrs,vals[:,0],"c",label="relaxed formulation")
        ax.grid()
        ax.legend(loc="upper right")
        plt.tight_layout()
        pdf.savefig()
        plt.close(fig)

        fig,ax = plt.subplots(1,1,figsize=(10,5))
        ax.hist(np.log10(phi1.iloc[-1,6:].values),bins=15,fc="m",alpha=0.5,density=True,label="strict")
        ax.hist(np.log10(phi2.iloc[-1,6:].values),bins=15,fc="c",alpha=0.5,density=True,label="relaxed")
        ax.set_title("final phi")
        ax.legend(loc="upper right")
        plt.tight_layout()
        pdf.savefig()
        plt.close(fig)

        for pname in pst.par_names:
            fig,ax = plt.subplots(1,1,figsize=(10,5))
            ax.hist(pe1.loc[pe1.index.get_level_values(0)==0,pname].values,bins=15,fc="none",hatch="/",ec="m",density=True,label="strict prior")
            ax.hist(pe1.loc[pe1.index.get_level_values(0)==phi1.iteration.max(),pname].values,bins=15,fc="m",alpha=0.5,density=True,label="strict post")
            #ax.hist(pe2.loc[pe2.index.get_level_values(0)==0,pname].values,bins=15,fc="0.5",alpha=0.5,density=True)
            ax.hist(pe2.loc[pe2.index.get_level_values(0)==0,pname].values,bins=15,fc="none",hatch="/",ec="c",density=True,label="relaxed prior")
            ax.hist(pe2.loc[pe2.index.get_level_values(0)==phi2.iteration.max(),pname].values,bins=15,fc="c",alpha=0.5,density=True,label="relaxed post")
            lb,ub = pst.observation_data.loc[pname,"greater_than"],pst.observation_data.loc[pname,"less_than"]
            ylim = ax.get_ylim()
            ax.plot([lb,lb],ylim,"k--")
            ax.plot([ub,ub],ylim,"k--")
            ax.set_ylim(ylim)
            ax.set_title("parameter: {0}, strict std:{1}, relaxed std: {2}".format(pname,
                pe1.loc[pe1.index.get_level_values(0)==phi1.iteration.max(),pname].values.std(),
                pe2.loc[pe2.index.get_level_values(0)==phi2.iteration.max(),pname].values.std()))
            ax.legend(loc="upper right")
            plt.tight_layout()
            pdf.savefig()
            plt.close(fig)
        for oname in pst.obs_names:
            if oname in pst.par_names:
                continue
            fig,ax = plt.subplots(1,1,figsize=(10,5))
            ax.hist(oe1.loc[oe1.index.get_level_values(0)==0,oname].values,bins=15,fc="none",hatch="/",ec="m",density=True,label="strict prior")
            ax.hist(oe1.loc[oe1.index.get_level_values(0)==phi1.iteration.max(),oname].values,bins=15,fc="m",alpha=0.5,density=True,label="strict post")
            #ax.hist(pe2.loc[pe2.index.get_level_values(0)==0,pname].values,bins=15,fc="0.5",alpha=0.5,density=True)
            ax.hist(oe2.loc[oe2.index.get_level_values(0)==0,oname].values,bins=15,fc="none",hatch="/",ec="c",density=True,label="relaxed prior")
            ax.hist(oe2.loc[oe2.index.get_level_values(0)==phi2.iteration.max(),oname].values,bins=15,fc="c",alpha=0.5,density=True,label="relaxed post")
            ax.hist(noise.loc[:,oname],bins=15,fc="r",alpha=0.5,density=True,label="obs+noise")
            oval = pst.observation_data.loc[oname,"obsval"]
            ylim = ax.get_ylim()
            ax.plot([oval,oval],ylim,"r--",label="obsval")
            ax.set_ylim(ylim)
            ax.set_title("observation: "+oname)
            ax.legend(loc="upper right")
            plt.tight_layout()
            pdf.savefig()
            plt.close(fig)


def freyberg_relaxation_invest():
    import flopy
    model_d = "ies_freyberg"
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    #reg_factors = np.arange(-2.0,-0.01,0.1)
    port = 4269    
    
    test_d = template_d+"strict"
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    pst_name = os.path.join(test_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.pestpp_options["ies_num_reals"] = 50
    pst.control_data.noptmax = 10
    pst.control_data.nphinored = 1000
    pst.parameter_data["parval1"] = pst.parameter_data["parubnd"]
     
    pst.write(os.path.join(pst_name),version=2)
    m_d = test_d.replace("template","master")
    pyemu.os_utils.start_workers(test_d, exe_path, "pest.pst", num_workers=20, master_dir=m_d,
                            worker_root=model_d, port=port)


    pst = pyemu.Pst(os.path.join(m_d,"pest.pst"))
    oe1,pe1 = pst.ies.obsen,pst.ies.paren
    phi1 = pst.ies.phimeas


    test_d = template_d+"relax"
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    pst_name = os.path.join(test_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.pestpp_options["ies_num_reals"] = 50
    pst.control_data.noptmax = 10
    pst.control_data.nphinored = 1000
    pst.parameter_data["parval1"] = pst.parameter_data["parubnd"]
    pst.add_pars_as_obs(pst_path=test_d,par_sigma_range=6)
    pst.dialate_par_bounds(1.5) 
    pst.write(os.path.join(pst_name),version=2)
    m_d = test_d.replace("template","master")
    pyemu.os_utils.start_workers(test_d, exe_path, "pest.pst", num_workers=20, master_dir=m_d,
                            worker_root=model_d, port=port)
    pst = pyemu.Pst(os.path.join(m_d,"pest.pst"))
    oe2,pe2 = pst.ies.obsen,pst.ies.paren
    phi2 = pst.ies.phimeas

    from matplotlib.backends.backend_pdf import PdfPages
    with PdfPages(os.path.join(model_d,"dialate_compare.pdf")) as pdf:
        fig,ax = plt.subplots(1,1,figsize=(10,5))
        itrs = phi1.iteration.values

        vals = np.log10(phi1.iloc[:,6:].values)
        [ax.plot(itrs,vals[:,i],"m") for i in range(vals.shape[1])]
        ax.plot(itrs,vals[:,0],"m",label="strict enforcement")
        
        itrs = phi2.iteration.values
        vals = np.log10(phi2.iloc[:,6:].values)
        print(vals)
        [ax.plot(itrs,vals[:,i],"c") for i in range(vals.shape[1])]
        ax.plot(itrs,vals[:,0],"c",label="relaxed formulation")
        ax.grid()
        ax.legend(loc="upper right")
        plt.tight_layout()
        pdf.savefig()
        plt.close(fig)

        fig,ax = plt.subplots(1,1,figsize=(10,5))
        ax.hist(np.log10(phi1.iloc[-1,6:].values),bins=15,fc="m",alpha=0.5,density=True,label="strict")
        ax.hist(np.log10(phi2.iloc[-1,6:].values),bins=15,fc="c",alpha=0.5,density=True,label="relaxed")
        ax.set_title("final phi")
        ax.legend(loc="upper right")
        plt.tight_layout()
        pdf.savefig()
        plt.close(fig)

        # for pname in pst.par_names:
        #     fig,ax = plt.subplots(1,1,figsize=(10,5))
        #     ax.hist(pe1.loc[pe1.index.get_level_values(0)==0,pname].values,bins=15,fc="none",hatch="/",ec="m",density=True,label="strict prior")
        #     ax.hist(pe1.loc[pe1.index.get_level_values(0)==phi1.iteration.max(),pname].values,bins=15,fc="m",alpha=0.5,density=True,label="strict post")
        #     #ax.hist(pe2.loc[pe2.index.get_level_values(0)==0,pname].values,bins=15,fc="0.5",alpha=0.5,density=True)
        #     ax.hist(pe2.loc[pe2.index.get_level_values(0)==0,pname].values,bins=15,fc="none",hatch="/",ec="c",density=True,label="relaxed prior")
        #     ax.hist(pe2.loc[pe2.index.get_level_values(0)==phi2.iteration.max(),pname].values,bins=15,fc="c",alpha=0.5,density=True,label="relaxed post")
        #     lb,ub = pst.observation_data.loc[pname,"greater_than"],pst.observation_data.loc[pname,"less_than"]
        #     ylim = ax.get_ylim()
        #     ax.plot([lb,lb],ylim,"k--")
        #     ax.plot([ub,ub],ylim,"k--")
        #     ax.set_ylim(ylim)
        #     ax.set_title("parameter: {0}, strict std:{1}, relaxed std: {2}".format(pname,
        #         pe1.loc[pe1.index.get_level_values(0)==phi1.iteration.max(),pname].values.std(),
        #         pe2.loc[pe2.index.get_level_values(0)==phi2.iteration.max(),pname].values.std()))
        #     ax.legend(loc="upper right")
        #     plt.tight_layout()
        #     pdf.savefig()
        #     plt.close(fig)
        for oname in pst.nnz_obs_names:
            if oname in pst.par_names:
                continue
            fig,ax = plt.subplots(1,1,figsize=(10,5))
            ax.hist(oe1.loc[oe1.index.get_level_values(0)==0,oname].values,bins=15,fc="none",hatch="/",ec="m",density=True,label="strict prior")
            ax.hist(oe1.loc[oe1.index.get_level_values(0)==phi1.iteration.max(),oname].values,bins=15,fc="m",alpha=0.5,density=True,label="strict post")
            #ax.hist(pe2.loc[pe2.index.get_level_values(0)==0,pname].values,bins=15,fc="0.5",alpha=0.5,density=True)
            ax.hist(oe2.loc[oe2.index.get_level_values(0)==0,oname].values,bins=15,fc="none",hatch="/",ec="c",density=True,label="relaxed prior")
            ax.hist(oe2.loc[oe2.index.get_level_values(0)==phi2.iteration.max(),oname].values,bins=15,fc="c",alpha=0.5,density=True,label="relaxed post")
            #ax.hist(noise.loc[:,oname],bins=15,fc="r",alpha=0.5,density=True,label="obs+noise")
            oval = pst.observation_data.loc[oname,"obsval"]
            ylim = ax.get_ylim()
            ax.plot([oval,oval],ylim,"r--",label="obsval")
            ax.set_ylim(ylim)
            ax.set_title("observation: "+oname)
            ax.legend(loc="upper right")
            plt.tight_layout()
            pdf.savefig()
            plt.close(fig)



def tenpar_reinflate_num_reals_test():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_reinflate_num_reals")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))


    num_reals = 50
    std = 0.25
    noptmax = 7
    dialate_factor = 1.25
    par_sigma_range = 6
    obs_bias = 0.0


    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    pst_name = os.path.join(test_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    pst.observation_data["weight"] = 1.0
    pst.observation_data["obsval"] += obs_bias
    pst.parameter_data["partrans"] = "log"
    pst.parameter_data["parval1"] = pst.parameter_data["parlbnd"]
    #pst.parameter_data.loc[pst.par_names[::2],"parval1"] = pst.parameter_data.loc[pst.par_names[::2],"parubnd"]
    #pst.parameter_data.loc[pst.par_names,"parval1"] = pst.parameter_data.loc[pst.par_names,"parubnd"]
    #pst.parameter_data.loc[pst.par_names[1::2],"parval1"] = pst.parameter_data.loc[pst.par_names[1::2],"parlbnd"]
    #pst.add_pars_as_obs(pst_path=test_d,par_sigma_range=2)
    #pst.dialate_par_bounds(1.5) 
    pst.control_data.noptmax = noptmax
    pst.pestpp_options["ies_num_reals"] = num_reals
    #pst.pestpp_options["ies_multimodal_alpha"] = 0.99
    pst.pestpp_options["ies_n_iter_reinflate"] = [1,4,6,999] #hard coded below
    pst.pestpp_options["ies_reinflate_num_reals"] = [10,30,50] #hard coded below
    pst.pestpp_options["ies_use_approx"] = False
    #pst.pestpp_options["ies_use_mda"] = True
    pst.observation_data["obgnme"] = pst.obs_names
    pst.parameter_data["pargp"] = pst.par_names
    pst.observation_data.loc[pst.nnz_obs_names,"weight"] = 1./std
    pst.observation_data["standard_deviation"] = std
    draws = np.random.normal(0.0,std,num_reals)
    vals = pst.observation_data.loc[pst.nnz_obs_names,"obsval"].values
    obsnoise = np.array([vals for _ in range(num_reals)])
    for i, d in enumerate(draws):
        obsnoise[i,:] += d
    noise = pd.DataFrame(obsnoise,columns=pst.nnz_obs_names)
    noise.to_csv(os.path.join(test_d,"noise.csv"))
    pst.pestpp_options["ies_obs_en"] = "noise.csv"

    pst.write(os.path.join(pst_name),version=2)
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=test_d)
    pst = pyemu.Pst(os.path.join(pst_name))
    pe,oe = pst.ies.paren,pst.ies.obsen
    for itr in pst.ies.phiactual.iteration:
        ppe = pe.loc[pe.index.get_level_values(0)==itr]
        ooe = oe.loc[oe.index.get_level_values(0)==itr]
        print(itr,ppe.shape,ooe.shape)
        assert ppe.shape[0] == ooe.shape[0]
        if int(itr) <= 1:
            assert ppe.shape[0] == 10
        elif int(itr) <= 6:
            assert ppe.shape[0] == 30
        else:
            assert ppe.shape[0] == 50



def freyberg_reinflate_num_reals_invest():
    import flopy
    model_d = "ies_freyberg"
    org_template_d = os.path.join(model_d, "test_template")

    noptmax = 5
    reinflate = [2,999]
    num_reals = 50
    reinflate_num_reals = [10,100]

    cov = pyemu.Cov.from_binary(os.path.join(org_template_d,"prior.jcb"))
    pst = pyemu.Pst(os.path.join(org_template_d,"pest.pst"))
    pe = pyemu.ParameterEnsemble.from_gaussian_draw(pst=pst,cov=cov,num_reals=num_reals)
    pe.to_dense(os.path.join(org_template_d,"prior_pe.jcb"))
    
    def reweight(pst):
        obs = pst.observation_data
        obs["weight"] = 1. / (np.abs(obs.obsval.values) * 0.2)
        obs.loc[obs.obsval==0,"weight"] = 0.0
        obs.loc[obs.obgnme.str.contains("head"),"weight"] = 10.0
        obs.loc[obs.obgnme.str.contains("head"),"weight"] = 10.0
        

    test_d = os.path.join(model_d, "master_reinflate_num_reals")
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    template_d = org_template_d+"_reinf"
    if os.path.exists(template_d):
        shutil.rmtree(template_d)
    shutil.copytree(org_template_d,template_d)
    # print("loading pst")
    pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))
    reweight(pst)
    pst.observation_data
    pst.pestpp_options = {"ies_num_reals": num_reals,"ies_par_en":"prior_pe.jcb"}
    pst.pestpp_options["ies_n_iter_reinflate"] = reinflate
    pst.pestpp_options["ies_reinflate_num_reals"] = reinflate_num_reals
    pst.control_data.noptmax = noptmax
    pst.write(os.path.join(template_d, "pest.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest.pst", num_workers=10, master_dir=test_d,
                                 worker_root=model_d, port=port)


    # test_d = os.path.join(model_d, "master_noinflate_gloc")
    # if os.path.exists(test_d):
    #     shutil.rmtree(test_d)
    # template_d = org_template_d+"_noreinf_grouploc"
    # if os.path.exists(template_d):
    #     shutil.rmtree(template_d)
    # shutil.copytree(org_template_d,template_d)
    # pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))
    # reweight(pst)
    # pst.pestpp_options = {"ies_num_reals": num_reals,"ies_par_en":"prior_pe.jcb"}
    # pgroups,ogroups = pst.adj_par_groups,pst.nnz_obs_groups
    # loc = pd.DataFrame(index=ogroups,columns=pgroups)
    # loc.loc[:,:] = 0.0
    # for pgroup in pgroups:
    #     loc.loc[:,pgroup] = 1.0
    # loc.to_csv(os.path.join(template_d,"gloc.csv"))
    # pst.pestpp_options["ies_localizer"] = "gloc.csv"
    # pst.control_data.noptmax = 4
    # pst.write(os.path.join(template_d, "pest.pst"),version=2)
    # pyemu.os_utils.start_workers(template_d, exe_path, "pest.pst", num_workers=10, master_dir=test_d,
    #                              worker_root=model_d, port=port)


    # test_d = os.path.join(model_d, "master_reinflate")
    # if os.path.exists(test_d):
    #     shutil.rmtree(test_d)
    # template_d = org_template_d+"_relaxed"
    # if os.path.exists(template_d):
    #     shutil.rmtree(template_d)
    # shutil.copytree(org_template_d,template_d)
    # pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))
    # reweight(pst)
    # pst.pestpp_options = {"ies_num_reals": num_reals,"ies_par_en":"prior_pe.jcb"}
    
    # pst.pestpp_options["ies_n_iter_reinflate"] = reinflate
    # pst.control_data.noptmax = noptmax
    # pst.write(os.path.join(template_d, "pest.pst"),version=2)
    # pyemu.os_utils.start_workers(template_d, exe_path, "pest.pst", num_workers=10, master_dir=test_d,
    #                              worker_root=model_d, port=port)

    # test_d = os.path.join(model_d, "master_reinflate_relaxed")
    # if os.path.exists(test_d):
    #     shutil.rmtree(test_d)
    # template_d = org_template_d+"_reinf_relaxed"
    # if os.path.exists(template_d):
    #     shutil.rmtree(template_d)
    # shutil.copytree(org_template_d,template_d)
    # pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))
    # reweight(pst)
    # pst.pestpp_options = {"ies_num_reals": num_reals,"ies_par_en":"prior_pe.jcb"}
    
    # pst.pestpp_options["ies_n_iter_reinflate"] = reinflate
    # pst.pestpp_options["ies_reinflate_num_reals"] = reinflate_num_reals   
    # pst.add_pars_as_obs(par_sigma_range=4,pst_path=template_d)
    # pst.dialate_par_bounds(1.5)
    # pst.control_data.noptmax = noptmax
    # pst.write(os.path.join(template_d, "pest.pst"),version=2)
    # pyemu.os_utils.start_workers(template_d, exe_path, "pest.pst", num_workers=10, master_dir=test_d,
    #                              worker_root=model_d, port=port)

    # test_d = os.path.join(model_d, "master_reinflate_relaxed_gloc")
    # if os.path.exists(test_d):
    #     shutil.rmtree(test_d)
    # template_d = org_template_d+"_reinf_relaxed"
    # if os.path.exists(template_d):
    #     shutil.rmtree(template_d)
    # shutil.copytree(org_template_d,template_d)
    # pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))
    # reweight(pst)
    # pst.pestpp_options = {"ies_num_reals": num_reals,"ies_par_en":"prior_pe.jcb"}
    
    # pst.pestpp_options["ies_n_iter_reinflate"] = reinflate
    # pst.pestpp_options["ies_reinflate_num_reals"] = reinflate_num_reals   
    # pst.add_pars_as_obs(par_sigma_range=4,pst_path=template_d)
    # pst.dialate_par_bounds(1.5)
    # pgroups,ogroups = pst.adj_par_groups,pst.nnz_obs_groups
    # loc = pd.DataFrame(index=ogroups,columns=pgroups)
    # loc.loc[:,:] = 0.0
    # for pgroup in pgroups:
    #     loc.loc[:,pgroup] = 1.0
    # loc.to_csv(os.path.join(template_d,"gloc.csv"))
    # pst.pestpp_options["ies_localizer"] = "gloc.csv"
    # pst.control_data.noptmax = 4
    # pst.write(os.path.join(template_d, "pest.pst"),version=2)
    # pyemu.os_utils.start_workers(template_d, exe_path, "pest.pst", num_workers=10, master_dir=test_d,
    #                              worker_root=model_d, port=port)
    
    
    test_d = os.path.join(model_d, "master_noinflate")
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    template_d = org_template_d+"_reinf_relaxed"
    if os.path.exists(template_d):
        shutil.rmtree(template_d)
    shutil.copytree(org_template_d,template_d)
    pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))
    reweight(pst)
    pst.pestpp_options = {"ies_num_reals": num_reals,"ies_par_en":"prior_pe.jcb"}
    
    pst.control_data.noptmax = noptmax
    pst.write(os.path.join(template_d, "pest.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest.pst", num_workers=10, master_dir=test_d,
                                 worker_root=model_d, port=port)
    
def compared_freyberg_inflate_runs():
    model_d = "ies_freyberg"

    m_ds = [os.path.join(model_d,m_d) for m_d in os.listdir(model_d) if m_d.startswith("master") and os.path.isdir(os.path.join(model_d,m_d))]
    results = {}
    for m_d in m_ds:
        pst = pyemu.Pst(os.path.join(m_d,"pest.pst"))
        results[os.path.split(m_d)[1].replace("master_","")] = pst
    
    keys = list(results.keys())
    keys.sort()
    cmap = plt.get_cmap("tab10")
    fig,ax = plt.subplots(1,1,figsize=(10,10))

    for i,k in enumerate(keys):
        pst = results[k]
        c = cmap((i/len(keys)))
        phi = pst.ies.phiactual
        model_runs = phi.total_runs.values
        reals = np.log10(phi.iloc[:,6:].values)
        [ax.plot(model_runs,reals[:,i],color=c) for i in range(reals.shape[1])]
        ax.plot(model_runs,reals[:,0],color=c,label=k)
    ax.legend(loc="upper right")
    ax.grid()
    plt.tight_layout()
    plt.show()



def tenpar_reinflate_num_reals_2_test():
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_reinflate_num_reals2")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))


    num_reals = 50
    std = 0.25
    noptmax = 7
    dialate_factor = 1.25
    par_sigma_range = 6
    obs_bias = 0.0


    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    pst_name = os.path.join(test_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    pst.observation_data["weight"] = 1.0
    pst.observation_data["obsval"] += obs_bias
    pst.parameter_data["partrans"] = "log"
    pst.parameter_data["parval1"] = pst.parameter_data["parlbnd"]
    #pst.parameter_data.loc[pst.par_names[::2],"parval1"] = pst.parameter_data.loc[pst.par_names[::2],"parubnd"]
    #pst.parameter_data.loc[pst.par_names,"parval1"] = pst.parameter_data.loc[pst.par_names,"parubnd"]
    #pst.parameter_data.loc[pst.par_names[1::2],"parval1"] = pst.parameter_data.loc[pst.par_names[1::2],"parlbnd"]
    #pst.add_pars_as_obs(pst_path=test_d,par_sigma_range=2)
    #pst.dialate_par_bounds(1.5) 
    pst.control_data.noptmax = noptmax
    pst.pestpp_options["ies_num_reals"] = num_reals
    #pst.pestpp_options["ies_multimodal_alpha"] = 0.99
    pst.pestpp_options["ies_n_iter_reinflate"] = [1,4,6,999] #hard coded below
    pst.pestpp_options["ies_reinflate_num_reals"] = [-10,-30,-50] #hard coded below
    pst.pestpp_options["ies_use_approx"] = False
    #pst.pestpp_options["ies_use_mda"] = True
    pst.observation_data["obgnme"] = pst.obs_names
    pst.parameter_data["pargp"] = pst.par_names
    pst.observation_data.loc[pst.nnz_obs_names,"weight"] = 1./std
    pst.observation_data["standard_deviation"] = std
    draws = np.random.normal(0.0,std,num_reals)
    vals = pst.observation_data.loc[pst.nnz_obs_names,"obsval"].values
    obsnoise = np.array([vals for _ in range(num_reals)])
    for i, d in enumerate(draws):
        obsnoise[i,:] += d
    noise = pd.DataFrame(obsnoise,columns=pst.nnz_obs_names)
    noise.to_csv(os.path.join(test_d,"noise.csv"))
    pst.pestpp_options["ies_obs_en"] = "noise.csv"

    pst.write(os.path.join(pst_name),version=2)
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=test_d)
    pst = pyemu.Pst(os.path.join(pst_name))
    pe,oe = pst.ies.paren,pst.ies.obsen
    for itr in pst.ies.phiactual.iteration:
        ppe = pe.loc[pe.index.get_level_values(0)==itr]
        ooe = oe.loc[oe.index.get_level_values(0)==itr]
        print(itr,ppe.shape,ooe.shape)
        assert ppe.shape[0] == ooe.shape[0]
        if int(itr) <= 1:
            assert ppe.shape[0] == 10
        elif int(itr) <= 6:
            assert ppe.shape[0] == 30
        else:
            assert ppe.shape[0] == 50


def modify_runstor(ws=".",fail_every=None):
    fname = os.path.join(ws,"pest.rns")
    header, par_names, obs_names = pyemu.helpers.RunStor.file_info(fname)
    rs = pyemu.helpers.RunStor(fname)
    df = rs.get_data()
    df.loc[:,obs_names] = 123456789.987 #?
    if fail_every is not None:
        df.loc[df.index[::fail_every],"run_status"] = -99
    rs.update(df)


def tenpar_enif_approx_test():
    """enif honors ies_use_approx the way ies does: the approximate solution drops the
    prior pull (P - P0) from the gradient, the full one keeps it.  at iteration 1 that
    term is zero either way, so the two must agree there and diverge after.  serial runs
    on the 10 par xsec, both the covariance path and the graph path"""
    model_d = "ies_10par_xsec"
    template_d = scratch_template(os.path.join(model_d, "test_template"), suffix="_enif_approx")

    # a graph for the graph path: 9 adjustable pars in a chain, so it is sparse but not empty
    pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))
    pnames = pst.adj_par_names
    n = len(pnames)
    adj = np.eye(n)
    for i in range(n - 1):
        adj[i, i + 1] = adj[i + 1, i] = 1.0
    pyemu.Matrix(x=adj, row_names=pnames, col_names=pnames).to_coo(
        os.path.join(template_d, "graph_chain.jcb"))

    def run_case(name, options, noptmax=3):
        test_d = os.path.join(model_d, "master_enif_approx_" + name)
        if os.path.exists(test_d):
            shutil.rmtree(test_d)
        shutil.copytree(template_d, test_d)
        p = pyemu.Pst(os.path.join(test_d, "pest.pst"))
        # run the model directly.  a previous test can leave a run.py in the shared
        # template whose model command fails on the base realization and on every tenth
        # run - that is how this test lost realizations before
        p.model_command = ["mfnwt 10par_xsec.nam"]
        p.pestpp_options = {"ies_num_reals": 10, "ies_lambda_mults": 1.0,
                            "lambda_scale_fac": 1.0, "ies_accept_phi_fac": 1000.0,
                            "ies_use_enif": "true"}
        p.pestpp_options.update(options)
        p.control_data.noptmax = noptmax
        p.write(os.path.join(test_d, "pest.pst"))
        try:
            pyemu.os_utils.run("{0} pest.pst".format(exe_path), cwd=test_d)
        except Exception:
            pass
        rec = open(os.path.join(test_d, "pest.rec")).read()
        pes = {}
        for i in range(noptmax + 1):
            f = os.path.join(test_d, "pest.{0}.par.csv".format(i))
            if os.path.exists(f):
                pes[i] = pd.read_csv(f, index_col=0)
        return rec, pes

    for path, extra in [("cov", {}), ("graph", {"ies_enif_graph": "graph_chain.jcb"})]:
        rec_a, pe_a = run_case(path + "_approx", dict(extra, ies_use_approx="true"))
        rec_f, pe_f = run_case(path + "_full", dict(extra, ies_use_approx="false"))

        assert "approximate solution" in rec_a, path + ": approx not reported in the rec"
        assert "full solution" in rec_f, path + ": full not reported in the rec"
        assert 1 in pe_a and 1 in pe_f, path + ": no iteration 1 ensemble"

        # iteration 1: the prior pull is zero either way, so the two must match
        common = [r for r in pe_a[1].index if r in pe_f[1].index]
        d1 = np.abs(pe_a[1].loc[common, :].values - pe_f[1].loc[common, :].values).max()
        assert d1 < 1.0e-6, "{0}: iteration 1 differs by {1}, should be identical".format(path, d1)

        # after that they have to differ - otherwise the option is doing nothing
        last = max(set(pe_a).intersection(set(pe_f)))
        assert last > 1, path + ": need more than one iteration to compare"
        common = [r for r in pe_a[last].index if r in pe_f[last].index]
        dl = np.abs(pe_a[last].loc[common, :].values - pe_f[last].loc[common, :].values).max()
        assert dl > 1.0e-8, "{0}: iteration {1} identical, ies_use_approx had no effect".format(path, last)

        # report how far each ended up from the prior.  not asserted: the prior pull
        # changes the direction of the step, and on the graph path the full solution can
        # end up further from the prior than the approximate one - measured, not a bug
        pe0 = pe_a[0]
        common = [r for r in pe0.index if r in pe_a[last].index and r in pe_f[last].index]
        pcols = [c for c in pe0.columns if c in pe_a[last].columns]
        l0 = np.log10(pe0.loc[common, pcols].values)
        da = np.linalg.norm(np.log10(pe_a[last].loc[common, pcols].values) - l0)
        df = np.linalg.norm(np.log10(pe_f[last].loc[common, pcols].values) - l0)
        print(path, "distance from prior: approx {0:.4f}  full {1:.4f}".format(da, df))
        assert np.isfinite(da) and np.isfinite(df), path + ": non-finite parameter values"


def tenpar_reinflate_solver_test():
    """ies_reinflate_solver: a single entry matches the old flags exactly (ies == no option,
    esmda == ies_use_mda, enif == ies_use_enif), a list switches solver at each reinflation
    with the last entry held, and a bad entry stops the run.  serial runs on the 10 par xsec,
    so it is quick"""
    model_d = "ies_10par_xsec"
    template_d = scratch_template(os.path.join(model_d, "test_template"), suffix="_reinflate_solver")

    def run_case(name, options, noptmax=6):
        test_d = os.path.join(model_d, "master_reinflate_solver_" + name)
        if os.path.exists(test_d):
            shutil.rmtree(test_d)
        shutil.copytree(template_d, test_d)
        pst = pyemu.Pst(os.path.join(test_d, "pest.pst"))
        # see the note in tenpar_enif_approx_test: dont inherit whatever model command
        # the shared template was left with
        pst.model_command = ["mfnwt 10par_xsec.nam"]
        pst.pestpp_options = {"ies_num_reals": 10, "ies_lambda_mults": 1.0,
                              "lambda_scale_fac": 1.0, "ies_accept_phi_fac": 1000.0}
        pst.pestpp_options.update(options)
        pst.control_data.noptmax = noptmax
        pst.write(os.path.join(test_d, "pest.pst"))
        try:
            pyemu.os_utils.run("{0} pest.pst".format(exe_path), cwd=test_d)
        except Exception:
            pass
        rec_f = os.path.join(test_d, "pest.rec")
        rec = open(rec_f).read() if os.path.exists(rec_f) else ""
        phi_f = os.path.join(test_d, "pest.phi.actual.csv")
        phi = pd.read_csv(phi_f, index_col=0) if os.path.exists(phi_f) else None
        return rec, phi

    def cycle_solvers(rec):
        tag = "solver for this reinflation cycle:"
        return [ln.split(tag)[1].strip() for ln in rec.splitlines() if tag in ln]

    # a single entry gives exactly what the old flag gave; dropped realizations are nan in
    # the phi file, so nan in the same place counts as equal
    for name, legacy, new in [("ies", {}, {"ies_reinflate_solver": "ies"}),
                              ("esmda", {"ies_use_mda": True}, {"ies_reinflate_solver": "esmda"}),
                              ("enif", {"ies_use_enif": True}, {"ies_reinflate_solver": "enif"})]:
        _, phi_a = run_case(name + "_legacy", legacy)
        rec_b, phi_b = run_case(name + "_option", new)
        assert phi_a is not None and phi_b is not None, name + ": a run did not finish"
        assert phi_a.shape == phi_b.shape, name + ": phi files differ in shape"
        assert np.allclose(phi_a.values, phi_b.values, rtol=0.0, atol=0.0, equal_nan=True), \
            name + ": ies_reinflate_solver does not match the old flag"
        assert cycle_solvers(rec_b)[:1] == [name], name + ": solver not reported in the rec"

    # switching at each reinflation, every 2 iterations
    reinf = {"ies_n_iter_reinflate": 2, "ies_reinflate_factor": 1.0}
    rec, phi = run_case("switch", dict(reinf, ies_reinflate_solver="esmda,enif,ies"))
    got = cycle_solvers(rec)
    assert got[:3] == ["esmda", "enif", "ies"], "switch: wrong solver order {0}".format(got)
    assert "mda factor" in rec and "ensemble information filter solve" in rec and "glm factor" in rec, \
        "switch: not all three solves ran"
    assert phi is not None and np.isfinite(phi["mean"].values).all(), "switch: phi not finite"

    # the last entry is held once the list runs out
    rec, _ = run_case("hold_last", dict(reinf, ies_reinflate_solver="esmda,enif"))
    got = cycle_solvers(rec)
    assert len(got) >= 3 and got[0] == "esmda" and all(s == "enif" for s in got[1:]), \
        "hold_last: last entry not held {0}".format(got)

    # esmda after another solver starts its own inflation schedule
    rec, phi = run_case("ies_then_esmda", dict(reinf, ies_reinflate_solver="ies,esmda"))
    assert phi is not None and np.isfinite(phi["mean"].values).all(), "ies_then_esmda: phi not finite"

    # a bad entry stops the run with a clear message
    rec, _ = run_case("bad", {"ies_reinflate_solver": "ies,nope"}, noptmax=1)
    assert "not recognized" in rec, "bad entry: no clear error"


def tenpar_reinflate_multimodal_alpha_test():
    """ies_reinflate_multimodal_alpha: a single entry matches ies_multimodal_alpha exactly, a
    list changes alpha at each reinflation with the last entry held (0 turns the multimodal
    solve off for that cycle), and an entry outside [0,1] stops the run.  serial runs on the
    10 par xsec, so it is quick"""
    model_d = "ies_10par_xsec"
    template_d = scratch_template(os.path.join(model_d, "test_template"), suffix="_reinflate_mm_alpha")

    def run_case(name, options, noptmax=6):
        test_d = os.path.join(model_d, "master_reinflate_mm_alpha_" + name)
        if os.path.exists(test_d):
            shutil.rmtree(test_d)
        shutil.copytree(template_d, test_d)
        pst = pyemu.Pst(os.path.join(test_d, "pest.pst"))
        # see the note in tenpar_enif_approx_test: dont inherit whatever model command
        # the shared template was left with
        pst.model_command = ["mfnwt 10par_xsec.nam"]
        # 20 reals so alpha 0.5 gives each realization a neighbourhood of 10
        pst.pestpp_options = {"ies_num_reals": 20, "ies_lambda_mults": 1.0,
                              "lambda_scale_fac": 1.0, "ies_accept_phi_fac": 1000.0}
        pst.pestpp_options.update(options)
        pst.control_data.noptmax = noptmax
        pst.write(os.path.join(test_d, "pest.pst"))
        try:
            pyemu.os_utils.run("{0} pest.pst".format(exe_path), cwd=test_d)
        except Exception:
            pass
        rec_f = os.path.join(test_d, "pest.rec")
        rec = open(rec_f).read() if os.path.exists(rec_f) else ""
        phi_f = os.path.join(test_d, "pest.phi.actual.csv")
        phi = pd.read_csv(phi_f, index_col=0) if os.path.exists(phi_f) else None
        return rec, phi

    tag = "multimodal alpha for this reinflation cycle:"
    solve_tag = "multimodal solve for inflation factor"

    def cycle_alphas(rec):
        return [float(ln.split(tag)[1].strip()) for ln in rec.splitlines() if tag in ln]

    # a single entry gives exactly what ies_multimodal_alpha gave; dropped realizations are
    # nan in the phi file, so nan in the same place counts as equal
    _, phi_a = run_case("legacy", {"ies_multimodal_alpha": 0.5})
    rec_b, phi_b = run_case("option", {"ies_reinflate_multimodal_alpha": 0.5})
    assert phi_a is not None and phi_b is not None, "single entry: a run did not finish"
    assert phi_a.shape == phi_b.shape, "single entry: phi files differ in shape"
    assert np.allclose(phi_a.values, phi_b.values, rtol=0.0, atol=0.0, equal_nan=True), \
        "single entry: ies_reinflate_multimodal_alpha does not match ies_multimodal_alpha"
    assert cycle_alphas(rec_b)[:1] == [0.5], "single entry: alpha not reported in the rec"
    assert solve_tag in rec_b, "single entry: the multimodal solve did not run"

    # off for the first cycle, on after the first reinflation, every 2 iterations
    reinf = {"ies_n_iter_reinflate": 2, "ies_reinflate_factor": 1.0}
    rec, phi = run_case("switch", dict(reinf, ies_reinflate_multimodal_alpha="0.0,0.5"))
    got = cycle_alphas(rec)
    assert len(got) >= 3 and got[0] == 0.0 and all(a == 0.5 for a in got[1:]), \
        "switch: wrong alpha sequence (or last entry not held) {0}".format(got)
    lines = rec.splitlines()
    second_cycle = [i for i, ln in enumerate(lines) if tag in ln][1]
    mm_solves = [i for i, ln in enumerate(lines) if solve_tag in ln]
    assert len(mm_solves) > 0, "switch: the multimodal solve never ran"
    assert min(mm_solves) > second_cycle, "switch: the multimodal solve ran in the alpha 0 cycle"
    assert phi is not None and np.isfinite(phi["mean"].values).all(), "switch: phi not finite"

    # an entry outside [0,1] stops the run with a clear message
    rec, _ = run_case("bad", {"ies_reinflate_multimodal_alpha": "0.5,1.5"}, noptmax=1)
    assert "must be in [0,1]" in rec, "bad entry: no clear error"


def tenpar_ext_run_mgr_test():
    import inspect


    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_ext_run_mgr")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))

    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    
    src = inspect.getsource(modify_runstor)
    src = src.replace(",fail_every=None",",fail_every=1")
    with open(os.path.join(test_d,"do_the_thing.py"),'w') as f:
        f.write("import pyemu\nimport os\n")
        f.write(src)
        f.write("if __name__ == '__main__':\n")
        f.write("    modify_runstor()\n")


    pst_name = os.path.join(test_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.control_data.noptmax = -1
    pst.pestpp_options["ies_num_reals"] = 50 #hard coded later
    pst.model_command = "python do_the_thing.py"
    pst.write(pst_name,version=2)
    try:
        pyemu.os_utils.run("{0} pest.pst /e".format(exe_path),cwd=test_d)
    except:
        pass
    else:
        raise Exception("should have failed")

    src = inspect.getsource(modify_runstor)
    with open(os.path.join(test_d,"do_the_thing.py"),'w') as f:
        f.write("import pyemu\nimport os\n")
        f.write(src)
        f.write("if __name__ == '__main__':\n")
        f.write("    modify_runstor()\n")
    pyemu.os_utils.run("{0} pest.pst /e".format(exe_path),cwd=test_d)
    df = pd.read_csv(os.path.join(test_d,"pest.0.obs.csv"),index_col=0)
    assert np.all(df.values == 123456789.987)

    src = inspect.getsource(modify_runstor)
    src = src.replace(",fail_every=None",",fail_every=2")
    with open(os.path.join(test_d,"do_the_thing.py"),'w') as f:
        f.write("import pyemu\nimport os\n")
        f.write(src)
        f.write("if __name__ == '__main__':\n")
        f.write("    modify_runstor()\n")
    pyemu.os_utils.run("{0} pest.pst /e".format(exe_path),cwd=test_d)
    df = pd.read_csv(os.path.join(test_d,"pest.0.obs.csv"),index_col=0)
    print(df.shape)
    assert np.all(df.values == 123456789.987)
    assert df.shape[0] == 25


def tenpar_fixed_transform_test():
    

    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_fixed_transform")
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))

    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d,test_d)
    

    pst_name = os.path.join(test_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.control_data.noptmax = -1
    pst.pestpp_options["ies_num_reals"] = 50 #hard coded later
    par = pst.parameter_data
    par["partrans"] = "none"
    par.loc[pst.par_names[::2],"partrans"] = "fixed"
    par.loc[pst.par_names[::2],"offset"] = 5

    pst.write(os.path.join(test_d,"pest.pst"))

    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=test_d)
    pst = pyemu.Pst(pst_name)
    pe0 = pst.ies.paren0.copy()
    shutil.copy2(os.path.join(test_d,"pest.0.par.csv"),os.path.join(test_d,"restart_par.csv"))
    pst.pestpp_options["ies_par_en"] = "restart_par.csv"
    pst.write(os.path.join(test_d,"pest_trans.pst"))

    pyemu.os_utils.run("{0} pest_trans.pst".format(exe_path),cwd=test_d)
    pst = pyemu.Pst(pst_name)
    pe1 = pst.ies.paren0.copy()
    assert pe0.shape == pe1.shape
    diff =  np.abs(pe0.values - pe1.values)
    print(diff)
    print(diff.sum())
    assert diff.sum() < 1e-6
    



def run_chenoliver_model():
    import numpy as np
    import pyemu
    def _eval_chenoliver_model(x):
        results = np.zeros((4,x.shape[0]))
        results[0,:] = x * 8.0
        results[1,:] = ((2./12.)*(x**3)) - (x**2) + (8.0*x)
        results[2,:] = ((7./12.)*(x**3)) - ((7./2.)*x**2) + (8.*x)
        results[3,:] = ((20./12.)*x**3) - ((20.0/2.0)*x**2) + (8.*x)
        return results
    fname = "pest.rns"
    rs = pyemu.utils.helpers.RunStor(fname)
    df = rs.get_data()
    results = _eval_chenoliver_model(df.x.values)
    
    df.loc[:,"lin"] = results[0,:]
    df.loc[:,"weak"] = results[1,:]
    df.loc[:,"mod"] = results[2,:]
    df.loc[:,"high"] = results[3,:]
    df.loc[:,"xout"] = df.x.values
    df.to_csv("temp.csv")
    rs.update(df)
    
    
def chenoliver_test():
    ws = os.path.join("chenoliver_test","working")
    if os.path.exists(ws):
        shutil.rmtree(ws)
    os.makedirs(ws)
    # tpl_fname = os.path.join(ws,"pest.in.tpl")
    # with open(tpl_file,"w") as f:
    #     f.write("ptf ~\n")
    #     f.write("x, ~     x     ~\n")
    # ins_file = os.path.join(ws,"pest.out.ins")
    # with open(ins_file,'w') as f:

    pst = pyemu.Pst.from_par_obs_names(par_names=["x"],obs_names=["lin","weak","mod","high","xout"])
    par = pst.parameter_data
    par["parubnd"] = 10
    par["parlbnd"] = -10
    par["partrans"] = "none"
    par["parval1"] = -2
    par["standard_deviation"] = 1

    obs = pst.observation_data
    obs["obsval"] = 48
    obs["weight"] = 0.0
    obs["standard_deviation"] = 1
    obs.loc["xout","obsval"] = -2

    obs.loc["high","weight"] = 1
    obs.loc["xout","weight"] = 0
    obs.loc["xout","standard_deviation"] = 1

    pst.pestpp_options["ies_num_reals"] = 500
    pst.pestpp_options["ies_n_iter_reinflate"] = [-3,-1,-1,-1,9999]
    #pst.pestpp_options["ies_reinflate_factor"] = [2,1,1]
    pst.pestpp_options["ies_reinflate_num_reals"] = [50,100,-50]
    pst.pestpp_options["ies_multimodal_alpha"] = 0.1
    pst.pestpp_options["ies_lambda_dec_fac"] = 1.0

    pst.model_command = "python run_chenoliver_model.py"
    pst.pestpp_options["ies_use_approx"] = False
    import inspect
    lines = inspect.getsource(run_chenoliver_model)
    with open(os.path.join(ws,"run_chenoliver_model.py"),'w') as f:
        for line in lines:
            f.write(line)
        f.write("if __name__ == '__main__':\n")
        f.write("   run_chenoliver_model()\n\n")

    pst.control_data.noptmax = 20
    pst.write(os.path.join(ws,"pest.pst"),version=2)
    pyemu.os_utils.run("{0} pest.pst /e".format(exe_path),cwd=ws)



    
    
def large_invest():
    t_d = os.path.join("temp","template")
    if os.path.exists(t_d):
        shutil.rmtree(t_d)
    os.makedirs(t_d)
    npar = 30000
    nobs = 60000
    pnames = ["ppppppppppppppppppppppppppppppppppp{0:07d}".format(i) for i in range(npar)]

    onames = ["ooooooooooooooooooooooooooooooooooo{0:07d}".format(i) for i in range(nobs)]
    pst = pyemu.Pst.from_par_obs_names(pnames,onames)
    obs = pst.observation_data
    obs["obsval"] = np.random.normal(0,1,nobs)
    par = pst.parameter_data
    par["parval1"] = 1.0
    par["parubnd"] = 1.1
    par["parlbnd"] = 0.9
    
    pst.pestpp_options["check_tplins"] = False
    pst.pestpp_options["ies_num_reals"] = 600
    pst.pestpp_options["ies_multimodal_alpha"] = 0.75
    pst.pestpp_options["save_dense"] = True
    pst.pestpp_options["ies_num_threads"] = 10
    pst.model_command = "ls"
    pst.control_data.noptmax = 1
    pst.write(os.path.join(t_d,"pest.pst"),version=2)

    pyemu.os_utils.run("{0} pest.pst /e".format(exe_path),cwd=t_d)


def tenpar_xsec_combined_autoadaloc_mm_stress_test():
    """testing combined matrix + autoadaloc"""
    model_d = "ies_10par_xsec"
    test_d = os.path.join(model_d, "master_comb_aal_mm_stress")
    # a private copy: the second run below executes in a template dir, and that used to be the
    # tracked test_template
    template_d = scratch_template(os.path.join(model_d, "test_template"))

    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)

    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    pst.pestpp_options = {}
    pst.pestpp_options["ies_num_reals"] = 30
    
    mat = pyemu.Matrix.from_names(pst.nnz_obs_names, pst.adj_par_names).to_dataframe()
    mat.loc[:, :] = 1
    mat.loc[:, pst.adj_par_names[::2]] = 0
    pyemu.Matrix.from_dataframe(mat).to_ascii(os.path.join(template_d, "loc.mat"))

    pst.pestpp_options["ies_localizer"] = "loc.mat"
    pst.pestpp_options["ies_autoadaloc"] = True
    pst.pestpp_options["ies_verbose_level"] = 3
    pst.pestpp_options["ies_debug_fail_remainder"] = True
    pst.pestpp_options["ies_debug_fail_subset"] = True
    pst.pestpp_options["ies_debug_bad_phi"] = True
    pst.pestpp_options["ies_multimodal_alpha"] = 0.99
    
    pst.control_data.noptmax = 10
    # run all 10 - the point is to keep failing and dropping reals every iteration, and the
    # phi stall criteria would otherwise stop it a couple short
    pst.control_data.nphistp = 1000
    pst.control_data.nphinored = 1000

    pst.write(os.path.join(template_d, "pest_aal_restart.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_aal_restart.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    check_debug_fail_run(test_d, "pest_aal_restart", pst.control_data.noptmax, 30, subset=True)

    pst.pestpp_options["ies_lambda_mults"] = [1.0]
    pst.pestpp_options["lambda_scale_fac"] = [1.0]
    pst.pestpp_options["ies_use_phi_lambda_iters"] = True
    test_d2 = test_d + "_serial"
    if os.path.exists(test_d2):
        shutil.rmtree(test_d2)
    shutil.copytree(template_d, test_d2)
    pst.write(os.path.join(test_d2, "pest_aal_restart.pst"))
    pyemu.os_utils.run("{0} pest_aal_restart.pst".format(exe_path),cwd=test_d2)
    # one lambda and one scale factor: no subset testing, so neither fail_subset nor
    # fail_remainder (which fails a run of the remainder after the subset) has anything to do -
    # only the bad phi drop applies
    check_debug_fail_run(test_d2, "pest_aal_restart", pst.control_data.noptmax, 30, subset=False)


def check_debug_fail_run(m_d, case, noptmax, num_reals, subset):
    """check a run with the ies_debug_* failure flags on: it still reached noptmax, the flags
    actually failed/dropped realizations, and the ensemble shrank by them"""
    phi = pd.read_csv(os.path.join(m_d, case + ".phi.actual.csv"))
    print(phi.loc[:, ["iteration", "total_runs", "mean"]])
    assert phi.iteration.max() == noptmax, "{0} stopped at iteration {1}".format(m_d, phi.iteration.max())
    with open(os.path.join(m_d, case + ".rec"), 'r') as f:
        rec = f.read()
    assert "dropping realizations as bad" in rec
    if subset:
        assert "ies_debug_fail_remainder is True, failing" in rec
        assert "'ies_debug_fail_subset' is true, failing" in rec
    pr = pd.read_csv(os.path.join(m_d, case + ".0.par.csv"), index_col=0)
    pt = pd.read_csv(os.path.join(m_d, case + ".{0}.par.csv".format(noptmax)), index_col=0)
    print("reals: prior", pr.shape[0], "final", pt.shape[0])
    assert pr.shape[0] == num_reals
    assert 0 < pt.shape[0] < pr.shape[0]


    



def plot_mm_weight_beta_experiment(csv_name=None, model_d="mm_beta_exp", noptmax=3, fps=1):
    """visualize the mm_weight_beta_experiment results.  For each phi_weight value, produces:
    (1) posterior metrics vs beta, one line per ensemble size, and (2) an animated gif of the
    (par1,par2) ensembles across iterations (rows = ensemble size, cols = beta) with the unit
    circle overlaid.  The prior (iteration 0) ensemble is drawn as washed-out grey dots on every
    frame so collapse/coverage is visible.  Output files are suffixed with the phi_weight."""
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter
    import glob, re
    if csv_name is None:
        csv_name = os.path.join(model_d, "mm_weight_beta_experiment.csv")
    df = pd.read_csv(csv_name)
    # support older results that have no phi_weight column
    if "phi_weight" not in df.columns:
        df = df.copy()
        df["phi_weight"] = np.nan
    phi_weights = sorted(df.phi_weight.dropna().unique()) if df.phi_weight.notna().any() else [None]

    metrics = [("phi_mean", "mean phi"),
               ("radius_std", "radius std (ring tightness)"),
               ("coverage", "angular coverage (frac of 36 bins)"),
               ("ring_resid_mean", "mean |radius - 1|")]
    saved = []
    for pw in phi_weights:
        if pw is None:
            sub_df = df
            suffix, pw_label = "", "default"
            def tag_of(n, b):
                return "n{0}_b{1}".format(n, str(b).replace(".", "p"))
        else:
            sub_df = df.loc[df.phi_weight == pw]
            pwstr = str(pw).replace(".", "p")
            suffix, pw_label = "_pw" + pwstr, "phi_weight={0}".format(pw)
            def tag_of(n, b, pwstr=pwstr):
                return "n{0}_b{1}_pw{2}".format(n, str(b).replace(".", "p"), pwstr)
        betas = sorted(sub_df.beta.unique())
        nreals = sorted(sub_df.num_reals.unique())

        # (1) metric-vs-beta line plots
        fig, axes = plt.subplots(2, 2, figsize=(11, 8))
        for ax, (col, title) in zip(axes.flatten(), metrics):
            for n in nreals:
                s = sub_df.loc[sub_df.num_reals == n].sort_values("beta")
                ax.plot(s.beta, s[col], marker='o', label="N={0}".format(n))
            ax.set_xlabel("beta (ies_multimodal_weight_exponent)")
            ax.set_ylabel(title)
            ax.set_title(title)
            ax.grid(True)
        axes.flatten()[0].legend(title="ensemble size")
        fig.suptitle("multimodal weight exponent vs circle-problem metrics ({0})".format(pw_label))
        fig.tight_layout()
        metric_pdf = os.path.join(model_d, "mm_weight_beta_metrics{0}.pdf".format(suffix))
        fig.savefig(metric_pdf)
        plt.close(fig)

        # (2) animated scatter grid of the ensembles across iterations
        def load(n, b, it):
            pcsv = os.path.join(model_d, "master_" + tag_of(n, b), "mm1.{0}.par.csv".format(it))
            if not os.path.exists(pcsv):
                return None
            pe = pd.read_csv(pcsv, index_col=0)
            pe.columns = pe.columns.str.lower()
            return pe["par1"].values, pe["par2"].values

        # discover the iterations actually present on disk (don't rely on the noptmax arg)
        found = set()
        for n in nreals:
            for b in betas:
                for f in glob.glob(os.path.join(model_d, "master_" + tag_of(n, b), "mm1.*.par.csv")):
                    m = re.search(r"mm1\.(\d+)\.par\.csv$", os.path.basename(f))
                    if m:
                        found.add(int(m.group(1)))
        iters = sorted(found) if len(found) > 0 else list(range(0, noptmax + 1))
        last_iter = iters[-1] if len(iters) > 0 else noptmax
        prior = {(n, b): load(n, b, 0) for n in nreals for b in betas}
        ens = {(n, b, it): load(n, b, it) for n in nreals for b in betas for it in iters}

        theta = np.linspace(0, 2 * np.pi, 200)
        fig, axes = plt.subplots(len(nreals), len(betas),
                                 figsize=(2.4 * len(betas), 2.4 * len(nreals)), squeeze=False)

        def draw_frame(it):
            for i, n in enumerate(nreals):
                for j, b in enumerate(betas):
                    ax = axes[i][j]
                    ax.clear()
                    ax.plot(np.cos(theta), np.sin(theta), 'r-', lw=0.8)
                    # prior ensemble as washed-out grey dots on every frame
                    pr = prior[(n, b)]
                    if pr is not None:
                        ax.scatter(pr[0], pr[1], s=4, alpha=0.2, color='0.7')
                    cur = ens[(n, b, it)]
                    if cur is not None:
                        ax.scatter(cur[0], cur[1], s=4, alpha=0.6, color='b')
                    ax.set_xlim(-2, 2)
                    ax.set_ylim(-2, 2)
                    ax.set_aspect("equal")
                    ax.set_xticks([])
                    ax.set_yticks([])
                    if i == 0:
                        ax.set_title("beta={0}".format(b), fontsize=8)
                    if j == 0:
                        ax.set_ylabel("N={0}".format(n), fontsize=8)
            fig.suptitle("circle-problem ensemble, iteration {0} of {1} ({2}, grey = prior)".format(it, last_iter, pw_label))
            return []

        anim = FuncAnimation(fig, draw_frame, frames=iters, blit=False)
        gif_name = os.path.join(model_d, "mm_weight_beta_scatter{0}.gif".format(suffix))
        anim.save(gif_name, writer=PillowWriter(fps=fps))
        plt.close(fig)
        saved.extend([metric_pdf, gif_name])
    print("saved plots:", ", ".join(saved))


def synth2d_enif_test(nrow=25, ncol=25, num_reals=50, noptmax=3, plot=True):
    """2-D synthetic high-dimensional test: pestpp-ies vs the ensemble
    information filter, on a problem where a real geostatistical prior
    covariance is available.

    hk and sy are parameterised at grid scale AND pilot points, so the parameter
    count scales with nrow/ncol - that is the dial for problem dimension.  both
    methods get the same prior ensemble and the same seed, so what is being
    compared is the upgrade itself.

    enif needs the prior COVARIANCE, not just an ensemble drawn from it, which is
    why this problem writes both.
    """
    import synth2d_setup
    import synth2d_viz

    if synth2d_setup.find_mf6() is None:
        # no model, no test - say so rather than dying later on a path that does not
        # exist.  this is how it shows up on ci when test_bin has no mf6 for the platform
        import unittest
        raise unittest.SkipTest("no mf6 on the path or in ~/bin - skipping the 2-D synthetic test")

    model_d = "synth2d"
    template_d = os.path.join(model_d, "template")
    truth_d = os.path.join(model_d, "template_org")
    if not os.path.exists(os.path.join(template_d, "synth2d.pst")):
        os.makedirs(model_d, exist_ok=True)
        synth2d_setup.setup(new_d=template_d, nrow=nrow, ncol=ncol)

    master_dirs = {}
    for tag, extra in (("ies", {}), ("enif", {"ies_use_enif": "true"})):
        t_d = scratch_template(template_d, suffix="_" + tag)
        m_d = os.path.join(model_d, "master_" + tag)
        pst = pyemu.Pst(os.path.join(t_d, "synth2d.pst"))
        pst.pestpp_options = {
            "ies_par_en": "prior_pe.jcb",
            "parcov_filename": "prior_cov.jcb",
            "ies_num_reals": num_reals,
            "ies_include_base": "false",
            "random_seed": 112358,
            "save_binary": "true",
        }
        pst.pestpp_options.update(extra)
        pst.control_data.noptmax = noptmax
        pst.write(os.path.join(t_d, "synth2d.pst"), version=2)
        pyemu.os_utils.start_workers(t_d, exe_path, "synth2d.pst",
                                     num_workers=10, worker_root=model_d,
                                     master_dir=m_d)
        shutil.rmtree(t_d, ignore_errors=True)
        master_dirs[tag] = m_d

    phis = {}
    for tag, m_d in master_dirs.items():
        df = pd.read_csv(os.path.join(m_d, "synth2d.phi.actual.csv"))
        phis[tag] = df["mean"].values
        print(tag, "mean phi by iteration:", np.round(df["mean"].values, 2))

    for tag, v in phis.items():
        assert v[-1] < v[0], "{0}: phi did not improve ({1:.1f} -> {2:.1f})".format(
            tag, v[0], v[-1])

    if plot:
        synth2d_viz.plot_all(master_dirs, template_d, truth_d,
                             out_d=os.path.join(model_d, "figs"))
    return master_dirs, phis


def tenpar_reg_factor_default_test():
    """trap for the ies_reg_factor default.  with ies_use_approx false the prior pull
    (upgrade_2) goes in with weight |ies_reg_factor|, and the default 0 has to mean
    weight 1 - for about a year the guard was >= 0 instead of > 0, so the default
    multiplied the pull by zero and the full solution was bit-identical to the approx
    one.  serial runs on the 10 par xsec:
    default reg_factor == reg_factor -1 (both weight 1, no reg phi), both differ from
    approx, and a positive reg_factor shows up in the regul phi file"""
    model_d = "ies_10par_xsec"
    template_d = scratch_template(os.path.join(model_d, "test_template"), suffix="_regfac_default")
    pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))
    pnames = pst.adj_par_names

    def run_case(name, options, noptmax=3):
        test_d = os.path.join(model_d, "master_regfac_default_" + name)
        if os.path.exists(test_d):
            shutil.rmtree(test_d)
        shutil.copytree(template_d, test_d)
        p = pyemu.Pst(os.path.join(test_d, "pest.pst"))
        p.model_command = ["mfnwt 10par_xsec.nam"]
        p.observation_data.loc[:, "weight"] = 10.0
        p.svd_data.maxsing = 100
        p.svd_data.eigthresh = 1.0e-7
        # one lambda, always accepted, no bounds: the saved ensembles are the raw step
        p.pestpp_options = {"ies_num_reals": 10, "ies_lambda_mults": 1.0,
                            "lambda_scale_fac": 1.0, "ies_accept_phi_fac": 1000.0,
                            "ies_initial_lambda": 10.0, "ies_enforce_bounds": "false",
                            "ies_subset_size": 100}
        p.pestpp_options.update(options)
        p.control_data.noptmax = noptmax
        p.write(os.path.join(test_d, "pest.pst"), version=2)
        pyemu.os_utils.run("{0} pest.pst".format(exe_path), cwd=test_d)
        phi = pd.read_csv(os.path.join(test_d, "pest.phi.actual.csv"))
        pe = pd.read_csv(os.path.join(test_d, "pest.{0}.par.csv".format(noptmax)), index_col=0)
        regul = pd.read_csv(os.path.join(test_d, "pest.phi.regul.csv"))
        return phi, pe, regul

    for tag, base in (("ies", {}),):
        full = dict(base, ies_use_approx="false")
        phi_d, pe_d, reg_d = run_case(tag + "_default", full)
        phi_n, pe_n, reg_n = run_case(tag + "_neg1", dict(full, ies_reg_factor=-1.0))
        phi_a, pe_a, reg_a = run_case(tag + "_approx", dict(base, ies_use_approx="true"))
        phi_p, pe_p, reg_p = run_case(tag + "_pos1", dict(full, ies_reg_factor=1.0))
        print(tag, "default", np.round(phi_d["mean"].values, 3))
        print(tag, "approx ", np.round(phi_a["mean"].values, 3))
        print(tag, "neg1   ", np.round(phi_n["mean"].values, 3))
        print(tag, "pos1   ", np.round(phi_p["mean"].values, 3))
        # the pull is off at iteration 1 either way, so full and approx have to agree there
        d1 = abs(phi_d["mean"].values[1] - phi_a["mean"].values[1])
        assert d1 < 1.0e-6, "{0}: full and approx differ at iteration 1 by {1}".format(tag, d1)
        # and disagree after, or the pull is dead
        d = np.abs(pe_d.loc[pe_a.index, pnames].values - pe_a.loc[:, pnames].values).max()
        assert d > 1.0e-6, "{0}: default full solution is the approx one, the prior pull is dead".format(tag)
        # default and -1 are both weight 1 with no reg phi, so bit identical
        d = np.abs(pe_d.loc[pe_n.index, pnames].values - pe_n.loc[:, pnames].values).max()
        assert d == 0.0, "{0}: default and reg_factor -1 differ by {1}".format(tag, d)
        # reg phi only gets added for a positive reg_factor
        rcols = [c for c in reg_p.columns if c not in phi_p.columns[:6]]
        assert reg_p[rcols].iloc[-1].abs().sum() > 0.0, tag + ": positive reg_factor left the regul phi at zero"
        for r, nm in ((reg_d, "default"), (reg_n, "neg1")):
            tot = r[rcols].iloc[-1].abs().sum() if len(r) > 0 else 0.0
            assert tot == 0.0, "{0} {1}: regul phi is {2} but should be zero".format(tag, nm, tot)


def tenpar_enif_inflate_test():
    """enif reports what the unexplained-variance noise inflation did: a per-observation
    csv each iteration (case.N.enif_obs_inflate.csv) and a per-group summary in the rec.
    serial runs on the 10 par xsec, covariance path and graph path, inflation on and
    off.  checks the csv arithmetic against the control file weights, that the rec
    section is there once per iteration, and that with the inflation off the effective
    weight is the control file weight while the would-be ratio is still reported"""
    model_d = "ies_10par_xsec"
    template_d = scratch_template(os.path.join(model_d, "test_template"), suffix="_enif_inflate")
    pst = pyemu.Pst(os.path.join(template_d, "pest.pst"))
    pnames = pst.adj_par_names
    n = len(pnames)
    adj = np.eye(n)
    for i in range(n - 1):
        adj[i, i + 1] = adj[i + 1, i] = 1.0
    pyemu.Matrix(x=adj, row_names=pnames, col_names=pnames).to_coo(
        os.path.join(template_d, "graph_chain.jcb"))

    def run_case(name, options, noptmax=2):
        test_d = os.path.join(model_d, "master_enif_inflate_" + name)
        if os.path.exists(test_d):
            shutil.rmtree(test_d)
        shutil.copytree(template_d, test_d)
        p = pyemu.Pst(os.path.join(test_d, "pest.pst"))
        p.model_command = ["mfnwt 10par_xsec.nam"]
        # two groups with different weights so the group summary has something to sort
        obs = p.observation_data
        obs.loc[:, "weight"] = 10.0
        half = obs.obsnme.values[: len(obs) // 2]
        obs.loc[half, "weight"] = 2.0
        obs.loc[half, "obgnme"] = "grpa"
        obs.loc[obs.obgnme != "grpa", "obgnme"] = "grpb"
        # more realizations than parameters, so the regressed H is overdetermined and
        # leaves something unexplained.  with fewer, H interpolates the ensemble and
        # the unexplained variance is roundoff, which is a real finding but a useless test
        p.pestpp_options = {"ies_num_reals": 30, "ies_lambda_mults": 1.0,
                            "lambda_scale_fac": 1.0, "ies_accept_phi_fac": 1000.0,
                            "ies_use_enif": "true"}
        p.pestpp_options.update(options)
        p.control_data.noptmax = noptmax
        p.write(os.path.join(test_d, "pest.pst"), version=2)
        pyemu.os_utils.run("{0} pest.pst".format(exe_path), cwd=test_d)
        rec = open(os.path.join(test_d, "pest.rec")).read()
        dfs = {}
        for i in range(1, noptmax + 1):
            f = os.path.join(test_d, "pest.{0}.enif_obs_inflate.csv".format(i))
            assert os.path.exists(f), name + ": missing " + f
            df = pd.read_csv(f, index_col=0)
            # pest++ writes names as they are in the control file, pyemu lower-cases them
            df.index = df.index.str.lower()
            df.loc[:, "group"] = df.group.str.lower()
            dfs[i] = df
        return p, rec, dfs

    cols = ["group", "weight", "noise_var", "unexplained_var", "inflated_var",
            "inflate_ratio", "effective_weight"]
    for path, extra in [("cov", {}), ("graph", {"ies_enif_graph": "graph_chain.jcb"})]:
        for tag, applied in (("on", True), ("off", False)):
            p, rec, dfs = run_case(path + "_" + tag,
                                   dict(extra, ies_enif_resid_inflate=str(applied).lower()))
            header = "enif observation noise inflation summary, iteration"
            assert rec.count(header) == len(dfs), "{0} {1}: rec has {2} summaries for {3} iterations".format(
                path, tag, rec.count(header), len(dfs))
            expect = "applied to the update: yes" if applied else "applied to the update: no"
            assert expect in rec, "{0} {1}: rec does not say whether the inflation was applied".format(path, tag)
            for it, df in dfs.items():
                assert list(df.columns) == cols, "{0} {1}: unexpected columns {2}".format(path, tag, df.columns)
                assert set(df.index) == set(p.nnz_obs_names), "{0} {1}: csv rows are not the nonzero obs".format(path, tag)
                w = p.observation_data.loc[df.index, "weight"].values
                g = p.observation_data.loc[df.index, "obgnme"].values
                assert (df.group.values == g).all(), "{0} {1}: groups dont match the control file".format(path, tag)
                assert np.allclose(df.weight.values, w), "{0} {1}: weights dont match the control file".format(path, tag)
                assert np.allclose(df.noise_var.values, 1.0 / w ** 2), "{0} {1}: noise var is not 1/w^2".format(path, tag)
                assert (df.unexplained_var.values >= 0.0).all(), "{0} {1}: negative unexplained variance".format(path, tag)
                assert np.allclose(df.inflate_ratio.values, (df.noise_var + df.unexplained_var) / df.noise_var), \
                    "{0} {1}: ratio is not (noise+unexp)/noise".format(path, tag)
                if applied:
                    assert np.allclose(df.inflated_var.values, df.noise_var + df.unexplained_var), \
                        "{0} {1}: inflated var is not noise + unexplained".format(path, tag)
                    assert (df.effective_weight.values <= w + 1.0e-12).all(), \
                        "{0} {1}: inflation increased a weight".format(path, tag)
                else:
                    assert np.allclose(df.inflated_var.values, df.noise_var), \
                        "{0} {1}: inflation off but the used variance is not the noise variance".format(path, tag)
                    assert np.allclose(df.effective_weight.values, w), \
                        "{0} {1}: inflation off but the effective weight is not the weight".format(path, tag)
                assert np.allclose(df.effective_weight.values, 1.0 / np.sqrt(df.inflated_var)), \
                    "{0} {1}: effective weight is not 1/sqrt(inflated var)".format(path, tag)
                # the rec group summary should list both groups
                for grp in ("grpa", "grpb"):
                    assert grp in rec, "{0} {1}: group {2} missing from the rec summary".format(path, tag, grp)
            print(path, tag, "iteration 1 mean ratio by group:",
                  dfs[1].groupby("group").inflate_ratio.mean().round(3).to_dict())
            # something has to be unexplained, or the report is checking zeros
            assert dfs[1].inflate_ratio.max() > 1.001, path + ": H explains every observation to roundoff, nothing to report"


if __name__ == "__main__":

    #synth2d_enif_test()
    #chenoliver_test()
    #multimodal_test()
    #mm_weight_beta_experiment()
    #plot_mm_weight_beta_experiment()
    #tenpar_fixed_transform_test()

    #tenpar_adjust_weights_test()
    #large_invest()
    #tenpar_fixed_transform_test()
    #tenpar_reg_factor_test()
    #tenpar_ext_run_mgr_test()
    #freyberg_pdc_test()
    #tenpar_mean_iter_test()
    #tenpar_reinflate_num_reals_test()
    #freyberg_reinflate_num_reals_invest()
    #compared_freyberg_inflate_runs()
    #tenpar_mean_iter_test_sched()
    #tenpar_uniformdist_invest()
    #temp_plot()
    #tenpar_mean_iter_sched_phifac_test()
    #tenpar_consistency_test()
    #freyberg_regfac_invest()
    #freyberg_relaxation_invest()
    #tenpar_relaxation_invest()
    #tenpar_reg_factor_test()
    #tenpar_high_phi_test()
    #tenpar_iqr_bad_phi_sigma_test()
    #multimodal_test()
    #plot_mm1_sweep_results()
    #plot_mm1_results()
    #plot_mm1_results_seq()
    #tenpar_fixed_restart_test()
    #freyberg_stacked_pe_invest()
    #freyberg_mean_invest()
    #exit()
    #tenpar_adjust_weights_test()
    #tenpar_uniformdist_invest()
    #temp_plot()
    #tenpar_fixed_restart_test()
    #tenpar_xsec_aal_sigma_dist_test()
    #tenpar_consistency_test()
    #tenpar_mean_iter_sched_phifac_test()
    #tenpar_mean_iter_test_sched()
    #zdt1_weight_test()
    #tenpar_adjust_weights_test()
    #exit()

    #freyberg_stacked_pe_invest()

    #hosaki_invest(b_d="hosaki_seq")
    #plot_hosaki(b_d="hosaki_seq",n_iter_mean=[-1,-2,-4,999])
    #hosaki_invest(use_ineq=True,b_d="hosaki_ineq_seq",n_iter_mean=[-1,-2,-4,999])
    #plot_hosaki(b_d="hosaki_ineq_seq")
    #hosaki_invest(use_ineq=True,b_d="hosaki_ineq_best_seq",n_iter_mean=[-1,-2,-4,999])
    #plot_hosaki(b_d="hosaki_ineq_best")

    

    # poly_n_iter_mean_invest(b_d="poly_bps")
    # plot_poly(b_d="poly_bps")
    # poly_n_iter_mean_invest("poly_bps_ineq",use_ineq=True)
    # plot_poly(b_d="poly_bps_ineq")
    # poly_n_iter_mean_invest(b_d="poly_bps_minphi",n_iter_mean=-3)
    # plot_poly(b_d="poly_bps_minphi")
    #freyberg_center_on_test()
    #multimodal_test()
    #tenpar_adjust_weights_test()
    #tenpar_noise_invest()
    #shutil.copy2(os.path.join("..","exe","windows","x64","Debug","pestpp-ies.exe"),os.path.join("..","bin","win","pestpp-ies.exe"))
    #twopar_freyberg_resp_surface_invest()
    #plot_twopar_resp_results()
    #tenpar_high_phi_test()
    #zdt1_weight_test()
    #tenpar_mean_iter_test()
    #freyberg_center_on_test()
    #freyberg_rcov_test()
    #tenpar_upgrade_on_disk_test_weight_ensemble_test()
    # tenpar_base_run_test()
    #tenpar_adjust_weights_test()
    #tenpar_drop_violations_test()
    # tenpar_adjust_weights_test_by_real()
    # tenpar_base_par_file_test()
    # tenpar_xsec_autoadaloc_test()
    # tenpar_xsec_combined_autoadaloc_test()
    # tenpar_xsec_aal_sigma_dist_test()
    # tenpar_by_vars_test()
    # tenpar_xsec_aal_invest()
    # temp()
    # tenpar_localize_how_test()
    # clues_longnames_test()
    # freyberg_local_threads_test()
    # freyberg_aal_test()
    #tenpar_high_phi_test()
    #tenpar_adjust_weights_test()
    # freyberg_svd_draws_invest()
    #tenpar_xsec_aal_sigma_dist_test()
    # freyberg_combined_aal_test()
    # freyberg_aal_invest()
    # tenpar_high_phi_test()
    # freyberg_center_on_test()
    #freyberg_pdc_test()
    # freyberg_rcov_tet()
    # freyberg_center_on_test()
    #tenpar_align_test()
    #tenpar_align_test_2()
    # tenpar_covloc_test()
    #tenpar_upgrade_on_disk_test()
    #multimodal_test()
    #mm_invest()
    #plot_mm1_sweep_results()
    #plot_mm1_results(None, func="circle", show_info=True)
    #plot_mm1_results(None, func="circle", show_info=True,mm_d = os.path.join("mm1","master_mm_phifac_byreal_circle"))
    #plot_mm1_results(None, func="circle", show_info=True,mm_d = os.path.join("mm1","master_mm_centeron_phifac_circle"))

    
    
    #mm_invest()
    zdt1_weight_test()
    #plot_zdt1_results(15)
    
    #tenpar_upgrade_on_disk_test_with_fixed()
    #tenpar_upgrade_on_disk_test_with_fixed2()
    #tenpar_high_phi_test()
    #freyberg_pdc_test()
    #tenpar_upgrade_on_disk_test_weight_ensemble_test()
    #invest()
    #tenpar_extra_binary_vars_test()
    #tenpar_covloc_test()
