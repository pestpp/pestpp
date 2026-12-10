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


if __name__ == "__main__":
    multimodal_test()
    chenoliver_test()
    synth2d_enif_test()
