# TODO: test variance and mean of draws, add chenoliver and test approx and full solution
import os
import shutil
import platform
import numpy as np
import pandas as pd
import platform
import matplotlib.pyplot as plt
import pyemu

from fixture_utils import scratch_template
bin_path = os.path.join("test_bin")
if "linux" in platform.platform().lower():
    bin_path = os.path.join(bin_path, "linux")
elif "darwin" in platform.platform().lower() or "mac" in platform.platform().lower():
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
    exe_path = os.path.join(bin_path, "win", "pestpp-glm.exe")
elif "darwin" in platform.platform().lower() or "mac" in platform.platform().lower():
    exe_path = os.path.join(bin_path, "mac", "pestpp-glm")
else:
    exe_path = os.path.join(bin_path, "linux", "pestpp-glm")
port = 4016


def tenpar_superpar_restart_test():
    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_basic_restart_test2")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.parameter_data.loc[:, "partrans"] = "log"
    # pst.parameter_data.loc[pst.par_names[:2],"partrans"] = "log"
    pst.control_data.noptmax = -1
    pst_name = os.path.join(template_d, "pest_restart.pst")
    pst.write(pst_name)
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_restart.pst", num_workers=5,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    shutil.copy2(os.path.join(test_d, "pest_restart.jcb"), os.path.join(template_d, "restart.jcb"))
    shutil.copy2(os.path.join(test_d, "pest_restart.rei"), os.path.join(template_d, "restart.rei"))
    pst.pestpp_options["base_jacobian"] = "restart.jcb"
    pst.pestpp_options["hotstart_resfile"] = "restart.rei"
    pst.control_data.noptmax = -1
    pst.pestpp_options["glm_num_reals"] = 10
    pst_name = os.path.join(template_d, "pest_restart1.pst")
    pst.write(pst_name)
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_restart1.pst", num_workers=5,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    pst = pyemu.Pst(os.path.join(test_d, "pest_restart1.pst"))
    print(pst.phi)
    assert pst.phi == 50.0
    assert os.path.exists(os.path.join(test_d, "pest_restart1.post.obsen.csv"))

    pst.control_data.noptmax = 5
    pst.pestpp_options["glm_num_reals"] = 10
    pst_name = os.path.join(template_d, "pest_restart1.pst")
    pst.write(pst_name)
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_restart1.pst", num_workers=5,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    pst = pyemu.Pst(os.path.join(test_d, "pest_restart1.pst"))
    print(pst.phi)
    #heads are saved to 3 decimals and the two nz obs have weight 10, so phi comes in steps of
    #(10 * 0.001)^2 = 1e-4.  one head a single step off is converged - windows lands there
    assert pst.phi <= 1.0e-4 + 1.0e-10, pst.phi
    assert os.path.exists(os.path.join(test_d, "pest_restart1.post.obsen.csv"))
    assert os.path.exists(os.path.join(test_d, "pest_restart1.post.obsen.csv"))
    par_unc1 = pd.read_csv(os.path.join(test_d, "pest_restart1.par.usum.csv"), index_col=0)

    cov = pyemu.Cov.from_parameter_data(pst)
    cov.to_binary(os.path.join(template_d, "prior.jcb"))
    pst.pestpp_options["parcov"] = "prior.jcb"
    pst.write(pst_name)
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_restart1.pst", num_workers=5,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    assert os.path.exists(os.path.join(test_d, "pest_restart1.post.obsen.csv"))
    par_unc2 = pd.read_csv(os.path.join(test_d, "pest_restart1.par.usum.csv"), index_col=0)

    diff = par_unc1 - par_unc2
    print(diff.apply(np.abs).sum())
    assert diff.apply(np.abs).sum().sum() == 0.0


def tenpar_user_lambdas_unchanged_test():
    """A user-supplied lambda vector is used as given, not walked between iterations.

    pestpp-glm adapts its lambda window when the best lambda lands on an edge: it appends a
    value an order of magnitude further out and drops the one at the other end. Reasonable for
    the default window; wrong when the control file names the lambdas, and actively
    destructive for a single value - there first == last == best by construction, so the
    "best is at the top edge" branch fires every time and multiplies the lambda by ten each
    iteration.

    Two iterations is the minimum that can catch it. The walk happens at the END of an
    iteration, so with noptmax=1 the rewritten vector is never used and nothing looks wrong.
    """
    import re

    model_d = "glm_10par_xsec"
    template_d = scratch_template(os.path.join(model_d, "template"))
    test_d = os.path.join(model_d, "master_user_lambdas")
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)

    the_lambda = 5.0
    pst = pyemu.Pst(os.path.join(test_d, "pest.pst"))
    pst.pestpp_options = {}
    pst.pestpp_options["lambdas"] = the_lambda
    pst.control_data.noptmax = 2
    pst.write(os.path.join(test_d, "pest_lam.pst"))
    pyemu.os_utils.run("{0} pest_lam.pst".format(exe_path), cwd=test_d)

    rec = open(os.path.join(test_d, "pest_lam.rec")).read()

    offenders = [l.strip() for l in rec.split("\n") if "Extending lambda_vec" in l]
    assert not offenders, \
        "pestpp-glm rewrote a user-supplied lambda vector:\n  " + "\n  ".join(offenders)

    used = {float(v) for v in re.findall(r"lambda\s*=\s*([0-9.eE+-]+)", rec, re.I)}
    used |= {float(v) for v in re.findall(r"current lambda:\s*([0-9.eE+-]+)", rec, re.I)}
    assert used, "no lambda values found in the rec file - has the reporting changed?"
    assert all(abs(v - the_lambda) < 1.0e-8 for v in used), \
        "expected only lambda {0} across both iterations, found {1}".format(
            the_lambda, sorted(used))


def tenpar_base_test():
    """tenpar basic test"""

    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_basic_test2")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # shutil.copytree(template_d, test_d)
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.parameter_data.loc[:, "partrans"] = "log"
    # pst.parameter_data.loc[:,"parval1"] = pst.parameter_data.parubnd

    pst.pestpp_options = {}
    pst.pestpp_options["glm_num_reals"] = 10
    pst.control_data.noptmax = 3

    # pst.pestpp_options["ies_verbose_level"] = 3
    pst_name = os.path.join(template_d, "pest_basic.pst")
    pst.write(pst_name)
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_basic.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    pst_master = pyemu.Pst(os.path.join(test_d, "pest_basic.pst"))
    print(pst_master.phi)
    assert pst_master.phi < 1.0e-10, pst_master.phi
    assert os.path.exists(os.path.join(test_d, "pest_basic.post.obsen.csv"))

    pst.parameter_data.loc[pst.par_names[1:], "partrans"] = "fixed"
    pst.write(pst_name)
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_basic.pst", num_workers=5,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    pst_master = pyemu.Pst(os.path.join(test_d, "pest_basic.pst"))
    print(pst_master.phi)
    assert pst_master.phi < 1.0e-10, pst_master.phi
    assert os.path.exists(os.path.join(test_d, "pest_basic.post.obsen.csv"))

    pst.parameter_data.loc[pst.par_names[0], "parval1"] = pst.parameter_data.loc[pst.par_names[0], "parubnd"]
    pst.write(pst_name)
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_basic.pst", num_workers=5,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    pst_master = pyemu.Pst(os.path.join(test_d, "pest_basic.pst"))
    print(pst_master.phi)
    assert pst_master.phi < 1.0e-10, pst_master.phi
    assert os.path.exists(os.path.join(test_d, "pest_basic.post.obsen.csv"))


def freyberg_basic_restart_test():
    model_d = "glm_freyberg"
    test_d = os.path.join(model_d, "master_basic_test2")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # shutil.copytree(template_d, test_d)
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    jco = pyemu.Matrix.from_binary(os.path.join(template_d, "pest_basic_restart.jcb"))
    jco = jco.get(pst.obs_names, pst.par_names)
    jco.to_binary(os.path.join(template_d, "temp.jcb"))
    pst.prior_information = pst.null_prior
    pst.control_data.pestmode = "estimation"
    pst.control_data.noptmax = 1
    pst.pestpp_options["glm_num_reals"] = 10
    pst.pestpp_options["base_jacobian"] = "temp.jcb"
    pst.write(os.path.join(template_d, "pest_basic.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_basic.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    assert os.path.exists(os.path.join(test_d, "pest_basic.post.obsen.csv"))
    df_fosm_rei = pyemu.pst_utils.read_resfile(os.path.join(test_d, "pest_basic.fosm_reweight.rei"))
    pst = pyemu.Pst(os.path.join(test_d, "pest_basic.pst"))
    pst.adjust_weights_discrepancy()
    diff = (df_fosm_rei.loc[pst.nnz_obs_names, "weight"] - pst.observation_data.loc[pst.nnz_obs_names, "weight"]).apply(
        np.abs)
    print(df_fosm_rei.loc[pst.nnz_obs_names, "weight"])
    print(pst.observation_data.loc[pst.nnz_obs_names, "weight"])
    print(diff)
    assert diff.max() < 1.0e-5, diff.max()


def jac_diff_invest():
    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_basic_restart_test2")
    jco = pyemu.Jco.from_binary(os.path.join(test_d, "pest_restart1.jcb")).to_dataframe()
    pst = pyemu.Pst(os.path.join(test_d, "pest_restart1.pst"))
    for o in pst.nnz_obs_names:
        print(jco.loc[o, :])


def new_fmt_load_test():
    pst_d = os.path.join("ctl_read_test", "pst")
    test_d = os.path.join("ctl_read_test", "test2")
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    os.makedirs(test_d)
    pst_files = os.listdir(pst_d)

    def rec_scrape(pst_file):
        rec_file = pst_file.replace(".pst",".rec")
        assert os.path.exists(os.path.join(test_d,rec_file)),rec_file
        with open(os.path.join(test_d,rec_file),'r') as f:
            for line in f:

                if "number of adjustable parameters" in line.lower():
                    raw = line.split('=')
                    npar_adj = int(raw[1])
                elif "number of observations" in line.lower():
                    raw = line.split('=')
                    nobs = int(raw[1])
                elif "number of prior estimates" in line.lower():
                    raw = line.split('=')
                    npi = int(raw[1])
                # the registry summary emits the canonical "predictions:" tag (was "forecasts:")
                elif "predictions:" in line.lower():
                    raw = line.split(":")
                    forecasts = [r.strip().lower() for r in raw[1].split(',') if len(r.strip())]
                    #print(forecasts)

        return npar_adj,nobs,npi,forecasts

    for pst_file in pst_files:
        if ".pst" not in pst_file:
            continue
        print(pst_file)
        pst = pyemu.Pst(os.path.join(pst_d, pst_file))
        pst.pestpp_options["debug_parse_only"] = True
        pst.control_data.noptmax = 0
        if pst.nprior == 0:
            pst.control_data.pestmode = "estimation"

        pst.write(os.path.join(test_d, pst_file))
        pyemu.os_utils.run("{0} {1}".format(exe_path,pst_file), cwd=test_d)
        npar_adj,nobs,npi,forecasts = rec_scrape(pst_file)
        assert npar_adj == pst.npar_adj
        assert nobs == pst.nobs
        assert npi == pst.nprior
        if "predictions" in pst.pestpp_options:
            py_preds = set(pst.pestpp_options["predictions"].split(','))
            forecasts = set(forecasts)
            d = py_preds - forecasts
            print(pst_file,d)
            if len(d) > 0:
                raise Exception(pst_file + ": "+str(d))
        if  "forecasts" in pst.pestpp_options:
            py_preds = set(pst.pestpp_options["forecasts"].split(','))
            forecasts = set(forecasts)
            d = py_preds - forecasts
            print(pst_file,py_preds,forecasts)
            if len(d) > 0:
                raise Exception(pst_file + ": "+str(d))
        pst.write(os.path.join(test_d, "test.pst"), version=2)
        pyemu.os_utils.run("{0} {1}".format(exe_path,pst_file), cwd=test_d)
        npar_adj,nobs,npi,forecasts = rec_scrape(pst_file)
        assert npar_adj == pst.npar_adj
        assert nobs == pst.nobs
        assert npi == pst.nprior
        if "predictions" in pst.pestpp_options:
            py_preds = set(pst.pestpp_options["predictions"].split(','))
            forecasts = set(forecasts)
            d = py_preds - forecasts
            print(pst_file,d)
            if len(d) > 0:
                raise Exception(pst_file + ": "+str(d))
        if  "forecasts" in pst.pestpp_options:
            py_preds = set(pst.pestpp_options["forecasts"].split(','))
            forecasts = set(forecasts)
            d = py_preds - forecasts
            print(pst_file,py_preds,forecasts)
            if len(d) > 0:
                raise Exception(pst_file + ": "+str(d))

def tenpar_hotstart_test():
    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_hotstart_test")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # shutil.copytree(template_d, test_d)
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.control_data.pestmode = "estimation"
    pst.control_data.noptmax = -1
    pyemu.helpers.zero_order_tikhonov(pst)
  
    
    pst.write(os.path.join(template_d,"pest_temp.pst"))
    #pyemu.os_utils.run("{0} pest_temp.pst".format(exe_path),cwd=template_d)
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_temp.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)

    pst.control_data.noptmax = 2
    shutil.copy2(os.path.join(test_d,"pest_temp.jcb"),os.path.join(template_d,"pest_temp.jcb"))
    shutil.copy2(os.path.join(test_d,"pest_temp.rei"),os.path.join(template_d,"pest_temp.rei"))
    pst.pestpp_options["base_jacobian"] = "pest_temp.jcb"
    pst.pestpp_options["glm_num_reals"] = 5
    pst.write(os.path.join(template_d, "pest_hotstart.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_hotstart.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    assert os.path.exists(os.path.join(test_d,"pest_hotstart.post.obsen.csv"))
    

    
def tenpar_normalform_test():
    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_normal_test")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # shutil.copytree(template_d, test_d)
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    with open(os.path.join(template_d,"dum.dat.tpl"),'w') as f:
        f.write("ptf ~\n~   dum1   ~\n")
    pst.add_parameters(os.path.join(template_d,"dum.dat.tpl"),pst_path=".")
    pst.control_data.pestmode = "estimation"
    pst.control_data.noptmax = 5
    pst.pestpp_options["glm_num_reals"] = 5
    
    pst.pestpp_options["glm_normal_form"] = "prior"
    pst.svd_data.maxsing = 2
    pst.write(os.path.join(template_d, "pest_prior.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_prior.pst", num_workers=10,
                                master_dir=test_d, verbose=True, worker_root=model_d,
                                port=port)

    pst.control_data.noptmax = -1
    par = pst.parameter_data
    par.loc["k_03","parval1"] = 0.9
    par.loc["k_03","parlbnd"] = 0.8
    par.loc["k_03","parubnd"] = 1.0
    par.loc["k_05","parubnd"] = 2.55
    pst.write(os.path.join(template_d,"pest_prior.pst"))
    #pyemu.os_utils.run("{0} pest_temp.pst".format(exe_path),cwd=template_d)
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_prior.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    shutil.copy2(os.path.join(test_d,"pest_prior.jcb"),os.path.join(template_d,"restart.jcb"))
    shutil.copy2(os.path.join(test_d,"pest_prior.rei"),os.path.join(template_d,"restart.rei"))
    pst.pestpp_options["base_jacobian"] = "restart.jcb"
    pst.pestpp_options["hotstart_resfile"] = "restart.rei"
    pst.control_data.noptmax = 5
    par = pst.parameter_data
    par.loc["k_03","parval1"] = 0.9
    par.loc["k_03","parlbnd"] = 0.8
    par.loc["k_03","parubnd"] = 1.0
    par.loc["k_05","parubnd"] = 2.55
    pst.write(os.path.join(template_d,"pest_prior.pst"))
    #pyemu.os_utils.run("{0} pest_temp.pst".format(exe_path),cwd=template_d)
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_prior.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    pst.pestpp_options["glm_normal_form"] = "diag"
    pst.control_data.noptmax = 3
    pst.write(os.path.join(template_d, "pest_diag.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_diag.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    
    pst.pestpp_options["glm_normal_form"] = "ident"
    pst.write(os.path.join(template_d, "pest_diag.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_diag.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)

    pst.pestpp_options["glm_normal_form"] = "jacobi"
    pst.write(os.path.join(template_d, "pest_jacobi.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_jacobi.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)


def freyberg_stress_test():
    model_d = "glm_freyberg"
    test_d = os.path.join(model_d, "master_stress")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # shutil.copytree(template_d, test_d)
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    jco = pyemu.Matrix.from_binary(os.path.join(template_d, "pest_basic_restart.jcb"))
    jco = jco.get(pst.obs_names, pst.par_names)
    jco.to_binary(os.path.join(template_d, "temp.jcb"))
    pst.pestpp_options = {}
    par = pst.parameter_data
    par.loc[:,"parubnd"] *= 1.25
    par.loc[:,"parubnd"] *= 0.75
    pst.svd_data.maxsing = 10
    pst.prior_information = pst.null_prior
    pst.control_data.pestmode = "estimation"
    pst.control_data.noptmax = 1
    pst.pestpp_options["glm_num_reals"] = 10
    pst.pestpp_options["base_jacobian"] = "temp.jcb"
    #pst.pestpp_options["glm_debug_der_fail"] = True
    pst.pestpp_options["glm_debug_lamb_fail"] = True
    pst.pestpp_options["glm_normal_form"] = "diag"
    pst.pestpp_options["parcov"] = "prior.jcb"
    pst.pestpp_options["glm_accept_mc_phi"] = True
    # use the randomized RedSVD package for this rank-10-of-2412 truncation: it computes only the top
    # ~10 (oversampled) singular triplets instead of the full 2412x2412 factorization Eigen JacobiSVD
    # does, which is a large speedup - especially on windows.  RedSVD was previously pinned away to
    # EIGEN because its randomized projection diverged across platforms; the projection has since been
    # made OS-consistent (transcendental-free draw + oversampling), so un-pin and let CI confirm the
    # cross-platform agreement on this (hardest) aggressive-truncation case.
    pst.pestpp_options["svd_pack"] = "redsvd"
    pst.write(os.path.join(template_d, "pest_stress.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_stress.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    pst = pyemu.Pst(os.path.join(test_d,"pest_stress.pst"))
    print(pst.phi)
    # cross-platform check: under the OS-consistent RedSVD this rank-10 truncation should land close
    # to the deterministic EIGEN value (~1299) on every platform.  threshold keeps ~4% headroom over
    # that; re-tune from the CI numbers if the OS-consistent RedSVD lands elsewhere (the old, non-
    # portable RedSVD was platform-divergent at ~<1200 / 1351).
    assert pst.phi < 1350
    oe = pd.read_csv(os.path.join(test_d,"pest_stress.post.obsen.csv"),index_col=0)
    assert oe.dropna().shape == (int(pst.pestpp_options["glm_num_reals"]),pst.nobs),oe.dropna().shape
    

def tenpar_xsec_stress_test():
    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_stress")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # shutil.copytree(template_d, test_d)
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.pestpp_options = {}
    par = pst.parameter_data
    par.loc[:,"parubnd"] *= 1.25
    par.loc[:,"parubnd"] *= 0.75
    pst.svd_data.maxsing = 10
    pst.prior_information = pst.null_prior
    pst.control_data.pestmode = "estimation"
    pst.control_data.noptmax = 6
    pst.pestpp_options["glm_num_reals"] = 10
    pst.pestpp_options["glm_debug_der_fail"] = False
    pst.pestpp_options["glm_debug_lamb_fail"] = True
    pst.pestpp_options["glm_normal_form"] = "prior"
    pst.pestpp_options["glm_accept_mc_phi"] = True
    pst.write(os.path.join(template_d, "pest_stress.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_stress.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    pst = pyemu.Pst(os.path.join(test_d,"pest_stress.pst"))
    print(pst.phi)
    assert pst.phi < .1
    oe = pd.read_csv(os.path.join(test_d,"pest_stress.post.obsen.csv"),index_col=0)
    assert oe.dropna().shape == (int(pst.pestpp_options["glm_num_reals"]),pst.nobs),oe.dropna().shape

    

def threept_fail_test():
    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_3pt_fail")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    shutil.copytree(template_d, test_d)

    pst_name = os.path.join(test_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.pestpp_options = {}
    pst.parameter_groups.loc[:,"forcen"] = "always_3"
    pst.control_data.noptmax = 1
    pst.write(os.path.join(test_d,"pest_fail.pst"))


def tenpar_xsec_high_phi_test():
    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_high_phi")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # shutil.copytree(template_d, test_d)
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.pestpp_options = {}
    par = pst.parameter_data
    par.loc[:,"parubnd"] *= 1.25
    par.loc[:,"parubnd"] *= 0.75
    pst.svd_data.maxsing = 10
    pst.prior_information = pst.null_prior
    pst.control_data.pestmode = "estimation"
    pst.control_data.noptmax = 2
    pst.pestpp_options["glm_num_reals"] = 10
    
    pst.pestpp_options["glm_debug_lamb_fail"] = True
    pst.pestpp_options["glm_debug_high_2nd_iter_phi"] = True
    pst.write(os.path.join(template_d, "pest_test.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_test.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    pst = pyemu.Pst(os.path.join(test_d,"pest_test.pst"))
    print(pst.phi)
    assert pst.phi < .5
    oe = pd.read_csv(os.path.join(test_d,"pest_test.post.obsen.csv"),index_col=0)
    assert oe.dropna().shape == (int(pst.pestpp_options["glm_num_reals"]),pst.nobs),oe.dropna().shape
    p2df = pyemu.pst_utils.read_parfile(os.path.join(test_d,"pest_test.2.par")).parval1
    pdf = pyemu.pst_utils.read_parfile(os.path.join(test_d,"pest_test.par")).parval1
    d = (p2df - pdf).apply(np.abs).sum()
    print(d)   
    assert d > 0.1 

def tenpar_xsec_stress_test2a():
    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_stress2")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # shutil.copytree(template_d, test_d)
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.pestpp_options = {}
    par = pst.parameter_data
    par.loc[:,"parubnd"] *= 1.25
    par.loc[:,"parubnd"] *= 0.75
    pst.svd_data.maxsing = 10
    #pst.prior_information = pst.null_prior
    pyemu.helpers.zero_order_tikhonov(pst)
    #phimaccept", "fracphim", "wfinit"]
    pst.reg_data.phimlim = 1.0
    pst.reg_data.phimaccept = 1.05
    pst.reg_data.fracphim = 0.5
    pst.reg_data.wfinit = 1.5


    pst.control_data.pestmode = "regularization"
    pst.control_data.noptmax = 10
    pst.pestpp_options["glm_num_reals"] = 10
    pst.pestpp_options["glm_debug_lamb_fail"] = True
    pst.pestpp_options["glm_normal_form"] = "diag"
    pst.pestpp_options["glm_accept_mc_phi"] = True
    pst.write(os.path.join(template_d, "pest_stress.pst"))
    #return
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_stress.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    pst = pyemu.Pst(os.path.join(test_d,"pest_stress.pst"))
    print(pst.phi)
    assert np.abs((pst.phi - pst.reg_data.phimlim) / pst.phi) < 0.1,pst.phi
    oe = pd.read_csv(os.path.join(test_d,"pest_stress.post.obsen.csv"),index_col=0)
    assert oe.dropna().shape == (int(pst.pestpp_options["glm_num_reals"]),pst.nobs),oe.dropna().shape


def tenpar_xsec_stress_test_2():
    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_stress2")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # shutil.copytree(template_d, test_d)
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.pestpp_options = {}
    par = pst.parameter_data
    par.loc[:,"parubnd"] *= 1.25
    par.loc[:,"parubnd"] *= 0.75
    pst.svd_data.maxsing = 10
    pst.control_data.pestmode = "estimation"
    pst.prior_information = pst.null_prior
    pst.control_data.noptmax = 4
    pst.pestpp_options["glm_num_reals"] = 10
    pst.pestpp_options["glm_debug_der_fail"] = True
    pst.pestpp_options["glm_debug_lamb_fail"] = True
    pst.pestpp_options["glm_accept_mc_phi"] = True
    #pst.pestpp_options["glm_debug_high_2nd_iter_phi"] = True
    pst.pestpp_options["glm_iter_mc"] = True
    #pst.reg_data.phimlim = 10
    #pst.reg_data.fracphim = 0.5
    #pst.reg_data.phimaccept = 11
    #pst.reg_data.wfinit = 10
    pst.write(os.path.join(template_d, "pest_stress.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_stress.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    pst = pyemu.Pst(os.path.join(test_d,"pest_stress.pst"))
    print(pst.phi)
    assert os.path.exists(os.path.join(test_d,"pest_stress.4.par"))
    oe = pd.read_csv(os.path.join(test_d,"pest_stress.post.obsen.csv"),index_col=0)
    assert oe.dropna().shape == (int(pst.pestpp_options["glm_num_reals"]),pst.nobs),oe.dropna().shape


def tenpar_xsec_stress_test_3():
    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_stress3")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # shutil.copytree(template_d, test_d)
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.pestpp_options = {}
    par = pst.parameter_data
    par.loc[:,"parubnd"] *= 1.25
    par.loc[:,"parubnd"] *= 0.75
    pst.svd_data.maxsing = 10
    pst.control_data.pestmode = "regularization"
    pst.prior_information = pst.null_prior
    pyemu.helpers.zero_order_tikhonov(pst)
    pst.control_data.noptmax = 4
    pst.pestpp_options["glm_num_reals"] = 10
    pst.pestpp_options["glm_debug_der_fail"] = False
    pst.pestpp_options["glm_debug_lamb_fail"] = False
    pst.pestpp_options["glm_accept_mc_phi"] = True
    #pst.pestpp_options["glm_debug_high_2nd_iter_phi"] = True
    pst.pestpp_options["glm_iter_mc"] = True
    #pst.reg_data.phimlim = 10
    #pst.reg_data.fracphim = 0.5
    #pst.reg_data.phimaccept = 11
    #pst.reg_data.wfinit = 10
    pst.write(os.path.join(template_d, "pest_stress.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_stress.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    pst = pyemu.Pst(os.path.join(test_d,"pest_stress.pst"))
    print(pst.phi)
    assert os.path.exists(os.path.join(test_d,"pest_stress.4.par"))
    oe = pd.read_csv(os.path.join(test_d,"pest_stress.post.obsen.csv"),index_col=0)
    assert oe.dropna().shape == (int(pst.pestpp_options["glm_num_reals"]),pst.nobs),oe.dropna().shape

 
    shutil.copy2(os.path.join(test_d,"pest_stress.jcb"),os.path.join(template_d,"restart.jcb"))
    pst.pestpp_options["base_jacobian"] = "restart.jcb"
    pst.control_data.noptmax = 1
    pst.write(os.path.join(template_d, "pest_stress.pst"))
    test_d += "a"
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_stress.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)


def tenpar_xsec_stress_test_4():
    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_stress4")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # shutil.copytree(template_d, test_d)
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.pestpp_options = {}
    par = pst.parameter_data
    par.loc[:,"parubnd"] *= 1.25
    par.loc[:,"parubnd"] *= 0.75
    pst.svd_data.maxsing = 10
    pst.control_data.pestmode = "regularization"
    pst.prior_information = pst.null_prior
    pyemu.helpers.zero_order_tikhonov(pst)
    pst.control_data.noptmax = -1
    pst.pestpp_options["glm_num_reals"] = 10
    pst.pestpp_options["glm_debug_der_fail"] = False
    pst.pestpp_options["glm_debug_lamb_fail"] = False
    pst.pestpp_options["glm_accept_mc_phi"] = False
    #pst.pestpp_options["glm_debug_high_2nd_iter_phi"] = True
    pst.pestpp_options["glm_iter_mc"] = True
    #pst.reg_data.phimlim = 10
    #pst.reg_data.fracphim = 0.5
    #pst.reg_data.phimaccept = 11
    #pst.reg_data.wfinit = 10
    pst.write(os.path.join(template_d, "pest_stress.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_stress.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    
def tenpar_xsec_stress_test_hp():
    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_stressh")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # shutil.copytree(template_d, test_d)
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.pestpp_options = {}
    par = pst.parameter_data
    par.loc[:,"parubnd"] *= 1.25
    par.loc[:,"parubnd"] *= 0.75
    pst.svd_data.maxsing = 10
    pst.control_data.pestmode = "regularization"
    pst.prior_information = pst.null_prior
    pyemu.helpers.zero_order_tikhonov(pst)
    pst.control_data.noptmax = -1
    pst.pestpp_options["glm_num_reals"] = 10
    pst.pestpp_options["glm_debug_der_fail"] = False
    pst.pestpp_options["glm_debug_lamb_fail"] = False
    pst.pestpp_options["glm_accept_mc_phi"] = False
    #pst.pestpp_options["glm_debug_high_2nd_iter_phi"] = True
    pst.pestpp_options["glm_iter_mc"] = True
    pst.pestpp_options["glm_normal_form"] = "HP"
    pst.pestpp_options["glm_hp_lambdas"] = True
    #pst.reg_data.phimlim = 10
    #pst.reg_data.fracphim = 0.5
    #pst.reg_data.phimaccept = 11
    #pst.reg_data.wfinit = 10
    pst.write(os.path.join(template_d, "pest_stress.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_stress.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    
def tenpar_xsec_stress_test_panther():
    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_stressp")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # shutil.copytree(template_d, test_d)
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.pestpp_options = {}
    par = pst.parameter_data
    par.loc[:,"parubnd"] *= 1.25
    par.loc[:,"parubnd"] *= 0.75
    pst.svd_data.maxsing = 10
    pst.control_data.pestmode = "regularization"
    pst.prior_information = pst.null_prior
    pyemu.helpers.zero_order_tikhonov(pst)
    pst.control_data.noptmax = -1
    pst.pestpp_options["glm_num_reals"] = 10
    pst.pestpp_options["glm_debug_der_fail"] = False
    pst.pestpp_options["glm_debug_lamb_fail"] = False
    pst.pestpp_options["glm_accept_mc_phi"] = False
    #pst.pestpp_options["glm_debug_high_2nd_iter_phi"] = True
    pst.pestpp_options["glm_iter_mc"] = True
    pst.pestpp_options["glm_panther_lambdas"] = True
    #pst.reg_data.phimlim = 10
    #pst.reg_data.fracphim = 0.5
    #pst.reg_data.phimaccept = 11
    #pst.reg_data.wfinit = 10
    pst.write(os.path.join(template_d, "pest_stress.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_stress.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port)
    
def invest():
    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_stress2")
    jco = pyemu.Jco.from_binary(os.path.join(test_d,"pest_stress.jcb"))
    print(jco.to_dataframe())


def tenpar_xsec_stress_test_5():
    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_stress5")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # shutil.copytree(template_d, test_d)
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    pst.pestpp_options = {}
    par = pst.parameter_data
    #par["partrans"] = "none"
    #par.loc[:,"parubnd"] *= 1.25
    #par.loc[:,"parubnd"] *= 0.75
    
    obs = pst.observation_data
    obs["weight"] = 100
    #np.random.seed(1123441)
    #obs["obsval"] += np.random.normal(0,10,obs.shape[0])
    obs["obsval"] += 100
    pst.svd_data.maxsing = 10

    pst.prior_information = pst.null_prior
    pst.control_data.pestmode = "estimation"
    pst.control_data.noptmax = 4 #hard coded to result check below...
    pst.pestpp_options["glm_num_reals"] = 10
    
    pst.pestpp_options["glm_debug_der_fail"] = False
    pst.pestpp_options["glm_debug_lamb_fail"] = True
    pst.pestpp_options["glm_normal_form"] = "prior"
    pst.pestpp_options["glm_accept_mc_phi"] = True
    pst.pestpp_options["lambda_scale_fac"] = [1.0, 1.1] #making sure lambda scales don't break par limits
    pst.write(os.path.join(template_d, "pest_stress.pst"))
    pyemu.os_utils.start_workers(template_d, exe_path, "pest_stress.pst", num_workers=10,
                                 master_dir=test_d, verbose=True, worker_root=model_d,
                                 port=port, cleanup=False)
    pst = pyemu.Pst(os.path.join(test_d,"pest_stress.pst"))
    print(pst.phi)
    assert os.path.exists(os.path.join(test_d,"pest_stress.4.par"))

    df = pd.read_csv(os.path.join(test_d,"pest_stress.upg.csv"),index_col=0)
    violations = []
    for name,lb,ub in zip(par.parnme,par.parlbnd,par.parubnd):
        vals = df[name]
        lb_out = vals[vals<lb]
        ub_out = vals[vals>ub]
        if lb_out.shape[0]:
            print(name,lb_out)
            violations.append(name)
        if ub_out.shape[0]:
            print(name,ub_out)
            violations.append(name)
    if len(violations) > 0:
        raise Exception("the following pars are out of bounds in upg.csv:"+",".join(violations))

    df = pd.read_csv(os.path.join(test_d,"pest_stress.ipar"),index_col=0)
    print(df.shape)
    assert df.shape[0] == 5
    violations = []
    for name,lb,ub in zip(par.parnme,par.parlbnd,par.parubnd):
        vals = df[name]
        lb_out = vals[vals<lb]
        ub_out = vals[vals>ub]
        if lb_out.shape[0]:
            print(name,lb_out)
            violations.append(name)
        if ub_out.shape[0]:
            print(name,ub_out)
            violations.append(name)
    if len(violations) > 0:
        raise Exception("the following pars are out of bounds in ipar:"+",".join(violations))

def tenpar_fosm_external_stdev_test():
    """tenpar external stdev test"""

    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_ext_stdev")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # shutil.copytree(template_d, test_d)
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    obs = pst.observation_data
    obs["standard_deviation"] = np.nan
    #obs.loc[pst.nnz_obs_names,"standard_deviation"] = 0.1

    par = pst.parameter_data
    par["standard_deviation"] = np.nan
    par.loc[pst.adj_par_names[::2],"standard_deviation"] = 2

    pst.control_data.noptmax = 2
    pst.write(pst_name,version=2)
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=template_d)

    df = pd.read_csv(os.path.join(template_d,"pest.par.usum.csv"),index_col=0)
    print(df.loc[pst.adj_par_names[::2],"prior_stdev"])
    assert np.all(df.loc[pst.adj_par_names[::2],"prior_stdev"].values==2)

    df1 = pd.read_csv(os.path.join(template_d,"pest.pred.usum.csv"),index_col=0)
    
    obs.loc[pst.nnz_obs_names,"standard_deviation"] = 0.001
    pst.control_data.noptmax = 2
    pst.write(pst_name,version=2)
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=template_d)
    df2 = pd.read_csv(os.path.join(template_d,"pest.pred.usum.csv"),index_col=0)

    diff = df1["post_stdev"] - df2["post_stdev"]
    print(diff)
    assert np.abs(diff.values).sum() < 1e-6
    


def tenpar_fosm_external_stdev_test():
    """tenpar basic test"""

    model_d = "glm_10par_xsec"
    test_d = os.path.join(model_d, "master_ext_stdev")
    template_d = scratch_template(os.path.join(model_d, "template"))
    if not os.path.exists(template_d):
        raise Exception("template_d {0} not found".format(template_d))
    if os.path.exists(test_d):
        shutil.rmtree(test_d)
    # shutil.copytree(template_d, test_d)
    pst_name = os.path.join(template_d, "pest.pst")
    pst = pyemu.Pst(pst_name)
    obs = pst.observation_data
    obs["standard_deviation"] = np.nan
    #obs.loc[pst.nnz_obs_names,"standard_deviation"] = 0.1

    par = pst.parameter_data
    par["standard_deviation"] = np.nan
    par.loc[pst.adj_par_names[::2],"standard_deviation"] = 2

    pst.control_data.noptmax = 2
    pst.write(pst_name,version=2)
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=template_d)

    df = pd.read_csv(os.path.join(template_d,"pest.par.usum.csv"),index_col=0)
    print(df.loc[pst.adj_par_names[::2],"prior_stdev"])
    assert np.all(df.loc[pst.adj_par_names[::2],"prior_stdev"].values==2)

    df1 = pd.read_csv(os.path.join(template_d,"pest.pred.usum.csv"),index_col=0)
    
    obs.loc[pst.nnz_obs_names,"standard_deviation"] = 0.001
    pst.control_data.noptmax = 2
    pst.write(pst_name,version=2)
    pyemu.os_utils.run("{0} pest.pst".format(exe_path),cwd=template_d)
    df2 = pd.read_csv(os.path.join(template_d,"pest.pred.usum.csv"),index_col=0)

    diff = df1["post_stdev"] - df2["post_stdev"]
    print(diff)
    assert np.abs(diff.values).sum() < 1e-6


def glm_irls_test():
    """irls (l1) tikhonov in pestpp-glm, glm_irls_eps / glm_irls_start_iter.  serial runs on
    the 10 par xsec with zeroth order prior info, all pars log transformed.  the selftest pins the reweighting formula
    on its own; this covers the rest: that the option off is the same as absent, that the
    reweighting really reaches the next iteration and the reported phi, that start_iter
    delays it, and that the two refusals fire"""
    import re
    model_d = "glm_10par_xsec"
    t_d = scratch_template(os.path.join(model_d, "template"), suffix="_glm_irls")

    def run_case(name, options, pestmode="regularization", prior_info=True, noptmax=3,
                 expect_fail=False):
        m_d = os.path.join(model_d, "master_glm_irls_" + name)
        if os.path.exists(m_d):
            shutil.rmtree(m_d)
        shutil.copytree(t_d, m_d)
        pst = pyemu.Pst(os.path.join(m_d, "pest.pst"))
        pst.parameter_data.loc[:, "partrans"] = "log"
        # every obs weighted so the fit has something to work against
        pst.observation_data.loc[:, "weight"] = 10.0
        if prior_info:
            pyemu.helpers.zero_order_tikhonov(pst, parbounds=False, reset=True)
        pst.control_data.pestmode = pestmode
        pst.control_data.noptmax = noptmax
        pst.control_data.nphinored = 10
        pst.control_data.relparmax = 5.0
        pst.control_data.facparmax = 5.0
        pst.reg_data.phimlim = 1.0e-10
        pst.reg_data.phimaccept = 1.05e-10
        pst.reg_data.fracphim = 0.1
        pst.pestpp_options = {"uncertainty": False}
        pst.pestpp_options.update(options)
        pst.write(os.path.join(m_d, "pest.pst"), version=2)
        failed = False
        try:
            pyemu.os_utils.run("{0} pest.pst".format(exe_path), cwd=m_d)
        except Exception:
            failed = True
        rec = open(os.path.join(m_d, "pest.rec")).read()
        if expect_fail:
            assert failed, name + ": expected the run to be refused"
            assert "GLM_IRLS_EPS" in rec, name + ": refusal not reported in the rec"
            return rec, None, None
        assert not failed, name + ": run failed"
        iobj = pd.read_csv(os.path.join(m_d, "pest.iobj"))
        ipar = pd.read_csv(os.path.join(m_d, "pest.ipar"), index_col=0)
        return rec, iobj, ipar

    def rec_blocks(rec):
        """the irls block after each iteration: (iter, n, n_floor, fmin, fmed, fmax, before, after)"""
        pat = (r"IRLS \(L1\) prior information reweighting after iteration (\d+).*?"
               r"reweighted\s*:\s*(\d+).*?at floor\)\s*:\s*(\d+).*?"
               r"max\s*:\s*([\d.eE+-]+) / ([\d.eE+-]+) / ([\d.eE+-]+).*?"
               r"before / after reweighting\s*:\s*([\d.eE+-]+) / ([\d.eE+-]+)")
        out = []
        for m in re.finditer(pat, rec, re.S):
            it, n, nf = int(m.group(1)), int(m.group(2)), int(m.group(3))
            out.append((it, n, nf) + tuple(float(m.group(k)) for k in range(4, 9)))
        return out

    # the refusals first
    run_case("refuse_mode", {"glm_irls_eps": 1.0e-3}, pestmode="estimation", expect_fail=True)
    run_case("refuse_nopi", {"glm_irls_eps": 1.0e-3}, prior_info=False, expect_fail=True)

    eps = 1.0e-3
    rec_b, iobj_b, ipar_b = run_case("base", {})
    rec_o, iobj_o, ipar_o = run_case("off", {"glm_irls_eps": -1.0})
    rec_i, iobj_i, ipar_i = run_case("irls", {"glm_irls_eps": eps})
    rec_s, iobj_s, ipar_s = run_case("start2", {"glm_irls_eps": eps, "glm_irls_start_iter": 2})
    print("base meas/regul phi:", list(zip(iobj_b.measurement_phi.round(3), iobj_b.regularization_phi.round(3))))
    print("irls meas/regul phi:", list(zip(iobj_i.measurement_phi.round(3), iobj_i.regularization_phi.round(3))))

    # option off is the option absent
    hdr = "IRLS (L1) prior information reweighting"
    assert hdr not in rec_b and hdr not in rec_o, "irls ran without being asked"
    d = np.abs(iobj_b.values - iobj_o.values).max()
    assert d == 0.0, "glm_irls_eps -1 differs from absent by {0}".format(d)

    # the block is written after every iteration, and the counts make sense
    blocks = rec_blocks(rec_i)
    npi = pyemu.Pst(os.path.join(model_d, "master_glm_irls_irls", "pest.pst")).nprior
    assert [b[0] for b in blocks] == list(range(1, len(iobj_i))), \
        "irls: expected a block after each of {0} iterations, got {1}".format(len(iobj_i) - 1, [b[0] for b in blocks])
    for it, n, nf, fmin, fmed, fmax, before, after in blocks:
        assert n == npi, "irls iter {0}: reweighted {1} equations, expected {2}".format(it, n, npi)
        assert 0 <= nf <= n, "irls iter {0}: floor count {1} out of range".format(it, nf)
        assert fmin <= fmed <= fmax, "irls iter {0}: factors not ordered".format(it)
        assert fmax <= 1.0 / np.sqrt(eps) * (1.0 + 1.0e-6), "irls iter {0}: factor above the floor cap".format(it)
        assert (nf > 0) == (abs(fmax - 1.0 / np.sqrt(eps)) < 1.0e-6 * fmax), \
            "irls iter {0}: floor count and max factor disagree".format(it)

    # iteration 1 is reported before the first reweighting, so it has to match the L2 run
    # exactly; from iteration 2 the weights differ and so must the parameters and the phi
    assert np.abs(iobj_i.loc[1, ["measurement_phi", "regularization_phi"]].values
                  - iobj_b.loc[1, ["measurement_phi", "regularization_phi"]].values).max() < 1.0e-8, \
        "irls: iteration 1 differs from the L2 run, the reweighting fired too early"
    assert np.abs(ipar_i.loc[1].values - ipar_b.loc[1].values).max() < 1.0e-10, "irls: iteration 1 parameters differ"
    assert np.abs(ipar_i.loc[2].values - ipar_b.loc[2].values).max() > 1.0e-8, \
        "irls: iteration 2 parameters match the L2 run, the reweighting did not reach the upgrade"
    assert abs(iobj_i.loc[2, "regularization_phi"] - iobj_b.loc[2, "regularization_phi"]) > 1.0e-8, \
        "irls: iteration 2 regul phi matches the L2 run, the reweighting did not reach the phi"

    # the before/after ratio in the block is set by the residuals alone (the weight factor
    # cancels), so recompute it from the .ipar file: zeroth order, log pars, so
    # r = log10(p) - log10(p0).  "before" is with the weights from the previous reweighting
    # (the control file weights for the first block), "after" with this one, so
    # ratio = sum(r^2 / max(|r|,eps)) / sum(r^2 / max(|r_prev|,eps))
    pst_i = pyemu.Pst(os.path.join(model_d, "master_glm_irls_irls", "pest.pst"))
    par = pst_i.parameter_data
    pnames = [p for p in par.loc[par.partrans == "log", "parnme"] if p in pst_i.adj_par_names]
    p0 = np.log10(par.loc[pnames, "parval1"].values.astype(float))
    for it, n, nf, fmin, fmed, fmax, before, after in blocks:
        r = np.abs(np.log10(ipar_i.loc[it, pnames].values.astype(float)) - p0)
        if it == 1:
            denom = np.sum(r ** 2)
        else:
            r_prev = np.abs(np.log10(ipar_i.loc[it - 1, pnames].values.astype(float)) - p0)
            denom = np.sum(r ** 2 / np.maximum(r_prev, eps))
        ratio = np.sum(r ** 2 / np.maximum(r, eps)) / denom
        assert abs(after / before - ratio) < 1.0e-4 * ratio, \
            "irls iter {0}: rec before/after ratio {1} vs {2} from the residuals".format(it, after / before, ratio)
        assert nf == int((r < eps).sum()), "irls iter {0}: floor count {1} vs {2} from the residuals".format(it, nf, (r < eps).sum())

    # start_iter 2: nothing after iteration 1, so iterations 1 and 2 match the L2 run and
    # the first block comes after iteration 2
    sblocks = rec_blocks(rec_s)
    assert sblocks and sblocks[0][0] == 2, "start_iter 2: first block after iteration {0}".format(sblocks[0][0] if sblocks else None)
    assert np.abs(ipar_s.loc[2].values - ipar_b.loc[2].values).max() < 1.0e-10, \
        "start_iter 2: iteration 2 parameters differ from the L2 run"
    assert np.abs(ipar_s.loc[3].values - ipar_b.loc[3].values).max() > 1.0e-8, \
        "start_iter 2: iteration 3 parameters match the L2 run, the reweighting never fired"


def glm_rec_lambda_format_test():
    """the lambda-testing table of the run record writes each lambda with its digits.

    A two-parameter case with lambdas 0.001 and 10. Written fixed with two decimals, 0.001 was
    0.00, like every lambda below 0.005; in general format it is 0.001 and 10 is 10. The rest
    of the line is as it was (the upgrade length with two decimals).
    """
    import re
    import sys
    # two levels down, like the other tests, so the module's relative exe_path resolves
    test_d = os.path.join("glm_rec_lambda_format_test", "run")
    if os.path.exists("glm_rec_lambda_format_test"):
        shutil.rmtree("glm_rec_lambda_format_test")
    os.makedirs(test_d)
    xs, ys = [1.0, 2.0, 3.0, 4.0], [1.0, -1.0, 2.0, 0.5]
    with open(os.path.join(test_d, "model.py"), "w") as f:
        f.write("v = dict((l.split()[0], float(l.split()[1])) for l in open('in.dat'))\n")
        f.write("xs, ys = {0}, {1}\n".format(xs, ys))
        f.write("with open('out.dat', 'w') as f:\n")
        f.write("    for i, (x, y) in enumerate(zip(xs, ys)):\n")
        f.write("        f.write('o{0} {1:.15e}\\n'.format(i + 1, v['p1'] * x + v['p2'] * y))\n")
    with open(os.path.join(test_d, "in.tpl"), "w") as f:
        f.write("ptf ~\np1 ~p1                       ~\np2 ~p2                       ~\n")
    with open(os.path.join(test_d, "out.ins"), "w") as f:
        f.write("pif ~\n" + "".join("l1 w !o{0}!\n".format(i + 1) for i in range(len(xs))))
    obs = "".join("o{0} {1:.6f} 1.0 obgnme\n".format(i + 1, 2.0 * x + 3.0 * y)
                  for i, (x, y) in enumerate(zip(xs, ys)))
    with open(os.path.join(test_d, "pest.pst"), "w") as f:
        f.write("pcf\n* control data\nrestart estimation\n2 4 1 0 1\n1 1 single point 1 0 0\n")
        f.write("10.0 -2.0 0.3 0.03 10\n10.0 10.0 0.001\n0.1\n")
        f.write("1 0.01 3 3 0.01 3\n0 0 0\n")
        f.write("* parameter groups\npg relative 0.01 0.0 switch 2.0 parabolic\n")
        f.write("* parameter data\n")
        f.write("p1 none relative 1.0 -10.0 10.0 pg 1.0 0.0 1\n")
        f.write("p2 none relative 1.0 -10.0 10.0 pg 1.0 0.0 1\n")
        f.write("* observation groups\nobgnme\n* observation data\n" + obs)
        f.write("* model command line\n{0} model.py\n".format(os.path.basename(sys.executable)))
        f.write("* model input/output\nin.tpl in.dat\nout.ins out.dat\n")
        f.write("++lambdas(0.001,10.0)\n++lambda_scale_fac(0.75,1.0,1.1)\n++uncertainty(false)\n")

    pyemu.os_utils.run("{0} pest.pst".format(exe_path), cwd=test_d)
    with open(os.path.join(test_d, "pest.rec")) as f:
        lines = [line.strip() for line in f if line.strip().startswith("Lambda =")]
    print("\n".join(lines))
    assert len(lines) > 0, "no lambda-testing lines in the run record"
    assert any(line.startswith("Lambda =    0.001;") for line in lines), "lambda 0.001 is not written as 0.001"
    assert any(line.startswith("Lambda =       10;") for line in lines), "lambda 10 is not written as 10"
    assert not any(line.startswith("Lambda =     0.00;") for line in lines), "lambda 0.001 is still written as 0.00"
    assert all(re.search(r"; length = \d\.\d\de[+-]\d\d;", line) for line in lines), \
        "the upgrade length is not written with two decimals as before"


def glm_frozen_scaled_upgrade_test():
    """the .par written for an accepted scaled-upgrade trial must reproduce its phi.

    p1 starts just inside its upper bound and the upgrade pushes it out, so it is frozen;
    a single damped lambda makes the scale(1.10) trial the best. Scaled trials run frozen
    parameters at their base value, so that is the value the .par must report.
    """
    import sys
    # two levels down, like the other tests, so the module's relative exe_path resolves
    test_d = os.path.join("glm_frozen_scaled_test", "run")
    if os.path.exists("glm_frozen_scaled_test"):
        shutil.rmtree("glm_frozen_scaled_test")
    os.makedirs(test_d)
    xs, ys = [1.0, 2.0, 3.0, 4.0], [1.0, -1.0, 2.0, 0.5]
    with open(os.path.join(test_d, "model.py"), "w") as f:
        f.write("v = dict((l.split()[0], float(l.split()[1])) for l in open('in.dat'))\n")
        f.write("xs, ys = {0}, {1}\n".format(xs, ys))
        f.write("with open('out.dat', 'w') as f:\n")
        f.write("    for i, (x, y) in enumerate(zip(xs, ys)):\n")
        f.write("        f.write('o{0} {1:.15e}\\n'.format(i + 1, v['p1'] * x + v['p2'] * y))\n")
    with open(os.path.join(test_d, "in.tpl"), "w") as f:
        f.write("ptf ~\np1 ~p1                       ~\np2 ~p2                       ~\n")
    with open(os.path.join(test_d, "out.ins"), "w") as f:
        f.write("pif ~\n" + "".join("l1 w !o{0}!\n".format(i + 1) for i in range(len(xs))))

    def write_pst(name, p1, p2, noptmax):
        obs = "".join("o{0} {1:.6f} 1.0 obgnme\n".format(i + 1, 2.0 * x + 3.0 * y)
                      for i, (x, y) in enumerate(zip(xs, ys)))
        with open(os.path.join(test_d, name), "w") as f:
            f.write("pcf\n* control data\nrestart estimation\n2 4 1 0 1\n1 1 single point 1 0 0\n")
            f.write("10.0 -2.0 0.3 0.03 10\n10.0 10.0 0.001\n0.1\n")
            f.write("{0} 0.01 3 3 0.01 3\n0 0 0\n".format(noptmax))
            f.write("* parameter groups\npg relative 0.01 0.0 switch 2.0 parabolic\n")
            f.write("* parameter data\n")
            f.write("p1 none relative {0:.15e} 0.0 1.0 pg 1.0 0.0 1\n".format(p1))
            f.write("p2 none relative {0:.15e} -10.0 10.0 pg 1.0 0.0 1\n".format(p2))
            f.write("* observation groups\nobgnme\n* observation data\n" + obs)
            f.write("* model command line\n{0} model.py\n".format(os.path.basename(sys.executable)))
            f.write("* model input/output\nin.tpl in.dat\nout.ins out.dat\n")
            f.write("++lambdas(10.0)\n++lambda_scale_fac(0.75,1.0,1.1)\n++uncertainty(false)\n")

    def iobj_phi(name, iteration):
        df = pd.read_csv(os.path.join(test_d, name + ".iobj"), index_col=0)
        return df.loc[iteration, "total_phi"]

    def run_glm(pst_name):
        pyemu.os_utils.run("{0} {1}".format(exe_path, pst_name), cwd=test_d)

    write_pst("pest.pst", 0.99, 1.0, 1)
    run_glm("pest.pst")
    with open(os.path.join(test_d, "pest.rec")) as f:
        rec = f.read()
    assert "Parameters frozen during best upgrade" in rec, "p1 was not frozen; test case is not exercising frozen parameters"
    par = pd.read_csv(os.path.join(test_d, "pest.1.par"), sep=r"\s+", skiprows=1, header=None, index_col=0)
    reported = iobj_phi("pest", 1)

    write_pst("check.pst", par.loc["p1", 1], par.loc["p2", 1], 0)
    run_glm("check.pst")
    rerun = iobj_phi("check", 0)
    print("reported phi", reported, "phi of the written .par", rerun)
    assert abs(rerun - reported) <= 1.0e-4 * reported, \
        "written .par gives phi {0}, reported {1}".format(rerun, reported)


if __name__ == "__main__":
    #freyberg_stress_test()
    #tenpar_xsec_stress_test()
    #tenpar_base_test()
    tenpar_fosm_external_stdev_test()
    #tenpar_superpar_restart_test()
    #freyberg_basic_restart_test()
    # jac_diff_invest()
    #new_fmt_load_test()
    #tenpar_hotstart_test()
    #tenpar_normalform_test()
    #freyberg_stress_test()
    #shutil.copy2(os.path.join("..","exe","windows","x64","Debug","pestpp-glm.exe"),os.path.join("..","bin","win","pestpp-glm.exe"))
    #tenpar_xsec_stress_test_2()
    #tenpar_xsec_stress_test_3()
    #tenpar_xsec_stress_test_5super()
    
    #tenpar_xsec_stress_test_hp()
    #tenpar_xsec_stress_test_panther()
    #tenpar_xsec_stress_test_bnds()
    

        
    #invest()
    #tenpar_xsec_high_phi_test()
    
    #new_fmt_load_test()
    #threept_fail_test()
