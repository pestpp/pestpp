"""the slow mf6 freyberg runs (the mf6_v5_* tests), moved out of basic_tests.py.

these run only on the nightly and manual ci runs, in the pestppCI-infrequent job, not on every
push.
"""
import os
import re
import sys
import shutil
import platform
import subprocess
import numpy as np
import pandas as pd
import platform
import pytest
import pyemu

from fixture_utils import scratch_template
bin_path = os.path.join("test_bin")
plat = "unknown"
if "linux" in platform.platform().lower():
    bin_path = os.path.join(bin_path,"linux")
    plat = "linux"
elif "darwin" in platform.platform().lower() or "macos" in platform.platform().lower() :
    bin_path = os.path.join(bin_path,"mac")
    plat = "apple"
else:
    bin_path = os.path.join(bin_path,"win")
    plat = "windows"

bin_path = os.path.abspath("test_bin")
os.environ["PATH"] += os.pathsep + bin_path


# bin_path = os.path.join("..","..","..","bin")
# exe = ""
# if "windows" in platform.platform().lower():
#     exe = ".exe"
# exe_path = os.path.join(bin_path, "pestpp-ies" + exe)

# case of either appveyor, travis or local
if os.path.exists(os.path.join("pestpp","bin")):
    bin_path = os.path.join("..","..","pestpp","bin")
else:
    bin_path = os.path.join("..","..","..","..","pestpp","bin")

        
if "windows" in platform.platform().lower():
    exe_path = os.path.join(bin_path, "win", "pestpp-ies.exe")
elif "darwin" in platform.platform().lower() or "macos" in platform.platform().lower() :
    exe_path = os.path.join(bin_path,  "mac", "pestpp-ies")
else:
    exe_path = os.path.join(bin_path, "linux", "pestpp-ies")

noptmax = 4
num_reals = 20
port = 4025


def mf6_v5_ies_test():
    model_d = "mf6_freyberg"

    t_d = scratch_template(os.path.join(model_d,"template"))
    m_d = os.path.join(model_d,"master_ies_glm_loc")
    #if os.path.exists(m_d):
    #    shutil.rmtree(m_d)
    pst = pyemu.Pst(os.path.join(t_d,"freyberg6_run_ies.pst"))
    pst.control_data.noptmax = 0
    pst.write(os.path.join(t_d,"freyberg6_run_ies.pst"))
    pyemu.os_utils.run("{0} freyberg6_run_ies.pst".format(exe_path),cwd=t_d)

    pst.control_data.noptmax = 3
    par = pst.parameter_data

    eff_lb = (par.parlbnd + (np.abs(par.parlbnd.values)*.01)).to_dict()
    eff_ub = (par.parubnd - (np.abs(par.parlbnd.values)*.01)).to_dict()
    log_idx = par.partrans.apply(lambda x: x=="log").to_dict()
    for p,log in log_idx.items():
        if log:
            lb = np.log10(par.loc[p,"parlbnd"])
            eff_lb[p] = (lb + (np.abs(lb)*.01))
            ub = np.log10(par.loc[p,"parubnd"])
            eff_ub[p] = (ub - (np.abs(ub)*.01))

    pargp_map = par.groupby(par.pargp).groups
    print(pargp_map)

    def check_arm(m_d, case, noptmax, rec_has=(), rec_lacks=()):
        # every iteration finished and the ensemble mean phi came down from the prior
        phi = pd.read_csv(os.path.join(m_d, case + ".phi.actual.csv"))
        print(m_d, phi.loc[:, ["iteration", "mean"]])
        assert phi.shape[0] == noptmax + 1, "{0}: {1} phi rows, expected {2}".format(m_d, phi.shape[0], noptmax + 1)
        assert phi["mean"].iloc[-1] < phi["mean"].iloc[0], "{0}: mean phi did not come down {1} -> {2}".\
            format(m_d, phi["mean"].iloc[0], phi["mean"].iloc[-1])
        rec = open(os.path.join(m_d, case + ".rec"), "r").read()
        for txt in rec_has:
            assert txt in rec, "{0}: '{1}' not in the rec file".format(m_d, txt)
        for txt in rec_lacks:
            assert txt not in rec, "{0}: '{1}' should not be in the rec file".format(m_d, txt)

    def check_mm(m_d, case, noptmax, alpha, localized):
        # the multimodal solve ran each iteration: it writes <case>.<iter>.mm.info.csv (verbose > 1)
        # with one row per realization and int(nreals * alpha) neighbors in each neighborhood
        for i in range(1, noptmax + 1):
            mm_files = [f for f in os.listdir(m_d) if f.startswith("{0}.{1}.".format(case, i)) and
                        f.endswith("mm.info.csv")]
            assert len(mm_files) > 0, "{0}: no mm.info.csv for iteration {1}".format(m_d, i)
            for mm_file in mm_files:
                df = pd.read_csv(os.path.join(m_d, mm_file))
                nn = len([c for c in df.columns if c.startswith("par_real_neighbor_")])
                print(mm_file, df.shape, nn)
                assert df.shape[0] > 0, mm_file
                assert nn == int(df.shape[0] * alpha), "{0}: {1} neighbors for {2} reals at alpha {3}".\
                    format(mm_file, nn, df.shape[0], alpha)
        # one multimodal solve per iteration, and the localized per-realization upgrade only when
        # there is a localizer
        log = open(os.path.join(m_d, case + ".log"), "r").read()
        assert log.count("multimodal solve for inflation factor") == noptmax, m_d
        if localized:
            assert "calculating localized multimodal upgrade" in log, m_d
        else:
            assert "localized multimodal upgrade" not in log, m_d


    m_d = os.path.join(model_d, "master_ies_glm_noloc_standard")
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    pst = pyemu.Pst(os.path.join(t_d, "freyberg6_run_ies.pst"))
    pst.pestpp_options.pop("ies_localizer",None)
    pst.pestpp_options.pop("ies_autoadaloc",None)
    pst.pestpp_options["ies_bad_phi_sigma"] = 2.5
    pst.pestpp_options["ies_num_reals"] = 30
    pst.pestpp_options["ensemble_output_precision"] = 40
    pst.control_data.noptmax = 3
    pst_name = "freyberg6_run_ies_glm_noloc_standard.pst"
    pst.write(os.path.join(t_d, pst_name))
    pyemu.os_utils.start_workers(t_d, exe_path, pst_name, num_workers=15,
                                 master_dir=m_d, worker_root=model_d, port=port)
    
    


    phidf = pd.read_csv(os.path.join(m_d,pst_name.replace(".pst",".phi.actual.csv")))
    assert phidf.shape[0] == pst.control_data.noptmax + 1
    for i in range(1,pst.control_data.noptmax+1):
        pcs = pd.read_csv(os.path.join(m_d,pst_name.replace(".pst",".{0}.pcs.csv".format(i))),index_col=0)
        #print(pcs)
        pe = pd.read_csv(os.path.join(m_d,pst_name.replace(".pst",".{0}.par.csv".format(i))),index_col=0)
        print(pe.shape)
        #print(pe)
        groups = pcs.index.values.copy()
        groups.sort()
        for group in groups:
            pnames = pargp_map[group].values
            lb_count,ub_count = 0,0
            for pname in pnames:
                lb,ub = eff_lb[pname],eff_ub[pname]
                v = pe.loc[:,pname].values.copy()
                if log_idx[pname]:
                    v = np.log10(v)
                low = np.zeros_like(v,dtype=int)
                low[v < lb] = 1
                high = np.zeros_like(v,dtype=int)
                high[v > ub] = 1
                lb_count += low.sum()
                ub_count += high.sum()
            print(i,group,len(pnames),lb_count,pcs.loc[group,"num_at_near_lbound"],ub_count,pcs.loc[group,"num_at_near_ubound"])
            assert lb_count == pcs.loc[group,"num_at_near_lbound"]
            assert ub_count == pcs.loc[group,"num_at_near_ubound"]
    
    pst.pestpp_options["ies_run_realname"] = "base"
    pst.pestpp_options["ies_par_en"] = "{0}.{1}.par.csv".format(pst_name.replace(".pst",""),3)
    pst.control_data.noptmax = -2
    pst.write(os.path.join(m_d, "test.pst"))
    pyemu.os_utils.run("{0} test.pst".format(exe_path),cwd=m_d)

    pst.pestpp_options.pop("ies_run_realname")
    pst.pestpp_options.pop("ies_par_en")

    pst.write(os.path.join(t_d,"freyberg6_run_ies_glm_loc.pst"))

    m_d = os.path.join(model_d, "master_ies_glm_covloc")
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    pst.pestpp_options["ies_loc_type"] = "cov"
    pst.pestpp_options["ies_lambda_mults"] = [1.0]
    pst.pestpp_options["lambda_scale_fac"] = [1.0]
    pst.control_data.noptmax = 2
    #pst.pestpp_options.pop("ies_localizer",None)
    pst.write(os.path.join(t_d, "freyberg6_run_ies_glm_covloc.pst"))
    pyemu.os_utils.start_workers(t_d, exe_path, "freyberg6_run_ies_glm_covloc.pst", num_workers=15,
                                 master_dir=m_d, worker_root=model_d, port=port)
    # cov localization is deprecated - it should be accepted, reported and run as local analysis
    check_arm(m_d, "freyberg6_run_ies_glm_covloc", 2,
              rec_has=["WARNING: covariance type localization deprecated"])

    m_d = os.path.join(model_d, "master_ies_glm_noloc")
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    pst = pyemu.Pst(os.path.join(t_d, "freyberg6_run_ies.pst"))
    pst.pestpp_options.pop("ies_localizer",None)
    pst.pestpp_options.pop("ies_autoadaloc",None)
    pst.pestpp_options["ies_lambda_mults"] = [1.0]
    pst.pestpp_options["lambda_scale_fac"] = [1.0]
    pst.control_data.noptmax = 2
    pst.write(os.path.join(t_d, "freyberg6_run_ies_glm_noloc.pst"))
    pyemu.os_utils.start_workers(t_d, exe_path, "freyberg6_run_ies_glm_noloc.pst", num_workers=15,
                                 master_dir=m_d, worker_root=model_d, port=port)
    check_arm(m_d, "freyberg6_run_ies_glm_noloc", 2, rec_lacks=["mda factor"])

    m_d = os.path.join(model_d, "master_ies_mda_loc")
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    pst = pyemu.Pst(os.path.join(t_d, "freyberg6_run_ies.pst"))
    pst.pestpp_options["ies_lambda_mults"] = [1.0]
    pst.pestpp_options["lambda_scale_fac"] = [1.0]
    pst.control_data.noptmax = 2
    pst.pestpp_options["ies_use_mda"] = True
    pst.write(os.path.join(t_d, "freyberg6_run_ies_mda_loc.pst"))
    pyemu.os_utils.start_workers(t_d, exe_path, "freyberg6_run_ies_mda_loc.pst", num_workers=15,
                                 master_dir=m_d, worker_root=model_d, port=port)
    check_arm(m_d, "freyberg6_run_ies_mda_loc", 2, rec_has=["mda factor"])
    
    # m_d = os.path.join(model_d, "master_ies_mda_covloc")
    # if os.path.exists(m_d):
    #     shutil.rmtree(m_d)
    # pst = pyemu.Pst(os.path.join(t_d, "freyberg6_run_ies.pst"))
    # pst.control_data.noptmax = 3
    # pst.pestpp_options["ies_use_mda"] = True
    # pst.pestpp_options["ies_loc_type"] = "cov"
    # pst.write(os.path.join(t_d, "freyberg6_run_ies_mda_covloc.pst"))
    # pyemu.os_utils.start_workers(t_d, exe_path, "freyberg6_run_ies_mda_covloc.pst", num_workers=15,
    #                              master_dir=m_d, worker_root=model_d, port=port)
    
    m_d = os.path.join(model_d, "master_ies_mda_noloc")
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    pst = pyemu.Pst(os.path.join(t_d, "freyberg6_run_ies.pst"))
    pst.control_data.noptmax = 2
    pst.pestpp_options["ies_lambda_mults"] = [1.0]
    pst.pestpp_options["lambda_scale_fac"] = [1.0]
    pst.pestpp_options["ies_use_mda"] = True
    pst.pestpp_options.pop("ies_localizer", None)
    pst.pestpp_options.pop("ies_autoadaloc", None)
    pst.write(os.path.join(t_d, "freyberg6_run_ies_mda_noloc.pst"))
    pyemu.os_utils.start_workers(t_d, exe_path, "freyberg6_run_ies_mda_noloc.pst", num_workers=15,
                                 master_dir=m_d, worker_root=model_d, port=port)
    check_arm(m_d, "freyberg6_run_ies_mda_noloc", 2, rec_has=["mda factor"])

    m_d = os.path.join(model_d, "master_ies_glm_loc_mm")
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    pst = pyemu.Pst(os.path.join(t_d, "freyberg6_run_ies.pst"))
    pst.control_data.noptmax = 2
    pst.pestpp_options["ies_lambda_mults"] = [1.0]
    pst.pestpp_options["lambda_scale_fac"] = [1.0]
    pst.pestpp_options["ies_num_threads"] = 1
    pst.pestpp_options["ies_use_mda"] = False
    # keeps the template's localizer and autoadaloc, so this is the localized multimodal solve
    pst.pestpp_options["ies_multimodal_alpha"] = 0.1
    pst.pestpp_options["ies_verbose_level"] = 2
    pst.write(os.path.join(t_d, "freyberg6_run_ies_glm_loc_mm.pst"))
    pyemu.os_utils.start_workers(t_d, exe_path, "freyberg6_run_ies_glm_loc_mm.pst", num_workers=15,
                                 master_dir=m_d, worker_root=model_d, port=port)
    check_arm(m_d, "freyberg6_run_ies_glm_loc_mm", 2)
    check_mm(m_d, "freyberg6_run_ies_glm_loc_mm", 2, 0.1, True)

    m_d = os.path.join(model_d, "master_ies_glm_noloc_mm")
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    pst = pyemu.Pst(os.path.join(t_d, "freyberg6_run_ies.pst"))
    pst.control_data.noptmax = 2
    pst.pestpp_options["ies_use_mda"] = False
    pst.pestpp_options["ies_lambda_mults"] = [1.0]
    pst.pestpp_options["lambda_scale_fac"] = [1.0]
    pst.pestpp_options.pop("ies_localizer", None)
    pst.pestpp_options.pop("ies_autoadaloc", None)
    pst.pestpp_options["ies_multimodal_alpha"] = 0.25
    pst.pestpp_options["ies_verbose_level"] = 2
    pst.write(os.path.join(t_d, "freyberg6_run_ies_glm_noloc_mm.pst"))
    pyemu.os_utils.start_workers(t_d, exe_path, "freyberg6_run_ies_glm_noloc_mm.pst", num_workers=15,
                                 master_dir=m_d, worker_root=model_d, port=port)
    check_arm(m_d, "freyberg6_run_ies_glm_noloc_mm", 2)
    check_mm(m_d, "freyberg6_run_ies_glm_noloc_mm", 2, 0.25, False)


def mf6_v5_sen_test():

    model_d = "mf6_freyberg"

    t_d = scratch_template(os.path.join(model_d,"template"))
    m_d = os.path.join(model_d,"master_sen")
    if os.path.exists(m_d):
       shutil.rmtree(m_d)
    pst = pyemu.Pst(os.path.join(t_d,"freyberg6_run_sen.pst"))
    pst.pestpp_options["gsa_morris_p"] = 4
    pst.pestpp_options["gsa_morris_r"] = 4
    pst.pestpp_options["panther_transfer_on_finish"] = ["freyberg6_freyberg.cbc","freyberg6.lst","ies_prior.jcb"]
    pst.write(os.path.join(t_d,"freyberg6_run_sen_trn.pst"))
    m_d = os.path.join(model_d,"master_sen")
    pyemu.os_utils.start_workers(t_d, exe_path.replace("-ies","-sen"), "freyberg6_run_sen_trn.pst",
                                 num_workers=50, worker_root=model_d,
                                 port=port,verbose=True,master_dir=m_d)

    pst = pyemu.Pst(os.path.join(m_d,"freyberg6_run_sen_trn.pst"))
    mio_file = os.path.join(m_d,"freyberg6_run_sen_trn.mio")
    assert os.path.exists(mio_file),mio_file
    df = pd.read_csv(mio_file)
    assert df.shape[0] > 1
    msn_file = mio_file.replace(".mio",".msn")
    assert os.path.exists(msn_file),msn_file
    msngrp_file = msn_file.replace(".msn",".group.msn")
    assert os.path.exists(msngrp_file),msngrp_file

    jcb_files = [f for f in os.listdir(m_d) if f.lower().startswith("ftx_") and f.lower().endswith(".jcb")]
    print(len(jcb_files))
    assert len(jcb_files) == 52
    for jcb_file in jcb_files:
        j = pyemu.Jco.from_binary(os.path.join(m_d,jcb_file))

    lst_files = [f for f in os.listdir(m_d) if f.lower().startswith("ftx_") and f.lower().endswith(".lst")]
    print(len(lst_files))
    assert len(lst_files) == 52
    
    cbc_files = [f for f in os.listdir(m_d) if f.lower().startswith("ftx") and f.lower().endswith(".cbc")]
    print(len(cbc_files))
    assert len(cbc_files) == 52


def mf6_v5_opt_stack_test():
    model_d = "mf6_freyberg"
    
    t_d = scratch_template(os.path.join(model_d,"template"))
    m_d = os.path.join(model_d,"master_opt_stack")
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    pst = pyemu.Pst(os.path.join(t_d,"freyberg6_run_opt.pst"))
    m_d = os.path.join(model_d,"master_opt_stack")
    pyemu.os_utils.start_workers(t_d, exe_path.replace("-ies","-opt"), "freyberg6_run_opt.pst", 
                                 num_workers=15, master_dir=m_d,worker_root=model_d,
                                 port=port)

    assert os.path.exists(os.path.join(m_d,"freyberg6_run_opt.1.sim+chance.rei"))
    assert os.path.exists(os.path.join(m_d,"freyberg6_run_opt.1.obs_stack.csv"))


def mf6_v5_glm_test():
    model_d = "mf6_freyberg"
    
    
    t_d = scratch_template(os.path.join(model_d,"template"))
    m_d = os.path.join(model_d,"master_glm")
    if os.path.exists(m_d):
        shutil.rmtree(m_d)
    pst = pyemu.Pst(os.path.join(t_d,"freyberg6_run_glm.pst"))
    m_d = os.path.join(model_d,"master_glm")
    # resolved, not a bare name: a bare "pestpp-glm" is found only through the ../bin/<plat>
    # entry pyemu puts on PATH at import, so it silently runs whatever pestpp-glm happens to be
    # installed on the machine rather than the one just built
    pyemu.os_utils.start_workers(t_d, exe_path.replace("-ies","-glm"), "freyberg6_run_glm.pst",
                                 num_workers=15, master_dir=m_d,worker_root=model_d,
                                 port=port)

    oe_file = os.path.join(m_d,"freyberg6_run_glm.post.obsen.csv")
    assert os.path.exists(oe_file)
    oe = pd.read_csv(oe_file)
    assert oe.shape[0] == pst.pestpp_options["glm_num_reals"],"{0},{1}".\
        format(oe.shape[0],pst.pestpp_options["glm_num_reals"])


def mf6_v5_ies_nonpersistent_test():
    model_d = "mf6_freyberg"

    t_d = scratch_template(os.path.join(model_d,"template"))
    m_d = os.path.join(model_d,"master_ies_glm_loc")
    #if os.path.exists(m_d):
    #    shutil.rmtree(m_d)
    pst = pyemu.Pst(os.path.join(t_d,"freyberg6_run_ies.pst"))
    pst.control_data.noptmax = 0
    pst.write(os.path.join(t_d,"freyberg6_run_ies.pst"))
    pyemu.os_utils.run("{0} freyberg6_run_ies.pst".format(exe_path),cwd=t_d)

    pst.control_data.noptmax = -1
    par = pst.parameter_data

    eff_lb = (par.parlbnd + (np.abs(par.parlbnd.values)*.01)).to_dict()
    eff_ub = (par.parubnd - (np.abs(par.parlbnd.values)*.01)).to_dict()
    log_idx = par.partrans.apply(lambda x: x=="log").to_dict()
    for p,log in log_idx.items():
        if log:
            lb = np.log10(par.loc[p,"parlbnd"])
            eff_lb[p] = (lb + (np.abs(lb)*.01))
            ub = np.log10(par.loc[p,"parubnd"])
            eff_ub[p] = (ub - (np.abs(ub)*.01))

    pargp_map = par.groupby(par.pargp).groups
    print(pargp_map)


    m_d = None
    m_d = os.path.join(model_d, "master_ies_nonpersist")
    if os.path.exists(m_d):
         shutil.rmtree(m_d)
    pst = pyemu.Pst(os.path.join(t_d, "freyberg6_run_ies.pst"))
    pst.pestpp_options.pop("ies_localizer",None)
    pst.pestpp_options.pop("ies_autoadaloc",None)
    pst.pestpp_options["panther_persistent_workers"] = False
    pst.pestpp_options["ies_bad_phi_sigma"] = 2.5
    pst.pestpp_options["ies_num_reals"] = 100
    pst.pestpp_options["ensemble_output_precision"] = 40
    pst.pestpp_options["panther_master_timeout_milliseconds"] = 1000
    pst.control_data.noptmax = -1
    pst_name = "freyberg6_run_ies_nonpersist.pst"
    pst.write(os.path.join(t_d, pst_name))
    num_workers = 15
    pyemu.os_utils.start_workers(t_d, exe_path, pst_name, num_workers=num_workers,
                                 master_dir=m_d, worker_root=model_d, port=port)

    found = 0
    with open(os.path.join(m_d,pst_name.replace(".pst",".rmr")),'r') as f:
        for line in f:
            if "using non-persistent agents" in line:
                found += 1
    print("found: ",found,"num workers: ",num_workers)
    assert found ==  num_workers


if __name__ == "__main__":
    mf6_v5_ies_test()
    mf6_v5_sen_test()
    mf6_v5_opt_stack_test()
    mf6_v5_glm_test()
    mf6_v5_ies_nonpersistent_test()
