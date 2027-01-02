"""panther_secret: hmac signing of panther messages, end to end with real master and agents.

the hashing, handshake and message signing are checked piece by piece in pestpp-selftest.
these tests check what a user sees:
- with the same secret everywhere, a run works and gives the same answer as without one
- agents with a wrong secret, or none, are turned away by the master, the run carries on with
  the good agents, and the rmr file says why
- an agent with a secret pointed at a master without one stops and says why
- the secret never shows up in the rec or rmr files
"""
import os
import platform
import shutil
import subprocess
import time

import pandas as pd
import pyemu

from fixture_utils import scratch_template


def _exe_path(name):
    """the built executable, wherever this checkout put it"""
    plat = platform.platform().lower()
    sub = "win" if os.name == "nt" else ("mac" if ("darwin" in plat or "macos" in plat) else "linux")
    ext = ".exe" if os.name == "nt" else ""
    bench = os.path.dirname(os.path.abspath(__file__))
    roots = [os.path.join(os.path.dirname(bench), "bin"),
             os.path.join("..", "..", "pestpp", "bin"),
             os.path.join("..", "..", "..", "..", "pestpp", "bin")]
    for root in roots:
        for cand in (os.path.join(root, sub, name + ext), os.path.join(root, name + ext)):
            if os.path.exists(cand):
                return os.path.abspath(cand)
    raise RuntimeError("could not find {0} under any of {1}".format(name, roots))


def _model_bin_on_path():
    plat = platform.platform().lower()
    sub = "win" if os.name == "nt" else ("mac" if ("darwin" in plat or "macos" in plat) else "linux")
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), "test_bin", sub)
    if d not in os.environ["PATH"]:
        os.environ["PATH"] += os.pathsep + d


def _setup(tag, secrets, noptmax=1, num_reals=10):
    """a scratch copy of the 10 par xsec template with one control file per entry in
    secrets (pst name -> secret, or None for no secret)"""
    _model_bin_on_path()
    t_d = scratch_template(os.path.join("ies_10par_xsec", "template"), suffix="_" + tag)
    pst = pyemu.Pst(os.path.join(t_d, "pest.pst"))
    pst.control_data.noptmax = noptmax
    pst.pestpp_options["ies_num_reals"] = num_reals
    # stop rather than retry forever, so a rejected agent exits and the test can see why
    pst.pestpp_options["panther_agent_restart_on_error"] = False
    for pst_name, secret in secrets.items():
        pst.pestpp_options.pop("panther_secret", None)
        if secret is not None:
            pst.pestpp_options["panther_secret"] = secret
        pst.write(os.path.join(t_d, pst_name), version=2)
    return t_d


def _copy(t_d, d):
    if os.path.exists(d):
        shutil.rmtree(d)
    shutil.copytree(t_d, d)
    return d


def _read(path):
    if not os.path.exists(path):
        return ""
    with open(path, "r", errors="replace") as f:
        return f.read()


def _start(exe, pst_name, cwd, host):
    log = open(os.path.join(cwd, "stdout.txt"), "w")
    return subprocess.Popen([exe, pst_name, "/h", host], cwd=cwd, stdout=log, stderr=subprocess.STDOUT)


def _stop(procs):
    for p in procs:
        if p.poll() is None:
            p.kill()
    for p in procs:
        try:
            p.wait(timeout=30)
        except subprocess.TimeoutExpired:
            pass


def panther_hmac_matching_secret_test(port=4471):
    """same secret on the master and all agents: the run works, matches a run without a
    secret, and the secret is not written anywhere"""
    exe = _exe_path("pestpp-ies")
    secret = "Not-A-Real-Secret-But-Long-Enough-42"
    t_d = _setup("hmac_match", {"pest.pst": None, "pest_secret.pst": secret})

    m_plain = os.path.join("ies_10par_xsec", "master_hmac_plain")
    pyemu.os_utils.start_workers(t_d, exe, "pest.pst", 3, master_dir=m_plain,
                                 worker_root="ies_10par_xsec", port=port)
    m_signed = os.path.join("ies_10par_xsec", "master_hmac_signed")
    pyemu.os_utils.start_workers(t_d, exe, "pest_secret.pst", 3, master_dir=m_signed,
                                 worker_root="ies_10par_xsec", port=port + 1)

    plain = pd.read_csv(os.path.join(m_plain, "pest.phi.actual.csv"), index_col=0)
    signed = pd.read_csv(os.path.join(m_signed, "pest_secret.phi.actual.csv"), index_col=0)
    assert plain.shape == signed.shape, (plain.shape, signed.shape)
    # signing changes what goes over the wire, not the numbers
    diff = (plain - signed).abs().max().max()
    assert diff < 1.0e-10, diff

    rmr = _read(os.path.join(m_signed, "pest_secret.rmr"))
    rec = _read(os.path.join(m_signed, "pest_secret.rec"))
    assert "every message to and from agents is hmac signed" in rmr
    assert "hmac handshake ok with agent" in rmr
    assert "agent rejected" not in rmr
    # the option report prints names in upper case
    assert "panther_secret: <set>" in rec.lower()
    for txt in (rmr, rec):
        assert secret not in txt and secret.upper() not in txt and secret.lower() not in txt


def panther_hmac_reject_test(port=4473):
    """two good agents, one with a wrong secret and one with none: the bad ones are turned
    away with a reason, the run finishes on the good ones"""
    exe = _exe_path("pestpp-ies")
    secret = "Not-A-Real-Secret-But-Long-Enough-42"
    t_d = _setup("hmac_reject", {"pest.pst": secret,
                                 "pest_wrong.pst": "A-Different-Secret-Also-Long-99",
                                 "pest_none.pst": None})
    root = "ies_10par_xsec"
    m_d = _copy(t_d, os.path.join(root, "master_hmac_reject"))
    w_wrong = _copy(t_d, os.path.join(root, "worker_hmac_wrong"))
    w_none = _copy(t_d, os.path.join(root, "worker_hmac_none"))
    w_good = [_copy(t_d, os.path.join(root, "worker_hmac_good{0}".format(i))) for i in range(2)]
    host = "localhost:{0}".format(port)
    procs = []
    try:
        # the bad agents first, so they are knocking when the master opens the port and are
        # dealt with before the good ones arrive and the run takes off
        procs.append(_start(exe, "pest_wrong.pst", w_wrong, host))
        procs.append(_start(exe, "pest_none.pst", w_none, host))
        master = _start(exe, "pest.pst", m_d, ":{0}".format(port))
        procs.append(master)
        time.sleep(5)
        for w in w_good:
            procs.append(_start(exe, "pest.pst", w, host))
        master.wait(timeout=600)
        assert master.returncode == 0, master.returncode
    finally:
        _stop(procs)

    rmr = _read(os.path.join(m_d, "pest.rmr"))
    rejected = [l for l in rmr.split("\n") if "agent rejected" in l]
    assert any("does not match" in l for l in rejected), rejected
    # the agent with no secret is turned away too; how it answers depends on what it makes of
    # the master's signed greeting, but either way the reason names the missing secret
    assert any("panther_secret" in l and "does not match" not in l for l in rejected), rejected
    assert sum("hmac handshake ok with agent" in l for l in rmr.split("\n")) >= 2

    phi = pd.read_csv(os.path.join(m_d, "pest.phi.actual.csv"), index_col=0)
    assert phi.shape[0] == 2, phi.shape  # iteration 0 and 1

    wrong_rec = _read(os.path.join(w_wrong, "panther_worker.rec"))
    assert "panther_secret does not match" in wrong_rec, wrong_rec[-2000:]


def panther_hmac_agent_vs_unsigned_master_test(port=4475):
    """an agent with a secret pointed at a master without one stops and says why"""
    exe = _exe_path("pestpp-ies")
    t_d = _setup("hmac_nomaster", {"pest.pst": None, "pest_secret.pst": "Not-A-Real-Secret-But-Long-Enough-42"})
    root = "ies_10par_xsec"
    m_d = _copy(t_d, os.path.join(root, "master_hmac_unsigned"))
    w_d = _copy(t_d, os.path.join(root, "worker_hmac_signed"))
    procs = []
    try:
        master = _start(exe, "pest.pst", m_d, ":{0}".format(port))
        procs.append(master)
        worker = _start(exe, "pest_secret.pst", w_d, "localhost:{0}".format(port))
        procs.append(worker)
        worker.wait(timeout=120)
        assert worker.returncode != 0, worker.returncode
    finally:
        _stop(procs)
    rec = _read(os.path.join(w_d, "panther_worker.rec"))
    assert "master is using the old, unsigned protocol" in rec, rec[-2000:]


def panther_hmac_short_secret_test():
    """a too-short secret stops the master at startup, before any agent can connect"""
    exe = _exe_path("pestpp-ies")
    t_d = _setup("hmac_short", {"pest.pst": "tooshort"})
    m_d = _copy(t_d, os.path.join("ies_10par_xsec", "master_hmac_short"))
    p = subprocess.run([exe, "pest.pst", "/h", ":4477"], cwd=m_d, capture_output=True, text=True, timeout=120)
    assert p.returncode != 0
    assert "panther_secret is too short" in (p.stdout + p.stderr + _read(os.path.join(m_d, "pest.rec")))


if __name__ == "__main__":
    panther_hmac_matching_secret_test()
    panther_hmac_reject_test()
    panther_hmac_agent_vs_unsigned_master_test()
    panther_hmac_short_secret_test()
