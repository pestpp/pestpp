"""panther under a bad network: a real master and agents, with a small "chaos proxy" sitting
between them that makes the connections misbehave the way busy or unstable networks do.

tcp already deals with lost, reordered and duplicated packets, so what reaches pest++ from a
bad network is: delays, messages arriving in many small pieces, stalls, connections cut part
way through a message, agents coming and going, and other programs (port scanners, security
tools) connecting to the master's port. each test sets up one of those and checks:
- the run finishes
- the answer is the same as a clean run of the same case (model runs give the same answer
  every time, so it should match exactly)
- the rmr file has none of the lines the input checks write when something is badly wrong

each case runs twice, with and without panther_secret. with the secret, any message that was
changed, cut short or delivered twice fails its hmac check, so a run that finishes with the
same answer is good evidence nothing got garbled.

no extra python packages: the proxy and scanner only use the standard library.
"""
import os
import random
import select
import shutil
import socket
import subprocess
import threading
import time

import pandas as pd
import pyemu

from fixture_utils import scratch_template
from panther_hmac_tests import _exe_path, _model_bin_on_path, _copy, _read, _stop


def _secret():
    return "Not-A-Real-Secret-But-Long-Enough-42"


def _bad_lines():
    """lines the input checks write when something is wrong - none should show up"""
    return ["error handling a message", "but that agent was sent run_id", "over the limit",
            "smaller than the header", "unknown type"]


class _ChaosProxy(object):
    """forwards each agent connection to the master, misbehaving on the way.

    mode:
      clean  - just forwards
      jitter - a random delay of up to 30 ms before each piece
      tiny   - splits everything into pieces of 1 to 7 bytes
      stall  - now and then stops forwarding for 2 to 5 seconds
      drop   - cuts a few connections part way through a message (agents reconnect)
      flip   - now and then changes one byte (only used with panther_secret, see below)
    """

    def __init__(self, listen_port, target_port, mode, seed=11, max_events=4):
        self.listen_port = listen_port
        self.target_port = target_port
        self.mode = mode
        self.seed = seed
        self.max_events = max_events
        self.stats = {"connections": 0, "stalls": 0, "drops": 0, "flips": 0, "pieces": 0}
        self.lock = threading.Lock()
        self.stop_flag = threading.Event()
        self.socks = []
        self.lst = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
        self.lst.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
        self.lst.bind(("127.0.0.1", listen_port))
        self.lst.listen(64)
        self.lst.settimeout(0.5)
        self.thread = threading.Thread(target=self._accept_loop, daemon=True)
        self.thread.start()

    def _event(self, name):
        """count one stall/drop/flip, if there are any left to spend"""
        with self.lock:
            if self.stats[name] >= self.max_events:
                return False
            self.stats[name] += 1
            return True

    def _accept_loop(self):
        while not self.stop_flag.is_set():
            try:
                agent, _ = self.lst.accept()
            except socket.timeout:
                continue
            except OSError:
                break
            try:
                master = socket.create_connection(("localhost", self.target_port), timeout=10)
                master.settimeout(None)
            except OSError:
                agent.close()
                continue
            with self.lock:
                self.stats["connections"] += 1
                n = self.stats["connections"]
                self.socks.extend([agent, master])
            state = {"closed": False, "sent_to_agent": 0, "cut_at": None}
            rng = random.Random(self.seed * 1000 + n)
            if self.mode == "drop" and rng.random() < 0.7:
                # part way through the run's traffic, so the cut lands inside a message
                state["cut_at"] = rng.randint(1500, 30000)
            for src, dst, to_agent in ((agent, master, False), (master, agent, True)):
                threading.Thread(target=self._pump, args=(src, dst, to_agent, state,
                                 random.Random(self.seed * 1000 + 2 * n + int(to_agent))),
                                 daemon=True).start()

    def _close_pair(self, a, b, state):
        state["closed"] = True
        for s in (a, b):
            try:
                s.shutdown(socket.SHUT_RDWR)
            except OSError:
                pass
            try:
                s.close()
            except OSError:
                pass

    def _pump(self, src, dst, to_agent, state, rng):
        try:
            while not state["closed"]:
                data = src.recv(65536)
                if not data:
                    break
                if self.mode == "jitter":
                    time.sleep(rng.uniform(0.0, 0.03))
                elif self.mode == "stall":
                    if rng.random() < 0.05 and self._event("stalls"):
                        time.sleep(rng.uniform(2.0, 5.0))
                elif self.mode == "flip":
                    if len(data) > 8 and rng.random() < 0.03 and self._event("flips"):
                        b = bytearray(data)
                        i = rng.randrange(len(b))
                        b[i] ^= 0x10
                        data = bytes(b)
                elif self.mode == "drop" and to_agent and state["cut_at"] is not None:
                    left = state["cut_at"] - state["sent_to_agent"]
                    if left < len(data) and self._event("drops"):
                        if left > 0:
                            dst.sendall(data[:left])
                        break
                if self.mode == "tiny":
                    i = 0
                    while i < len(data):
                        k = rng.randint(1, 7)
                        dst.sendall(data[i:i + k])
                        i += k
                        with self.lock:
                            self.stats["pieces"] += 1
                        if self.stats["pieces"] % 64 == 0:
                            time.sleep(0.001)
                else:
                    dst.sendall(data)
                if to_agent:
                    state["sent_to_agent"] += len(data)
        except OSError:
            pass
        self._close_pair(src, dst, state)

    def close(self):
        self.stop_flag.set()
        try:
            self.lst.close()
        except OSError:
            pass
        with self.lock:
            socks = list(self.socks)
        for s in socks:
            try:
                s.close()
            except OSError:
                pass


class _Scanner(object):
    """what a port scanner or security tool does to the master's port: connect and say
    nothing, send junk, a web request, the start of a tls connection, junk one byte at a
    time, or connect and close straight away. a few waves of each while the run goes on"""

    def __init__(self, port, waves=3, wave_gap=4.0, n_silent=6, seed=5):
        self.port = port
        self.stats = {"silent": 0, "junk": 0, "http": 0, "tls": 0, "drip": 0, "close": 0, "refused": 0}
        self.lock = threading.Lock()
        self.threads = []
        self.rng = random.Random(seed)
        self.waves = waves
        self.wave_gap = wave_gap
        self.n_silent = n_silent
        self.thread = threading.Thread(target=self._run, daemon=True)
        self.thread.start()

    def _hit(self, kind):
        try:
            s = socket.create_connection(("localhost", self.port), timeout=5)
        except OSError:
            with self.lock:
                self.stats["refused"] += 1
            return
        with self.lock:
            self.stats[kind] += 1
        try:
            if kind == "silent":
                time.sleep(12.0)
            elif kind == "junk":
                s.sendall(bytes(random.Random(7).getrandbits(8) for _ in range(300)))
                time.sleep(2.0)
            elif kind == "http":
                s.sendall(b"GET / HTTP/1.1\r\nHost: localhost\r\n\r\n")
                time.sleep(2.0)
            elif kind == "tls":
                s.sendall(bytes([0x16, 0x03, 0x01, 0x00, 0xa5, 0x01, 0x00, 0x00, 0xa1, 0x03, 0x03]) + bytes(64))
                time.sleep(2.0)
            elif kind == "drip":
                for i in range(16):
                    s.sendall(bytes([i * 7 % 256]))
                    time.sleep(0.5)
        except OSError:
            pass
        try:
            s.close()
        except OSError:
            pass

    def _run(self):
        for _ in range(self.waves):
            kinds = ["silent"] * self.n_silent + ["junk", "http", "tls", "drip", "close"]
            for kind in kinds:
                t = threading.Thread(target=self._hit, args=(kind,), daemon=True)
                t.start()
                self.threads.append(t)
            time.sleep(self.wave_gap)

    def join(self):
        self.thread.join()
        for t in self.threads:
            t.join(timeout=30)


def _setup(tag, secret, num_reals, noptmax):
    _model_bin_on_path()
    t_d = scratch_template(os.path.join("ies_10par_xsec", "template"), suffix="_stress_" + tag)
    pst = pyemu.Pst(os.path.join(t_d, "pest.pst"))
    pst.control_data.noptmax = noptmax
    pst.pestpp_options["ies_num_reals"] = num_reals
    # an agent whose connection is cut comes back, as it would in a real run
    pst.pestpp_options["panther_agent_restart_on_error"] = True
    # the model runs take ~1 s, so a few seconds of network stall looks like a hung run and
    # the master gives up on it - dropping a realization, which is right for a hung model but
    # means the answer can't be compared to the clean run. a stalled run is still sent again
    # to another agent (overdue_resched_fac), it just isn't given up on
    pst.pestpp_options["overdue_giveup_fac"] = 1000
    pst.pestpp_options.pop("panther_secret", None)
    if secret is not None:
        pst.pestpp_options["panther_secret"] = secret
    pst.write(os.path.join(t_d, "pest.pst"), version=2)
    return t_d


def _run_case(tag, port, secret=None, n_agents=4, proxy_mode=None, churn=False, scanner=False,
              num_reals=20, noptmax=2, timeout=900):
    """one master, n_agents agents, and whatever misbehaves. returns what happened"""
    exe = _exe_path("pestpp-ies")
    t_d = _setup(tag, secret, num_reals, noptmax)
    root = "ies_10par_xsec"
    m_d = _copy(t_d, os.path.join(root, "stress_master_" + tag))
    w_ds = [_copy(t_d, os.path.join(root, "stress_worker_{0}_{1}".format(tag, i))) for i in range(n_agents)]
    proxy = None
    agent_port = port
    if proxy_mode is not None:
        agent_port = port + 1
        proxy = _ChaosProxy(agent_port, port, proxy_mode)
    host = "127.0.0.1:{0}".format(agent_port) if proxy is not None else "localhost:{0}".format(port)

    def start(cwd, args):
        log = open(os.path.join(cwd, "stdout.txt"), "a")
        return subprocess.Popen([exe, "pest.pst", "/h", args], cwd=cwd, stdout=log, stderr=subprocess.STDOUT)

    procs = []
    agents = {}
    scan = None
    n_killed = 0
    start_t = time.time()
    try:
        master = start(m_d, ":{0}".format(port))
        procs.append(master)
        time.sleep(1.0)
        if scanner:
            scan = _Scanner(port)
        for w in w_ds:
            agents[w] = start(w, host)
        rng = random.Random(3)
        next_kill = time.time() + 4.0
        while master.poll() is None:
            if time.time() - start_t > timeout:
                raise RuntimeError("master did not finish in {0} s".format(timeout))
            if churn and time.time() > next_kill and n_killed < 8:
                # kill an agent outright, mid whatever it is doing, and start it again
                w = rng.choice(w_ds)
                agents[w].kill()
                agents[w].wait()
                agents[w] = start(w, host)
                n_killed += 1
                next_kill = time.time() + rng.uniform(2.0, 4.0)
            time.sleep(0.2)
        elapsed = time.time() - start_t
    finally:
        procs.extend(agents.values())
        _stop(procs)
        if proxy is not None:
            proxy.close()
    if scan is not None:
        scan.join()
    return {"m_d": m_d, "rc": master.returncode, "elapsed": elapsed,
            "rmr": _read(os.path.join(m_d, "pest.rmr")),
            "proxy": dict(proxy.stats) if proxy is not None else {},
            "scanner": dict(scan.stats) if scan is not None else {},
            "killed": n_killed}


def _results(m_d, noptmax):
    phi = pd.read_csv(os.path.join(m_d, "pest.phi.actual.csv"), index_col=0)
    par = pd.read_csv(os.path.join(m_d, "pest.{0}.par.csv".format(noptmax)), index_col=0)
    return phi, par


def _check(res, base, noptmax=2, allow=()):
    """the run finished, the answer matches the clean run, and nothing went badly wrong"""
    assert res["rc"] == 0, (res["m_d"], res["rc"])
    phi, par = _results(res["m_d"], noptmax)
    bphi, bpar = _results(base["m_d"], noptmax)
    assert phi.shape == bphi.shape, (phi.shape, bphi.shape)
    d_phi = (phi.values - bphi.values).__abs__().max()
    d_par = (par.values - bpar.values).__abs__().max()
    assert d_phi < 1.0e-10 and d_par < 1.0e-10, (res["m_d"], d_phi, d_par)
    bad = [l for l in res["rmr"].split("\n") if any(b in l for b in _bad_lines() if b not in allow)]
    assert len(bad) == 0, bad[:10]


def _report(tag, res):
    print("{0}: rc={1} elapsed={2:.1f}s proxy={3} scanner={4} killed={5}".format(
        tag, res["rc"], res["elapsed"], res["proxy"], res["scanner"], res["killed"]))


def _both(tag, port, **kw):
    """a clean run, then the same case under stress without and with panther_secret"""
    base = _run_case(tag + "_clean", port, **kw)
    _report(tag + "_clean", base)
    assert base["rc"] == 0
    out = {}
    for i, secret in enumerate((None, _secret())):
        name = tag + ("_secret" if secret else "_plain")
        res = _run_case(name, port + 2 * (i + 1), secret=secret, **_stress_kw(tag))
        _report(name, res)
        _check(res, base)
        out[name] = res
    return base, out


def _stress_kw(tag):
    """what each named test does to the run"""
    return {"jitter": {"proxy_mode": "jitter"},
            "tiny": {"proxy_mode": "tiny"},
            "stall": {"proxy_mode": "stall"},
            "drop": {"proxy_mode": "drop"},
            "churn": {"churn": True},
            "scanner": {"scanner": True}}[tag]


def stress_jitter_test(port=4501):
    """random delays on every piece of every message"""
    _both("jitter", port)


def stress_tiny_pieces_test(port=4511):
    """every message arrives in pieces of 1 to 7 bytes"""
    _, out = _both("tiny", port)
    assert all(r["proxy"]["pieces"] > 1000 for r in out.values())


def stress_stall_test(port=4521):
    """connections now and then stop moving for a few seconds"""
    _, out = _both("stall", port)
    assert all(r["proxy"]["stalls"] > 0 for r in out.values())


def stress_drop_test(port=4531):
    """a few connections are cut part way through a message; the agents come back and their
    runs are done again somewhere"""
    _, out = _both("drop", port)
    assert all(r["proxy"]["drops"] > 0 for r in out.values())


def stress_flip_test(port=4541):
    """network gear that changes bytes on a live connection. only run with panther_secret:
    without it a changed byte in a parameter or result value can't be noticed at all, which
    is the point of the secret. every change must be caught and cost only that connection"""
    base = _run_case("flip_clean", port)
    assert base["rc"] == 0
    res = _run_case("flip_secret", port + 2, secret=_secret(), proxy_mode="flip")
    _report("flip_secret", res)
    _check(res, base)
    assert res["proxy"]["flips"] > 0
    caught = [l for l in res["rmr"].split("\n") if "hmac check failed" in l or "corrupt" in l
              or "agent rejected" in l or "wrong security code" in l]
    assert len(caught) > 0, "bytes were changed but nothing was caught"


def stress_churn_test(port=4551):
    """agents killed outright every few seconds and started again"""
    _, out = _both("churn", port)
    assert all(r["killed"] > 0 for r in out.values())


def stress_many_agents_test(port=4561):
    """30 agents on a quick model, so the master's message loop is busy the whole time"""
    base = _run_case("many_clean", port, n_agents=4, num_reals=60)
    assert base["rc"] == 0
    for i, secret in enumerate((None, _secret())):
        name = "many_" + ("secret" if secret else "plain")
        res = _run_case(name, port + 2 * (i + 1), secret=secret, n_agents=30, num_reals=60)
        _report(name, res)
        _check(res, base)


def stress_scanner_test(port=4571):
    """a port scanner hitting the master during a run: 18 connections that say nothing for
    12 s, plus junk, a web request, a tls hello, a slow drip and connect-and-close, in three
    waves. the master must not wait on any of them - with panther_secret set, the handshake
    with a silent connection used to stop the whole master for 10 s"""
    base, out = _both("scanner", port)
    for name, res in out.items():
        # 18 silent connections at 10 s each would add 3 minutes if the master waited on them
        assert res["elapsed"] < base["elapsed"] + 30.0, (name, res["elapsed"], base["elapsed"])
    sec = out["scanner_secret"]["rmr"]
    rejected = [l for l in sec.split("\n") if "agent rejected" in l]
    assert any("said nothing" in l for l in rejected), rejected[:5]
    assert any("not a pest++ panther message" in l for l in rejected), rejected[:5]


if __name__ == "__main__":
    stress_scanner_test()
    stress_jitter_test()
    stress_tiny_pieces_test()
    stress_stall_test()
    stress_drop_test()
    stress_flip_test()
    stress_churn_test()
    stress_many_agents_test()
