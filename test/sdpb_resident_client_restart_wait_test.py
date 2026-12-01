#!/usr/bin/env python3
"""CTest for sdpb_resident_client's restart: a restart must not start the new process until the old one's
launcher has exited, i.e. until every old rank has exited and freed its memory.

Job 56178818 (O(2) nmax 14, 8 nodes): a 384 -> 512 rung climb stopped the 384-bit resident process, saw its exit.json and started
the 512-bit one at once. The old ranks still held ~85 GB a node, so the new process measured MemAvailable (the base of --maxMemory's
80%) ~55 GB low on node 0 and stopped on get_syrk_Q_config's memory check.

A fake resident process (no MPI, no sdpb) answers the client's quit like sdpb does: res.<n>.json, then exit.json. Its launcher then
lingers LINGER seconds before it exits, as srun does while the ranks wind down. Checks:
  1. quit() (an option fixed at start-up changed, the old process this client's own child) returns only once the launcher has exited;
  2. the same with the old process started by another client (its pid read from client.json on this host, as for a new rung's client);
  3. stop_others() (a new point's call stopping the last point's process) returns only once that launcher has exited;
  4. control: with LINGER the launcher is still up right after exit.json appears, so checks 1-3 could have failed. Without the
     fix (quit() returning at exit.json), checks 1-3 fail.
usage: sdpb_resident_client_restart_wait_test.py <sdpb_resident_client>
"""
import importlib.machinery
import importlib.util
import json
import os
import socket
import subprocess
import sys
import tempfile
import time
from pathlib import Path

LINGER = 2.0
FAKE = r'''
import json, os, sys, time
from pathlib import Path
ctl = Path(sys.argv[1]); linger = float(sys.argv[2]); seq = 1
(ctl / "ready.json").write_text(json.dumps({"status": "ready"}))
while True:
    if (ctl / "stop").exists():
        break
    c = ctl / "cmd.{}.json".format(seq)
    if c.exists():
        cmds = json.loads(c.read_text())["commands"]
        (ctl / ".tmp.res").write_text(json.dumps({"results": [{"cmd": x["cmd"]} for x in cmds]}))
        os.rename(str(ctl / ".tmp.res"), str(ctl / "res.{}.json".format(seq)))
        seq += 1
        if any(x["cmd"] == "quit" for x in cmds):
            break
    time.sleep(0.01)
(ctl / "exit.json").write_text(json.dumps({"exit": "quit"}))
time.sleep(linger)   # the launcher waits for the other ranks
'''


def load_client(path):
    loader = importlib.machinery.SourceFileLoader("sdpb_resident_client", path)
    spec = importlib.util.spec_from_loader("sdpb_resident_client", loader)
    mod = importlib.util.module_from_spec(spec)
    loader.exec_module(mod)
    return mod


def gone(p):
    """The launcher has exited: no such pid, or a zombie (exited, its memory freed, not yet reaped)."""
    try:
        os.kill(p.pid, 0)
    except ProcessLookupError:
        return True
    try:
        with open("/proc/{}/stat".format(p.pid)) as f:
            return f.read().rsplit(")", 1)[1].split()[0] == "Z"
    except (OSError, IndexError):
        return True


def launch(ctl, fake):
    ctl.mkdir(parents=True, exist_ok=True)
    for f in ctl.iterdir():   # as the client's start() does: a stale cmd.1.json would make the fake quit at once
        if f.name.startswith(("cmd.", "res.", ".tmp")) or f.name in ("ready.json", "exit.json", "stop", "client.json"):
            f.unlink()
    p = subprocess.Popen([sys.executable, str(fake), str(ctl), str(LINGER)], preexec_fn=os.setsid)
    t0 = time.time()
    while not (ctl / "ready.json").exists():
        if time.time() - t0 > 30:
            raise SystemExit("FAIL: the fake process never got ready")
        time.sleep(0.01)
    state = {"pid": p.pid, "host": socket.gethostname(), "seq": 0, "started": time.time()}
    (ctl / "client.json").write_text(json.dumps(state))
    return p


def main():
    client_path = sys.argv[1]
    mod = load_client(client_path)
    fail = 0
    with tempfile.TemporaryDirectory() as d:
        D = Path(d)
        fake = D / "fake_resident.py"
        fake.write_text(FAKE)
        os.environ["RESIDENT_SDPB"] = "/bin/false"
        os.environ["RESIDENT_REGISTRY"] = str(D / "registry")
        args = ["--checkpointDir", str(D / "ck"), "--sdpDir", str(D / "sdp")]

        # 4. control: the launcher outlives exit.json
        p = launch(D / "ctlctl", fake)
        (D / "ctlctl" / "stop").write_text("")
        while not (D / "ctlctl" / "exit.json").exists():
            time.sleep(0.01)
        if not gone(p):
            print("PASS: control: the launcher is still up when exit.json appears")
        else:
            print("FAIL: control: the launcher was gone at exit.json; the checks below can't fail")
            fail = 1
        p.wait()

        # 1. quit(), the old process this client's own child
        c = mod.Client(args)
        p = launch(c.ctl, fake)
        c.state = json.loads((c.ctl / "client.json").read_text())
        c.child = p
        c.quit("test 1")
        if gone(p):
            print("PASS: quit() with its own child returned after the launcher exited")
        else:
            print("FAIL: quit() with its own child returned while the launcher was still up")
            fail = 1
        p.wait()

        # 2. quit(), the old process another client's (a new rung's client): pid from client.json
        c = mod.Client(args)
        p = launch(c.ctl, fake)
        c.state = json.loads((c.ctl / "client.json").read_text())
        c.child = None
        c.quit("test 2")
        if gone(p):
            print("PASS: quit() of another client's process returned after its launcher exited")
        else:
            print("FAIL: quit() of another client's process returned while its launcher was still up")
            fail = 1
        p.wait()

        # 3. stop_others(): a new point's call stops the last point's process
        other = D / "other.resident"
        p = launch(other, fake)
        reg = Path(os.environ["RESIDENT_REGISTRY"])
        reg.mkdir(parents=True, exist_ok=True)
        (reg / "other").write_text(str(other))
        c = mod.Client(["--checkpointDir", str(D / "ck2"), "--sdpDir", str(D / "sdp")])
        c.stop_others()
        if gone(p):
            print("PASS: stop_others() returned after the other launcher exited")
        else:
            print("FAIL: stop_others() returned while the other launcher was still up")
            fail = 1
        p.wait()
    sys.exit(fail)


if __name__ == "__main__":
    main()
