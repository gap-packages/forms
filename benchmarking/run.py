#!/usr/bin/env python3
"""Benchmark driver for the forms package.

Runs two benchmark suites and writes the dashboard data to site/data.js:

  preserved     PreservedForms on the current working tree ("branch")
                against the master branch ("master", MeatAxe based code).
  intertwiners  MatrixIntertwiners (branch only) against
                MTX.BasisModuleHomomorphisms.

Each case runs in a GAP process. Phases inside the package are timed by
wrappers in gap/common.g; nothing in lib/ is changed.

Usage examples:
  ./run.py                      # full run (takes a while)
  ./run.py --preset quick       # small grid, a few minutes
  ./run.py --suite intertwiners -j 2
  ./run.py --label "new scalars" # name the run for the "Compare versions" tab
  ./run.py --export-only        # rebuild site/data.js and site/history.js
  ./run.py --deprecate 20261203-192924 "older grid"   # keep a run, but never pick it by default
  (with --versions branch the MeatAxe is not run again: its results come from the newest earlier
   run on the same inputs; --mtx run forces it)
"""

import argparse
import datetime
import json
import os
import platform
import queue
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
PKG_PARENT = os.path.dirname(REPO)  # directory that contains forms/
CACHE = os.path.join(HERE, ".cache")
MASTER_PARENT = os.path.join(CACHE, "master")
RESULTS = os.path.join(HERE, "results")
SITE = os.path.join(HERE, "site")
GAPDIR = os.path.join(HERE, "gap")

PRESERVED_FAMILIES = ["Sp", "SO+", "SO-", "SO odd", "SU", "CSp", "SL", "Sp+Sp", "Sp2xSp"]
NAMED_GROUPS = ["G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9",
                "G83_1", "G83_2", "GP22", "Gtriv"]
INTERTWINER_CASES = ["random", "random k=5", "single", "non-isomorphic", "S+T",
                     "non-split", "S+S", "S^4", "regular C2^k", "perm S_n",
                     "dihedral", "non-abs. irred.", "tensor 2 x m", "Sp dual", "SL dual"]

PRESETS = {
    "full": {
        # sparse but wide: small fields are cheap, so they do not get more points than large ones
        "preserved_n": [8, 32, 128, 256],
        "preserved_q": [2, 3, 9, 25, 64, 256, 625, 2401, 65521],
        "intertwiner_n": [16, 64, 128, 256],
        "intertwiner_q": [2, 9, 64, 251, 1024, 65521],
        "reps": 3,          # a case whose first repetition takes > 20 s runs only once (gap/main.g)
        "timeout": 600,
        "timeout_int": 300,
    },
    "medium": {
        "preserved_n": [8, 16, 32, 64],
        "preserved_q": [2, 3, 4, 9, 25, 64, 251],
        "intertwiner_n": [16, 32, 64, 128],
        "intertwiner_q": [2, 3, 9, 49, 251],
        "reps": 3,
        "timeout": 120,
        "timeout_int": 90,
    },
    "quick": {
        "preserved_n": [8, 16, 32],
        "preserved_q": [2, 3, 9, 25],
        "intertwiner_n": [16, 32, 64],
        "intertwiner_q": [2, 9, 251],
        "reps": 2,
        "timeout": 60,
        "timeout_int": 60,
    },
}


def sh(cmd, cwd=REPO):
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, check=True).stdout.strip()


def prepare_master(ref):
    """Extract <ref> of the repository into .cache/master/forms (git archive)."""
    commit = sh(["git", "rev-parse", ref])
    target = os.path.join(MASTER_PARENT, "forms")
    stamp = os.path.join(MASTER_PARENT, "COMMIT")
    if os.path.exists(stamp) and open(stamp).read().strip() == commit and os.path.isdir(target):
        add_bench_helpers(target)
        return commit
    if os.path.isdir(MASTER_PARENT):
        shutil.rmtree(MASTER_PARENT)
    os.makedirs(target)
    archive = subprocess.run(["git", "archive", "--format=tar", commit], cwd=REPO,
                             capture_output=True, check=True).stdout
    subprocess.run(["tar", "-x", "-C", target], input=archive, check=True)
    with open(stamp, "w") as f:
        f.write(commit + "\n")
    add_bench_helpers(target)
    return commit


def prepare_ref(ref):
    """Extract an arbitrary commit into .cache/ref-<sha>/forms, to benchmark it as the "branch" version."""
    commit = sh(["git", "rev-parse", ref])
    parent = os.path.join(CACHE, "ref-" + commit[:12])
    target = os.path.join(parent, "forms")
    if not os.path.isdir(target):
        os.makedirs(target)
        archive = subprocess.run(["git", "archive", "--format=tar", commit], cwd=REPO,
                                 capture_output=True, check=True).stdout
        subprocess.run(["tar", "-x", "-C", target], input=archive, check=True)
    add_bench_helpers(target)
    return commit, parent


def add_bench_helpers(target):
    """Copy the benchmark helpers into the master copy, so that
    ReadPackage("forms", "benchmarking/gap/common.g") and
    ReadPackage("forms", "tst/interesting_groups.g") work with both versions."""
    dst = os.path.join(target, "benchmarking", "gap")
    os.makedirs(dst, exist_ok=True)
    for f in os.listdir(GAPDIR):
        shutil.copy(os.path.join(GAPDIR, f), dst)
    shutil.copy(os.path.join(REPO, "tst", "interesting_groups.g"), os.path.join(target, "tst"))


PROGRESS = os.path.join(HERE, "results", "progress")


def progress_file(mode, version, family, n, q):
    """Same name as BenchProgressFile in gap/main.g."""
    name = "%s-%s-%s-%s-%s" % (mode, version, family, n, q)
    return os.path.join(PROGRESS, "".join(c if c.isalnum() or c == "-" else "_" for c in name) + ".txt")


def read_progress(mode, version, family, n, q):
    """What was running when a case was stopped, e.g. {"code": "MeatAxe", "rep": 2}, or None."""
    try:
        what, rep = open(progress_file(mode, version, family, n, q)).read().split()
        return {"code": what, "rep": int(rep)}
    except (OSError, ValueError):
        return None


def annotate_timeouts(path):
    """Fill in timeout_in from results/progress/ for the timeouts of one run file that lack it
    (runs started before run.py read the progress notes). Only valid right after that run:
    a later run overwrites the notes."""
    d = json.load(open(path))
    n = 0
    for r in d["results"]:
        if r.get("timeout") and not r.get("timeout_in") and not r.get("not_run"):
            r["timeout_in"] = read_progress(r["mode"], r["version"], r["family"], r["param_n"], r["param_q"])
            n += r["timeout_in"] is not None
    with open(path, "w") as f:
        json.dump(d, f, indent=1)
    return n


def gap_string(s):
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'


def gap_case(c):
    fam, n, q, seed = c
    if fam == "named":
        return "[%s, %s, 0, %d]" % (gap_string(fam), gap_string(n), seed)
    return "[%s, %d, %d, %d]" % (gap_string(fam), n, q, seed)


def mtx_reference(exclude=None):
    """MeatAxe results of the newest run that ran it, keyed by intertwiner case (family, n, q, seed):
    (stamp, {key: record}). The MeatAxe is GAP's code, so its results on the same inputs carry over."""
    deprecated = json.load(open(DEPRECATED)) if os.path.exists(DEPRECATED) else {}
    names = sorted((n for n in os.listdir(RESULTS) if n.startswith("run-") and n.endswith(".json")),
                   key=lambda n: (n[4:-5] not in deprecated, n[4:-5]))
    for name in reversed(names):
        stamp = name[4:-5]
        if stamp == exclude:
            continue
        try:
            d = json.load(open(os.path.join(RESULTS, name)))
        except (OSError, ValueError):
            continue
        ref = mtx_reference_of(d.get("results", []))
        if ref:
            return stamp, ref
    return None, {}


def mtx_reference_of(results):
    """The MeatAxe results among the records of one run: from master's MeatAxe-only job (runs from
    4 Dec 2026 on) or, in older runs, measured after MatrixIntertwiners in the branch's job."""
    ref = {}
    for r in results:
        if r.get("mode") != "intertwiners" or r.get("mtx_from") or r.get("mtx_skipped"):
            continue
        if r.get("mtx_ns") or (r.get("timeout") and (r.get("timeout_in") or {}).get("code") == "MeatAxe"):
            ref[(r["family"], str(r["param_n"]), r["param_q"], r["seed"])] = r
    return ref


def apply_mtx_reference(results, stamp, ref):
    """Fill the MeatAxe side of MatrixIntertwiners records measured without it (BENCH_SKIP_MTX).
    check = every matrix intertwines (and is independent, GAP side) and the dimension equals the
    MeatAxe's: a subspace of the true space with the same dimension is the whole space."""
    filled = missing = 0
    for r in results:
        if r.get("mode") != "intertwiners" or r.get("meataxe_only") or r.get("version") == "master":
            continue
        if not r.get("mtx_skipped") and not r.get("timeout"):
            continue
        for k in MTX_FIELDS:   # a refill (export, after the old reference was deprecated)
            r.pop(k, None)
        m = ref.get((r["family"], str(r["param_n"]), r["param_q"], r["seed"]))
        if m is None:
            missing += 1
            continue
        r["mtx_from"] = stamp
        filled += 1
        if m.get("timeout"):   # the MeatAxe ran out of time on this input in the reference run
            r["mtx_timeout_s"] = m.get("timeout_s")
        else:
            for k in ("mtx_ns", "mtx_run", "mtx_dim", "irreducible", "abs_irreducible"):
                if k in m:
                    r[k] = m[k]
        if r.get("timeout") or "dim" not in r:
            continue
        if "mtx_dim" in r:
            r["check"] = bool(r.get("self_check")) and r["dim"] == r["mtx_dim"]
            r["check_kind"] = "%s + dimension = MeatAxe's (run %s)" % (r.get("self_check_kind", "intertwines"), stamp)
        else:
            r["check"] = bool(r.get("self_check"))
            r["check_kind"] = "%s (MeatAxe timed out in run %s, dimension not compared)" % (
                r.get("self_check_kind", "intertwines"), stamp)
    return filled, missing


MTX_FIELDS = ("mtx_from", "mtx_timeout_s", "mtx_ns", "mtx_run", "mtx_dim", "irreducible", "abs_irreducible",
              "check", "check_kind")


def partial_fields(partial, partial_t, reps, now):
    """What a case that was killed (timeout) or crashed leaves behind: the finished repetitions
    ("@@REP" lines) and the last snapshot of the repetition that was running ("@@PARTIAL", phases
    up to then). The time since that snapshot is booked to the phase that was running then."""
    out = {}
    if reps:
        out["reps_done"] = [{k: r.get(k) for k in ("rep", "what", "total_ns")} for r in reps]
        # the last finished repetition of the code under test (not of the MeatAxe reference), with its
        # phases and solves (runs from 4 Dec 2026 on): shown when the case has no complete record
        full = [r for r in reps if r.get("what") != "MeatAxe" and "phases" in r]
        if full:
            out["rep_run"] = {k: full[-1].get(k) for k in ("rep", "what", "total_ns", "phases", "counts", "solves", "scalars")}
    if partial and not any(r.get("rep") == partial.get("rep") and r.get("what") == partial.get("what") for r in reps):
        run = {k: partial.get(k) for k in ("phases", "counts", "solves", "scalars", "rep", "what", "running", "self_time")}
        run["phases"] = dict(run.get("phases") or {})
        extra = int((now - partial_t) * 1e9) if partial_t else 0
        running = partial.get("running") or []
        if running and extra > 0:
            run["phases"][running[-1]] = run["phases"].get(running[-1], 0) + extra
        run["total_ns"] = (partial.get("elapsed_ns") or 0) + extra
        run["snapshot_age_s"] = round(extra / 1e9, 1)
        out["partial_run"] = run
    return out


class Runner:
    def __init__(self, gap, reps, timeout, log, pkgdirs=None, skip_mtx=False):
        self.skip_mtx = skip_mtx
        self.pkgdirs = pkgdirs or {"branch": PKG_PARENT, "master": MASTER_PARENT}
        self.gap = gap
        self.reps = reps
        self.timeout = timeout
        self.log = log
        self.lock = threading.Lock()

    def say(self, msg):
        with self.lock:
            print(msg, flush=True)
            self.log.write(msg + "\n")
            self.log.flush()

    def run_chunk(self, version, mode, cases):
        """Run cases in GAP processes; restart after a timeout. Returns results."""
        timeout = self.timeout[mode]
        pkgdir = self.pkgdirs[version]
        results = []
        todo = list(cases)
        timed_out = set()  # (family, q) whose smaller n timed out: skip larger n
        while todo:
            skip = [c for c in todo if (c[0], c[2]) in timed_out and c[0] != "named"]
            for c in skip:  # larger n of a (family, q) whose smaller n timed out: recorded, not run
                results.append({"mode": mode, "version": version, "family": c[0], "param_n": c[1],
                                "param_q": c[2], "seed": c[3], "timeout": True, "not_run": True,
                                "timeout_s": timeout})
            todo = [c for c in todo if c not in skip]
            if not todo:
                break
            with tempfile.NamedTemporaryFile("w", suffix=".g", delete=False) as f:
                f.write("BENCH_ROOT := %s;\n" % gap_string(GAPDIR + "/"))
                f.write("BENCH_VERSION := %s;\n" % gap_string(version))
                f.write("BENCH_MODE := %s;\n" % gap_string(mode))
                f.write("BENCH_REPS := %d;\n" % self.reps)
                if self.skip_mtx and mode == "intertwiners":
                    f.write("BENCH_SKIP_MTX := true;\n")
                f.write("BENCH_TST := %s;\n" % (
                    gap_string(os.path.join(REPO, "tst", "interesting_groups.g")) if mode == "preserved" else "fail"))
                f.write("BENCH_CASES := [\n%s\n];\n" % ",\n".join(gap_case(c) for c in todo))
                f.write("Read(Concatenation(BENCH_ROOT, \"main.g\"));\n")
                jobfile = f.name
            proc = subprocess.Popen([self.gap, "-q", "-o", "2g", "--packagedirs", pkgdir, jobfile],
                                    stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, text=True, bufsize=1)
            lines = queue.Queue()
            threading.Thread(target=lambda: [lines.put(l) for l in proc.stdout] + [lines.put(None)],
                             daemon=True).start()
            current = None
            started = time.time()
            partial, partial_t, reps = None, None, []   # what the running case reported so far
            tail = []
            finished = False
            killed = False
            while True:
                try:
                    line = lines.get(timeout=1)
                except queue.Empty:
                    line = ""
                if line is None:
                    break
                if line.startswith("@@START "):
                    current = json.loads(line[8:])
                    started = time.time()
                    partial, partial_t, reps = None, None, []
                elif line.startswith("@@PARTIAL "):
                    try:
                        partial, partial_t = json.loads(line[10:]), time.time()
                    except ValueError:
                        pass
                elif line.startswith("@@REP "):
                    try:
                        reps.append(json.loads(line[6:]))
                    except ValueError:
                        pass
                elif line.startswith("@@RESULT "):
                    r = json.loads(line[9:])
                    r["mode"] = mode
                    if not r.get("skipped"):
                        results.append(r)
                        self.say("  [%s %s] %-16s n=%-4s q=%-4s %8.1f ms" % (
                            mode[:5], version, r["family"], r["param_n"], r["param_q"],
                            sorted(r["totals_ns"])[len(r["totals_ns"]) // 2] / 1e6))
                    todo = todo[1:]
                    current = None
                elif line.startswith("@@DONE"):
                    finished = True
                elif line:
                    tail = (tail + [line.rstrip()])[-30:]
                if current is not None and time.time() - started > timeout:
                    proc.kill()
                    killed = True
                    self.say("  [%s %s] %-16s n=%-4s q=%-4s TIMEOUT (> %d s)" % (
                        mode[:5], version, current["family"], current["n"], current["q"], timeout))
                    results.append({"mode": mode, "version": version, "family": current["family"],
                                    "param_n": current["n"], "param_q": current["q"],
                                    "seed": current["seed"], "timeout": True,
                                    "timeout_s": timeout,
                                    "timeout_in": read_progress(mode, version, current["family"],
                                                                current["n"], current["q"]),
                                    **partial_fields(partial, partial_t, reps, time.time())})
                    timed_out.add((current["family"], current["q"]))
                    todo = todo[1:]
                    break
            proc.wait()
            os.unlink(jobfile)
            if not finished and current is not None and not killed:
                # GAP crashed or hit an error on this case: record it, go on with the rest
                self.say("  [%s %s] %s n=%s q=%s ERROR\n    %s" % (
                    mode[:5], version, current["family"], current["n"], current["q"],
                    "\n    ".join(tail[-8:])))
                results.append({"mode": mode, "version": version, "family": current["family"],
                                "param_n": current["n"], "param_q": current["q"],
                                "seed": current["seed"], "error": "\n".join(tail[-12:]),
                                **partial_fields(partial, partial_t, reps, time.time())})
                todo = todo[1:]
            elif not finished and current is None and todo and not killed:
                self.say("  GAP stopped unexpectedly:\n    " + "\n    ".join(tail[-12:]))
                break
        return results


def build_jobs(args, preset):
    jobs = []  # (version, mode, [cases])
    seed = 1
    if "preserved" in args.suite:
        for fam in PRESERVED_FAMILIES:
            if args.only and fam not in args.only:
                continue
            cases = []
            for q in preset["preserved_q"]:
                for n in preset["preserved_n"]:
                    cases.append((fam, n, q, 10007 * n + q))
            for version in args.versions:
                jobs.append((version, "preserved", cases))
        if not args.only or "named" in args.only:
            named = [("named", g, 0, 4242) for g in NAMED_GROUPS]
            for version in args.versions:
                jobs.append((version, "preserved", named))
    if "intertwiners" in args.suite and ("branch" in args.versions or ("master" in args.versions and args.mtx != "reuse")):
        for case in INTERTWINER_CASES:
            if args.only and case not in args.only:
                continue
            cases = []
            for q in preset["intertwiner_q"]:
                for n in preset["intertwiner_n"]:
                    cases.append((case, n, q, 7919 * n + q))
            if "branch" in args.versions:
                jobs.append(("branch", "intertwiners", cases))
            # master has no MatrixIntertwiners: its job times the MeatAxe alone (the baseline)
            if "master" in args.versions and args.mtx != "reuse":
                jobs.append(("master", "intertwiners", cases))
    return jobs


def machine_info():
    cpu = platform.processor()
    try:
        for line in open("/proc/cpuinfo"):
            if line.startswith("model name"):
                cpu = line.split(":", 1)[1].strip()
                break
    except OSError:
        pass
    return {"cpu": cpu, "cores": os.cpu_count(), "system": platform.platform()}


def gap_version(gap):
    out = subprocess.run([gap, "-q"], input='Print(GAPInfo.Version, "\\n");QUIT;\n',
                         capture_output=True, text=True, timeout=120).stdout
    return out.strip().splitlines()[-1] if out.strip() else "unknown"


def export(data=None):
    """site/data.js: full records of every benchmarked version (the dashboard compares any two),
    site/history.js: compact records for the "Compare versions" tab."""
    os.makedirs(SITE, exist_ok=True)
    versions = collect_versions()
    latest = os.path.join(RESULTS, "latest.json")
    meta = (data or (json.load(open(latest)) if os.path.exists(latest) else {})).get("meta", {})
    records = []
    vlist = []
    for v in versions:
        for key, r in v["full"].items():
            records.append(dict(r, vid=v["id"]))
        vlist.append({k: v[k] for k in ("id", "commit", "dirty", "name", "role", "commit_date", "subject", "runs", "run", "run_date", "partial", "deprecated")})
    with open(os.path.join(SITE, "data.js"), "w") as f:
        f.write("// generated by run.py, do not edit\nwindow.BENCH_DATA = ")
        json.dump({"meta": meta, "versions": vlist, "results": records}, f, separators=(",", ":"))
        f.write(";\n")
    export_history(versions)


def compact_result(r):
    """The part of one result that the "Compare versions" tab needs."""
    c = {"k": "%s|%s|%s|%s|%s" % ("p" if r["mode"] == "preserved" else "i", r["version"],
                                    r["family"], r["param_n"], r["param_q"]),
         "n": r.get("n"), "q": r.get("q")}
    if r.get("timeout") or r.get("error"):
        c["to"] = 1
        if r.get("timeout") and r.get("timeout_s"):   # the time limit: a timeout counts with it in speed-ups
            c["tl"] = r["timeout_s"]
        if r["mode"] == "intertwiners" and r["version"] == "master":   # the MeatAxe ran out of time
            c["mtx"] = 1
        return c
    tot = r.get("totals_ns") or []
    if tot:
        c["t"] = round(sorted(tot)[len(tot) // 2] / 1e6, 3)
    run = r.get("run")
    if run:
        c["ph"] = {k: round(v / 1e3) for k, v in run.get("phases", {}).items()}  # microseconds
        c["rt"] = round(run["total_ns"] / 1e3)
        if run.get("solves"):
            c["cond"] = sum(s.get("conditions", 0) for s in run["solves"])
            c["cyc"] = sum(1 for s in run["solves"] if s.get("cyclic"))
            c["ns"] = len(run["solves"])
    if r["mode"] == "preserved":
        c["f"] = r.get("nforms")
        if r.get("forms_valid") is False:
            c["bad"] = 1
    else:
        c["f"] = r.get("dim")
        if r.get("meataxe_only") or r["version"] == "master":   # master's MeatAxe-only record
            c["mtx"] = 1
            return c
        mt = r.get("mtx_ns") or []
        if mt:
            c["m"] = round(sorted(mt)[len(mt) // 2] / 1e6, 3)
            if r.get("mtx_from"):   # copied from an earlier run on the same input: not measured in this run
                c["mf"] = r["mtx_from"]
            elif r.get("mtx_run"):  # the MeatAxe's steps (master's side in the "Compare versions" tab)
                c["mph"] = {k: round(v / 1e3) for k, v in (r["mtx_run"].get("phases") or {}).items()}  # microseconds
                c["mrt"] = round(r["mtx_run"]["total_ns"] / 1e3)
        if r.get("check") is False:
            c["bad"] = 1
    return c


LABELS = os.path.join(RESULTS, "labels.json")
DEPRECATED = os.path.join(RESULTS, "deprecated.json")  # run stamp -> reason


def version_id(commit, dirty, stamp):
    # one entry per (code version, run): runs are never merged, so a comparison only ever
    # uses cases that both selected runs measured
    return commit[:12] + ("-dirty" if dirty else "") + "@" + stamp


def deprecate(stamp, reason):
    d = json.load(open(DEPRECATED)) if os.path.exists(DEPRECATED) else {}
    d[stamp] = reason or "deprecated"
    with open(DEPRECATED, "w") as f:
        json.dump(d, f, indent=1)


def set_label(commit, dirty, label):
    labels = json.load(open(LABELS)) if os.path.exists(LABELS) else {}
    labels[commit[:12] if not dirty else commit[:12] + "-dirty"] = label
    with open(LABELS, "w") as f:
        json.dump(labels, f, indent=1)


def commit_info(commit):
    try:
        out = sh(["git", "log", "-1", "--format=%cI%n%s", commit])
        date, subject = out.split("\n", 1)
        return date, subject
    except (subprocess.CalledProcessError, ValueError):
        return None, None


def collect_versions():
    """All tested code versions from results/run-*.json, oldest code first. Each has "full"
    (key -> full record, newest run wins) and "res" (key -> compact record)."""
    labels = json.load(open(LABELS)) if os.path.exists(LABELS) else {}
    deprecated = json.load(open(DEPRECATED)) if os.path.exists(DEPRECATED) else {}
    versions = {}
    # MeatAxe results a run copied from a reference that is deprecated by now: replaced by those of the
    # current reference (the newest not deprecated run with MeatAxe results), so deprecating an old
    # baseline moves every MatrixIntertwiners comparison onto the new one
    cur_stamp, cur_ref = mtx_reference()
    if cur_stamp in deprecated:
        cur_stamp, cur_ref = None, {}
    for name in sorted(os.listdir(RESULTS)):
        if not (name.startswith("run-") and name.endswith(".json")):
            continue
        try:
            d = json.load(open(os.path.join(RESULTS, name)))
        except (OSError, ValueError):
            continue
        m = d.get("meta", {})
        stamp = name[4:-5]
        fresh_roles = m.get("versions_run") or ["branch", "master"]
        refs = {}  # master times measured in the same run: noise reference for PreservedForms
        for r in d.get("results", []):
            if r["version"] == "master" and "master" in fresh_roles and r.get("totals_ns"):
                tot = sorted(r["totals_ns"])
                refs["p|%s|%s|%s" % (r["family"], r["param_n"], r["param_q"])] = round(tot[len(tot) // 2] / 1e6, 3)
        for r in d.get("results", []):
            role = r["version"]
            if role not in fresh_roles:
                continue
            commit = r.get("commit") or m.get("branch_commit" if role == "branch" else "master_commit") or "unknown"
            dirty = r.get("dirty", m.get("branch_dirty", False) if role == "branch" else False)
            vid = version_id(commit, dirty, stamp)
            v = versions.get(vid)
            if v is None:
                cdate, subject = commit_info(commit)
                default = (m.get("branch") if role == "branch" else m.get("master_ref", "master")) or role
                v = versions[vid] = {
                    "id": vid, "commit": commit, "dirty": bool(dirty),
                    "name": labels.get(commit[:12] + ("-dirty" if dirty else "")) or default,
                    "role": role, "commit_date": cdate, "subject": subject,
                    "run": stamp, "run_date": m.get("date"), "partial": bool(m.get("partial")),
                    "deprecated": deprecated.get(stamp),
                    "runs": [], "res": {}, "full": {}}
            if stamp not in v["runs"]:
                v["runs"].append(stamp)
            # (also the inputs that reference had no result for: they carry no mtx_from, the run's meta does)
            src = r.get("mtx_from") or (m.get("mtx_from") if r.get("mtx_skipped") or r.get("timeout") else None)
            if (cur_ref and r["mode"] == "intertwiners" and role == "branch" and src in deprecated
                    and src != cur_stamp):
                r = json.loads(json.dumps(r))
                apply_mtx_reference([r], cur_stamp, cur_ref)
            c = compact_result(r)
            k = c.pop("k").split("|")
            key = "%s|%s|%s|%s" % (k[0], k[2], k[3], k[4])
            c["run"] = stamp
            if r.get("timeout_in"):
                c["tin"] = r["timeout_in"]["code"]
            if r.get("not_run"):
                c["nr"] = 1
            if k[0] == "p" and key in refs and role == "branch":
                c["ref"] = refs[key]
            v["res"][key] = c
            v["full"][key] = dict(r, run_id=stamp)
    out = list(versions.values())
    out.sort(key=lambda v: (v["run"], v["role"] != "master", v["commit_date"] or ""))
    return out


def export_history(versions=None):
    """site/history.js: one entry per tested code version with compact results."""
    if versions is None:
        versions = collect_versions()
    out = []
    for v in versions:
        e = {k: v[k] for k in ("id", "commit", "dirty", "name", "role", "commit_date", "subject", "runs", "run", "run_date", "partial", "deprecated")}
        e["results"] = [dict(k=k, **c) for k, c in v["res"].items()]
        out.append(e)
    runs = []
    for name in sorted(os.listdir(RESULTS)):
        if name.startswith("run-") and name.endswith(".json"):
            try:
                m = json.load(open(os.path.join(RESULTS, name))).get("meta", {})
            except (OSError, ValueError):
                continue
            runs.append({"id": name[4:-5], "date": m.get("date"), "jobs": m.get("jobs"), "preset": m.get("preset"),
                         "machine": m.get("machine"), "partial": m.get("partial", False)})
    with open(os.path.join(SITE, "history.js"), "w") as f:
        f.write("// generated by run.py from results/run-*.json and results/labels.json, do not edit\n")
        f.write("window.BENCH_VERSIONS = ")
        json.dump(out, f, separators=(",", ":"))
        f.write(";\nwindow.BENCH_RUNS = ")
        json.dump(runs, f, separators=(",", ":"))
        f.write(";\n")


def result_key(r):
    return (r["mode"], r["version"], r["family"], str(r["param_n"]), str(r["param_q"]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--preset", choices=PRESETS, default="full")
    ap.add_argument("--suite", nargs="+", choices=["preserved", "intertwiners"],
                    default=["preserved", "intertwiners"])
    ap.add_argument("--only", nargs="+", help="only these families/cases (names as in the dashboard; \"named\" = the fixed groups)")
    ap.add_argument("--versions", nargs="+", choices=["branch", "master"], default=["branch", "master"],
                    help="which code to run. Without master, its results are taken from earlier runs of the same master commit")
    ap.add_argument("--n", nargs="+", type=int, help="only these n (instead of the preset's)")
    ap.add_argument("--q", nargs="+", type=int, help="only these q (instead of the preset's)")
    ap.add_argument("--ref", help="benchmark this git commit / branch / tag instead of the working tree "
                    "(for adding older versions to the comparison; does not change the main dashboard view)")
    ap.add_argument("--reps", type=int, help="repetitions per case (median is reported)")
    ap.add_argument("--timeout", type=int, help="seconds per case before it is killed")
    ap.add_argument("-j", "--jobs", type=int, default=2,
                    help="parallel GAP processes (more = faster, but noisier timings)")
    ap.add_argument("--gap", default=shutil.which("gapdev") or "gap")
    ap.add_argument("--master-ref", default="master")
    ap.add_argument("--merge", action="store_true",
                    help="merge into the dashboard data even for a full run (partial runs always merge)")
    ap.add_argument("--export-only", action="store_true",
                    help="only rebuild site/data.js and site/history.js from results/")
    ap.add_argument("--label", help="name of the tested version in the \"Compare versions\" tab "
                    "(stored in results/labels.json; default: branch name)")
    ap.add_argument("--mtx", choices=["auto", "reuse"], default="auto",
                    help="MatrixIntertwiners suite: the MeatAxe (GAP's code) is timed alone in master's job; "
                    "auto = in this run when master is run, else reused from the newest earlier "
                    "(not deprecated) run; reuse = never time it in this run")
    ap.add_argument("--deprecate", nargs="+", metavar=("STAMP", "REASON"),
                    help="mark a run (results/run-STAMP.json) as deprecated: kept and selectable, "
                    "never the default comparison; then rebuilds the site")
    args = ap.parse_args()

    os.makedirs(RESULTS, exist_ok=True)
    if args.deprecate:
        stamp = args.deprecate[0]
        if not os.path.exists(os.path.join(RESULTS, "run-%s.json" % stamp)):
            sys.exit("no results/run-%s.json" % stamp)
        deprecate(stamp, " ".join(args.deprecate[1:]))
        args.export_only = True
    latest = os.path.join(RESULTS, "latest.json")
    if args.export_only:
        export(json.load(open(latest)))
        print("wrote", os.path.join(SITE, "data.js"), "and history.js")
        return

    preset = dict(PRESETS[args.preset])
    if args.reps:
        preset["reps"] = args.reps
    if args.timeout:
        preset["timeout"] = args.timeout
        preset["timeout_int"] = args.timeout
    if args.n:
        preset["preserved_n"] = preset["intertwiner_n"] = args.n
    if args.q:
        preset["preserved_q"] = preset["intertwiner_q"] = args.q
    partial = bool(args.only or args.n or args.q or set(args.suite) != {"preserved", "intertwiners"}
                   or set(args.versions) != {"branch", "master"})

    master_commit = prepare_master(args.master_ref)
    pkgdirs = {"branch": PKG_PARENT, "master": MASTER_PARENT}
    if args.ref:
        branch_commit, pkgdirs["branch"] = prepare_ref(args.ref)
        dirty = False
        branch_name = args.ref
    else:
        branch_commit = sh(["git", "rev-parse", "HEAD"])
        dirty = sh(["git", "status", "--porcelain", "--", "lib", "init.g", "read.g"]) != ""
        branch_name = sh(["git", "rev-parse", "--abbrev-ref", "HEAD"])
    if args.label and "branch" in args.versions:
        set_label(branch_commit, dirty, args.label)
    meta = {
        "date": datetime.datetime.now().isoformat(timespec="seconds"),
        "branch": branch_name,
        "branch_commit": branch_commit,
        "branch_subject": sh(["git", "log", "-1", "--format=%s", branch_commit]),
        "branch_dirty": dirty,
        "label": args.label,
        "master_ref": args.master_ref,
        "master_commit": master_commit,
        "master_subject": sh(["git", "log", "-1", "--format=%s", master_commit]),
        "versions_run": args.versions,
        "partial": partial,
        "ref_run": bool(args.ref),
        "gap": gap_version(args.gap),
        "machine": machine_info(),
        "preset": args.preset,
        "reps": preset["reps"],
        "timeout_s": preset["timeout"],
        "timeout_int_s": preset["timeout_int"],
        "jobs": args.jobs,
        "grids": {k: v for k, v in preset.items() if k.endswith("_n") or k.endswith("_q")},
    }
    print("tested: %s (%s)%s; master %s; versions run: %s%s" % (
        branch_name, branch_commit[:7], " + uncommitted lib changes" if dirty else "", master_commit[:7],
        ", ".join(args.versions), " (partial run, merged into the dashboard)" if partial and not args.ref else ""))
    print("GAP %s, preset %s, %d reps, -j %d" % (meta["gap"], args.preset, preset["reps"], args.jobs))

    # The MeatAxe is never timed inside the branch's MatrixIntertwiners job (since 4 Dec 2026): master's
    # job times it alone, in this run (master run, not --mtx reuse) or in the newest earlier run.
    mtx_here = "master" in args.versions and args.mtx != "reuse"
    mtx_stamp, mtx_ref = None, {}
    if "intertwiners" in args.suite and "branch" in args.versions and not mtx_here:
        mtx_stamp, mtx_ref = mtx_reference()
        if mtx_ref:
            print("MeatAxe: not run, results reused from run %s (same inputs)" % mtx_stamp)
            meta["mtx_from"] = mtx_stamp
        else:
            sys.exit("no earlier run has MeatAxe results: run master too (./run.py --versions master)")
    elif "intertwiners" in args.suite and mtx_here:
        print("MeatAxe: timed alone in master's job (the baseline for MatrixIntertwiners)")
    jobs = build_jobs(args, preset)
    t0 = time.time()
    log = open(os.path.join(RESULTS, "run.log"), "w")
    runner = Runner(args.gap, preset["reps"],
                    {"preserved": preset["timeout"], "intertwiners": preset["timeout_int"]}, log, pkgdirs,
                    skip_mtx=True)
    results = []
    with ThreadPoolExecutor(max_workers=args.jobs) as ex:
        for res in ex.map(lambda j: runner.run_chunk(*j), jobs):
            results.extend(res)
    meta["duration_s"] = round(time.time() - t0)
    stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    if mtx_here and "branch" in args.versions:
        mtx_stamp, mtx_ref = stamp, mtx_reference_of(results)
    if mtx_ref:
        filled, missing = apply_mtx_reference(results, mtx_stamp, mtx_ref)
        print("MeatAxe results from run %s: %d cases%s" % (mtx_stamp, filled,
              ", %d without MeatAxe results there (no comparison)" % missing if missing else ""))
    for r in results:  # which code produced the record
        r["commit"] = branch_commit if r["version"] == "branch" else master_commit
        r["dirty"] = dirty if r["version"] == "branch" else False

    # the run file holds only what was measured in this run: it is the history
    with open(os.path.join(RESULTS, "run-%s.json" % stamp), "w") as f:
        json.dump({"meta": meta, "results": results}, f, indent=1)

    if args.ref:
        export(json.load(open(latest)) if os.path.exists(latest) else {"meta": meta, "results": results})
        print("done in %d s; %d results (version %s added to the history only)" % (
            meta["duration_s"], len(results), branch_commit[:7]))
        return

    # the dashboard view (latest.json): merge partial runs into the previous data
    data_results = results
    if (partial or args.merge) and os.path.exists(latest):
        old = json.load(open(latest))
        new_keys = {result_key(r) for r in results}
        data_results = [r for r in old["results"] if result_key(r) not in new_keys] + results
        meta = {**old["meta"], **meta, "merged": True}
    if "master" not in args.versions and not any(r["version"] == "master" for r in data_results):
        print("note: no master results yet; run once with master to fill the PreservedForms comparison")
    data = {"meta": meta, "results": data_results}
    with open(latest, "w") as f:
        json.dump(data, f, indent=1)
    export(data)
    print("done in %d s; %d results; open %s" % (meta["duration_s"], len(results),
                                                  os.path.join(SITE, "index.html")))


if __name__ == "__main__":
    main()
