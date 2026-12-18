#!/usr/bin/env python3
"""Compare the CPU and GPU members of bit-for-bit test pairs (HOMME_BFB_TESTING).

A pair is a GPU test whose testmods end in "_bfb_1n" and the CPU test with the
same name except "_gpu_acc" removed and "_bfb_1n" -> "_bfb_cpu", e.g.
  SMS_Ln9...derecho_nvhpc.cam-outfrq9s_thetal_kokkos_gpu_acc_gfrres_bfb_1n.<id>
  SMS_Ln9...derecho_nvhpc.cam-outfrq9s_thetal_kokkos_gfrres_bfb_cpu.<id>
Every CAM history file of the GPU run is compared with the same-named file of the
CPU run with cprnc, and the BFBHASH lines of the two atm logs (exact fingerprints of
the state, the tendencies and, in shadow-check runs, the device remap output, at
every coupling step) are compared in order; the pair passes only if all history
files are IDENTICAL and all hashes match.  The first differing hash line names the
step and the fields where the runs first part.  The verdict is
written to the GPU test's TestStatus (replacing any earlier verdict) as "<PASS|FAIL> <test> COMPARE_cpu_gpu"
and printed.  Reads the runs; builds and submits nothing.

Usage: bfb_cpu_gpu_compare.py --test-root /glade/derecho/scratch/$USER --test-id bfb1
"""
import argparse, glob, gzip, os, re, subprocess, sys


def case_dirs(root, test_id):
    dirs = glob.glob(os.path.join(root, "*." + test_id))
    return sorted(d for d in dirs if os.path.isdir(d))


def partner_of(gpu_dir, test_id):
    base = os.path.basename(gpu_dir)
    stem = base[: -(len(test_id) + 1)]
    cpu_stem = stem.replace("_gpu_acc", "").replace("_bfb_1n", "_bfb_cpu")
    return os.path.join(os.path.dirname(gpu_dir), cpu_stem + "." + test_id)


def cprnc_path(case_dir):
    out = subprocess.run(["./xmlquery", "--value", "CCSM_CPRNC"], cwd=case_dir,
                         capture_output=True, text=True)
    return out.stdout.strip()


def histories(case_dir):
    files = glob.glob(os.path.join(case_dir, "run", "*.cam.h*.nc"))
    casename = os.path.basename(case_dir)
    # key by the part after the case name (".cam.h0i.0001-01-01-16200.nc")
    return {os.path.basename(f)[len(casename):]: f for f in files}


def bfb_hashes(case_dir):
    """BFBHASH lines (HOMME_BFB_TESTING builds) from the run's atm log, in order."""
    # Only the newest atm log: a rerun case keeps the logs of earlier runs.
    logs = glob.glob(os.path.join(case_dir, "run", "atm.log.*"))
    if not logs:
        return []
    f = max(logs, key=os.path.getmtime)
    opener = gzip.open if f.endswith(".gz") else open
    with opener(f, "rt") as fd:
        return [l.split(None, 1)[1].strip() for l in fd if l.startswith("BFBHASH ")]


def first_hash_mismatch(hg, hc):
    """(n_compared, description of the first differing line or None)."""
    n = min(len(hg), len(hc))
    for a, b in zip(hg, hc):
        if a != b:
            fa = dict(t.split("=") for t in a.split()[2:])
            fb = dict(t.split("=") for t in b.split()[2:])
            diff = [k for k in fa if fa.get(k) != fb.get(k)]
            return n, "{} call {}: {}".format(a.split()[0], a.split()[1], ",".join(diff) or "layout")
    if len(hg) != len(hc):
        return n, "different number of BFBHASH lines ({} vs {})".format(len(hg), len(hc))
    return n, None


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--test-root", required=True)
    p.add_argument("--test-id", required=True)
    a = p.parse_args()
    pairs = [(g, partner_of(g, a.test_id)) for g in case_dirs(a.test_root, a.test_id)
             if "_bfb_1n." in os.path.basename(g)]
    if not pairs:
        sys.exit("no *_bfb_1n.{} GPU tests under {}".format(a.test_id, a.test_root))
    ok_all = True
    for gpu, cpu in pairs:
        name = os.path.basename(gpu)[: -(len(a.test_id) + 1)]
        if not os.path.isdir(cpu):
            print("FAIL {} COMPARE_cpu_gpu (no CPU partner {})".format(name, os.path.basename(cpu)))
            ok_all = False
            continue
        hg, hc = histories(gpu), histories(cpu)
        common = sorted(set(hg) & set(hc))
        verdict, notes = "PASS", []
        if not common:
            verdict, notes = "FAIL", ["no matching history files"]
        cprnc = cprnc_path(gpu)
        for key in common:
            out = subprocess.run([cprnc, hg[key], hc[key]], capture_output=True, text=True).stdout
            m = re.search(r"diff_test: the two files seem to be (\w+)", out)
            res = m.group(1) if m else "UNKNOWN"
            notes.append("{} {}".format(key.lstrip("."), res))
            if res != "IDENTICAL":
                verdict = "FAIL"
        for key in sorted(set(hg) ^ set(hc)):
            notes.append("{} only in one run".format(key.lstrip(".")))
        bg, bc = bfb_hashes(gpu), bfb_hashes(cpu)
        if bg or bc:
            n, first = first_hash_mismatch(bg, bc)
            if first:
                verdict = "FAIL"
                notes.append("hashes: first difference at " + first)
            else:
                notes.append("hashes: {} BFBHASH lines identical".format(n))
        line = "{} {} COMPARE_cpu_gpu".format(verdict, name)
        print(line + "   (" + "; ".join(notes) + ")")
        # One COMPARE_cpu_gpu line per test: replace an earlier verdict (CIME rejects
        # duplicate phases in TestStatus).
        ts = os.path.join(gpu, "TestStatus")
        kept = []
        if os.path.isfile(ts):
            with open(ts) as fd:
                kept = [l for l in fd if " COMPARE_cpu_gpu" not in l]
        with open(ts, "w") as fd:
            fd.writelines(kept + [line + "\n"])
        ok_all = ok_all and verdict == "PASS"
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()
