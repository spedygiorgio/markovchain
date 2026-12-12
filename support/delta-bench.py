"""Run from repo root after installing the branch. Python 3 and POSIX wait4."""
import csv
import math
import os
import subprocess
import sys

out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(["scope", "model", "shape", "states", "parameters", "method",
              "median_ms", "peak_rss_MiB"])
for scope, sizes in [("kernel", [8, 20, 40]), ("full", [8, 16, 24])]:
    for model in ["dtmc", "ctmc"]:
        for shape in ["dense", "sparse"]:
            for n in sizes:
                for method in ["dense", "structured"]:
                    cmd = ["Rscript", "--vanilla", "support/delta-bench.R",
                           scope, model, shape, str(n), method]
                    with subprocess.Popen(cmd + ["memory"], stdout=subprocess.PIPE,
                                          text=True) as proc:
                        result = proc.stdout.read().split()
                        _, status, usage = os.wait4(proc.pid, 0)
                        proc.returncode = os.waitstatus_to_exitcode(status)
                        if proc.returncode or len(result) != 17:
                            raise RuntimeError(cmd)
                    p, *values = result
                    timing = subprocess.check_output(cmd + ["time"], text=True).split()
                    ms = timing[1]
                    if method == "dense":
                        reference = list(map(float, values))
                    elif not all(math.isclose(x, float(y), rel_tol=1e-9, abs_tol=1e-12)
                                 for x, y in zip(reference, values)):
                        raise ValueError(cmd)
                    rss = usage.ru_maxrss / (1048576 if sys.platform == "darwin" else 1024)
                    out.writerow([scope, model, shape, n, p, method, ms, round(rss, 2)])
                    sys.stdout.flush()
