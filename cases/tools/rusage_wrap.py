#!/usr/bin/env python3
"""Run a command and record its resource usage, one line per MPI rank.

    mpirun -np 20 python3 rusage_wrap.py OUTDIR ./codigo

Each rank runs the command as a child process and, when it exits, writes
OUTDIR/rusage.<rank> with the child's user and system CPU time, minor and
major page faults, and peak resident memory. ``rusage_wrap.py --sum OUTDIR``
adds up those files and prints one summary line.

Minor page faults times the page size close to the peak memory means the
memory was touched once; many more faults than that means memory is returned
to the system and faulted in again (for example arrays allocated and freed in
every call).
"""
import json
import os
import resource
import subprocess
import sys

PAGE_KB = os.sysconf("SC_PAGE_SIZE") // 1024


def rank():
    for v in ("PMI_RANK", "OMPI_COMM_WORLD_RANK", "PMIX_RANK", "SLURM_PROCID"):
        if v in os.environ:
            return int(os.environ[v])
    return 0


def summary(outdir):
    rows = []
    for f in sorted(os.listdir(outdir)):
        if f.startswith("rusage."):
            with open(os.path.join(outdir, f)) as fh:
                rows.append(json.load(fh))
    if not rows:
        return "no rusage.* files in " + outdir
    bad = [r["rc"] for r in rows if r.get("rc", 0) != 0]
    if bad:
        return f"FAILED: {len(bad)} of {len(rows)} ranks exited with code {bad[0]} (see run_1.out)"
    tot = {k: sum(r[k] for r in rows) for k in ("user", "sys", "minflt", "majflt", "maxrss_kb")}
    touched_gb = tot["minflt"] * PAGE_KB / 1024**2
    rss_gb = tot["maxrss_kb"] / 1024**2
    return (f"{len(rows)} ranks: user {tot['user']:.1f} s, sys {tot['sys']:.1f} s "
            f"({100*tot['sys']/max(tot['user']+tot['sys'],1e-9):.1f} %), "
            f"minor faults {tot['minflt']} ({touched_gb:.2f} GB faulted in), "
            f"peak memory {rss_gb:.2f} GB, ratio {touched_gb/max(rss_gb,1e-9):.2f}")


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--sum":
        print(summary(sys.argv[2]))
        return 0
    if len(sys.argv) < 3:
        print(__doc__)
        return 2
    outdir, cmd = sys.argv[1], sys.argv[2:]
    # close_fds=False: Intel MPI passes the launcher connection to each rank as
    # an inherited file descriptor (PMI_FD); closing it makes MPI_Init fail
    rc = subprocess.call(cmd, close_fds=False)
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, f"rusage.{rank():05d}"), "w") as fh:
        json.dump({"user": r.ru_utime, "sys": r.ru_stime, "minflt": r.ru_minflt,
                   "majflt": r.ru_majflt, "maxrss_kb": r.ru_maxrss, "rc": rc}, fh)
    return rc


if __name__ == "__main__":
    sys.exit(main())
