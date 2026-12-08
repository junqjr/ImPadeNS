"""Read timings from an ImPadeNS solver log (stdout of rank 0)."""
import re

NUM = r"([-+0-9.eEdD]+)"


def parse_log(path, skip):
    it, tot, wall = [], [], None
    cur = None
    with open(path, errors="replace") as f:
        for line in f:
            m = re.search(r"Iteration =\s*(\d+)", line)
            if m:
                cur = int(m.group(1))
                continue
            m = re.search(r"Total sim\. time =\s*" + NUM, line)
            if m and cur is not None:
                it.append(cur)
                tot.append(float(m.group(1).replace("D", "e").replace("d", "e")))
                continue
            m = re.search(r"Total wall time for this simulation was\s*" + NUM, line)
            if m:
                wall = float(m.group(1))
    if len(it) <= skip + 1:
        return None, len(it), wall
    # tot[k] is the clock before step it[k]: steps it[skip] .. it[-1]-1 lie between
    per_step = (tot[-1] - tot[skip]) / (it[-1] - it[skip])
    return per_step, len(it), wall
