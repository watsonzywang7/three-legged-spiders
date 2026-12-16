"""Export a small residual list of coefficient witnesses after the analytic tests."""
from collections import Counter
from functools import lru_cache
from pathlib import Path
import json
import sys

from analytic import survivors, single_exception, likely_rank
from coefficients import path_table, cut_sums


def run(witness_path, output_path):
    counts = Counter()
    heights = Counter()
    output = []
    final = []
    rows_used = 0
    for line in witness_path.read_text().splitlines():
        n, records = json.loads(line)
        initial, after, live = survivors(n)
        counts["initial"] += initial
        counts["fixed rank"] += initial-after
        counts["rectangle"] += after-len(live)
        before_single = len(live)
        live = single_exception(n,live)
        counts["single exception"] += before_single-len(live)
        before_likely = len(live)
        live = likely_rank(n,live)
        counts["likely rank"] += before_likely-len(live)
        counts["residual"] += len(live)
        heights.update(c for a,b,c in live)
        chosen = []
        for r,i,s,j in records:
            if not live:
                break
            table = path_table(r,s,i,j)
            h, tau = cut_sums(n,r,i,s,j,table)
            keep = [g for g in live if sum(h[x] for x in g) >= tau]
            if len(keep) < len(live):
                chosen.append((r,i,s,j))
                live = keep
        final.extend(live)
        rows_used += len(chosen)
        output.append((n,chosen))
    assert final == [(8,5,3),(14,9,5),(590,576,3)]
    with output_path.open("w",encoding="ascii") as out:
        for row in output:
            out.write(json.dumps(row,separators=(",",":"))+"\n")
    print(counts, sorted(heights.items()), rows_used, final)


if __name__ == "__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]))
