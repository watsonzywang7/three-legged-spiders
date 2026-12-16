"""Verify the reduced negative coefficient certificate and two control examples."""
from collections import Counter
from pathlib import Path
import json

from analytic import survivors, single_exception, likely_rank
from coefficients import check_positive, cut_sums, path_table, require


def main():
    totals = Counter()
    final = []
    largest_residual_leg = 0
    records = Path(__file__).with_name("residual.jsonl").read_text().splitlines()
    require(len(records) == 1161, "order count")
    for expected, line in enumerate(records,10):
        n, witnesses = json.loads(line)
        require(n == expected, ("order",expected,n))
        total, after, live = survivors(n)
        totals["fixed rank"] += total-after
        totals["rectangle"] += after-len(live)
        before = len(live)
        live = single_exception(n,live)
        totals["single exception"] += before-len(live)
        before = len(live)
        live = likely_rank(n,live)
        totals["likely rank"] += before-len(live)
        totals["residual"] += len(live)
        largest_residual_leg = max(largest_residual_leg,max((c for a,b,c in live),default=0))
        for r,i,s,j in witnesses:
            require(r != s and min(r,s,i) >= 1 and j>=0 and r*i+s*j==n, "partition")
            values, cut = cut_sums(n,r,i,s,j,path_table(r,s,i,j))
            remaining = [g for g in live if sum(values[x] for x in g) >= cut]
            require(len(remaining) < len(live), ("redundant witness",n))
            live = remaining
        totals["records"] += len(witnesses)
        final.extend(live)
    require(final == [(8,5,3),(14,9,5),(590,576,3)],final)
    require(largest_residual_leg == 9,largest_residual_leg)
    require(totals == {"fixed rank":2580533,"rectangle":3191,"single exception":32190,
                       "likely rank":12524,"residual":23560,"records":6422},dict(totals))
    print(dict(totals),final)
    for g in final[:2]:
        print(g, check_positive(*g))


if __name__ == "__main__":
    main()
