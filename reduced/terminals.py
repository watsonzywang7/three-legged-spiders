"""Count terminal signs certified by the singleton-cut and majority lemmas."""
from pathlib import Path
from collections import Counter
import json
from zipfile import ZipFile
from literal_paths import coefficient


def reason(inventory, units, b):
    length = sum(count for _,count in inventory)
    if length < 2:
        return "one label"
    twos = sum(count for size,count in inventory if size==2)
    if (units==0 and 2*twos>=length+1) or (units==1 and 3*twos>=2*length):
        return "twos"
    smallest, copies = inventory[0]
    second = smallest if copies >= 2 else inventory[1][0]
    floor = b+1-units
    if smallest+second <= b+2:
        small = sum(v*k for v,k in inventory if v < floor)
        large = next((v for v,k in inventory if v>=floor), None)
        if small >= floor or (large is not None and smallest+large<=b+2):
            return None
    hits = sum(k for v,k in inventory if b+1<=v<=b+2)
    if hits == 0 or (hits < length and length <= b+units):
        return "singleton cuts"
    return None


def additional(inventory, units, b):
    L = sum(k for v,k in inventory)
    low, copies = inventory[0]
    second = low if copies >= 2 else inventory[1][0]
    cut = b+2
    target = (1 << (cut-1)) | (1 << cut)
    mask = (1 << (cut+1))-1
    without = 1
    for i,(v, count) in enumerate(inventory):
        if v>cut:
            break
        left = count-int(i==0)
        step = 1
        while left:
            take = min(left,step)
            if take*v<=cut:
                without |= (without << (take*v)) & mask
            left -= take
            step *= 2
    support = without | ((without << low) & mask)
    twos = copies if low==2 else 0
    if units:
        if 2*twos>=L or not support & (1 << (cut-1)):
            return "central cut"
        return None
    if not support & target:
        return "absent support"
    t = sum(k for v,k in inventory if cut-1<=v<=cut)
    if low < cut-1 and not ((target >> low) & without):
        if (L-1)*L*L <= (2*(L-1)-t)*(second*L-second+2):
            return "deleted minimum"
    eligible = sum(k for v,k in inventory if v<=cut and (target>>v) & support)
    pairs = t*(L-1)+(eligible-t)*(eligible-1)
    if low*(L+1)*pairs <= (low-1)*(L-1)*L*(L+1+2*twos):
        return "first two labels"
    return None


def count(archive):
    tally = Counter()
    with ZipFile(archive) as z:
        rows = json.loads(z.read("classification.json"))["positive_by_b"]
        for row in rows:
            b = row["b"]
            for a in row["a"]:
                data = json.loads(z.read(f"cases/b{b}/a{a}.json"))
                for u, entries in enumerate(data["individual"]):
                    for parts,_,_ in entries:
                        why = reason(parts,u,b) or additional(parts,u,b)
                        assert sum(v*k for v,k in parts)+u == a+b+3
                        if not why:
                            inventory = tuple(map(tuple,parts))
                            first = coefficient(inventory,u,b)
                            assert first >= 0
                            if parts[-1][0] == b+3:
                                assert parts[-1][1] == 1
                                assert coefficient(inventory[:-1]+((b+4,1),),u,b) >= first
                        if why and parts[-1][0]==b+3:
                            # For all marked values p >= b+3 the same inequalities
                            # hold and its membership in the target sets stays fixed.
                            tally["marked closed"] += 1
                        tally[why or "residual"] += 1
    assert sum(v for k,v in tally.items() if k!="marked closed") == 368336
    assert tally["residual"] == 26180 and tally["marked closed"] == 500
    print(dict(tally))


if __name__ == "__main__":
    import sys
    count(Path(sys.argv[1]))
