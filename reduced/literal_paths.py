"""Verify every terminal sign using literal path products at actual part sizes.

The coefficient C(p) with a sole large part p is affine in p. Consequently
C(M) and C(M+1)-C(M) certify all p>=M without a formal head parameter.
Run in the extracted supplement, or pass its path as the first argument.
"""
from functools import lru_cache
from math import comb
from pathlib import Path
import json
import sys


@lru_cache(maxsize=120000)
def base(parts):
    length, answer = 0, 1
    for size, count in parts:
        length += count
        answer *= comb(length, count) * (size-1)**count
    return answer


@lru_cache(maxsize=120000)
def path(parts, units):
    if units == 1:
        return base(parts)
    # Take one distinguished first part out of the word, keeping its
    # size as its head weight. Empty paths contribute one.
    if not parts:
        return 1
    total = 0
    for j, (size,count) in enumerate(parts):
        shortened = ((size,count-1),) if count > 1 else ()
        total += size * base(parts[:j] + shortened + parts[j+1:])
    return total


def cut_product(parts, target, left_units, right_units):
    left, right = [], []

    def visit(j, remaining):
        if j < 0:
            if remaining:
                return 0
            return path(tuple(reversed(left)),left_units)*path(tuple(reversed(right)),right_units)
        size, count = parts[j]
        if j == 0:
            quotient, residue = divmod(remaining,size)
            if residue or quotient > count:
                return 0
            choices = (quotient,)
        else:
            choices = range(min(count, remaining//size)+1)
        payment = 0
        for take in choices:
            if take:
                left.append((size,take))
            if take < count:
                right.append((size,count-take))
            payment += visit(j-1,remaining-size*take)
            if take < count:
                right.pop()
            if take:
                left.pop()
        return payment

    return visit(len(parts)-1,target)


def coefficient(parts, units, b):
    total = path(parts,units)
    if units:
        total += path(parts,0)
    if parts[0][0] == 2:
        count = parts[0][1]
        rest = (((2,count-1),) if count>1 else ()) + parts[1:]
        total += 2*path(rest,units)
    for cut in (b+1,b+2):
        for placed in range(units+1):
            total -= cut_product(parts,cut-placed,placed,units-placed)
    return total


def main(root):
    rows = json.loads((root/"classification.json").read_text())["positive_by_b"]
    graphs = terminals = marked = 0
    for row in rows:
        b = row["b"]
        for a in row["a"]:
            obj = json.loads((root/"cases"/f"b{b}"/f"a{a}.json").read_text())
            assert (a,b,a+b+3) == (obj["a"],obj["b"],obj["n"])
            graphs += 1
            for units, layer in enumerate(obj["individual"]):
                for inventory, _, _ in layer:
                    parts = tuple((v,m) for v,m in inventory)
                    assert sum(v*m for v,m in parts)+units == a+b+3
                    literal = coefficient(parts,units,b)
                    assert literal >= 0, (a,b,parts,units)
                    if parts[-1][0] == b+3:
                        assert parts[-1][1] == 1
                        next_parts = parts[:-1] + ((b+4,1),)
                        assert coefficient(next_parts,units,b) >= literal, (a,b,parts,units)
                        marked += 1
                    terminals += 1
        print("Verified literal path products through b =",b,flush=True)
    print(json.dumps(dict(graphs=graphs,terminal_inventories=terminals,marked=marked)))


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path("."))
