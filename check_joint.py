"""Check the deductions that combine the two classification theorems.

The short-leg input is the complete row list certified by audit_lists.py.
The three longer-leg inputs are the outputs of the exclusion and positivity
proofs in long_legs.zip. See the manuscript for their independent verification.
"""
from pathlib import Path
from zipfile import ZipFile
import json


def order(triple):
    return sum(triple) + 1


def main():
    with ZipFile(Path(__file__).with_name("short_two.zip")) as archive:
        rows = json.loads(archive.read("classification.json"))["positive_by_b"]
    short = {(a, row["b"], 2) for row in rows for a in row["a"]}
    assert len(short) == sum(len(row["a"]) for row in rows) == 6053
    assert sum(b % 3 == 0 for a, b, c in short) == 6050
    max_order = 5511
    assert {g for g in short if order(g) == max_order} == {(5403, 105, 2)}
    assert max(map(order, short)) == max_order
    tom_short = {(5,3,2), (6,4,2), (8,6,2), (9,7,2), (12,4,2)}
    wang = {(8,5,3), (14,9,5)}
    exceptions = short - tom_short
    assert tom_short <= short and len(exceptions) == 6048
    assert min(map(order, exceptions)) == 217
    assert {g for g in exceptions if order(g) == 217} == {(193,21,2)}
    through = {g for g in short if order(g) <= 1170}
    assert len(through) == 1606
    through |= wang | {(590,576,3)}
    assert len(through) == 1609
    assert {g for g in through if order(g) == 1170} == {(1086,81,2), (590,576,3)}
    print("6053 two-edge positives, 6048 outside Tom's list, first at order 217.")
    print("1609 positives through order 1170 with shortest leg at least two.")
    print("Order 1170:", sorted(g for g in through if order(g) == 1170))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main()
