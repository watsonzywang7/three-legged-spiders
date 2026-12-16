"""Cross-check the manuscript's cell counts directly against the nested receipts."""
from collections import Counter
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile


def root_count(units, minimum):
    mass = 1170 - units
    return sum((mass - minimum*a)//(minimum+1) + (mass == minimum*a)
               for a in range(1, mass//minimum + 1))


def verify(archive, manuscript):
    def read(stem):
        return json.loads(archive.read(f"outputs/S590_{stem}.json"))

    groups = [(1, 3, 3, 34), (1, 4, 4, 10), (1, 5, 5, 40), (1, 6, 6, 18),
              (1, 7, 16, 32), (0, 6, 6, 32), (0, 7, 7, 31), (0, 8, 16, 32)]
    for units, first, last, stop in groups:
        initial = visited = 0
        for minimum in range(first, last + 1):
            maximum = (1170 - units)//minimum
            record = read(f"prefix_recheck_{units}_{minimum}_{stop}_{maximum}")
            assert not record["gaps"] and record["minimum"] >= 0
            levels = record["levels"]
            assert levels[str(minimum+1)][0] == root_count(units, minimum)
            initial += levels[str(minimum+1)][0]
            visited += sum(tested for tested, passed in levels.values())
            assert all(0 <= passed <= tested for tested, passed in levels.values())
            if (units, minimum) == (1, 3):
                assert [levels[str(i)][0] for i in (4, 5, 6)] == [56648, 131540, 36450]
                assert sum(v[0] for m, v in levels.items() if int(m) >= 7) == 17427
        label = str(first) if first == last else f"{first}--{last}"
        row = f"{units}&{label}&{initial:,}&{visited:,}" + r"\\"
        assert manuscript.count(row) == 1, row
        print(row)

    final = read("harmonic_split_2_1_1_12_19")
    level = final["levels"]["19"]
    assert (level["tested"], level["passed"], level["exact"]) == (48, 32, 8)
    assert level["tested"] - level["passed"] - level["exact"] == len(final["gaps"]) == 8
    colors = read("harmonic_split_2_1_1_12_19_colors_8")
    assert colors["roots"] == 8 and colors["byMod"] == {"3": 6, "7": 2}
    assert not colors["gaps"] and not colors["negative"]

    counts = Counter()
    for name in archive.namelist():
        if name.startswith("outputs/S590_color_residual_5_8_"):
            record = json.loads(archive.read(name))
            assert not record["gaps"]
            counts.update({q: v[2] for q, v in record["byMod"].items()})
    assert counts == {"2": 479, "3": 457, "5": 1652, "7": 147}
    assert max(d for shard in range(3) for _, d, *_ in
               read(f"range_5_8_36_3_{shard}")["gaps"]) == 6
    totals = [sum(root_count(u, l) for l in range(2, 17)) for u in (0, 1)]
    assert totals == [299704, 299188]
    print("Verified the two root totals, eight table rows and refinement counts.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    root = Path(__file__).resolve().parents[1]
    with ZipFile(root/"long_legs.zip") as outer:
        with ZipFile(BytesIO(outer.read("positive.zip"))) as archive:
            verify(archive, (root/"spiders.tex").read_text(encoding="ascii"))
