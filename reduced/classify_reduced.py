"""Replay the short-leg-two induction using analytic sign decisions.

Run with short_two.zip at the outer root. Supplying a middle-leg argument
rebuilds the triangle through that leg and checks just the specified row.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import json
import subprocess
import sys


def replay(archive, selected=None):
    helper = Path(__file__).with_name("sign_decision.js")
    with ZipFile(archive) as z, TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root/helper.name).write_bytes(helper.read_bytes())
        name = "spider_all_sign.js"
        (root/name).write_bytes(z.read(name))
        for name in ("spider_all_triangle.js","spider_all_row.js"):
            original = z.read(name)
            assert original.count(b'require("./spider_all_sign.js")') == 1
            (root/name).write_bytes(original.replace(b'require("./spider_all_sign.js")',
                                                    b'require("./sign_decision.js")'))
        rows = json.loads(z.read("classification.json"))["positive_by_b"]
        if selected is not None:
            rows = [row for row in rows if row["b"]==selected]
            if not rows:
                raise ValueError("Choose a listed middle leg")
        def node(script,*args):
            subprocess.run(["node","--max-old-space-size=4096",script,*map(str,args)],
                           cwd=root,check=True)
        largest_b = max(row["b"] for row in rows)
        node("spider_all_triangle.js",largest_b,root)
        assert json.loads((root/"triangle.json").read_bytes()) == json.loads(
            z.read("records/triangle.json"))[:largest_b]
        for row in rows:
            b = row["b"]
            seed = f"seed{b}.json"
            assert (root/seed).read_bytes() == z.read("seeds/"+seed)
            node("spider_all_row.js",b,max(row["a"]),root)
            name = f"row{b}.json"
            got = json.loads((root/name).read_bytes())
            old = json.loads(z.read("records/"+name))
            assert got["positive"] == row["a"] and not got["badMarkers"]
            for key in ("through","witness"):
                assert got[key] == old[key]
            for g, o in zip(got["rows"],old["rows"],strict=True):
                for v,w in zip(g,o,strict=True):
                    assert all(v[k] == w[k] for k in ("tested","marked","negative"))
    print("Reduced induction verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    replay(Path(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else None)
