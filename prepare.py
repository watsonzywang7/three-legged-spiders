"""Restore the short-leg archive and check both certificate digests."""
from hashlib import sha256
from pathlib import Path
from tempfile import NamedTemporaryFile
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parent
SHORT = "c992dca2aaa7b9bf61a0be9701f0268e022fc6abfb7d736dbc2bcce22d676d4e"
LONG = "c7244fbed11df352bb3ec4a210e8cd021650879f5ef9bb7e4238414f0e280d8b"


def check(path, expected):
    digest = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    if digest.hexdigest() != expected:
        raise SystemExit(f"Checksum mismatch for {path.name}. Check your download.")
    with ZipFile(path) as archive:
        bad = archive.testzip()
        if bad:
            raise SystemExit(f"Invalid member {bad} in {path.name}.")


def main():
    check(ROOT / "long_legs.zip", LONG)
    dest = ROOT / "short_two.zip"
    if dest.exists():
        check(dest, SHORT)
    else:
        with NamedTemporaryFile(dir=ROOT, suffix=".tmp", delete=False) as tmp:
            temp = Path(tmp.name)
        try:
            with temp.open("wb") as out:
                for i in range(1, 9):
                    name = f"short_two.zip.{i:03d}"
                    part = ROOT / name
                    if not part.is_file():
                        part = ROOT / "data" / name
                    if not part.is_file():
                        raise SystemExit(f"Missing {name}. Download all eight parts.")
                    out.write(part.read_bytes())
            check(temp, SHORT)
            temp.rename(dest)
        finally:
            temp.unlink(missing_ok=True)
    print("Verified short_two.zip and long_legs.zip. Ready for the manuscript checks.")


if __name__ == "__main__":
    main()
