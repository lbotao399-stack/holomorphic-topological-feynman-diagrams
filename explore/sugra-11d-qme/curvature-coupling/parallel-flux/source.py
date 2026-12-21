"""Read exact operator coefficients from the pinned author files."""
from collections import Counter
from contextlib import contextmanager
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

BASE = "https://raw.githubusercontent.com/fridrikfreyr/M-theory-eight-derivatives/"
REV = "de978e9bd37ac195f82256b7155ab03d0863df9f"
HASHES = {k: v for v, k in (line.split() for line in
          Path(__file__).with_name("source.sha256").read_text().splitlines())}


def number(value):
    return Fraction(value.replace("//", "/"))


def records(path):
    for line in path.read_text().splitlines():
        if fields := line.split("#")[0].split():
            yield fields


@contextmanager
def action(directory=None):
    with TemporaryDirectory() as tmp:
        folder = Path(directory or tmp)
        for name, checksum in HASHES.items():
            path = folder / name
            if directory is None:
                with urlopen(BASE + REV + "/action/" + name, timeout=45) as response:
                    path.write_bytes(response.read())
            if sha256(path.read_bytes()).hexdigest() != checksum:
                raise ValueError(f"{path}: unexpected SHA-256")
        weights = {k: number(v) for k, v in records(folder / "weights.txt")}
        operators = {}
        for name in sorted(HASHES.keys() - {"weights.txt"}):
            key = name[:-4]
            rows = []
            for value, *tensors in records(folder / name):
                word = tuple(tuple(t.split(":")) for t in tensors)
                assert set(Counter("".join(w for _, w in word)).values()) == {2}
                assert all(len(w) == {"G": 4, "R": 4, "E": 11, "C": 3}[t]
                           for t, w in word)
                rows.append((weights[key] * number(value), word))
            operators[key] = rows
        yield operators
