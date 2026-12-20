"""Read only the published KernelRepo product tables, pinned by object name."""

import argparse
from hashlib import sha1
from pathlib import Path

COMMIT = "ec86fe6e1cfb36a16fee973d70d6692fa3ca9068"
LIMITS = (6, 4, 3, 2, 1, 0, 0)
TREES = (
    "639e6888579b4b001b7f50e253436da13bd86322",
    "07fa913ca7ebd26a73e5c85b6155cfa355f2196d",
    "0645aeabd93c6569f10d12768ea96f5870ce49f5",
    "1c8322ca724d265ea43ec73baf58f7b1b62f4402",
    "a1dc1b9c7489da1be56904c3e6524fd17dab5e2a",
    "9eea93d211dac1bd600a49604ef11c88b4fa8b7f",
    "32cf428b73cf502da50470ab1feb8cf4a51f704b",
)
MOMENTS = (
    "5d7da66db5631143067a6441902a8fd6f7dad0c3",
    "4b6483e8ff752df61c6b9f793b5c69915c821ebe",
    "48c22128292912fd90f84f0fd0aa5dcc3606ac59",
    "11fab9cb7773422173072b8dd0bbd182f255502e",
    "bcaf24941aa3769ad8ca82b5a4d538e18c84c7a1",
    "19172e13bc9f5678eed7827c9811400247e89ce7",
    "6005df47b9c786cda8437c755303999d2d0612e5",
)


def args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "tables", type=Path, help="KernelRepo product_kernels/tables at " + COMMIT
    )
    parser.add_argument("loops", type=int, nargs="*", help="subset of 1..7")
    arg = parser.parse_args()
    if any(n not in range(1, 8) for n in arg.loops):
        parser.error("loops must lie in 1..7")
    return arg.tables, arg.loops or range(1, 8)


def path(folder, n, tree):
    name = f"tree_charts_m{n}.json" if tree else f"product_kernels_n{n}.json.gz"
    expected = (TREES if tree else MOMENTS)[n - 1]
    target = folder / name
    digest = sha1(f"blob {target.stat().st_size}\0".encode(), usedforsecurity=False)
    with target.open("rb") as f:
        while chunk := f.read(1 << 17):
            digest.update(chunk)
    assert digest.hexdigest() == expected, name
    return target


def metadata(chart, record):
    assert record["automorphisms"] == chart.automorphisms
    assert record["edges"] == [[a + 1, b + 1] for a, b in chart.edges]
    assert record["external_edges"] == [[a + 1, b + 1] for a, b in chart.external]
