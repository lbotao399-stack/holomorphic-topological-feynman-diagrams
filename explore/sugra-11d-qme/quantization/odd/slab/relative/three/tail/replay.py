"""Replay the last primary subcomplex in relative degree three."""

import argparse
import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
env = dict(
    os.environ,
    VECLIB_MAXIMUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)


def build(name, tmp):
    out = Path(tmp) / name
    blas = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lblas"]
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-std=c++20",
            "-O3",
            "-Wall",
            "-Wextra",
            str(here / (name + ".cpp")),
            *blas,
            "-o",
            str(out),
        ],
        cwd=tmp,
        env=env,
        check=True,
    )
    return str(out)


def run(args):
    return subprocess.run(
        args, cwd=here, env=env, stdout=subprocess.PIPE, text=True, check=True
    ).stdout


def replay(check_only=False):
    for flag, target in (([], "dims"), (["--six"], "dims6")):
        if (
            run([sys.executable, "-IB", "trial.py", *flag])
            != (here / target).read_text()
        ):
            raise RuntimeError("Trial sizes differ")
    with TemporaryDirectory() as tmp:
        run([build("project", tmp)])
        exe = build("solve", tmp)
        extra = build("exterior", tmp)
        for h in ("7", "8"):
            run([exe, h, "--layout"])
        run([extra, "--check"])
        if check_only:
            return
        log = run([exe, "7"]) + run([exe, "8"]) + run([extra, "10240"])
        if log != (here / "verify.log").read_text():
            raise RuntimeError("Rank transcript differs")
        rows = log.splitlines()
        assert [int(s.split()[-1]) for s in (rows[0], rows[-2], rows[-1])] == [
            1326,
            21075,
            4136,
        ]
        print(log, end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    replay(parser.parse_args().check)
