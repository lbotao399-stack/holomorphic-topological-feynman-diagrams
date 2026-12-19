"""Read-only replay of all D8 root, cochain and phase certificates."""

import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
SCRIPTS = (
    "verify_roots.py",
    "primitive.py",
    "verify_words.py",
    "verify_levels.py",
    "verify_quintics.py",
)


def main():
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    env = dict(os.environ)
    env.update(
        PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"
    )
    for script in SCRIPTS:
        print(script, flush=True)
        subprocess.run(
            [sys.executable, str(HERE / script)], check=True, cwd=HERE, env=env
        )


if __name__ == "__main__":
    main()
