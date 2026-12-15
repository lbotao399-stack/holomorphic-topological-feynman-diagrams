"""bug09 (performance; fast.py:380-398 polarization pair minors, _det/_laplace 192-208): the T=1 symbolic route
(FAST.md 1.5, used when the t1mod lattice exceeds 5e4) has a cost that depends on the vertex/edge labelling by more
than 10x.  C0329 (D3n4-183, (2,1)): atlas labelling 11 s / 325 MB (FAST.md: 10.51 s); random relabellings 2, 5:
seed 2 ~5 s, seed 5 still in the pair-minor Laplace recursion after 150 s.  Same at T = 0 (periods route, linear minor):
D3n4-67 (3,0), same sources, graphs.json labelling 150 s / 1.5 GB, relabelled 0.9 s / 0.26 GB, equal values.
Each case in its own guarded process.
"""
import subprocess, sys
from pathlib import Path
here = Path(__file__).resolve().parent
guard = here.parents[1] / "atlas/guard.py"
for seed in (0, 2, 5):
    out = subprocess.run([sys.executable, str(guard), "--rss", "1800", "--wall", "150", "--", sys.executable, "-u",
                          str(here / "bug09_case.py"), str(seed)], capture_output=True, text=True)
    lines = [l for l in (out.stdout + out.stderr).split("\n") if l.startswith(("seed", "GUARD"))]
    print("seed %d (%s): %s" % (seed, "atlas labelling" if seed == 0 else "relabelled", " | ".join(lines)), flush=True)
for lab in ("atlas", "relabelled"):
    out = subprocess.run([sys.executable, str(guard), "--rss", "1800", "--wall", "400", "--", sys.executable, "-u",
                          str(here / "bug09_case_t0.py"), lab], capture_output=True, text=True)
    lines = [l for l in (out.stdout + out.stderr).split("\n") if l.startswith((lab, "GUARD"))]
    print("D3n4-67 (3,0) %s: %s" % (lab, " | ".join(lines)), flush=True)
