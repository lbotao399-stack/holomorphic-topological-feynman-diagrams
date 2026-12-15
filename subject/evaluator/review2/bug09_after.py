"""Finding 9 after the fix: C0329 (2,1) and D3n4-67 (3,0), atlas labelling + 7 random relabellings each (+ the
relabelling of bug09_case_t0.py), each case in its own guarded process (1800 MB, 150 s).  Before the fix
(bug09.log): C0329 atlas 11.1 s / 302 MB, seed 2 4.8 s / 305 MB, seed 5 killed at 150 s; D3n4-67 atlas
149.9 s / 1488 MB, relabelled (R) 0.9 s / 263 MB."""
import subprocess, sys
from pathlib import Path
here = Path(__file__).resolve().parent
guard = here.parents[1] / "atlas/guard.py"
for case, labs in [("C0329", ["0", "1", "2", "3", "4", "5", "6", "7"]), ("D3n4-67", ["0", "R", "1", "2", "3", "4", "5", "6", "7"])]:
    for lab in labs:
        out = subprocess.run([sys.executable, str(guard), "--rss", "1800", "--wall", "150", "--", sys.executable, "-u",
                              str(here / "bug09_case_after.py"), case, lab], capture_output=True, text=True)
        lines = [l for l in (out.stdout + out.stderr).split("\n") if l.startswith(("row", "GUARD"))]
        print(" | ".join(lines), flush=True)
