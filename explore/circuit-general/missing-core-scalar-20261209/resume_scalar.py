"""Resume the complete exact scalar reduction at native FORM module boundaries.

The rational reduction, batch coverage and final dimension transport are
unchanged.  A native recovery is admitted only with identical FORM input,
FORCER sources, executable, buffer setup and Python drivers.  No epsilon
truncation or intermediate term deletion is introduced.
"""

from hashlib import sha256
from pathlib import Path
import json
import subprocess
import time

import batch_scalar
from four_loop import FourLoopCut


HERE = Path(__file__).resolve().parent


class CheckpointCut(FourLoopCut):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.provenance["checkpoint_driver_sha256"] = {
            name: sha256((HERE / name).read_bytes()).hexdigest()
            for name in ("resume_scalar.py", "batch_scalar.py", "four_loop.py",
                         "original.py", "complete_cases.py")
        }

    def run(self, name, terms, options="", statistics=False):
        if not statistics:
            return super().run(name, terms, options, statistics)
        expression = "\n+".join(f"tag^{i + 2}*({term})" for i, term in terms)
        configuration = ("" if self.diamond_method is None else
                         f'#define DIAMONDSMETHOD "{self.diamond_method}"\n')
        configuration += ("" if self.triangle_method is None else
                          f'#define TRIANGLESMETHOD "{self.triangle_method}"\n')
        source = ("#-\n" + configuration + "#include- forcer.h\nS tag;\n"
                  + "On checkpoint 60s;\nL F=" + self.vertices + "*(" + expression
                  + ");\n#call Forcer(" + options + ")\n"
                  + f'#write <{name}.out> "%E",F\n.end\n')
        job = self.folder / (name + ".frm")
        result = self.folder / (name + ".out")
        manifest = self.folder / (name + ".manifest.json")
        active = self.folder / "active-checkpoint.json"
        expected = {**self.provenance, "input_sha256": sha256(source.encode()).hexdigest()}
        if (job.exists() and job.read_text() == source and result.exists() and manifest.exists()
                and json.loads(manifest.read_text()) == {
                    **expected, "output_sha256": sha256(result.read_bytes()).hexdigest()}):
            return result.read_text()
        recovery = (self.folder / "FORMrecv.tmp").exists()
        identity = {"job": name, **expected}
        if recovery:
            if (not active.exists() or json.loads(active.read_text()) != identity
                    or not job.exists() or job.read_text() != source):
                raise ArithmeticError("Native FORM recovery does not match the complete original input.")
        else:
            if active.exists() and json.loads(active.read_text()) != identity:
                raise ArithmeticError("The directory belongs to a different unfinished scalar reduction.")
            job.write_text(source)
            batch_scalar.atomic_json(active, identity)
            result.unlink(missing_ok=True)
        arguments = [str(self.executable), "-q"]
        if recovery:
            arguments.append("-R")
        arguments.append(job.name)
        start = time.monotonic()
        with (self.folder / (name + ".log")).open("a" if recovery else "w") as log:
            if recovery:
                log.write("\nResuming the identical original FORM input at its saved module.\n")
                log.flush()
            subprocess.run(arguments, cwd=self.folder, stdout=log,
                           stderr=subprocess.STDOUT, check=True, timeout=self.timeout)
        self.timings[name] = time.monotonic() - start
        batch_scalar.atomic_json(manifest, {
            **expected, "output_sha256": sha256(result.read_bytes()).hexdigest()})
        active.unlink(missing_ok=True)
        return result.read_text()


if __name__ == "__main__":
    batch_scalar.FourLoopCut = CheckpointCut
    batch_scalar.main()
