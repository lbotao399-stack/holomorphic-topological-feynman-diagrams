"""Replay every fourth-loop square and pair on the antipodal detector."""
from argparse import ArgumentParser
from pathlib import Path
import json
import subprocess
import sys
import tempfile

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'quadratic'))
import calculate as quad

P=((1,0),(-1,0),(0,1),(0,-1))


def generate(dest):
    old=quad.probe
    quad.probe=P
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'squares'
        subprocess.run(['g++','-O3','-std=c++17','-fsanitize=signed-integer-overflow',
                        '-fno-sanitize-recover=all',str(quad.HERE/'quadratic.cpp'),'-o',exe],check=True)
        worker=None
        try:
            for i in range(50):
                loc=dest/('%02d.json'%i)
                if loc.exists():
                    continue
                if worker is None:
                    worker=quad._BulkPeriodWorker(timeout=1800)
                row=quad.calculate(i,exe,worker)
                print(i,row['combined']['6'],file=sys.stderr,flush=True)
                record=json.dumps(row,sort_keys=True,separators=(',',':'))
                loc.with_suffix('.tmp').write_text(record+'\n')
                loc.with_suffix('.tmp').replace(loc)
                quad.canonical.cache_clear()
                quad.powers.cache_clear()
                quad.sample.cache_clear()
                if i in (2,10) or i>=11:
                    if i>=11:
                        import primitive
                        for f in (primitive.period,primitive.kernel,primitive.two_stars):
                            f.cache_clear()
                    worker.close()
                    worker=None
        finally:
            quad.probe=old
            if worker is not None:
                worker.close()
    return [json.loads((dest/('%02d.json'%i)).read_text()) for i in range(50)]


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('--scratch',type=Path)
    args=p.parse_args()
    if args.scratch:
        args.scratch.mkdir(exist_ok=True)
        rows=generate(args.scratch)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            rows=generate(Path(tmp))
    for i,row in enumerate(rows):
        assert row['graph']==i and row['placements']==55
        assert all(list(map(tuple,o[0]))[0] in P for o in row['mode_checks'])
        print(json.dumps(row,sort_keys=True,separators=(',',':')))
