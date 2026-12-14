"""Planar quadratic sectors on the antipodal four-input detector."""
from fractions import Fraction as Q
from pathlib import Path
import json
import subprocess
import sys
import tempfile

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'quadratic'))
import calculate as quad

P=((1,0),(-1,0),(0,1),(0,-1))
ordinary=quad.color_modes


def leading(i):
    modes=[]
    for sources,channels in ordinary(i):
        top=[(k,w) for k,w in channels if k[1]==4]
        if top:
            modes.append((sources,top))
    return modes


def run():
    old_probe=quad.probe
    quad.probe=P
    assert len(quad.colors)==50
    labels=[i for i in range(50) if leading(i)]
    assert labels==[0,3,12,16,23,35]
    quad.color_modes=leading
    result={}
    try:
        with tempfile.TemporaryDirectory() as tmp:
            exe=Path(tmp)/'squares'
            subprocess.run(['g++','-O3','-std=c++17','-fsanitize=signed-integer-overflow',
                            '-fno-sanitize-recover=all',str(quad.HERE/'quadratic.cpp'),'-o',exe],check=True)
            worker=quad._BulkPeriodWorker(timeout=1800)
            try:
                for i in labels:
                    row=quad.calculate(i,exe,worker)
                    v={s['kind']:list(map(Q,s['normalized'])) for s in row['sectors']}
                    assert v['square']==[-2*x for x in v['pair']]
                    assert list(map(Q,row['combined']['6']))==[-x/40 for x in v['square']]
                    print(i,row['combined']['6'],file=sys.stderr,flush=True)
                    result[i]=dict(checks=row['mode_checks'],sectors=row['sectors'],total=row['combined']['6'])
            finally:
                worker.close()
    finally:
        quad.color_modes=ordinary
        quad.probe=old_probe
    return result


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
