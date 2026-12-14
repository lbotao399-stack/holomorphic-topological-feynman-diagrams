"""Regenerate the Fourier and integration certificate, or check its arithmetic."""
from pathlib import Path
import json
from subprocess import run
from tempfile import TemporaryDirectory
import sys
from prepare import candidates, serialize, encode
from certify import certify
from product import product_data, associativity


def evaluate():
    with TemporaryDirectory() as d:
        exe=Path(d)/'volumes'
        run(['g++','-O3','-std=c++17','-ftrapv','simplex.cpp','-o',exe],check=True)
        path=Path(d)/'queries'
        with path.open('w') as f:
            serialize([g for n in range(1,5) for g in candidates(n)],f)
        with path.open() as f:
            return run([exe],stdin=f,stdout=-1,text=True,check=True).stdout


def summarize(s):
    data=certify(s)
    assert set(data)=={encode(g) for n in range(1,5) for g in candidates(n)}
    weights,summary,operators=product_data(data,4)
    products=associativity(operators)
    controls=associativity(operators,omit=True)
    assert min(controls)>0
    for k,v in summary.items():
        v['associator_equal_terms']=products[k-1]
        v['omission_defects']=controls[k-1]
        print(k,v)
    return json.dumps({'orders':summary,'weights':weights},indent=2)+'\n'


if __name__=='__main__':
    archive=Path('volumes.txt')
    output=Path('weights.json')
    receipt=archive.read_text() if '--arithmetic' in sys.argv else evaluate()
    table=summarize(receipt)
    if '--write' in sys.argv:
        archive.write_text(receipt)
        output.write_text(table)
    else:
        assert receipt==archive.read_text() and table==output.read_text()
