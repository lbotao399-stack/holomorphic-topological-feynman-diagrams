"""Independent original meson-engine checks, over two primes.

The new rational rectangular cycle supplies the lower bound one. The
finite-field upper bound one at its first higher ghost degree then proves
the corresponding one-matrix dimension over Q. Other reported dimensions
are finite-field results, not an assertion of a complete rational census.
"""
import argparse
import hashlib
import json
import resource
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT=Path(__file__).resolve().parents[4]
sys.path.insert(0,str(ROOT/'code'))
from holography import bg_words as bw, bg_fast as bf


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--binary',type=Path)
    args=parser.parse_args()
    resource.setrlimit(resource.RLIMIT_AS,(1800*1024**2,1800*1024**2))
    src=ROOT/'code/holography/native/bgk.cpp'
    with tempfile.TemporaryDirectory(prefix='bg-rectangle-') as td:
        binary=args.binary or Path(td)/'bgk'
        if args.binary is None:
            subprocess.run(['g++','-O3','-std=c++17',str(src),'-o',str(binary)],check=True)
        bf.BIN=str(binary)
        cases=[]
        for N,n,ghost in [(0,9,-5),(1,12,-5),(2,15,-5),(0,16,-7)]:
            alg,_=bw.n4_letters(2*n)
            previous=None
            for prime in [bf.P1,bf.P2]:
                ranks,_=bf.run_cols(alg,(n,0,0,0,0),1,N,prime,list(range(-2*n-4,3)),1)
                homology={}
                for g in range(-2*n-2,1):
                    if g in ranks and g+1 in ranks:
                        h=ranks[g][0]-ranks[g][1]-ranks[g+1][2]-ranks[g][2]
                        assert h>=0
                        if h: homology[g]=h
                assert homology[ghost]==1
                if previous is not None: assert previous==homology
                previous=homology
                row=dict(N=N,auxiliary_flavours=1,letters=n,prime=prime,
                         homology=homology,chain_ranks=ranks,
                         rational_lower_and_upper_bound=dict(ghost_number=ghost,dimension=1))
                cases.append(row)
                print(N,n,prime,homology,flush=True)
    out=dict(status='PASS',original_native_source='code/holography/native/bgk.cpp',
             original_native_source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
             cases=cases)
    Path(__file__).with_name('one_matrix_checks.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':main()
