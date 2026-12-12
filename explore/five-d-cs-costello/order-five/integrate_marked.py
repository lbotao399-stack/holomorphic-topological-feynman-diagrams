"""Integrate each reconstructed original fourth-loop marked contact exactly."""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
sys.path.insert(0,str(ROOT/'code'))
from htk.bulk_kernels import _BulkPeriodWorker
from marked_inputs import Reduction,graphs
from reconstruct_cores import symmetries


@cache
def period_symmetries(start):
    return symmetries(Reduction(graphs[start]))

def calculate(index,worker):
    path=HERE/'numerators'/f'graph{index:02}.json.gz'
    original=path.read_bytes()
    data=json.loads(gzip.decompress(original))
    values={}
    receipts=[]
    start=next(j for j in (39,11,3,0) if index>=j)
    automorphisms=period_symmetries(start)
    for record in data['coefficients']:
        grouped=defaultdict(F)
        for powers,c in record['terms']:
            alpha=tuple(i+j+1 for i,j in zip(powers,data['chain_degrees']))
            assert sum(alpha)==26
            representative=min(tuple(alpha[i] for i in permutation) for permutation in automorphisms)
            grouped[representative]+=F(c,record['denominator'])
        coefficients=[[alpha,str(coefficient)] for alpha,coefficient in sorted(grouped.items()) if coefficient]
        request={'edges':data['edges'],'q':'13/2','coefficients':coefficients}
        if coefficients:
            answer,stats=worker.integrate(request['edges'],request['q'],{tuple(a):F(c) for a,c in coefficients})
            result={'coefficients':answer,'stats':stats}
        else:result={'coefficients':{},'stats':{'weighted_scalar_orbits':0,'pole':'13/2'}}
        assert set(result['coefficients'])<={'sqrtpi^4','sqrtpi^8'},result
        values[str(record['N_power'])]=[str(F(result['coefficients'].get(key,'0'))) for key in ('sqrtpi^4','sqrtpi^8')]
        receipts.append({'rank':record['N_power'],'input_sha256':hashlib.sha256(json.dumps(request,sort_keys=True,separators=(',',':')).encode()).hexdigest(),'stats':result['stats']})
    return {'graph':index,'normalized_pi_channels':['pi^2','pi^4'],'color_rank_values':values,'scalar_receipts':receipts,'original_numerator_sha256':hashlib.sha256(original).hexdigest()}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--first',type=int,default=0);parser.add_argument('--last',type=int,default=49);parser.add_argument('--write',action='store_true');parser.add_argument('--resume',action='store_true');args=parser.parse_args()
    directory=HERE/'values';directory.mkdir(exist_ok=True)
    worker=_BulkPeriodWorker(timeout=3600)
    try:
        for index in range(args.first,args.last+1):
            path=directory/f'graph{index:02}.json'
            if args.resume and path.exists():continue
            started=time.monotonic()
            result=calculate(index,worker)
            content=json.dumps(result,sort_keys=True,separators=(',',':'))+'\n'
            if args.write:path.write_text(content)
            else:assert json.loads(path.read_text())==result
            print(index,result['color_rank_values'],'seconds',round(time.monotonic()-started,3),flush=True)
    finally:worker.close()

if __name__=='__main__':main()
