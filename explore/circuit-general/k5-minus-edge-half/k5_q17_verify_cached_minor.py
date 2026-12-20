"""Rebuild the selected signed rows and directly verify the q17 projected minor."""
import argparse
import json
from hashlib import sha256
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from k5_q17_positive_deficit_residual import D,where,left,ix,R
from k5_q17_instrumentation import load_checked
from k5_q17_tagged_projection import selected_rows
from k5_project_free_csr import project_csr

parser=argparse.ArgumentParser()
parser.add_argument('--cache',default='/tmp/k5-q17-full.npz')
parser.add_argument('--manifest',type=Path,default=Path('k5-q17-full-manifest.json'))
args=parser.parse_args()
cache=args.cache
manifest=args.manifest
cert,=json.loads(manifest.read_text())
p=cert['prime']; n=len(left); order=cert['minor_rows_in_pivot_order']
assert (p,n,len(order),len(set(order)))==(1009,52411,1192,1192)
assert all(0<=i<cert['buckets'] for i in order)
assert cert['selected_literal_border']==[] and cert['minor_columns']==list(range(1192))
E=load_checked(cache,D,left,R,17,p)
assert len(E)==51219
row_index={j:i for i,j in enumerate(order)}
A=np.zeros((len(order),n),dtype=np.int16)
counts=Counter()
for rec in selected_rows(R,where,ix,cert['mode'],cert['seed'],cert['buckets'],order):
    i=row_index[rec['bucket']]
    counts[rec['tag'][0]]+=1
    for j,c in rec['row_terms']:
        A[i,j]=(int(A[i,j])+rec['sign']*c)%p
assert counts['P'] and counts['S']
print('materialized original tagged rows',dict(counts),flush=True)
F,Y=project_csr(E,n,csr_matrix(A),p=p,tile=79)
assert len(F)==1192
HH=sha256(np.ascontiguousarray(Y,dtype='<i2').tobytes()).hexdigest()
# Independent determinant: work on the requested square minor in catalogued
# pivot row order, with *column* elimination and no pivot selection or swaps.
M=np.asarray(Y.T,dtype=np.int64).copy()
det=1
for i in range(len(M)):
    d=int(M[i,i])
    assert d!=0,(i,det)
    det=(det*d)%p
    a=(M[i+1:,i]*pow(d,-1,p))%p
    M[i+1:,i+1:]=(M[i+1:,i+1:]-a[:,None]*M[i,i+1:])%p
assert HH=='4d1331e60bbe87225aca85790613a6f99ab720e1080ef6fac7abefd13efbe385'
print('selected minor SHA',HH,'det',det,flush=True)
assert det==cert['minor_det_mod_p']==340
print('Q17 independent selected-bucket replay: arithmetic rank 52411',flush=True)
