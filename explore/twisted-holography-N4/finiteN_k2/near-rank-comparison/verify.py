"""Exact original-relative quadratic differential at (q,k,N)=(3,2,1).

The complete polynomials are reconstructed from the original joint kernels.
Default mode replays and compares the certificate and coefficient archive;
--write regenerates them. No uniform comparison theorem is assumed.
"""
import argparse
import gzip
import hashlib
import json
from itertools import product
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
ENDPOINT=HERE.parent/'determinant-sector'/'general-flavour-endpoint'
sys.path.insert(0,str(ENDPOINT))
from original import Original,add,scale,multiply,pairing,kernel,relative_highest_basis
from flint import fmpq


def digest(data):return hashlib.sha256(data).hexdigest()


def encode(p):
    return [[list(a),mask,str(v)] for (a,mask),v in sorted(p.items())]


def serialized(polys):
    return (json.dumps({name:encode(p) for name,p in polys.items()},
                       sort_keys=True,separators=(',',':'))+'\n').encode()


def degrees(e,p):
    rows=set()
    for (a,mask),v in p.items():
        ghost=-sum(a[e.b(0,0):e.m(0,0)])
        left=tuple(sum(a[e.x(i,j)] for j in range(3))+
                   sum(a[e.b(i,b)]+(mask>>e.beta(i,b)&1) for b in range(2))
                   for i in range(3))
        right=tuple(sum(a[e.x(i,j)] for i in range(3))+
                    sum(a[e.c(b,j)]+(mask>>e.alpha(b,j)&1) for b in range(2))
                    for j in range(3))
        rows.add((ghost,sum(a[:9]),sum(a[e.m(0,0):]),left,right))
    return [dict(ghost=g,matrix_degree=x,empty_meson_degree=m,
                 external_left_weight=list(l),external_right_weight=list(r))
            for g,x,m,l,r in sorted(rows)]


def harmonic(e,weight,ghost):
    keys=[m for _,m in e.endpoint_keys(weight,weight,1,ghost=ghost)]
    basis=relative_highest_basis(e,keys,1)
    columns=[]
    for p in basis:
        column={('h',m):v for m,v in e.endpoint_adjoint(p).items()}
        column.update({('delta1',m):v for m,v in e.delta1(p).items()})
        columns.append(column)
    coordinates=kernel(columns,list(range(len(basis))))
    assert len(coordinates)==1
    p=add(*(scale(basis[j],v) for j,v in coordinates[0].items()))
    return p,dict(external_weight=list(weight),ghost=ghost,
                  complete_raw_weight_dimension=len(keys),
                  relative_highest_dimension=len(basis),harmonic_dimension=1,
                  expanded_terms=len(p),factorial_norm=str(pairing(p,p)))


def relative(e,p,highest=False):
    count=0
    for a,d in product(range(2),repeat=2):
        assert not e.relation_adjoint(p,a,d)
        assert e.even_left(p,a,d)==scale(p,int(a==d))
        assert e.even_right(p,a,d)==scale(p,int(a==d))
        count+=3
    if highest:
        for i in range(2):
            assert not e.external_left(p,i,i+1,True)
            assert not e.external_right(p,i,i+1,True)
            count+=2
    return count


def run():
    e=Original(3,2)
    first,first_record=harmonic(e,(2,1,1),-3)
    second,second_record=harmonic(e,(2,2,2),-4)
    print('harmonics',first_record,second_record,flush=True)
    polys={'first_strand_highest':first,'second_strand_highest':second}
    translates={}
    for i,j in product(range(3),repeat=2):
        p=e.external_left(first,i,0) if i else first
        p=e.external_right(p,j,0) if j else p
        translates[i,j]=p
        polys[f'first_translate_{i}_{j}']=p
        assert len(p)==1240
        assert pairing(p,p)==576
        assert not e.endpoint_adjoint(p)
        assert not e.delta1(p)
        relative(e,p)
    cofactor_terms=[]
    for i,j in product(range(3),repeat=2):
        rows=[a for a in range(3) if a!=i]
        cols=[a for a in range(3) if a!=j]
        minor=add(e.em(e.em(e.one,e.x(rows[0],cols[0])),e.x(rows[1],cols[1])),
                  scale(e.em(e.em(e.one,e.x(rows[0],cols[1])),e.x(rows[1],cols[0])),-1))
        cofactor_terms.append(scale(multiply(minor,translates[i,j]),(-1)**(i+j)))
    source=add(*cofactor_terms)
    perturbation=lambda p:add(e.adjoint(p),scale(e.endpoint_adjoint(p),-1))
    first_image=perturbation(source)
    primitive=scale(e.delta1(first_image),fmpq(1,2))
    second_image=scale(perturbation(primitive),-1)
    assert not e.endpoint_adjoint(source)
    assert not e.delta1(source)
    assert not e.endpoint_adjoint(first_image)
    assert e.endpoint_adjoint(primitive)==first_image
    assert not e.delta1(primitive)
    assert not e.endpoint_adjoint(second_image)
    assert not e.delta1(second_image)
    coefficient=pairing(second,second_image)/pairing(second,second)
    assert second_image==scale(second,coefficient)
    assert coefficient
    lifted_source=add(source,scale(primitive,-1))
    assert e.adjoint(lifted_source)==second_image
    assert not e.adjoint(second_image)
    polys.update(cofactor_source=source,first_image=first_image,
                 original_primitive=primitive,second_image=second_image,
                 complete_chain_preimage=lifted_source)
    constraints=sum(relative(e,p,name not in {'first_strand_highest'} and not name.startswith('first_translate_'))
                    for name,p in polys.items())
    for p in (first,second):
        assert not e.endpoint_adjoint(p)
        assert not e.delta1(p)
    records={name:dict(expanded_terms=len(p),factorial_norm=str(pairing(p,p)),degrees=degrees(e,p),
                       expanded_sha256=digest((json.dumps(encode(p),separators=(',',':'))+'\n').encode()))
             for name,p in polys.items()}
    for name,row in records.items():print(name,row,flush=True)
    expanded=serialized(polys)
    compressed=gzip.compress(expanded,mtime=0)
    receipt=dict(status='exact_original_relative_nonlinear_control',q=3,k=2,N=1,
                 harmonic_construction=[first_record,second_record],
                 nonlinear_coefficient=str(coefficient),
                 endpoint_laplacian_on_first_image=2,
                 relative_and_highest_constraints=constraints,
                 full_original_chain_identity=True,polynomials=records,
                 expanded_archive_sha256=digest(expanded),
                 compressed_archive_sha256=digest(compressed),
                 compressed_archive_bytes=len(compressed),
                 source_sha256={p.name:digest(p.read_bytes())
                                for p in (Path(__file__),ENDPOINT/'original.py')},
                 scope='One complete nonlinear map in the original complex; no uniform arbitrary-flavour comparison is inferred.')
    return receipt,compressed


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    receipt,archive=run()
    text=json.dumps(receipt,indent=2,sort_keys=True)+'\n'
    if args.write:
        (HERE/'checks.json').write_text(text)
        (HERE/'original-polynomials.json.gz').write_bytes(archive)
        print('Wrote fresh exact certificate and complete coefficient archive.',flush=True)
    else:
        assert text==(HERE/'checks.json').read_text()
        assert archive==(HERE/'original-polynomials.json.gz').read_bytes()
        print('PASS: certificate and every archived coefficient replay exactly.',flush=True)
