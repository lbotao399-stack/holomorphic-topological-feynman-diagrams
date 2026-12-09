"""Fresh exact original-operator controls after reconstruction.

Default mode replays and compares the stored certificate. --write generates
a new certificate. The finite controls do not establish an arbitrary-rank
representation-theoretic statement by interpolation.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys
from itertools import combinations_with_replacement, product
from original import Original,add,scale,multiply,pairing,cohomology
from flint import fmpq

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[4]
sys.path.insert(0,str(ROOT/'code'))
from holography.bg_complex_k import BGk,T,M,P,MM,R
from holography.bg_words import LetterAlgebra


def native():
    rows=[]
    for q,k,N in [(1,1,0),(1,1,1),(1,1,2),(1,2,0),(1,2,1),
                  (1,2,2),(1,3,0),(1,3,1),(2,1,0),(2,1,1),
                  (2,1,2),(2,2,0),(2,2,1)]:
        alg=LetterAlgebra([str(i) for i in range(q)],
              [tuple(int(i==j) for j in range(q)) for i in range(q)],
              [0]*q,[0]*q,[[] for _ in range(q)])
        bg=BGk(alg,k);engine=Original(q,k)
        blocks=bg.chains((1,)*q,[k*N,k*N+1])
        targets=[m for (ch,g),ms in blocks.items() if ch==(N,)*(2*k) for m in ms]
        relations=0;even=0
        for m in targets:
            p=engine.native_monomial(m)
            assert engine.native_polynomial(bg.Delta(list(m),N))==engine.delta(p)
            assert not engine.delta(engine.delta(p))
            for a,d in product(range(k),repeat=2):
                if a!=d:
                    assert engine.native_polynomial(bg.rho((P,(),a,d),m))==scale(engine.even_left(p,a,d),-1)
                    assert engine.native_polynomial(bg.rho((MM,(),a,d),m))==scale(engine.even_right(p,d,a),-1)
                    even+=2
        for a,d in product(range(k),repeat=2):
            source=tuple(N+int(i==a) for i in range(k))+tuple(N+int(i==d) for i in range(k))
            for (ch,g),ms in blocks.items():
                if ch!=source:continue
                for m in ms:
                    p=engine.native_monomial(m)
                    assert engine.native_polynomial(bg.rho((R,(),d,a),m))==engine.odd_relation(p,a,d)
                    relations+=1
        row=dict(q=q,k=k,N=N,original_delta_columns=len(targets),
                 original_odd_relation_columns=relations,original_even_columns=even)
        rows.append(row)
        print('native',row,flush=True)
    return rows


def operator_identities():
    rows=[]
    for q,k in [(1,1),(1,2),(2,1),(2,2)]:
        e=Original(q,k)
        generators=[e.em(e.one,j) for j in range(e.ne)]+[e.om(e.one,j) for j in range(e.no)]
        monomials={next(iter(e.one))}
        for p in generators:monomials.update(p)
        for a,b in combinations_with_replacement(generators,2):monomials.update(multiply(a,b))
        super_count=0;descent_count=0;wrong_plus=0;adjoint_count=0;relative_symmetry=0
        for key in sorted(monomials):
            p={key:fmpq(1)}
            assert not e.delta1(e.delta1(p))
            assert not e.endpoint_adjoint(e.endpoint_adjoint(p))
            for a,d in product(range(k),repeat=2):
                assert not add(e.delta1(e.relation_adjoint(p,a,d)),e.relation_adjoint(e.delta1(p),a,d))
                anticommutator=add(e.endpoint_adjoint(e.relation_adjoint(p,a,d)),
                                   e.relation_adjoint(e.endpoint_adjoint(p),a,d))
                expected=add(*(scale(e.em(e.even_left(p,a,b),e.m(b,d)),-1) for b in range(k)),
                             *(e.em(e.even_right(p,d,c),e.m(a,c)) for c in range(k)))
                assert anticommutator==expected
                descent_count+=2
            for i,j,l,m in product(range(q),repeat=4):
                result=add(e.symmetry_contraction(e.multiplication(p,l,m),i,j),
                           e.multiplication(e.symmetry_contraction(p,i,j),l,m))
                expected=add(e.external_left(p,l,i) if j==m else {},
                             scale(e.external_right(p,m,j),-1) if i==l else {})
                assert result==expected
                wrong=add(e.physical_contraction(e.multiplication(p,l,m),i,j),
                          e.multiplication(e.physical_contraction(p,i,j),l,m))
                wrong_plus+=wrong!=expected
                super_count+=1
            for i,j in product(range(q),repeat=2):
                assert not add(e.endpoint_adjoint(e.multiplication(p,i,j)),e.multiplication(e.endpoint_adjoint(p),i,j))
                assert not add(e.endpoint_adjoint(e.symmetry_contraction(p,i,j)),e.symmetry_contraction(e.endpoint_adjoint(p),i,j))
                anticommutator=add(e.delta1(e.multiplication(p,i,j)),e.multiplication(e.delta1(p),i,j))
                expected=scale(add(*(e.om(e.om(e.ed(p,e.m(a,d)),e.alpha(a,j)),e.beta(i,d))
                                     for a,d in product(range(k),repeat=2))),2)
                assert anticommutator==expected
                for a,d in product(range(k),repeat=2):
                    for operation in (e.multiplication,e.symmetry_contraction):
                        assert not add(e.relation_adjoint(operation(p,i,j),a,d),
                                       operation(e.relation_adjoint(p,a,d),i,j))
                        for even in (e.even_left,e.even_right):
                            assert even(operation(p,i,j),a,d)==operation(even(p,a,d),i,j)
                        relative_symmetry+=3
                for key2 in e.multiplication(p,i,j):
                    p2={key2:fmpq(1)}
                    assert pairing(p2,e.multiplication(p,i,j))==pairing(e.physical_contraction(p2,i,j),p)
                    adjoint_count+=1
                descent_count+=3
        assert wrong_plus
        rows.append(dict(q=q,k=k,complete_degree_at_most_two_monomials=len(monomials),
                         signed_superalgebra_identities=super_count,
                         differential_and_relative_identities=descent_count,
                         relative_symmetry_identities=relative_symmetry,
                         physical_adjoint_pairings=adjoint_count,
                         wrong_plus_sign_control_failures=wrong_plus))
        print('operators',rows[-1],flush=True)
    return rows


def transpose(partition):
    return tuple(sum(v>=j for v in partition) for j in range(1,max(partition,default=0)+1))


def endpoint_prediction(k,N,left,right):
    left=tuple(v for v in left if v);right=tuple(v for v in right if v)
    if not left and not right:return {'0':1}
    answer={}
    for s in range(1,k+1):
        if len(left)<N+s or left[s:s+N]!=(s,)*N or min(left[:s])<s:continue
        alpha=tuple(v-s for v in left[:s])
        beta=left[N+s:]
        if max(beta,default=0)>s:continue
        bp=transpose(beta)+(0,)*s
        mu=tuple(s+bp[i] for i in range(s))+(s,)*N+transpose(alpha)
        if mu!=right:continue
        g=-s*s-sum(alpha)-sum(beta)
        answer[str(g)]=answer.get(str(g),0)+1
    return answer


def finite_complexes():
    cases=[(1,1,0,(1,),(1,)),(1,2,0,(1,),(1,)),
           (1,2,1,(1,),(1,)),(1,2,2,(1,),(1,)),
           (2,1,0,(1,1),(2,0)),(2,1,1,(1,1),(1,1)),
           (2,2,0,(1,1),(2,0)),(2,2,1,(1,1),(1,1)),
           (2,2,1,(2,1),(2,1)),(2,2,2,(1,1),(1,1)),
           (2,2,0,(2,1),(2,1)),(2,2,0,(2,2),(2,2)),
           (3,1,1,(1,1,1),(2,1,0)),(3,2,1,(1,1,1),(2,1,0))]
    rows=[]
    for q,k,N,left,right in cases:
        row=cohomology(q,k,N,left,right)
        expected=endpoint_prediction(k,N,left,right)
        assert row['cohomology']==expected,(row,expected)
        rows.append(row)
        print('endpoint',q,k,N,left,right,row['cohomology'],flush=True)
    for q,k,N,left,right in [(2,1,0,(2,2),(2,2)),
             (2,2,0,(2,2),(2,2)),(2,2,1,(2,1),(2,1)),
             (2,2,1,(2,0),(2,0)),(3,2,1,(1,1,1),(2,1,0))]:
        row=cohomology(q,k,N,left,right,True)
        expected={'-3':1} if (q,k,N,left,right)==(2,1,0,(2,2),(2,2)) else ({'0':1} if left==right and sum(v>0 for v in left)<=N else {})
        assert row['cohomology']==expected,(row,expected)
        rows.append(row)
        print('full',q,k,N,left,right,row['cohomology'],flush=True)
    return rows


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=dict(status='PASS',arithmetic='exact rational',
       provenance='Freshly computed after the unpublished transient checkout was unavailable; no earlier numeric receipt has been copied.',
       native=native(),operator_identities=operator_identities(),finite_complexes=finite_complexes())
    result['source_sha256']={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
                             for p in [HERE/'original.py',HERE/'verify.py',ROOT/'code/holography/bg_complex_k.py']}
    result['totals']={
       'original_delta_columns':sum(r['original_delta_columns'] for r in result['native']),
       'original_odd_relation_columns':sum(r['original_odd_relation_columns'] for r in result['native']),
       'original_even_columns':sum(r['original_even_columns'] for r in result['native']),
       'signed_superalgebra_identities':sum(r['signed_superalgebra_identities'] for r in result['operator_identities']),
       'original_weight_monomials_in_complete_complexes':sum(sum(r['raw_dimensions'].values()) for r in result['finite_complexes'])}
    path=HERE/'checks.json'
    text=json.dumps(result,indent=2,sort_keys=True)+'\n'
    if args.write:path.write_text(text)
    else:assert path.read_text()==text,'Stored receipt differs from the exact replay.'
    print(json.dumps(result['totals'],sort_keys=True),flush=True)


if __name__=='__main__':main()
