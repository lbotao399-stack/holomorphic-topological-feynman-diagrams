"""Original-polynomial checks of the full one-flavour cohomology theorem.

No rectangular invariant basis is used here. Every original weight monomial
and every general-linear raising equation is retained, over exact rationals.
"""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
import argparse
import hashlib
import json
import polarized as p

def monomials(left,right,N):
    q=len(left);out=defaultdict(list)
    row_options=[[v for v in product(*(range(c+1) for c in right)) if sum(v)<=r] for r in left]
    def matrices(rows,cols):
        if len(rows)==q:
            yield tuple(v for row in rows for v in row);return
        for row in row_options[len(rows)]:
            new=tuple(a+b for a,b in zip(cols,row))
            if all(v<=b for v,b in zip(new,right)):
                yield from matrices(rows+[row],new)
    for x in matrices([], (0,)*q):
        rows=tuple(sum(x[q*i+j] for j in range(q)) for i in range(q))
        cols=tuple(sum(x[q*i+j] for i in range(q)) for j in range(q))
        for mask in range(1<<(2*q)):
            beta=tuple(mask>>i&1 for i in range(q))
            alpha=tuple(mask>>(q+j)&1 for j in range(q))
            b=tuple(left[i]-rows[i]-beta[i] for i in range(q))
            c=tuple(right[j]-cols[j]-alpha[j] for j in range(q))
            if min(b+c)<0:continue
            m=N-sum(alpha)+sum(b)
            assert m==N-sum(beta)+sum(c)
            if m>=0:out[-sum(b+c)].append((x+b+c+(m,),mask))
    return dict(out)

def sector(left,right,N):
    p.set_dimension(len(left))
    bases={g:p.highest_basis(v) for g,v in monomials(left,right,N).items()}
    source={g:p.highest_basis(v) for g,v in monomials(left,right,N+1).items()}
    rel={g-1:[p.relative(v) for v in bs] for g,bs in source.items()}
    ims={g+1:[p.delta(v) for v in bs] for g,bs in bases.items()}
    rr={g:p.rank(bs) for g,bs in rel.items()}
    sr={g:p.rank(rel.get(g,[])+ims.get(g,[])) for g in set(bases)|set(rel)|set(ims)}
    h={}
    for g,bs in bases.items():
        a=len(bs)-sr.get(g,0)-sr.get(g+1,0)+rr.get(g+1,0)
        assert a>=0
        if a:h[g]=a
    return dict(left=left,right=right,N=N,H=h,bases={g:len(v) for g,v in bases.items()})


def partitions(n, slots, maximum=None):
    if slots == 0:
        if n == 0:
            yield ()
        return
    for first in range(min(n, n if maximum is None else maximum), -1, -1):
        for rest in partitions(n-first, slots-1, first):
            yield (first,)+rest


def predicted(left, right, N):
    if left != right:
        return {}
    answer = {0: 1} if sum(v > 0 for v in left) <= N else {}
    for j in range(1, len(left)):
        if N+j < len(left) and left[N+j] >= j+1:
            answer[-2*j-1] = 1
    return answer


def check_case(case):
    left,right,N=case
    actual=sector(left,right,N)
    assert actual['H']==predicted(left,right,N),actual
    return actual


def multiply(left, right):
    out=defaultdict(p.fmpq)
    for (aa, am), av in left.items():
        for (ba, bm), bv in right.items():
            if am & bm:
                continue
            sign=sum((bm & ((1 << j)-1)).bit_count()
                     for j in range(2*p.DIM) if am >> j & 1)
            key=(tuple(a+b for a,b in zip(aa,ba)),am|bm)
            out[key]+=(-1 if sign & 1 else 1)*av*bv
    return p.clean(out)


def high_hook(side, arm, leg):
    q=p.DIM
    even=[0]*(q*q+2*q+1)
    even[q*q+side*q]=arm
    mask=sum(1 << (side*q+i) for i in range(leg+1))
    return {(tuple(even),mask):p.fmpq(1)}


def endpoint_relative(poly, side):
    q=p.DIM
    return p.add(*(p.even_m(p.odd_d(poly,side*q+i),q*q+side*q+i)
                   for i in range(q)))


def endpoint_reverse(poly, side):
    q=p.DIM
    return p.add(*(p.odd_m(p.even_d(poly,q*q+side*q+i),side*q+i)
                   for i in range(q)))


def difference_reverse(poly):
    return p.add(endpoint_reverse(poly,0),p.scale(endpoint_reverse(poly,1),-1))


def remove_linear_matrix(poly,i,j):
    q=p.DIM
    out={}
    for (even,mask),coefficient in poly.items():
        if even[q*i+j]:
            assert sum(even[:q*q])==1
            new=list(even);new[q*i+j]=0
            out[(tuple(new),mask)]=coefficient
    return out


def endpoint_checks():
    checks=[]
    for N in range(6):
        for A in range(6):
            for B in range(6):
                L=N+A+B+1
                a=N+B
                c=N+A
                p.set_dimension(max(a,c)+1)
                left=high_hook(0,A,a)
                right=high_hook(1,B,c)
                left_low=endpoint_relative(left,0)
                right_low=endpoint_relative(right,1)
                assert endpoint_reverse(left_low,0)==p.scale(left,L)
                assert endpoint_reverse(right_low,1)==p.scale(right,L)
                assert not endpoint_relative(left_low,0)
                assert not endpoint_relative(right_low,1)
                assert not endpoint_reverse(left,0)
                assert not endpoint_reverse(right,1)
                middle=multiply(left,right_low)
                top=multiply(left,right)
                assert difference_reverse(middle)==p.scale(top,(-1)**a*L)
                # The relative relation has the complete exterior sign.
                opposite=multiply(left_low,right)
                assert p.relative(top)==p.add(opposite,p.scale(middle,(-1)**(a+1)))
                delta=p.delta(middle)
                edges={}
                if A:
                    component=remove_linear_matrix(delta,0,c)
                    target=multiply(high_hook(0,A-1,a),high_hook(1,B,c-1))
                    transformed=difference_reverse(component)
                    key=next(iter(target))
                    coefficient=transformed.get(key,p.fmpq(0))/p.fmpq((-1)**a*(L-1))
                    expected=p.fmpq((-1)**(a+c)*A*L,L-1)
                    assert coefficient==expected,(N,A,B,'A',coefficient,expected)
                    edges['A']=str(coefficient)
                if B:
                    component=remove_linear_matrix(delta,a,0)
                    target=multiply(high_hook(0,A,a-1),high_hook(1,B-1,c))
                    transformed=difference_reverse(component)
                    key=next(iter(target))
                    coefficient=transformed.get(key,p.fmpq(0))/p.fmpq((-1)**(a-1)*(L-1))
                    expected=p.fmpq((-1)**a*B*L,L-1)
                    assert coefficient==expected,(N,A,B,'B',coefficient,expected)
                    edges['B']=str(coefficient)
                if A and B:
                    firstA=p.fmpq((-1)**(a+c)*A*L,L-1)
                    thenB=p.fmpq((-1)**a*B*(L-1),L-2)
                    firstB=p.fmpq((-1)**a*B*L,L-1)
                    thenA=p.fmpq((-1)**(a-1+c)*A*(L-1),L-2)
                    assert firstA*thenB+firstB*thenA==0
                checks.append(dict(N=N,A=A,B=B,L=L,edges=edges))
    return checks


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=2)
    args=parser.parse_args()
    endpoints=endpoint_checks()
    print('Original endpoint and Pieri identities:',len(endpoints),flush=True)
    cases=[]
    for n in range(1,5):
        shapes=list(partitions(n,3))
        for left in shapes:
            for right in shapes:
                for N in range(4):
                    cases.append((left,right,N))
    cases.extend([
        ((3,2),(3,2),0),((3,2),(3,2),1),((4,2),(4,2),0),
        ((3,2),(4,1),0),((2,2,1),(2,2,1),0),
        ((3,2,1),(3,2,1),0),((3,2,1),(3,2,1),1),
        ((2,2,1),(3,1,1),0),((3,2,2),(3,2,2),1)])
    results=[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i,result in enumerate(pool.map(check_case,cases),1):
            results.append(result)
            if i % 10 == 0 or i == len(cases):
                print('Original highest-weight complexes:',i,'/',len(cases),flush=True)
    original=Path(__file__).with_name('one_matrix_checks.json')
    one_matrix=json.loads(original.read_text())
    partition_controls=[]
    for row in one_matrix['cases']:
        n,N=row['letters'],row['N']
        answer=defaultdict(int)
        for shape in partitions(n,n):
            for ghost,count in predicted(shape,shape,N).items():
                answer[str(ghost)]+=count
        assert dict(answer)==row['homology'],(row,answer)
        partition_controls.append(dict(N=N,letters=n,prime=row['prime'],H=dict(answer)))
    out=dict(status='PASS',endpoint_cases=endpoints,
             original_highest_weight_cases=results,one_matrix_partition_counts=partition_controls,
             original_mesons_receipt_sha256=hashlib.sha256(original.read_bytes()).hexdigest())
    Path(__file__).with_name('all_partitions_checks.json').write_text(
        json.dumps(out,indent=2,sort_keys=True)+'\n')
    print('All-partition cohomology controls PASS',flush=True)


if __name__=='__main__':
    main()
