"""Compare the polarization with the original meson operators, coefficientwise."""
import json
import sys
from collections import defaultdict
from pathlib import Path
from flint import fmpq
import polarized as p

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / 'code'))
from holography.bg_complex_k import BGk, T, M, P, MM, R
from holography.bg_words import LetterAlgebra


def multiply(a, b):
    out=defaultdict(fmpq)
    for (ea,ma),ca in a.items():
        for (eb,mb),cb in b.items():
            if ma&mb: continue
            parity=sum((mb & ((1<<i)-1)).bit_count() for i in range(2*p.DIM) if ma>>i&1)&1
            key=(tuple(x+y for x,y in zip(ea,eb)),ma|mb)
            out[key]+=(-1 if parity else 1)*ca*cb
    return p.clean(out)


def one():
    return {((0,)*(p.DIM*p.DIM+2*p.DIM+1),0):fmpq(1)}


def generator(g):
    kind,word,_,_=g
    q=p.DIM
    out=one()
    if not word:
        assert kind==M
        return p.even_m(out,q*q+2*q)
    for i,j in zip(word,word[1:]):
        out=p.even_m(out,q*i+j)
    if kind==T:
        return p.even_m(out,q*word[-1]+word[0])
    if kind in (M,P):
        out=p.odd_m(out,q+word[0])
    else:
        out=p.even_m(out,q*q+q+word[0])
    if kind in (M,MM):
        # The right endpoint multiplies on the right, not on the left.
        endpoint=p.odd_m(one(),word[-1])
        out=multiply(out,endpoint)
    else:
        out=p.even_m(out,q*q+word[-1])
    return out


def monomial(mono):
    out=one()
    for g in mono:
        out=multiply(out,generator(g))
    return out


def image(poly):
    return p.add(*(p.scale(monomial(m),fmpq(c)) for m,c in poly.items()))


def check(s,N):
    p.set_dimension(s)
    alg=LetterAlgebra([str(i) for i in range(s)],
          [tuple(int(i==j) for j in range(s)) for i in range(s)],
          [0]*s,[0]*s,[[] for _ in range(s)])
    bg=BGk(alg,1)
    blocks=bg.chains((1,)*s,[N,N+1])
    targets=[m for (ch,g),ms in blocks.items() if ch==(N,N) for m in ms]
    sources=[m for (ch,g),ms in blocks.items() if ch==(N+1,N+1) for m in ms]
    seen=set()
    mutants={'omit_m_derivatives':0,'reverse_second_m_term':0,'reverse_right_relative_term':0}
    for m in targets:
        pm=monomial(m)
        assert len(pm)==1
        key=next(iter(pm))
        assert key not in seen
        seen.add(key)
        original=image(bg.Delta(list(m),N))
        assert original==p.delta(pm),(s,N,m,'delta')
        dm=p.even_d(pm,s*s+2*s)
        first=p.add(*(p.odd_m(p.even_d(dm,s*s+i),i) for i in range(s)))
        second=p.add(*(p.odd_m(p.even_d(dm,s*s+s+j),s+j) for j in range(s)))
        mutants['omit_m_derivatives']+=bool(p.add(first,p.scale(second,-1)))
        mutants['reverse_second_m_term']+=bool(second)
    for m in sources:
        pm=monomial(m)
        assert image(bg.rho((R,(),0,0),m))==p.relative(pm),(s,N,m,'relative')
        right=p.add(*(p.even_m(p.odd_d(pm,s+j),s*s+s+j) for j in range(s)))
        mutants['reverse_right_relative_term']+=bool(right)
    return dict(letters=s,N=N,target_basis=len(targets),relative_source_basis=len(sources),
                distinct_polarized_targets=len(seen),negative_control_failures=mutants)


def main():
    cases=[]
    for s in range(1,5):
        for N in range(4):
            result=check(s,N)
            cases.append(result)
            print(s,N,result['target_basis'],flush=True)
    counts={name:sum(row['negative_control_failures'][name] for row in cases)
            for name in cases[0]['negative_control_failures']}
    assert all(counts.values())
    out=dict(status='PASS',arithmetic='rational',cases=cases,
             delta_identities=sum(row['target_basis'] for row in cases),
             relative_identities=sum(row['relative_source_basis'] for row in cases),
             negative_control_failures=counts)
    path=Path(__file__).with_name('native_checks.json')
    path.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k!='cases'},sort_keys=True),flush=True)


if __name__=='__main__': main()
