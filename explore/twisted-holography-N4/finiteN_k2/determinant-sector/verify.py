"""Exact independent-basis, quotient, cycle and rank certificate."""
import json
from math import comb
from pathlib import Path
from flint import fmpq
import polarized as original
import invariant as inv


def nonzero(p):
    return {g:v for g,v in p.items() if v}


def cycle(q,N,b=1):
    assert q>=N+b+1
    return inv.linear([(fmpq((-1)**a*comb(a+b,b)*comb(N+b,a),comb(q-1,a)),
                        (N-a+b,b,a,1)) for a in range(N+b+1)],q)


def main():
    original_controls=[]
    for q,N,width in [(2,0,2),(2,1,2),(2,2,2),(2,5,2),(3,1,2),(3,2,2),
                      (2,0,3),(2,1,3),(2,0,4),(2,2,4),(2,1,5)]:
        original.set_dimension(q)
        r,_,_=original.sector(width,N)
        s=inv.sector(q,N,width)
        for key in ['highest_dimensions','relation_ranks','combined_ranks','cohomology']:
            assert nonzero(r[key])==nonzero(s[key]),(q,N,width,key)
        original_controls.append(r)
        print('original basis',q,N,width,r['cohomology'],flush=True)
    cases=[];cycle_count=0;primitive_count=0;rejected=0
    for width in range(1,6):
      for q in range(1,17):
        for N in range(13):
            r=inv.sector(q,N,width)
            expected={0:1} if q<=N else {-2*b-1:1 for b in range(1,width) if q>=N+b+1}
            assert r['cohomology']==expected
            cases.append(r)
            for b in range(1,width):
              if q<N+b+1:continue
              C=cycle(q,N,b)
              DC=inv.delta(C,q)
              relations=[inv.relative(p,q) for p in inv.basis(q,N+1,width).get(-2*b+1,[])]
              assert original.rank(relations+[DC])==original.rank(relations)
              boundaries=[inv.relative(p,q) for p in inv.basis(q,N+1,width).get(-2*b,[])]
              boundaries += [inv.delta(p,q) for p in inv.basis(q,N,width).get(-2*b-2,[])]
              assert original.rank(boundaries+[C])==original.rank(boundaries)+1
            # Delete the highest nonzero term: its boundary stops being relative.
              bad=dict(C); bad.pop((0,b,N+b,1))
              Dbad=inv.delta(bad,q)
              assert original.rank(relations+[Dbad])>original.rank(relations)
              cycle_count+=1; rejected+=1
              if q==N+b+1:
                E=inv.linear([((N+2*b+1)*(-1)**a*comb(a+b-1,b-1),
                               (N-a+b,b-1,a,1)) for a in range(N+b+1)],q)
                assert DC==inv.relative(E,q)
                primitive_count+=1
    out=dict(status='PASS',arithmetic='rational',original_controls=original_controls,
             all_invariant_cases=cases,complete_summands=len(cases),
             relative_cycles_and_nonexactness=cycle_count,
             explicit_original_relative_primitives=primitive_count,
             omitted_endpoint_negative_controls=rejected)
    Path(__file__).with_name('checks.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ['original_controls','all_invariant_cases']},sort_keys=True),flush=True)


if __name__=='__main__':main()
