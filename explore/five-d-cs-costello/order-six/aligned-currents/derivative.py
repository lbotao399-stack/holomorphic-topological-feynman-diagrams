"""Direct checks on inserted monomials before and after partial integration."""
from collections import Counter
from fractions import Fraction as Q
import json
from word import FACE,cotrees,period,orbit,add,ONE,ZERO,choices,polynomials
from scalar import geometry


def run():
    _,rows,_=cotrees(385)
    edges=tuple(rows)
    base=next(v for v in sorted(polynomials()) if geometry(v)[-1]==2)
    seed=next(v for v in sorted(polynomials()) if geometry(v)[-1]==0)
    tests={}
    for slot in FACE:
        def factor(u):
            return 1+sum((j+1)*u[j] for j in FACE)
        f={u:(ONE if u[slot] else ZERO) for u in edges}
        g={u:ONE*factor(u) for u in edges}
        for v,pair in ((base,[f,g]),(seed,[f,g])):
            batch=Counter()
            for w,t in choices(v,pair):
                assert t.is_constant()
                batch[orbit(w)]+=Q(str(t))
            values=[sum(period(u)[k]*x for u,x in batch.items()) for k in range(3)]
            if v==base:
                raw=Counter()
                for u in edges:
                    if u[slot]:
                        for y in edges:
                            raw[orbit(add(add(v,u),y))]+=factor(y)
                exact=[sum(period(u)[k]*x for u,x in raw.items()) for k in range(3)]
                assert exact==values
            else:
                # The missing-edge terms would have H=-2 without the derivatives.
                u=next(u for u in edges if u[slot] and sum(u[j] for j in FACE)==1)
                z=add(add(v,u),u)
                assert (sum(z[j] for j in FACE)-sum(z)//2)//2==-2
                assert min(geometry(w)[-1] for w in batch)>=0
            tests[slot,geometry(v)[-1]]=list(map(str,values))
    high=next(u for u in edges if sum(u[j] for j in FACE)==4)
    values=[]
    for m in (3,6,10):
        v=tuple(a+2*m*b for a,b in zip(base,high))
        n,r,h,k=geometry(v)
        values.append(dict(steps=m,dimension=n,diagonal=k,powers=v,
                           values=list(map(str,period(v)))))
    return dict(base=base,seed=seed,steps=[[slot,h,v] for (slot,h),v in tests.items()],
                checks_at_larger_poles=values,scalar_calls=period.cache_info().misses)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
