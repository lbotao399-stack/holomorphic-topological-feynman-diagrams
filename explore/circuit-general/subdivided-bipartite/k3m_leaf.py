"""Cold replay of the direct and recursively generated K3,6 mixed coefficient.

Put this next to k34_second.py and k3m_probe.py. In the pinned checkout, run
    python -B k3m_leaf.py /path/to/checkout
Optional --max-m 7 also evaluates the twelve-loop K3,7 recurrence. The direct
K3,6 original-graph point controls and exact full Laurent comparison run
even when no higher evaluation is selected.
"""
from argparse import ArgumentParser
from pathlib import Path
from time import perf_counter
import k3m_probe as probe

def replay(root, max_m):
    probe.use_base(root)
    tick=perf_counter()
    P=probe
    for seed in (1,3):
        P.test_point(6,seed)
    s5={p:s for p,s in P.table(5)[-1]}
    s6={p:s for p,s in P.table(6)[-1]}
    expected={p[:2]+(leaf,)+p[2:]:s*sgn for p,s in s5.items()
              for leaf,sgn in [((0,0,1),-1),((0,1,0),1)]}
    P.require(s6==expected,"original K36 signed cofactor comparison")
    print("K36 original signed cofactors equal leaf extension",len(s6),flush=True)
    poly5=P.calc(5,"polynomial")
    poly={p[:8]+(p[8]-8,p[9]):v*P.factorial(8) for p,v in poly5.items()}
    def local(p):
        a,denom,_=P.starred(p,0,(),0)
        return {P.dekey(k):P.F(v,denom) for k,v in a.items()}
    leaf=P.lincomb([local((0,1,0)),local((0,0,1))],(1,-1))
    P.require(len(leaf)==24,"local leaf difference")
    for m in range(6,max_m+1):
        poly=P.base.mul(poly,leaf)
        with_degree={p[:8]+(p[8]+m+3,p[9]):v/P.factorial(m+3) for p,v in poly.items()}
        if m==6:
            literal=P.calc(6,"polynomial")
            P.require(with_degree==literal and len(literal)==53102,"K36 complete Laurent polynomial")
            print("K36 original and recursive pre-Wick columns agree",len(literal),flush=True)
        groups=P.derivative_groups(P.Proxy(with_degree),(0,)*10)
        low=P.reduced_moments(groups)
        high=P.reduced_moments(groups,True)
        a=P.integrate_moments(low)
        b=P.integrate_moments(high)
        P.require(a==b,"two independently integrated terminal dimensions")
        s=m-3
        sign=(-1)**(s*(s-1)//2)
        result=tuple(sign*x for x in a)
        if m==6:
            P.require(result==(P.F(79261421387,115494208830000),-P.F(1912117,27498621150)),
                      "exact independently computed original coefficient")
        print("K3,m",m,"ordinary/raised moments",len(low),len(high),
              "original channels",*map(str,result),flush=True)
    print("complete in seconds",round(perf_counter()-tick,3),flush=True)

if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--max-m",type=int,choices=(6,7),default=6)
    args=parser.parse_args()
    replay(args.root,args.max_m)
