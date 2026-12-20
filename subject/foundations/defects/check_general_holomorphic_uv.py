"""Check finite-upper holomorphic cutoff and exact K4 lower-face limits."""
import itertools
import math
import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss

EDGES=list(itertools.combinations(range(4),2))
INC=np.array([[int(s==i)-int(t==i) for i in range(4)] for s,t in EDGES],float)
FREE=INC[:,1]
FIXED=np.array([0.,0.,0.65+0.2j,-0.45+0.35j])
SRC=0.7-0.2j


def signed_faces(eps,L,order,upper,marked=None):
    nodes,weights=leggauss(order)
    nodes=eps+(1+nodes)*(L-eps)/2
    weights*=(L-eps)/2
    N=len(EDGES)
    comb=np.indices((order,)*(N-1),sparse=False).reshape(N-1,-1).T
    face_results={}
    for e,f in enumerate(FREE):
        if f==0:
            face_results[e]=0j;continue
        out=0j
        other=[i for i in range(N) if i!=e]
        for k in range(0,len(comb),65536):
            batch=comb[k:k+65536]
            t=np.full((len(batch),N),L if upper else eps)
            t[:,other]=nodes[batch]
            diff=INC@FIXED
            inv=1/t
            A=inv@(FREE**2)
            B=inv@(FREE*diff)
            ph=-(inv@(np.abs(diff)**2))+np.abs(B)**2/A-SRC*B/A
            center=(-B.conj()+SRC)/A
            J=(diff.conj()[None,:]+center[:,None]*FREE[None,:])*inv
            all_coeff=(-1)**(N-1)*f*np.prod(J[:,other],axis=1)*np.exp(ph)*np.prod(inv,axis=1)/A
            if marked is not None:
                all_coeff*=J[:,marked]
            out+=np.sum(all_coeff*np.prod(weights[batch],axis=1))
        face_results[e]=out
    return face_results


def exact_lower(L,marked=None):
    """Here contracting the missing edge leaves five separated fixed-fixed edges."""
    result={}
    for e,(v,w) in enumerate(EDGES):
        if 1 not in (v,w):
            result[e]=0j;continue
        anchor=v if w==1 else w
        positions=FIXED.copy()
        positions[1]=positions[anchor]
        d=INC@positions
        assert all(abs(d[i])>0 for i in range(len(d)) if i!=e)
        vals=[]
        for j,z in enumerate(d):
            if j==e:continue
            q=abs(z)**2/L
            value=mp.exp(-q)/z
            if marked==j:
                value*=((1+q)/z)
            vals.append(value)
        result[e]=complex(-FREE[e]*mp.exp(SRC*positions[anchor])*mp.fprod(vals))
    return result


if __name__=="__main__":
    mp.mp.dps=45
    L=0.9
    for marked in (None,1):
        analytic=exact_lower(L,marked)
        print("mark",marked,"exact UV sum",sum(analytic.values()))
        discrepancies=[]
        for eps in (0.12,0.027,0.006,0.0015):
            low=signed_faces(eps,L,15,False,marked)
            top=signed_faces(eps,L,15,True,marked)
            stokes=abs(sum(low.values())-sum(top.values()))
            limit=max(abs(low[g]-analytic[g]) for g in low)
            discrepancies.append(limit)
            print(eps,"Stokes quadrature error",stokes,"max literal face versus exact limit",limit)
            assert stokes<6e-4
        assert discrepancies[-1]<discrepancies[0]/30
