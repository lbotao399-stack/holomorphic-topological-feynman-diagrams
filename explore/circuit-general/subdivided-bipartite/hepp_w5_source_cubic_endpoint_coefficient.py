"""Cheap sparse endpoint-fourth coefficient for the exact W5 cubic archive."""
import hashlib, json, sys
from fractions import Fraction as F
from math import factorial, prod
import numpy as np
from hepp_w5_source_cubic_physical_runner import integer_transport,pole_table

TAG="cubic-S-plus-tA-source-20261221"
def coefficient(st,co,z=14):
    assert z==14
    table,L=pole_table(z)
    Z=0
    matches=0
    for lo in range(0,len(st),32768):
        W=st[lo:lo+32768]
        a=W[:,1:5].astype(np.int16); k=W[:,5:10].astype(np.int16)-1
        g=2*a-15+k[:,:4]+k[:,1:]
        d=np.column_stack((np.cumsum(g[:,::-1],axis=1)[:,::-1],np.zeros(len(k),dtype=np.int16)))
        c=np.arange(-14,15,dtype=np.int16)[None,:,None]-d[:,None,:]
        r=c-z
        p=np.sum((np.abs(c)<=k[:,None,:])&(((c+k[:,None,:])&1)==0),axis=2,dtype=np.uint8)
        q=np.sum((np.abs(r)<=k[:,None,:])&(((r+k[:,None,:])&1)==0),axis=2,dtype=np.uint8)
        rows,ts=np.nonzero((p>0)&(q>0))
        assert np.all(p[rows,ts]==1) and np.all(q[rows,ts]==1)
        if not len(rows):continue
        ks,ds,ws=integer_transport(W[rows],co[lo+rows])
        assert np.array_equal(ds,d[rows])
        cs=ts[:,None]-14-ds
        assert np.all(np.abs(cs)<=14-ks)
        Z+=sum(ws*np.prod(table[ks,cs+14],axis=1))
        matches+=len(rows)
    s0=480*prod(range(1,16,2))**5
    lam=F(15,2); x0=F(z,2)
    angular=lam**4*x0*prod(x0+j-lam for j in range(1,15))/factorial(14)
    residue=-F(Z,2)*angular*F(prod(range(1,14,2))**5,s0*L**5)
    y=z*z; Drest=y*y*prod((y-j*j)**(5 if j%2==0 else 3) for j in range(1,15) if j!=z)
    D0=s0*2**14*factorial(14)
    out=D0*4*z*Drest*residue
    assert out.denominator==1
    return int(out),residue,matches

if __name__=="__main__":
    p,h=sys.argv[1:]
    with open(p,"rb") as stream: sha=hashlib.file_digest(stream,"sha256").hexdigest()
    assert sha==h
    with np.load(p,allow_pickle=False) as f:
        assert str(f["source_tag"])==TAG
        v,r,m=coefficient(f["states"],f["coef"])
    assert m==197988
    print(json.dumps({"source_tag":TAG,"state_sha256":sha,"Y":196,
        "P_coefficient_(y-196)^4":str(v),"x_residue_at_7":str(r),"collisions":m},indent=2))
