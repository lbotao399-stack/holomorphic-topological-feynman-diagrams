#!/usr/bin/env python3
"""Deterministic full q15/2 positive-deficit shift rank using binary lifts."""
from k5_q15_geometry import enumeration,orbit,INC
"""Bounded exact low-memory block-bucket GF(2) rank of positive K5 shifts."""
from collections import defaultdict,Counter
from hashlib import sha256
from math import gcd
from resource import getrusage,RUSAGE_SELF
from time import monotonic
import signal
import sys
import k5_q7 as base

START=monotonic()
def report():
    return round(monotonic()-START,2),getrusage(RUSAGE_SELF).ru_maxrss

def deficits(a,n):
    return tuple(sum(a[i] for i in g)-n for g in INC)

def data(n):
    cols=sorted(a for a in enumeration(n) if min(deficits(a,n))>0)
    ix={a:i for i,a in enumerate(cols)}
    source=sorted((a for a in enumeration(n-2) if min(deficits(a,n-2))>=0),
             key=lambda a:(-deficits(a,n-2).count(0),a))
    return cols,ix,source

def coefficients(a,ix):
    C=[]
    for cot in base.COTREES:
        i=ix.get(orbit(tuple(x+(k in cot) for k,x in enumerate(a))))
        if i is not None:C.append((cot,i))
    if not C:return
    rows=[Counter(i for cot,i in C)]
    rows.extend(Counter(i for cot,i in C if j in cot) for j in range(10))
    for j,r in enumerate(rows):
        if r:
            g=gcd(*r.values())
            yield j,tuple(sorted((i,x//g) for i,x in r.items()))

def binaryrows(n,ix,source,width):
    bucket=defaultdict(list)
    seen=set()
    stats=Counter()
    for i,a in enumerate(source):
        for j,r in coefficients(a,ix):
            stats["nonempty"]+=1
            x=sum(1<<k for k,c in r if c&1)
            if not x:stats["zero mod 2"]+=1;continue
            if x in seen:stats["duplicate mod 2"]+=1;continue
            assert len(seen)<120000
            seen.add(x)
            b=((x&-x).bit_length()-1)//width
            bucket[b].append((x,11*i+j))
    print("BUILD",n,len(ix),len(source),dict(stats),"distinct",len(seen),report(),flush=True)
    return bucket

def factor(bucket,N,width,budget):
    P={};chosen=[];work=0
    low=(1<<width)-1
    for b in range((N+width-1)//width):
        pack=bucket.pop(b,[])
        if not pack:continue
        c=b*width;mask=low<<c
        table={0:0};local=[];used=set()
        for j,(x,tag) in enumerate(pack):
            m=(x&mask)>>c
            if m in table:continue
            r=x
            for bit,q in local:
                if r&bit:r^=q
            y=r&mask;bit=y&-y
            assert bit
            local.append((bit,r))
            P[bit.bit_length()-1]=r
            chosen.append(tag);used.add(j)
            off=y>>c
            table.update({old^off:x^r for old,x in table.items()})
            if len(table)==1<<width:break
        for j,(x,tag) in enumerate(pack):
            if j in used:continue
            x^=table[(x&mask)>>c]
            work+=1
            if x:
                new=((x&-x).bit_length()-1)//width
                assert new>b
                bucket[new].append((x,tag))
        if b%200==0 or work>=budget:
            print("STEP",b,len(P),work,report(),flush=True)
        if work>=budget:
            return P,chosen,work,False
    return P,chosen,work,True

def tagdigest(source,tags):
    h=sha256()
    for tag in tags:
        i,j=divmod(tag,11)
        h.update((''.join(map(str,source[i]))+"\t"+str(j-1)+"\n").encode())
    return h.hexdigest()

def main(n,width=8,budget=12000000):
    def alarm(signum,frame):raise TimeoutError("bounded q15 wall budget reached")
    signal.signal(signal.SIGALRM,alarm)
    signal.alarm(170)
    try:
        U,ix,L=data(n)
        bucket=binaryrows(n,ix,L,width)
        P,S,w,done=factor(bucket,len(U),width,budget)
        print("FINAL",n,len(U),len(P),w,"exhausted",done,"sha",tagdigest(L,S),report(),flush=True)
    except TimeoutError as e:
        print("STOP",str(e),report(),flush=True)
        return None
    finally:signal.alarm(0)
    return len(P),len(U),done


import numpy as np
from array import array
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

def gather(n,ix,L):
    R={};cnt=0
    for i,a in enumerate(L):
        for j,r in coefficients(a,ix):
            cnt+=1
            x=sum(1<<z for z,v in r if v&1)
            if x:
                R.setdefault(x,11*i+j)
            if len(R)>120000:raise ArithmeticError("row memory cap")
    records=sorted(R.items(),key=lambda a:(a[0].bit_count(),a[1]))
    print("gathered",len(records),cnt,report(),flush=True)
    return records

def structural(rows,N):
    ptr=[0];inds=array('i')
    for x,_ in rows:
        while x:
            u=x&-x;inds.append(u.bit_length()-1);x^=u
        ptr.append(len(inds))
    B=csr_matrix((np.ones(len(inds),dtype=np.int8),np.asarray(inds,dtype=np.int32),
        np.asarray(ptr,dtype=np.int64)),shape=(len(rows),N))
    m=maximum_bipartite_matching(B,perm_type="column")
    selected=np.flatnonzero(m>=0)
    print("matching",len(selected),"entries",len(inds),report(),flush=True)
    return selected

def factor_packed(rows,N,width=10,wordbudget=8000000000):
    nword=(N+63)//64
    assert len(rows)*nword*8 <= 225*1024**2
    M=np.empty((len(rows),nword),dtype='<u8')
    for i in range(0,len(rows),1024):
        sub=rows[i:i+1024]
        raw=b''.join(x.to_bytes(8*nword,'little') for x,tag in sub)
        M[i:i+len(sub)]=np.frombuffer(raw,dtype='<u8').reshape(-1,nword)
    active=np.arange(len(rows),dtype=np.int32);P={};S=[];work=0
    low=(1<<width)-1
    for c in range(0,N,width):
        if not len(active):break
        W,s=divmod(c,64)
        v=M[active,W]>>np.uint64(s)
        if s+width>64 and W+1<nword:
            v|=M[active,W+1]<<np.uint64(64-s)
        v=(v&np.uint64(low)).astype(np.uint16)
        chosen=[];seen={0}
        for j in np.flatnonzero(v):
            z=int(v[j])
            if z in seen:continue
            chosen.append(int(j));seen.update({t^z for t in seen})
            if len(seen)==1<<width:break
        if not chosen:continue
        ids=active[chosen]
        tab=np.zeros((1<<width,nword-W),dtype=np.uint64)
        code=np.array([0],dtype=np.int32)
        local=[]
        for j in chosen:
            i=int(active[j]);mask=int(v[j]);tow=mask^code
            tab[tow]=tab[code]^M[i,W:]
            code=np.r_[code,tow]
            x=int.from_bytes(M[i,W:].tobytes(),'little')<<(64*W)
            for sb,z in local:
                if x&sb:x^=z
            bit=x&-x
            assert bit and c<=bit.bit_length()-1<c+width
            P[bit.bit_length()-1]=x;local.append((bit,x));S.append(rows[i][1])
        u=np.ones(len(active),dtype=bool);u[chosen]=False
        indices=np.flatnonzero(u&(v!=0))
        for z in range(0,len(indices),512):
            kk=indices[z:z+512];ii=active[kk]
            M[ii,W:]=M[ii,W:]^tab[v[kk]]
            work+=len(ii)*(nword-W)
        active=active[u]
        if c%1000==0 or work>=wordbudget:
            print("pack step",c,len(P),work,report(),flush=True)
        if work>=wordbudget:return P,S,work,False
    return P,S,work,True

def kernel(P,N):
    seq=sorted(P.items(),reverse=True);free=sorted(set(range(N))-P.keys());out=[]
    for j in free:
        x=1<<j
        for i,z in seq:
            if (x&z).bit_count()&1:x|=1<<i
        out.append(x)
    return free,out

def complete(rows,P,S,N):
    free,X=kernel(P,N)
    if len(free)>192:
        print("border cap",len(free),flush=True)
        return 0,False
    add={}
    n=0
    for a,tag in rows:
        b=sum(((a&x).bit_count()&1)<<j for j,x in enumerate(X))
        while b:
            y=b&-b;k=y.bit_length()-1
            if k in add:b^=add[k]
            else:add[k]=b;S.append(tag);break
        n+=1
    print("quotient binary",len(add),"of",len(free),"processed",n,report(),flush=True)
    return len(add),True


def lifting(ix,L,free,X):
    D={};total=0
    nullmask=sum(1<<j for j in free)
    for i,a in enumerate(L):
        for j,r in coefficients(a,ix):
            lo=sum(1<<k for k,v in r if v&1)
            hi=sum(1<<k for k,v in r if v&2)
            z=lo&~nullmask;total+=1
            for k,v in zip(free,X):
                q=(lo&v).bit_count()
                assert not q&1
                if ((q>>1)+(hi&v).bit_count())&1:z|=1<<k
            if z:D.setdefault(z,11*i+j)
            assert len(D)<=120000
    R=sorted(D.items(),key=lambda a:(a[0].bit_count(),a[1]))
    print("lifted rows",len(R),"of",total,report(),flush=True)
    return R

def lifting2(ix,L,free0,X,free1,Y):
    assert len(free1)==len(Y)==1
    k1,y=free1[0],Y[0]
    out={};seen={};total=0
    oldmask=sum(1<<j for j in free0)
    for i,a in enumerate(L):
        for j,r in coefficients(a,ix):
            lo=sum(1<<k for k,v in r if v&1)
            hi=sum(1<<k for k,v in r if v&2)
            th=sum(1<<k for k,v in r if v&4)
            p,q=lo&~oldmask,hi&~oldmask
            for k,z in zip(free0,X):
                l=(lo&z).bit_count()
                assert not l&1
                t=(l>>1)+(hi&z).bit_count()+2*(th&z).bit_count()
                if t&1:p|=1<<k
                if t&2:q|=1<<k
            l=(p&y).bit_count()
            assert not l&1
            bit=((l>>1)+(q&y).bit_count())&1
            z=(p&~(1<<k1))|(bit<<k1)
            tag=11*i+j
            if p in seen and seen[p][0]!=bit:
                a0,j0=divmod(seen[p][1],11);a1,j1=divmod(tag,11)
                print("TWO ROW LIFT CERTIFICATE",''.join(map(str,L[a0])),j0-1,seen[p][0],
                      ''.join(map(str,L[a1])),j1-1,bit,report(),flush=True)
                return None,True
            seen.setdefault(p,(bit,tag))
            total+=1
            if z:out.setdefault(z,tag)
            assert len(out)<=120000
    Z=sorted(out.items(),key=lambda a:(a[0].bit_count(),a[1]))
    print("twice-lifted rows",len(Z),"of",total,report(),flush=True)
    return Z,False

def run(n=15,do_lift=True):
    def alarm(signum,frame):raise TimeoutError("fixed wall cap")
    signal.signal(signal.SIGALRM,alarm);signal.alarm(175)
    try:
        U,ix,L=data(n);N=len(U);rows=gather(n,ix,L)
        P,S,work,done=factor_packed(rows,N)
        del rows
        h0=tagdigest(L,S)
        print("all arithmetic",n,N,len(P),work,done,"sha",h0,report(),flush=True)
        if n==15:
            assert (N,len(P),work,done,h0)==(15998,15930,4284116064,True,"7fa428cd848382476b871b963a10d60514d03674b45bcdfc67bae1e771e1e2f3")
        if done and 0<N-len(P)<=128 and do_lift:
            free,X=kernel(P,N)
            print("free",len(free),free,flush=True)
            assert all(x&sum(1<<j for j in free)==1<<k for x,k in zip(X,free))
            rows=lifting(ix,L,free,X)
            E,T,w,done2=factor_packed(rows,N)
            h1=tagdigest(L,T)
            print("lift arithmetic",n,N,len(E),w,done2,"sha",h1,report(),flush=True)
            if n==15:
                assert (len(E),w,done2,h1)==(15997,4348898513,True,"7150557bec44a59a0254d7e3ee346da104f03217389c36faeaebe18033df3557")
            del rows
            if done2 and N-len(E)==1:
                f2,Y=kernel(E,N)
                print("second free",f2,["".join(map(str,U[j])) for j in f2],flush=True)
                Z,pair=lifting2(ix,L,free,X,f2,Y)
                if pair:
                    print("FULL_Q15_SHIFT_ONLY",N,N,"by second lift two-row certificate",flush=True)
                else:
                    G,W,x,done3=factor_packed(Z,N)
                    h2=tagdigest(L,W)
                    print("second lift arithmetic",n,N,len(G),x,done3,"sha",h2,report(),flush=True)
                    if n==15:
                        assert (len(G),x,done3,h2)==(15998,4356958628,True,"acf524955ec7d05d49ff3b8a325be05f55e7bd551dcd08c54cbe237f3df8c966")
                    if done3 and len(G)==N:print("FULL_Q15_SHIFT_ONLY",N,N,"by second lift factor",flush=True)
    except TimeoutError as e:print("STOP",e,report(),flush=True)
    finally:signal.alarm(0)

if __name__=="__main__":
    run()
