#!/usr/bin/env python3
"""Bounded streamed GF(2) lower bound for q15/2 shift-only positive columns."""
from k5_q15_geometry import enumeration,orbit,INC

from math import gcd
from collections import Counter
from hashlib import sha256
import k5_q7 as base
def deficits(a,n):return tuple(sum(a[i] for i in group)-n for group in INC)
def stream_positive(n,cap):
    U=sorted(a for a in enumeration(n) if min(deficits(a,n))>0)
    ix={a:i for i,a in enumerate(U)}
    source=sorted((a for a in enumeration(n-2) if min(deficits(a,n-2))>=0),
                  key=lambda a:(-deficits(a,n-2).count(0),a))
    B={};S=[];h=sha256()
    examined=0;occ=0;work=0
    for row,a in enumerate(source):
        encoded=[]
        for C in base.COTREES:
            k=ix.get(orbit(tuple(x+(i in C) for i,x in enumerate(a))))
            if k is not None:encoded.append((C,k))
        if not encoded:continue
        examined+=1
        H=Counter(i for C,i in encoded)
        use=[H]+[Counter(i for C,i in encoded if j in C) for j in range(10)]
        for j,R in enumerate(use):
            if not R:continue
            occ+=1
            g=gcd(*R.values())
            r=tuple(sorted((i,c//g) for i,c in R.items()))
            x=sum(1<<i for i,c in r if c&1)
            while x:
                bit=x&-x;k=bit.bit_length()-1
                if k in B:
                    x^=B[k];work+=1
                else:
                    B[k]=x;S.append((a,j-1))
                    p=''.join(map(str,a))+'\t'+str(j-1)+'\t'+str(g)+'\t'
                    h.update((p+','.join(f"{i}:{c}" for i,c in r)+'\n').encode())
                    if len(S)%1000==0:print("progress",row,len(S),occ,work,flush=True)
                    break
            if work>=cap or len(S)==len(U):
                print("STOP",n,len(U),len(S),examined,occ,work,len(source),row,h.hexdigest(),flush=True)
                return len(S),len(U),False
    print("EXHAUSTED",n,len(U),len(S),examined,occ,work,len(source),h.hexdigest(),flush=True)
    return len(S),len(U),True
if __name__=="__main__":
    assert stream_positive(15,6000000)==(8615,15998,False)
