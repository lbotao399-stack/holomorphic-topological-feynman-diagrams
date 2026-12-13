"""Recover class sums of every level-36 permutation weight by character theory."""
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
import gzip
import json
from math import factorial, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
LIFT = HERE.parents[1]/"explore/twisted-holography-N4/finiteN_k2/stable-lift/level36-explicit"


def check(b, msg):
    if not b:
        raise ArithmeticError(msg)


def partitions(n, max_part=None):
    if not n:
        yield ()
        return
    for x in range(min(n,max_part or n),0,-1):
        for rest in partitions(n-x,x):
            yield (x,)+rest


def remove(shape):
    for i,x in enumerate(shape):
        if i+1==len(shape) or shape[i+1]<x:
            yield shape[:i]+((x-1,) if x>1 else ())+shape[i+1:]


@cache
def dimension(shape):
    if not shape:
        return 1
    return sum(dimension(mu) for mu in remove(shape))


@cache
def numerator_trace(shape):
    if sum(shape)>9:
        return sum(numerator_trace(mu) for mu in remove(shape))
    return dimension(shape)*prod(2+j-i for i,x in enumerate(shape) for j in range(x))


@cache
def character(shape, cycles):
    # Remove a power sum from the alternant coefficient. Only a single
    # exponent changes. Equal exponents kill the alternating polynomial.
    if not cycles:
        check(not shape,"Empty cycle list")
        return 1
    if cycles[0]==1:
        return dimension(shape)
    size = len(shape)
    a = [s+size-i-1 for i,s in enumerate(shape)]
    value = 0
    for i,b in enumerate(a):
        k = b-cycles[0]
        if k<0 or k in a:
            continue
        shifted = a.copy()
        shifted[i] = k
        sign = (-1)**sum(j>k for j in a[i+1:])
        shifted.sort(reverse=True)
        lam = tuple(b-size+i+1 for i,b in enumerate(shifted) if b>size-i-1)
        value += sign*character(lam,cycles[1:])
    return value


def orbit(key,n,h):
    cycles = []
    word = []
    count = 0
    for j in range(n-1,-1,-1):
        digit = (key>>(2*j)) & 3
        count += digit>>1
        word.append(digit>>1)
        if digit&1:
            check(word==min(word[j:]+word[:j] for j in range(len(word))), "Cycle rotation")
            cycles.append(tuple(word))
            word = []
    check(not word and count==h and key < 4**n, "Marking or bit length")
    check(sorted(cycles,key=lambda w:(len(w),w))==cycles, "Cycle order")
    stabilizer = 1
    for w,r in Counter(cycles).items():
        rotations = sum(w==w[j:]+w[:j] for j in range(len(w)))
        stabilizer *= factorial(r)*rotations**r
    size,rem = divmod(factorial(9)*factorial(h),stabilizer)
    check(rem==0,"Stabilizer size")
    return tuple(sorted(map(len,cycles),reverse=True)),size


def verify():
    inverse = LIFT/"coloured-inverse.txt.gz"
    rows = json.loads((LIFT/"coherent-words.json").read_text())["stored_records"]
    output = []
    with gzip.open(inverse,'rt') as stream:
        for h in range(10):
            n = 9+h
            y,j,scale,records = map(int, next(stream).split())
            check((y,j)==(9,h) and scale>0,"Column")
            unweighted,weighted = Counter(),Counter()
            seen = set()
            for _ in range(records):
                key,c = map(int,next(stream).split())
                check(c>0 and key not in seen,"Coefficient or duplicate")
                seen.add(key)
                cycle,size = orbit(key,n,h)
                unweighted[cycle] += size
                weighted[cycle] += c*size
            types = list(partitions(n))
            check(sum(unweighted.values())==factorial(n), "Incomplete enumeration")
            check(sum(dimension(lam)**2 for lam in types)==factorial(n),"Dimension sum")
            classes = []
            for cycle in types:
                z = prod(x**m*factorial(m) for x,m in Counter(cycle).items())
                check(unweighted[cycle]*z==factorial(n),("Cycle population",cycle))
                classes.append([cycle,unweighted[cycle],weighted[cycle]])
            for lam in types:
                trace = sum(weighted[t]*character(lam,t) for t in types)
                denominator = prod(18+i-j for i,b in enumerate(lam) for j in range(b))
                check(trace*denominator==scale*numerator_trace(lam),("Trace",h,lam))
            mass = Fraction(sum(weighted.values()),scale)
            check(mass==Fraction(factorial(10)*factorial(18-n),factorial(18)),"Mass")
            output.append(dict(column=h, marked_classes=records, character_identities=len(types),
                population=factorial(n), total_weight=str(mass), word_records=rows[h],
                summands_before_correction=rows[h]*factorial(n),
                class_sha256=sha256(json.dumps(classes,separators=(',',':')).encode()).hexdigest()))
            character.cache_clear()
        check(not stream.read(),"Trailing data")
    return dict(source_sha256=sha256(inverse.read_bytes()).hexdigest(),columns=output,
                characters=sum(r["character_identities"] for r in output),
                marked_classes=sum(r["marked_classes"] for r in output),
                summands_before_correction=sum(r["summands_before_correction"] for r in output))


if __name__=="__main__":
    print(json.dumps(verify(),indent=2))
