"""Exterior signs, local weight inequalities and supported transgression."""
import json
from itertools import product


def sign(k):
    return (-1)**k


def exterior():
    # slots 0..4 are tau. 5..9 multiply translation tests.
    # One extra exterior slot realizes an odd operator squaring to -L_v.
    v = (2,-3,5,7,-1)
    fields = (3,6,-2,-7,11)
    scalar = sum(x*y for x,y in zip(v,fields))
    assert scalar

    def combine(*pieces):
        z = {}
        for part in pieces:
            for k,c in part.items():
                z[k] = z.get(k,0)+c
        return {k:c for k,c in z.items() if c}

    def act(a, i, insert=True, coef=1):
        bit = 1<<i
        return {k^bit:coef*c*sign((k&(bit-1)).bit_count())
                for k,c in a.items() if bool(k & bit) != insert}

    def conjugate(a, direction):
        # exp(direction R) as product of commuting even factors.
        for i in range(5):
            a = combine(a,act(act(a,5+i),i,coef=direction))
        return a

    def differential(a, after=False):
        pieces=[act(a,10),act(a,10,False,-scalar)]
        for i in range(5):
            pieces.extend((act(a,i,False,v[i]),act(a,i+5,False,fields[i])))
            pieces.append(act(a,i+5,coef=v[i]) if after else act(a,i,coef=fields[i]))
        return combine(*pieces)

    total = 0
    for k in range(1<<11):
        a={k:1}
        assert not differential(differential(a))
        assert conjugate(differential(conjugate(a,1)),-1) == differential(a,True)
        total += 1
    return total


def supports():
    def factor(mask):
        k = mask.bit_count()
        return sign(k*(k+1)//2+sum(i+1 for i in range(10) if (mask>>i)&1))

    full = (1<<10)-1
    checks=0
    for mask in range(1<<10):
        for i in range(10):
            b=1<<i
            if not b & mask:
                continue
            # Čech and coefficient boundary to the same ordered monomial.
            incoming = factor(mask^b)*sign((mask&(b-1)).bit_count())
            internal = factor(mask)*sign(mask.bit_count()+((full^mask)&(b-1)).bit_count())
            assert incoming+internal==0
            checks += 1
    assert factor(0)==factor(full)==1
    return checks


def puncture():
    checked=0
    closest=None
    for d,D,j,a in product(range(9,41),range(2,101),range(3),range(7)):
        # Clear the denominator in the principal weight equation.
        r,rem=divmod(6*D-12-3*j+a,3)
        if rem:
            continue
        length=d+5*D-10+a-2*r-j
        # Fill translations, linear fields, and all positive orders greedily.
        # Order k contributes k+2 independent Hamiltonian vector fields.
        left=r+2
        if left<0:
            continue
        upper=5
        for k in range(2,r+4):
            count=min(left//(k-1),k+2)
            upper+=count
            left-=count*(k-1)
        assert upper<=5+(r+6)//2
        assert length>upper
        key = (length-upper,d,D,j,a,r,length,upper)
        closest=min(closest,key) if closest else key
        checked+=1
    return dict(checked=checked,closest=closest)


if __name__ == '__main__':
    print(json.dumps(dict(exterior=exterior(),transgression=supports(),
                          puncture=puncture()),indent=2))
