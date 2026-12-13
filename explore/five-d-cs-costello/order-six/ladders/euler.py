"""Compute the oriented nested-ladder form in the sheared frame over Q."""
from functools import cache
from flint import fmpq_mpoly_ctx

R = fmpq_mpoly_ctx.get('a,b,x,y,v,X,Y,V,K,J'.split(','))
a,b,x,y,v,X,Y,V,K,J = R.gens()
c = 1-a-b
one = R.constant(1)
zero = R.constant(0)


def wedge(*forms):
    if len(forms)==1:
        return forms[0]
    u,w = forms[:2]
    out = {}
    for s,p in u.items():
        for t,q in w.items():
            if s&t:
                continue
            sign = 1
            k = t
            while k:
                z = k&-k
                if (s//z).bit_count()%2:
                    sign = -sign
                k -= z
            out[s|t] = out.get(s|t,zero)+sign*p*q
    value = {s:p for s,p in out.items() if p}
    return wedge(value,*forms[2:]) if len(forms)>2 else value


def add(*forms):
    out = {}
    for f in forms:
        for s,p in f.items():
            out[s] = out.get(s,zero)+p
    return {s:p for s,p in out.items() if p}


def scale(q,f):
    return {s:q*p for s,p in f.items() if p}


def d(i):
    return {1<<i:one}


def coefficient():
    # Indices 0,1 are endpoints, 2,3 are intermediate loops and 4,5
    # are outer loops. Rows are divided by m_i,n_i,1 respectively.
    # The two du factors are forced, so entries with a redundant du
    # in a different row can be omitted after forming the connection.
    da,db,dx,dy,dv,dX,dY,dV,du,dU = [d(i) for i in range(10)]
    A = [a,b]
    T = [x,X]
    H = [y,Y]
    S = [v,V]
    P = [K,J]
    Ginv = [[a*(1-a),-a*b],[-a*b,b*(1-b)]]
    dc = scale(-1,add(da,db))
    L = x*y*K+X*Y*J
    horizontal = []
    dL = add(scale(y*K,dx),scale(x*K,dy),scale(Y*J,dX),scale(X*J,dY))
    # For row i multiply further by denominators D[i], clearing
    # all fractions. Endpoint diagonal contractions are added explicitly
    # below. Two off-diagonal entries from the same endpoint have zero wedge.
    D = [None]*6
    B = [[{} for j in range(6)] for i in range(6)]
    for i,(dt,dh,ds,de,dq) in enumerate(((dx,dy,dv,du,da),(dX,dY,dV,dU,db))):
        t,h,s,q,p = T[i],H[i],S[i],A[i],P[i]
        w = 1-s
        D[i] = t*h*q*w
        D[i+2] = h*q*s*w
        D[i+4] = q*q*c*c*s*w
        # Keep the endpoint diagonal separately. It pairs with the
        # endpoint column of a non-endpoint row via the inverse m_i.
        B[i][i] = add(scale(h*q*w,dt),scale(t*q*w,dh),
                      scale(-t*h*w,dq),scale(t*h*q,ds))
        B[i][i+2] = scale(D[i],de)
        B[i][i+4] = scale(-w*D[i],de)
        B[i+2][i+2] = add(scale(q*s*w,dh),scale(-h*s*w,dq),
                          scale(h*q*(2*s-1),ds))
        B[i+2][i+4] = scale(-D[i+2],ds)
        B[i+4][i+2] = scale(-q*c*c*h,ds)
        for j in (0,1):
            B[i+4][j+4] = scale(-q*q*s*w,dc)
        B[i+4][i+4] = add(B[i+4][i+4],scale(-c*c*s*w,dq))
        horizontal.extend([add(scale(s*p,dt),scale((1-h)*t*p+q*L,ds)),
                           add(scale(L,dq),scale(q,dL),scale(-h*p,dt),scale(-t*p,dh))])
    # Right multiply each normalized dM row by M^{-1}. Only columns
    # for the middle two loops carry denominators h. An endpoint
    # diagonal entry contracts with the transposed endpoint shear.
    E = {}
    for i in range(6):
        for j in range(i+1,6):
            terms = []
            for k in range(2):
                terms.append(scale(A[k]*S[k]*(1-S[k])*H[1-k],
                                   wedge(B[i][k+2],B[j][k+2])))
                for l in range(2):
                    terms.append(scale(y*Y*Ginv[k][l],wedge(B[i][k+4],B[j][l+4])))
            if i<2 and j in (i+2,i+4):
                # m_i cancels the inverse metric. For middle row j,
                # the remaining multiplier is D[j]/n_i.
                q,s,w = A[i],S[i],1-S[i]
                coefficient = (q*s*w)**2 if j==i+2 else -w*D[j]
                terms.append(scale(y*Y*coefficient,wedge(B[i][i],d(8+i))))
            E[i,j] = add(*terms)

    @cache
    def pf(indices):
        if not indices:
            return {0:one}
        return add(*(scale((-1)**(j-1),wedge(E[indices[0],indices[j]],
                   pf(indices[1:j]+indices[j+1:]))) for j in range(1,len(indices))))

    # Multiply by the reduced horizontal form.
    result = wedge(*horizontal,pf(tuple(range(6))))
    assert set(result)=={1023}
    numerator = result[1023]
    # Undo the row scalings, retain the two m_i from the endpoint rows,
    # and postpone the square roots to the scalar beta integrals.
    numerator *= y*Y
    denominator = (y*Y)**3*a*b*v*V*(1-v)*(1-V)
    for q in D:
        denominator *= q
    common = numerator.gcd(denominator)
    return numerator//common,denominator//common


if __name__=='__main__':
    num,den = coefficient()
    print('numerator',num.factor())
    print('denominator',den.factor())
