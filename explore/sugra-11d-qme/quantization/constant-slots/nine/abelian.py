"""Degree-nine annihilator for six divergence-free adjoint fields."""
from itertools import combinations
from math import comb
from flint import nmod_mat

def monomials(n, degree):
    for cuts in combinations(range(degree+n-1),n-1):
        yield tuple(j-i-1 for i,j in zip((-1,*cuts), (*cuts,degree+n-1)))

def check(n, degree, prime):
    columns = {m:i for i,m in enumerate(monomials(n, degree))}
    matrix = nmod_mat(2*comb(n+degree-2,n), len(columns), prime)
    index = 0
    for m in range(2, degree+1):
        for power in monomials(n, degree-m):
            for row in ([1]*n, range(1,n+1)):
                for i,c in enumerate(row):
                    exponent = power[:i]+(power[i]+m,)+power[i+1:]
                    matrix[index,columns[exponent]] = c
                index += 1
    assert index == matrix.nrows()
    rank = matrix.rank()
    print(n, degree, prime, index, matrix.ncols(), rank, flush=True)
    assert rank == matrix.ncols()

if __name__ == '__main__':
    for prime in (1009,1013):
        for n,degree in ((2,3),(3,4),(4,6),(5,8),(6,9)):
            check(n, degree, prime)
