from sympy import Poly, symbols

r,t,C,X0,Y0,X1,Y1 = variables = symbols("r t C X0 Y0 X1 Y1")
p = (t-r-1)/2
L0, L1 = (X0+1-Y0)/2, (X1+1-Y1)/2
primitive = (
    (X0+r+2*p*L0, (1,0,1)),
    (X1+r+2*p*L1, (0,1,1)),
    (X0-L0**2, (2,0,0)),
    (X1-L1**2, (0,2,0)),
    ((X0+X1-C)/2-L0*L1, (1,1,0)),
    (r-p**2, (0,0,2)),
)
for expression, budget in primitive:
    for (i,j,c,x0,y0,x1,y1), coeff in Poly(expression,*variables).terms():
        grade = (c+x0+y0,c+x1+y1,i+j)
        assert coeff and all(a<=b for a,b in zip(grade,budget))
print("All six primitive support bounds pass exactly.")
