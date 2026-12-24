from fractions import Fraction as F

def cosh_of_log(x):
    return (x+1/x)/2

def scores(u,v):
    m=[F(1),u,u*v]
    ans=[]
    for i,j,k in ((0,1,2),(1,0,2),(2,0,1)):
        y=m[k]/m[j]; x=m[i]**2/(m[j]*m[k])
        ans.append(cosh_of_log(y**3)-cosh_of_log(x)*cosh_of_log(y**2))
    return ans
U=scores(F(1),F(2))
assert U[0]==U[1] and U[0]/(-U[2])==F(5,4)
U=scores(F(33,32),F(2))
assert U[2]<0 and min(U[0]+U[2],U[1]+U[2])==F(281410871,2355167232)>0
print('exact coincident and distinct finite axial benchmark margins passed')
