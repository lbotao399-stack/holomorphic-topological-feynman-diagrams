import numpy as np
from scipy.special import gammaincinv, gamma, kv, sici
from scipy.stats import qmc
from math import pi

cases=[
 ((2.5,1.5,1.5,1.5),2*pi/3,1,(1,1),False),
 ((1.5,1.,1.5,1.5,1.5),pi,1,(-1,-1),True),
 ((2.,.5,1.5,1.5,1.5),pi,-1,(1,-1),True),
]
def estimate(m,seed,p=pi/3,q=pi/2):
 T=0
 for alpha,bet,wx,(sx,sy),has_minus in cases:
    rng=qmc.Sobol(len(alpha),scramble=True,seed=seed).random_base2(m)
    raw=gammaincinv(alpha,rng)
    Wt=raw/raw.sum(axis=1)[:,None]
    for se in [-1,1]:
      G=np.array([[-1,0]]+([[1,0]] if has_minus else [])+[[0,-1],[1,-se],[0,1]],dtype=float)
      h=np.array([1]+([1] if has_minus else [])+[1,0,1],dtype=float)
      M=np.einsum('ni,ia,ib->nab',Wt,G,G)
      Mi=np.linalg.inv(M)
      det=np.linalg.det(M)
      mu=-np.einsum('nab,nb->na',Mi,(Wt*h)@G)
      residual=h+mu@G.T
      aa=np.sum(Wt*residual**2,axis=1)
      P=np.sum(Wt[:,:-3],axis=1)
      Q=Wt[:,-3]+Wt[:,-1]
      j=Wt[:,-2]
      Delta=P*Q+j*(P+Q)
      A=((Q-j/2)*(-1.5*P-.5*j)+(Q+j)*j/6)/Delta**2
      B=((-1.5*P-.5*j)**2+j*j/6)/Delta**2
      # last polynomial L3 = A z_e + (A-B) z_b
      lin=np.empty((len(Wt),3,2))
      lin[:,0,:]=[-sx,0]; lin[:,1,:]=[-sy,0]
      lin[:,2,0]=B; lin[:,2,1]=-A*se
      offs=np.column_stack((np.ones(len(Wt)),np.ones(len(Wt)),A-B))
      h0=offs+np.einsum('nla,na->nl',lin,mu)
      cov=np.einsum('nla,nab,nmb->nlm',lin,Mi,lin)/2
      for ps in [-p,p]:
        kap=np.array([ps,q])
        shift=np.einsum('nab,b->na',Mi,kap)
        bb=(shift@kap)/4
        h1=.5j*np.einsum('nla,na->nl',lin,shift)
        coeff=[np.prod(h0,axis=1),np.zeros(len(Wt),complex),np.zeros(len(Wt),complex),np.prod(h1,axis=1)]
        for i,jj,k in [(0,1,2),(0,2,1),(1,2,0)]:
          coeff[1]+=h1[:,i]*h0[:,jj]*h0[:,k]+cov[:,i,jj]*h0[:,k]
          coeff[2]+=h0[:,i]*h1[:,jj]*h1[:,k]+cov[:,i,jj]*h1[:,k]
        radial=sum(coeff[d]*2*(bb/aa)**((2-d)/2)*kv(2-d,2*np.sqrt(aa*bb)) for d in range(4))
        T+= -bet*wx*se*np.prod(gamma(alpha))/gamma(sum(alpha))*np.imag(np.exp(1j*(mu@kap))*radial/(Delta*np.sqrt(det))).mean()
 return T
for m in [12,15]:
 print(m,[estimate(m,s) for s in [5,21,101]],flush=True)
