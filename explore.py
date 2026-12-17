"""Floating-point witness search. No rigorous bounds here."""
import numpy as np
from scipy.special import eval_genlaguerre,gammaln
from scipy.optimize import root
from functools import lru_cache
h=4*np.pi/np.sqrt(3)
def norm(p):
    j,k=p
    return j*j+k*k+j*k
def z(p):
    j,k=p
    return np.sqrt(h)*(j+.5*k+1j*np.sqrt(.75)*k)
def rot(p):
    j,k=p
    return -k,j+k
def orbit(p):
    j,k=p
    ps=set()
    for r in (p,(j+k,-k)):
        for t in range(6):
            ps.add(r)
            r=rot(r)
    return sorted(ps)
def indices(K):
    return sorted([(j,k) for j in range(1,K+1) for k in range(j+1) if norm((j,k))<=K],key=norm)
@lru_cache(None)
def mat(p,N,step):
    i=np.arange(N)*step
    a,b=i[:,None],i[None,:]
    d=abs(a-b)
    m=np.minimum(a,b)
    t=h*norm(p)
    u=z(p)
    return (np.exp(-.5*t+.5*(gammaln(m+1)-gammaln(m+1+d))+.5*d*np.log(t))*
            eval_genlaguerre(m,d,t))*np.exp(1j*np.angle(u)*(a-b))
def center(N=25,K=16):
    inds=indices(K)
    vs=np.array([mat(p,N,6).real*len(orbit(p)) for p in inds])
    def fun(x,ev=False):
        P=np.diag(12*np.arange(N)+1)+np.einsum("i,ijk->jk",x,vs)
        val,u=np.linalg.eigh(P)
        y=u[:,0]*np.sign(u[0,0])
        if ev:return val[0],y
        T=vs@y
        J=(T@u[:,1:])/np.sqrt(val[1:]-val[0])
        return T@y,-2*J@J.T
    r=root(fun,np.zeros(len(inds)),jac=True,tol=1e-12)
    E,u=fun(r.x,True)
    return E,u,{p:c for p,c in zip(inds,r.x)},np.linalg.norm(r.fun)
if __name__=="__main__":
    for N,K in [(20,10),(30,16),(40,22),(55,28)]:
        E,u,v,err=center(N,K)
        print(N,K,E,err,sum(len(orbit(p))*abs(v[p]) for p in v))
        print({p:float(c) for p,c in v.items()})
        print(u[::4])
