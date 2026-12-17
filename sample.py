from explore import *
def build(N=45,K=4,b=-.43):
    E,u,V,err=center(40,22)
    l=np.arange(N-1)*2
    L=np.diag(np.sqrt((l+1)*(l+2)),k=-1)
    H=np.diag(np.arange(N)*4+1.).astype(complex)
    X=L+L.T+0j
    Y=1j*(L-L.T)
    for p in indices(K):
        for q in orbit(p):
            if q[0]<0 or q[0]==0 and q[1]<0:continue
            M=2*mat(q,N,2)
            H+=V[p]*M
            if p==(1,0):
                X+=b*np.cos(2*np.angle(z(q)))*M
                Y+=b*np.sin(2*np.angle(z(q)))*M
    return E,H,X,Y
def single(x,d=.16):
    from math import exp,factorial
    return d*exp(-x/2)-.006821-sum((d*exp(-x/2))**2*x**n/(factorial(n)*(n-d-.006821)) for n in range(2,66,2))
if __name__=='__main__':
    for x in np.arange(3.,6.2,.2):print('maxsingle',round(x,2),max((single(x,d),d) for d in [.13,.15,.17,.19,.21,.23,.25]))
    for b in [-.28,-.36,-.44,-.52,-.60,-.68]:
        E,H,X,Y=build(45,4,b)
        for t in np.deg2rad([0,30,45,60]):
            print('%5.2f %2d'%(b,round(np.rad2deg(t))),end=' ')
            for r in (.01,.05,.1,.15,.2,.25,.3,.35,.4,.45,.5):
                if r*(np.cos(t)+np.sqrt(3)*np.sin(t))>1.00001:continue
                e=np.linalg.eigvalsh(H-r*(np.cos(t)*X+np.sin(t)*Y))[0]
                print('%6.3f'%((e-E*np.sqrt(1-r*r))/r**2),end=' ')
            print()
