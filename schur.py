"""Second covering proof. Vacuum complement estimate and direct Weyl recurrence."""
from flint import arb as R, acb as C, acb_mat as M,ctx
from functools import lru_cache
if not __debug__:raise ValueError('enable assertions')
ctx.prec=256
n=30
unit=R('1.0136400936343998')
a=(4*R.pi()/R(3).sqrt()).sqrt()
rt=[R(i).sqrt() for i in range(2*n)]
@lru_cache(None)
def mat(j,l):
    z=C(a*(2*j+l)/2,a*rt[3]*l/2)
    row=[C((-abs(z)**2/2).exp())]
    for k in range(1,2*n):row.append(-z.conjugate()*row[-1]/rt[k])
    out=row[::2]
    for i in range(1,2*n-1):
        row=[(z*c+(rt[k]*row[k-1] if k else 0))/rt[i] for k,c in enumerate(row)]
        if i%2==0:out+=row[::2]
    return M(n,n,out)
dirs=[(1,0),(0,1),(-1,1)]
def add(x,y,sgn=1):
    return x[0]+sgn*y[0],x[1]+sgn*y[1]
V=[mat(*d)*2 for d in dirs]
P={(i,j):2*(mat(*add(d,e))+mat(*add(d,e,-1))) for i,d in enumerate(dirs) for j,e in enumerate(dirs) if i<=j}
def dot(x,y):return (x.conjugate().transpose()*y)[0,0].real
def check(x,y):
    f=(1-x*x-y*y).sqrt()
    c=[R('.173')-R('.32')*t for t in (x,(rt[3]*y-x)/2,(-rt[3]*y-x)/2)]
    assert all(t>0 for t in c) and 2*sum(c)<R('1.04')
    A=sum((w*p for w,p in zip(c,V)),M(n,n))
    A2=sum(((1 if i==j else 2)*c[i]*c[j]*m for (i,j),m in P.items()),M(n,n))

    T=M(n,n)
    for j in range(n):
        T[j,j]=4*j+1
        if j:
            T[j,j-1]=C(x,y)*rt[2*j]*rt[2*j-1]
            T[j-1,j]=T[j,j-1].conjugate()
    F=A+T
    I=range(1,n-1)
    Q=M(n-2,n-2,[F[i,j]-((unit*f) if i==j else 0) for i in I for j in I])
    u=M(n,1,[1]+(Q.inv()*M(n-2,1,[-F[i,0] for i in I])).mid().entries()+[0])
    # For z = alpha*u + v, vacuum coefficient of v zero
    J=dot(u,u)
    E=dot(u,F*u)
    G=dot(T*u,T*u+2*(A*u))+dot(u,A2*u)
    def certify(t):
        r=(x*x+y*y).sqrt()
        gap=5*(1-r)-R('1.04')-t
        assert gap>0 and 3*f-R('1.04')>t
        val=G-2*t*E+t*t*J-abs((F*u)[0,0]-t)**2
        assert val>=0
        return E-t*J-val/gap
    return certify

def run():
    q=11
    radii=[R('.0095')*(R('.518')/R('.0095'))**(R(i)/28) for i in range(29)]
    assert radii[-1]*(R.pi()/(6*q)).cos()>R('.51')
    old=None
    gap=R(1)
    for r in radii:
        cur=[]
        for k in range(q+1):
            t=R.pi()*k/(3*q)
            x,y=-r*t.cos(),-r*t.sin()
            cur.append((x,y,check(x,y)))

        if old:
            for k in range(q):
                a=(prev+r)/2
                t=R.pi()*(2*k+1)/(6*q)
                for x,y,f in old[k:k+2]+cur[k:k+2]:
                    level=unit*(1+a*(x*t.cos()+y*t.sin()))/(1-a*a).sqrt()
                    test=f(level)
                    assert test>0,(r,k,test)
                    gap=gap.min(test.lower())
        old,prev=cur,r
    print('direct vacuum Schur',29*(q+1),'vertices,',28*q,'cells',gap.str(12))

if __name__=='__main__':run()
