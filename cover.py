"""Rigorous checks away from the triangular point. No eigenvalue solver."""
from common import *
from math import factorial

E= '1.0136400936343998'
def short():
    d=R(1)/4
    e=R(6821)/10**6
    check(1+2*e>R(E) and (-R(3)).exp()/4>e,'vacuum')
    bound=2*d*d*R(6)**44/factorial(44)
    small=R(1)
    for j in range(270):
        x=R(3)+(R(j).union(R(j+1)))/100
        r=(-x/2).exp()
        test=d*r-e-sum((d*r)**2*x**n/(factorial(n)*(n-d-e)) for n in range(2,44,2))-bound
        check(test>R('0.0003'),'short displacement')
        small=small.min(test.lower())
    r=R(51)/100
    cut=h()*(3-R(3).sqrt()*(4*r*r-1).sqrt())/(4*(1-r*r).sqrt())
    check(cut<R('5.6'),'radius')
    print('short margin',small.str(5),'cut',cut.str(8))

def polynomials():
    V={p:R(c) for a,c in [((1,0),'.173'),((1,1),'-.0015'),((2,0),'-.0027')] for p in orbit(a)}
    X=first()
    Y={p:-R(3)/10*(phase(p)**2).imag for p in X}
    check(sum(map(abs,V.values()))<R('1.07') and R('.173')>R('.3')*R('.52'),'potential norm')
    return V,X,Y

def matrices(n):
    a,b,c=polynomials()
    I,J,K=[kernel(u,n) for u in (a,b,c)]
    for i in range(n):
        I[i,i]+=4*i+1
        if i+1<n:
            d=R((2*i+1)*(2*i+2)).sqrt()
            J[i,i+1]+=d
            J[i+1,i]+=d
            K[i,i+1]-=C(0,d)
            K[i+1,i]+=C(0,d)
    s=[kernel(mul(u,v),n) for u,v in [(a,a),(a,b),(a,c),(b,b),(b,c),(c,c)]]
    return (I,J,K,*s)

def node(x,y,ms):
    I,J,K,aa,ab,ac,bb,bc,cc=ms
    n=I.nrows()
    f=(1-x*x-y*y).sqrt()
    A=I+x*J+y*K
    mat=M(n-2,n-2,[A[i,j]-(R(E)*f if i==j else 0) for i in range(1,n-1) for j in range(1,n-1)])
    b=M(n-2,1,[-A[i,0] for i in range(1,n-1)])
    u=M(n,1,[1]+mat.solve(b).mid().entries()+[0])
    u=u*inner(u,u).rsqrt()
    t=hermite(u)
    for i in range(n-1):
        d=R((2*i+1)*(2*i+2)).sqrt()
        t[i+1,0]+=C(x,y)*d*u[i,0]
        t[i,0]+=C(x,-y)*d*u[i+1,0]
    v=A*u-t
    sq=aa+2*x*ab+2*y*ac+x*x*bb+2*x*y*bc+y*y*cc
    mu=inner(u,t+v)
    var=inner(t,t)+2*inner(t,v)+inner(u,sq*u)-mu*mu
    second=5*f-R('1.07')
    check(3*f-R('1.07')>R(E)*f and mu<second and var>0,'Temple')
    return mu-var/(second-mu)

def mesh(m=8,n=27):
    ms=matrices(n)
    radii=[R(9)/1000]
    while radii[-1]<R('.514'):
        radii.append((radii[-1]*6/5).min(R('.515')))
    check(radii[0]<R('.01') and radii[-1]*(R.pi()/(6*m)).cos()>R('.51') and radii[-1]<R('.52'),'coverage')
    prev=None
    worst=R(1)
    for r in radii:
        row=[]
        for j in range(m+1):
            a=R.pi()*j/(3*m)
            x,y=-r*a.cos(),-r*a.sin()
            row.append((x,y,node(x,y,ms)))
        if prev:
            for j in range(m):
                quad=prev[j:j+2]+row[j:j+2]
                a,b=[sum(coords)/4 for coords in list(zip(*quad))[:2]]
                for x,y,B in quad:
                    gap=B-R(E)*(1-a*x-b*y)/(1-a*a-b*b).sqrt()
                    check(gap>0,'cell '+r.str(5)+' '+str(j)+' '+gap.str(6))
                    worst=worst.min(gap.lower())
        prev=row
    print('mesh',len(radii)*(m+1),'nodes,',m*(len(radii)-1),'cells, margin',worst.str(9))

if __name__=='__main__':
    ctx.prec=192
    short()
    mesh()
