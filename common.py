"""Ball arithmetic for the fixed triangular lattice, h = squared step length."""
from flint import arb as R, acb as C, acb_mat as M, ctx
from functools import lru_cache

def check(ok,label):
    if not ok: raise ValueError(label)

def h():
    return 4*R.pi()/R(3).sqrt()

def k(p):
    j,l=p
    return j*j+j*l+l*l

def phase(p):
    j,l=p
    return C(2*j+l,R(3).sqrt()*l)/(2*R(k(p)).sqrt())

def orbit(p):
    j,l=p
    ans=set()
    for a,b in (p,(j+l,-l)):
        for _ in range(6):
            ans.add((a,b))
            a,b=-b,a+b
    return sorted(ans)

def mul(a,b):
    c={}
    for (i,j),x in a.items():
        for (l,m),y in b.items():
            p=(i+l,j+m)
            c[p]=c.get(p,0)+x*y
    return c

def first():
    return {p:-R(3)/10*(phase(p)**2).real for p in orbit((1,0))}

def inner(a,b):
    return (a.transpose().conjugate()*b)[0,0].real

def hermite(u):
    return M(u.nrows(),1,[(4*i+1)*v for i,v in enumerate(u.entries())])

def L(u):
    n=u.nrows()
    v=M(n,1)
    for i in range(n-1):
        t=R((2*i+1)*(2*i+2)).sqrt()
        v[i+1,0]+=t*u[i,0]
        v[i,0]+=t*u[i+1,0]
    return v

@lru_cache(None)
def radial(t,N,step):
    # lower triangle for a positive real displacement; pack by column difference
    x=h()*t
    g=(-x/2).exp()
    ans=[]
    y=g
    for d in range(step*(N-1)+1):
        if d:y*= (x/d).sqrt()
        if d%step:continue
        a,b=R(0),y
        row=[]
        for m in range(step*(N-1)-d+1):
            if m%step==0:row.append(b)
            a,b=b,((2*m+d+1-x)*b-R(m*(m+d)).sqrt()*a)/R((m+1)*(m+d+1)).sqrt()
        ans.append(row)
    return ans

def kernel(poly,N,step=2):
    # The potential is even (p and -p carry the same real weight).
    result=M(N,N)
    by={}
    for p,c in poly.items():
        if k(p)==0:
            for i in range(N):result[i,i]+=c
            continue
        by.setdefault(k(p),[]).append((phase(p)**step,c))
    for t,terms in by.items():
        for d,row in enumerate(radial(t,N,step)):
            a=sum(c*z**d for z,c in terms)
            for j,v in enumerate(row):
                result[j+d,j]+=v*a
    for i in range(N):
        for j in range(i):
            result[j,i]=result[i,j].conjugate()
    return result
