"""Full-space norm, density and linear response checks."""
from common import *
from math import factorial
from pathlib import Path
import json,sys

def data(path):
    s=json.loads(Path(path).read_text())
    check(type(s)==dict and set(s)=={'u','weights','v'},'fields')
    for key,n in [('u',33),('weights',8),('v',23)]:
        a=s[key]
        check(type(a)==list and len(a)==n and
              all(type(x)==int and abs(x)<=10**16 for x in a),key+' format')
    check(s['u'][0]>0,'sign')
    u=M(33,1,s['u'])
    u=u*inner(u,u).rsqrt()
    b=iter(s['v'])
    v=M(99,1,[R(next(b))/10**16 if i<35 and i%3 else 0 for i in range(99)])
    reps=[(1,0),(1,1),(2,0),(2,1),(3,0),(2,2),(3,1),(4,0)]
    V={p:R(a)/10**16 for q,a in zip(reps,s['weights']) for p in orbit(q)}
    check(sum(map(abs,V.values()))<R('1.07'),'norm')
    return u,v,V

def density(u):
    t=3*h()*19**2/4
    bound=6*19*3*19**2*h()*33*t**192/factorial(192)*(-t/2+192**2/t).exp()
    check(2*bound<R('1e-40') and (R(387)/19-3*h()*39/8).exp()<R('.5'),'tail')
    eta=tau=sig=R('1e-40')
    for l in range(1,19):
        for b in range(l//2+1):
            p=l-b,b
            y=abs(inner(u,kernel({p:R(1)},33,6)*u))*len(orbit(p))
            x=h()*k(p)
            eta+=y
            tau+=x.sqrt()*y
            sig+=x*y
    print('defects',*[x.str(9) for x in (eta,tau,sig)])
    return eta,tau,sig

def run(path):
    u,v,V=data(path)
    a=kernel(V,33,6)
    sq=kernel(mul(V,V),33,6)
    hu=M(33,1,[(12*i+1)*x for i,x in enumerate(u.entries())])
    mu=inner(u,hu+a*u)
    p=hu-u*mu
    var=inner(p,p)+2*inner(p,a*u)+inner(u,sq*u)
    check(u[0,0].real>R('.999') and inner(u,hu)<R('1.02'),'vacuum and form')
    check(R('1.01364009363439969')<mu<R('1.01364009363439970'),'mean')
    check(0<var<R('3.3e-17'),'variance')
    print('central',mu.str(25),'variance',var.str(10),flush=True)
    eta,tau,sig=density(u)
    d=(1-eta).rsqrt()-1
    D=d*inner(u,hu).sqrt()+tau/((1-eta)**3*2).sqrt()
    eps=2*var.sqrt()*d+D*D+R('1.07')*d*d
    check(eta<R('1e-9') and tau<R('1.3e-8') and sig<R('1.6e-7'),'density')
    check(eps<R('9e-17'),'correction')
    print('upper excess',eps.str(12),'limits',(mu-var/R('.9')).str(24),(mu+eps).str(24),flush=True)
    U=M(99,1,[u[i//3,0] if i%3==0 else 0 for i in range(99)])
    P=first()
    w=hermite(v)-mu*v
    b=L(U)
    x=kernel(V,99)*v
    y=kernel(P,99)*U
    q=inner(v,w+x+2*(b+y))
    p=w+b
    res=inner(p,p)+2*inner(p,x+y)+inner(v,kernel(mul(V,V),99)*v)
    res+=2*inner(v,kernel(mul(V,P),99)*U)+inner(U,kernel(mul(P,P),99)*U)
    print('response',q.str(12),inner(v,hermite(v)).str(9),res.str(9))
    check(q>R('-.431') and inner(v,hermite(v))<R('.5') and 0<res<R('4e-8'),'response')
if __name__=='__main__':
    ctx.prec=512
    run(sys.argv[1] if len(sys.argv)>1 else 'witness.json')
