"""Bargmann translation check of center and response. No imports from primary code."""
from flint import arb as R, acb as C, acb_poly as Poly,ctx
from math import factorial
from functools import lru_cache
import json
from pathlib import Path

if not __debug__:raise ValueError('enable assertions')
ctx.prec=768
fac=[factorial(i) for i in range(195)]
w=json.loads(Path('witness.json').read_text())
U=sum(x*x for x in w['u'])
u=Poly([w['u'][i//6]/R(U*fac[i]).sqrt() if i%6==0 else 0 for i in range(193)])
v=Poly([0])
# Build by polynomial arithmetic, including both differential operators.
X=Poly([0,1])
for i,a in zip([i for i in range(0,69,2) if i%6],w['v'],strict=True):
    v+=X**i*(R(a)/10**16/R(fac[i]).sqrt())
def H(f):
    return f+2*X*f.derivative()
L=X*X*u+u.derivative().derivative()
h=4*R.pi()/R(3).sqrt()
idx={t:R(a)/10**16 for t,a in zip([1,3,4,7,9,12,13,16],w['weights'],strict=True)}
V={}
P={}
for j in range(-6,7):
    for l in range(-6,7):
        t=j*j+j*l+l*l
        if t in idx:V[j,l]=idx[t]
        if t==1:P[j,l]=R(15 if l else -30)/100
print('arrays',len(V),len(P),flush=True)

# Real part of <g,W_z f> from P_g(Z+bar z) and P_f(Z-bar z).
def overlap(g,f,j,l):
    z=h.sqrt()*C(R(j)+R(l)/2,R(3).sqrt()*l/2)
    arg=Poly([z.conjugate(),1])
    a=g(arg)
    b=f(Poly([-z.conjugate(),1]))
    return (-abs(z)**2/2).exp()*sum(fac[i]*(a[i].conjugate()*b[i]).real for i in range(min(len(a),len(b))))
def val(g,f):
    return overlap(g,f,0,0)
def kernel(g,f):
    @lru_cache(None)
    def calc(j,l):
        return overlap(g,f,j,l)
    return calc
uu=kernel(u,u)
def mixed(g,f,V):
    return sum(a*overlap(g,f,j,l) for (j,l),a in V.items())
def pair(A,B,p):
    return sum(a*b*p(i-j,k-l) for (i,k),a in A.items() for (j,l),b in B.items())
hu=H(u)
mu=val(u,hu)+sum(a*uu(j,l) for (j,l),a in V.items())
var=val(hu,hu)+2*mixed(u,hu,V)+pair(V,V,uu)-mu**2
print('mean variance',mu.str(30),var.str(16),flush=True)
assert R('1.01364009363439969')<mu<R('1.01364009363439970') and 0<var<R('3.3e-17')
t=3*h*20**2/4
tiny=R('1e-70')
assert 16*20*(3*h*20**2)*33*(-t/2+R(192**2)/t).exp()*t**192/fac[192]<tiny
assert (R(387)/20-3*h*41/8).exp()<R('.5')
e=a=b=tiny
# Square, not hexagonal shells; use only inversion and coordinate swap.
for j in range(1,20):
    for l in range(-j,j+1):
        n=2 if abs(l)==j else 4
        y=abs(uu(j,l))*n
        t=h*(j*j+j*l+l*l)
        e+=y
        a+=t.sqrt()*y
        b+=t*y
print('square defects',e.str(12),a.str(12),b.str(12),flush=True)
assert e<R('1e-9') and a<R('1.3e-8') and b<R('1.6e-7')
d=(1-e).rsqrt()-1
err=2*var.sqrt()*d+(d*val(u,hu).sqrt()+a/((1-e)**3*2).sqrt())**2+R('1.07')*d*d
assert err<R('9e-17')
print('cost limits',((mu-var/R('.9')-1)/2).str(24),((mu+err-1)/2).str(24),flush=True)

p=H(v)-mu*v+L
q=val(v,p+L)+mixed(v,v,V)+2*mixed(v,u,P)
err=val(p,p)+2*(mixed(p,v,V)+mixed(p,u,P))
err+=pair(V,V,kernel(v,v))+pair(P,P,uu)+2*pair(V,P,kernel(v,u))
print('response',q.str(16),err.str(14))
assert q>R('-.431') and val(v,H(v))<R('.5') and 0<err<R('4e-8')
