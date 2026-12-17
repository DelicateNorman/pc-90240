"""Numerical convention checks in position and number coordinates (not proof)."""
import numpy as np
from scipy.special import eval_genlaguerre
from scipy.integrate import quad_vec
from math import factorial
if not __debug__:raise ValueError('enable assertions')
root=np.sqrt(3.)
h=4*np.pi/root
# A non-principal, non-rectangular deformation.
x,y=-.21,-.17
f=np.sqrt(1-x*x-y*y)
G=np.array([[1+x,y],[y,1-x]])/f
T=np.linalg.cholesky(G).T
R=np.array([[0,1],[-1,0]])
assert np.max(abs(T.T@R@T-R))<1e-14
# The deformed vacuum satisfies ((TR)_1+i(TR)_2)psi=0, R=(Q,P).
b=(T[0,0]+1j*T[1,0])/(T[1,1]-1j*T[0,1])
def psi(q):
    return (b.real/np.pi)**.25*np.exp(-b*q*q/2)
def test(z):
    def kernel(q):
        p=psi(q)
        X=q*p
        Y=1j*b*q*p
        u=q-np.sqrt(2)*z.real
        w=np.exp(1j*np.sqrt(2)*z.imag*(q-z.real/np.sqrt(2)))*psi(u)
        return np.array([np.conj(p)*w,abs(X)**2+abs(Y)**2,abs(X)**2-abs(Y)**2,2*(np.conj(X)*Y).real])
    value,_=quad_vec(kernel,-12,12,epsabs=1e-13,epsrel=1e-13)
    expect=np.exp(-np.linalg.norm(T@[z.real,z.imag])**2/2)
    e,a,c,d=value
    assert abs(e-expect)<1e-12 and abs(a+x*c+y*d-f)<1e-12
    assert abs(a+x*c-y*d-f)>.01

for z in [np.sqrt(h),np.sqrt(h)*np.exp(1j*np.pi/3),-.4+.7j]:test(z)
# Check off-axis Hermite displacement entries from position integrals.
from scipy.special import eval_hermite
def ho(n,q):
    return np.pi**(-.25)*np.exp(-q*q/2)*eval_hermite(n,q)/np.sqrt(2.**n*float(factorial(n)))
z=np.sqrt(h)*(.5+1j*root/2)
for i,j in [(2,0),(6,2),(12,6),(28,22),(27,15)]:
    def ker(q):
        return ho(i,q)*ho(j,q-np.sqrt(2)*z.real)*np.exp(1j*z.imag*(np.sqrt(2)*q-z.real))
    val,_=quad_vec(ker,-16,16,epsabs=1e-13,epsrel=1e-13)
    pred=np.exp(-h/2)*z**(i-j)*np.sqrt(factorial(j)/factorial(i))*eval_genlaguerre(j,i-j,h)
    assert abs(val-pred)<2e-12
print('position integrals: shear and Weyl expectations, sign control, 5 Hermite entries OK')

# Compare dilation derivative with the number-energy identity on a complex test.
p=np.array([0,6,12])
c=np.array([1,.3j,-.1])
c/=np.linalg.norm(c)
def deriv(q):
    def v(t):
        return np.exp(-t/2)*sum(z*ho(int(n),np.exp(-t)*q) for z,n in zip(c,p))
    h=1.e-5
    return abs((v(h)-v(-h))/(2*h))**2
d,_=quad_vec(deriv,-16,16,epsabs=1e-11,epsrel=1e-11)
v=(sum(abs(c)**2*(2*p+1)**2)+3)/8
assert abs(v-d)<1e-7
print('dilation generator by finite differences and number formula',d,v)
