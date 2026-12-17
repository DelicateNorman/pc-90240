"""Additional rational checks for shape stability and the laboratory probe."""
from fractions import Fraction as F
from math import factorial,isqrt
import json
from pathlib import Path
if not __debug__:raise ValueError("enable assertions")
w=json.loads(Path("witness.json").read_text())
size=sum(m*(F(c)/10**16)**2 for m,c in zip([6,6,6,12,6,6,12,6],w["weights"],strict=True))
assert size<F('.43')**2
assert F('.431')**2+F('1.014')**2<F('1.22')
assert F('1.0136')/2-F('.446')-F('.021')**2/F('.135')>F('.057')
loss=1/F('.135')+F('.5')/F('.057')
assert (1+F('.59'))**2*loss<41 and F('.59')**2*F('2.99')>F('1.014')
assert 2*loss/F('2.99')<F('3.3')**2
assert (F('1.22')+3)/8<F('.73')**2
assert 1/F('.057')<F('4.2')**2 and F('.5')/(1-F('.01')**2)<F('.501')
assert F('3.3')+F('.73')*F('.501')*F('4.2')<5
print('local budgets OK, squared potential norm below', (100000*size//1+1),'/ 100000')

def expneg(x,n):
    y=F(1)
    for j in range(n,0,-1):y=1-x*y/j
    return y
d=F(6,25)
def margin(i,e):
    a,b=F(i,40),F(i+1,40)
    s=d*expneg(b/2,27)-e-2*d*d*6**38/factorial(38)
    for n in range(2,38,2):
        y=min(b,max(a,F(n)))
        s-=d*d*y**n*expneg(y,36)/(factorial(n)*(n-d-e))
    return s

def down(x):
    return F(isqrt(x.numerator*10**12//x.denominator),10**6)
root=down(F(3))
hu=4*F(22,7)/root
e0=F('1.0136400936343998')
a=F('.518')
for r,m,c in [(530,216,85),(560,205,88),(620,187,94),(720,161,107),(850,127,138),(950,86,214)]:
    b=F(r,1000)
    cut=3*hu*(down(1-a*a)+F(1,10**6))/(3+root*down(4*a*a-1))
    assert cut<F(m,40) and (e0-1+b*b/(100*down(1-b*b)))/2<F(c,10000)
    g=min(margin(i,F(c,10000)) for i in range(m))
    assert g>F(1,10000)
    print('rational band',m,c,'margin millionths >',g*10**6//1)
    a=b
coef=3*hu/(3+root*down(4*a*a-1))
assert F('3.14')**2/(6*coef)-e0*(down(1-a*a)+F(1,10**6))-F('.01')>F('.11')
