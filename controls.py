"""Adverse controls for the interval tests and exact rational budget checks."""
from copy import deepcopy
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
from contextlib import redirect_stdout
from io import StringIO
import json
import central,cover
from common import ctx,radial
if not __debug__:raise ValueError('enable assertions')

ctx.prec=512
s=json.loads(Path('witness.json').read_text())
tests=[('u',0,False,'u format'),('v',2,1.0,'v format'),('weights',4,10**17,'weights format'),
       ('u',0,-1,'sign'),('weights',0,10**16,'norm'),('weights',3,0,'variance'),
       ('u',2,0,'mean'),('u',1,-10**16,'vacuum and form'),('v',0,0,'response')]
with TemporaryDirectory() as p:
    q=Path(p)/'example.json'
    for key,i,value,why in tests:
        f=deepcopy(s)
        f[key][i]=value
        q.write_text(json.dumps(f))
        try:
            with redirect_stdout(StringIO()):central.run(q)
        except ValueError as e:
            assert str(e)==why,e
        else:raise AssertionError(why)
print('central rejected',len(tests),'corrupted records')
radial.cache_clear()
ctx.prec=192
for m,n,why in [(1,27,'coverage'),(8,7,'cell'),(3,27,'coverage')]:
    try:cover.mesh(m,n)
    except ValueError as e:
        assert str(e).startswith(why),e
    else:raise AssertionError((m,n))
print('cover rejected two incomplete rims and a short trial')
cover.mesh(4,27)

d=F('1e-8')
assert 3-2*(1-F('.998')**2)>F('2.99')
assert F('2.99')-F('2.084')>F('.9')
assert F('.9')*4-F('1.2')*2>F('.9')
assert F('.9')+F('1.2')*2+F('2.084')*4<16
assert F(22,7)*F('1.74')<F('2.5')**2 and F('1.74')**2>3
assert F('2.084')/10+F('1.01')*F('.6')+16<20 and F('2.084')+20*d<F('1.5')**2
assert F('2.084')*3+F('.6')<10
assert 10+5*(10+F('1.42')*3)<5*20 and F('1.42')**2>2
b=F('1e-4')
x=50*d*(b+20*d)
assert F('.22')*b-20*d-x>0 and (F('.22')*b-20*d-x)**2>9*x
assert F('.99934')-F('2.084')/F('2.99')>F('.30')
assert F('.00066')+F('.028')+d<F('.029')
assert F('.71')**2>F('.5')
assert F('.0002')+F('.029')*F('.71')+28*d<F('.021')
assert F('.431')+F('.029')/2+56*d*F('.71')<F('.446')
assert F('.446')+F('.021')**2/F('.27')<F('.448')
print('rational gap, multiplier and deformation bounds OK')

from math import factorial as fact
def expneg(z,k):
    y=1
    for i in range(k,0,-1):
        y=1-z*y/i
    return y
d,e=F(6,25),F(6821,10**6)
tail=2*d*d*6**36/fact(36)
def margin(i):
    a,b=F(i,50),F(i+1,50)
    v=d*expneg(b/2,29)-e-tail
    for n in range(2,36,2):
        t=max(a,min(F(n),b))
        v-=d*d*t**n*expneg(t,38)/(fact(n)*(n-d-e))
    return v
g=min(margin(i) for i in range(150,285))
assert g>F(4,10000)
print('rational short margin in millionths >',g*10**6//1)
