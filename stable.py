"""Quantitative stability: strengthened tangent test and six bands."""
from cover import R,ctx,matrices,node,E,check,h
from math import factorial
def ratio(m=8,n=27):
    ctx.prec=200
    ms=matrices(n)
    prev=None
    gap=R(1)
    q=R(9)/1000
    while True:
        row=[]
        for j in range(m+1):
            t=R.pi()*j/(3*m)
            x,y=-q*t.cos(),-q*t.sin()
            row.append((x,y,node(x,y,ms)))
        if prev:
            for j in range(m):
                quad=prev[j:j+2]+row[j:j+2]
                a,b=[sum(v)/4 for v in list(zip(*quad))[:2]]
                for x,y,l in quad:
                    v=l-R(E)*(1-a*x-b*y)/(1-a*a-b*b).sqrt()
                    gap=gap.min((v/(x*x+y*y)).lower())
        if q>R('.5199'):break
        prev=row
        q=(q*6/5).min(R('.52'))
    check(q*(R.pi()/(6*m)).cos()>R('.518') and gap>R('.0123'),'enhanced cover')
    check(3*(1-q*q).sqrt()-R('1.07')>R(E)+R('.01'),'odd')
    print(m,'gap divided by radius squared',gap.str(10),'radius',(q*(R.pi()/(6*m)).cos()).str(9))

def bands(lam):
    d=R(1)/4
    A=R(E)
    left=R(518)/1000
    for j in [530,560,620,720,850,950]:
        right=R(j)/1000
        cut=3*h()*(1-left**2).sqrt()/(3+R(3).sqrt()*(4*left**2-1).sqrt())
        e=(A-1+lam*right**2/(1-right**2).sqrt())/2
        test=R(1)
        for i in range(512):
            x=cut*R(i).union(R(i+1))/512
            r=(-x/2).exp()
            error=2*d*d*R(6)**44/factorial(44)
            g=d*r-e-d*d*r*r*sum(x**n/(factorial(n)*(n-d-e)) for n in range(2,44,2))-error
            test=test.min(g.lower())
        print('through',j,cut.str(7),e.str(7),test.str(8))
        check(test>0 and cut<6 and e+d<1,'band')
        left=right
    c=3*h()/(3+R(3).sqrt()*(4*left**2-1).sqrt())
    gap=R.pi()**2/(6*c)-A*(1-left**2).sqrt()-lam
    check(gap>0,'cusp')
    print('cusp',gap.str(8))
if __name__=='__main__':
    ratio()
    bands(R('.01'))
