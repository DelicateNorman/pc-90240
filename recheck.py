"""Additional shape penalty with vacuum comparison."""
from schur import check,unit,R
def run():
    q=13
    radii=[R('.0095')*(R('.52')/R('.0095'))**(R(i)/28) for i in range(29)]
    assert radii[-1]*(R.pi()/(6*q)).cos()>R('.518')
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
                    test=f(level+R(".01")*(x*x+y*y))
                    assert test>0,(r,k,test)
                    gap=gap.min(test.lower())
        old,prev=cur,r
    print('direct vacuum Schur',29*(q+1),'vertices,',28*q,'cells',gap.str(12))

if __name__=='__main__':run()
