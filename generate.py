"""Generate numerical candidates; certified independently of the eigensolver."""
import json
from sample import *
E,u,V,err=center(33,16)
e,H,X,Y=build(99,16,-.3)
w=np.zeros(99)
w[::3]=u
n=35
mask=np.array([i for i in range(n) if i%3])
v=np.linalg.solve((H-E*np.eye(len(w)))[np.ix_(mask,mask)].real,-(X@w)[mask].real)
print(E,'response est',np.dot(v,(X@w)[mask].real), np.dot((4*mask+1)*v,v))
def integers(a):
    return [int(round(c*10**16)) for c in a]
data=dict(weights=integers(V.values()),u=integers(u),v=integers(v))
with open('witness.json','w') as f:
    json.dump(data,f,indent=1)
    f.write('\n')
