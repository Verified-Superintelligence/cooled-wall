"""Exact endpoint localization and a sharper transition interval. Run after thermal.py."""
from thermal import F, Path, json, bounds, point, check

data=json.loads(Path(__file__).with_name('witness.json').read_text())
p,q=48107880,10**8
a,b=F(p,q),F(p+2,q)
c=data[f'{p}/{q}']
_,hi,norm,sup,_,err=bounds(c,p,q)
delta=b-a
# Compare to the witness V_a on the front, using Section 2.
e=err+F(47,10)*delta*norm
check(hi+10*F(1,10**11)+e<9 and sup<6 and e<F(4,10**7),'front or circle estimate')
# On the circle |w_s-w_a| <= delta*sup/a by constant barriers.
check((1+delta/a)*sup<9,'circle bound')
def tail(t):
    r=F(1,29**2)
    return 26*r**3*t**2/(1-r*t)
for start,step in [(0,1),(100,-1)]:
    l,u=point(c,p,q,start)
    d1=l-point(c,p,q,start+step)[1]-2*e
    d4=u-point(c,p,q,start+2*step)[0]+2*e
    v1=d1-tail(1)
    v4=d4/4+tail(4)
    lower=min(v1,(4*v1-v4)/3)-tail(1)
    check(lower>F(25,10**6),'endpoint not certified')
    print('Endpoint x =',start//10,'mm. Normalized inward drop divided by t exceeds 0.000025 mm.')
# Section 4 applied to the two anchors gives a bound for each endpoint.
def gap(num):
    v=data[f'{num}/{q}']
    _,_,nm,_,_,eps=bounds(v,num,q)
    x,y=point(v,num,q,0),point(v,num,q,100)
    return x[0]-y[1]-2*eps,x[1]-y[0]+2*eps,nm
A,B=gap(p),gap(p+2)
C=F(47,10)*B[2]/(a+F(5,13))
for z,sign in [(F('0.4810788067'),1),(F('0.4810788070'),-1)]:
    t=(z-a)/delta
    check(0<t<1,'bad interpolation point')
    j=0 if sign>0 else 1
    margin=sign*((1-t)*A[j]+t*B[j])-2*C*t*(1-t)*delta**2
    check(margin>0,'switch bracket failed')
    print('Bi =',float(z),'centre minus edge sign',sign,'margin',float(margin))
print('PASS: only centre and edges at the tie, with 0.4810788067 < Bi < 0.4810788070.')
