"""Check a 2-D heat-conduction certificate. Python 3.9+, standard library only.
See Sections 1–5 of the preprint. Floating point is used only for display.
"""
from fractions import Fraction as F
from math import comb as binomial, isqrt
from functools import lru_cache

comb = lru_cache(maxsize=None)(binomial)
from pathlib import Path
import json

SCALE = 10**55
R = 6
# Entries: (p, q, start/100, end/100). Anchor Bi = p/q. q=0 is Dirichlet.
ANCHORS = [(1,100,0,2), (1,25,2,6), (1,10,6,14), (1,5,14,25),
           (2,5,25,55), (1,1,55,100), (1,0,None,None)]

def check(condition, reason):
    if not condition:
        raise ValueError(reason)

def derivative(c, p, q, a, b, rot, tangent=False):
    return _derivative(tuple(c), p, q, a, b, rot, tangent)

@lru_cache(maxsize=130)
def _derivative(c, p, q, a, b, rot, tangent):
    """Return homogeneous numerator/denominator of directional derivative.

    z = i^rot (a+i*b*t), 0 <= t <= 1, n = i^rot. Direction is n or i*n.
    Clear the denominator SCALE * R^N * (a^2+b^2*t^2)^(N+1).
    """
    N = len(c)-1
    d = 3*N+1
    # powers[k][j] is the t^(2j) term of (a^2 + b^2*t^2)^k.
    powers = [[comb(k,j)*a**(2*k-2*j)*b**(2*j) for j in range(k+1)]
              for k in range(N+2)]
    f = [0]*(d+1)
    g = [0]*(d+1)
    for j,v in enumerate(powers[N+1]):
        g[2*j] = SCALE*R**N*v
    for j,v in enumerate(powers[N]):
        f[2*j+int(tangent)] = c[0]*R**N*(b if tangent else a)*v
    for k in range(1,N+1):
        # Re(i^delta n z^(k-1)), then Re(i^delta n / z^(k+1)).
        # Conjugate the second expression so it also uses a+i*b*t.
        terms = [(k-1,N+1,R**(N-k)*(p+q*k),int(tangent)),
                 (k+1,N-k,R**(N+k)*(p-q*k),-int(tangent))]
        for power,degree,fac,delta in terms:
            for j in range(power+1):
                sign = (1,0,-1,0)[(k*rot+j+delta)%4]
                if not sign:
                    continue
                h = sign*comb(power,j)*a**(power-j)*b**j*fac*k*c[k]
                for l,v in enumerate(powers[degree]):
                    f[2*l+j] += h*v
    def homogenize(poly):
        # Expand t^j * ((1-t)+t)^(d-j) in t^i (1-t)^(d-i).
        return [sum(poly[j]*comb(d-j,i-j) for j in range(i+1)) for i in range(d+1)]
    return homogenize(f), homogenize(g)

def residuals(c,p,q):
    eps = F(0)
    for a,b,rot,target in ((9,10,0,1),(9,-10,2,0),(10,9,1,0),(10,-9,1,0)):
        f,g = derivative(c,p,q,a,b,rot)
        check(min(g)>0,'nonpositive denominator')
        eps = max(eps,max(F(abs(v-target*w),w) for v,w in zip(f,g)))
    return eps

def tangent_error(c,p,q):
    f,g = derivative(c,p,q,9,10,0,True)
    check(min(g)>0,'nonpositive denominator')
    tau = max(F(0),max(F(v if p<q else -v,w) for v,w in zip(f,g)))
    return tau

def point(c,p,q,x):
    # x in tenths of one mm. Return v minus its exact circle mean.
    n = 90**2+x*x
    r = F(n-60**2,n+60**2)
    part = sum(r**(2*j+1)/(2*j+1) for j in range(80))
    tail = r**161/(161*(1-r*r))
    check(c[0]>0,'positive logarithm weight required')
    real,imag = 1,0
    val = part*c[0]
    for k in range(1,len(c)):
        real,imag = 90*real-x*imag,x*real+90*imag
        val += c[k]*real*(F(p+q*k,60**k) - F((p-q*k)*60**k,n**k))
    return val/SCALE, (val+tail*c[0])/SCALE

def sqrt_upper(x):
    m = 10**12
    return F(isqrt((x*m*m).numerator//(x*m*m).denominator)+1,m)

def bounds(c,p,q):
    check(len(c) in (29,41,73) and all(type(a) is int for a in c),'invalid witness')
    eps = residuals(c,p,q)
    lo,hi = point(c,p,q,0 if p<q else 100)
    # Uniform barrier is (181/9)*eps*(log(r/6)+q/p), log(r/6) < 1.
    # Allow twice its maximum because we subtract the circle mean.
    err = 2*F(181,9)*eps*(1+F(q,p))
    trace = [F(2*q*k*c[k],SCALE) for k in range(1,len(c))]
    norm = sqrt_upper(sum(x*x for x in trace)/2) + err
    sup = sum(abs(x) for x in trace) + err
    return lo-err,hi+err,norm,sup,eps,err

def run(data):
    end = 0
    maximum = F(0)
    print('Bi      front peak minus film [mm], rounded for display     outer residual   interval bound')
    for p,q,left,right in ANCHORS:
        key = f'{p}/{q}'
        lo,hi,norm,sup,eps,_ = bounds(data[key],p,q)
        tau = tangent_error(data[key],p,q)
        hi += 10*tau
        check(eps<F(1,10000) and tau<F(1,10000),'boundary mismatch')
        if q:
            check(left==end and left<right,'gap in parameter cover')
            end = right
            gap = max(abs(F(p,q)-F(x,100)) for x in (left,right))
            upper = hi + F(47,10)*gap*norm
            if p==q:
                check(end==100,'missing Bi=1')
                upper = max(upper, hi+sup)  # Bi >= 1
                check(F('7.35903805') < lo <= hi < F('7.35903807'),'Bi=1 interval')
        else:
            check(F('5.74538569') < lo <= hi < F('5.74538571'),'Dirichlet interval')
            upper = hi
        check(upper<F('12.35'),'universal bound failed')
        maximum = max(maximum,upper)
        print(f"{key if q else 'inf':6}  {float(lo):.11f} .. {float(hi):.11f}                 {float(eps):.3g}           {float(upper):.8f}")
    check(end==100,'unfinished parameter cover')
    print('PASS: uniform upper bound < 12.35 mm, for every positive Bi and the isothermal limit.')
    return maximum

def crossover(data):
    # Verify a local change in which of two separated regions is hottest.
    q = 10**8
    pa,pb = 48107880,48107882
    width = F(pb-pa,q)
    derivatives = []
    differences = []
    for p in [pa,pb]:
        c = data[f'{p}/{q}']
        _,_,norm,_,eps,err = bounds(c,p,q)
        check(norm<4 and err<F(1,10**9),'crossover residual')
        f,g = derivative(c,p,q,9,10,0,True)
        check(min(g)>0,'tangent denominator')
        # Perturb the tangential derivative by at most eta to check a single sign change.
        eta = F(1,10**11)
        signs = [a + eta*b for a,b in zip(f,g)]
        # Leave the zero coefficient at the centre unchanged.
        check(f[0]==0,'expected exact centre symmetry')
        check(signs[1]<0 and signs[-1]>0,'tangent directions')
        sign_bits = [v>0 for v in signs[1:] if v]
        check(sign_bits==sorted(sign_bits),'extra turn')
        check(len(c)==73,'crossover witnesses need the same degree')
        derivatives.append(f)
        positions = [point(c,p,q,x) for x in (0,1,50,99,100)]
        # Remove coefficient i=0 from shifted numerator. Added derivative
        # lies between 0 and eta since g has positive coefficients.
        tolerance = err + 10*eta
        centre,near_centre,middle,near_edge,edge = positions
        # On this full parameter window, maxima in each half must occur
        # in [0,.1] or [9.9,10], by the anchored energy bound.
        spread = 2*(tolerance + F(47,10)*width*norm)
        check(centre[0] > max(near_centre[1],middle[1])+spread,'left localization')
        check(edge[0] > max(near_edge[1],middle[1])+spread,'right localization')
        dlo,dhi = centre[0]-edge[1],centre[1]-edge[0]
        differences.append((dlo,dhi))
        if p==pa:
            check(dlo>2*tolerance,'hot centre')
        else:
            check(dhi< -2*tolerance,'hot edge')
        print(f'Bi={p/q:.8f}: normalized centre minus edge {float(dlo):+.10g} mm (witness)')
    # Control the tangential derivative of the witness secant.
    check(all(abs(v-u)<=w*width for u,v,w in zip(*derivatives,g)),'secant derivative')
    # For any left and right hot-region points, the secant of left-minus-right
    # is negative. Each witness has <1e-9 error. Spatial drift costs 0.2.
    endpoint = (differences[1][1]-differences[0][0])/width
    slope = endpoint + F(4,10**9)/width + F(1,5) + 2*F(47,10)*2*F(13,5)*4*width
    check(slope< -1,'uniform negative secant')
    print('PASS: exactly one switch in (0.48107880, 0.48107882) between the two half-front maxima.')

def regional_gap(c,p,q,left):
    # A single change of sign from negative to positive in the derivative
    # ensures that maxima on every subinterval occur at an endpoint.
    # Zero any wrong-sign coefficients. Bound the derivative change by tau.
    _,_,norm,sup,_,err = bounds(c,p,q)
    f,g = derivative(c,p,q,9,10,0,True)
    check(min(g)>0,'tangent denominator')
    ratios = [F(v,w) for v,w in zip(f,g)]
    tau = min(max(max(ratios[:i],default=0), -min(ratios[i:],default=0),0)
              for i in range(len(f)+1))
    pts = [point(c,p,q,x) for x in (0,50,100)]
    if not left:
        pts.reverse()
    gap = pts[0][0] - max(pts[1][1],pts[2][1]) - 2*err - 10*tau
    check(gap>0,f'positive regional gap at {p}/{q}')
    return F(p,q) if q else None, gap,norm,sup

def global_switch(data):
    left = ['1/100','1/25','1/10','1/5','3/10','2/5','9/20','48107880/100000000']
    right = ['48107882/100000000','51/100','57/100','67/100','4/5','1/1',
             '27/20','19/10','3/1','5/1','10/1','20/1']
    for side in (left,right):
        entries = [regional_gap(data[key],*map(int,key.split('/')),side==left) for key in side]
        for (a,ga,_,_),(b,gb,norm,sup) in zip(entries,entries[1:]):
            check(0<a<b,'ordered interpolation nodes')
            C = min(F(47,10)*norm/(a+F(5,13)),sup/a**2)
            # ga/(theta) + gb/(1-theta) >= ga+gb+2*sqrt(ga*gb).
            excess = 2*C*(b-a)**2-ga-gb
            check(excess<0 or excess**2<4*ga*gb,f'interpolation gap {a} to {b}')
        if side==left:
            a,ga,norm,_=entries[0]
            check(ga>2*F(47,10)*a*norm,'small Bi tail')
        else:
            _,gb,_,sup=entries[-1]
            check(gb>2*sup,'large Bi tail')
    regional_gap(data['1/0'],1,0,False)
    print('PASS: no other half-front ties at any positive Bi. Isothermal case favours the edge half.')

if __name__=='__main__':
    witness = json.loads(Path(__file__).with_name('witness.json').read_text())
    run(witness)
    crossover(witness)
    global_switch(witness)
