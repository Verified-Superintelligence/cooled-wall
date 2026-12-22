"""Cross-check the polynomial identities in thermal.py by integer evaluation.
Usage: python3 audit.py .
"""
import json
import sys
from pathlib import Path
sys.path.insert(0, str(Path(sys.argv[1]).resolve()))
from thermal import derivative, SCALE, R

def plus(a,b):
    return a[0]+b[0], a[1]+b[1]

def mul(a,b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]

def scale(z,c):
    return z[0]*c,z[1]*c

def series(c,p,q,A,B):
    # sum c_k k (p+qk) A^k B^(N-k)
    accumulator=(0,0)
    weight=1
    for k in reversed(range(1,len(c))):
        accumulator=mul(plus(accumulator,(k*c[k]*(p+q*k)*weight,0)),A)
        weight*=B
    return accumulator

def polyval(coeff,x):
    v=0
    for a in reversed(coeff):
        v=x*v+a
    return v

def check(c,p,q,a,b,r,tangent):
    f,g=derivative(c,p,q,a,b,r,tangent)
    N=len(c)-1
    if len(f)!=len(g) or len(f)!=3*N+2:
        raise ValueError("degree mismatch")
    # Evaluate exact cleared numerator and denominator after t=s/(1+s).
    # Equality at d+1 distinct s suffices for polynomials of degree <=d.
    for s in range(3*N+2):
        h=1+s
        raw=(a*h,b*s)
        A=mul(raw,[(1,0),(0,1),(-1,0),(0,-1)][r])
        Q=A[0]**2+A[1]**2
        B=R*h
        regular=series(c,p,q,A,B)
        inverse=series(c,p,-q,scale((A[0],-A[1]),B),Q)
        mix=plus(scale(regular,Q**N),scale(inverse,B**N))
        mix=plus(mix,(c[0]*(Q*B)**N,0))
        y=mul((raw[0],-raw[1]),mix)
        expected=-y[1] if tangent else y[0]
        den=SCALE*R**N*Q**(N+1)*h**(N-1)
        if polyval(f,s)!=expected or polyval(g,s)!=den:
            raise ValueError((p,q,a,b,r,tangent,s))
    return len(f)

if __name__=='__main__':
    tests=0
    witnesses=json.loads((Path(sys.argv[1])/'witness.json').read_text())
    for name,coeff in witnesses.items():
        p,q=map(int,name.split('/'))
        for args in [(9,10,0,False),(9,-10,2,False),(10,9,1,False),(10,-9,1,False),(9,10,0,True)]:
            tests+=check(coeff,p,q,*args)
    print(f'PASS: {5*len(witnesses)} derivative identities, {tests} integer grid checks.')

    # Recheck the interpolation inequalities by minimizing each quadratic directly.
    # The regional anchor bounds themselves come from the primary checker.
    from fractions import Fraction as F
    from thermal import regional_gap
    left, right = F('0.48107880'), F('0.48107882')
    groups = [[],[]]
    for name, coeff in witnesses.items():
        p,q = map(int, name.split('/'))
        if not q:
            continue
        b = F(p,q)
        if left < b < right:
            raise ValueError("unexpected interior anchor")
        groups[int(b>=right)].append(regional_gap(coeff,p,q,b<=left))
    for side in groups:
        side.sort()
    lo,hi=groups
    if lo[-1][0]!=left or hi[0][0]!=right:
        raise ValueError("missing switch endpoint")
    a,g,norm,_=lo[0]
    margins=[g-2*F(47,10)*a*norm, hi[-1][1]-2*hi[-1][3]]
    for group in groups:
        for (a,ga,_,_),(b,gb,norm,sup) in zip(group,group[1:]):
            C=min(F(47,10)*norm/(a+F(5,13)),sup/a**2)
            L=2*C*(b-a)**2
            theta=max(0,min(1,(L+ga-gb)/(2*L)))
            margins.append((1-theta)*ga+theta*gb-L*theta*(1-theta))
    if min(margins)<=F('0.0000000123'):
        raise ValueError("weak interpolation margin")
    print('PASS: all finite intervals and both tails outside the bracket have a regional margin above 1.23e-8 mm.')

    # Prove that both localized maxima are exactly at their endpoints throughout I.
    # See Section 5 of the preprint and README.md for the alternate tail bound.
    from thermal import bounds, point
    p,q=48107880,10**8
    coeff=witnesses[f'{p}/{q}']
    _,_,norm,sup,_,err=bounds(coeff,p,q)
    f,g=derivative(coeff,p,q,9,10,0,True)
    eta=F(1,10**11)
    altered=[a+eta*b for a,b in zip(f[1:],g[1:])]
    signs=[v>0 for v in altered if v]
    if min(g)<=0 or f[0]!=0 or not signs or signs[0] or not signs[-1] or signs!=sorted(signs):
        raise ValueError('invalid single-valley certificate')
    perturb=err+F(47,10)*(right-left)*norm
    peak=max(point(coeff,p,q,x)[1] for x in (0,100))+10*eta+perturb
    if peak>=9 or sup*right/left>=9:
        raise ValueError('reflection barrier failed')
    for endpoint,near,m in [(0,1,29),(100,99,35)]:
        diff=point(coeff,p,q,endpoint)[0]-point(coeff,p,q,near)[1]-2*perturb
        tail=F(26,m*m*(m*m-1))
        if diff<=tail+F(1,10**6):
            raise ValueError('endpoint tail failed')
    print('PASS: within the switch bracket each regional maximum is attained only at its outer endpoint.')
