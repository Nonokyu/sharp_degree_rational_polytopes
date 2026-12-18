"""Mixed volume of the supports of the stationarity system in normal form (Section 3.3).

The system t w^2 - phi_1(t) phi_0(t) = 0, E(t) + w D(t) = 0 with deg(phi_1 phi_0) <= 2 and E, D of the form
a t^2 - b has Newton polygons (in the exponents of (t, w)) contained in P1 = conv{(1,2), (0,0), (1,0), (2,0)} and
P2 = conv{(0,0), (2,0), (0,1), (2,1)}. The two-dimensional mixed volume is area(P1 + P2) - area(P1) - area(P2).
Expected output: 2.0 2.0 10.0 6.0, then 3.0 6.0

Second line: in the coordinates (t, eta), f is a combination of t eta, eta, 1/eta, 1/(t eta), t, 1/t and 1. The
hexagon P spanned by the six nonconstant exponents has area 3, and the mixed volume of two polygons contained in P
is at most 2! area(P) = 6 (Bernstein's bound for t f_t = eta f_eta = 0 on the torus).

Usage: python -I scripts/check_mixed_volume.py
"""
from itertools import product
def hull(pts):
    pts=sorted(set(pts))
    def cross(o,a,b): return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
    lo=[];up=[]
    for p in pts:
        while len(lo)>=2 and cross(lo[-2],lo[-1],p)<=0: lo.pop()
        lo.append(p)
    for p in reversed(pts):
        while len(up)>=2 and cross(up[-2],up[-1],p)<=0: up.pop()
        up.append(p)
    return lo[:-1]+up[:-1]
def area(pts):
    h=hull(pts); return abs(sum(h[i][0]*h[(i+1)%len(h)][1]-h[(i+1)%len(h)][0]*h[i][1] for i in range(len(h))))/2
# exponents (t,w): t w^2 - phi1 phi0 (phi1 phi0 deg 2: 1,t,t^2)
P1=[(1,2),(0,0),(1,0),(2,0)]
# E + w D, E=a1 t^2 - a_{-1}, D=b1 t^2 - b_{-1}
P2=[(0,0),(2,0),(0,1),(2,1)]
S=[(a[0]+b[0],a[1]+b[1]) for a in P1 for b in P2]
print(area(P1),area(P2),area(S),area(S)-area(P1)-area(P2))
H=[(1,1),(0,1),(0,-1),(-1,-1),(1,0),(-1,0)]
print(area(H),2*area(H))
