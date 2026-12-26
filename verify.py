#!/usr/bin/env python3
"""Exact, low-memory cross-checks of the local formulae in main.tex.

These are algebraic tests and finite examples. They do not prove a compactness,
rectifiability, BV approximation, or Gamma-convergence theorem.
"""
import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

from fractions import Fraction as F
from itertools import product


def check(ok, label):
    if not ok:
        raise AssertionError(label)


def unit(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def rot(a, b):
    return a[0]*b[0]-a[1]*b[1], a[1]*b[0]+a[0]*b[1]


def perp(a):
    return -a[1], a[0]


def dot(a, b):
    return a[0]*b[0]+a[1]*b[1]


def det(a, b):
    return dot(perp(a), b)


def times(k, x):
    return k*x[0], k*x[1]


def sub(a, b):
    return a[0]-b[0], a[1]-b[1]


def flux(i, p):
    x, y = p
    T = (x, -y) if i == 0 else (y, x)
    return sub(times(1-F(2,3)*dot(p,p),T), times(-F(1,3)*dot(p,T),p))


def deriv(i, p, v):
    # Exact centered differentiation of a polynomial of degree at most 3.
    def diff(k):
        return sub(flux(i, sub(p, times(-k, v))), flux(i, sub(p, times(k, v))))
    return times(F(1,12), sub(times(8, diff(1)), diff(2)))


def local_flux_tests():
    # A 4 x 4 unisolvent grid for the bivariate polynomials of degree <=3.
    for p in product([F(-2), F(-1,2), F(0), F(3,4)],repeat=2):
        for i, sign in [(0, 1), (1, -1)]:
            source = sub(perp(flux(i,p)), deriv(i,p,perp(p)))
            check(source == times(2*sign,flux(1-i,p)), "moving-frame subtraction")
            for H in product((-1, 0, 1), repeat=3):
                a,b,c = H
                div = deriv(i,p,(a,b))[0]+deriv(i,p,(b,c))[1]
                check(div == (1-dot(p,p))*(a-c,2*b)[i], "Hessian contraction")
                check((a-c)**2+4*b*b == a*a+2*b*b+c*c-2*(a*c-b*b),
                      "determinant correction")
    # Base outer product divergence in a geodesic frame. For a radial
    # potential on dr^2 + f(r)^2 dtheta^2, h=f'/f, h'=f''/f-h^2.
    for v, dv, h, k in product([F(-1), F(0), F(3,5)], repeat=4):
        hprime = -k-h*h
        divdiv = hprime*v*v+2*h*v*dv+h*h*v*v
        check(divdiv+k*v*v == 2*dv*h*v, "Ricci sign in warped metric")
    # At (cos r,sin r)=(3/5,4/5) the normalized uncorrected divergence
    # is 1/2, while its corrected value is zero.
    h = F(3,4)
    check(h*flux(0,(1,0))[0] == 2*h*flux(1,(1,0))[1] == F(1,2),
          "spherical annulus false-positive test")


def metric_jet_tests():
    """Evaluate div div T at the origin, directly in 2D normal coordinates.

    The fourth slot of gamma is the coordinate of differentiation. For the
    contravariant tensor T in (2) we use T = -(J du)(J du)^t / det(g).
    Terms with arbitrary third partials of u must cancel.
    """
    I = range(2)
    d = lambda i,j: int(i == j)
    count = 0
    for K in [F(-5,4),F(0),F(7,3)]:
        def g2(i,j,k,l):
            return -K*(2*d(i,j)*d(k,l)-d(i,k)*d(j,l)-d(i,l)*d(j,k))/3

        def gamma(i,j,k,l):
            return (g2(i,k,j,l)+g2(i,j,k,l)-g2(j,k,i,l))/2

        for p in ((0,1),(2,-3),(-4,5)):
            r = perp(p)
            T = lambda i,j: -r[i]*r[j]
            for a,b,c in ((1,2,3),(-3,0,7),(0,1,0),(5,-1,2)):
                h = ((a,b),(b,c))
                dr = lambda i,k: perp((h[0][k],h[1][k]))[i]
                for u3 in ((0,0,0,0), (11,3,-5,8), (2,-1,7,-9)):
                    ddr = lambda i,k,l: perp((u3[k+l],u3[1+k+l]))[i]
                    result = F(0)
                    for i,j in product(I,repeat=2):
                        det_g_ij = g2(0,0,i,j)+g2(1,1,i,j)
                        result -= (ddr(i,i,j)*r[j]+r[i]*ddr(j,i,j)
                                   +dr(i,i)*dr(j,j)+dr(i,j)*dr(j,i))
                        result -= det_g_ij*T(i,j)
                        for k in I:
                            result += (gamma(i,j,k,i)*T(k,j)
                                       +gamma(j,j,k,i)*T(i,k))
                    check(result + K*dot(p,p)==2*(a*c-b*b),
                          "normal-coordinate Hessian commutator")
                    count += 1
    return count


def jump_tests():
    count = 0
    for m in range(-30,30):
        n = unit(F(m,11))
        for k in (0,1,4,5,7,9,10,11):
            a,b = unit(F(k,11))
            p,q = rot(n,(a,b)),rot(n,(-a,b))
            D0,D1 = [sub(flux(i,p),flux(i,q)) for i in range(2)]
            pair = dot(n,D0),dot(n,D1)
            cost = (2*a)**3/6
            check(pair == times(cost,rot(n,n)), "oriented jump formula")
            check(det(D0,D1) == F(8,9)*a**4*(3-2*a*a), "chord determinant")
            check(det(D0,D1) >= (2*a)**4/18, "chord coercivity")
            check(2*(a*a*a-a**3/3) == cost, "one dimensional action")
            # An orientation-reversing change of frame conjugates the pair.
            ref = lambda z: (z[0],-z[1])
            rp,rq,rn = ref(p),ref(q),ref(n)
            reflected = tuple(dot(rn,sub(flux(i,rp),flux(i,rq))) for i in range(2))
            check(reflected == ref(pair), "reflected chart")
            count += 1
    check(F(2)**3/6 == F(4,3), "boundary reversal")
    return count


def cut_tests():
    """Test the pairing for arbitrary order, zero differences and reversal.

    Avoid normalizing the chord. The polynomial RHS is |h|^2 times
    (h_1^2-h_2^2, 2 h_1 h_2) divided by six, also when h = 0.
    """
    states = [unit(F(i, 7)) for i in range(-9, 10)] + [(F(-1), F(0))]
    count = equal = 0
    for q, p in product(states, repeat=2):
        h = sub(q, p)
        B = [sub(flux(i, q), flux(i, p)) for i in range(2)]
        vector = tuple(dot(row, h) for row in B)
        check(vector == times(dot(h, h)/6, rot(h, h)), "cut normal pairing")
        check(dot(vector, vector) == (dot(h, h)**2/6)**2, "cut variation")
        if q == p:
            equal += 1
            check(vector == (0, 0), "contact diagonal")
        count += 1
    for n in states:
        outward = tuple(dot(sub(flux(i, times(-1, n)), flux(i, n)), n)
                        for i in range(2))
        check(times(-1, outward) == times(F(4, 3), rot(n, n)), "cut boundary sign")
    check((count, equal) == (400, 20), "cut coverage")
    return count, equal


def young_tests():
    # Use a rational norm of the trace-free pair and either sign of the well error.
    count = 0
    for t, radius, tr, scale, defect in product(
            (F(-3, 4), F(0), F(2)), (0, 1, 3), (-2, 0, 5),
            (F(1, 7), F(1), F(3, 2)), (F(-2), F(0), F(1, 3))):
        x, y = times(radius, unit(t))
        a, b, c = (tr+x)/2, y/2, (tr-x)/2
        eps = scale**2
        e = (eps*(a*a+2*b*b+c*c)+defect**2/eps)/2
        slack = e-eps*(a*c-b*b)-abs(defect)*radius
        check(slack == (scale*radius-abs(defect)/scale)**2/2,
              "Young slack with signed determinant")
        count += 1
    check(count == 243, "Young coverage")
    return count


def arc_tests():
    """Equation (22). Test the primitive before taking a scalar projection.

    In fixed axes write P(theta) = e(theta) - theta J e(theta).
    The rational variables s,c describe the endpoint directions. The
    coefficient alpha is independent of (s,c) in the polynomial identity.
    We do not evaluate any inverse trigonometric function.
    """
    def primitive(v, theta):
        return sub(v, times(theta, perp(v)))

    count, equal = 0, 0
    for m in (F(-7, 5), F(0), F(11, 7)):
        for r in (F(-2), F(0), F(1, 3), F(1)):
            axis = unit(r)
            for t in (F(0), F(1, 100), F(3, 5), F(1), F(7, 3)):
                c, s = unit(t)
                p, q = rot(axis, (c, s)), rot(axis, (c, -s))
                h = sub(p, q)
                chord = 2*s
                check(dot(h, h) == chord**2, "chord length")
                for alpha in ((F(0),) if not s else (F(1, 5), F(5, 2))):
                    diff = sub(primitive(p, m+alpha), primitive(q, m-alpha))
                    pairing = dot(diff, h)
                    check(pairing == 2*chord*(s-alpha*c), "arc product")
                    # Differentiate the scalar gap with s'=c and c'=-s.
                    derivative = 2*(c-c+alpha*s)-2*s**2*c
                    check(derivative == 2*s*(alpha-s*c), "gap derivative")
                    check(1-(c*c-s*s) == 2*s*s, "derivative of alpha-sc")
                    if p == q:
                        check(chord == alpha == pairing == chord**4/12 == 0,
                              "diagonal equality without division")
                        check(diff == (0, 0), "contact flux")
                        equal += 1
                    else:
                        check(chord > 0, "nonzero wall")
                        check(pairing/chord == 2*(s-alpha*c), "wall projection")
                    count += 1
    check(equal == 12 and count == 108, "arc coverage")
    return count, equal


def clipping_tests():
    count = 0
    for t in [F(-3,2),F(-1),F(0),F(1,4),F(3,4),F(1),F(4)]:
        p = unit(t)
        q = (F(1),F(0))
        c,s = p
        chord2 = dot(sub(p,q),sub(p,q))
        for N in (2,3,4,7,11):
            z = q
            S = (F(0),F(0))
            for _ in range(N):
                S = sub(S,times(-1,z))
                z = rot(z,p)
            L = dot(S,S)/N
            check(chord2*L == dot(sub(q,z),sub(q,z))/N,"Fejer tail")
            # The primitive cancels from the contraction for every pair.
            b = F(5,11)
            Y = (1-c)*b
            Yprime = s*b+(1-c)*F(2,3)*(L-1)
            B = sub(times(Yprime,p),times(Y,perp(p)))
            err = chord2**2/6-dot(B,sub(q,p))
            check(err == L*chord2**2/6, "cut entropy")
            check(0 <= err <= F(2,3*N)*chord2, "cut remainder")
            count += 1
    # In graph coordinates use positive definite g = [[A,B],[B,C]].
    for A,B,C in [(1,0,1),(5,-2,2),(2,1,4),(13,5,2)]:
        d = A*C-B*B
        for slope in [F(-2),F(0),F(4,5)]:
            length_sq = A+2*B*slope+C*slope**2
            ell_sq = F(1,d)*(C*slope**2+2*B*slope+A)
            check(d*ell_sq == length_sq,"metric boundary length")
            check(F(16,6)**2*d*ell_sq/4 == F(4,3)**2*length_sq,
                  "clamped strip Jacobian")
    return count



def interaction_tests():
    """Check finite arc overlaps and the algebra in the translation identity."""
    overlaps = 0
    for n in (8, 12, 20, 32):
        # Semicircle endpoints lie between cells. Distances are in cell units.
        for m in range(n//2+1):
            diff = [int((i-m) % n < n//2) - int(i < n//2) for i in range(n)]
            for j in range(n//4+1):
                observed = sum(diff[i]*diff[(i+j) % n] for i in range(n))
                formula = 2*(max(m-j, 0)-max(m-n//2+j, 0))
                check(observed == formula, "semicircle correlation")
                overlaps += 1
    check(overlaps == 262, "angular coverage")

    # Independent values and derivatives of two fields at x and x+h.
    def add(u, v):
        return u[0]+v[0], u[1]+v[1]

    jets = 0
    for a, b, c, d in product((F(-2), F(0), F(3, 4)), repeat=4):
        U, V, Uh, Vh = (a, b), (c, d), (b-c, 1+d), (a+c, b-d)
        Ux, Vx, Vy = (d, 1+a), (b+d, c), (a-2, c+b)
        Uhx, Vhx, Vhy = (c+1, b), (d-b, a), (b-1, c+d)
        du, dv = sub(Uh, U), sub(Vh, V)
        lhs = det(Uhx, dv) + det(du, Vhx)
        source = det(add(Ux, Vy), Vh) - det(add(Uhx, Vhy), V)
        dx = det(sub(Uhx, Ux), Vh) + det(du, Vhx)
        dy = det(Vhy, V) + det(Vh, Vy)
        check(lhs == source+dx+dy, "translation product rule")
        jets += 1

    # Integral over x in (-1,1) of (1-x^2)/2 on the outgoing half-disk.
    out = F(1)-F(1, 3)
    check(2*out/8 == F(1, 6) and 8*out/4 == F(4, 3), "disk projections")
    return overlaps, jets


def warp_tests():
    # Per 2 pi, on a polar disk with metric dr^2+f(r)^2 dtheta^2.
    # For V = sign*|r-a| compute the curvature integral by integrating
    # polynomial coefficients directly. The extreme V=+/-r uses a=0.
    def val(f, r):
        return sum(u*r**i for i,u in enumerate(f))

    def integral(f, x, y):
        return sum(u*(y**(i+1)-x**(i+1))/(i+1) for i,u in enumerate(f))

    M = F(4)
    count = 0
    for c,d in [(0,0), (F(-1,6),F(1,120)), (F(1,6),F(1,120)),
                (F(-1,4),F(1,8)), (F(1,3),F(-1,7))]:
        f = [F(0),F(1),F(0),F(c),F(0),F(d)]
        df = [i*f[i] for i in range(1,len(f))]
        curvature = [-i*df[i] for i in range(1,len(df))]  # K f = -f''
        for R in [F(1,2), F(3,4), F(1)]:
            check(integral(curvature,0,R)+val(df,R)==1,"Gauss-Bonnet disk")
            for a in [F(0), R/5, 2*R/3]:
                weighted = []
                for sign in [1,-1]:
                    # M-V = constant + slope*r on either side.
                    area = F(0)
                    for x,y,side in [(F(0),a,-sign),(a,R,sign)]:
                        area += ((M+side*a)*integral(curvature,x,y)
                                 -side*integral([F(0)]+curvature,x,y))
                    boundary = (M-sign*(R-a))*val(df,R)
                    weighted.append(area+boundary)
                    # Disk component occurs exactly when t>V(0).
                    euler = M-sign*a
                    H = sign*val(f,R)
                    check(euler-area-boundary-H == -2*sign*val(f,a),
                          "signed radial wall including curvature")
                    count += 1
                check(sum(weighted)==2*M,"opposite weighted curvature cancellation")
    return count


def polar_tests():
    # Polar-frame flux contraction, including the two radial directions.
    tip = (F(-1), F(0))
    states = [unit(F(i, 7)) for i in range(-9, 10)] + [tip]
    count = 0
    for p in states:
        w = p[0]
        A, B = 1+w**3, 1+3*w-2*w**3
        radial = sub(flux(0, p), flux(0, tip))[0]
        transverse = sub(flux(1, p), flux(1, tip))[1]
        check(abs(B) <= 2*A and A >= 3*(1+w)/4, "polar weight bounds")
        for b in [F(i, 12) for i in range(4, 13)]:
            a = 2-b
            contraction = a*radial + 2*b*transverse
            check(contraction == F(2, 3)*(a*A+b*B), "polar contraction")
            error = contraction - dot(sub(p, tip), sub(p, tip))**2/6
            check(error == F(2, 3)*(1-w*w)*(1+(3*b-2)*w) >= 0,
                  "sharp polar estimate")
            count += 1
    return count


def main():
    local_flux_tests()
    print("PASS  moving frames, Hessian contraction, radial Ricci term and annulus")
    print("PASS ",metric_jet_tests(),"normal-coordinate commutators")
    print("PASS ",jump_tests(),"jump and reflection cases")
    count, equal = cut_tests()
    print("PASS ", count, "ordered cut pairs including", equal, "equal pairs and 20 boundary signs")
    print("PASS ", young_tests(), "Young slack cases")
    count, equal = arc_tests()
    print("PASS ", count, "arc product cases including", equal, "equal pairs")
    print("PASS ",clipping_tests(),"Fejer cases and metric graph factors")
    print("PASS ",warp_tests(),"warped-disk cases with both wall signs")
    print("PASS ",polar_tests(),"polar stability contractions")
    overlaps, jets = interaction_tests()
    print("PASS ", overlaps, "arc overlaps,", jets, "translation jets and both disk factors")
    print("Exact arithmetic only. The continuum arguments are analytic.")


if __name__ == "__main__":
    main()

