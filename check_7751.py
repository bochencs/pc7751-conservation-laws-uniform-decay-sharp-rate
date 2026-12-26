"""Rational consistency checks for selected calculations in PROOF-7751.md."""

from fractions import Fraction as Q
from itertools import product
from random import Random


def profile_checks():
    # Exact composition of the scalar component of a profile vector
    # e(u,v,sigma)=1+u+u^2+v(u*sigma+sigma^2)+v^2*sigma^3.
    # The calculation from (15) to (16) only needs the chain rule, so
    # arbitrary smooth component jets are allowed.
    count = 0
    for u, v, w, vx, wx, speed, base in product(
        (Q(-1, 2), Q(2, 3)), (Q(-3, 2), Q(1, 3), Q(2)), (Q(0), Q(1, 4), Q(-1)),
        (Q(-4, 5), Q(0), Q(3)), (Q(3, 2), Q(-1, 7)), (Q(-1, 3), Q(2)), (Q(1), Q(-2)),
    ):
        r = w/v
        rx = (wx-r*vx)/v
        theta = r-r**3/3
        first = 1-r*r
        second = -2*r
        sig = base-theta
        sigx = -first*rx
        e = 1+u+u*u+v*(u*sig+sig**2)+v*v*sig**3
        ux = v*e
        eu = 1+2*u+v*sig
        ev = u*sig+sig**2+2*v*sig**3
        es = v*(u+2*sig)+3*v*v*sig**2
        ex = eu*ux+ev*vx+es*sigx
        evx = ux*sig+(u+2*sig)*sigx+2*vx*sig**3+6*v*sig**2*sigx
        esx = vx*(u+2*sig)+v*(ux+2*sigx)+6*v*vx*sig**2+6*v*v*sig*sigx
        # Formula (15), differentiate the two composite partials separately.
        pvx = ex+vx*ev+v*evx+rx*(first+r*second)*es+r*first*esx
        pwx = -second*rx*es-first*esx
        a, c = vx-speed*v, wx-speed*w
        omega = w-base*v
        left = a*pvx+c*pwx+(sigx*v*v+2*sig*v*vx)*ev+sig*v*v*evx-v*eu*omega*e
        right = v*(a-omega)*eu*e+(2*vx*(a+sig*v)-first*rx*v*v)*ev
        right += v*(a+sig*v)*evx-v*rx*(second*rx*es+first*esx)
        assert left == right
        count += 1
    return count


def crossing_checks():
    # The map from (w,z) to (u,v) is (w+p*w*z, z+q*w*z).
    # The coordinate vectors commute before normalizing by arbitrary
    # scalar factors h1,h2. These factors may vary transversely.
    count = 0
    for p, q, w, z, k, l, gap in product(
        (Q(-2), Q(1), Q(3)), (Q(-2), Q(1)), (Q(1, 8), Q(-1, 10)), (Q(1, 7), Q(-1, 11)),
        (Q(-2), Q(1), Q(3)), (Q(-3), Q(1)), (Q(1), Q(4), Q(2, 3)),
    ):
        det = 1+p*z+q*w
        h1, h2 = 1+k*z, 1+l*w
        # r1=h1*d_w, r2=h2*d_z in physical coordinates.
        dr1r2 = (h2*(k*(1+p*z)+h1*p), h2*(k*q*z+h1*q))
        dr2r1 = (h1*(l*p*w+h2*p), h1*(l*(1+q*w)+h2*q))
        transfer = tuple(gap*(x-y) for x,y in zip(dr1r2,dr2r1))
        first = ((1+q*w)*transfer[0]-p*w*transfer[1])/det
        second = (-q*z*transfer[0]+(1+p*z)*transfer[1])/det
        assert first-gap*h2*k == 0
        assert second+gap*h1*l == 0
        count += 1
    return count


def iteration_checks():
    count = 0
    for m, d, ratio in product((3, 8, 15), (Q(1, 16), Q(1, 32), Q(1, 64)), (Q(1, 4), Q(1, 3))):
        coefficient = (1-d)**m+ratio*(1-(1-d)**m)
        assert coefficient <= 1-d/2
        count += 1
    rng = Random(7751)
    for _ in range(800):
        cap = 2**16
        radius = rng.randrange(1, 500)
        good = bad = 0
        for _ in range(35):
            factor = rng.choice((2, 2, 2, 3))
            if factor*radius < cap and rng.randrange(5):
                good += radius
                radius *= factor
            else:
                bad += radius
                radius = rng.randrange(1, cap//4)
        assert good <= bad+cap
        count += 1
    return count


if __name__ == "__main__":
    print("profile derivative identities", profile_checks())
    print("Riemann-coordinate crossing cancellations", crossing_checks())
    print("threshold and adaptive-time bounds", iteration_checks())

