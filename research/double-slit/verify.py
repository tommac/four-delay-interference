"""Offline numerical checks for the four-delay paper using the Python standard library."""

import csv
from fractions import Fraction as Q
from hashlib import sha256
from math import cos, exp, isclose, log, pi, sin, sqrt
from pathlib import Path


def moments(nodes):
    return tuple(sum(weight * q**j for weight, q in nodes) for j in range(3))


def rational_cone_witness(low, high):
    """Exact box-cone check over Q; returns a witness in B cap C or None."""
    if any(low[j] > high[j] for j in range(3)):
        return None
    m1_star = max(low[1], low[2], Q(0))
    if high[2] < 0 or m1_star > min(high[0], high[1]) or m1_star**2 > high[0] * high[2]:
        return None
    witness = (high[0], m1_star, min(high[2], m1_star))
    assert all(low[j] <= witness[j] <= high[j] for j in range(3))
    assert witness[0] >= witness[1] >= witness[2] >= 0
    assert witness[0] * witness[2] >= witness[1]**2
    return witness


def exact_checks():
    single = moments([(Q(2,5), Q(1,2))])
    mixed = moments([(Q(1,5), Q(1,5)), (Q(1,5), Q(4,5))])
    assert single[:2] == mixed[:2] == (Q(2,5), Q(1,5))
    assert single[2] == Q(1,10) and mixed[2] == Q(17,125)
    a, b, c = mixed
    d = a*c-b*b
    e = d/(a+2*b+c)
    assert d == Q(9,625) and e == Q(1,65)
    gains = (e/2, -e/2, e/2, -e/2)
    assert max(abs(g) for g in gains) == Q(1,130)
    assert tuple(gains[j]-gains[j+1] for j in range(3)) == (e, -e, e)
    q = (b+c)/(a+b)
    nearest = moments([((a+b)**2/(a+2*b+c), q)])
    assert q == Q(14,25) and tuple(x-y for x,y in zip(mixed, nearest)) == (e,-e,e)
    biased = (single[0]+Q(1,200), single[1]-Q(1,200), single[2]+Q(1,200))
    assert biased[0]*biased[2]-biased[1]**2 == Q(9,2000)

    # Exact cone intersection check on two-rate (inside cone) vs negative-D (outside cone).
    eps = Q(1, 200)
    assert rational_cone_witness([x - eps for x in mixed], [x + eps for x in mixed]) is not None
    # Rational negative-D triple (2/5, 3/10, 1/10) has D = -1/20 and distance 1/22 > 1/23:
    neg_triple = (Q(2,5), Q(3,10), Q(1,10))
    assert neg_triple[0]*neg_triple[2] - neg_triple[1]**2 == Q(-1,20)
    assert rational_cone_witness([x - Q(1,23) for x in neg_triple],
                                 [x + Q(1,23) for x in neg_triple]) is None
    assert rational_cone_witness([x - Q(1,22) for x in neg_triple],
                                 [x + Q(1,22) for x in neg_triple]) is not None

    # Construct a measure for rational moment triples throughout the open strip.
    tested = 0
    for ri in range(1,20):
        mean = Q(ri,20)
        for k in range(1,20):
            variance = mean*(1-mean)*Q(k,20)
            x = (mean-variance/(1-mean))/2
            y = mean+variance/(mean-x)
            p = (y-mean)/(y-x)
            assert 0 < x < mean < y < 1 and 0 < p < 1
            assert moments([(p,x),(1-p,y)]) == (1,mean,mean**2+variance)
            tested += 1
    print(f"Exact one-rate and two-rate designs, calibration margins 1/65 and 1/130, "
          f"cone witness checks, and {tested} converse constructions passed.")


def check_filters():
    # Midpoint quadrature of the positive and reversed rectangular histories.
    n = 360
    t = [(j+.5)/n for j in range(n)]
    signs = [1 if x<.5 else -1 for x in t]
    atten = []
    for s in ([1]*n, signs):
        atten.append(sum(s[i]*s[j]*exp(-abs(t[i]-t[j])) for i in range(n) for j in range(n))/(2*n*n))
    echo = .9**(atten[1]/atten[0])
    assert abs(echo-.983458) < .00001
    # A stationary damped oscillator appears as a single exponential on this grid.
    width, step, rate = .09, 1., .67
    lobe = [(i+.5)*width/32 for i in range(32)]
    def response(gap):
        lags = [width-u+gap+v for u in lobe for v in lobe]
        return 2*(width/32)**2*sum(exp(-rate*s)*cos(2*pi*s/step) for s in lags)
    at_zero = response(0)
    assert at_zero > 0
    for j in range(9):
        assert isclose(response(j*step), at_zero*exp(-rate*j*step), rel_tol=1e-12)
    assert isclose(response(step/2), -at_zero*exp(-rate*step/2), rel_tol=1e-12)
    angles = [cos(pi*(j+3)/6) for j in range(4)]
    a,b,c = [angles[i]-angles[i+1] for i in range(3)]
    assert a>b>c>0 and abs((a*c-b*b)-(sqrt(3)-2)/4)<1e-14
    # Published Bach et al. (New J. Phys. 2013) slit geometry: 62 nm width, 272 nm spacing.
    z_pub = pi * 62 / (2 * 272)
    incoh_pub = (sin(z_pub) / z_pub)**2
    assert abs(incoh_pub - 0.95799073) < 1e-8
    print(f"Direct arm-swap quadrature {echo:.6f}, damped oscillator grid and half step, "
          f"negative control, and published Bach incoherent ratio {incoh_pub:.4f} passed.")


def check_image():
    path = Path(__file__).with_name("bach-3d-centers.csv")
    assert sha256(path.read_bytes()).hexdigest()=="64233cf2db0b73099e45e92076af9578dff95404d281a22526782f458efaf0fd"
    with path.open() as handle:
        rows = [row for row in csv.DictReader(handle) if row["threshold"]=="80"]
    upper = sum(float(row["y_px"])<200 for row in rows)
    assert (upper,len(rows)-upper)==(325,285)
    # Re-score the upper-band maximum-likelihood coefficients on the lower
    # coordinates. reproduce_paper.py estimates these coefficients from scratch.
    baseline = (-.231402875783, -.493844161295, 0., 0., 0.)
    fringes = (-.251499385546, -.354204230698, .440408288051, 5.342517418327, -.658806428650)
    def conditional_score(params):
        b1,b2,contrast,cycles,phase = params
        rates = []
        for x in range(10,890):
            t = (x+.5-450)/880
            rates.append(exp(b1*2*t+b2*(2*t)**2)*(1+contrast*cos(2*pi*cycles*t+phase)))
        total = sum(rates)
        return sum(log(rates[int(float(row["x_px"]))-10]/total)
                   for row in rows if float(row["y_px"]) >= 200)
    gain = conditional_score(fringes)-conditional_score(baseline)
    assert abs(gain-1.564)<.0005
    print(f"Coordinate hash and counts 325/285 passed; held-out log-score gain {gain:.3f} nats.")


if __name__ == "__main__":
    exact_checks()
    check_filters()
    check_image()
