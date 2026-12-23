#!/usr/bin/env python3
"""Numerical checks of the closed-form statements of the paper. Python standard library only.

Each check is named by the LaTeX label of the statement it tests (see sections/*.tex).

Each check names the statement it tests. A check is not a proof and is not used as one; it guards
the formulas of the text against slips of sign, index and constant. Exit status 1 if any fails.
"""
import cmath
import math
import random
import sys
from decimal import Decimal, getcontext
from fractions import Fraction

TWO_PI = 2.0 * math.pi
PHI = (1.0 + math.sqrt(5.0)) / 2.0
RHO = 1.3247179572447460                      # plastic number
random.seed(20261223)
FAILED = []


def check(name, ok, detail=""):
    print("  %-4s %s%s" % ("ok" if ok else "FAIL", name, ("   [" + detail + "]") if detail else ""))
    if not ok:
        FAILED.append(name)


def wrap(x):
    return x - TWO_PI * math.ceil(x / TWO_PI - 0.5)


def rnd_c(rmax):
    return rmax * math.sqrt(random.random()) * cmath.exp(1j * TWO_PI * random.random())


def lift(gamma, p, n, twist=None):
    """w_1 ... w_n of the lift (Definition 3.1); twist[j] in turns is taken off the phase of X_{j+1}."""
    c = cmath.exp(gamma)
    w, out = gamma, [gamma]
    for j in range(n - 1):
        x = c * cmath.exp(-p * w)
        if twist:
            x *= cmath.exp(-1j * TWO_PI * twist[j])
        w = p * w + cmath.log(1.0 + x)
        out.append(w)
    return out


def cstar(p):
    return (p - 1.0) / p ** (p / (p - 1.0))


def rout(p):
    return 2.0 ** (1.0 / (p - 1.0))


print("check_claims.py")

# ---------------------------------------------------------------- Proposition 3.2: the lift is a branched orbit
worst = 0.0
for p in (2.5, PHI, 7.0 / 3.0, 2.0 + 0.3j):
    for _ in range(200):
        g = complex(random.uniform(-1.5, 0.8), random.uniform(-9.0, 9.0))
        w = lift(g, p, 6)
        c = cmath.exp(g)
        for a, b in zip(w, w[1:]):
            lhs, rhs = cmath.exp(b), cmath.exp(p * a) + c
            if abs(rhs) < 1e100:
                worst = max(worst, abs(lhs - rhs) / max(abs(rhs), 1e-300))
check("[prop:lift-basic]  exp(F_c(w)) = exp(p w) + c", worst < 1e-9, "%.1e" % worst)

# ---------------------------------------------------------------- Lemma 3.5: two radii, on random branches
def random_branched(c, p, n, kmax=3):
    """Moduli of a branched orbit with a random sheet at every level."""
    z, out = c, [abs(c)]
    for _ in range(n - 1):
        w = cmath.log(z) + 1j * TWO_PI * random.randint(-kmax, kmax)
        z = cmath.exp(p * w) + c
        out.append(abs(z))
        if abs(z) > 1e50 or z == 0:
            break
    return out

ok_a = ok_b = ok_c = True
for p in (1.3, PHI, 2.5, 3.7):
    x0 = p ** (-1.0 / (p - 1.0))
    for _ in range(300):
        c = rnd_c(cstar(p))
        ok_a &= max(random_branched(c, p, 120)) <= x0 * (1 + 1e-12)
        c = rout(p) * (1.0 + 2.0 * random.random()) * cmath.exp(1j * TWO_PI * random.random())
        mod = random_branched(c, p, 40)
        ok_b &= min(mod) >= abs(c) * (1 - 1e-12)
        ok_c &= all(abs(c) / m ** p <= 0.5 + 1e-12 for m in mod if m < 1e40)
check("[lem:radii](a)  |c| <= c*: every branch bounded by p^(-1/(p-1))", ok_a)
check("[lem:radii](b)  |c| >= 2^(1/(p-1)): |z_n| >= |c| and |X_n| <= 1/2 on every branch", ok_b and ok_c)
esc = True
for p in (PHI, 2.5):
    x = c = cstar(p) * 1.01
    for _ in range(5000):
        x = x ** p + c
        if x > 1e6:
            break
    esc &= x > 1e6
check("[cor:sandwich]  c* cannot be enlarged: the real orbit of 1.01 c* is unbounded", esc)

# ---------------------------------------------------------------- Proposition 3.8: symmetry
worst = 0.0
for p in (2.5, PHI):
    for m in (1, 2, -3):
        g = complex(-0.3, 1.1)
        alpha = TWO_PI * m / (p - 1.0)
        w = lift(g, p, 6)                                     # any branched orbit will do
        c2 = cmath.exp(g + 1j * alpha)
        for a, b in zip(w, w[1:]):
            worst = max(worst, abs(cmath.exp(b + 1j * alpha) - (cmath.exp(p * (a + 1j * alpha)) + c2)) / abs(cmath.exp(b)))
check("[prop:symmetry]  w_n + 2 pi i m/(p-1) is a branched orbit of c exp(2 pi i m/(p-1))", worst < 1e-9, "%.1e" % worst)

# ---------------------------------------------------------------- Proposition 3.9: irrational exponents
def best_branch(z, c, p, want_large, kmax=400):
    base = cmath.log(z)
    best = None
    for k in range(-kmax, kmax + 1):
        v = cmath.exp(p * (base + 1j * TWO_PI * k)) + c
        if best is None or (abs(v) > abs(best) if want_large else abs(v) < abs(best)):
            best = v
    return best

p = PHI
c = 1.05 * cstar(p) * cmath.exp(2.0j)
z, escaped = c, False
for _ in range(400):
    z = best_branch(z, c, p, True)
    if abs(z) > max(abs(c), rout(p)) + 1:
        escaped = True
        break
check("[prop:irrational-sets]  irrational p, |c| = 1.05 c*: some branched orbit escapes", escaped)
c = 0.97 * rout(p) * cmath.exp(0.7j)
z, inside = c, True
for _ in range(300):
    z = best_branch(z, c, p, False)
    inside &= abs(z) <= abs(c) * (1 + 1e-9)
check("[prop:irrational-sets]  irrational p, |c| = 0.97 R_p: some branched orbit stays in |z| <= |c|", inside)

# ---------------------------------------------------------------- Proposition 3.10: the band
ok = True
for p in (2.5, PHI, 3.7):
    band = math.pi / (p - 1.0)
    for _ in range(400):
        g = complex(random.uniform(-2.0, 0.3), random.uniform(-12.0, 12.0))
        th = [w.imag for w in lift(g, p, 9)]
        for a, b in zip(th, th[1:]):
            if abs(a) > band and abs(a) < 1e6:
                ok &= abs(b) - band >= p * (abs(a) - band) - 1e-7 * (1 + abs(a))
                ok &= (a > 0) == (b > 0)
check("[prop:band]  outside the band the excess of the angle grows by the factor p", ok)

# ---------------------------------------------------------------- derivative recursion (3.x)
worst = 0.0
for p in (2.5, PHI):
    for _ in range(50):
        g = complex(random.uniform(0.6, 2.0), random.uniform(-3.0, 3.0))
        h = 1e-6
        n = 5
        num = (lift(g + h, p, n)[-1] - lift(g - h, p, n)[-1]) / (2 * h)
        c, w, W = cmath.exp(g), g, 1.0
        for _j in range(n - 1):
            x = c * cmath.exp(-p * w)
            W = (p * W + x) / (1.0 + x)
            w = p * w + cmath.log(1.0 + x)
        worst = max(worst, abs(num - W) / abs(W))
check("[eq:derivative]  W_{n+1} = (p W_n + X_n)/(1 + X_n)", worst < 1e-5, "%.1e" % worst)

# ---------------------------------------------------------------- Proposition 4.1 and Theorem 4.2
worst = 0.0
for p in (2.5, PHI, 7.0 / 3.0, 2.0 + 1.0j):
    for j in (-2, 0, 1):
        g = 1j * math.pi * (2 * j + 1) / (p - 1.0)
        z2 = cmath.exp(p * g) + cmath.exp(g)
        d2 = p * cmath.exp(p * g) + cmath.exp(g)
        worst = max(worst, abs(z2), abs(d2 - (1.0 - p) * cmath.exp(g)))
check("[prop:level2]  zeros of z_2 at i pi (2j+1)/(p-1), simple", worst < 1e-12, "%.1e" % worst)


def turn_around(p, g0, radius, steps=4000):
    """Follow w_2 = log z_2 once around g0; return (change of w_2, measured and predicted change of z_3)."""
    def z2(g):
        return cmath.exp(p * g) + cmath.exp(g)
    g = g0 + radius
    w2 = cmath.log(z2(g))
    start = w2
    for i in range(1, steps + 1):
        g = g0 + radius * cmath.exp(1j * TWO_PI * i / steps)
        cand = cmath.log(z2(g))
        cand += 1j * TWO_PI * round((w2.imag - cand.imag) / TWO_PI)
        w2 = cand
    c = cmath.exp(g)
    return w2 - start, (cmath.exp(p * w2) + c) - (cmath.exp(p * start) + c), (cmath.exp(1j * TWO_PI * p) - 1.0) * cmath.exp(p * start)

ok = True
for p in (2.5, PHI, 7.0 / 3.0):
    dw, dz, pred = turn_around(p, 1j * math.pi / (p - 1.0), 0.05)
    ok &= abs(dw - 1j * TWO_PI) < 1e-9 and abs(dz - pred) < 1e-9 * abs(pred)
dw, dz, pred = turn_around(3.0, 1j * math.pi / 2.0, 0.05)
ok &= abs(dw - 1j * TWO_PI) < 1e-9 and abs(dz) < 1e-12
check("[thm:monodromy]  at level 2: one turn gives Delta w_2 = 2 pi i, Delta z_3 = (e^{2 pi i p} - 1) z_2^p; nothing for integer p", ok)

# ---------------------------------------------------------------- Proposition 4.6(a): near zero
ok = True
for p in (1.5, 2.5, 7.0 / 3.0):
    for _ in range(200):
        c = rnd_c(0.999 * 2.0 ** (-p / (p - 1.0)))
        z = c
        for _n in range(60):
            z = cmath.exp(p * (cmath.log(z) + 1j * TWO_PI * random.randint(-3, 3))) + c
            ok &= abs(z - c) < abs(c)
check("[prop:circles](a)  |c| < 2^(-p/(p-1)): |z_n - c| < |c| on every branch", ok)

# ---------------------------------------------------------------- Proposition 5.1: the mirror
worst = 0.0
for _ in range(500):
    p, c, z = random.choice((2.5, PHI, 3.7)), rnd_c(2.0), rnd_c(3.0)
    f = lambda u: cmath.exp(p * cmath.log(u)) + c
    worst = max(worst, abs(f(z.conjugate()) - (f(z).conjugate() + 2j * c.imag)))
check("[prop:mirror](a)  f(conj z) = conj f(z) + 2 i Im c", worst < 1e-9, "%.1e" % worst)
worst = 0.0
for p in (2.5, PHI):
    c, s = 1.3 * cmath.exp(0.9j), 40.0
    zp, zm = s ** p * cmath.exp(1j * math.pi * p) + c, s ** p * cmath.exp(-1j * math.pi * p) + c
    exact = math.log(abs(zp)) - math.log(abs(zm))
    first = 2.0 * math.sin(math.pi * p) * c.imag / s ** p
    worst = max(worst, abs(exact - first) / (abs(c) ** 2 / s ** (2 * p)))
    worst = max(worst, abs(zm - (zp.conjugate() + 2j * c.imag)) * 1e6)
check("[prop:mirror](b,c)  one-sided values and the jump of ln|z|", worst < 5.0, "remainder/(|c|^2 s^(-2p)) = %.2f" % worst)

# ---------------------------------------------------------------- Proposition 6.x: the c-anchored rule
worst = 0.0
for p in (2.5, PHI):
    for _ in range(200):
        g = complex(random.uniform(-1.0, 0.2), random.uniform(-8.0, 8.0))
        lam = cmath.exp((p - 1.0) * g)
        w, zeta = g, 1.0 + 0j
        for _n in range(7):
            w = g + cmath.log(1.0 + cmath.exp(p * w - g))
            zeta = lam * cmath.exp(p * cmath.log(zeta)) + 1.0
            if abs(zeta) > 1e30:
                break
            worst = max(worst, abs(cmath.exp(w - g) - zeta) / abs(zeta))
check("[prop:c-anchored]  c-anchored rule: zeta -> lambda Pow(zeta, p) + 1", worst < 1e-9, "%.1e" % worst)

# ---------------------------------------------------------------- reference forms from a real positive reference
ok = True
p = 2.5
cref = 0.3
W = [math.log(cref)]
for _ in range(7):
    W.append(math.log(math.exp(p * W[-1]) + cref))
Lref = [W[n + 1] - p * W[n] for n in range(7)]
Xref = [cref * math.exp(-p * W[n]) for n in range(7)]
for _ in range(300):
    g = complex(random.uniform(-1.0, 0.4), random.uniform(-math.pi, math.pi))
    c = cmath.exp(g)
    e1 = g - W[0]
    ez = el = e1                                              # epsilon of the z-form and of the log-form
    wp = g
    lw = lift(g, p, 8)
    for n in range(7):
        if abs(cmath.exp(p * wp)) > 1e30:
            break
        # z-form: the logarithm L of 1 + X that puts Im(eps') into (-pi, pi]
        X = Xref[n] * cmath.exp(e1 - p * ez)
        en = p * ez + cmath.log(1.0 + X) - Lref[n]
        ez = complex(en.real, wrap(en.imag))
        wp = cmath.log(cmath.exp(p * wp) + c)                 # the principal rule
        ok &= abs((W[n + 1] + ez) - wp) < 1e-8 * (1 + abs(wp))
        # log-form: the logarithm L with Im(L - L_ref) in (-pi, pi]
        X = Xref[n] * cmath.exp(e1 - p * el)
        D_ = cmath.log(1.0 + X) - Lref[n]
        el = p * el + complex(D_.real, wrap(D_.imag))
        ok &= abs((W[n + 1] + el) - lw[n + 1]) < 1e-6 * (1 + abs(lw[n + 1]))
check("[prop:reference](a)  from a real positive reference: z-form = principal rule, log-form = lift", ok)

# ---------------------------------------------------------------- Theorem 8.1: the sheet shift
worst = 0.0
for p in (2.5, PHI, 7.0 / 3.0):
    for s in (1.0, 2.0, -3.0, 2.0 / 3.0, 0.37):
        for _ in range(40):
            g = complex(random.uniform(-1.2, 0.6), random.uniform(-3.0, 3.0))
            n = 7
            tw = [((p ** (j + 1) - 1.0) * s) % 1.0 for j in range(n)]
            w = lift(g + 1j * TWO_PI * s, p, n)
            v = lift(g, p, n, tw)
            for j in range(n):
                d = w[j] - (1j * TWO_PI * p ** j * s + v[j])
                worst = max(worst, abs(d) / (1.0 + abs(w[j])))
check("[thm:sheet-shift]  w_n(gamma + 2 pi i s) = 2 pi i p^(n-1) s + v_n with twists fract((p^n - 1) s)", worst < 1e-7, "%.1e" % worst)

ok = True
for a, b in ((5, 2), (7, 3), (3, 2), (7, 4)):
    p = Fraction(a, b)
    for n in (2, 3, 4):
        target = Fraction(b ** (n - 1), a - b)
        ok &= all(((p ** j - 1) * target).denominator == 1 for j in range(1, n))
        smaller = False
        for den in range(1, 61):                              # every s = num/den below the target, den <= 60
            num = 1
            while Fraction(num, den) < target:
                s = Fraction(num, den)
                if all(((p ** j - 1) * s).denominator == 1 for j in range(1, n)):
                    smaller = True
                num += 1
        ok &= not smaller
check("[cor:periods](b)  no positive shift below b^(n-1)/(a-b) keeps |z_1| ... |z_n| (denominators up to 60)", ok)

# ---------------------------------------------------------------- Propositions 8.4, 8.5, 8.7: golden and plastic numbers
getcontext().prec = 80
D = Decimal
phi = (D(1) + D(5).sqrt()) / D(2)
rho = D("1.3")
for _ in range(60):                                           # Newton for x^3 = x + 1
    rho = rho - (rho ** 3 - rho - 1) / (3 * rho ** 2 - 1)


def frac(x):
    return x - D(int(x.to_integral_value(rounding="ROUND_FLOOR")))


def dist(x):
    f = frac(x)
    return min(f, 1 - f)

fib = [0, 1]
while len(fib) < 60:
    fib.append(fib[-1] + fib[-2])
ok = True
for k in (1, 2, 5, 13, 34, 97):
    x = frac(k * phi)
    for n in range(1, 40):
        ok &= dist(frac(fib[n] * x) - frac(phi ** n * k)) < D("1e-40")
        ok &= dist(phi ** n * k) <= k * phi ** (-n) + D("1e-40")
        ok &= dist(rho ** n * k) <= 2 * k * rho ** (-D(n) / 2) + D("1e-40")
    ok &= dist(frac(D("0.5") + k / phi) - frac(D("0.5") + x)) < D("1e-40")
    x1, x2 = frac(k * rho), frac(k * rho ** 2)
    ok &= dist(frac(D("0.5") + k / rho) - frac(D("0.5") + x2)) < D("1e-40")
    ok &= dist(frac(D("0.5") + k / rho ** 2) - frac(D("0.5") + x1 - x2)) < D("1e-40")
    A, B, C = [0, 0, 1], [0, 1, 0], [1, 0, 0]               # rho^n = A_n rho^2 + B_n rho + C_n
    for n in range(3, 40):
        A.append(B[n - 1]); B.append(A[n - 1] + C[n - 1]); C.append(A[n - 1])
        ok &= abs(A[n] * rho ** 2 + B[n] * rho + C[n] - rho ** n) < D("1e-40")
        ok &= dist(frac(A[n] * x2 + B[n] * x1) - frac(rho ** n * k)) < D("1e-40")
check("[prop:roberts], [prop:pisot]  twists of phi and of the plastic number; R1, R2 with M = [[0,1],[1,-1]]; Pisot decay", ok)
ok = True
psi = -1 / phi
for m in range(3, 25):
    k = fib[m]
    x = k * phi - fib[m + 1]
    ok &= abs(x + psi ** m) < D("1e-40")
    s = x / D(5).sqrt()
    for n in range(1, 30):
        ok &= abs(fib[n] * x - ((phi ** n - 1) * s + s * (1 - psi ** n))) < D("1e-40")
check("[prop:fibonacci]  F_n x = (phi^n - 1) s + s (1 - psi^n) on the Fibonacci sheets", ok)

# ---------------------------------------------------------------- Proposition 8.9: the symbol
ok = True
for _ in range(5000):
    k = random.randrange(0, 1 << 200)
    m = random.choice((-1, 0, 1, 2))
    if 5 * k // 2 + m >= 0:
        ok &= ((5 * k // 2 + m) & 1) == (((k >> 1) & 1) ^ (m & 1))
check("[prop:symbol](a)  p = 5/2: bit_0(k') = bit_1(k) xor bit_0(m)", ok)
ok = True
s3 = D(3).sqrt()
for _ in range(300):
    k = random.randrange(1, 10 ** 30)
    m = random.choice((-1, 0, 1, 2))
    for q, law in ((s3, lambda s_: frac(s3 * (m - s_))), (phi, lambda s_: frac(phi * m - s_ / phi))):
        s_ = frac(q * k)
        k2 = int((q * k).to_integral_value(rounding="ROUND_FLOOR")) + m
        ok &= dist(frac(q * k2) - law(s_)) < D("1e-30")
check("[prop:symbol](b,c)  closed symbol maps for sqrt 3 and for phi", ok)

# ---------------------------------------------------------------- the spiral chart (8.x)
ga, x0, dx = 0.7, -0.9, 1.6
def spiral(zeta):
    g = ga + (1.0 - 1j * dx / TWO_PI) * cmath.log(zeta)
    n = math.floor((g.real - x0) / dx)
    return g - n * (dx + 1j * TWO_PI)
worst = 0.0
for r in (0.3, 0.71, 1.9):
    worst = max(worst, abs(spiral(complex(-r, 1e-13)) - spiral(complex(-r, -1e-13))))
check("[eq:spiral]  the spiral chart is continuous across the cut of Log", worst < 1e-9, "%.1e" % worst)

# ---------------------------------------------------------------- Propositions 9.1 to 9.3: tetration
worst = 0.0
for _ in range(300):
    g = complex(random.uniform(-2.0, 1.0), random.uniform(-9.0, 9.0))
    kappa = cmath.log(g)
    z, w, v = 1.0 + 0j, None, kappa
    for n in range(1, 7):
        if (g * z).real > 200 or (n > 1 and w.real > 200) or v.real > 200:
            break
        z = cmath.exp(g * z)
        w = g if n == 1 else g * cmath.exp(w)
        v = cmath.exp(v) + kappa
        if abs(w) > 200:
            break
        worst = max(worst, abs(cmath.exp(w) - z) / max(abs(z), 1e-300), abs(w - (v - kappa)) / (1 + abs(w)))
check("[prop:tetration], [prop:kappa]  tetration: exp(w_n) = z_n with w -> gamma e^w, and w_n = E_kappa^n(kappa) - kappa", worst < 1e-8, "%.1e" % worst)
mx = max(math.exp(-math.cos(t)) * math.sin(t - math.sin(t)) for t in (i * math.pi / 200000.0 for i in range(200001)))
ok = abs(mx - 2.1074) < 1e-4 and mx < math.e < math.pi
t = 0.6 * cmath.exp(1.1j)
g = t * cmath.exp(-t)
zf = cmath.exp(t)
ok &= abs(cmath.exp(g * zf) - zf) < 1e-12 and abs(g * zf - t) < 1e-12
check("[prop:shell-thron]  fixed point e^t of e^{gamma z} at gamma = t e^{-t}, multiplier t; max Im gamma = 2.1074 < e < pi", ok, "%.4f" % mx)

# ---------------------------------------------------------------- Proposition 9.x(b): complex exponents
worst = 0.0
for p in (2.0 + 0.3j, 2.0 + 1.0j):
    for j in (-1, 0, 2):
        lam = 1j * math.pi * (2 * j + 1)
        g = lam / (p - 1.0)
        worst = max(worst, abs(cmath.exp(p * g) + cmath.exp(g)) / abs(cmath.exp(g)), abs(cmath.exp((1.0 - p) * g) + 1.0))
check("[prop:complex-lift](b)  complex p: centres of level 2 at Lambda = (2j+1) pi i, where X_1 = -1", worst < 1e-9, "%.1e" % worst)

# ---------------------------------------------------------------- Proposition 10.1: the sine hash
K = 43758.5453


def J0(x):
    if abs(x) < 60.0:                                         # Bessel's integral, midpoint rule
        m = 4000
        return sum(math.cos(x * math.sin((i + 0.5) * math.pi / m)) for i in range(m)) / m
    c8 = x - math.pi / 4.0                                    # Hankel's expansion
    P = 1.0 - 9.0 / (128.0 * x * x)
    Q = -1.0 / (8.0 * x) + 225.0 / (3072.0 * x ** 3)
    return math.sqrt(2.0 / (math.pi * x)) * (P * math.cos(c8) - Q * math.sin(c8))

worst = 0.0
for _ in range(2000):
    x = random.uniform(-50.0, 50.0)
    y = K * math.sin(x)
    a = (cmath.phase(cmath.exp(1j * TWO_PI * (y - math.floor(y)))) / TWO_PI) % 1.0
    d = abs(a - (y - math.floor(y)))
    worst = max(worst, min(d, 1.0 - d))
check("[eq:sinhash]  fract(K sin x) is the argument of exp(2 pi i K sin x) in turns", worst < 1e-9, "%.1e" % worst)
N = 200000
h = [(K * math.sin(n)) % 1.0 for n in range(1, N + 1 + 710)]
e = [cmath.exp(1j * TWO_PI * v) for v in h]
ok = True
detail = []
for j in (1, 2):
    meas = sum(cmath.exp(1j * TWO_PI * j * v) for v in h[:N]) / N
    ok &= abs(meas - J0(TWO_PI * j * K)) < 2e-3
for lag, plus in ((710, False), (355, True), (7, False)):
    if plus:
        meas = sum(e[i + lag] * e[i] for i in range(N)) / N
        pred = J0(4.0 * math.pi * K * abs(math.cos(lag / 2.0)))
    else:
        meas = sum(e[i + lag] * e[i].conjugate() for i in range(N)) / N
        pred = J0(4.0 * math.pi * K * abs(math.sin(lag / 2.0)))
    ok &= abs(meas - pred) < 6e-3
    detail.append("lag %d: %+.4f (%+.4f)" % (lag, meas.real, pred))
check("[prop:sinhash](a,b)  characteristic function J_0(2 pi j K); echoes at the lags 710 and 355", ok, "; ".join(detail))

# ---------------------------------------------------------------- Section 10.2: the circle map
worst = 0.0
Kc, Om = TWO_PI * K, 0.6180339887498949
for n in range(1, 2000):
    x = n / TWO_PI
    step = x + Om - (Kc / TWO_PI) * math.sin(TWO_PI * x)
    d = abs(((x + Om - step) % 1.0) - ((K * math.sin(n)) % 1.0))
    worst = max(worst, min(d, 1.0 - d))
check("[eq:circle]  the sine hash is one step of the circle map at K = 2 pi K_h", worst < 1e-5, "%.1e" % worst)
worst = 0.0
for Kc in (0.5, 1.0, 2.0):
    for _ in range(50):
        mu = 0.95 * cmath.sqrt(random.random()) * cmath.exp(1j * TWO_PI * random.random())
        zs = cmath.acos((1.0 - mu) / Kc) / TWO_PI
        Om_ = (Kc / TWO_PI) * cmath.sin(TWO_PI * zs)
        worst = max(worst, abs(Om_ ** 2 - (Kc * Kc - (1.0 - mu) ** 2) / (TWO_PI ** 2)),
                    abs((zs + Om_ - (Kc / TWO_PI) * cmath.sin(TWO_PI * zs)) - zs))
check("[prop:circle-fixed]  fixed points of the circle map: Omega^2 = (K^2 - (1 - mu)^2)/(2 pi)^2", worst < 1e-12, "%.1e" % worst)

# ---------------------------------------------------------------- Proposition 10.4: the Beltrami coefficient of a twist
def T(x):
    return 0.31 * math.sin(TWO_PI * x) + 0.2 * x * x

def dT(x):
    return 0.31 * TWO_PI * math.cos(TWO_PI * x) + 0.4 * x

worst = 0.0
p = 2.5
for _ in range(40):
    g = complex(random.uniform(-0.5, 0.6), random.uniform(-5.0, 5.0))
    def w2(gm):
        u = p * gm + 1j * TWO_PI * T(gm.imag / TWO_PI)
        return u + cmath.log(1.0 + cmath.exp(gm - u))
    hh = 1e-6
    fx = (w2(g + hh) - w2(g - hh)) / (2 * hh)
    fy = (w2(g + 1j * hh) - w2(g - 1j * hh)) / (2 * hh)
    dz, dzb = 0.5 * (fx - 1j * fy), 0.5 * (fx + 1j * fy)
    u = p * g + 1j * TWO_PI * T(g.imag / TWO_PI)
    X = cmath.exp(g - u)
    tp = dT(g.imag / TWO_PI)
    worst = max(worst, abs(dzb / dz - (-tp / (2 * p + tp + 2 * X))))
check("[prop:beltrami]  Beltrami coefficient -T'/(2p + T' + 2X)", worst < 1e-6, "%.1e" % worst)

# ---------------------------------------------------------------- Proposition 10.5: the first-order coast
worst = 0.0
for p in (2.0, 2.5, PHI):
    a = lambda th: -sum(p ** (-n) * cmath.exp(-1j * p ** n * th) for n in range(1, 60))
    for _ in range(50):
        th = random.uniform(-20.0, 20.0)
        worst = max(worst, abs(a(p * th) - (p * a(th) + cmath.exp(-1j * p * th))))
check("[prop:julia]  a(p Theta) = p a(Theta) + exp(-i p Theta)", worst < 1e-9, "%.1e" % worst)
cJ = 0.01                                                     # and the Julia set of z^2 + c itself
err = 0.0
for i in range(64):
    th = TWO_PI * i / 64.0
    z = 3.0 * cmath.exp(1j * th * 2 ** 0)                     # backward iteration along the external angle
    angs = [th * 2 ** n for n in range(40)]
    z = cmath.exp(1j * angs[-1])
    for n in range(38, -1, -1):
        r = cmath.sqrt(z - cJ)
        z = r if abs(cmath.phase(r * cmath.exp(-1j * angs[n]))) < math.pi / 2 else -r
    pred = 1.0 - cJ * sum(2.0 ** (-n) * math.cos(2 ** n * th) for n in range(1, 40))
    err = max(err, abs(abs(z) - pred))
check("[prop:julia]  Julia set of z^2 + c: |z(theta)| = 1 - c sum 2^-n cos(2^n theta) + O(c^2)", err < 3.0 * cJ * cJ, "error/c^2 = %.2f" % (err / cJ ** 2))

# ---------------------------------------------------------------- further checks
# [thm:no-seam]: |B - gamma| <= 2 |c|^(1-p) / (p - 1) outside the circle R_p
ok = True
for p in (2.5, PHI, 3.7):
    for _ in range(200):
        g = complex(math.log(rout(p)) + 0.01 + 2.0 * random.random(), random.uniform(-9.0, 9.0))
        c, w, B = cmath.exp(g), g, g
        for n in range(1, 12):
            x = c * cmath.exp(-p * w)
            ok &= abs(x) <= abs(c) ** (1.0 - p) * (1 + 1e-9) and abs(x) < 0.5
            ell = cmath.log(1.0 + x)
            B += ell / p ** n
            w = p * w + ell
            if w.real > 300:
                break
        ok &= abs(B - g) <= 2.0 * abs(c) ** (1.0 - p) / (p - 1.0) * (1 + 1e-9)
check("[thm:no-seam]  |c| > R_p: |X_n| <= |c|^(1-p) < 1/2 and |B - gamma| <= 2 |c|^(1-p)/(p-1)", ok)

# [prop:small-c]: trapped inside the band, winding outside it, for a small parameter
ok = True
p = 2.5
band = math.pi / (p - 1.0)
for _ in range(100):
    g = complex(math.log(0.02), random.uniform(-0.9, 0.9) * band)
    ok &= all(abs(w.imag) <= band for w in lift(g, p, 40))
    g = complex(math.log(0.02), random.choice((-1, 1)) * random.uniform(1.05, 1.45) * band)
    th = [abs(w.imag) for w in lift(g, p, 12)]
    ok &= th[-1] > 1e3 and all(b > a for a, b in zip(th, th[1:]))
check("[prop:small-c]  p = 5/2, |c| = 0.02: trapped for |Im gamma| < 0.9 band, winding outside the band", ok)

# [prop:circles](a): on a small circle z_3 is back after b turns and not after fewer (p = 5/2, b = 2)
def follow_circle(p, r, turns, steps=4000):
    g0 = complex(math.log(r), 0.3)
    def z2(g):
        return cmath.exp(p * g) + cmath.exp(g)
    w2 = cmath.log(z2(g0))
    out = {}
    start = cmath.exp(p * w2) + cmath.exp(g0)
    for i in range(1, turns * steps + 1):
        g = g0 + 1j * TWO_PI * i / steps
        cand = cmath.log(z2(g))
        cand += 1j * TWO_PI * round((w2.imag - cand.imag) / TWO_PI)
        w2 = cand
        if i % steps == 0:
            out[i // steps] = abs(cmath.exp(p * w2) + cmath.exp(g) - start) / abs(start)
    return out

d = follow_circle(2.5, 0.2, 4)
check("[prop:circles](a)  p = 5/2 on |c| = 0.2: the continued z_3 returns after 2 and 4 turns, not after 1 or 3",
      d[2] < 1e-9 and d[4] < 1e-9 and d[1] > 1e-3 and d[3] > 1e-3, "%.1e %.1e %.1e %.1e" % (d[1], d[2], d[3], d[4]))

# [cor:mu-jump]: the jump of the smooth count across a seam of level 2 of the principal rule, with its sign
def principal_mu(z, c, p, level, rho_esc=46.0):
    """Continue a principal orbit from z = z_level; smooth count at escape."""
    n = level
    while math.log(abs(z)) <= rho_esc:
        z = cmath.exp(p * cmath.log(z)) + c
        n += 1
    return n - math.log(math.log(abs(z)) / rho_esc) / math.log(p)

ok = True
detail = []
for p, r in ((2.5, 3.0), (2.5, 10.0), (PHI, 40.0)):
    lo, hi = 0.5 * math.pi / p, 1.3 * math.pi / p             # find arg c with z_2 on the negative real axis
    f = lambda th: cmath.phase(-(cmath.exp(p * cmath.log(r * cmath.exp(1j * th))) + r * cmath.exp(1j * th)))
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if (f(lo) > 0) == (f(mid) > 0):
            lo = mid
        else:
            hi = mid
    c = r * cmath.exp(1j * lo)
    s_ = abs(cmath.exp(p * cmath.log(c)) + c)
    zp, zm = s_ ** p * cmath.exp(1j * math.pi * p) + c, s_ ** p * cmath.exp(-1j * math.pi * p) + c
    jump = principal_mu(zp, c, p, 3) - principal_mu(zm, c, p, 3)
    exact = -math.log(math.log(abs(zp)) / math.log(abs(zm))) / math.log(p)
    first = -2.0 * math.sin(math.pi * p) * c.imag / (s_ ** p * math.log(abs(zm)) * math.log(p))
    oterm = abs(c) / (min(math.log(abs(zp)), math.log(abs(zm))) * min(abs(zp), abs(zm)) ** p)
    ok &= abs(jump - exact) <= 4.0 * oterm + 1e-13 and abs(first / exact - 1.0) < 0.05
    detail.append("%.3e (%.3e)" % (jump, first))
check("[cor:mu-jump]  mu+ - mu- = -ln(rho+/rho-)/ln p, about -2 sin(pi p) Im c/(s^p rho ln p)", ok, "; ".join(detail))

# [prop:sinhash](c): the Jacobi-Anger expansion on the integers, for a small K
def Jm(m, x, steps=2000):
    return sum(math.cos(m * (i + 0.5) * math.pi / steps - x * math.sin((i + 0.5) * math.pi / steps)) for i in range(steps)) / steps

Ksmall = 0.3
coef = {m: Jm(m, TWO_PI * Ksmall) for m in range(-30, 31)}
worst = max(abs(cmath.exp(1j * TWO_PI * Ksmall * math.sin(n)) - sum(coef[m] * cmath.exp(1j * m * n) for m in coef)) for n in range(1, 60))
check("[prop:sinhash](c)  exp(2 pi i K sin n) = sum_m J_m(2 pi K) exp(i m n)", worst < 1e-9, "%.1e" % worst)

# [prop:julia]: the invariant curve of the lift near the unit circle, for a non-integer exponent
def eta_curve(theta, c, p, depth=40):
    """eta_c(theta) from the fixed-point equation, by pulling back along theta, p theta, p^2 theta, ..."""
    e = 0j
    for n in range(depth - 1, -1, -1):
        th = theta * p ** n
        x = 0j
        for _ in range(60):
            x = (e - cmath.log(1.0 + c * cmath.exp(-1j * p * th - p * x))) / p
        e = x
    return e

worst = 0.0
for p, cc in ((2.5, 0.01), (PHI, 0.004)):
    assert cc < (p - 1.0) * math.exp(-p) / (2.0 * p)
    for _ in range(40):
        th = random.uniform(-3.0, 3.0)
        e0, e1 = eta_curve(th, cc, p), eta_curve(p * th, cc, p, depth=39)
        w0 = 1j * th + e0
        worst = max(worst, abs((p * w0 + cmath.log(1.0 + cc * cmath.exp(-p * w0))) - (1j * p * th + e1)))   # F_c(w(th)) = w(p th)
        a1 = -sum(p ** (-n) * cmath.exp(-1j * p ** n * th) for n in range(1, 40))
        worst = max(worst, abs(e0 - cc * a1) / (40.0 * cc * cc) * 1e-9 if abs(e0 - cc * a1) < 40.0 * cc * cc else 1.0)
check("[prop:julia]  non-integer p: F_c maps the curve i Theta + eta_c(Theta) to itself, and eta_c = c a + O(c^2)", worst < 1e-9, "%.1e" % worst)

# ---------------------------------------------------------------- Algorithm 1 against the three rules
def alg1(gamma, a, b, n_levels, rule="lift"):
    p = a / b
    x = gamma.imag / TWO_PI
    k0 = math.ceil(x - 0.5)
    t0 = x - k0
    rho, k, t = gamma.real, (0 if rule == "principal" else k0), t0
    out = [(rho, k, t)]
    for _ in range(n_levels - 1):
        sgn = -1 if k < 0 else 1
        q, r = divmod(a * abs(k), b)
        th = sgn * (r / b) + p * t
        fr = t0 - th
        d = complex(gamma.real - p * rho, TWO_PI * (fr - math.ceil(fr - 0.5)))
        ell = cmath.log(1.0 + cmath.exp(d)) if d.real < 36 else d
        s = th + ell.imag / TWO_PI
        m = math.ceil(s - 0.5)
        rho, t, k = p * rho + ell.real, s - m, sgn * q + m
        if rule == "principal":
            k = 0
        elif rule == "c":
            k = k0 - math.ceil((t - t0) - 0.5)
        out.append((rho, k, t))
    return out


def direct(gamma, p, n_levels, rule):
    """The three rules from their definitions, in complex double precision."""
    c = cmath.exp(gamma)
    w = cmath.log(c) if rule == "principal" else gamma
    out = [w]
    for _ in range(n_levels - 1):
        if rule == "lift":
            w = p * w + cmath.log(1.0 + c * cmath.exp(-p * w))
        elif rule == "principal":
            w = cmath.log(cmath.exp(p * w) + c)
        else:
            w = gamma + cmath.log(1.0 + cmath.exp(p * w - gamma))
        out.append(w)
    return out

worst, compared, negative = 0.0, 0, 0
for a, b in ((5, 2), (7, 3), (3, 2)):
    for rule in ("lift", "principal", "c"):
        for _ in range(150):
            g = complex(random.uniform(-1.0, 0.5), random.uniform(-20.0, 20.0))
            st = alg1(g, a, b, 7, rule)
            ww = direct(g, a / b, 7, rule)
            for (rho, k, t), w in zip(st, ww):
                if abs(w.real) > 25 or abs(w.imag) > 1e6 or abs(abs(t) - 0.5) < 1e-6:
                    break
                worst = max(worst, abs(rho - w.real) / (1.0 + abs(w.real)), abs((k + t) - w.imag / TWO_PI) / (1.0 + abs(k)))
                compared += 1
                negative += k < 0
check("[alg:lift]  the state (rho, k, t) follows the lift, the principal and the c-anchored rule; k compared",
      worst < 1e-7 and negative > 100, "%d states, %d with k < 0, worst %.1e" % (compared, negative, worst))

print("check_claims.py: %d failed" % len(FAILED) if FAILED else "check_claims.py: all checks passed")
sys.exit(1 if FAILED else 0)
