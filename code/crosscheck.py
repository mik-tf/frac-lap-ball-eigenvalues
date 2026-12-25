#!/usr/bin/env python3
"""Independent mpmath cross-check of certify.c (not part of the proof).

Shares no code with certify.c or make_trials.py. Every quantity is recomputed
from its definition (Gamma functions, 2F1, Gauss-Jacobi quadrature, Bessel
zeros) with 40 digits, and compared with the claims of the certifier.
Usage: crosscheck.py CERTIFIER_OUTPUT
"""
import re, sys, os, random
import numpy as np
from multiprocessing import Pool
import mpmath as mp
from mpmath import mpf
mp.mp.dps = 40
HERE = os.path.dirname(os.path.abspath(__file__))

def load():
    t = open(os.path.join(HERE, 'trials.h')).read()
    dim = {k: int(v) for k, v in re.findall(r'#define (\w+) (\d+)', t)}; T = {}
    for nm, dims, body in re.findall(r'static const double (\w+)((?:\[[^\]]*\])+)=(.*?);', t, re.S):
        shape = [eval(x, {}, dim) for x in re.findall(r'\[([^\]]*)\]', dims)]
        T[nm] = np.array([float.fromhex(x) for x in re.findall(r'-?0x[0-9a-f.]+p[+-]?\d+', body)]).reshape(shape)
    return T
T = load()

def mu(n, s, D): return mpf(4)**s*mp.gamma(1+s+n)*mp.gamma(mpf(D)/2+s+n)/(mp.factorial(n)*mp.gamma(mpf(D)/2+n))
def jac(n, s, D, y): return mp.fsum(mp.rf(-n, k)*mp.rf(n+s+mpf(D)/2, k)/mp.rf(mpf(s)+1, k)/mp.factorial(k)*mpf(y)**k for k in range(n+1))
def X(D): return (mp.pi/2 if D == 1 else mp.besseljzero(mpf(D)/2-1, 1))**2/4
def gauss(n, a, b):
    """Gauss rule for y^a (1-y)^b on [0,1] by Golub-Welsch"""
    J = mp.zeros(n, n); ab = a+b
    for k in range(n):
        J[k, k] = (b-a)/(ab+2) if k == 0 else (b*b-a*a)/((2*k+ab)*(2*k+ab+2))
        if k:
            c = 4*k*(k+a)*(k+b)*(k+ab)/((2*k+ab)**2*(2*k+ab+1)*(2*k+ab-1)) if k > 1 else 4*(1+a)*(1+b)/((2+ab)**2*(3+ab))
            J[k, k-1] = J[k-1, k] = mp.sqrt(c)
    E, Q = mp.eigsy(J); m0 = mp.beta(a+1, b+1)
    return [((1-E[i])/2, m0*Q[0, i]**2) for i in range(n)]   # y = (1-x)/2, weight (1-x)^a (1+x)^b
_c = {}
def kappa(D, s, N=9):
    """lambda_1^{(D)}(s)/mu_0(s): Ritz value in N functions, integrals by quadrature"""
    s = mpf(s); key = (D, s)
    if key in _c: return _c[key]
    b = mpf(D)/2-1
    q2 = gauss(N+1, 2*s, b); q1 = gauss(N+1, s, b)
    A = [[jac(n, s, D, y) for n in range(N)] for y, _ in q2]; B = [[jac(n, s, D, y) for n in range(N)] for y, _ in q1]
    h = [sum(w*B[i][n]**2 for i, (_, w) in enumerate(q1))*mu(n, s, D) for n in range(N)]
    K = mp.matrix(N, N)
    for m in range(N):
        for n in range(N): K[m, n] = sum(w*A[i][m]*A[i][n] for i, (_, w) in enumerate(q2))/mp.sqrt(h[m]*h[n])
    _c[key] = 1/max(mp.eigsy(K, eigvals_only=True))/mu(0, s, D)
    return _c[key]
def poly(c, x): return mp.polyval([mpf(float(t)) for t in c[::-1]], x)
def bound(nm, D, b, s):
    g = s-mpf(b)/8; v = poly(T[nm][D-1][b], g)
    return 1+g*v if b == 0 else (2*X(D)/D*(1+g*v) if b == 8 else v)
def acoef(D, n):
    j = 2*mp.sqrt(X(D)); nu = mpf(D)/2-1
    return (-1)**n*(2*n+nu+2)*mp.besselj(nu+2+2*n, j)
def box(b): return (mpf(0) if b == 0 else mpf(b)/8-mpf(1)/16, mpf(1) if b == 8 else mpf(b)/8+mpf(1)/16)

def job(D):
    rnd = random.Random(1000+D); bad = []; cnt = dict(kappa=0, sign=0, ident=0, tail=0)
    def chk(k, ok, msg):
        cnt[k] += 1
        if not ok: bad.append((k, D, msg))
    for b in range(9):                                       # bounds against Ritz values
        l, h = box(b)
        for i in range(3):
            s = l+(h-l)*mpf(2*i+1)/6; k = kappa(D, s)
            chk('kappa', bound('KLO', D, b, s) < k, ('low', b, float(s)))
            chk('kappa', bound('KUP', D, b, s) > k if b == 8 else True, ('up', b, float(s)))
    a = [acoef(D, n)*mp.gamma(mpf(D)/2)/(mp.sqrt(X(D)))**(mpf(D)/2-1) for n in range(30)]   # normalised to phi(0-order term) = 0F1
    for y in (mpf('.03'), mpf('.4'), mpf('.97')):            # the s = 1 identities
        f = mp.hyp0f1(mpf(D)/2, -X(D)*(1-y)); S = [jac(n, 1, D, y) for n in range(30)]
        c = f/(y*sum(p*q for p, q in zip(a, S)))
        a0 = c if y == mpf('.03') else a0
        chk('ident', abs(c/a0-1) < mpf(10)**-25, ('expansion', float(y), float(c/a0-1)))
        r = sum(p*q*mu(n, mpf(1), D)/mu(0, mpf(1), D) for n, (p, q) in enumerate(zip(a, S)))/(2*X(D)/D*y*sum(p*q for p, q in zip(a, S)))
        chk('ident', abs(r-1) < mpf(10)**-25, ('operator', float(y), float(r-1)))
    A = [acoef(D, n) for n in range(30)]
    nu = mpf(D)/2-1
    for b in range(9):                                       # pointwise signs
        l, h = box(b)
        for side in ((1, -1) if b == 8 else (1,)):
            C = T['CLO'][D-1][b] if side > 0 else T['CUP'][D-1]
            for _ in range(14):
                s = l+(h-l)*mpf(rnd.random()); y = mpf(rnd.random()) if rnd.random() < .6 else mpf(10)**(-6*rnd.random())
                if rnd.random() < .15: y = 1-mpf(10)**(-5*rnd.random()-1)
                g = s-mpf(b)/8; k = bound('KLO' if side > 0 else 'KUP', D, b, s); G = p = mpf(0)
                for n in range(30 if b == 8 else len(C)):
                    c = poly(C[n], g) if n < len(C) else mpf(0)
                    if b == 8: c = A[n]*ACN(D)+g*c
                    P = jac(n, s, D, y); p += c*P; G += c*P*mu(n, s, D)/mu(0, s, D)
                chk('sign', p > 0 and side*(G-k*y**s*p) > 0, (b, side, float(s), float(y), float(p), float(G-k*y**s*p)))
    for n in (24, 40, 80):                                   # constants of the tail lemma
        s = mpf(15)/16; S = sum(mp.binomial(n, j)*mp.rf(n+s+mpf(D)/2, j)/mp.rf(s+1, j) for j in range(n+1))
        chk('tail', S <= 64*mpf(8)**n, ('S', n)); chk('tail', mu(n, mpf(1), D)/mu(0, mpf(1), D) <= (n+1)*(2*n+1)*(1+mpf(10)**-30), ('M', n))   # equality when D = 1
        chk('tail', abs(acoef(D, n)*ACN(D)) <= (2*n+nu+2)*X(D)**n/mp.rf(nu+1, 2*n+2), ('a', n))
    return bad, cnt

def ACN(D):
    """J_{nu+2+2n}(j) = X^{n+1+nu/2}/Gamma(nu+2n+3) 0F1: factor to the Gamma-free form used by certify.c"""
    nu = mpf(D)/2-1; return mp.gamma(nu+1)/X(D)**(1+nu/2)

def ratio(a):
    d, k, lo, hi = a; s = mpf(k)/16
    r = (1+2*s/d)*kappa(d+2, s)/kappa(d, s); rho = X(d+2)/X(d)
    return [] if lo <= r <= hi and rho**s < r < 1+(rho-1)*s < 1+4*s/d else [('ratio', d, k, float(r))]

def chain(d):
    """the three inequalities of the theorem at random s, none of them a multiple of 1/16"""
    rnd = random.Random(77+d); rho = X(d+2)/X(d); bad = []
    for i in range(12):
        s = mpf(i+rnd.random())/12; r = (1+2*s/d)*kappa(d+2, s)/kappa(d, s)
        if not rho**s < r < 1+(rho-1)*s < 1+4*s/d: bad.append(('chain', d, float(s), float(r)))
    e = mpf(10)**-12; g = ((1+2*e/d)*kappa(d+2, e)/kappa(d, e)-1)/e          # slope at s = 0
    if not mp.log(rho) < g < rho-1: bad.append(('slope', d, float(g)))
    return bad, (d, float(mp.log(rho)), float(g), float(rho-1), 4/d)

if __name__ == '__main__':
    out = open(sys.argv[1]).read(); bad = []; tot = {}
    zs = re.findall(r'D=\s*(\d+) X in \[([\d.]+), ([\d.]+)\]', out)
    for D, l, h in zs:
        if not mpf(l) < X(int(D)) < mpf(h): bad.append(('X', D))
    R = [(int(d), int(k), mpf(l), mpf(h)) for d, k, l, h in re.findall(r'd=\s*(\d+) s=\s*(\d+)/16 R in \[([\d.]+), ([\d.]+)\]', out)]
    with Pool(2) as p:
        r1 = p.map_async(job, range(1, 13), chunksize=1); r2 = p.map_async(ratio, R, chunksize=8); r3 = p.map_async(chain, range(1, 11), chunksize=1)
        for b, c in r1.get():
            bad += b
            for k in c: tot[k] = tot.get(k, 0)+c[k]
        for b in r2.get(): bad += b
        slopes = []
        for b, g in r3.get(): bad += b; slopes.append(g)
    # published values for the interval, s = 1/2 (Kulczycki, Kwasnicki, Malecki, Stos 2010)
    l1, l2 = kappa(1, mpf(1)/2, 14)*mu(0, mpf(1)/2, 1), kappa(3, mpf(1)/2, 14)*mu(0, mpf(1)/2, 3)
    if not (abs(l1-mpf('1.1577738836977')) < 1e-8 and abs(l2-mpf('2.754754742')) < 1e-7): bad.append(('interval', float(l1), float(l2)))
    print(f"Bessel zeros {len(zs)}, ratio enclosures {len(R)}, " + ', '.join(f'{k} checks {v}' for k, v in tot.items()) + ', interval s=1/2 values 2')
    print('main inequality at random s: 120 points; slopes at s=0 (d, log rho, slope, rho-1, 4/d), Ritz values:')
    for g in slopes: print('  %2d %.6f %.6f %.6f %.6f' % g)
    print('violations:', len(bad))
    for b in bad[:12]: print(b)
    sys.exit(bool(bad))
