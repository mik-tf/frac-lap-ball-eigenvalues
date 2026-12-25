#!/usr/bin/env python3
"""Search for the trial data used by certify.c (non-rigorous; writes trials.h).

Nothing in this file is part of the proof. certify.c takes the numbers in
trials.h as given and verifies every inequality itself with directed rounding.
A bad number here can only make the certifier fail.
"""
import numpy as np, mpmath as mp, os
from scipy.optimize import linprog
from scipy.special import eval_jacobi, gammaln, jv
from scipy.interpolate import BarycentricInterpolator

DMAX = 12
NL, JL = 11, 3      # Barta trials: degree in y, degree in sigma
NR, JR = 6, 3       # Rayleigh trials
NK = 5              # coefficients of the bound polynomial
BOX = [(0, 0, 1/16)] + [(i/8, i/8-1/16, i/8+1/16) for i in range(1, 8)] + [(1, 15/16, 1)]
DLOW = [.006, .004, .003, .0025, .002, .002, .002, .002, .002]
DUP = [.002]*9
mp.mp.dps = 30

def mu0(D, s):
    return np.exp(s*np.log(4)+gammaln(1+s)+gammaln(D/2+s)-gammaln(D/2))

def ritz(D, s, N, vec=False):
    """lowest radial Ritz value of (-Delta)^s on the unit ball of R^D, in the
    basis y^s P_n, y=1-r^2; returns kappa=lambda/mu_0 and coefficients c_n."""
    s = mp.mpf(s); b = mp.mpf(D)/2
    P = [[mp.rf(-n, k)*mp.rf(n+s+b, k)/mp.rf(s+1, k)/mp.factorial(k) for k in range(n+1)] for n in range(N)]
    V = [mp.beta(2*s+1+k, b) for k in range(2*N)]; W = [mp.beta(s+1+k, b) for k in range(2*N)]
    M = [mp.mpf(1)]
    for n in range(N): M.append(M[-1]*(1+s+n)*(b+s+n)/((n+1)*(b+n)))
    h = [sum(P[n][i]*P[n][j]*W[i+j] for i in range(n+1) for j in range(n+1)) for n in range(N)]
    w = [1/mp.sqrt(M[n]*h[n]) for n in range(N)]
    K = mp.matrix(N, N)
    for m in range(N):
        for n in range(m, N):
            K[m, n] = K[n, m] = w[m]*w[n]*sum(P[m][i]*P[n][j]*V[i+j] for i in range(m+1) for j in range(n+1))
    if not vec: return float(1/max(mp.eigsy(K, eigvals_only=True)))
    E, Q = mp.eigsy(K); i = max(range(N), key=lambda q: E[q])
    c = np.array([float(Q[n, i]*w[n]) for n in range(N)])
    return float(1/E[i]), c

def j1(D):
    return float(mp.pi/2) if D == 1 else float(mp.besseljzero(mp.mpf(D)/2-1, 1))

def PM(D, s, N, y):
    P = np.array([eval_jacobi(k, s, D/2-1, 1-2*y)*np.exp(gammaln(k+1)+gammaln(s+1)-gammaln(k+s+1)) for k in range(N)])
    M = np.ones(N)
    for k in range(N-1): M[k+1] = M[k]*(1+s+k)*(D/2+s+k)/((k+1)*(D/2+k))
    return P, M

def ygrid(ny=120):
    a = .5*(1-np.cos(np.pi*np.arange(1, ny+1)/ny))
    return np.unique(np.concatenate([[0], np.geomspace(1e-14, a[0], 30), a]))

def base(D, N):
    """coefficients of the Dirichlet ground state at s=1 (see the paper)"""
    nu = D/2-1; X = j1(D)**2/4; n = np.arange(N)
    a = [float((-1)**k*(2*k+nu+2)*mp.mpf(X)**k/mp.rf(nu+1, 2*k+2)*mp.hyp0f1(nu+2*k+3, -X)) for k in n]
    return np.array(a)

def lp(D, bi, side, kap):
    """trial for the pointwise bound: maximise the margin on a collocation grid"""
    c, lo, hi = BOX[bi]; y = ygrid(170 if D == 9 and bi == 8 else 120); x = np.cos(np.pi*np.arange(14)/13)
    J = JL; R = []; r = []; PR = []; pr = []
    a = base(D, 24) if c == 1 else None
    scale = a.sum() if c == 1 else 1.
    for s in (lo+hi)/2+(hi-lo)/2*x:
        if c == 0: s = max(s, 1e-6)
        if c == 1: s = min(s, 1-1e-4)
        g = s-c; P, M = PM(D, s, 24, y); k = kap(s)
        G = (M[:, None]-1)*P-(k*y**s-1)*P if c == 0 else (M[:, None]-k*y**s)*P
        q = 1/s if c == 0 else (1/abs(g) if c == 1 else 1.)
        off = 1 if c == 1 else 0
        T = np.array([g**(j+off)*G[n]*q for n in range(NL) for j in range(J)])*scale
        TP = np.array([g**(j+off)*P[n] for n in range(NL) for j in range(J)])*scale
        R.append(side*T.T); PR.append(TP.T)
        r.append(-side*(a@G)*q if c == 1 else np.zeros(len(y)))
        pr.append(-(a@P) if c == 1 else np.zeros(len(y)))
    R, r, PR, pr = np.vstack(R), np.concatenate(r)/scale, np.vstack(PR), np.concatenate(pr)/scale
    R, PR = R/scale, PR/scale
    nv = R.shape[1]
    A = np.vstack([np.hstack([-R, np.ones((len(R), 1))]), np.hstack([-PR, np.zeros((len(PR), 1))])])
    b = np.concatenate([-r, -pr-2e-3]); Ae = be = None
    if c != 1:
        v = np.zeros(nv+1); v[:nv:J] = PM(D, c, NL, np.array([.6]))[0][:, 0]; Ae, be = [v], [1.]
    z = linprog(np.r_[np.zeros(nv), -1.], A_ub=A, b_ub=b, A_eq=Ae, b_eq=be, bounds=[(-30, 30)]*nv+[(None, 1)], method='highs')
    if z.status: raise SystemExit(f'LP failed D={D} box={bi} side={side}: {z.message}')
    return z.x[:-1].reshape(NL, J)*scale, z.x[-1]

def one(D):
    out = {}
    X = j1(D)**2/4; k0 = 2*X/D
    for bi, (c, lo, hi) in enumerate(BOX):
        x = (lo+hi)/2+(hi-lo)/2*np.cos(np.pi*(2*np.arange(9)+1)/18)
        lk = np.array([np.log(ritz(D, s, 11)) for s in x])
        w = x if c == 0 else (1-x if c == 1 else x*(1-x))
        for side in (1, -1):
            dl = (DLOW if side > 0 else DUP)[bi]
            if D == 10 and bi == 0: dl = .0045   # less slack is available for d = 10
            k = np.exp(lk-side*dl*w); g = x-c
            if c == 0: v = (k-1)/g
            elif c == 1: v = (k/k0-1)/g
            else: v = k
            q = np.polynomial.polynomial.polyfit(g, v, NK-1)
            kap = lambda s, q=q: ((lambda u: 1+(s-c)*u if c == 0 else (k0*(1+(s-c)*u) if c == 1 else u))(np.polynomial.polynomial.polyval(s-c, q)))
            if side > 0 or c == 1: C, m = lp(D, bi, side, kap)
            else:
                xs = c+(hi-lo)/2*np.cos(np.pi*np.arange(5)/4) if c else hi/2*(1+np.cos(np.pi*np.arange(5)/4))+1e-9
                cs = []
                for s in xs:
                    z = ritz(D, s, NR, True)[1]; z = z/(z@PM(D, s, NR, np.array([.6]))[0][:, 0]); cs.append(z)
                C = np.polynomial.polynomial.polyfit(xs-c, np.array(cs), JR-1).T; m = 0
            out[bi, side] = (q, C, m)
    return D, out

def main():
    from multiprocessing import Pool
    with Pool(2) as p: res = dict(p.map(one, range(1, DMAX+1), chunksize=1))
    h = lambda v: '{'+','.join(float(t).hex() for t in v)+'}'
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'trials.h'), 'w') as f:
        f.write('/* written by make_trials.py; untrusted input, every use is verified by certify.c */\n')
        f.write(f'#define DMAX {DMAX}\n#define NBOX 9\n#define NL {NL}\n#define JL {JL}\n#define NR {NR}\n#define JR {JR}\n#define NK {NK}\n')
        for nm, side in (('KLO', 1), ('KUP', -1)):
            f.write(f'static const double {nm}[DMAX][NBOX][NK]={{\n'+',\n'.join('{'+',\n'.join(h(res[D][b, side][0]) for b in range(9))+'}' for D in range(1, DMAX+1))+'};\n')
        mat = lambda C: '{'+',\n'.join(h(r) for r in C)+'}'
        f.write('static const double CLO[DMAX][NBOX][NL][JL]={\n'+',\n'.join('{'+',\n'.join(mat(res[D][b, 1][1]) for b in range(9))+'}' for D in range(1, DMAX+1))+'};\n')
        f.write('static const double CRR[DMAX][NBOX-1][NR][JR]={\n'+',\n'.join('{'+',\n'.join(mat(res[D][b, -1][1]) for b in range(8))+'}' for D in range(1, DMAX+1))+'};\n')
        f.write('static const double CUP[DMAX][NL][JL]={\n'+',\n'.join(mat(res[D][8, -1][1]) for D in range(1, DMAX+1))+'};\n')
    for D in res: print(D, 'margins', ['%.1e' % res[D][b, 1][2] for b in range(9)], 'up %.1e' % res[D][8, -1][2])
main()
