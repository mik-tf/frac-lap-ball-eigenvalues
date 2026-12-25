#!/usr/bin/env python3
"""Figures for the paper and the introduction.

Curves: double-precision Ritz values (illustration only, not part of the proof).
Brackets: certified enclosures read from ../code/expected_output.txt.
"""
import os, re
import numpy as np
from scipy.special import roots_jacobi, eval_jacobi, gammaln, jn_zeros
from scipy.linalg import eigh
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 10, "mathtext.fontset": "cm", "font.family": "serif"})
SOLID, DASHED, GREY, GREEN = "#1f4e79", "#b5651d", "#7a7a7a", "#3f7f4f"
HERE = os.path.dirname(os.path.abspath(__file__))

def ground(D, s, N=16):
    """lambda_1^{(D)}(s)/mu_0(s) and the coefficients of p in u = y^s p(y)"""
    b = D/2-1; n = np.arange(N)
    M = np.exp(gammaln(1+s+n)+gammaln(D/2+s+n)-gammaln(n+1)-gammaln(D/2+n)-gammaln(1+s)-gammaln(D/2+s)+gammaln(D/2))
    def gram(a):                        # weight y^a (1-y)^b, y = (1-x)/2
        x, w = roots_jacobi(N+2, a, b)
        V = np.array([eval_jacobi(k, s, b, x)/eval_jacobi(k, s, b, 1.0) for k in n])
        return (V*w)@V.T*0.5**(a+b+1)
    lam, c = eigh(gram(s)*M, gram(2*s))
    return lam[0], c[:, 0]*np.sign(c[0, 0])
def profile(D, s, r):
    c = ground(D, s)[1]; y = np.clip(1-r**2, 0, None); x = 1-2*y
    return y**s*sum(ck*eval_jacobi(k, s, D/2-1, x)/eval_jacobi(k, s, D/2-1, 1.0) for k, ck in enumerate(c))
def X(D): return (np.pi/2)**2/4 if D == 1 else (np.pi**2/4 if D == 3 else besz(D/2-1)**2/4)
def besz(nu):
    from scipy.special import jv
    from scipy.optimize import brentq
    g = nu+1.8557571*nu**(1/3)+1.033150*nu**(-1/3) if nu > 0 else 2.4048
    return brentq(lambda t: jv(nu, t), g-0.6, g+0.6)
def rho(d): return X(d+2)/X(d)
def R(d, s): return (1+2*s/d)*ground(d+2, s)[0]/ground(d, s)[0]
def certified():
    t = open(os.path.join(HERE, "..", "code", "expected_output.txt")).read(); out = {}
    for d, k, l, h in re.findall(r"d=\s*(\d+) s=\s*(\d+)/16 R in \[([\d.]+), ([\d.]+)\]", t):
        out.setdefault(int(d), []).append((int(k)/16, float(l), float(h)))
    return {d: np.array(v) for d, v in out.items()}
CERT = certified()
def save(f, name): f.tight_layout(); f.savefig(os.path.join(HERE, name), dpi=200); plt.close(f)

S = np.linspace(1e-3, 1-1e-3, 60)
CURVE = {d: np.array([R(d, s) for s in S]) for d in range(1, 11)}
for d in CERT:                           # the curves must run through the certified brackets
    m = np.interp(CERT[d][:, 0], S, CURVE[d]); assert np.all(m > CERT[d][:, 1]-2e-4) and np.all(m < CERT[d][:, 2]+2e-4), d

def fig_band():
    f, ax = plt.subplots(1, 3, figsize=(7.4, 3.0))
    for a, d in zip(ax, (1, 2, 3)):
        r = rho(d); a.fill_between(S, r**S, 1+(r-1)*S, color=SOLID, alpha=0.10, lw=0)
        a.plot(S, 1+4*S/d, color=GREY, ls=":", lw=1.2, label=r"$1+4s/d$")
        a.plot(S, 1+(r-1)*S, color=DASHED, ls="--", lw=1.3, label=r"$1+(\rho_d-1)s$")
        a.plot(S, CURVE[d], color=SOLID, lw=1.7, label=r"$R_d(s)$")
        a.plot(S, r**S, color=GREEN, ls="-.", lw=1.3, label=r"$\rho_d^{\,s}$")
        a.set_title(rf"$d={d}$", fontsize=10); a.set_xlabel(r"$s$"); a.set_xlim(0, 1); a.set_ylim(bottom=1)
        a.spines[["top", "right"]].set_visible(False)
    ax[0].set_ylabel("eigenvalue ratio"); ax[0].legend(frameon=False, fontsize=8, loc="upper left")
    save(f, "ratio-band.png")

def fig_position():
    f, a = plt.subplots(figsize=(6.2, 3.7)); col = plt.cm.viridis(np.linspace(0, 0.85, 4))
    for c, d in zip(col, (1, 2, 4, 10)):
        r = rho(d); w = lambda s: 1+(r-1)*s-r**s
        a.plot(S, (CURVE[d]-r**S)/w(S), color=c, lw=1.5, label=rf"$d={d}$")
        k = CERT[d][3:13:3]; s = k[:, 0]
        lo, hi = (k[:, 1]-r**s)/w(s), (k[:, 2]-r**s)/w(s)
        a.errorbar(s, (lo+hi)/2, yerr=(hi-lo)/2, fmt="none", ecolor=c, capsize=3, lw=1.1)
    a.axhline(0, color=GREEN, ls="-.", lw=1.2); a.axhline(1, color=DASHED, ls="--", lw=1.2)
    a.text(0.985, 0.02, r"$\rho_d^{\,s}$", ha="right", va="bottom", color=GREEN)
    a.text(0.985, 0.98, r"$1+(\rho_d-1)s$", ha="right", va="top", color=DASHED)
    a.set_xlabel(r"$s$"); a.set_ylabel(r"position of $R_d(s)$ in the band"); a.set_xlim(0, 1); a.set_ylim(-0.05, 1.05)
    a.legend(frameon=False, fontsize=8, ncol=4, loc="lower left", bbox_to_anchor=(0.0, 0.06)); a.spines[["top", "right"]].set_visible(False)
    save(f, "band-position.png")

def fig_log():
    D = np.arange(1, 11); h = 1e-4
    sl = [(R(d, h)-1)/h for d in D]; r = np.array([rho(d) for d in D])
    f, a = plt.subplots(figsize=(6.2, 3.6))
    a.plot(D, 4/D, ":", color=GREY, marker="s", ms=3.5, lw=1, label=r"$4/d$")
    a.plot(D, r-1, "--", color=DASHED, marker="^", ms=4, lw=1, label=r"$\rho_d-1$")
    a.plot(D, sl, "-", color=SOLID, marker="o", ms=4.5, lw=1.3, label=r"gap $\lambda_2^{L}(B)-\lambda_1^{L}(B)$")
    a.plot(D, np.log(r), "-.", color=GREEN, marker="v", ms=4, lw=1, label=r"$\log\rho_d$")
    a.set_yscale("log"); a.set_yticks([0.3, 0.5, 1, 2, 4]); a.set_yticklabels(["0.3", "0.5", "1", "2", "4"]); a.minorticks_off()
    a.set_xticks(D); a.set_xlabel(r"dimension $d$"); a.legend(frameon=False, fontsize=9); a.spines[["top", "right"]].set_visible(False)
    save(f, "log-laplacian-gap.png")

def fig_modes():
    t = np.linspace(-1, 1, 500); x, y = np.meshgrid(t, t); r = np.hypot(x, y); s = 0.5
    rr = np.linspace(0, 1, 1500)
    u1 = np.interp(r, rr, profile(2, s, rr)); u2 = x*np.interp(r, rr, profile(4, s, rr))
    f, ax = plt.subplots(1, 2, figsize=(5.8, 3.0))
    for a, u, ti in zip(ax, (u1, u2), ("first mode", "second mode")):
        u = np.where(r <= 1, u/np.abs(u[r <= 1]).max(), np.nan)
        a.imshow(u, extent=(-1, 1, -1, 1), cmap="RdBu_r", vmin=-1, vmax=1, origin="lower")
        a.add_patch(plt.Circle((0, 0), 1, fill=False, color="k", lw=0.8)); a.set_title(ti, fontsize=10); a.axis("off")
        a.set_xlim(-1.03, 1.03); a.set_ylim(-1.03, 1.03)
    save(f, "two-modes.png")

if __name__ == "__main__":
    fig_band(); fig_position(); fig_log(); fig_modes()
