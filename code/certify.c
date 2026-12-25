/* certify.c: rigorous verification of the inequalities
 *      rho_d^s < R_d(s) < 1 + (rho_d - 1) s < 1 + 4 s/d,   0 < s < 1, 1 <= d <= 10.
 *
 * Interval arithmetic in IEEE double precision. MXCSR is set once, by inline
 * assembly, to round towards +infinity; an interval [a,b] is stored as (-a,b),
 * so that every elementary operation is rounded outwards. No libm call, no
 * FMA, no square root, no x87. trials.h holds untrusted numbers: each use is
 * verified here. The mathematical statements checked are in Section 4 and 5
 * of the paper; the names below follow the paper.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include "trials.h"

#define DM 10                 /* largest dimension d certified */
#define NF1 24                /* terms of the s=1 series kept explicitly */
#define NY 24                 /* max number of y coefficients */
#define KT 24                 /* sigma degree kept explicitly */
#define KM 96                 /* max sigma degree during construction */

typedef struct { double n, h; } I;      /* [-n, h] */

static void round_up(void) { uint32_t m = 0x1F80u | 0x4000u; __asm__ volatile("ldmxcsr %0" : : "m"(m)); }
static uint32_t get_mxcsr(void) { uint32_t m; __asm__ volatile("stmxcsr %0" : "=m"(m)); return m; }
static void die(const char *s) { printf("ABORT: %s\n", s); exit(2); }
static double mx(double a, double b) { return a > b ? a : b; }
static double mn(double a, double b) { return a < b ? a : b; }
static I ok(I a) { if (!(a.n < 1e280 && a.h < 1e280 && a.n > -1e280 && a.h > -1e280)) die("range"); return a; }
static I pt(double x) { I r = { -x, x }; return r; }
static I iv(double a, double b) { I r = { -a, b }; return r; }
static double lo(I a) { return -a.n; }
static double hi(I a) { return a.h; }
static double mag(I a) { return mx(a.n, a.h); }     /* max |x|: one of n,h is >=0 */
static I add(I a, I b) { I r = { a.n + b.n, a.h + b.h }; return r; }
static I neg(I a) { I r = { a.h, a.n }; return r; }
static I sub(I a, I b) { return add(a, neg(b)); }
static I mul(I a, I b) {
    I r;
    r.h = mx(mx(a.n * b.n, a.h * b.h), mx((-a.n) * b.h, a.h * (-b.n)));
    r.n = mx(mx(a.n * b.h, a.h * b.n), mx((-a.n) * b.n, (-a.h) * b.h));
    return ok(r);
}
static I inv(I a) {
    I r;
    if (!(a.n < 0 || a.h < 0)) die("division by zero");
    r.h = 1.0 / (-a.n); r.n = (-1.0) / a.h;
    return ok(r);
}
static I dvd(I a, I b) { return mul(a, inv(b)); }
static I hull(I a, I b) { I r = { mx(a.n, b.n), mx(a.h, b.h) }; return r; }
static I sym(double r) { I x = { r, r }; return x; }
static I num(int p, int q) { return dvd(pt(p), pt(q)); }

/* ---------- exp, log and phi(x) = (e^x-1)/x, from power series ---------- */
static I exp_pt(double x) {
    int k = 0, i; double z = x; I s, X;
    if (x > 600 || x < -600) die("exp range");
    while (z > 0.0625 || z < -0.0625) { z *= 0.5; k++; }
    X = pt(z); s = pt(1);
    for (i = 13; i >= 1; i--) s = add(pt(1), mul(dvd(X, pt(i)), s));
    s = add(s, sym(1e-26));             /* |tail| <= 2 (1/16)^14/14! < 4e-28 */
    while (k-- > 0) s = mul(s, s);
    return s;
}
static I iexp(I x) { return iv(lo(exp_pt(lo(x))), hi(exp_pt(hi(x)))); }
static I atanh_ser(I z) {               /* |z| <= 1/3 */
    I z2 = mul(z, z), s = pt(0); int i;
    for (i = 18; i >= 0; i--) s = add(num(1, 2 * i + 1), mul(z2, s));
    s = add(s, sym(1e-19));             /* tail <= (1/9)^19/39/(8/9) < 3e-20 */
    return mul(z, s);
}
static I LOG2;
static I log_pt(double x) {
    uint64_t u; int e; double m;
    if (!(x > 1e-290 && x < 1e290)) die("log range");
    memcpy(&u, &x, 8); e = (int)(u >> 52) - 1023;
    u = (u & 0xFFFFFFFFFFFFFull) | (1023ull << 52); memcpy(&m, &u, 8);
    if (m > 1.4142) { m *= 0.5; e++; }
    return add(mul(pt(e), LOG2), mul(pt(2), atanh_ser(dvd(sub(pt(m), pt(1)), add(pt(m), pt(1))))));
}
static I ilog(I x) { if (!(lo(x) > 0)) die("log of nonpositive"); return iv(lo(log_pt(lo(x))), hi(log_pt(hi(x)))); }
/* phi and phi' are increasing on R (phi(x) = int_0^1 e^{xt} dt) */
static I phi_pt(double x, int der) {
    I X = pt(x), e;
    if (x < 2 && x > -2) {              /* sum x^k/(k+1)!  or  sum (k+1) x^k/(k+2)! */
        I s = pt(0), f = pt(1), p = pt(1); int k;
        for (k = 0; k < 30; k++) {
            f = mul(f, pt(k + 1));      /* (k+1)! */
            s = add(s, der ? dvd(mul(p, pt(k + 1)), mul(f, pt(k + 2))) : dvd(p, f));
            p = mul(p, X);
        }
        return add(s, sym(1e-22));      /* tail <= 2^31/31! < 1e-24 */
    }
    e = exp_pt(x);
    if (!der) return dvd(sub(e, pt(1)), X);
    return dvd(add(sub(mul(X, e), e), pt(1)), mul(X, X));
}
static I phi(I x, int der) { return iv(lo(phi_pt(lo(x), der)), hi(phi_pt(hi(x), der))); }

/* ---------- polynomials in sigma ---------- */
typedef struct { int d; I a[KM]; } P;   /* degree d */
static void pzero(P *p) { int i; p->d = 0; for (i = 0; i < KM; i++) p->a[i] = pt(0); }
static void pone(P *p) { pzero(p); p->a[0] = pt(1); }
static void plin(P *p, I a, I b) {      /* p *= a + b sigma */
    int k; if (p->d + 1 >= KM) die("degree");
    p->d++;
    for (k = p->d; k > 0; k--) p->a[k] = add(mul(p->a[k], a), mul(p->a[k - 1], b));
    p->a[0] = mul(p->a[0], a);
}
static void pscal(P *p, I c) { int k; for (k = 0; k <= p->d; k++) p->a[k] = mul(p->a[k], c); }
static void padd(P *p, const P *q) { int k; for (k = 0; k <= q->d; k++) p->a[k] = add(p->a[k], q->a[k]); if (q->d > p->d) p->d = q->d; }
static P tmpP;
static void pmul(P *r, const P *p, const P *q) {
    int i, j; if (p->d + q->d >= KM) die("degree");
    pzero(&tmpP); tmpP.d = p->d + q->d;
    for (i = 0; i <= p->d; i++) for (j = 0; j <= q->d; j++) tmpP.a[i + j] = add(tmpP.a[i + j], mul(p->a[i], q->a[j]));
    *r = tmpP;
}
static I pev(const P *p, I x) { int k; I s = p->a[p->d]; for (k = p->d - 1; k >= 0; k--) s = add(p->a[k], mul(x, s)); return s; }
static I pdv(const P *p, I x) { int k; I s = pt(0); for (k = p->d; k >= 1; k--) s = add(mul(pt(k), p->a[k]), mul(x, s)); return s; }

/* ---------- first zero X_D of 0F1(;b;-X), b = D/2 ---------- */
static I XD[DMAX + 1];
static I f01(I b, I X) {                /* 0 <= X <= 25, b >= 1/2, 60 terms */
    I s = pt(1), t = pt(1); int k;
    for (k = 1; k <= 60; k++) { t = neg(dvd(mul(t, X), mul(pt(k), add(b, pt(k - 1))))); s = add(s, t); }
    return add(s, sym(2 * mag(t)));     /* ratio of later terms < 25/3600 */
}
static void zero_D(int D) {
    I b = pt(D * 0.5), b1 = pt(D * 0.5 + 1); double l = 0, u = 25, x, w; int i;
    /* locate a sign change; the certificate is the three checks below */
    for (x = 0; hi(f01(b, pt(x))) > 0; x += 0.25) if (x > 25) die("zero");
    l = x - 0.25; u = x;
    for (i = 0; i < 70; i++) { double m = 0.5 * (l + u); I v; if (m <= l || m >= u) break; v = f01(b, pt(m)); if (lo(v) > 0) l = m; else if (hi(v) < 0) u = m; else break; }
    for (w = (u - l) * 0.5; !(lo(f01(b, pt(l))) > 0); w *= 2) l = -(w - l);
    for (w = (u - l) * 0.5; !(hi(f01(b, pt(u))) < 0); w *= 2) u = u + w;
    if (!(u <= 25)) die("zero range");      /* f01 needs X <= 25 */
    if (!(lo(f01(b, pt(l))) > 0 && hi(f01(b, pt(u))) < 0)) die("X_D sign");
    /* derivative -0F1(;b+1;-X)/b is negative on [0,u] */
    for (i = 0; i < 1024; i++) {
        double p = i / 1024.0 * 25, q = (i + 1) / 1024.0 * 25, m = 0.5 * (p + q);
        I c = iv(p, q), v;
        if (p > u) break;
        v = add(f01(b1, pt(m)), mul(sub(c, pt(m)), sym(mag(dvd(f01(add(b1, pt(1)), c), b1)) + 1)));
        if (!(lo(v) > 0)) die("X_D monotone");
    }
    XD[D] = iv(l, u);
}

/* ---------- boxes in s: s = c + sigma, sigma in [SL,SH] ---------- */
static double Cen(int b) { return b * 0.125; }
static double SLo(int b) { return b == 0 ? 0 : -0.0625; }
static double SHi(int b) { return b == 8 ? 0 : 0.0625; }

/* PF[n][j]: coefficient of y^j in F(s) P_n(s,y), F = prod_{i<nf} (s+1+i)/(c+1+i);
 * MM[n] = M_n(s). Both are polynomials in sigma. */
static P PF[NF1][NF1], MM[NF1 + 1];
static void build(int D, double c, int N) {
    int n, j, i, nf = N - 1; double b = 0.5 * D;
    for (n = 0; n < N; n++) for (j = 0; j <= n; j++) {
        P *p = &PF[n][j]; pone(p);
        for (i = 0; i < nf; i++) plin(p, dvd(pt(i < j ? n + b + c + i : c + 1 + i), pt(c + 1 + i)), inv(pt(c + 1 + i)));
        for (i = 0; i < j; i++) pscal(p, num(i - n, i + 1));
    }
    pone(&MM[0]);
    for (n = 0; n + 1 < N; n++) {
        MM[n + 1] = MM[n];
        plin(&MM[n + 1], dvd(pt(1 + c + n), pt(n + 1)), num(1, n + 1));
        plin(&MM[n + 1], dvd(pt(b + c + n), pt(b + n)), inv(pt(b + n)));
    }
}

/* ---------- pointwise (Barta) certificates ---------- */
/* G = U - y^s V - Z W; pF must be positive. Coefficients [sigma^k][y^j]. */
typedef struct { int ny, ks; I a[KT + 1][NY]; double rem; } T;
static T U, V, Z, Q;
static void tset(T *t, P *p, int ny, int shift, I sc) {
    int j, k; t->ny = ny; t->ks = 0; t->rem = 0;
    for (k = 0; k <= KT; k++) for (j = 0; j < NY; j++) t->a[k][j] = pt(0);
    for (j = 0; j < ny; j++) {
        double r = 0, pw;
        for (k = shift; k <= p[j].d; k++) {
            I v = mul(p[j].a[k], sc);
            if (k - shift <= KT) { t->a[k - shift][j] = v; if (k - shift > t->ks) t->ks = k - shift; }
            else { int i; pw = 1; for (i = 0; i < k - shift; i++) pw *= 0.0625; r += mag(v) * pw; }
        }
        t->rem += r;
    }
}
typedef struct { I v0[KT + 1], vb[KT + 1], db[KT + 1]; } TY;   /* value at y0, value and y-derivative on Y */
static void tshift(const T *t, double y0, I B, TY *o) {
    int k, i, j; I q[NY];
    for (k = 0; k <= t->ks; k++) {
        I s, d; int n = t->ny;
        for (j = 0; j < n; j++) q[j] = t->a[k][j];
        if (y0 != 0) for (i = 0; i < n - 1; i++) for (j = n - 2; j >= i; j--) q[j] = add(q[j], mul(pt(y0), q[j + 1]));
        s = q[n - 1]; d = pt(0);
        for (j = n - 1; j >= 1; j--) d = add(mul(pt(j), q[j]), mul(B, d));
        for (j = n - 2; j >= 0; j--) s = add(q[j], mul(B, s));
        o->v0[k] = q[0]; o->vb[k] = s; o->db[k] = d;
    }
}
static I hv(const I *a, int n, I x) { I s = a[n]; int k; for (k = n - 1; k >= 0; k--) s = add(a[k], mul(x, s)); return s; }
static I hd(const I *a, int n, I x) { I s = pt(0); int k; for (k = n; k >= 1; k--) s = add(mul(pt(k), a[k]), mul(x, s)); return s; }
static long nbox;
static double tailb;                    /* bound for the omitted tail of the s=1 series */

static int cell(int b, int side, double y0, I Y, I B, I L0, I LY, const TY *u, const TY *v, const TY *z, const TY *q, double sl, double sh) {
    double c = Cen(b), m = 0.5 * (sl + sh); I S = iv(sl, sh), S0 = pt(m), dS = sub(S, S0);
    I s = add(pt(c), S), s0 = add(pt(c), S0), e0, eY, g0, gs, gy, r, vv; int zb = (y0 == 0);
    double rem = U.rem + V.rem + tailb;
    nbox++;
    r = add(hv(q->v0, Q.ks, S0), add(mul(dS, hd(q->vb, Q.ks, S)), mul(B, hv(q->db, Q.ks, S))));
    if (!(lo(r) > Q.rem + tailb)) goto split;
    vv = hv(v->vb, V.ks, S);
    if (zb) {                           /* Y = [0,y1], LY = log y1 */
        eY = iv(0, hi(iexp(mul(pt(lo(s)), LY))));
        r = sub(hv(u->vb, U.ks, S), mul(eY, vv));
        if (b == 0) {                   /* W <= W(y1) < 0 and Z = pF > 0 */
            I zz = hv(z->vb, Z.ks, S), W = mul(LY, phi(mul(S, LY), 0));
            if (side < 0 || !(lo(zz) > 0)) goto split;
            r = sub(r, mul(zz, W));
        }
        if (b == 8) {                   /* 0 <= W <= y^{15/16} (-log y), increasing for y < e^{-16/15} */
            if (!(hi(Y) < 0.3)) goto split;
            r = sub(r, mul(hv(z->vb, Z.ks, S), iv(0, hi(mul(eY, neg(LY))))));
        }
    } else {
        e0 = iexp(mul(s0, L0)); eY = iexp(mul(s, LY));
        g0 = sub(hv(u->v0, U.ks, S0), mul(e0, hv(v->v0, V.ks, S0)));
        gs = sub(hd(u->vb, U.ks, S), mul(eY, add(mul(LY, vv), hd(v->vb, V.ks, S))));
        gy = sub(hv(u->db, U.ks, S), mul(eY, add(hv(v->db, V.ks, S), mul(dvd(s, Y), vv))));
        if (b == 0 || b == 8) {
            I x0 = mul(S0, L0), x = mul(S, LY), W0, W, Ws, Wy, ph = phi(x, 0), pd = phi(x, 1);
            if (b == 0) { W0 = mul(L0, phi(x0, 0)); W = mul(LY, ph); Ws = mul(mul(LY, LY), pd); Wy = dvd(eY, Y); }
            else {
                W0 = neg(mul(mul(pt(y0), L0), phi(x0, 0))); W = neg(mul(mul(Y, LY), ph));
                Ws = neg(mul(Y, mul(mul(LY, LY), pd)));
                Wy = neg(add(mul(add(LY, pt(1)), ph), mul(x, pd)));
            }
            g0 = sub(g0, mul(hv(z->v0, Z.ks, S0), W0));
            gs = sub(gs, add(mul(hd(z->vb, Z.ks, S), W), mul(hv(z->vb, Z.ks, S), Ws)));
            gy = sub(gy, add(mul(hv(z->db, Z.ks, S), W), mul(hv(z->vb, Z.ks, S), Wy)));
        }
        r = add(g0, add(mul(gs, dS), mul(gy, B)));
    }
    if (side < 0) r = neg(r);
    if (lo(r) > rem) return 1;
split:
    if (sh - sl <= (zb ? 1.0 / 16384 : 1.0 / 8192)) return 0;
    return cell(b, side, y0, Y, B, L0, LY, u, v, z, q, sl, m) && cell(b, side, y0, Y, B, L0, LY, u, v, z, q, m, sh);
}
static int ybox(int b, int side, double ya, double yb, int depth) {
    double y0 = ya == 0 ? 0 : 0.5 * (ya + yb); I Y = iv(ya, yb), B = sub(Y, pt(y0)), L0 = pt(0), LY; TY u, v, z, q; int i, n = 4;
    if (ya == 0) LY = log_pt(yb); else { L0 = log_pt(y0); LY = ilog(Y); if (LY.h > 0) LY.h = 0; if (L0.h > 0) L0.h = 0; }
    tshift(&U, y0, B, &u); tshift(&V, y0, B, &v); tshift(&Q, y0, B, &q);
    if (b == 0 || b == 8) tshift(&Z, y0, B, &z);
    for (i = 0; i < n; i++) {
        double w = (SHi(b) - SLo(b)) / n;     /* exact: dyadic */
        if (!cell(b, side, y0, Y, B, L0, LY, &u, &v, &z, &q, SLo(b) + i * w, SLo(b) + (i + 1) * w)) {
            if (depth == 0 || ya == 0) return 0;
            return ybox(b, side, ya, y0, depth - 1) && ybox(b, side, y0, yb, depth - 1);
        }
    }
    return 1;
}
static int all_y(int b, int side) {
    double y1 = 0.0625; int m, i;
    for (m = 0; m < 60 && !ybox(b, side, 0, y1, 0); m++) y1 *= 0.5;
    if (m == 60) return 0;
    for (; y1 < 0.0625; y1 *= 2) if (!ybox(b, side, y1, 2 * y1, 14)) return 0;
    for (i = 1; i < 16; i++) if (!ybox(b, side, i * 0.0625, (i + 1) * 0.0625, 14)) return 0;
    return 1;
}

static void polyk(P *r, const double *k) { int i; pzero(r); r->d = NK - 1; for (i = 0; i < NK; i++) r->a[i] = pt(k[i]); }

/* a_n(D) = (-1)^n (2n+nu+2) X^n/(nu+1)_{2n+2} 0F1(;nu+2n+3;-X) */
static I acoef(int D, int n) {
    I X = XD[D], r = pt(2 * n + 0.5 * D + 1); int i;
    for (i = 0; i < n; i++) r = mul(r, X);
    for (i = 0; i < 2 * n + 2; i++) r = dvd(r, pt(0.5 * D + i));
    r = mul(r, f01(pt(0.5 * D + 2 * n + 2), X));
    return n & 1 ? neg(r) : r;
}
/* side=+1: H>=0 with kappa = KLO; side=-1 (box 8 only): H<=0 with kappa = KUP. */
static int barta(int D, int b, int side) {
    static P c, t, p[NY], a[NY], a0[NY], vp[NY]; int n, j, N = b == 8 ? NF1 : NL; double cen = Cen(b);
    P kq; I k0 = dvd(mul(pt(2), XD[D]), pt(D));
    build(D, cen, N);
    polyk(&kq, side > 0 ? KLO[D - 1][b] : KUP[D - 1][b]);
    for (j = 0; j < NY; j++) { pzero(&p[j]); pzero(&a[j]); pzero(&a0[j]); }
    for (n = 0; n < N; n++) {
        pzero(&c);
        if (n < NL) for (j = 0; j < JL; j++) {
            double x = side > 0 ? CLO[D - 1][b][n][j] : CUP[D - 1][n][j];
            c.a[b == 8 ? j + 1 : j] = pt(x); c.d = b == 8 ? j + 1 : j;
        }
        if (b == 8) c.a[0] = acoef(D, n);
        if (b == 0) MM[n].a[0] = pt(0);       /* M_n - 1: M_n(0) = 1 exactly */
        for (j = 0; j <= n; j++) {
            pmul(&t, &PF[n][j], &c); padd(&p[j], &t);
            pmul(&t, &t, &MM[n]); padd(&a[j], &t);
        }
    }
    tset(&Q, p, N, 0, pt(1)); tailb = 0;
    for (j = 0; j < N; j++) pmul(&vp[j], &p[j], &kq);
    if (b > 0 && b < 8) { tset(&U, a, N, 0, pt(1)); tset(&V, vp, N, 0, pt(1)); }
    else if (b == 0) {                        /* kappa = 1 + s q(s); everything divided by s */
        for (j = 0; j < N; j++) if (a[j].a[0].h != 0 || a[j].a[0].n != 0) die("constant term");
        tset(&U, a, N, 1, pt(1)); tset(&V, vp, N, 0, pt(1)); tset(&Z, p, N, 0, pt(1));
        if (Z.rem != 0) die("Z rem");         /* cell() adds only the remainders of U and V */
    } else {                                  /* kappa = k0 (1 + sigma q); everything divided by t = -sigma */
        tset(&U, a, N, 1, pt(-1));
        for (j = 0; j < N; j++) {             /* -(kappa pF - k0 p0)/sigma = -k0 [ (pF-p0)/sigma + q pF ] */
            int k; t = p[j]; for (k = 0; k < t.d; k++) t.a[k] = t.a[k + 1];
            t.a[t.d] = pt(0); padd(&vp[j], &t);
            a0[j] = p[j]; for (k = 1; k < KM; k++) a0[j].a[k] = pt(0);
            a0[j].d = 0;
        }
        tset(&V, vp, N, 0, neg(k0)); tset(&Z, a0, N, 0, k0);
        if (Z.rem != 0) die("Z rem");
        {   /* tail n >= NF1; see Lemma "tail" of the paper */
            int i; double X = hi(XD[D]), nu1 = 0.5 * D, nn = NF1; I r = pt(2 * nn + nu1 + 1); double C, q = 0, rat;
            for (i = 0; i < NF1; i++) r = mul(r, pt(X));
            for (i = 0; i < 2 * NF1 + 2; i++) r = dvd(r, pt(nu1 + i));
            for (i = 0; i < NF1 + 2; i++) r = mul(r, pt(8));             /* 64 * 8^n */
            for (i = 0; i < NK; i++) q += mx(KLO[D-1][8][i], -KLO[D-1][8][i]) + mx(KUP[D-1][8][i], -KUP[D-1][8][i]);
            C = 1 + hi(k0) * (3 + q);
            r = mul(mul(r, pt(C)), pt((nn + 1) * (2 * nn + 1) * 4 * nn));
            rat = X * 8 * 2;                                             /* ratio of consecutive bounds */
            if (!(rat < 2.0 * (nn * nn))) die("tail ratio");
            tailb = 2 * hi(r);
        }
    }
    return all_y(b, side);
}

/* ---------- Rayleigh quotient upper bounds, boxes 0..7 ---------- */
#define KG 100
static P RN[DMAX + 1][8], RD[DMAX + 1][8];
static void rayleigh(int D, int b) {
    static P p[NR], a[NR], c, t, u; int n, j, i, m = 2 * NR - 2, k; double cen = Cen(b), bb = 0.5 * D;
    build(D, cen, NR);
    for (j = 0; j < NR; j++) { pzero(&p[j]); pzero(&a[j]); }
    for (n = 0; n < NR; n++) {
        pzero(&c); c.d = JR - 1; for (j = 0; j < JR; j++) c.a[j] = pt(CRR[D - 1][b][n][j]);
        for (j = 0; j <= n; j++) { pmul(&t, &PF[n][j], &c); padd(&p[j], &t); pmul(&t, &t, &MM[n]); padd(&a[j], &t); }
    }
    pzero(&RN[D][b]); pzero(&RD[D][b]);
    for (k = 0; k <= m; k++) {
        /* moments times prod_{i<m}(s+1+b+i), resp. prod_{i<m}(2s+1+b+i), constants divided out */
        for (n = 0; n < 2; n++) {
            pone(&u);
            for (i = 0; i < m; i++) { double e = (n + 1) * cen + 1 + i + (i < k ? 0 : bb), f = (n + 1) * cen + 1 + i + bb; plin(&u, dvd(pt(e), pt(f)), dvd(pt(n + 1), pt(f))); }
            pzero(&c);
            for (i = 0; i < NR; i++) if (k - i >= 0 && k - i < NR) { pmul(&t, &p[i], n ? &p[k - i] : &a[k - i]); padd(&c, &t); }
            pmul(&t, &c, &u); padd(n ? &RD[D][b] : &RN[D][b], &t);
        }
    }
}
/* log of the certified upper bound for kappa_D and its derivative, at/over s = c + S */
static void lk_ray(int D, int b, I S, I *val, I *der) {
    double bb = 0.5 * D, cen = Cen(b); int i, m = 2 * NR - 2; I s = add(pt(cen), S), v, d, N = pev(&RN[D][b], S), E = pev(&RD[D][b], S), q;
    v = sub(ilog(N), ilog(E)); d = sub(dvd(pdv(&RN[D][b], S), N), dvd(pdv(&RD[D][b], S), E));
    for (i = 0; i < m; i++) {
        I e = add(s, pt(1 + bb + i)), f = add(mul(pt(2), s), pt(1 + bb + i)); double e0 = cen + 1 + bb + i, f0 = 2 * cen + 1 + bb + i;
        v = add(v, sub(ilog(dvd(f, pt(f0))), ilog(dvd(e, pt(e0)))));
        d = add(d, sub(dvd(pt(2), f), inv(e)));
    }
    /* minus log of the lower bound for B(2s+1,b)/B(s+1,b) */
    for (i = 1; i <= KG; i++) {
        I x1 = add(s, pt(i)), x2 = add(mul(pt(2), s), pt(i + bb)), x3 = add(mul(pt(2), s), pt(i)), x4 = add(s, pt(i + bb));
        v = sub(v, ilog(dvd(mul(x1, x2), mul(x3, x4))));
        d = sub(d, sub(add(inv(x1), dvd(pt(2), x2)), add(dvd(pt(2), x3), inv(x4))));
    }
    q = add(s, pt(KG + 0.5)); { I l = ilog(add(pt(1), dvd(pt(bb), q)));
        v = add(v, mul(s, l)); d = add(d, sub(l, dvd(mul(s, pt(bb)), mul(q, add(q, pt(bb)))))); }
    *val = v; *der = d;
}
static void lk_pol(int D, int b, const double *k, I S, I *val, I *der) {
    P q; I v, d; polyk(&q, k); v = pev(&q, S); d = pdv(&q, S);
    if (b == 0 || b == 8) { d = add(v, mul(S, d)); v = add(pt(1), mul(S, v)); }
    *der = dvd(d, v); *val = ilog(v);
    if (b == 8) *val = add(*val, ilog(dvd(mul(pt(2), XD[D]), pt(D))));
}
static void lk(int D, int b, int side, I S, I *v, I *d) {
    if (side > 0) lk_pol(D, b, KLO[D - 1][b], S, v, d);
    else if (b == 8) lk_pol(D, b, KUP[D - 1][b], S, v, d);
    else lk_ray(D, b, S, v, d);
}
/* side +1: log(1+2s/d)+lk_lo(d+2)-lk_up(d) - s log rho > 0
 * side -1: log(1+(rho-1)s) - log(1+2s/d) - lk_up(d+2) + lk_lo(d) > 0 */
static void F(int d, int b, int side, I rho, I S, I *v, I *dv) {
    I v1, d1, v2, d2, s = add(pt(Cen(b)), S), w = add(pt(1), dvd(mul(pt(2), s), pt(d))), dw = dvd(num(2, d), w);
    lk(d + 2, b, side, S, &v1, &d1); lk(d, b, -side, S, &v2, &d2);
    if (side > 0) { I l = ilog(rho); *v = sub(sub(add(ilog(w), v1), v2), mul(s, l)); *dv = sub(sub(add(dw, d1), d2), l); }
    else { I r1 = sub(rho, pt(1)), x = add(pt(1), mul(r1, s)); *v = add(sub(sub(ilog(x), ilog(w)), v1), v2); *dv = add(sub(sub(dvd(r1, x), dw), d1), d2); }
}
static double worst[2];
/* bisects [a, a+w] (dyadic, exact) until the sign is certified */
static int fin(int d, int b, int side, I rho, double a, double w, int depth) {
    double m = a + 0.5 * w, t; I S = iv(a, a + w), v, dv, x, y;
    F(d, b, side, rho, S, &x, &dv);
    if (b == 0) t = lo(dv);               /* F(0) = 0, F' > 0 */
    else if (b == 8) t = -hi(dv);         /* F(1) = 0, F' < 0 */
    else { I s = add(pt(Cen(b)), S); F(d, b, side, rho, pt(m), &v, &y); t = lo(dvd(add(v, mul(dv, sub(S, pt(m)))), mul(s, sub(pt(1), s)))); }
    if (t > 0) { worst[side < 0] = mn(worst[side < 0], t); return 1; }
    if (depth == 0) return 0;
    return fin(d, b, side, rho, a, 0.5 * w, depth - 1) && fin(d, b, side, rho, m, 0.5 * w, depth - 1);
}
static int final(int d, int b, int side) {
    int i, n = 16; I rho = dvd(XD[d + 2], XD[d]); double w = (SHi(b) - SLo(b)) / n;
    for (i = 0; i < n; i++) if (!fin(d, b, side, rho, SLo(b) + i * w, w, 10)) return 0;
    return 1;
}

/* directed decimal output: floor/ceil at 6 decimals, x > 0 */
static void pr(I x) {
    I y = mul(x, pt(1e6)); long a = (long)lo(y), c = (long)hi(y) + 1;
    printf("[%ld.%06ld, %ld.%06ld]", a / 1000000, a % 1000000, c / 1000000, c % 1000000);
}

/* MXCSR must round toward +infinity, at entry and still at exit */
static void check_mode(void) { if ((get_mxcsr() & 0x6000u) != 0x4000u) die("rounding mode"); }

/* no argument: everything.  "2 a b": section 2 for a <= D <= b only.  "3": all but section 2. */
int main(int argc, char **argv) {
    int D, d, b, bad = 0, part = argc > 1 ? argv[1][0] - '0' : 0, D1 = 1, D2 = DM + 2;
    if (part == 2 && argc == 4) { D1 = atoi(argv[2]); D2 = atoi(argv[3]); if (D1 < 1 || D2 > DM + 2) die("range"); }
    round_up();
    check_mode();
    LOG2 = mul(pt(2), atanh_ser(num(1, 3)));
    if (part != 2) printf("interval arithmetic: SSE2 double, MXCSR rounding toward +infinity\n\n[1] X_D = j_{D/2-1,1}^2/4\n");
    for (D = 1; D <= DM + 2; D++) { zero_D(D); if (part != 2) { printf("D=%2d X in ", D); pr(XD[D]); printf("\n"); } }
    if (part != 2) printf("\n[2] certified bounds for kappa_D(s) on nine s-boxes covering [0,1]\n");
    for (D = D1; part != 3 && D <= D2; D++) {
        int okl = 1, oku;
        nbox = 0;
        for (b = 0; b < 9; b++) { int r = barta(D, b, 1); if (!r) printf("  FAIL lower D=%d box=%d\n", D, b); okl &= r; }
        oku = barta(D, 8, -1);
        printf("D=%2d lower %s, upper at s near 1 %s, cells %ld\n", D, okl ? "OK" : "FAIL", oku ? "OK" : "FAIL", nbox);
        bad += !okl + !oku;
    }
    if (part == 2) { check_mode(); return bad != 0; }
    for (D = 1; D <= DM + 2; D++) for (b = 0; b < 8; b++) rayleigh(D, b);
    printf("\n[3] ratio inequalities (worst = certified lower bound for slack/(s(1-s)),\n    or for |slope| of the slack in the two end boxes, times 1e6)\n");
    for (d = 1; d <= DM; d++) {
        int r1 = 1, r2 = 1, r3; I rho = dvd(XD[d + 2], XD[d]);
        worst[0] = worst[1] = 1e9;
        for (b = 0; b < 9; b++) { r1 &= final(d, b, 1); r2 &= final(d, b, -1); }
        r3 = hi(rho) < lo(add(pt(1), num(4, d)));
        printf("d=%2d rho ", d); pr(rho);
        printf("  rho^s<R %s (%ld)  R<1+(rho-1)s %s (%ld)  rho<1+4/d %s\n", r1 ? "OK" : "FAIL", (long)(worst[0] * 1e6), r2 ? "OK" : "FAIL", (long)(worst[1] * 1e6), r3 ? "OK" : "FAIL");
        bad += !r1 + !r2 + !r3;
    }
    printf("\n[4] enclosures of R_d(s) = (1+2s/d) kappa_{d+2}(s)/kappa_d(s)\n");
    for (d = 1; d <= DM; d++) for (b = 0; b < 9; b++) for (D = 0; D < 2; D++) {
        double sg = D * 0.0625; I S = pt(sg), s = add(pt(Cen(b)), S), v1, v2, v3, v4, x, w;
        if (b == 8 || (b == 0 && D == 0)) continue;
        lk(d + 2, b, 1, S, &v1, &x); lk(d, b, -1, S, &v2, &x); lk(d + 2, b, -1, S, &v3, &x); lk(d, b, 1, S, &v4, &x);
        w = add(pt(1), dvd(mul(pt(2), s), pt(d)));
        x = hull(mul(w, iexp(sub(v1, v2))), mul(w, iexp(sub(v3, v4))));
        printf("d=%2d s=%2d/16 R in ", d, 2 * b + D); pr(x); printf("\n");
    }
    printf("\nfailures %d\n", bad);
    check_mode();
    return bad != 0;
}
