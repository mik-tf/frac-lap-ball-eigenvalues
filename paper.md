---
title: "Certified Two-Sided Bounds for the Eigenvalue Ratio of the Fractional Laplacian on Balls"
description: "For balls in dimensions 1 to 10 and every order s in (0,1), the ratio of the first two eigenvalues of the restricted fractional Laplacian lies strictly between the s-th power of the classical ratio and its linear interpolation. Computer-assisted proof with directed rounding."
author: "Michaël Perreault"
date: "2026-12-25"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Eigenvalue ratios on balls"
header-includes:
  - \usepackage{float}
  - \usepackage{needspace}
  - \floatplacement{figure}{H}
  - \AtBeginDocument{\everymath{}}
  - \newtheorem{proposition}{Proposition}
---

```{=latex}
\makeatletter
\global\let\c@lemma\c@theorem
\global\let\c@corollary\c@theorem
\global\let\c@proposition\c@theorem
\makeatother
```

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Let $\lambda_1(s)<\lambda_2(s)$ be the first two distinct eigenvalues of the restricted fractional Laplacian $(-\Delta)^s$, $0<s<1$, on a ball in $\mathbb{R}^d$, and let $\rho_d=\lambda_2(1)/\lambda_1(1)=(j_{d/2,1}/j_{d/2-1,1})^2$ be the classical ratio. We prove, for $1\le d\le10$ and all $0<s<1$, that
$$
\rho_d^{\,s}<\frac{\lambda_2(s)}{\lambda_1(s)}<1+(\rho_d-1)s<1+\frac{4s}{d}.
$$
The first two inequalities become equalities at $s=0$ and $s=1$. The left one says that the relative gap of the restricted operator is strictly larger than that of the spectral fractional Laplacian on the same ball. Letting $s\to0$ we obtain strict two-sided bounds for the gap of the logarithmic Laplacian on balls. The proof is computer-assisted. It combines Barta's principle and the Rayleigh quotient with the explicit polynomial action of $(-\Delta)^s$ on the ball found by Dyda, Kuznetsov and Kwaśnicki, uses trial functions that depend polynomially on $s$, and treats the degenerate ends $s=0$ and $s=1$ exactly. All inequalities are checked in double precision with directed rounding, without library functions.

**Keywords.** Fractional Laplacian, eigenvalue ratio, ball, logarithmic Laplacian, Barta's principle, computer-assisted proof, interval arithmetic.

*Version 1.0.1, 2026-12-25. DOI: [10.5281/zenodo.25641773](https://doi.org/10.5281/zenodo.25641773). CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

Let $B\subset\mathbb{R}^d$ be a ball and $0<s<1$. The restricted fractional Laplacian on $B$ is the operator $(-\Delta)^s$ on $\mathbb{R}^d$, with Fourier symbol $|\xi|^{2s}$, acting on functions that vanish outside $B$. It generates the symmetric $2s$-stable process killed on leaving $B$. Its eigenvalues
$$
0<\lambda_1(s)<\lambda_2(s)\le\lambda_3(s)\le\cdots
$$
have no known closed form, not even for $d=1$. The quotient $\lambda_2(s)/\lambda_1(s)$ does not depend on the radius. At $s=1$ it is the classical number
$$
\rho_d=\left(\frac{j_{d/2,1}}{j_{d/2-1,1}}\right)^2,
$$
where $j_{\nu,1}$ is the first positive zero of the Bessel function $J_\nu$. It is the largest value of $\lambda_2/\lambda_1$ for the Dirichlet Laplacian over all bounded domains, by the theorem of Ashbaugh and Benguria [AB92], and it is below the bound $1+4/d$ of Payne, Pólya and Weinberger [PPW56]. As $s\to0$ all eigenvalues tend to $1$, so the quotient tends to $1$.

What happens in between? Two natural interpolations are the geometric one, $\rho_d^{\,s}$, and the linear one, $1+(\rho_d-1)s$. The first is exactly the ratio for another fractional power, the *spectral* one, whose eigenvalues are $\lambda_k(1)^s$. Chen and Song [CS05] proved $\tfrac12\lambda_k(1)^s\le\lambda_k(s)\le\lambda_k(1)^s$ on bounded convex domains. These bounds give the ratio only up to a factor $2$, and they leave open on which side of $\rho_d^{\,s}$ it lies. We show that on balls the two interpolations are strict lower and upper bounds.

```{=latex}
\begin{theorem}\label{thm.main}
Let $1\le d\le10$ and $0<s<1$. On every ball in $\mathbb{R}^d$,
\[
\rho_d^{\,s}<\frac{\lambda_2(s)}{\lambda_1(s)}<1+(\rho_d-1)s<1+\frac{4s}{d}.
\]
\end{theorem}
```

<!-- statement
id: thm.main
label: PROVED
certificate: code/expected_output.txt, code/expected_crosscheck.txt
-->

The left inequality can be written $\lambda_2(s)/\lambda_2(1)^s>\lambda_1(s)/\lambda_1(1)^s$: passing from the spectral to the restricted operator lowers both eigenvalues, and it lowers the first by the larger factor. Figure 1 shows the three curves.

![The ratio $R_d(s)=\lambda_2(s)/\lambda_1(s)$ between the two bounds of Theorem 1, for $d=1,2,3$. The dotted line is the weaker bound $1+4s/d$. Curves are double-precision Ritz values; they serve as illustration and are not used in the proof.](figures/ratio-band.png){#fig.band width=88%}

<!-- audio-description
Three side-by-side line plots for dimensions d = 1, 2, and 3 showing the eigenvalue ratio R_d(s) as a function of the order s from 0 to 1. In each panel, four curves meet at (0, 1) and the lower three meet at (1, rho_d): from bottom to top, the dash-dotted geometric lower bound rho_d^s, the solid blue curve R_d(s) strictly inside the shaded band, the dashed linear upper bound 1 + (rho_d - 1)s, and the dotted looser upper bound 1 + 4s/d.
-->

The end $s\to0$ has a meaning of its own. The logarithmic Laplacian $L_\Delta$, introduced by Chen and Weth [CW19], is the operator with Fourier symbol $2\log|\xi|$, and Feulefack, Jarohs and Weth [FJW22] proved that $\lambda_k(s)=1+s\lambda_k^{L}+o(s)$ as $s\to0^+$, where $\lambda_k^{L}$ are the Dirichlet eigenvalues of $L_\Delta$.

```{=latex}
\begin{corollary}\label{cor.log}
For $1\le d\le10$ and every ball $B\subset\mathbb{R}^d$, the first two Dirichlet eigenvalues of the logarithmic Laplacian on $B$ satisfy
\[
\log\rho_d<\lambda_2^{L}(B)-\lambda_1^{L}(B)<\rho_d-1<\frac4d .
\]
\end{corollary}
```

<!-- statement
id: cor.log
label: PROVED
certificate: code/expected_output.txt, code/expected_crosscheck.txt
-->

A limit of Theorem 1 would give only weak inequalities here; the strict ones come from the certified slopes at $s=0$.

**What was known.** Dyda, Kuznetsov and Kwaśnicki [DKK17a, DKK17b] found the polynomial formula on which this paper rests, and used it to compute upper and lower bounds for the eigenvalues of the ball numerically, at given values of $s$. That second eigenfunctions of the ball are antisymmetric was conjectured by Bañuelos and Kulczycki [BK04], who proved it for $d=1$, $s=1/2$. It was proved in further cases in [DKK17a] and [Fer19], and for all $d$ and all $0<s<1$ by Fall, Feulefack, Temgoua and Weth [FFTW21]; see also [BBDG22]. We use this result and claim nothing new about it. For $d=1$ and $s=1/2$ precise two-sided bounds of the eigenvalues are in [KKMS10], and for $d=1$ and all $s$ Kwaśnicki [Kwa12] proved a two-term asymptotic formula for $\lambda_n(s)$ as $n\to\infty$. Universal bounds for general domains are a different question; see [HY09] and [Per26]. We found no earlier comparison of $\lambda_2(s)/\lambda_1(s)$ on balls with $\rho_d^{\,s}$ or $1+(\rho_d-1)s$, and no bounds for the gap in Corollary 2. This statement reflects our search and nothing stronger.

**The difficulty.** At each fixed $s$ the inequalities have room, and any good enclosure of two eigenvalues proves them. The problem is that $s$ ranges over an open interval, and that both slacks vanish at both ends. Enclosures of fixed width can never close the proof there. Near $s=0$ and $s=1$ we therefore need bounds for $\lambda_1$ that are exact at the end and carry the right slope. Section 4 constructs them.

# Setting {#sec.setting}

Take $B$ to be the unit ball. It is convenient to let the dimension vary, so we write $D$ for a dimension and $\lambda_1^{(D)}(s)$ for the lowest eigenvalue on the unit ball of $\mathbb{R}^D$. The ground state $\varphi_1$ is positive in $B$ and radial. Put
$$
b=\frac D2,\qquad y=1-|x|^2\in(0,1]\quad\text{in }B,
$$
and, with $(q)_n=q(q+1)\cdots(q+n-1)$,
$$
P_n(s,y)=\sum_{k=0}^{n}\frac{(-n)_k(n+s+b)_k}{(s+1)_k\,k!}\,y^k .
$$
These are Jacobi polynomials in $1-2y$, normalized by $P_n(s,0)=1$. By [DKK17b, Theorem 3],
$$
(-\Delta)^s\bigl(y_+^{s}P_n(s,y)\bigr)=\mu_n(s)\,P_n(s,y)\quad\text{in }B,\qquad
\mu_n(s)=\frac{4^s\,\Gamma(1+s+n)\,\Gamma(b+s+n)}{n!\,\Gamma(b+n)} . \tag{1}
$$
We use the normalized quantities
$$
M_n(s)=\frac{\mu_n(s)}{\mu_0(s)}=\frac{(1+s)_n(b+s)_n}{n!\,(b)_n},\qquad
\kappa_D(s)=\frac{\lambda_1^{(D)}(s)}{\mu_0(s)} .
$$
They are free of Gamma functions, and $\kappa_D(0)=1$. Let $X_D=j_{b-1,1}^2/4$, which is the first zero of $X\mapsto{}_0F_1(;b;-X)$. Since $\lambda_1^{(D)}(1)=4X_D$ and $\mu_0(1)=2D$,
$$
\kappa_D(1)=\frac{2X_D}{D}. \tag{2}
$$

# Reduction to ground states {#sec.reduction}

If $V$ is a solid harmonic polynomial of degree $l$ on $\mathbb{R}^d$, then $(-\Delta)^s$ acts on $V(x)f(|x|)$ as it acts on the radial function $f$ in dimension $d+2l$ [DKK17b]. The spectrum of the ball in $\mathbb{R}^d$ is therefore the union over $l$ of the radial spectra in dimension $d+2l$. The antisymmetric functions of lowest energy are $x_i f(|x|)$, with $l=1$.

```{=latex}
\begin{lemma}\label{lem.red}
For $d\ge1$ and $0<s<1$ the second eigenvalue of the ball in $\mathbb{R}^d$ is $\lambda_1^{(d+2)}(s)$. Consequently
\[
R_d(s):=\frac{\lambda_2(s)}{\lambda_1(s)}=\Bigl(1+\frac{2s}{d}\Bigr)\frac{\kappa_{d+2}(s)}{\kappa_d(s)} .
\]
\end{lemma}
```

<!-- statement
id: lem.red
label: PROVED
-->

*Proof of Lemma \ref{lem.red}.* By [FFTW21] every second eigenfunction $u$ is antisymmetric, that is, odd with respect to some hyperplane through the centre, which we may take to be $x_1=0$. Hence $\lambda_2(s)$ is the lowest eigenvalue among functions odd in $x_1$. The function $x_1f(|x|)$, with $f>0$ the ground state in dimension $d+2$, is odd in $x_1$ and positive for $x_1>0$, so it is the ground state of the odd sector, and $\lambda_2(s)=\lambda_1^{(d+2)}(s)$. The formula follows from $\mu_0^{(d+2)}/\mu_0^{(d)}=(d/2+s)/(d/2)$. $\square$

For $d\ge2$ the $d$ functions $x_if(|x|)$ share this eigenvalue, so $\lambda_3(s)=\lambda_2(s)$. Every computation below concerns the quotient $\lambda_1^{(d+2)}/\lambda_1^{(d)}$; the literature enters only to identify it with $\lambda_2/\lambda_1$.

By Lemma 3, Theorem 1 follows from bounds $\kappa_D^-(s)\le\kappa_D(s)\le\kappa_D^+(s)$ for $1\le D\le12$ such that, for $1\le d\le10$ and $0<s<1$,
$$
\Phi(s):=\log\Bigl(1+\frac{2s}d\Bigr)+\log\kappa^-_{d+2}(s)-\log\kappa^+_d(s)-s\log\rho_d>0, \tag{3}
$$
$$
\Psi(s):=\log\bigl(1+(\rho_d-1)s\bigr)-\log\Bigl(1+\frac{2s}d\Bigr)-\log\kappa^+_{d+2}(s)+\log\kappa^-_d(s)>0, \tag{4}
$$
together with $\rho_d<1+4/d$.

# Certified bounds for the ground state {#sec.bounds}

**Two principles.** Let $p(y)=\sum_nc_nP_n(s,y)$ be a finite sum, or one whose coefficients decay faster than geometrically, and let $u=y_+^sp(y)$. By (1), $(-\Delta)^su=\mu_0\sum_nc_nM_nP_n$ in $B$. For a number $\kappa$ put
$$
H_\kappa(y)=\sum_nc_nM_n(s)P_n(s,y)-\kappa\,y^s\sum_nc_nP_n(s,y).
$$

```{=latex}
\begin{lemma}[Barta]\label{lem.barta}
Suppose $p>0$ on $(0,1)$. If $H_\kappa\ge0$ on $(0,1)$, then $\kappa_D(s)\ge\kappa$. If $H_\kappa\le0$ on $(0,1)$, then $\kappa_D(s)\le\kappa$.
\end{lemma}
```

<!-- statement
id: lem.barta
label: PROVED
-->

*Proof of Lemma \ref{lem.barta}.* The function $u$ lies in the form domain, and $(-\Delta)^su$ is bounded in $B$. Pairing with $\varphi_1>0$ gives
$$
\bigl(\lambda_1^{(D)}-\kappa\mu_0\bigr)\int_Bu\,\varphi_1=\int_B\bigl((-\Delta)^su-\kappa\mu_0u\bigr)\varphi_1=\mu_0\int_BH_\kappa\,\varphi_1,
$$
and $\int_Bu\varphi_1>0$. $\square$

This is the argument of Barta [Bar37]. The second principle is the Rayleigh quotient. For a polynomial $p$, in the variable $y$,
$$
\kappa_D(s)\le\frac{\int_0^1y^sp\,\bigl(\sum_nc_nM_nP_n\bigr)(1-y)^{b-1}dy}{\int_0^1y^{2s}p^2(1-y)^{b-1}dy}. \tag{5}
$$
Both integrals are finite sums of Beta functions $B(s+1+k,b)$ and $B(2s+1+k,b)$, with $k\ge0$ an integer. After division by the first member of each family only rational functions of $s$ remain, except for one quotient, which is an infinite product of explicit factors.

```{=latex}
\begin{lemma}\label{lem.beta}
For $0\le s\le1$, $b>0$ and $K\ge0$,
\[
\frac{B(2s+1,b)}{B(s+1,b)}=\prod_{m=1}^\infty\frac{(m+s)(m+b+2s)}{(m+2s)(m+b+s)},
\]
every factor is at most $1$, and the factors with $m>K$ have a product of at least $\bigl(1+b/(K+\frac12+s)\bigr)^{-s}$.
\end{lemma}
```

<!-- statement
id: lem.beta
label: PROVED
-->

*Proof of Lemma \ref{lem.beta}.* The product formula is Euler's product for the Gamma function. In each factor the numerator minus the denominator is $-sb$. Minus the logarithm of the factor is $\int_s^{2s}g(m+t)\,dt$ with $g(z)=1/z-1/(z+b)$, which is convex. By the midpoint inequality,
$$
\sum_{m>K}g(m+t)\le\int_{K+1/2}^\infty g(z+t)\,dz=\log\Bigl(1+\frac b{K+\frac12+t}\Bigr),
$$
which is at most its value at $t=s$. $\square$

**The end $s=0$.** For $s=0$ we have $M_n=1$, so $H_1=0$ for every choice of $c_n$: the operator degenerates to the identity. On $[0,\frac1{16}]$ we take $\kappa^-=1+sq(s)$ with a polynomial $q$ and divide by $s$:
$$
\frac{H_{\kappa^-}}s=\sum_nc_n\frac{M_n-1}sP_n-y^s\,q\,p-p\,\frac{y^s-1}s . \tag{6}
$$
The first term is a polynomial in $y$ with coefficients rational in $s$, regular at $s=0$, and $(y^s-1)/s=\log y\cdot\phi(s\log y)$ with $\phi(x)=(e^x-1)/x$. The quotient (6) can be bounded below uniformly down to $s=0$. The Rayleigh quotient (5) is exact at $s=0$ and needs no change.

**The end $s=1$.** Here the exact ground state is known, and a trial function must reproduce it at $s=1$. Write $\nu=b-1$ and $X=X_D$.

```{=latex}
\begin{lemma}\label{lem.one}
Let
\[
a_n=(-1)^n\,\frac{(2n+\nu+2)\,X^n}{(\nu+1)_{2n+2}}\;{}_0F_1(;\nu+2n+3;-X).
\]
Then, with $\kappa_0=2X/D$,
\[
\sum_{n\ge0}a_nP_n(1,y)=\frac{{}_0F_1(;b;-X(1-y))}{X\,y},\qquad
\sum_{n\ge0}a_nM_n(1)P_n(1,y)=\kappa_0\,y\sum_{n\ge0}a_nP_n(1,y).
\]
\end{lemma}
```

<!-- statement
id: lem.one
label: PROVED
-->

*Proof of Lemma \ref{lem.one}.* The classical ground state is $\varphi(x)={}_0F_1(;b;-X|x|^2)$, a multiple of $|x|^{-\nu}J_\nu(2\sqrt X|x|)$. The $P_n(1,\cdot)$ are orthogonal for the weight $y(1-y)^\nu$ on $(0,1)$, with
$$
\int_0^1P_n(1,y)^2\,y(1-y)^\nu dy=\frac{1}{(n+1)(2n+\nu+2)(n+\nu+1)} .
$$
The coefficients of $\varphi/y$ in this basis are integrals of $\varphi P_n(1,\cdot)$ against $(1-y)^\nu$. By (1) at $s=1$ and the self-adjointness of the Dirichlet Laplacian,
$$
\mu_n(1)\int_B\varphi P_n(1,\cdot)=\int_B\varphi\,(-\Delta)\bigl(yP_n(1,\cdot)\bigr)=4X\int_B\varphi\,y\,P_n(1,\cdot),
$$
where the first equality is (1) and the second holds because $-\Delta\varphi=4X\varphi$ and both functions vanish on the boundary. With $r=|x|$, $\xi=2\sqrt X$ and $\varphi=\Gamma(\nu+1)X^{-\nu/2}r^{-\nu}J_\nu(\xi r)$, the last integral is the classical one [Sze75; DLMF, Section 18.17]
$$
\int_0^1r^{\nu+1}(1-r^2)P_n(1,1-r^2)J_\nu(\xi r)\,dr=2\,(-1)^n\,\xi^{-2}J_{\nu+2n+2}(\xi) ,
$$
which for $n=0$ is Sonine's integral. Substituting $y=1-r^2$ and writing $J_{\nu+2n+2}$ as a power times ${}_0F_1$, we get
$$
\int_0^1\varphi\,yP_n(1,y)(1-y)^\nu dy=(-1)^n\frac{X^n}{(\nu+1)_{2n+2}}\;{}_0F_1(;\nu+2n+3;-X) .
$$
Since $\mu_n(1)=4(n+1)(n+\nu+1)$, the coefficient of $\varphi/y$ is this number times $4X/\mu_n(1)=X/((n+1)(n+\nu+1))$, divided by the squared norm above. The factors $(n+1)(n+\nu+1)$ cancel and the coefficient is exactly $Xa_n$, which is the first identity. The coefficients decay factorially, so the series may be differentiated term by term. Applying $-\Delta$ to $y\sum a_nP_n(1,y)=\varphi/X$ gives $\sum a_n\mu_n(1)P_n(1,y)=4\varphi=4Xy\sum a_nP_n(1,y)$, and division by $\mu_0(1)=2D$ gives the second identity. $\square$

On $[\frac{15}{16},1]$ put $\sigma=s-1$ and $t=-\sigma$. We take $c_n=a_n+\sigma\tilde c_n(\sigma)$ with polynomials $\tilde c_n$ that vanish for $n\ge11$, and $\kappa^\pm=\kappa_0(1+\sigma q^\pm(\sigma))$. By Lemma 6 the function $H_{\kappa^\pm}$ vanishes identically at $\sigma=0$. With $p_0=\sum a_nP_n(1,y)$,
$$
\frac{H_\kappa}t=\frac{\sum_nc_nM_nP_n-\kappa_0yp_0}t+\kappa_0\,y^s\Bigl(\frac{p-p_0}\sigma+q\,p\Bigr)-\kappa_0\,p_0\,\frac{y^s-y}t , \tag{7}
$$
where $(y^s-y)/t=-y\log y\;\phi(\sigma\log y)$. Again the quotient is regular up to $s=1$, and Lemma 4 applies on both sides.

**The tail.** The sums in (7) are infinite. Terms with $n\ge24$ are not evaluated but bounded.

```{=latex}
\begin{lemma}\label{lem.tail}
Let $1\le D\le12$, $\frac{15}{16}\le s\le1$ and $C=1+\kappa_0\bigl(3+\sup|q|\bigr)$. The terms with $n\ge24$ change the right side of \textup{(7)} by at most $2r_{24}$, where
\[
r_n=\frac{(2n+\nu+2)X^n}{(\nu+1)_{2n+2}}\cdot64\cdot8^n\cdot(n+1)(2n+1)\cdot4n\cdot C .
\]
The same number bounds their contribution to $p$.
\end{lemma}
```

<!-- statement
id: lem.tail
label: PROVED
-->

*Proof of Lemma \ref{lem.tail}.* We have $|{}_0F_1(;\nu+2n+3;-X)|\le1$, which bounds $a_n$. Next, $(n+s+b)_k/(s+1)_k\le(n+7)_k/k!\le2^{n+6+k}$, so $|P_n|\le2^{n+6}\sum_k\binom nk2^k=64\cdot6^n\le64\cdot8^n$. Also $M_n(s)\le M_n(1)=(n+1)(1+2n/D)\le(n+1)(2n+1)$. The program multiplies $p$ and $H_\kappa$ by the factor $F(s)=\prod_{i=0}^{22}\frac{s+1+i}{2+i}$ of Section 5. Here $0<F(s)\le1=F(1)$ and $F'/F=\sum_{i=0}^{22}\frac1{s+1+i}<3$, so $F$ does not enlarge any bound above and leaves the identities at $s=1$ unchanged. The logarithmic derivatives in $s$ of $M_n$ and of the coefficients of $P_n$ are sums of reciprocals. Together with $F'/F$ they are at most $3\log n+7<4n$ for $n\ge24$. The $n$-th term of $H_\kappa$ vanishes at $s=1$ up to a quantity whose sum over all $n$ is zero by Lemma 6 and is dropped, so the mean value theorem bounds the $n$-th term of (7) by $|a_n|$ times
$$
64\cdot8^n\,(n+1)(2n+1)\cdot4n\cdot\bigl(1+\kappa_0(1+|q|)+\kappa_0\sup_{0<y<1}(y^s-y)/t\bigr).
$$
Finally $(y^{1-t}-y)/t\le1/(e(1-t))<1$. The quotient $r_{n+1}/r_n$ is at most $\frac12$ for $n\ge24$; the program checks the sufficient condition $16X<2\cdot24^2$. $\square$

# Computation and proof {#sec.proof}

**Trial data.** The interval $[0,1]$ is covered by nine boxes: $[0,\frac1{16}]$ with centre $c=0$, seven boxes of half-width $\frac1{16}$ around $c=\frac18,\ldots,\frac78$, and $[\frac{15}{16},1]$ with centre $c=1$. In each box and each dimension $D\le12$ the coefficients $c_n$ and the bounds $\kappa^-$ (and $\kappa^+$ in the last box) are polynomials in $\sigma=s-c$ of low degree. They come from floating-point Ritz vectors and linear programming, and are stored as a table. Nothing about their origin is used: the program verifies the hypotheses of Lemma 4 for whatever numbers the table contains. In the first eight boxes $\kappa^+$ is given directly by (5) and Lemma 5.

**Verification.** The program `certify.c` is about as simple as such a program can be. An interval $[a,b]$ is stored as the pair $(-a,b)$, the processor is set to round upward once, and every operation then rounds outward. Exponential, logarithm, $\phi$ and ${}_0F_1$ are evaluated from their series with explicit remainder bounds; no mathematical library is linked, and no fused operation or hardware square root occurs. With $N$ terms kept in a box with centre $c$, the hypotheses are multiplied by $F(s)=\prod_{i=0}^{N-2}\frac{s+1+i}{c+1+i}>0$, which clears the denominators $(s+1)_k$ of the $P_n$. Each hypothesis is an inequality $G(s,y)>0$ on a rectangle, where $G$ consists of polynomials in $(\sigma,y)$, multiplied by $1$, $y^s$ and the elementary function in (6) or (7). The rectangles are subdivided adaptively, and on each cell $G$ is bounded below by a mean-value form in both variables. Near $y=0$, where the logarithm is unbounded, the monotonicity of $(y^s-1)/s$ and $(y^s-y)/t$ in $y$ replaces subdivision. The numbers $X_D$ are enclosed by a sign change of ${}_0F_1(;b;-X)$ and the sign of its derivative.

```{=latex}
\begin{proposition}\label{prop.cert}
For $1\le D\le12$ the tabulated functions satisfy $\kappa_D^-(s)\le\kappa_D(s)\le\kappa_D^+(s)$ on $(0,1)$. For $1\le d\le10$ the inequalities \textup{(3)} and \textup{(4)} hold on $(0,1)$, $\Phi'(0)>0$ and $\Psi'(0)>0$, and $\rho_d<1+4/d$.
\end{proposition}
```

<!-- statement
id: prop.cert
label: PROVED
certificate: code/expected_output.txt, code/expected_crosscheck.txt
-->

*Proof of Proposition \ref{prop.cert}.* The first claim is the verification just described, which takes $5\,792\,007$ cell evaluations (cells that had to be subdivided are counted too). For the second, $\Phi$ and $\Psi$ are bounded below on subintervals of the seven inner boxes. In the first box $\Phi(0)=\Psi(0)=0$ exactly, since $\kappa^\pm(0)=1$, and the program shows $\Phi'>0$ and $\Psi'>0$ on the whole box. In the last box $\Phi(1)=\Psi(1)=0$ exactly, by (2), and it shows $\Phi'<0$ and $\Psi'<0$. All tests succeed. $\square$

*Proof of Theorem \ref{thm.main}.* Combine Lemma 3 with (3), (4) and $\rho_d-1<4/d$. $\square$

*Proof of Corollary \ref{cor.log}.* The expansion of [FJW22] gives $R_d'(0^+)=\lambda_2^{L}(B)-\lambda_1^{L}(B)$ for the unit ball. Near $s=0$ we have $\log R_d(s)\ge s\log\rho_d+\Phi(s)$, with equality at $s=0$, so $R_d'(0^+)\ge\log\rho_d+\Phi'(0)>\log\rho_d$. The upper bound follows in the same way from $\Psi$. A dilation by $r$ shifts every eigenvalue of $L_\Delta$ by $-2\log r$, so all balls have the same gap. $\square$

The same run prints enclosures of $R_d(s)$ at $s=\frac k{16}$, $1\le k\le15$. Their relative width is below $1.4\cdot10^{-3}$. Table 1 gives a selection.

| $d$ | $\rho_d$ | $R_d(1/4)$ | $R_d(1/2)$ | $R_d(3/4)$ |
|:--:|:--:|:--:|:--:|:--:|
| $1$ | $4.0000$ | $[1.6498,\,1.6518]$ | $[2.3781,\,2.3806]$ | $[3.1660,\,3.1687]$ |
| $2$ | $2.5387$ | $[1.3450,\,1.3466]$ | $[1.7205,\,1.7224]$ | $[2.1198,\,2.1217]$ |
| $3$ | $2.0457$ | $[1.2391,\,1.2406]$ | $[1.4952,\,1.4969]$ | $[1.7648,\,1.7664]$ |
| $4$ | $1.7964$ | $[1.1844,\,1.1859]$ | $[1.3800,\,1.3816]$ | $[1.5843,\,1.5858]$ |
| $5$ | $1.6452$ | $[1.1508,\,1.1522]$ | $[1.3095,\,1.3110]$ | $[1.4745,\,1.4759]$ |
| $6$ | $1.5434$ | $[1.1278,\,1.1292]$ | $[1.2617,\,1.2632]$ | $[1.4003,\,1.4017]$ |
| $7$ | $1.4700$ | $[1.1111,\,1.1125]$ | $[1.2271,\,1.2286]$ | $[1.3468,\,1.3481]$ |
| $8$ | $1.4146$ | $[1.0984,\,1.0997]$ | $[1.2008,\,1.2022]$ | $[1.3062,\,1.3075]$ |
| $9$ | $1.3711$ | $[1.0883,\,1.0897]$ | $[1.1801,\,1.1815]$ | $[1.2743,\,1.2757]$ |
| $10$ | $1.3361$ | $[1.0802,\,1.0816]$ | $[1.1634,\,1.1648]$ | $[1.2486,\,1.2500]$ |

: Certified enclosures of $R_d(s)=\lambda_2(s)/\lambda_1(s)$ on the ball. The values of $\rho_d$ are rounded.

Figure 2 shows where the ratio lies between the two bounds, and Figure 3 shows Corollary 2.

![Position of $R_d(s)$ in the band of Theorem 1: $0$ is the lower bound $\rho_d^{\,s}$ and $1$ is the upper bound $1+(\rho_d-1)s$. Curves are Ritz values; vertical bars are certified enclosures.](figures/band-position.png){#fig.pos width=78%}

<!-- audio-description
Line plot of the normalized position of R_d(s) between 0 (dash-dotted lower bound rho_d^s) and 1 (dashed upper bound 1 + (rho_d - 1)s) versus s in [0, 1] for d = 1, 2, 4, and 10. All four smooth curves rise gently from roughly 0.62 at s = 0 to between 0.72 and 0.84 at s = 1, ordered downward with increasing dimension, with vertical error bars marking the certified enclosures at selected orders.
-->

Across the certified dimensions, the normalized position of $R_d(s)$ stays strictly inside $(0,1)$, rising smoothly with $s$ and shifting downward as $d$ increases. Figure 3 displays the corresponding small-order slopes of Corollary 2.

![The gap $\lambda_2^{L}(B)-\lambda_1^{L}(B)$ of the logarithmic Laplacian on balls, with the bounds of Corollary 2. Gaps are numerical values, obtained from Ritz values of $R_d$ near $s=0$; the order of the four curves is proved for integers $d\le10$.](figures/log-laplacian-gap.png){#fig.log width=78%}

<!-- audio-description
Semi-logarithmic plot over integer dimensions d = 1 to 10 showing four strictly ordered decreasing sequences from bottom to top: the dash-dotted green curve log(rho_d), the solid blue curve of the logarithmic Laplacian gap lambda_2^L(B) - lambda_1^L(B), the dashed orange curve rho_d - 1, and the dotted gray curve 4/d.
-->

For each integer $1\le d\le10$, the certified endpoint slopes at $s=0$ place the logarithmic Laplacian gap strictly between $\log\rho_d$ and $\rho_d-1$, with all four quantities decreasing monotonically in $d$.

# Cross-checks {#sec.checks}

The program was compiled without optimization and with `-O2`. The two outputs agree byte for byte. The disassembled binary contains no fused multiply-add, square root or x87 instruction, and links no mathematical library.

A separate program recomputes the main quantities by another route: Ritz matrices from Gauss-Jacobi quadrature in 40-digit arithmetic with `mpmath`. It compares the zeros $X_D$ (12 values), the 150 enclosures of $R_d$, the bounds for $\kappa_D$ at 648 points, the signs of $H_\kappa$ at 1680 points, both identities of Lemma 6 at 72 points, the tail bound at 108 points, two published values for the interval at $s=\frac12$ [KKMS10], and Theorem 1 itself at 120 random orders. No comparison failed. These checks are not part of the proof. They guard against an error in the formulas that both the text and the program would share.

# Remarks and limits {#sec.remarks}

**Dimension.** The restriction $d\le10$ comes from the tabulated trial data, and the slack in (4) shrinks as $d$ grows; Theorem 1 and Corollary 2 are established for $1\le d\le10$ and all $0<s<1$.

**Monotonicity.** Numerically, on a grid of $60$ values of $s$ and for $1\le d\le 10$, $R_d(s)$ increases and is convex in $s$, $\log R_d(s)$ is concave, and the position plotted in Figure 2 increases with $s$. None of these monotonicity or convexity properties is proved here; the certification relies solely on the pointwise inequalities (3) and (4).

**Other domains.** The argument relies on formula (1), which is specific to Euclidean balls. Spherical shells and general convex domains do not admit this polynomial basis, so Theorem 1 and Corollary 2 apply exclusively to balls in $\mathbb{R}^d$, $1\le d\le10$.

# Code and data {#sec.code .unnumbered}

The code and data are archived at https://github.com/mik-tf/frac-lap-ball-eigenvalues (DOI: 10.5281/zenodo.25641773). The folder `code/` contains the certifier `certify.c`, the table `trials.h` with the script `make_trials.py` that produced it, the independent check `crosscheck.py`, the recorded outputs `expected_output.txt`, `expected_crosscheck.txt` and `c99_audit.txt`, the verification wrappers `run_certifier.sh`, `verify_c99.sh` and `replay_check.sh`, and SHA-256 checksums of all these files in `SHA256SUMS`. The script `replay_check.sh` verifies the checksums, rebuilds everything, compares the outputs and runs the cross-check in about two and a half minutes on two cores. The figures are drawn by `figures/make_figures.py`.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

\setlength{\parskip}{0.5\baselineskip}

[AB92] M. S. Ashbaugh and R. D. Benguria, *A sharp bound for the ratio of the first two eigenvalues of Dirichlet Laplacians and extensions*, Ann. of Math. 135 (1992), 601-628. https://doi.org/10.2307/2946578

[Bar37] J. Barta, *Sur la vibration fondamentale d'une membrane*, C. R. Acad. Sci. Paris 204 (1937), 472-473.

[BBDG22] J. Benedikt, V. Bobkov, R. N. Dhara and P. Girg, *Nonradiality of second eigenfunctions of the fractional Laplacian in a ball*, Proc. Amer. Math. Soc. 150 (2022), 5335-5348. https://doi.org/10.1090/proc/16062

[BK04] R. Bañuelos and T. Kulczycki, *The Cauchy process and the Steklov problem*, J. Funct. Anal. 211 (2004), 355-423. https://doi.org/10.1016/j.jfa.2004.02.005

[CS05] Zhen-Qing Chen and R. Song, *Two-sided eigenvalue estimates for subordinate processes in domains*, J. Funct. Anal. 226 (2005), 90-113. https://doi.org/10.1016/j.jfa.2005.05.004

[CW19] H. Chen and T. Weth, *The Dirichlet problem for the logarithmic Laplacian*, Comm. Partial Differential Equations 44 (2019), 1100-1139. https://doi.org/10.1080/03605302.2019.1611851

[DKK17a] B. Dyda, A. Kuznetsov and M. Kwaśnicki, *Eigenvalues of the fractional Laplace operator in the unit ball*, J. Lond. Math. Soc. 95 (2017), 500-518. https://doi.org/10.1112/jlms.12024

[DKK17b] B. Dyda, A. Kuznetsov and M. Kwaśnicki, *Fractional Laplace operator and Meijer G-function*, Constr. Approx. 45 (2017), 427-448. https://doi.org/10.1007/s00365-016-9336-4

[DLMF] *NIST Digital Library of Mathematical Functions*, https://dlmf.nist.gov.

[Fer19] R. A. C. Ferreira, *Anti-symmetry of the second eigenfunction of the fractional Laplace operator in a 3-D ball*, NoDEA Nonlinear Differential Equations Appl. 26 (2019), article 6. https://doi.org/10.1007/s00030-019-0554-x

[FFTW21] M. M. Fall, P. A. Feulefack, R. Y. Temgoua and T. Weth, *Morse index versus radial symmetry for fractional Dirichlet problems*, Adv. Math. 384 (2021), 107728. https://doi.org/10.1016/j.aim.2021.107728

[FJW22] P. A. Feulefack, S. Jarohs and T. Weth, *Small order asymptotics of the Dirichlet eigenvalue problem for the fractional Laplacian*, J. Fourier Anal. Appl. 28 (2022), article 18. https://doi.org/10.1007/s00041-022-09908-8

[HY09] E. M. Harrell and S. Yildirim Yolcu, *Eigenvalue inequalities for Klein-Gordon operators*, J. Funct. Anal. 256 (2009), 3977-3995. https://doi.org/10.1016/j.jfa.2008.12.008

[KKMS10] T. Kulczycki, M. Kwaśnicki, J. Małecki and A. Stós, *Spectral properties of the Cauchy process on half-line and interval*, Proc. Lond. Math. Soc. 101 (2010), 589-622. https://doi.org/10.1112/plms/pdq010

[Kwa12] M. Kwaśnicki, *Eigenvalues of the fractional Laplace operator in the interval*, J. Funct. Anal. 262 (2012), 2379-2402. https://doi.org/10.1016/j.jfa.2011.12.004

[Per26] M. Perreault, *Universal Bounds for the Ratio of the First Two Eigenvalues of Restricted Fractional Laplacians*, preprint, 2026. https://doi.org/10.5281/zenodo.25619367

[PPW56] L. E. Payne, G. Pólya and H. F. Weinberger, *On the ratio of consecutive eigenvalues*, J. Math. Phys. 35 (1956), 289-298. https://doi.org/10.1002/sapm1956351289

[Sze75] G. Szegő, *Orthogonal Polynomials*, 4th ed., Amer. Math. Soc., 1975.
