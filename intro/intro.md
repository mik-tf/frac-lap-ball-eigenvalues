---
title: "How the First Two Tones of a Ball Move With the Order"
description: "An introduction, in words, to a two-sided bound for the first two eigenvalues of the fractional Laplacian on a ball."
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
header_title: "Two tones of a ball"
header-includes:
  - \usepackage{float}
  - \usepackage{needspace}
  - \floatplacement{figure}{H}
  - \AtBeginDocument{\everymath{}}
---

**Abstract.** A round drum has a lowest tone and a second tone, and the quotient of the two is a known number. Replace the drum by a particle that moves in jumps, and that number starts to depend on how large the jumps tend to be. This introduction explains the setting in plain language and presents a result that traps the quotient between two simple formulas, for balls in one to ten dimensions and for every jump law in a natural family. It accompanies the research paper *Certified Two-Sided Bounds for the Eigenvalue Ratio of the Fractional Laplacian on Balls* [Per26].

**Keywords.** fractional Laplacian; eigenvalue ratio; jump process; computer-assisted proof; introductory text.

*Version 1.0.1, 2026-12-25. DOI: [10.5281/zenodo.25641773](https://doi.org/10.5281/zenodo.25641773). CC BY 4.0.*

# Tones and escape

**A drum and a wandering particle.** Strike a round drum. It sounds a list of pure tones, and each belongs to a number, an *eigenvalue* $\lambda$ of the Laplace operator. We list them in increasing order, $\lambda_1$, $\lambda_2$ and so on. The same numbers describe something else. Put a particle inside the disc, let it wander at random, and remove it when it touches the edge. The chance that it is still there after a time $t$ falls like $e^{-\lambda_1t}$. The next number, $\lambda_2$, tells how fast the memory of the starting point fades: the difference $\lambda_2-\lambda_1$ is the rate of forgetting.

**Particles that jump.** An ordinary wandering particle moves along a continuous path. Many processes do not: they make sudden jumps, mostly short, now and then very long. The simplest family of such processes has one parameter $s$ between $0$ and $1$, called the *order*. Near $s=1$ the motion resembles ordinary wandering. As $s$ becomes small, long jumps take over. The operator behind this motion is the *fractional Laplacian*. It has its own list of eigenvalues, $\lambda_1(s)$, $\lambda_2(s)$ and so on, and for the ball nobody knows a formula for them.

**The shapes.** The shapes of the first two modes are known. The first is one round bump. The second is split in two by a plane through the centre, positive on one side and negative on the other. That this holds for every order was a conjecture of Bañuelos and Kulczycki, proved by Fall, Feulefack, Temgoua and Weth [FFTW21]. Figure 1 shows both modes on a disc.

![The first two modes on a disc for the order $s=1/2$. Red is positive, blue is negative.](../figures/two-modes.png){width=50%}

The first mode has one sign; the second splits into two opposite halves.

# One quotient, two guesses

**The two ends.** The quotient $\lambda_2(s)/\lambda_1(s)$ does not depend on the size of the ball. At $s=1$ it is the classical quotient of the drum, which we call $\rho$. It is exactly $4$ on an interval, about $2.54$ on a disc and about $2.05$ in a ball in three dimensions. As $s$ goes to $0$, all eigenvalues go to $1$, and so does the quotient.

**Guessing the middle.** How does the quotient travel from $1$ to $\rho$? One guess is a straight line, $1+(\rho-1)s$. Another is a power, $\rho^{\,s}$. The second guess is the exact answer for a different fractional operator, obtained by raising each classical eigenvalue to the power $s$. The two operators are often confused, because they share many properties.

**The answer.** Neither guess is right, and the truth lies between them:
$$
\rho^{\,s}<\frac{\lambda_2(s)}{\lambda_1(s)}<1+(\rho-1)s
$$
for every order strictly between $0$ and $1$, and for balls in dimensions $1$ to $10$. On the disc with $s=1/2$, for example, the power gives about $1.593$ and the line gives about $1.769$. The true quotient is between $1.7205$ and $1.7224$. Figure 2 shows the picture in one, two and three dimensions.

![The quotient (solid) between the power (dash-dotted) and the straight line (dashed), in dimension $1$, $2$ and $3$. The dotted line is a cruder and older type of bound.](../figures/ratio-band.png){width=72%}

As the dimension rises, the classical ratio shrinks and the band narrows.

# Why a computer can prove it

**Infinitely many cases.** The claim covers every $s$ between $0$ and $1$, which is infinitely many cases. A computer can treat a whole short interval of values at once. It carries a lower and an upper end for each number and always rounds outward, so the true value can never slip out. This is called interval arithmetic. If the claim holds with some room to spare, a finite number of short intervals is enough.

**Trapping an eigenvalue.** How can one be sure about a number that has no formula? An old idea of Barta [Bar37] helps. Take any positive function on the ball, apply the operator to it and divide by the function. The smallest value of this quotient is a lower bound for $\lambda_1$ and the largest value is an upper bound. The better the function resembles the true first mode, the closer the bounds are. On the ball, Dyda, Kuznetsov and Kwaśnicki [DKK17] found a family of functions on which the fractional Laplacian acts by a simple exact rule, so the quotient can be computed exactly.

**The two ends again.** The hard places are $s=0$ and $s=1$. There the three curves meet, and no room is left. The paper divides the difference by its distance from the end, and shows that what remains is positive. This works only because the test functions are exact at the ends: at $s=1$ they are built from the known mode of the classical drum.

**Checks.** The program made almost six million small interval tests. It was built in two different ways with identical output, and a second program, written with other methods and higher precision, found no disagreement.

# What it means

**Forgetting faster.** On the disc, compare the jumping particle with the power guess. Relative to its rate of escape, the jumping particle forgets its starting point faster than the guess says. This holds for every order.

**The limit of very small order.** When $s$ is close to $0$, what matters is how fast the eigenvalues leave the value $1$. These speeds are the eigenvalues of an operator known as the logarithmic Laplacian [FJW22]. The result shows that the difference of its first two eigenvalues on a ball lies strictly between $\log\rho$ and $\rho-1$.

**Scope of the result.** The proof covers balls in dimensions $1$ to $10$ and all $0<s<1$; its polynomial basis is specific to balls, so no claim is made for other shapes.

# Use of AI {-}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {-}

The full statements, proofs and code are in the research paper *Certified Two-Sided Bounds for the Eigenvalue Ratio of the Fractional Laplacian on Balls* [Per26].

# References {-}

\setlength{\parskip}{0.2\baselineskip}

[Bar37] J. Barta, *Sur la vibration fondamentale d'une membrane*, C. R. Acad. Sci. Paris 204 (1937), 472-473.

[DKK17] B. Dyda, A. Kuznetsov and M. Kwaśnicki, *Eigenvalues of the fractional Laplace operator in the unit ball*, J. Lond. Math. Soc. 95 (2017), 500-518. https://doi.org/10.1112/jlms.12024

[FFTW21] M. M. Fall, P. A. Feulefack, R. Y. Temgoua and T. Weth, *Morse index versus radial symmetry for fractional Dirichlet problems*, Adv. Math. 384 (2021), 107728. https://doi.org/10.1016/j.aim.2021.107728

[FJW22] P. A. Feulefack, S. Jarohs and T. Weth, *Small order asymptotics of the Dirichlet eigenvalue problem for the fractional Laplacian*, J. Fourier Anal. Appl. 28 (2022), article 18. https://doi.org/10.1007/s00041-022-09908-8

[Per26] M. Perreault, *Certified Two-Sided Bounds for the Eigenvalue Ratio of the Fractional Laplacian on Balls*, preprint, 2026.
