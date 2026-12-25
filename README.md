# Certified Two-Sided Bounds for the Eigenvalue Ratio of the Fractional Laplacian on Balls

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-25.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25641773.svg)](https://doi.org/10.5281/zenodo.25641773)

A computer-assisted proof that for balls in dimensions `1` to `10` and every order `s` in `(0, 1)`, the eigenvalue ratio `lambda_2(s) / lambda_1(s)` of the restricted fractional Laplacian lies strictly between the geometric interpolation `rho_d^s` and the linear interpolation `1 + (rho_d - 1) s`, where `rho_d` is the classical Dirichlet eigenvalue ratio.

## Main results

- **Continuous-order ratio band (Theorem 1):** For `1 <= d <= 10` and every `0 < s < 1`, on every ball in `R^d`, `rho_d^s < lambda_2(s) / lambda_1(s) < 1 + (rho_d - 1) s < 1 + 4 s / d`.
- **Logarithmic Laplacian gap (Corollary 2):** For `1 <= d <= 10` and every ball `B` in `R^d`, the first two Dirichlet eigenvalues of the logarithmic Laplacian satisfy `log(rho_d) < lambda_2^L(B) - lambda_1^L(B) < rho_d - 1 < 4 / d`.
- **Interval certificate (Proposition 8):** Zero-libm IEEE binary64 outward-rounded C99 interval arithmetic verifies all endpoint-desingularized inequalities across `5,792,007` cell evaluations, together with `150` certified ratio enclosures of relative width below `1.35e-3`.

## Contents

- `frac-lap-ball-eigenvalues.pdf` and `paper.md`: the research manuscript.
- `intro/`: a plain-language companion introduction (`intro.pdf`, `intro.md`).
- `figures/`: the manuscript and intro figures and `make_figures.py`.
- `code/`: strict binary64 C99 interval certifier (`certify.c`, `trials.h`), `make_trials.py`, `crosscheck.py`, `run_certifier.sh`, `verify_c99.sh`, `replay_check.sh`, recorded outputs (`expected_output.txt`, `expected_crosscheck.txt`, `c99_audit.txt`), and `SHA256SUMS`.
- `results/`: residual-risk audit receipt (`residual_risk_audit_2026-12-25.txt`).
- `PROVENANCE.md`: timeline and authorship record.

## Verification

On x86-64 Linux with `gcc`, `objdump`, and Python 3 (with `mpmath`):

```bash
bash code/replay_check.sh
```

`code/replay_check.sh` verifies `code/SHA256SUMS`, compiles `code/certify.c` at both `-O2` and `-O0` with `-std=c99 -O2/-O0 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin`, audits both binaries for zero FMA, zero hardware square root, zero x87, and zero `libm`, confirms byte-identical `-O0` and `-O2` output matching `code/expected_output.txt`, and runs `code/crosscheck.py` (about two and a half minutes on two cores).

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
