# The last crossing of the prime and zerofree counting functions

**Raditya Muhyidin Wijaya**  
Independent Researcher | [ORCID 0009-0000-7625-6596](https://orcid.org/0009-0000-7625-6596)  
Preprint v1.0 · 30 December 2026

[Read the paper (PDF)](manuscript.pdf) | [TeX source](manuscript.tex) | [Verification record & SHA-256 checksums](verification_log.txt)

## Result

Let `Z_b(N)` count the positive integers through `N` with no zero digit in base `b`, and let `A(b)` be the greatest integer for which `pi(N) <= Z_b(N)`. For every integer base `b >= 2`, we prove unconditionally (without the Riemann Hypothesis):

```text
A(b) = k b^m + j,    m > 1,    1 <= k < b,    0 <= j < b^(m-1).
```

In particular, the second base-`b` digit from the left is zero, and since `b^(m-1) <= (b^m - 1)/(b - 1) = (b^(m+1) - 1)/(b - 1) - b^m`, this resolves Hieronymus Fischer's 2019 representation conjecture in [OEIS A324155](https://oeis.org/A324155) (and yields Corollary 6.4: `A(b) = p_{B_k + 1} - 1`).

## Verification Coverage

| Bases | Method | Artifact |
| --- | --- | --- |
| `2` and `3` | Direct counts through `8191` and `6560`, then chord/power propagation | `verify_analytic_and_small_bases.py` |
| `4` through `20` | Seventeen explicit leading blocks + concavity & chord domination | `verify_analytic_and_small_bases.py` |
| `21` through `17,999,999` | Four strictly positive outward-rounded 128-bit MPFR interval margins across all `17,999,979` bases (`0` failures) | `verify_finite_bases_mpfr.cpp`, `mpfr_exhaustive.log` |
| `18,000,000` and above | Unconditional analytic proof (digit complementation, Fiori–Kadiri–Swidinsky 2023 & Chourasiya–Simonič 2025 zero-density bounds, Mossinghoff–Trudgian–Yang 2024, Cully-Hugill–Johnston 2023, Dusart, Yamada) | `manuscript.pdf`, `verify_analytic_and_small_bases.py` |

## Reproduce the Computation

### 1. Analytic Inequalities, Small Bases (`2..20`), and Sensitive Witnesses
Requires Python 3.8+ (standard library only, assertions enabled):

```sh
python3 verify_analytic_and_small_bases.py
```

Expected exit code `0` and final `PASS` line, matching [`audit_replay.log`](audit_replay.log).

### 2. Exhaustive Finite Interval (`21 <= b < 18,000,000`)
Requires a C++20 compiler with GNU MPFR and GMP on a 64-bit `unsigned long` platform (e.g., 64-bit Linux):

```sh
c++ -O3 -std=c++20 verify_finite_bases_mpfr.cpp -o verify_finite -lmpfr -lgmp
./verify_finite 21 18000000
```

Expected output (`mpfr_exhaustive.log`, GNU MPFR 4.2.2, 128-bit precision): `good=17999979 failures=0 adjusted=2 max_k=28`, least reported lower endpoint `~1.71387686534e-15` at `(b, m, k) = (14284541, 319758014, 23)`.

## Build the Paper

```sh
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
pdflatex -interaction=nonstopmode -halt-on-error manuscript.tex
```

(Or `tectonic --keep-logs manuscript.tex`.)

## Disclosure & License

Codex and Antigravity assisted with mathematical development, checking, programming, and manuscript preparation. All finite claims are verified via exact rational arithmetic in Python and outward-rounded 128-bit MPFR interval arithmetic in C++ (no Lean 4 formalization). The author accepts full responsibility for the mathematical content and accompanying materials. Licensed under the Apache License 2.0 ([LICENSE](LICENSE)).
