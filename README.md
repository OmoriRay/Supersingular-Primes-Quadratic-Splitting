# Lower Bounds for Supersingular Primes with Prescribed Quadratic Splitting

[Standalone PDF](paper/main.pdf) | [Submission PDF](paper/tlms-submission.pdf)

Paper 6, version 5.2.0, December 31, 2026.

**Sole responsible author** omoriray

> **Companion note** ([PDF](paper/grh-uniform.pdf), [source](paper/grh-uniform.tex)).
> The revised bound is $\exp(c\log_2 x/\log_3 x)$ for A/C with
> $\log(2R)\le c' (\log_2 x)/3$ and for D with fixed Fricke data.
> The revision passed independent AI review. It has not undergone formal peer review.

The companion assumes that every real primitive Dirichlet $L$-function,
including zeta away from its pole, is zero-free in $\Re s>31/32$.
[Cureton and Thorner, Hexagon 2610.00200v2, p. 3, Theorem 1.1 and Corollary 1.2](https://hexagonmath.org/pdf/2610.00200v2#page=3)
give this input over $\mathbb Q$. We rely on the preprint statement
and have not independently verified its formalization. GRH for these
same real characters also suffices. The finite test in Section 5 of
the companion and all results of the main paper are independent of
this input.

## Results

Let $E/F$ be a geometrically non-CM elliptic curve over a number field.
For Theorems A-C, assume that $j_E$ has a real conjugate. Write $\Pi(x)$
for the number of distinct unramified rational primes $p\le x$ admitting
a degree-one place of $\mathbb Q(j_E)$ above which every place of $F$
gives good supersingular reduction. We prescribe inertia in imaginary
quadratic fields and splitting in real quadratic fields. Either list may
be empty. Subscripts on $\log$ denote iterated natural logarithms.

- **Theorem A** gives $\Pi(x)\ge\exp(c\log_2 x/(\log_3 x)^2)$ for all
  sufficiently large $x$. For fixed $E/F$ the lists and exclusions may
  vary with $x$ provided $\log(2R)\le c\log_2 x/\log_3 x$, where $R$
  is the product of distinct odd primes ramified in the prescribed
  fields or explicitly excluded.
- **Theorem B** varies two primes in the fundamental discriminant
  $-8\ell q$. For fixed data it compares the counts at
  $Y^6$ and $\exp(Y^{1+\varepsilon})$ for each sufficiently large $Y$
  and fixed $0<\varepsilon<1$.
- **Theorem C** preserves these bounds for the union of negative unit
  square classes modulo any fixed modulus. Inertia and odd valuation of
  an arbitrary norm give exactly this range. Modulo 840 the bound covers
  six classes together, including 839. A separate field hypothesis
  suffices to force 839 alone.
- **Theorem D** gives the bound of Theorem A for non-CM endpoints on
  the level-two Fricke quotient. The algebraic parameter $s_0$ must have
  at least one real conjugate in $(-128,128)$ and all real conjugates
  below $128$.
  Good supersingular reduction holds at every place above a qualifying
  degree-one place of $\mathbb Q(s_0)$, hence at every place above $p$
  for rational $s_0$. The primes are inert in $\mathbb Q(\sqrt{-2})$.
  For any fixed finite list of primes $r$ congruent to 1 or 7 modulo 8,
  one can also require splitting in $\mathbb Q(\sqrt r)$ or
  $\mathbb Q(\sqrt{2r})$, respectively.
- **Theorem E** applies to either count $N$ with fixed data, including
  the congruences of Theorem C for the first count. Put
  $B(x)=(\log x)^2/(\log_2 x)^3$ and $H(x)=\sqrt{x}/(\log x)^2$.
  Either $N(x)/B(x)\to\infty$ or $N(x)\ge\kappa H(x)$ infinitely often.
  The alternatives may overlap. For integers $s\ge s_*$ and rational
  $L_0\ge1$, every $x\ge X_{s,L_0}$ satisfies $N(x)\ge L_0 B(x)$
  or admits $2^s\le u\le(\log x)^4$ with $N(u)\ge\kappa H(u)$.
  The Landau-Page argument gives computable constants and thresholds
  for this finite alternative and bounds a subsequence witness beyond
  any given starting point. It does not decide the branch or bound
  the last crossing if the crossing set is bounded.
  For every sufficiently large $x$ the exponential bound holds for
  any fixed $0<c<\log(2)/(16e)$ for the first count and
  $0<c<\log(2)/(1280e)$ for the Fricke count.

Before amplification, Section 10 uses $d=-8aq$ with $a$ odd and squarefree and $q$ prime
for the first count, and $d=-8q$ with $q\equiv1\pmod8$ on the quotient.
For fixed $k\ge2$ the first count also satisfies
$N(x)\gg_k(\log x)^2(\log_3 x)^{k-2}/(\log_2 x)^4$ along a sequence.
When $N(u)\le(\log u)^2$ eventually, the proof uses exactly $k$
odd prime factors of the fundamental discriminant for this last bound.

An absolute height cutoff $\mathcal H(D)\le C\log x$ and one prime
per discriminant permit at most $C^2(\log x)^2$ distinct credits.
Section 10 proves sharpness up to powers of $\log_2 x$ under these
two restrictions by varying the rational invariant. For fixed data
the proof realizes this exponent with norm hits in the sparse case
above. The ceiling applies only to this method of certification.

The main paper's proofs are unconditional. Appendix A derives the moving-arc estimate
over $\mathbb Q(\sqrt 2)$. For both counts with fixed data Section 9 gives
a finite test for a possible obstruction to replacing $(\log_3 x)^2$
by $\log_3 x$ in the bound for all sufficiently large $x$.

## Methodology and AI assistance

omoriray directed the project and is solely responsible for the paper.
As detailed in Section 1.1, OpenAI Codex assisted with mathematical
arguments, internal review, reference checks, writing, revision and
computational verification. The scripts test finite examples, including
the two-prime discriminant at $p=919$ and the two degree-one places
at $p=47$ for $s_0=100\sqrt 2/3$. The v4 checks also cover variable
Fricke fields, hits at $103$ and $383$, shared prime factors, exact
height thresholds, sieve identities and negative controls. The v5 checks cover shared-factor allocations,
angular selection, sieve identities, prime moments and dyadic cutoffs.
These checks supply no asymptotic estimates.

## Reproduce

Use Tectonic 0.17.0, Node.js 20 or later and Python 3.11 or later with
assertions enabled. Tectonic needs its TeX bundle on first use. No npm or
pip packages are required. From the repository root run

```sh
node .github/check.mjs
```

The check compiles both main editions and the companion with Tectonic, inspects diagnostics, converts
the PDF streams to ASCII, checks the file tree, compares editions and runs
all seven Python programs. It checks the companion's date, citation and
PDF metadata. The new exact arithmetic certificate reads the companion
source and tests the contour, sampling, support and collision margins
with in-memory mutations. It does not verify the analytic input or the
asymptotic arguments. Use `--only-cached` for offline builds and
`--compare-head` after committing the PDFs to compare rebuilt drawing
commands for all three PDFs with the committed versions.

The individual commands are

```sh
tectonic -X compile --keep-logs paper/main.tex
tectonic -X compile --keep-logs paper/tlms-submission.tex
tectonic -X compile --keep-logs paper/grh-uniform.tex
node scripts/ascii-pdf.mjs
python3 -E -B scripts/verify_paper6_extensions.py
python3 -E -B scripts/audit_paper6_round1.py
python3 -E -B scripts/verify_paper6_qcurve.py
python3 -E -B scripts/audit_qcurve_lemma20.py
python3 -E -B scripts/verify_v4.py
python3 -E -B scripts/verify_v5_dichotomy_effective.py
python3 -E -B scripts/verify_v52_margins.py
```

On Windows use `python` in place of `python3`. The check sets
FONTCONFIG_FILE on Windows to the absolute path of
`.github/fonts.conf`. For manual builds set it in PowerShell first.

```powershell
$env:FONTCONFIG_FILE = (Resolve-Path .github/fonts.conf).Path
```

## Citation and license

Use [CITATION.cff](CITATION.cff) for the preprint citation.
The repository is distributed under the [MIT license](LICENSE).
