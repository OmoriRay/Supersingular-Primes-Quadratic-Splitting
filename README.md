# Lower Bounds for Supersingular Primes with Prescribed Quadratic Splitting

[Standalone PDF](paper/main.pdf) | [Submission PDF](paper/tlms-submission.pdf)

Paper 6, version 2.0.0, December 27, 2026.

**Sole responsible author** omoriray

## Results

Let E be a geometrically non-CM elliptic curve over a number field. Assume
its j-invariant has a real conjugate. We count rational primes admitting a
degree-one place of Q(j) above which every place of the base field gives
good supersingular reduction. We impose simultaneous inertia in a nonempty
finite family of imaginary quadratic fields and splitting in any finite
family of real quadratic fields.

- Theorem A gives at least exp(c log_2 x / (log_3 x)^2) primes up to x
  for all sufficiently large x. Subscripts denote iterated logarithms.
- Theorem B removes a factor of log_3 x under quadratic Dirichlet GRH
  and gives two unconditional dichotomies. In the sharper one, for each
  0 < eps < 1 the count is at least exp(c_eps log x / (log_2 x)^2)
  for all large x or at least (log x)^(1-eps) for arbitrarily large x.
- Theorem C preserves these bounds for the union of negative unit square
  classes modulo any fixed modulus. Modulo 840 there are six such classes
  including 839. Exactness concerns arbitrary norms and inertia alone.
  No separate bound is asserted for each of the six classes.

- Theorem D treats non-CM degree-two Q-curves with rational Fricke
  parameter in (-128,128). It gives the same all-x rates for primes
  inert in Q(sqrt(-2)) with good supersingular reduction at every
  place above them. For any fixed finite list of primes r congruent
  to 1 or 7 modulo 8 it imposes splitting in Q(sqrt(r)) or Q(sqrt(2r)),
  respectively. There is no degree-one requirement. The proof uses
  Hecke zero-density and zero-free estimates. The conditional improvement
  includes quadratic twists modulo 8 in its GRH assumption.

The multiplicity estimate now charges at most a factor of two per
distinct odd prime in the variable part of the conductor.
The proofs are independent of Paper 5. As described in Section 1.1,
OpenAI Codex assisted with English exposition, internal review of proofs
and references, revisions and computational verification. The finite
computations illustrate specific steps of the proofs.

## Reproduce

Use Tectonic 0.17.0, Node.js 20 or later and Python 3.11 or later with
assertions enabled. Tectonic needs its TeX bundle on first use. No npm or
pip packages are required. From the repository root run

```sh
node .github/check.mjs
```

The check compiles both sources with Tectonic, inspects diagnostics, converts
the PDF streams to ASCII, checks the file tree, compares editions and runs
all four programs. Use `--compare-head` after committing the PDFs to compare
rebuilt drawing commands with the committed versions.

The individual commands are

```sh
tectonic -X compile --keep-logs paper/main.tex
tectonic -X compile --keep-logs paper/tlms-submission.tex
node scripts/ascii-pdf.mjs
python3 -E -B scripts/verify_paper6_extensions.py
python3 -E -B scripts/audit_paper6_round1.py
python3 -E -B scripts/verify_paper6_qcurve.py
python3 -E -B scripts/audit_qcurve_lemma20.py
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
