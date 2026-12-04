# Finite Harmonic Products, Composite Exclusion, and Powers-of-Two Prime-Count Encodings

**Author: shaimaa said soltan**

This repository contains the original *On Harmonic Series* manuscript and a companion paper developing its finite-product constructions with explicit indices, proofs, worked examples, and reproducible Python code.

## Papers

| Document | Description |
|---|---|
| [Companion paper](harmonic_products_composite_exclusion.pdf) | Finite reciprocal products, composite exclusion, powers-of-two encodings, twin-prime candidates, complex powers, and the Euler-product connection |
| [Original: On Harmonic Series](On%20Harmonic%20Series.pdf) | The author's original manuscript, preserved unchanged, with the motivating formulas and GeoGebra examples |
| [Companion LaTeX source](harmonic_products_composite_exclusion.tex) | Editable source, including the implementation as an appendix |

The companion paper reproduces the two GeoGebra screenshots and the author-supplied image of the termwise prime/composite parameters. It derives source Sections 2.1.6–2.1.7 and explains the finite endpoint conventions. Read the companion for the explicit definitions and corrected indexing; the original retains its historical notation.

## Construction and parity conventions

At cutoff N = 2M, the odd denominators are 3, 5, ..., 2M-1. P_M counts odd primes; C_M counts distinct odd composites below that cutoff.

| Denominator group | Examples | Treatment |
|---|---|---|
| Even integers | 2, 4, 6, 8, ... | Even product E_M, including the prime 2 and all even composites |
| Odd primes | 3, 5, 7, 11, ... | Prime product and count P_M |
| Odd composites | 9, 15, 21, 25, ... | Composite product and count C_M |

The composite count requires both compositeness and oddness (c = 1 modulo 2). The integer 1 is neither prime nor composite. Odd1 and Odd2 normalize the same odd denominators rather than disjoint integer classes.

The linear threshold sum generates products:

```math
f(T,n)=T(n-2),\qquad f(d,b+2)=db.
```

Its distinct nontrivial odd outputs enumerate the odd composites. Counting the remaining values gives

```math
P_M+C_M=M-1,\qquad B_M=2^{M-1-C_M}=2^{P_M}.
```

Each normalized odd factor contributes exactly two:

```math
\frac{2a+1}{a}\left(1-\frac1{2a+1}\right)=2,
\qquad a=1,\ldots,M-1.
```

At cutoff 26, eight odd primes and four odd composites give the normalized product 4096. The alternate Odd1 normalization gives 4096/13, matching the source screenshots.

## Prime and twin-prime encodings

For M >= 2, the ratio B_M/B_(M-1) is 2 if 2M-1 is prime and 1 if it is composite. Consequently,

```math
(2M-1,2M+1)\text{ are both prime}
\iff\frac{B_{M+1}}{B_{M-1}}=4.
```

These identities encode classification **after composite exclusion**. They do not eliminate that computational step, provide an independent shortcut to primality, or prove that infinitely many twin primes exist.

## Harmonic terms and Euler products

The paper develops the termwise P,C counts, the extraction of 1/2 and sin(45 degrees), and a reindexing from -1 with denominator j+2. The finite partial sums are unchanged; the harmonic series remains divergent.

Section 8 compares multiplication of all-integer factors with reciprocal prime factors. Let A_N(s) be the product of 1-m^(-s) over integers 2 <= m <= N, and K_N(s) the product over **both even and odd composites** in that range. Then

```math
\mathcal E_N(s)=\prod_{\substack{p\le N\\p\text{ prime}}}(1-p^{-s})^{-1}
=\frac{K_N(s)}{A_N(s)}.
```

The finite cancellation identity is proved in the paper. The infinite Euler product converges to zeta(s) for Re(s) > 1; the finite prime products at s = 1 diverge as the cutoff grows. Standard identities are cited to [NIST DLMF Section 25.2](https://dlmf.nist.gov/25.2).

Section 8.4 also combines the reciprocal-product identity with U_M = binomial(2M,M)/2^M and D_M = M U_M. It gives the closed forms

```math
Q_{\mathrm p}(M)=\frac{2^{2M-1}}{M\binom{2M}{M}Q_{\mathrm c}(M)},
\qquad
\mathcal E_{2M}(1)=\frac{M\binom{2M}{M}}{2^{2M-2}}Q_{\mathrm c}(M).
```

Thus the odd-prime product and finite Euler product follow once the odd-composite product is supplied. The D_M and U_M equations are dependent, so they do not separately determine the prime and composite counts.

## Background: the sum and logarithmic wrapping

The related repository [Logarithmic_Wrapping](https://github.com/shaimaasultan/Logarithmic_Wrapping) provides the detailed background for the sum f(T,n), the complex phase, and the principal-power wrapping map used in this paper. Start with its [README](https://github.com/shaimaasultan/Logarithmic_Wrapping#readme), or read [Reciprocal Maps from Complex Powers and Logarithmic Wrapping](https://github.com/shaimaasultan/Logarithmic_Wrapping/blob/main/reciprocal_wrapping_shaimaa_said_soltan.pdf) for the proofs and branch conventions.

In that construction,

```math
Z(S)=e^{-i\ln S},\qquad F(S)=Z(S)^{-i},
```

with complex powers evaluated using the selected principal logarithm. At the wrap thresholds S_m = exp((2m+1)pi), the phase Z(S_m) equals -1. The fixed-coefficient polynomial sum then reduces to

```math
H(T,n;z)=(-z)^n-1+T\sum_{a=2}^{n-1}(-z)^a,
\qquad H(T,n;-1)=f(T,n)=T(n-2),\quad n\ge2.
```

Setting n = b+2 gives f(d,b+2) = db, the multiplication rows used here to generate composites. The wrapping phase supplies the value z = -1; composite exclusion comes from the nontrivial integer products, not from the repeated phase alone.

**Reading guide:** the wrapping paper develops complex powers, angle reduction, branch choices, and the origin of the sum. This repository develops the harmonic-product normalization, distinct-composite counting, powers-of-two encodings, and the Euler-product comparison. Section 9 of the companion paper connects the two constructions.

## Code and verification

Python 3.10 or later; standard library only.

```sh
python harmonic_bridge.py --cutoff 26 --center 12
python verify_harmonic_bridge.py
```

The example reports eight odd primes, four distinct odd composites, B_M = 256, normalized product 4096, and a twin-center ratio of 4 for endpoints (11, 13).

| File | Purpose |
|---|---|
| [harmonic_bridge.py](harmonic_bridge.py) | Forward composite enumeration, exact products, termwise parameters, and twin-center calculations |
| [verify_harmonic_bridge.py](verify_harmonic_bridge.py) | Independent sieve comparisons and identity checks |
| [verification_results.json](verification_results.json) | Recorded results of **11,605 passing checks** |
| [figures/](figures/) | Three images required to compile the paper |

Checks cover partition comparisons through cutoff 2,000, twin centers through 2,000, exact products at 100 even cutoffs, termwise denominators through 200, 100 reindexed harmonic partial sums, and finite Euler products at exponents 1, 2, and 3. Classification and rational-product checks use exact arithmetic; numerical complex-power checks use a tolerance.

Build the companion paper from this directory with a LaTeX distribution providing the packages listed in its source:

```sh
pdflatex -interaction=nonstopmode -halt-on-error harmonic_products_composite_exclusion.tex
pdflatex -interaction=nonstopmode -halt-on-error harmonic_products_composite_exclusion.tex
```

## Author and AI contribution

**shaimaa said soltan** supplied the original manuscript, motivating constructions, numerical examples, and mathematical questions.

The companion paper was **written and reviewed by GPT (OpenAI), at the author's request**. GPT drafted the exposition, made the finite endpoints explicit, checked the derivations, wrote and ran the implementation and verification, and inspected the rendered document. The full contribution statement is included in the companion paper and applies to that paper and its implementation. AI-assisted checking is not external peer review or journal acceptance.
