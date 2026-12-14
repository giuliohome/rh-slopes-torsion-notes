# Slopes, torsion and secret sharing

**Reading notes on the sketch of OpenAI's manuscript on the extended Riemann hypothesis.**

On 12 December 2026 OpenAI released a manuscript, with a Lean formalization, claiming a proof of the
Riemann hypothesis for all Dedekind zeta functions. Its introduction explains the idea on a toy model:
a Stepanov–Bombieri argument transplanted from curves over finite fields to the integers.

These notes rewrite that introductory sketch in a language many people already know:
**maps between lattices, their torsion, and slopes**. The rewrite is exact at the level of the
examples in the introduction, and every numerical claim below is reproduced by a short script.

## What this is, and what it is not

- **It is** a reader's guide to the *sketch* (the introduction and outline), with a dictionary,
  three exact rewrites, and a few small observations.
- **It is not** a proof of anything about the Riemann hypothesis, and it does not shorten the manuscript.
- **It does not** assess whether the manuscript is correct. The manuscripts have had no traditional
  peer review. Everything quoted from them is "as stated there".
- **It stops** where the real difficulty starts: obtaining multiplicity `m` at the counted primes
  without losing injectivity. That is the content of the tensor construction, not translated here.
- Statements are labelled **exact** (checked by a script), **from the manuscripts** (not re-verified),
  **reading** (an interpretation), or **open**.

## Background in four sentences

The manuscript counts primes with weights, the way Stepanov counts rational points on a curve:
an auxiliary object must vanish to high order at many primes, yet stay nonzero and small.
"Vanishing at `p`" is divisibility by `p`, obtained from Fermat's congruence.
"Staying nonzero" becomes an increase in rank, measured at a fixed auxiliary prime `q`.
Independent checks of the Lean files were run by Andrew Sutherland and all pass; his page notes that
whether the formal statements say what the papers claim is a separate question.

## The dictionary

| In the manuscript's sketch | In these notes | Status |
| --- | --- | --- |
| Auxiliary integer (a determinant) | Volume of an evaluation map between lattices | exact on the examples |
| "Nonzero", increase in rank | Injectivity; torsion at the auxiliary prime `q` | exact on the examples |
| Multiplicity at a prime `p`, from Frobenius | Torsion of the cokernel at `p` | exact, multiplicity 1 |
| Terms dropped in the sketch | Torsion at `q`, torsion at other primes, height of the image | exact identity |
| Profile (piecewise linear function of a "momentum") | A divisor: where a value is available | reading |
| Sums known on the minimum of profiles, products on their infimal convolution | Access rules of a secret-sharing scheme with multiplication | rules from the manuscript, reading ours |
| Price of a code tensor as an average over cuts | Alphabet minus codewords minus dual codewords, cut by cut | manuscript theorem plus code duality |
| Two "pages" glued where a permutation is known | Sheets of a branched cover; the permutation acts as monodromy | checked against the text |
| The "angular clock" | A factorization by slopes | reading |

## The identity behind everything

For an injective integer matrix $\varphi:\mathbb Z^r\to\mathbb Z^n$,

$$\operatorname{vol}(\varphi)=\operatorname{tors}(\varphi)\cdot\operatorname{ht}(\varphi),$$

where $\operatorname{vol}^2=\det(\varphi^{\mathsf T}\varphi)$, $\operatorname{tors}$ is the order of the torsion of the
cokernel, and $\operatorname{ht}\ge 1$ is the covolume of the saturated image. Taking logarithms and splitting the
torsion by primes,

$$\log\operatorname{vol}(\varphi)=\sum_p t_p\log p+\log\operatorname{ht}(\varphi).$$

This is classical (Cauchy–Binet, Smith normal form) and is the lattice form of the slope inequalities
of Arakelov geometry. **Exact**: `scripts/01_lattice_identity.py`.

## Rewrite 1: Vandermonde and Mertens as a slope inequality

Take $M+1$ distinct integers in $[0,H]$ and put $d=\binom{M+1}{2}$.

- **Source**: integer polynomials of degree at most $M$ (rank $M+1$, slope 0).
- **Target**: $\mathbb Z^{M+1}$, the values at the points (slope 0).
- **Map**: evaluation. It is injective because the points are distinct, and its image has finite
  index, so the height is 1.

1. **Finite places (Frobenius).** At each prime $p$ the source has the local basis
   $b_j=t^{\,j\bmod p}\,(t^p-t)^{\lfloor j/p\rfloor}$, whose values are divisible by $p^{\lfloor j/p\rfloor}$.
   Hence $t_p\ge\sum_{j\le M}\lfloor j/p\rfloor$.
2. **Infinite place (filtration by points).** Polynomials vanishing at the first $i$ points give
   rank-one pieces of size at most $H^i$. Hence $\log\operatorname{vol}\le d\log H$.
3. **Conclusion.**

$$\sum_{p\le M}\Big(\sum_{j=1}^{M}\lfloor j/p\rfloor\Big)\log p\ \le\ d\log H .$$

On the points $0,1,\dots,M$, after dividing by $d$, this is the Mertens-type bound of the introduction.

| $M$ | prime side | $\log\operatorname{vol}/d$ | $\log M$ |
| --- | --- | --- | --- |
| 20 | 1.41 | 1.71 | 3.00 |
| 100 | 2.64 | 3.16 | 4.61 |
| 500 | 4.08 | 4.73 | 6.21 |
| 2000 | 5.40 | 6.11 | 7.60 |

Nothing has to be constructed or shown nonzero: the determinant appears only as the volume of the map.
**Exact**: `scripts/02_vandermonde_slopes.py`. This is the same proof, reorganized.

## Rewrite 2: the rank jump and the extra digit are torsion at `q`

For the $q$ points $y=q^m v$, $0\le v<q$, and polynomials of degree less than $q$, the invariant
factors of the evaluation map at $q$ are exactly

$$1,\ q^{m},\ q^{2m},\ \dots,\ q^{(q-1)m}.$$

- **Two ranks.** Modulo $q$ the rank is 1; over $\mathbb Z$ it is $q$. These are the "identical rows on
  residues" and the "independent rows on integers" of the sketch.
- **The budget.** Almost all the volume is torsion at $q$; nothing is left for the primes one wants to count.
- **The digit power.** Replace the points by $z=(qb)^m$. When $m$ is a power of $q$, $b^m\equiv b \pmod q$,
  the digit is preserved and the torsion at $q$ does not move, while at every other prime the signal
  has become an $m$-th power.

| $q$ | $m$ | $m$ a power of $q$ | torsion at $q$ | without the power |
| --- | --- | --- | --- | --- |
| 3 | 3 | yes | $q^{9}$ | $q^{9}$ |
| 3 | 9 | yes | $q^{27}$ | $q^{27}$ |
| 5 | 5 | yes | $q^{50}$ | $q^{50}$ |
| 3 | 2 | no | $q^{7}$ | $q^{6}$ |
| 5 | 2 | no | $q^{22}$ | $q^{20}$ |

- **Fixing residues.** With rows $(v,b)$ and $c=v-b \bmod q$: knowing $c$ alone, adjoining $y$ still
  multiplies the rank by $q$; knowing $c$ and $b$, it adds nothing.

So the two uses of Frobenius in the sketch become two statements about torsion: at the primes $p$
it *creates* torsion, at $q$ it *leaves it in place*. **Exact**: `scripts/03_rank_jump.py`.

## Rewrite 3: the final budget, with the dropped terms named

Combine three lines.

1. **Identity.** $\log\operatorname{vol}=T_{\text{counted}}+t_q\log q+T_{\text{other}}+\log\operatorname{ht}$, all terms nonnegative.
2. **Cap.** Values have $m+A$ digits in base $q$, so $\log\operatorname{vol}\le d\,(m+A)\log q$.
3. **Floor.** With multiplicity $m$ and a prime excess $\varepsilon$, $T_{\text{counted}}\ge d\,m(\log q+\varepsilon)$.

The main terms $m\log q$ cancel:

$$m\,\varepsilon+\frac{t_q\log q+T_{\text{other}}+\log\operatorname{ht}}{d}\ \le\ A\log q .$$

This is the inequality $\varepsilon\le A\log q/m$ of the sketch, with the three discarded terms on the left.
In the manuscript $m\varepsilon=m^{\xi}$ and $A=\lfloor\sqrt{\log m}\rfloor$, so for large $m$ no injective map
can satisfy the three lines. The proof then consists in exhibiting one: this is its lower-bound half.

| $q,m,A$ | $\log\operatorname{vol}/d$ | share at $q$ | other primes | cap |
| --- | --- | --- | --- | --- |
| 3, 2, 1 | 1.934 | 0.423 | 1.512 | 3.296 |
| 5, 2, 1 | 3.370 | 0.363 | 3.007 | 4.828 |
| 7, 1, 1 | 2.480 | 0.243 | 2.236 | 3.892 |

The share at $q$ is close to $\log q/(q-1)$, which is why a large $q$ is fixed. The contradiction is
purely asymptotic: with $q\approx 1000$ and $\xi=10^{-3}$ it needs an $m$ of about 2,700 decimal digits.
**Exact** (with multiplicity 1 in the examples): `scripts/04_budget.py`.

## A Riemann–Roch-shaped identity, cut by cut

Part II of the manuscript is, in its own words, a calculus of *shares*: a value is split into summands
held on polytopes, and "knowledge rules" say that a sum is known on the minimum of two profiles and a
product on their infimal convolution. For convex profiles the infimal convolution is the support
function of the intersection: a product can be formed only where both factors are present.
**Reading**: this is the access structure of a secret-sharing scheme with multiplication, and the
lower bound of the proof has to certify multiplicity at every prime *without revealing* the new digits.

For abelian codes the companion manuscript on arithmetic tensor geometry states that the price of a
code tensor is the average, over hyperplane cuts, of the logarithm of the number of states at the cut.
For a code $C\le A=\prod_j A_j$ and the set $S$ of coordinates on one side of a cut,

$$r_C(S)=\frac{|\pi_S C|\,|\pi_{S^c}C|}{|C|}=\frac{|A_S|}{|C_S|\cdot|(C^\perp)_S|},$$

where $C_S$ are the codewords supported in $S$ and $(C^\perp)_S$ the dual codewords supported in $S$.
In logarithms: **states = alphabet − codewords on that side − dual codewords on that side**.
This has the shape "dimension = degree − special terms", and the dual term is exactly what the parties
on that side can reconstruct by themselves. The second equality is standard code duality.
**Exact**: `scripts/05_code_cuts.py` (4,160 code–cut pairs).

## Pages, discrete curvature, and a label across three pages

**From the manuscript.** The lower bound rests on a reflection: two copies of the plane ("pages") are
glued where a permutation label is known. Above the glued interval each page is flat and the two
upper halves together form a flat strip, one of them reflected. For sets in that strip, sharing a
label between $A$ on page one and $B$ on page two costs the planar width of $A\cup B'$, with $B'$ the
mirror image of $B$.

**Reading.** At least three half-planes meet along the glued interval, so the total angle there
is at least $3\pi$: an angular excess, that is, negative curvature concentrated on a line.
The permutation plays the role of monodromy and the pages are the sheets.

**A two-sided bound (the lower bound from the manuscripts, the upper bound derived here).**
Take the *book model*: three Euclidean half-planes glued along a line, any two forming a flat plane.
Place three sites, one per page, at distances $a_1,a_2,a_3$ from the same point of the binding, and write

$$\pi(a)=\Big(\frac1{a_1}+\frac1{a_2}+\frac1{a_3}\Big)^{-1}.$$

Then the price $D$ of a label shared by the three sites satisfies

$$\sum_i a_i-\pi(a)\ \le\ D\ \le\ \min_{\delta\ge 0}\Big(\sum_i\sqrt{a_i^2+\delta^2}-\delta\Big)\ \le\ \sum_i a_i-\tfrac12\,\pi(a).$$

- **Lower bound.** The "tripod principle" stated in the manuscript on the matrix multiplication
  exponent, for any three sites at pairwise distances $a_i+a_j$ (there over an algebraically closed field).
- **Upper bound.** Add two auxiliary points $E$ on the binding at distance $\delta$ on either side.
  Monotonicity, submodularity on intersecting sets and the flat half-perimeter law (three rules the
  manuscripts state for widths) give $D\le\sum_i W(\{x_i\}\cup E)-2W(E)=\sum_i\sqrt{a_i^2+\delta^2}-\delta$.
  The last inequality uses $\sqrt{a^2+\delta^2}\le a+\delta^2/2a$ at $\delta=\pi(a)$.

| arms | lower | upper | cut count $\sum a_i$ |
| --- | --- | --- | --- |
| (1, 1, 1) | 2.667 | 2.828 $=2\sqrt2$ | 3 |
| (1, 1, 2) | 3.600 | 3.793 | 4 |
| (1, 2, 3) | 5.455 | 5.714 | 6 |
| (1, 1, 10) | 11.524 | 11.748 | 12 |

So across three pages the price is strictly below the naive count of cuts, and both bounds involve
the same quantity: the three arms combined like resistors in parallel.

**Where torsion appears.** The lower bound has the closed form

$$\sum_i a_i-\pi(a)=\frac{(a_1+a_2)(a_1+a_3)(a_2+a_3)}{a_1a_2+a_1a_3+a_2a_3},$$

the product of the three pairwise distances divided by the number of spanning trees of the graph made
of three paths of lengths $a_i$ joined at both ends. By Kirchhoff's theorem that number is the order of
the critical group (the torsion group) of the graph. **Exact** (identity, spanning-tree count, bounds
in the book model): `scripts/06_three_pages.py`.

## Status of each claim

| Claim | Kind | How it was checked |
| --- | --- | --- |
| volume = torsion × height | classical identity | 400 random integer matrices |
| Vandermonde rewrite, three steps | rewrite of the sketch | 400 random point sets; $p=2,3,5,7$ |
| Invariant factors at $q$; digit power; fixed residues | rewrite of the sketch | $q=3,5,7$ and several $m$ |
| Budget with the dropped terms | rewrite of the sketch | three numerical examples |
| Cut-by-cut identity for codes | standard duality | 4,160 code–cut pairs |
| Price of a code = average over cuts | from the manuscripts | not re-verified here |
| Tripod lower bound | from the manuscripts | not re-verified here |
| Upper bound across three pages | derived here, conditional | minimisation; book model assumed |
| Closed form and spanning-tree count | exact identity | 2,000 rational triples; 5 graphs |
| Secret sharing, Riemann–Roch, curvature | reading | consistency with the text only |

## Open questions

1. **A degree for tensors.** Slopes are defined for lattices. Is there an "Arakelov degree" for tensors
   whose slope inequality is the manuscript's adelic comparison, with a height term making it an identity?
2. **Positivity instead of construction.** In the slope method a positivity theorem replaces the
   auxiliary function. Is there one that replaces the explicit construction of the lower bound?
3. **The constant at the binding.** Is the price across three pages $\sum a_i-\kappa\,\pi(a)$ with a
   fixed $\kappa\in[\tfrac12,1]$? The manuscripts use the extreme case $\kappa=1$ on a tripod.
4. **A Kirchhoff law for prices.** Is the price on a branched space a ratio of spanning-tree
   polynomials? A first guess ("valence minus two, times the parallel combination") fails on four
   equal unit branches, where the manuscripts give at most 3 to first order and the guess gives 3.5.

## What was read

The introduction, the outline, the statements and some proofs of the ERH manuscript (LaTeX source);
the introduction and the curvature chapter of the manuscript on Euclidean tensor geometry; parts of
the manuscripts on arithmetic tensor geometry and on the matrix multiplication exponent.
The Lean formalization was not read. The earlier announcement by Alpöge is not discussed.

## Reproducing the checks

Python 3.8 or later, no dependencies.

```
python scripts/run_all.py
```

Each script prints `PASS` lines and exits with an error if a check fails.

## Sources

- OpenAI, *The extended Riemann hypothesis for Dedekind zeta functions* (family 384),
  [paper](https://github.com/openai/math/blob/main/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/paper.pdf),
  [LaTeX source](https://github.com/openai/math/blob/main/preprints/The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026/build/main.tex).
- OpenAI, [*Arithmetic tensor geometry*](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf).
- OpenAI, [*Euclidean geometry in the asymptotic spectrum of tensors*](https://github.com/openai/math/blob/main/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf).
- OpenAI, [*The matrix multiplication exponent is nine fourths*](https://github.com/openai/math/blob/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/paper.pdf).
- OpenAI, [release history of the collection](https://github.com/openai/math/blob/main/history.md).
- A. Sutherland, [*The extended Riemann hypothesis: verification status*](https://math.mit.edu/~drew/erh).
- I. Cascudo, R. Cramer, C. Xing, [*Torsion limits and Riemann–Roch systems for function fields and applications*](https://arxiv.org/abs/1207.2936)
  (arithmetic secret sharing; only the abstract was consulted).
- The slope method of J.-B. Bost and the trellis theory of G. D. Forney and M. D. Trott are cited from memory.

## Authorship and license

Notes by the repository owner, written with the assistance of Claude (an AI model by Anthropic).
The numerical checks are reproducible with the scripts in this repository.
Code is released under the MIT license; the text of these notes under CC BY 4.0.
Corrections are welcome: please open an issue.
