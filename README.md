# The price of a hidden permutation is a detour

**Notes on the "reflection" step of OpenAI's manuscript on the extended Riemann hypothesis,
read with standard representation theory and the recent literature on the asymptotic spectrum of tensors.**

On 12 December 2026 OpenAI released a manuscript, with a Lean formalization, claiming a proof of the
Riemann hypothesis for all Dedekind zeta functions. Half of that proof is a lower bound whose engine is
a "reflection by a controlled permutation": revealing a permuted copy of a word costs as much as if the
copy sat at a mirror image.

The main point of these notes: **in its simplest configuration that gain is a detour.** A wire from the
data to the output is forced through the site that holds the permutation. In characteristic zero this
follows in a few lines from Schur–Weyl duality, for every spectral point. In characteristic 2, for a
binary alphabet, it follows from a 2026 theorem of Alman, Li and Pratt together with a count of tilting
modules. Every numerical claim is reproduced by a short script.

> **Developed further.** The main observation is extended to every alphabet and every characteristic,
> and given an entanglement reading, in
> [hidden-permutation-hub](https://github.com/giuliohome/hidden-permutation-hub).

## What this is, and what it is not

- **It is** one elementary observation about one step of the lower bound, an account of which existing
  theorems cover it, and some secondary reading notes on the introductory sketch.
- **It gives** a direct derivation of the gain of the manuscript's reflection step in its base configuration.
- **It does not** assess whether the manuscript is correct. The manuscripts have had no traditional
  peer review. Everything quoted from them is "as stated there".
- **It covers** one data site, one control site and one output site. The manuscript works with labels
  shared over sets of sites, and with a general alphabet in its own characteristic.
- We do not know whether the observation is already known to specialists. It is elementary once stated.
- Statements are labelled **exact** (checked by a script), **from the literature** or **from the
  manuscripts** (not re-verified), **reading** (an interpretation), or **open**.

## Main observation

Three sites: $`K`$ holds a word $`Y\in[q]^n`$, $`S`$ holds a permutation $`\pi\in S_n`$, and $`V`$ holds $`\pi Y`$:

```math
T_n=\sum_{\pi\in S_n}\ \sum_{Y\in[q]^n} e_Y\otimes e_\pi\otimes e_{\pi Y}.
```

A *spectral point* $`F`$ (Strassen) is monotone under local linear maps, multiplicative on tensor products
and additive on direct sums. A wire of dimension $`D`$ between two sites has $`F=D^{d}`$, and $`d`$ is the
*distance* between the sites for $`F`$. The manuscripts call $`\log F`$, suitably scaled, a *price*.

**Proposition (characteristic 0, or characteristic larger than $`n`$).** For every spectral point $`F`$ on
the three sites,

```math
\log F(T_n)=\big(d(S,K)+d(S,V)\big)\,n\log q+O(\log n).
```

*Proof.* $`T_n`$ is the structure tensor of the action of the group algebra of $`S_n`$ on $`(k^q)^{\otimes n}`$.
By Wedderburn's theorem and Schur–Weyl duality it is, up to invertible maps on each leg and a zero part,

```math
T_n\ \cong\ \bigoplus_{\lambda\vdash n,\ \le q\text{ rows}}\langle d_\lambda,d_\lambda,m_\lambda\rangle ,
```

a direct sum of matrix multiplication tensors, where $`d_\lambda`$ is the dimension of the Specht module,
$`m_\lambda`$ that of the $`GL_q`$-module, and the control leg carries the $`d_\lambda\times d_\lambda`$ matrices.
A matrix multiplication tensor is a product of three wires, so
$`F(T_n)=\sum_\lambda d_\lambda^{\,d(S,V)+d(S,K)}\,m_\lambda^{\,d(K,V)}`$.
There are polynomially many $`\lambda`$, each $`m_\lambda`$ is polynomial in $`n`$, and
$`\max_\lambda d_\lambda=q^{\,n-O(\log n)}`$ because $`\sum_\lambda d_\lambda m_\lambda=q^n`$. $`\blacksquare`$

**What it says about the manuscript.**

- *It applies to the manuscript's characteristic-zero price system.* At any three sites of the plane,
  the price of $`T_n`$ is $`(|S-K|+|S-V|)\,n\log q`$ to leading order.
- *The reflection formula is the reflection principle.* The manuscript states that sharing a label
  between a point $`k`$ on one page and $`V`$ on the other costs the distance from $`k`$ to the mirror image of
  $`V`$. That distance is the shortest path from $`k`$ to $`V`$ touching the line where the permutation is known.
- *The two worked values agree.* Data and control at the origin, output at $`V=(-1,1)`$: detour $`\sqrt2`$.
  Data already present at $`V`$, control on the horizontal axis: only the control has to travel, distance 1.

**Characteristic $`q`$.** The manuscript needs the gain for a price system over $`\mathbb F_q`$, with $`n\to\infty`$.
There the group algebra is not semisimple and the decomposition above does not exist; Vrana and Zuiddam
make the same remark about their own method. Existing theorems still give the following.

- *Upper bound, every characteristic.* A spectral point with weights $`\theta`$ is at most
  $`\prod_\kappa\mathrm{rank}_\kappa^{\theta_\kappa}`$, and the three flattening ranks of $`T_n`$ are
  $`\sum_\lambda d_\lambda^2,\ q^n,\ q^n`$ in every characteristic. **Exact** for the cases computed.
- *Lower bound.* $`T_n`$ restricts to $`\langle d,d,1\rangle`$ for every simple constituent of dimension $`d`$ of
  the tensor space. Alman, Li and Pratt prove that the edge support functionals are spectral points over
  every field; at such a point the value is at least $`d^{\,d(S,K)+d(S,V)}`$. **From the literature.**
- *Binary alphabet in characteristic 2.* The simple constituents have the dimensions of the multiplicities
  of the $`SL_2`$ tilting modules, and the largest is $`2^{\,n-o(n)}`$. **Exact** for $`n\le 14`$ by direct
  computation of the simple modules; the table continues with tilting multiplicities.

| $`n`$ | $`\log_2(\max\dim D)/n`$, characteristic 2 | $`\log_2(\max d_\lambda)/n`$, characteristic 0 |
| --- | --- | --- |
| 16 | 0.681 | 0.739 |
| 64 | 0.889 | 0.905 |
| 256 | 0.964 | 0.969 |
| 1024 | 0.989 | 0.990 |
| 4096 | 0.997 | 0.997 |

So for $`q=2`$ the detour formula holds in characteristic 2 at every edge spectral point, to leading order.
`scripts/07_permutation_tensor.py` reproduces all of this.

**Every alphabet.** For $`q\ge3`$ in characteristic $`q`$ the same conclusion follows from a theorem of
Coulembier, Ostrik and Tubbenhauer: the number of indecomposable summands of $`V^{\otimes n}`$ grows
like $`(\dim V)^n`$, and here it is the sum of the dimensions of the simple constituents. Details in
[hidden-permutation-hub](https://github.com/giuliohome/hidden-permutation-hub).

**Entanglement reading.** Over the complex numbers, normalise $`T_n`$ to a pure state of the three
parties. It is what $`n\log q`$ ebits shared by $`K`$ and $`V`$ become after a coherently controlled
permutation whose control is held by $`S`$. In each Schur–Weyl sector the state is a product of three
maximally entangled pairs: $`K`$–$`S`$ and $`S`$–$`V`$ of dimension $`d_\lambda`$, and $`K`$–$`V`$ of
dimension $`m_\lambda`$. So the control becomes a hub:

```math
I(K:V)=H(p)+2\,\mathbb{E}_p[\log m_\lambda]=O(\log n),\qquad I(K:S)=I(V:S)=2n\log q-I(K:V),
```

with $`p_\lambda=d_\lambda m_\lambda/q^n`$. For $`q=2`$ and $`n=512`$: 1009 bits out of 1024 with the control,
15 bits between the two ends. A spectral point charges each pair by the distance between its ends,
which is the detour formula. The spectrum of the control is checked exactly through its second and third
moments in `scripts/03_entanglement.py` of the repository above.

**What is not covered.** Labels shared over several sites, as in the manuscript's holding sets and
control set. Price systems over $`\mathbb F_q`$ that are not on an
edge; the only ones known are those whose existence the manuscripts assert.

## How this sits in the 2026 literature

| Work | What it provides | Relation to these notes |
| --- | --- | --- |
| Alman, Li, Pratt, *The edge of the asymptotic spectrum of tensors* | Edge support functionals are spectral points over every field; values via Harder–Narasimhan filtrations and via the best restrictable matrix multiplication | Used for the lower bound in characteristic 2. Their slopes are a theorem, not a reading of ours |
| Vrana, Zuiddam, *The asymptotic spectrum of tensors is connected* | Interpolation between spectral points by symmetric-group types | Same representation theory; notes that the decomposition can fail in positive characteristic |
| Zhou, *Asymptotic spectral geometry and the complexity of tensors* | Systematic geometry of prices, building on OpenAI's manuscripts | Attributes the value 8/3 on a tripod to OpenAI and to Vassilevska Williams |
| Christandl, Vrana, Zuiddam, *Universal points in the asymptotic spectrum of tensors* | Quantum functionals over the complex numbers | Wire distance $`\theta_i+\theta_j`$: a star, the geometry of a tripod |
| Bravyi, Fattal, Gottesman, *GHZ extraction yield for multipartite stabilizer states* | Tripartite stabilizer states split into pairs and GHZ states | The linear, three-site case of the cut formula below |

None of the first three works mentions the Riemann hypothesis; they predate the manuscript of 12 December.

# Secondary notes: the introductory sketch in lattice language

The rest of this file rewrites the *introduction* of the manuscript with maps between lattices, their
torsion and slopes. It is exact at the level of the examples, and it stops where the real difficulty
starts: multiplicity $`m`$ at the counted primes without losing injectivity.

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

For an injective integer matrix $`\varphi:\mathbb Z^r\to\mathbb Z^n`$,

```math
\mathrm{vol}(\varphi)=\mathrm{tors}(\varphi)\cdot\mathrm{ht}(\varphi),
```

where $`\mathrm{vol}^2=\det(\varphi^{T}\varphi)`$, $`\mathrm{tors}`$ is the order of the torsion of the
cokernel, and $`\mathrm{ht}\ge 1`$ is the covolume of the saturated image. Taking logarithms and splitting the
torsion by primes,

```math
\log\mathrm{vol}(\varphi)=\sum_p t_p\log p+\log\mathrm{ht}(\varphi).
```

This is classical (Cauchy–Binet, Smith normal form) and is the lattice form of the slope inequalities
of Arakelov geometry. **Exact**: `scripts/01_lattice_identity.py`.

## Rewrite 1: Vandermonde and Mertens as a slope inequality

Take $`M+1`$ distinct integers in $`[0,H]`$ and put $`d=\binom{M+1}{2}`$.

- **Source**: integer polynomials of degree at most $`M`$ (rank $`M+1`$, slope 0).
- **Target**: $`\mathbb Z^{M+1}`$, the values at the points (slope 0).
- **Map**: evaluation. It is injective because the points are distinct, and its image has finite
  index, so the height is 1.

1. **Finite places (Frobenius).** At each prime $`p`$ the source has the local basis
   $`b_j=t^{\,j\bmod p}\,(t^p-t)^{\lfloor j/p\rfloor}`$, whose values are divisible by $`p^{\lfloor j/p\rfloor}`$.
   Hence $`t_p\ge\sum_{j\le M}\lfloor j/p\rfloor`$.
2. **Infinite place (filtration by points).** Polynomials vanishing at the first $`i`$ points give
   rank-one pieces of size at most $`H^i`$. Hence $`\log\mathrm{vol}\le d\log H`$.
3. **Conclusion.**

```math
\sum_{p\le M}\Big(\sum_{j=1}^{M}\lfloor j/p\rfloor\Big)\log p\ \le\ d\log H .
```

On the points $`0,1,\dots,M`$, after dividing by $`d`$, this is the Mertens-type bound of the introduction.

| $`M`$ | prime side | $`\log\mathrm{vol}/d`$ | $`\log M`$ |
| --- | --- | --- | --- |
| 20 | 1.41 | 1.71 | 3.00 |
| 100 | 2.64 | 3.16 | 4.61 |
| 500 | 4.08 | 4.73 | 6.21 |
| 2000 | 5.40 | 6.11 | 7.60 |

Nothing has to be constructed or shown nonzero: the determinant appears only as the volume of the map.
**Exact**: `scripts/02_vandermonde_slopes.py`. This is the same proof, reorganized.

## Rewrite 2: the rank jump and the extra digit are torsion at `q`

For the $`q`$ points $`y=q^m v`$, $`0\le v<q`$, and polynomials of degree less than $`q`$, the invariant
factors of the evaluation map at $`q`$ are exactly

```math
1,\ q^{m},\ q^{2m},\ \dots,\ q^{(q-1)m}.
```

- **Two ranks.** Modulo $`q`$ the rank is 1; over $`\mathbb Z`$ it is $`q`$. These are the "identical rows on
  residues" and the "independent rows on integers" of the sketch.
- **The budget.** Almost all the volume is torsion at $`q`$; nothing is left for the primes one wants to count.
- **The digit power.** Replace the points by $`z=(qb)^m`$. When $`m`$ is a power of $`q`$, $`b^m\equiv b \pmod q`$,
  the digit is preserved and the torsion at $`q`$ does not move, while at every other prime the signal
  has become an $`m`$-th power.

| $`q`$ | $`m`$ | $`m`$ a power of $`q`$ | torsion at $`q`$ | without the power |
| --- | --- | --- | --- | --- |
| 3 | 3 | yes | $`q^{9}`$ | $`q^{9}`$ |
| 3 | 9 | yes | $`q^{27}`$ | $`q^{27}`$ |
| 5 | 5 | yes | $`q^{50}`$ | $`q^{50}`$ |
| 3 | 2 | no | $`q^{7}`$ | $`q^{6}`$ |
| 5 | 2 | no | $`q^{22}`$ | $`q^{20}`$ |

- **Fixing residues.** With rows $`(v,b)`$ and $`c=v-b \bmod q`$: knowing $`c`$ alone, adjoining $`y`$ still
  multiplies the rank by $`q`$; knowing $`c`$ and $`b`$, it adds nothing.

So the two uses of Frobenius in the sketch become two statements about torsion: at the primes $`p`$
it *creates* torsion, at $`q`$ it *leaves it in place*. **Exact**: `scripts/03_rank_jump.py`.

## Rewrite 3: the final budget, with the dropped terms named

Combine three lines.

1. **Identity.** $`\log\mathrm{vol}=T_{\text{counted}}+t_q\log q+T_{\text{other}}+\log\mathrm{ht}`$, all terms nonnegative.
2. **Cap.** Values have $`m+A`$ digits in base $`q`$, so $`\log\mathrm{vol}\le d\,(m+A)\log q`$.
3. **Floor.** With multiplicity $`m`$ and a prime excess $`\varepsilon`$, $`T_{\text{counted}}\ge d\,m(\log q+\varepsilon)`$.

The main terms $`m\log q`$ cancel:

```math
m\,\varepsilon+\frac{t_q\log q+T_{\text{other}}+\log\mathrm{ht}}{d}\ \le\ A\log q .
```

This is the inequality $`\varepsilon\le A\log q/m`$ of the sketch, with the three discarded terms on the left.
In the manuscript $`m\varepsilon=m^{\xi}`$ and $`A=\lfloor\sqrt{\log m}\rfloor`$, so for large $`m`$ no injective map
can satisfy the three lines. The proof then consists in exhibiting one: this is its lower-bound half.

| $`q,m,A`$ | $`\log\mathrm{vol}/d`$ | share at $`q`$ | other primes | cap |
| --- | --- | --- | --- | --- |
| 3, 2, 1 | 1.934 | 0.423 | 1.512 | 3.296 |
| 5, 2, 1 | 3.370 | 0.363 | 3.007 | 4.828 |
| 7, 1, 1 | 2.480 | 0.243 | 2.236 | 3.892 |

The share at $`q`$ is close to $`\log q/(q-1)`$, which is why a large $`q`$ is fixed. The contradiction is
purely asymptotic: with $`q\approx 1000`$ and $`\xi=10^{-3}`$ it needs an $`m`$ of about 2,700 decimal digits.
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
For a code $`C\le A=\prod_j A_j`$ and the set $`S`$ of coordinates on one side of a cut,

```math
r_C(S)=\frac{|\pi_S C|\,|\pi_{S^c}C|}{|C|}=\frac{|A_S|}{|C_S|\cdot|(C^\perp)_S|},
```

where $`C_S`$ are the codewords supported in $`S`$ and $`(C^\perp)_S`$ the dual codewords supported in $`S`$.
In logarithms: **states = alphabet − codewords on that side − dual codewords on that side**.
This has the shape "dimension = degree − special terms", and the dual term is exactly what the parties
on that side can reconstruct by themselves. The second equality is standard code duality.
**Exact**: `scripts/05_code_cuts.py` (4,160 code–cut pairs).

## Pages, discrete curvature, and a label across three pages

**From the manuscript.** The lower bound rests on a reflection: two copies of the plane ("pages") are
glued where a permutation label is known. Above the glued interval each page is flat and the two
upper halves together form a flat strip, one of them reflected. For sets in that strip, sharing a
label between $`A`$ on page one and $`B`$ on page two costs the planar width of $`A\cup B'`$, with $`B'`$ the
mirror image of $`B`$.

**Reading.** At least three half-planes meet along the glued interval, so the total angle there
is at least $`3\pi`$: an angular excess, that is, negative curvature concentrated on a line.
The permutation plays the role of monodromy and the pages are the sheets.

**A two-sided bound (the lower bound from the manuscripts, the upper bound derived here).**
Take the *book model*: three Euclidean half-planes glued along a line, any two forming a flat plane.
Place three sites, one per page, at distances $`a_1,a_2,a_3`$ from the same point of the binding, and write

```math
\pi(a)=\Big(\frac1{a_1}+\frac1{a_2}+\frac1{a_3}\Big)^{-1}.
```

Then the price $`D`$ of a label shared by the three sites satisfies

```math
\sum_i a_i-\pi(a)\ \le\ D\ \le\ \min_{\delta\ge 0}\Big(\sum_i\sqrt{a_i^2+\delta^2}-\delta\Big)\ \le\ \sum_i a_i-\tfrac12\,\pi(a).
```

- **Lower bound.** The "tripod principle" stated in the manuscript on the matrix multiplication
  exponent, for any three sites at pairwise distances $`a_i+a_j`$ (there over an algebraically closed field).
- **Upper bound.** Add two auxiliary points $`E`$ on the binding at distance $`\delta`$ on either side.
  Monotonicity, submodularity on intersecting sets and the flat half-perimeter law (three rules the
  manuscripts state for widths) give $`D\le\sum_i W(\{x_i\}\cup E)-2W(E)=\sum_i\sqrt{a_i^2+\delta^2}-\delta`$.
  The last inequality uses $`\sqrt{a^2+\delta^2}\le a+\delta^2/2a`$ at $`\delta=\pi(a)`$.

| arms | lower | upper | cut count $`\sum a_i`$ |
| --- | --- | --- | --- |
| (1, 1, 1) | 2.667 | 2.828 $`=2\sqrt2`$ | 3 |
| (1, 1, 2) | 3.600 | 3.793 | 4 |
| (1, 2, 3) | 5.455 | 5.714 | 6 |
| (1, 1, 10) | 11.524 | 11.748 | 12 |

So across three pages the price is strictly below the naive count of cuts, and both bounds involve
the same quantity: the three arms combined like resistors in parallel.

On a tripod itself the lower value is attained: Zhou attributes the value 8/3 for unit arms to the
OpenAI manuscripts and to a matching bound of Vassilevska Williams. The bracket above concerns the book
model, which those works do not treat.

**Where torsion appears.** The lower bound has the closed form

```math
\sum_i a_i-\pi(a)=\frac{(a_1+a_2)(a_1+a_3)(a_2+a_3)}{a_1a_2+a_1a_3+a_2a_3},
```

the product of the three pairwise distances divided by the number of spanning trees of the graph made
of three paths of lengths $`a_i`$ joined at both ends. By Kirchhoff's theorem that number is the order of
the critical group (the torsion group) of the graph. **Exact** (identity, spanning-tree count, bounds
in the book model): `scripts/06_three_pages.py`.

## Status of each claim

| Claim | Kind | How it was checked |
| --- | --- | --- |
| Detour formula for the permutation tensor, characteristic 0 | proposition with a short proof | Schur–Weyl bookkeeping; flattening ranks for $`q=2`$, $`n\le5`$ and $`q=3`$, $`n\le4`$ |
| Flattening ranks do not depend on the characteristic | exact for the cases computed | the same cases over $`\mathbb F_q`$ |
| Largest simple constituent in characteristic 2 is $`2^{n-o(n)}`$ | exact for $`n\le14`$, tilting count beyond | simple modules computed directly, then compared with tilting multiplicities |
| Edge support functionals are spectral points over every field | from the literature | not re-verified here |
| volume = torsion × height | classical identity | 400 random integer matrices |
| Vandermonde rewrite, three steps | rewrite of the sketch | 400 random point sets; $`p=2,3,5,7`$ |
| Invariant factors at $`q`$; digit power; fixed residues | rewrite of the sketch | $`q=3,5,7`$ and several $`m`$ |
| Budget with the dropped terms | rewrite of the sketch | three numerical examples |
| Cut-by-cut identity for codes | standard duality | 4,160 code–cut pairs |
| Price of a code = average over cuts | from the manuscripts | not re-verified here |
| Tripod lower bound | from the manuscripts | not re-verified here |
| Upper bound across three pages | derived here, conditional | minimisation; book model assumed |
| Closed form and spanning-tree count | exact identity | 2,000 rational triples; 5 graphs |
| Secret sharing, Riemann–Roch, curvature | reading | consistency with the text only |

## Open questions

0. **The detour beyond the simplest case.** With labels shared over sets of sites, does the same argument
   give the shortest path through the control locus, that is, the manuscript's reflected width?
1. **A degree for tensors.** Slopes are defined for lattices. Is there an "Arakelov degree" for tensors
   whose slope inequality is the manuscript's adelic comparison, with a height term making it an identity?
2. **Positivity instead of construction.** In the slope method a positivity theorem replaces the
   auxiliary function. Is there one that replaces the explicit construction of the lower bound?
3. **The constant at the binding.** Is the price across three pages $`\sum a_i-\kappa\,\pi(a)`$ with a
   fixed $`\kappa\in[\tfrac12,1]`$? The manuscripts use the extreme case $`\kappa=1`$ on a tripod.
4. **A Kirchhoff law for prices.** Is the price on a branched space a ratio of spanning-tree
   polynomials? A first guess ("valence minus two, times the parallel combination") fails on four
   equal unit branches, where the manuscripts give at most 3 to first order and the guess gives 3.5.

## What was read

The introduction, the outline, the statements and some proofs of the ERH manuscript (LaTeX source);
the introduction and the curvature chapter of the manuscript on Euclidean tensor geometry; parts of
the manuscripts on arithmetic tensor geometry and on the matrix multiplication exponent.
The papers of Alman–Li–Pratt, Vrana–Zuiddam and Zhou were read in part: introductions, main statements
and keyword searches. The Lean formalization was not read. The earlier announcement by Alpöge is not discussed.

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
- J. Alman, B. Li, K. Pratt, [*The edge of the asymptotic spectrum of tensors*](https://arxiv.org/abs/2604.01386).
- P. Vrana, J. Zuiddam, [*The asymptotic spectrum of tensors is connected*](https://arxiv.org/abs/2611.34664).
- H. Zhou, [*Asymptotic spectral geometry and the complexity of tensors*](https://arxiv.org/abs/2611.38525).
- M. Christandl, P. Vrana, J. Zuiddam, [*Universal points in the asymptotic spectrum of tensors*](https://arxiv.org/abs/1709.07851).
- S. Bravyi, D. Fattal, D. Gottesman, [*GHZ extraction yield for multipartite stabilizer states*](https://arxiv.org/abs/quant-ph/0504208).
- I. Cascudo, R. Cramer, C. Xing, [*Torsion limits and Riemann–Roch systems for function fields and applications*](https://arxiv.org/abs/1207.2936)
  (arithmetic secret sharing; only the abstract was consulted).
- The slope method of J.-B. Bost and the trellis theory of G. D. Forney and M. D. Trott are cited from memory.

## Authorship and license

Notes by the repository owner, written with the assistance of Claude (an AI model by Anthropic).
The numerical checks are reproducible with the scripts in this repository.
Code is released under the MIT license; the text of these notes under CC BY 4.0.
Corrections are welcome: please open an issue.
