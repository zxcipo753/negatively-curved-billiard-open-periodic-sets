# Open sets of periodic billiard trajectories on negatively curved surfaces

**Qian Peng and Peiwei Wu** · December 19, 2026 · `v1.1.0`

Correspondence: Qian Peng, qianpeng@student.unimelb.edu.au

For each integer $q\ge 3$, the preprint constructs a compact orientable
real-analytic surface with analytic boundary and nonconstant $K<0$ on which
an open set of regular billiard states has **least** period $q$. The bound
$\sup |K+1|<14/q^2$ gives arbitrary pinching for all sufficiently large
periods, with a table depending on the period. It does not assert arbitrary
pinching at fixed $q$ or all periods on one table. The odd-period loops lift
to paths with distinct endpoints in a double cover, so they are
noncontractible in the table. A nonorientable example realizes least period two.

## Files

- `main.pdf` — preprint, including the two-flight slit diagram.
- `main.tex` — self-contained source, figure and references.
- `verify.py` — independent numerical diagnostics and rational bound checks.
- `CITATION.cff` and `.zenodo.json` — citation and preprint metadata.

## Reproduce

Run from this directory. Tectonic builds the paper in one command; the first
build may download TeX packages. The verifier requires Python 3.8 or later
and uses only the standard library. It needs neither the PDF nor TeX.

```sh
tectonic main.tex
python3 verify.py
```

For each of $q=2,3,4,5,6,16$ the default run tests the Abel identity at
three energies and shoots three phases at each energy (nine trajectories).
It prints `PASS` and exits with status zero when every check succeeds.
`--grid` sets the number of samples per coordinate. `--subdivisions` refines
only the shooting integration, not the Abel quadratures.

```sh
python3 verify.py --subdivisions 6
python3 verify.py --q 7 8 9 10 32 33 --grid 2
```

## Reading the checks

**Rational bounds.** The parameter is $k=2$ for period two, $k=q$ for odd
periods and $k=q/2$ for the other even periods. The script checks $U=2k^2$
and the obstacle exponent $n=32U$. With `Fraction` arithmetic it checks
the Section 3 obstacle majorant $32k/(32k+n)+8U/(8U+n)\le 2/5$ and that
both curvature bounds are strictly below $7/(2k^2)$. `pinch_bound` displays
their rounded maximum. These checks use the inequalities derived in the
paper; they do not establish the geometry independently.

**Curvature samples.** `majorizing_region_K` gives the sampled range on
the closed strip and collars used to bound curvature. These regions include
removed points, such as $(\theta,u)=(2\beta,0)$ and, for odd periods, the
origin. The range is not a pair of table extrema. Separately, `column_drop`
must be positive: at $\theta=0$ the script subtracts the curvature at $u=U$
from that at $u=U/2$. Both points survive every excision. `diff_K` compares
the curvature formula with finite differences of the log conformal factor.

**Numerical range.** The Abel check uses a 24-point Gauss–Legendre rule
on the phase interval and on each panel of a fixed vertical mesh. It
compares the horizontal half-period with $k$ vertical crossing times only
for launch energies $(\beta/4)^2<s<(\beta/2)^2\le 1/1024$. These quadratures
are not uniformly accurate on the full interval $0<s<1$ of Lemma 2,
especially near $s=1$. The verifier uses 42-digit `Decimal` arithmetic and
cannot handle arbitrarily large periods. It stops before integration if
$\lambda=1-U^{-2}$ rounds to one.

**Shooting and sampled guards.** The solver follows the prescribed wall
itinerary using signed $u$ as the independent variable. It evolves both
momenta and reverses only the normal momentum at a wall. It checks earlier
returns, compares the final post-impact state with its lifted target and
compares physical length with the action formula. A control stretches the
horizontal coordinate by 1% and must fail to close after four hits.

Obstacle and disk guards sample mesh nodes only. For period two, strict
sign changes of $x$ relative to a slit above the disk band give slit
brackets. The script expects just one, at the negative slit on the second
flight, and rejects an exact slit contact at a node as ambiguous. Endpoint
momenta do not prove monotonicity, and two crossings inside a panel can go
undetected. Lemma 4 proves avoidance and the unique crossing. The numerical
residuals are not error bounds; the proofs of openness, exact closure and
least period in Sections 2–5 do not depend on the script.
