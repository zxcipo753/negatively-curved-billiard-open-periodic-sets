# Open sets of periodic billiard trajectories on negatively curved surfaces

**Qian Peng and Peiwei Wu** · December 19, 2026 · `v1.0.0`

Correspondence: Qian Peng, qianpeng@student.unimelb.edu.au

For each integer $q\ge 3$, the preprint constructs a compact orientable
real-analytic surface with analytic boundary and nonconstant $K<0$ on which
an open set of regular billiard states has **least** period $q$. The bound
$\sup |K+1|<14/q^2$ gives arbitrary pinching for all sufficiently large
periods, with a table depending on the period. It does not assert arbitrary
pinching at fixed $q$ or all periods on one table. A nonorientable example
realizes least period two.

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

The default run tests nine amplitude–phase pairs for each of
$q=2,3,4,5,6,16$. It exits with status zero and prints `PASS` when every
check succeeds. To refine the integration or select other periods:

```sh
python3 verify.py --subdivisions 6
python3 verify.py --q 7 8 9 10 32 33 --grid 2
```

## Reading the checks

The parameter is $k=2$ for period two, $k=q$ for odd periods and $k=q/2$
for the other even periods. The script uses $U=2k^2$. `Fraction` arithmetic
checks the obstacle enclosure and the two uniform curvature bounds derived
in Section 3. `pinch_bound` reports their maximum rounded for display;
`grid_K` is a sample, not a bound on the extrema of the table.

With 42-digit `Decimal` arithmetic, the script compares independent
quadratures for the Abel identity and integrates the Hamilton equations
with signed vertical coordinate as the independent variable. It evolves
both momenta, changing only the sign of the normal momentum at a wall.
It tests the post-impact state against the appropriate lifted target,
checks earlier returns, follows slit crossings for period two, and
compares physical length with the action formula. A control stretches
the horizontal coordinate by 1% and must fail to close after four hits.

The sampled residuals are diagnostics, not rigorous integration error
bounds. The proof of openness, avoidance, exact closure and least period
is in Sections 2–5 and does not depend on the script.
