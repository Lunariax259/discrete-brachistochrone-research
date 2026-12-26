# Where to place the first joint on a cycloidal ramp

[Read the paper](cycloidal-ramps.pdf) · [中文概要](SUMMARY.zh-CN.md) · [LaTeX source](cycloidal-ramps.tex) · [Rational bounds](data/certificate.txt)

**AI-assisted research note. Not peer reviewed.** This project studies an ideal sliding bead on straight rails whose joints must lie on one prescribed cycloid. Gravity is uniform, friction is absent, and speed is preserved through each change of direction.

![Two six-chord layouts on the same cycloidal template](figures/geometry.png)

## Results

* Every prescribed arc within the first arch, ending before the second cusp, has a unique fastest ordered inscribed polygon for each positive chord count.
* For angular span $L$ and $n$ chords, the best delay and the equal-angle delay share the leading term $L^3/(96n^2)$ in units of $\sqrt{R/g}$. At rest, their next terms differ. The limiting optimal first angle step divided by the mean lies in $[0.87746925,0.87747121]$. With a fixed positive starting angle it tends to one.
* Equal horizontal spacing has order $1/n$ at rest and $1/n^2$ at a fixed positive starting angle. The corresponding near-rest crossover occurs at a different speed scale from the first-gap transition.

The proofs cover ordered vertices on a cycloidal template. Free joints can move off the template. The [2019 article](https://doi.org/10.1088/1361-6404/ab0801) and [2023 article](https://doi.org/10.1080/0025570X.2023.2231836) concern the free-joint problem. The note makes no priority claim. It distinguishes proof, rational bounds and floating-point checks.

## Reproduce the results

Run commands from this directory. The standalone enclosure uses only the Python standard library.

```sh
python3 certificate.py
```

For the full experiment, use CPython 3.12 with the pinned direct dependencies. The checked-in data allow tests before a rebuild.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -v
python experiments.py
python figures.py
python -m unittest -v
```

The experiment rewrites the files in `data/` and the plotting script rewrites `figures/`. Both work offline once dependencies are installed. Rebuild the PDF using a working TeX Live installation with pdfLaTeX, Latin Modern, PSNFSS with Palatino and the usual recommended and extra LaTeX packages.

```sh
pdflatex -halt-on-error -interaction=nonstopmode cycloidal-ramps.tex
pdflatex -halt-on-error -interaction=nonstopmode cycloidal-ramps.tex
```

The project was checked with CPython 3.12.16, mpmath 1.3.0, NumPy 2.3.5, Matplotlib 3.10.8 and pdfTeX 1.40.26. Font rendering and PDF metadata can vary by system. The numbers in the manuscript are rounded from the data. Tables are typeset directly in LaTeX.

## Map of the project

| File | Purpose |
|---|---|
| [cycloid.py](cycloid.py) | Cartesian and trigonometric chord formulas, equal-angle and equal-horizontal meshes, fixed physical endpoints and damped Newton iteration |
| [certificate.py](certificate.py) | Trial prefixes followed by rational verification of the infinite-profile values and first gaps |
| [experiments.py](experiments.py) | 60-digit computations, saved to 26 significant digits |
| [figures.py](figures.py) | Three vector figures and the PNG above |
| [test_cycloid.py](test_cycloid.py) | Eight tests including independent quadrature, derivatives, endpoint matching and data regression |
| [comparison.csv](data/comparison.csv) | 3 arcs × 7 chord counts × 3 layouts. The two-grid order compares consecutive powers of two |
| [mesh128.csv](data/mesh128.csv) | Left angles and normalized optimal gaps for 128 chords from rest to the bottom |
| [fixed_end.csv](data/fixed_end.csv) | Two sequences at fixed displacement $(\pi,2)$ and $g=1$. The angular sequence uses the optimized mesh |
| [limits.csv](data/limits.csv) | Horizontal limiting sums and analytic tail bounds, plus equal-angle correction constants |
| [horizontal.csv](data/horizontal.csv) | Extended horizontal comparison through 8,192 chords |
| [certificate.txt](data/certificate.txt) | Outward-rounded intervals at scaled start angles 0 and 1 |

In the CSV files, `E` is the dimensionless delay and `H` is the mean angular gap. `first` is the first angle step divided by `H`. The fields `K_est` and `fourth_est` subtract the common angular leading term and divide by $H^3$ and $H^4$, respectively. They are diagnostic columns and need not have finite limits for every mesh. `gap_est` is a floating-point estimate of the convex optimality bound. `check` compares two formulas for the same delay. In the fixed-endpoint table, `ratio` and `scaled` follow Table 2 in the paper.

The interval checker derives its own candidates and verifies inequalities using fractions and directed integer rounding. It does not rely on the outputs of the Newton solver. The finite-mesh experiments are numerical checks, without interval guarantees.
