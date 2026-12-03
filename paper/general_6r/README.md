# Inverse kinematics of general six-joint manipulators by elimination with exactly selected cuts

Haniel Ulises Vasquez Morales

`main.tex` is the paper and `main.pdf` is it built. `data/export.cpp` measured every number in it
that is not quoted from the IKFast comparison in `docs/guide/ik_types.rst`, and wrote them into
`data/*.dat`; `data/numbers.py` turns those into `numbers.tex`, which the paper reads, so that no
number in the text is typed by hand. The figures in `figures/*.tex` read the same files.

## Building

`make` compiles the four figures to PDF with pgfplots, writes `numbers.tex`, and builds `main.pdf`
with `pdflatex` and BibTeX. `make data` runs the measurements again, which takes about eight minutes
and needs the workspace built once by `colcon build`.

`make arxiv` writes `main-arxiv.tar.gz`, which holds `main.tex`, `numbers.tex`, `main.bbl` and
`figures/*.pdf` and nothing else, then unpacks it into an empty directory and compiles it there with
`pdflatex` alone, as arXiv will. arXiv does not run BibTeX, so the `.bbl` goes with the source, and
it never sees `data/`, since the figures arrive as PDFs.

## For the arXiv form

- Primary category: cs.RO (Robotics)
- Cross-lists: cs.SC (Symbolic Computation), math.NA (Numerical Analysis)
- MSC 2020: 70B15 (primary); 65H04, 65F15, 13P15
- ACM 1998: I.2.9; G.1.5; I.1.2
- License: the paper's choice is the author's; the code it describes is under Apache 2.0.

Abstract, as plain text, 1773 characters, with the measured numbers of `numbers.tex` written in:

```
The inverse kinematics of a six-joint arm at a full pose has up to sixteen solutions, and an arm with no special geometry is not solved in closed form. The elimination of Raghavan and Roth, as Manocha and Canny arranged it numerically, reduces the problem to a 12x12 matrix polynomial of degree two in the half-angle tangent of one joint. We formulate that elimination in the frames of the robot description rather than in Denavit-Hartenberg frames, which are not rational in general, so that the arm's half of every matrix is computed exactly over Q from the description, once. Of the 36 ways to cut the loop of the arm, many leave the determinant identically zero on the arms people build, and others have roots that are no solution; each cut is therefore judged modulo a prime against the number of configurations read off a Groebner basis of the arm's own pose ideal. A query interpolates the pose's half from nine evaluations of a two-joint chain and solves a 24x24 companion eigenproblem. We describe how the solver treats the poses at which the generic argument fails, those at which roots coincide, a joint is at a half turn, or the configurations form a curve, and its extension to sliding joints and to arms of more than six joints with some held. On four test arms, at 20000 random poses each, the median query takes 96 to 137 us on one core and every configuration returned reaches its pose within 2e-8. On the general arm, for which IKFast generates no solver, the elimination returns the configuration that made the pose at every pose of 20000 that is not near a singularity, and the same holds at every regular pose of a grid of quarter turns. The solver is part of an open-source library, and a generated header carries it with Eigen as its only dependency.
```

## References

Every entry of `refs.bib` with a DOI was compared with the record its publisher registered with
Crossref. Those it shares with `paper/parametric_cost` were checked in commit 25fd66b; Levenberg,
Marquardt, Moler and Stewart, Wampler and Morgan, and Primrose on 3 December 2026. The three theses
and the book have no DOI.
