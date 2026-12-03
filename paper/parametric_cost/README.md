# The cost of parametric Gröbner bases in inverse kinematics code generation, and its removal by modular reconstruction

Haniel Ulises Vasquez Morales

`parametric_cost.tex` is the paper; `parametric_cost.pdf` is it built. `experiments/` holds the
programs that measured every number in it, and its appendix gives the commands.

## Building

`make` compiles `figures/gcd.tex` to `figures/gcd.pdf`, then the paper, with `pdflatex`.
`make arxiv` writes `parametric_cost-arxiv.tar.gz`, which holds `parametric_cost.tex` and
`figures/gcd.pdf` and nothing else, then unpacks it into an empty directory and compiles it there
with `pdflatex` alone, as arXiv will. The bibliography is written inline with `thebibliography`,
so there is no `.bbl` to send.

## For the arXiv form

- Primary category: cs.SC (Symbolic Computation)
- Cross-lists: cs.RO (Robotics), math.AC (Commutative Algebra)
- MSC 2020: 13P10 (primary); 68W30, 13P15, 70B15
- ACM 1998: I.1.2; I.2.9
- License: the paper's choice is the author's; the code it measures is under Apache 2.0.

Abstract, as plain text, 1862 characters. It is the paper's abstract without its third sentence
("We locate the cost, remove it, and locate and remove the cost that appears behind it."), which
puts it under the form's limit of 1920.

```
Inverse kinematics can be posed with the target adjoined to the coefficient field rather than substituted into the polynomial ring, so that one Groebner basis over Q(p) answers every pose and its action matrices can be emitted as source code. In the implementation studied here that computation completed in milliseconds with two adjoined parameters and never with three, although a tool position has three coordinates. Profiling attributes 86% of the time to the polynomial gcd used to keep coefficients in lowest terms; repeating the computation over F_p(p), and measuring the subresultant gcd in isolation over both fields, shows that the cost grows as the 3.8th power of the operand size whatever the field, so that only a gcd built on evaluation and interpolation can help. Brown's dense modular algorithm, certified by exact division over Z and returning the cofactors that division computes, brings the exponent to 1.47 and a gcd of 455-term operands from 91 s to 4.6 ms, and the three-parameter solve of the anthropomorphic arm, which had not finished in 900 s, to about 20 s. On arms with offsets it still does not finish in an hour, because the parameter polynomials carried through the completion swell to 16000 terms while the matrices finally produced have entries of fourteen. Reconstructing those entries from fixed-pose solves over prime fields, by rational function interpolation, never forms the intermediate expressions and solves every arm tested, three of which the usual decoupling of the base joint cannot treat, in 0.25 s to 47 s; each result is checked exactly over Q at rational poses and agrees entry for entry with the symbolic solve where that finishes. Finally, a Newton step on the equations as posed removes the residual tail of the emitted solvers, whose worst error falls from 6.5e-8 m to 1.6e-15 m at a cost of 0.6 us per call.
```

## References

Every entry with a DOI was compared with the record its publisher registered with Crossref, and the
books with their tables of contents, in commit 25fd66b.
