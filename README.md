# Auslander's conjecture in dimension seven

Peiwei Wu and Qian Peng · December 27, 2026

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Exact calculations](verify.py) · [MIT license](LICENSE)

Every group of affine transformations acting properly discontinuously and cocompactly on seven-dimensional real affine space is virtually solvable. The proof concludes in [Corollary 18](main.pdf#page=47).

## Reading the proof

[Theorem 13](main.pdf#page=32) explains how the cases fit together. It reduces a putative counterexample to one with Zariski-dense linear part in SO(4,3).

- [Sections 1–6](main.pdf#page=2) treat split G₂ by moving a homology class into the thin part of a locally symmetric space.
- [Sections 9–11](main.pdf#page=16) treat the split six-dimensional module with an additional line, the triangular actions and the remaining representation types. Condition (T) on [page 18](main.pdf#page=18) states the six minors used in the product formula.
- [Sections 7–8](main.pdf#page=9) establish the sign and displacement estimates for the orthogonal case. [Sections 12–14](main.pdf#page=38) use them to localize the obstruction to a line field. Varying the center of the sphere gives two incompatible evaluations of the same characteristic number.
- [Section 15](main.pdf#page=47) gives separate consequences in higher dimensions.

## Reproducing the calculations

Run the following commands in this directory. The script uses only the Python standard library. Tectonic may download TeX packages on its first run.

```sh
python3 verify.py
tectonic main.tex
```

The script uses integer and rational arithmetic. It checks root brackets and a central cocycle for G₂, the span of 192 oriented null frames, sign assignments on four flags, and exterior-power and Gram determinant identities. It also tests changes of frame in the sphere construction. Two examples track the moving input plane in Section 8 and show how the degree-two closing minor in Section 9 can vanish while the other five minors remain nonzero.

A successful run ends with `PASS` and exit status zero. The convergence estimates, the classification of representations and the topological argument are proved in the paper. The script covers finite computations only and can be run independently of the typesetting step.
