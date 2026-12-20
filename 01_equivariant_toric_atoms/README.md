# Fan symmetries and exceptional collections on toric Fano varieties

Bernd Johannes Wuebben · 17 November 2026 · Revised 20 December 2026 · 80 pages

[Current version (PDF)](main.pdf) · [Paper page](https://bwuebben.github.io/papers/fan-symmetries-exceptional-collections/) · [arXiv:2612.13018](https://arxiv.org/abs/2612.13018) · [DOI](https://doi.org/10.48550/arXiv.2612.13018)

The December 20 revision gives a criterion for finite subgroups of the torus normalizer and expands the proofs of equivariance and of the comparison between sheaf classes and periods.

## Reading the paper

Sections 1–5 prove the criterion and the result for the full fan group. Sections 6–10 identify the individual integral Gamma classes. Section 11 works through the example of the square. Sections 12–16 give further results on critical points, products, surfaces, descent and equivariant Hodge atoms.

## Building the paper

Run `latexmk -pdf -halt-on-error main.tex` from this directory. The figures and bibliography are included in the TeX sources.

The [computational examples](checks/) use Python 3 for the centrally symmetric varieties and SymPy for the fourfold elimination. Run `shasum -a 256 -c SHA256SUMS` before rebuilding to verify the distributed files.

Copyright © 2026 Bernd Johannes Wuebben. All rights reserved.
