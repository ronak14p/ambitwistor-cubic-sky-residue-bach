# A cubic sky residue for Yang–Mills and the fifth-order Bach obstruction

Ronak Patel · Avon Labs

[Read the paper (PDF)](Manuscript.pdf) · [LaTeX source](Manuscript.tex) · [Markdown](Manuscript.md) · [Scope & limitations](LIMITATIONS.md) · [License](LICENSE)

## Overview

A null direction evaluates the Yang–Mills equation as a linear form and the Bach tensor as a quadratic form, so their formal thickening orders on ambitwistor space differ. We compute the cubic bundle obstruction on the sky $Q = \mathbb{P}^1 \times \mathbb{P}^1$ of a point in four explicit charts and prove the exact normalized double-residue formula

$$-12\,\mathrm{Res}_{U,V}\big[(U-u)(V-v)z_x(U,V)\big] = n^b D^a F_{ab}(x) = n^b \mathrm{MC}(A)_b(x),$$

matching the same covariant current via an explicit strong deformation retract and homotopy-transferred $L_\infty$ identities through arity five on a non-self-dual $\mathfrak{su}(2)$ gauge field. For curved conformal geometry, combining LeBrun's fifth-order Poisson thickening theorem with fourth-derivative Cartan curvature calculations separates Einstein representatives, Bach-flat non-Einstein representatives, and Bach-obstructed conformal structures, with an explicit counterexample ruling out a third-order gravitational criterion.

## Reproducible verification

Two independent exact verification scripts cover the free-algebra, sky-residue, homotopy-transfer, and curved-conformal calculations (`78` check groups / `4,191` scalar checks, plus `16` adversarial mutations rejected). Run from the repository root with Python 3 and SymPy:

```sh
sha256sum -c SHA256SUMS.txt
python3 verify_primary.py
python3 verify_independent.py
```

See [LIMITATIONS.md](LIMITATIONS.md) for the exact local correspondence and verification scope.

## License

Verification code is released under the MIT License; the manuscript (`Manuscript.pdf`, `Manuscript.tex`, `Manuscript.md`, `Manuscript.html`) is licensed under CC BY 4.0. See [LICENSE](LICENSE).
