# Scope and reproducibility

**Local correspondence.** The bundle argument assumes a small regular complex null-geodesic quotient, a Stein spacetime domain, contractible ray fibres and holomorphic triviality on each sky. It concerns existence through the third ideal power retained, modulo the fourth. It does not address global moduli, real boundary conditions or convergence of an infinite thickening.

**Identification.** The cubic class becomes the Yang–Mills current after sky restriction, Serre pairing and the normalization fixed in Section 3. Its raw cochain changes with frames. The homotopy contracts a first-order spacetime model with an auxiliary two-form. There is no claimed contraction of the full holomorphic Čech complex, no identification of auxiliary fields with arbitrary first lifts and no minimal model on cohomology. The cubic bracket supplies just one homogeneous term.

**Gravity.** The canonical Poisson hierarchy of LeBrun places the Bach obstruction at order five. The third-order statement would be false, as shown by family III. The manuscript uses the curved extension theorem as a geometric input and computes the null symbol of its tensor transform. It does not construct a gravitational Čech representative or a general infinity twistor. A trace-free Ricci test concerns a specified metric. The rescaled vacuum is conformally Einstein. No criterion for general Einstein-scale existence is inferred from Bach flatness alone.

**Checks.** The scripts verify exact polynomial, differential and rational identities. The cohomology arguments, comparison of geometric models and cited analytic theorems remain mathematical arguments outside a proof assistant. The second program independently tests rational examples and the Cartan calculation. It does not duplicate the universal free-algebra proof or the sky cohomology computation. Counts include structural zero slots. A nonzero symbolic witness means a polynomial or rational expression is not identically zero on the stated domain. No priority claim is made.

**Reproduction.** With Python 3 and SymPy 1.14.0 run each command from the directory containing the files.

    python3 verify_primary.py
    python3 verify_independent.py
    sha256sum -c SHA256SUMS.txt

Each program writes a JSON object to standard output and raises on a failed test. The combined receipt adds totals and source hashes. The PDF is the Chromium print of the self-contained HTML with embedded KaTeX fonts. The LaTeX source is supplied separately and was not compiled in this environment.
