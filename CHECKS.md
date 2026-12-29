# Checking the paper

The proof is analytic. The supplementary tests use only the Python standard library.

```sh
sha256sum -c SHA256SUMS
python -B verify.py
tectonic fekete.tex
```

Run the manifest check on the original files before rebuilding if the TeX engine produces a different PDF. The distributed source was compiled with Tectonic. All references resolved and the PDF has 20 pages.

## Normalization and audit points

1. Pages 1–2 use the squared Vandermonde. The complex logarithm over ordered distinct pairs has coefficient $n d_n$. Taking the real part gives a Fourier coefficient of modulus $n|d_n|/2$. No boundary interchange of the Grunsky series is required.
2. The unperturbed real quadratic form has maximizer $(I+K)^{-1}D/2$ in the two real copies of $\ell^2$. Its value is $I^F/8$ with the convention of Johansson and Viklund, Lemma 2.5.
3. The cutoff in Proposition 9 acts on the sum of the two Grunsky indices. At a maximizing configuration, the linear term is controlled by a Lagrange derivative at the local image diameter. For the uniform remainder the second moment of the signed kernel vanishes to arbitrary order. The absolute quadratic remainder alone need not be small.
4. Sections 7–8 separate sampling on a regular grid from sampling at displaced nodes. Bounded circle deficit controls the phases modulo a common rotation. In the endpoint example the phases have vanishing deficit even though the high-frequency pairing remains positive.

## Reproduction on Python 3.11

- The rational coefficient check builds a two-variable logarithm by the Euler identity and a one-variable logarithm by direct powers. It checks the ordered-pair cancellation through degree 32.
- On a separate complex test map with $2\le n\le14$, direct evaluation at 2048 rotations gave maximum coefficient error below $4\cdot10^{-16}$.
- For the three-mode trial phase the discrete quadratic form at $n=512$ was 0.1813724609. The exact circle deficit was approximately 0.1814441994, compared with the limiting 0.1819.
- In Section 8 the Fourier coefficients are linear between the dyadic knots. The table compares their maximum modulus with a logarithmic-coordinate quadrature of the phase pairing. The second column is normalized by the block length as in the paper.

| $j$ | Maximum coefficient | Phase pairing | Change on mesh refinement |
|---:|---:|---:|---:|
| 2 | 0.0996093750 | 0.0243421073 | 5.13e-7 |
| 4 | 0.0428221573 | 0.4297427355 | 4.16e-5 |
| 8 | 0.0206671413 | 0.5555989017 | 2.99e-5 |
| 16 | 0.0100627706 | 0.5660049971 | 7.39e-6 |

These are deterministic consistency tests. The mesh differences are empirical and the analytically proved lower bound in Section 8 does not use the table.
