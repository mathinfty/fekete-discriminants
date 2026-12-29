# Fekete discriminants on Weil–Petersson quasicircles

[Paper, 20 pages](fekete.pdf) · [TeX](fekete.tex) · [Checks](CHECKS.md) · [Prior work and scope](LITERATURE.md)

**The converse in [Johansson–Viklund, Conjecture 1.12](https://arxiv.org/pdf/2309.00308v2#page=8) fails.** There are unit-capacity Weil–Petersson quasicircles on which the normalized log discriminants have infinite upper limit. A different example has bounded normalized log discriminants and no limit. Both curves can have every Hölder tangent exponent strictly below one.

For a unit-capacity Jordan curve let

$$
M_n=\log\left(n^{-n}\max_{z_1,\ldots,z_n\in\Gamma}
                \prod_{i<j}|z_i-z_j|^2\right).
$$

## The short obstruction

Write $g$ for the normalized exterior map and $\log g'(z)=-\sum d_m z^{-m}$. Evaluating on the image of a rotating regular polygon gives a function with mean zero, bounded above by $M_n$. Its Fourier coefficient of order $n$ has modulus $n|d_n|/2$. Hence

$$
M_n\ge \frac{n}{2}|d_n|.
$$

For $0<\varepsilon<1/4$ take

$$
g(z)=z+\varepsilon\sum_{j\ge1}
       \frac{j}{2^j(2^j-1)}z^{1-2^j}.
$$

The perturbation has Lipschitz constant at most $2\varepsilon$ on the closed exterior. The logarithmic derivative has finite Dirichlet integral since $\sum j^2/2^j<\infty$. Positivity in the logarithm gives $M_{2^j}\ge\varepsilon j/2$. This argument is complete on pages 1–2 and is independent of the subsequent estimates.

## Sharp results beyond the counterexample

- **All Weil–Petersson curves.** The sequence $2^{-q/2}\max_{2^q\le n<2^{q+1}}M_n$ belongs to $\ell^2$. Every nonnegative $\ell^2$ profile occurs as a lower bound up to a positive factor, already for a curve of class $C^{1,1/2}$.
- **Regularity.** For $C^{1,\alpha}$ curves with $0<\alpha<1$ the optimal power bound is $O(n^{1-\alpha})$. On regular $C^{1,1}$ curves the conjectured limit $I^F/8$ holds.
- **Critical approximation.** Suppose the exterior boundary parametrization $G(t)=g(e^{it})$ is regular and its best degree-$N$ trigonometric approximation in $L^p$ has error $O(N^{-2})$, $p>1$. Write $g(z)=z+b_0+\sum_{m\ge1} b_m z^{-m}$. Along any subsequence, convergence to $I^F/8$ is equivalent to $n^2 b_{kn+\ell}\to0$ for every fixed positive integer $k$ and integer $\ell$. On the full sequence this reduces to $m^2 b_m\to0$, equivalently $m d_m\to0$. For each fixed error tolerance, at most a bounded number of exceptional indices occur in any dyadic block. Section 7 also gives the corresponding exterior limit of the Fekete polynomials.
- **Endpoint.** Section 8 constructs a curve with $O(N^{-2})$ error in $L^1$ for which both coefficient tests hold but convergence fails. At every $p\ge1$, the little-$o$ approximation condition suffices under the regularity assumptions of Theorem 3.

## Status

AI-assisted research manuscript, December 2026. The results are presented for independent scrutiny. No journal acceptance, external peer review or formal verification is claimed. The finite calculations in [verify.py](verify.py) are supplementary. The paper concerns zero temperature and makes no assertion about the full range of positive finite inverse temperatures.
