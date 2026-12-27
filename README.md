# Accessory-Constant Varieties, Fixed-Row Degrees, and Spectral Curves of Higher Elliptic Picard Equations

**Alexander J. D. Russell** · [ORCID 0009-0005-1759-4460](https://orcid.org/0009-0005-1759-4460) · Version 1.0.0 · Zenodo DOI: [10.5281/zenodo.25690228](https://doi.org/10.5281/zenodo.25690228)

[Read the paper (PDF)](paper/picard12.pdf) · [LaTeX source](paper/picard12.tex) · [Symbolic verification scripts](code/) · [Citation metadata](ZENODO_METADATA.json)

## Main Results

In sections XXXVII and XXXVIII of *Sur quelques applications des fonctions elliptiques* (1877 to 1882), Charles Hermite posed the problem of determining the accessory constants for which a monic order-$n$ ($n \ge 3$) linear differential operator $L = D^n + \sum_{i=1}^n q_i D^{n-i}$ with elliptic coefficients has only meromorphic solutions on $\mathbb{C}$, both in his general unipolar family with $n$ simple apparent singularities and in his apparent-singularity-free Lame-type specialization ($q_1 = 0$, one pole of order at most $i$ in $q_i$). Answering Question 12 of *Forgotten Open Questions II*, we establish five main theorems:

1. **General theta parametrization and Hermite's unipolar family (Theorem 1.1):** For arbitrary pole divisors $\sum_{p \in \mathcal{P}} m_p[p]$ and arbitrary (including non-semisimple) period monodromy, every elliptic Picard operator with at most $n \sum_p m_p$ apparent singularities is given explicitly by a closed-form Jordan-centralizer $\sigma$-interpolant. Hermite's first family with $n$ fixed distinct nonzero apparent zeros is isomorphic to $\mathbb{A}^n$ via an explicit determinantal polynomial map of ordinary projective degree $n!$.
2. **Fixed-row Picard varieties, pure dimension, and exact degree $B_*$ (Theorem 1.2):** For arbitrary nonempty distinct marks $\mathcal{P}$ and fixed integral indicial rows $s_p$ with $\sum_p w(s_p) = 0$, the apparent-singularity-free Picard locus $V(s)$ is Zariski closed, nonempty, pure $d$-dimensional ($d = n$ for free $b_1$, $d = n-1$ for fixed $b_1$), and finite and dominant over $\mathbb{A}_b^d$ with covering degree equal to ordinary projective degree on every component, and total degree equal to the strictly positive balanced interlacing array count $B_*$ (the Kostka number $K_{\lambda, (m^n)}$ in the normalized one-pole case). Whenever $B_* = 1$, $V(s) \cong \mathbb{A}_b^d$.
3. **Unrestricted normalized one-pole union $\mathcal{U}_n$ (Theorem 1.3):** Admissible one-pole rows are in bijection with pairs $(m, \lambda)$ where $m \ge 0$ and $\lambda$ partitions $nm$ into at most $n-1$ parts. The union $\mathcal{U}_n$ is closed and locally finite in the analytic topology, nonconstructible in the Zariski topology, and Zariski dense in $\mathbb{A}^{D_n}$.
4. **Stationary Gel'fand-Dickey / KP spectral curves (Theorem 1.4):** On every irreducible component $Y \subset V(s)$, generic joint rank $1$ is equivalent to $b_n$-translation invariance ($\partial_{b_n} F_Y = 0$), producing a canonical tangential elliptic cover $X \to E$ of exact degree $\sum_{p \in \mathcal{P}} \sum_{j=0}^{n-1} (\tilde{s}_{p,j}^2 - j^2)/(2n)$, together with an explicit trace-radical normalization and genus formula; higher joint rank gives trivial normalized Wronskian determinant.
5. **Explicit classifications, reducible splits, Galois obstructions, and higher-genus curves (Theorem 1.5):** Complete classifications for $n = 3$ ($k \le 4$, including an $A_5/S_5$ Galois obstruction to radical formulas in $(b_2, b_3)$), the $m = 1$ polynomial upper-bound graphs and complete hook family of degree $n-1$ for all $n \ge 3$, the unconditional $2 + 5 = 7$ split at $n = 4$ row $(-2,0,3,5)$, the unconditional $16 + 8 = 24$ split at $n = 5$ row $(-2,0,2,4,6)$ with an explicit commuting order-$4$ operator on the smooth branch, an explicit order-$5$ rank-$1$ genus-$2$ spectral curve, and a two-pole illustration of mark-dependent component splitting.

## Reproducing the Independent Symbolic Sanity Checks

Every theorem, proposition, and lemma in `paper/picard12.pdf` is proved analytically and algebraically in full in the text without reliance on machine computation. As an independent sanity check, all symbolic expansions, Jacobi $H, \Theta, \mathrm{sn}$ identities (to 80 decimal digits), order-$3$ Hessenberg polynomials and Galois discriminants, order-$4$ and order-$5$ Schur-complement splittings, the commuting identity $[Q_4, Q_5] = 0$, and the order-$5$ genus-$2$ spectral curve can be re-executed with Python 3, SymPy, and mpmath:

```bash
cd code
for f in audit_A123.py audit_C12.py check1_low_orders.py check2_fifth_split.py          check3_unipolar_nolog.py check4_extra.py check5_proj_and_n5.py          check7_fast.py check8_bprime_and_n56.py check9_fix_bprime_and_split.py          check11_m18.py; do
  python3 "$f"
done
```

## Verification Scope

All theorems and explicit classifications in `paper/picard12.pdf` are proved by hand in full without computer dependence. The eleven Python/SymPy/mpmath scripts in `code/` independently re-verify the symbolic polynomial identities, Schur-complement factorizations, Galois discriminants, commuting differential operators, and 80-digit Jacobi theta identities appearing in Sections 2 and 7.

## Acknowledgements and Use of Automated Tools

The author directed the investigation, proof design, and verification and takes full responsibility for the mathematical content. Large language models and automated reasoning tools were used to assist with proof search, symbolic sanity checks, and manuscript drafting. All algebraic derivations, analytic estimates, and supplementary symbolic scripts were independently verified by the author.

## License

Dual license: CC-BY-4.0 for the manuscript and explanatory prose; MIT (see [LICENSE-CODE.txt](LICENSE-CODE.txt)) for the supplementary Python verification scripts.
