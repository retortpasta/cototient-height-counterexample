# The cototient conjecture for zero-diagonal Hessenberg matrices

**Yusuke Saito** · Preprint · December 4, 2026

[Paper (PDF)](paper/main.pdf) · [日本語](README.ja.md) · [LaTeX source](paper/main.tex)

Conjecture 11 in Steven E. Thornton's Characteristic Polynomial Database first fails in order **eight**. The proposed maximum is 96. The exact maximum is **100**, attained by precisely **243** matrices. The conjecture underestimates the maximum at every order from eight onward.

## The question

Consider all square matrices of order $n$ with a zero diagonal, ones immediately below it, zeros farther below it, and arbitrary entries in $\{0,1,2\}$ above it. Write $H_n$ for the largest absolute coefficient appearing in any of their characteristic polynomials $\det(xI-M)$. Conjecture 11 proposes $H_n=c_{n-2}$, where $c_k$ is the least positive integer $m$ such that $m-\varphi(m)=2^k$. The database lists orders two through seven. [Original conjecture (2018)](https://github.com/BohemianMatrices/BohemianMatrices/blob/e0ef047776daf473f7cfaa815478db289ba4f47d/cpdb.md#L173-L176) · [Matrix family and historical data](https://www.bohemianmatrices.com/cpdb/upperhessenberg/uh_1_subdiag_0_diag_0_1_2) · [OEIS A058764](https://oeis.org/A058764)

| Order | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Proposed maximum | 2 | 4 | 6 | 12 | 24 | 48 | 96 | 192 | 384 |
| Exact maximum | 2 | 4 | 6 | 12 | 24 | 48 | **100** | **246** | **488** |

## Where the extra four come from

Take the order-eight matrix with 2 on its first, second and sixth superdiagonals and 0 elsewhere above the diagonal. Its characteristic polynomial is

$$
x^8-14x^6-12x^5+60x^4+80x^3-56x^2-100x-8.
$$

In the determinant expansion, the linear coefficient comes from decompositions of eight positions into consecutive blocks with exactly one singleton. A singleton contributes $x$. Every other block with nonzero weight contributes $-2$. Two orderings of block lengths $(1,7)$ contribute $-4$ in total, and twelve orderings of $(1,2,2,3)$ contribute $-96$. Bounding the positive and negative contributions to each coefficient separately proves that 100 is optimal. The five circled entries below can be chosen independently from $\{0,1,2\}$ and give all $3^5=243$ maximizers.

![An extremal matrix with five free entries marked, alongside the block decompositions giving its linear coefficient.](assets/witness.png)

For $8\le n\le399$, the same three superdiagonals give a coefficient exceeding $3\cdot2^{n-3}$ by an exact recurrence. For $n\ge400$, a second family with two nonzero superdiagonals satisfies $H_n\ge (65/32)^n/(3(n+1))$. Together these prove $H_n>3\cdot2^{n-3}\ge c_{n-2}$ for every $n\ge8$, and $H_n/c_{n-2}\to\infty$. Exact values of $H_n$ are established here through order ten.

## Reproduce the checks

Run from the repository root with Python 3 and a C++17 compiler.

```sh
python3 verify.py
c++ -O2 -std=c++17 -Wall -Wextra -pedantic verify_extrema.cpp -o /tmp/verify-extrema
/tmp/verify-extrema
```

The Python check expands the order-eight determinant directly over permutations, verifies the cototient entries and the sharp height bounds through order ten, and checks the finite range and the inequalities used for the infinite range. The independent C++ check computes the extrema of each coefficient through order eight over the binary corners and verifies all 243 ternary maximizers. To rebuild the paper, run `pdflatex main.tex` twice from `paper/`. To regenerate the illustration, run `python3 assets/draw_witness.py` with Matplotlib installed.

[MIT license for code](LICENSE) · [CC BY 4.0 for the paper, explanatory text and figure](LICENSE-docs)
