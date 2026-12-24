# Zhi-Wei Sun's OEIS A377224 Conjecture 1: Complete Classification of Zero-Value and Unique-Representation Integers (Conditional on GRH)

**Status:** Complete candidate computer-assisted proof, **conditional on GRH for primitive Dirichlet $L$-functions and all elliptic-curve $L$-functions over $\mathbb{Q}$**. Independent expert audit is welcome. We explicitly assume GRH (not independently proved here), do **not** claim this proof has been kernel-checked in Lean, and make no priority guarantee.

## Main Theorem (OEIS A377224 Conjecture 1)

Let $P(x) = x(5x + 1)/2$ for $x \in \mathbb{Z}$, and let $a(n)$ count the integer triples $(x, y, z) \in \mathbb{Z}^3$ satisfying

$$2P(x) + P(y) + P(z) = n \quad \text{with} \quad P(y) \le P(z)$$

(equivalently, $n = x(5x+1) + \frac{y(5y+1) + z(5z+1)}{2}$ with $y(5y+1) \le z(5z+1)$).

**Theorem (conditional on Dirichlet and elliptic GRH).** For every integer $n \ge 0$:
- **$a(n) = 0$** if and only if $n = 1$;
- **$a(n) = 1$** if and only if $n \in \{0, 2, 3, 5, 7, 14, 16, 19, 37, 43, 58, 61, 79\}$;
- **$a(n) \ge 2$** for every other nonnegative integer $n$.

This covers the **entirety of Conjecture 1** of Zhi-Wei Sun's OEIS entry [A377224](https://oeis.org/A377224) (not its other representation conjectures). The uniqueness classification is strictly stronger than the `Left to Solve` target `oeis-a377224`, which only asks for the zero set ($a(n) > 0$ for all $n \ne 1$).

See [`PROOF.md`](PROOF.md) for the complete mathematical argument.

## Proof Architecture

1. **Orbit-count lower bound (`PROOF.md` §1).**
   Set $t = 20n + 2$ and $f(u, v, w) = u^2 + v^2 + 25w^2$, with $r_f(t)$ counting all signed ordered integral representations. A group of order $16$ (sign flips and swapping $u, v$) acts on the representations, mapping each orbit to at least one distinct triple counted by $a(n)$. Hence
   $$a(n) \ge \frac{r_f(t)}{16},$$
   so **$r_f(t) > 16 \implies a(n) \ge 2$**.

2. **Squarefree analytic tail for $s \ge 2 \times 10^6$ (`PROOF.md` §2, `cert.py`).**
   Using Wang's genus identity $r_f(s) = (r_0(s) + 16b(s))/5$ for $s \equiv 2, 3 \pmod 5$ and the Shimura lift to Cremona `50b1` (`[1, 1, 1, -3, 1]`), the four local squareclass representatives $u \in \{2, 22, 42, 62\}$ give certified Waldspurger constants $d_u < 0.375$ (root sign $+1$ from Wang Lemma 6.6). Combining Chandee's explicit GRH bounds ([arXiv:0906.4177](https://arxiv.org/abs/0906.4177), eq. (19) and Proposition 4.1) with $x = 800, y = 1200$ yields
   $$\log\!\left(\frac{|b(s)|}{\tfrac{3}{4}h(-4s)}\right) < -0.259$$
   at $s = 2 \times 10^6$ with logarithmic slope $B - 1/4 < 0$ ($B < 0.128$). Together with the separate Dirichlet class-number lower bound ($\alpha > 0.485$), this certifies **$r_f(s) > 107 > 16$** for all squarefree $s \ge 2 \times 10^6$ with $s \equiv 2 \pmod 4$ and $s \equiv 2, 3 \pmod 5$.

3. **Uniform square-multiple bound for $k \ge 512$ (`PROOF.md` §3, `finish.py`).**
   Write $t = s k^2$ with $s$ squarefree, $k \ge 1$, $\gcd(k, 10) = 1$. Iterated good-prime Hecke relations give exact multiplicative formulas $r_0(sk^2) = r_0(s) \prod_{p^e \| k} A_p(e)$ and $b(sk^2) = b(s) \prod_{p^e \| k} B_p(e)$. Combining Deligne's bound with exact integer checks for $p \in \{3, 7, 11, 13, 17, 19, 23\}$ and $1 \le e \le 10$ establishes $|B_p(e)| / A_p(e) \le p^{-e/4}$ uniformly. With $E(s) = r_0(s)/5 \ge 12/5$ and $A_p(e) \ge p^e$,
   $$r_f(sk^2) \ge E(s)\, k\, (1 - 4 k^{-1/4}) \ge \tfrac{12}{5} \cdot 512 \cdot (1 - 4 \cdot 512^{-1/4}) > 195.5 > 16$$
   for all $k \ge 512$. *(Note: a minor typographical `k²` in the original draft of `PROOF.md` §3 has been corrected to `k`; the bound still holds comfortably above $16$ at $k = 512$.)*

4. **Exact finite completion (`kernels.cpp`, `kernels_independent.cpp`, `finish.py`).**
   Two independent C++17 programs enumerate all **37** squarefree kernels $s < 2 \times 10^6$ ($s \equiv 2 \pmod 4$, $s \equiv 2, 3 \pmod 5$) with $r_f(s) \le 16$ (`kernels.txt`, `kernels_independent.txt`). Exact integer Hecke products over all odd $1 \le k < 512$ with $5 \nmid k$ and $s k^2 \equiv 2 \pmod{20}$ isolate exactly **19** candidates with $r_f(20n + 2) \le 16$ (all at $k = 1$), whose exact representation counts $a(n)$ are computed directly by `finish.py`.

## Complete List of All 19 Candidates ($r_f(20n + 2) \le 16$)

All candidates occur at $k = 1$ (squarefree $s = 20n + 2$), reproduced verbatim from [`finish.log`](finish.log):

| $n$ | $s = 20n + 2$ | $r_f(s)$ | $a(n)$ | Classification |
| ---: | ---: | ---: | ---: | --- |
| `1` | `22` | `0` | **`0`** | Unique zero |
| `0` | `2` | `4` | **`1`** | Unique representation |
| `2` | `42` | `16` | **`1`** | Unique representation |
| `3` | `62` | `16` | **`1`** | Unique representation |
| `5` | `102` | `8` | **`1`** | Unique representation |
| `7` | `142` | `16` | **`1`** | Unique representation |
| `14` | `282` | `16` | **`1`** | Unique representation |
| `16` | `322` | `16` | **`1`** | Unique representation |
| `19` | `382` | `16` | **`1`** | Unique representation |
| `37` | `742` | `16` | **`1`** | Unique representation |
| `43` | `862` | `16` | **`1`** | Unique representation |
| `58` | `1162` | `16` | **`1`** | Unique representation |
| `61` | `1222` | `16` | **`1`** | Unique representation |
| `79` | `1582` | `16` | **`1`** | Unique representation |
| `4` | `82` | `8` | `2` | $a(n) \ge 2$ |
| `10` | `202` | `8` | `2` | $a(n) \ge 2$ |
| `22` | `442` | `16` | `4` | $a(n) \ge 2$ |
| `23` | `462` | `16` | `2` | $a(n) \ge 2$ |
| `127` | `2542` | `16` | `2` | $a(n) \ge 2$ |

## Repository Contents

| File(s) | Description |
| --- | --- |
| [`PROOF.md`](PROOF.md) | Complete conditional proof draft (with §3 typo `k²` → `k` corrected) |
| `cert.py`, `cert.log` | Outward-rounded `mpmath.iv` certificate for the four reference twists ($u = 2, 22, 42, 62$), Waldspurger constants $d_u < 0.375$, Chandee GRH ratio bound ($< -0.259$ at $2 \times 10^6$), and $r_f$ lower bound ($> 107$) |
| `kernels.cpp`, `kernels.txt` | C++17 enumeration of all 37 squarefree kernels $s < 2 \times 10^6$ with $r_f(s) \le 16$ via $r_2(m) = 4\sum_{d\mid m}\chi_{-4}(d)$ |
| `kernels_independent.cpp`, `kernels_independent.txt` | Independent C++17 enumeration using direct signed-pair counting for $r_2$ (exact match with `kernels.txt`) |
| `finish.py`, `finish.log` | Exact integer prime-power ratio certificate ($p \le 23$, $1 \le e \le 10$), Hecke product sweep for $1 \le k < 512$, and exact $a(n)$ computation on all 19 candidates |
| `github-native.txt` | Prior-art GitHub search log for `A377224` |
| [`oeis-a377224.R1.lean`](oeis-a377224.R1.lean), [`oeis-a377224.R2.lean`](oeis-a377224.R2.lean) | **Third-party** Lean reduction files from `lefttosolve2/open-math-agents` preserved for context — **not** our contribution |

## Reproduction

Requires Python 3 (`sympy`, `mpmath`) and a C++17 compiler:

```bash
python3 cert.py
g++ -O3 -std=c++17 kernels.cpp -o kernels && ./kernels > kernels.out && diff -u kernels.txt kernels.out
g++ -O3 -std=c++17 kernels_independent.cpp -o kernels_independent && ./kernels_independent > kernels_indep.out && diff -u kernels.txt kernels_indep.out
python3 finish.py
```

## Attribution & Prior Art

- **Zhi-Wei Sun**, OEIS [A377224](https://oeis.org/A377224) and [arXiv:2411.14308](https://arxiv.org/abs/2411.14308) (formulation of Conjecture 1).
- **Shilun Wang**, *Sun's conjecture on a certain ternary quadratic form*, [arXiv:2611.14161](https://arxiv.org/abs/2611.14161) (Propositions 2.2, 7.1, 7.2; Corollaries 5.4, 6.2, 7.3; Lemma 6.6 nonvanishing; Theorem 7.4 non-squarefree existence; asymptotic existence). These results are credited to Wang and not claimed as original.
- **Vorrapan Chandee**, *Explicit upper bounds for $L$-functions on the critical line*, [arXiv:0906.4177](https://arxiv.org/abs/0906.4177) (equation (19) and Proposition 4.1).
- **Third-party Lean reductions** preserved from `lefttosolve2/open-math-agents` (not our contribution):
  - `oeis-a377224.R1.lean` (credit `@jared-jasinski`)
  - `oeis-a377224.R2.lean` (credit `@chenran818`)
- **Prior finite checks**: `benjaminsenk/conjectures` commit `05e67f1` (up to $5 \times 10^9$) and `lefttosolve2/open-math-agents` PR #351757 (finite progression up to $2.438 \times 10^9$).
