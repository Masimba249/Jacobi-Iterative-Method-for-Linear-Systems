# Jacobi Iterative Method for Linear Systems

A short Numerical Analysis paper (about 1,500–2,000 words) on the **Jacobi iterative method** for solving systems of linear equations **Ax = b**. It covers the history of the method, its mathematical definition, how to apply it by hand, worked examples solved both analytically and numerically in MATLAB, and a closing discussion of convergence and error.

---

## Table of Contents

- [Project Files](#project-files)
- [Paper Structure](#paper-structure)
- [The Method at a Glance](#the-method-at-a-glance)
- [Worked Examples](#worked-examples)
- [MATLAB Implementation](#matlab-implementation)
- [Results in Pictures](#results-in-pictures)
- [Error Analysis Summary](#error-analysis-summary)
- [How to Run](#how-to-run)
- [References](#references)
- [License](#license)

---

## Project Files

| File | Purpose |
|---|---|
| [jacobi.m](jacobi.m) | The Jacobi solver function. |
| [main.m](main.m) | Runs all the worked examples, compares each with MATLAB's exact solution `A\b`, prints the spectral radius, and saves the convergence plot. |
| [figures/](figures/) | Result images produced by `main.m`: iteration tables, iterate plots, convergence and divergence plots, and a summary table. |

---

## Paper Structure

| Section | Contents |
|---|---|
| **Abstract** | Written last; summarises the method, the examples and the main findings. |
| **1. Introduction** | History: Carl Gustav Jacob Jacobi (1845) and why iterative methods matter for large, sparse systems. |
| **2. About the Topic** | The mathematical definition (matrix splitting `A = D + L + U`), the update formula, the stopping criteria, and the convergence conditions. |
| **3. Practical Questions** *(main part)* | Two or more examples, each solved **analytically** (exact solution plus hand iterations) and **numerically** (MATLAB code and output). |
| **4. Conclusion** | What the examples show, error analysis, and how Jacobi compares with Gauss–Seidel. |
| **References** | Textbooks and papers cited in the paper. |

---

## The Method at a Glance

Split the coefficient matrix into its diagonal **D**, strictly lower part **L**, and strictly upper part **U**:

```
A = D + L + U
```

Then `Ax = b` becomes `Dx = b − (L + U)x`, which gives the iteration

```
x^(k+1) = D⁻¹ ( b − (L + U) x^(k) )
```

Written for each component:

```
x_i^(k+1) = ( b_i − Σ_{j≠i} a_ij · x_j^(k) ) / a_ii ,   i = 1, …, n
```

Each new component uses **only values from the previous iteration**, so all components can be updated independently. This makes the method easy to run in parallel.

**Iteration matrix:** `T_J = −D⁻¹(L + U)`

**Convergence:**
- The iteration converges for any starting vector **if and only if** the spectral radius `ρ(T_J) < 1`.
- A sufficient condition that is easy to check: **A is strictly diagonally dominant by rows**, i.e. `|a_ii| > Σ_{j≠i} |a_ij|` for every row.

**Stopping criterion used here:** `‖x^(k+1) − x^(k)‖∞ < tol` (with `tol = 1e-6`), or a maximum number of iterations.

---

## Worked Examples

### Example 1: 3×3 diagonally dominant system

```
 4x₁ −  x₂ +  x₃ =   7
 4x₁ − 8x₂ +  x₃ = −21
−2x₁ +  x₂ + 5x₃ =  15
```

**Analytical solution:** Gaussian elimination (or Cramer's rule) gives **x = (2, 4, 3)ᵀ**.

**Jacobi update equations:**

```
x₁ = (7 + x₂ − x₃) / 4
x₂ = (21 + 4x₁ + x₃) / 8
x₃ = (15 + 2x₁ − x₂) / 5
```

Starting from `x⁽⁰⁾ = (1, 2, 2)ᵀ`:

| k | x₁ | x₂ | x₃ | ‖Δx‖∞ |
|---|---|---|---|---|
| 1 | 1.750000 | 3.375000 | 3.000000 | 1.38e+00 |
| 2 | 1.843750 | 3.875000 | 3.025000 | 5.00e−01 |
| 3 | 1.962500 | 3.925000 | 2.962500 | 1.19e−01 |
| 4 | 1.990625 | 3.976563 | 3.000000 | 5.16e−02 |
| … | … | … | … | … |
| 14 | 2.000000 | 4.000000 | 3.000000 | 9.89e−07 |

Converges in **14 iterations** (tol = 1e-6). `‖T_J‖∞ = 0.625 < 1`, so convergence is guaranteed, and the spectral radius is `ρ(T_J) ≈ 0.335`.

![Example 1 iteration table](figures/example1_table.png)

![Example 1 iterates](figures/example1_iterates.png)

### Example 2: 2×2 system with an explicit spectral radius

```
5x₁ + 2x₂ = 12
 x₁ + 4x₂ =  6
```

**Analytical solution:** **x = (2, 1)ᵀ**.

`T_J = [0 −2/5; −1/4 0]` has eigenvalues `λ = ±√0.1`, so `ρ(T_J) ≈ 0.316`. The error shrinks by about this factor every iteration.

From `x⁽⁰⁾ = (0, 0)ᵀ`: (2.4, 1.5) → (1.8, 0.9) → (2.04, 1.05) → (1.98, 0.99) → … → (2, 1) in **14 iterations**. The iterates overshoot and then settle, because the eigenvalues of `T_J` are ±0.316 and the error changes sign at each step.

![Example 2 iterates](figures/example2_iterates.png)

### Example 3: divergence, and how reordering fixes it

```
 x₁ + 2x₂ = 5
3x₁ +  x₂ = 5        exact solution: x = (1, 2)ᵀ
```

In this order `ρ(T_J) = √6 ≈ 2.45 > 1`, and the iterates blow up: (5, 5) → (−5, −10) → (25, 20) → (−35, −70) → …

**Swapping the two equations** makes the matrix strictly diagonally dominant:

```
3x₁ +  x₂ = 5
 x₁ + 2x₂ = 5
```

Now `ρ(T_J) = √(1/6) ≈ 0.408`, and the method converges to (1, 2) in **18 iterations**.

![Example 3 divergence vs convergence](figures/example3_divergence_vs_convergence.png)

![Example 3b iterates](figures/example3b_iterates.png)

---

## MATLAB Implementation

`jacobi.m`

```matlab
function [x, k, err, X] = jacobi(A, b, x0, tol, maxit)
% JACOBI  Solve Ax = b with the Jacobi iterative method.
%   [x, k, err, X] = jacobi(A, b, x0, tol, maxit)
%   x   - approximate solution
%   k   - number of iterations performed
%   err - history of ||x^(k+1) - x^(k)||_inf
%   X   - all iterates, one column per iteration (column 1 = x0)

    if nargin < 4, tol = 1e-6; end
    if nargin < 5, maxit = 500; end

    n   = length(b);
    x   = x0(:);
    b   = b(:);
    err = zeros(maxit, 1);
    X   = zeros(n, maxit + 1);
    X(:, 1) = x;

    if any(diag(A) == 0)
        error('Zero on the diagonal: reorder the equations first.');
    end

    for k = 1:maxit
        xnew = zeros(n, 1);
        for i = 1:n
            idx = [1:i-1, i+1:n];
            xnew(i) = (b(i) - A(i, idx) * x(idx)) / A(i, i);
        end
        err(k) = norm(xnew - x, inf);
        x = xnew;
        X(:, k + 1) = x;
        if err(k) < tol
            err = err(1:k);
            X   = X(:, 1:k + 1);
            return
        end
    end
    err = err(1:k);
    X   = X(:, 1:k + 1);
    warning('Jacobi did not converge in %d iterations.', maxit);
end
```

[main.m](main.m) runs Examples 1, 2, 3a and 3b. For each one it prints the Jacobi solution, the exact solution `A`, the iteration count, the spectral radius `ρ(T_J)` and the true error. It then saves the convergence plot.

## Results in Pictures

All of these images are generated by running `main.m` in MATLAB R2024b and are saved in [figures/](figures/).

**Summary of all examples**

![Summary table](figures/results_summary_table.png)

**Convergence of the three convergent examples**: the error drops in a straight line on a log scale, which shows linear convergence.

![Convergence of all examples](figures/convergence_all.png)

**Spectral radius vs. iterations needed**: convergence happens only when ρ < 1, and a larger ρ means more iterations.

![Spectral radius vs iterations](figures/spectral_radius_vs_iterations.png)

---

## Error Analysis Summary

- **Error recursion:** with `e⁽ᵏ⁾ = x⁽ᵏ⁾ − x*`, we get `e⁽ᵏ⁺¹⁾ = T_J e⁽ᵏ⁾`, so `‖e⁽ᵏ⁾‖ ≤ ‖T_J‖ᵏ ‖e⁽⁰⁾‖`.
- **A posteriori bound:** `‖x⁽ᵏ⁾ − x*‖ ≤ ‖T_J‖ / (1 − ‖T_J‖) · ‖x⁽ᵏ⁾ − x⁽ᵏ⁻¹⁾‖`.
- **Rate:** convergence is linear, with ratio close to `ρ(T_J)`. Roughly `k ≈ log(tol) / log ρ(T_J)` iterations are needed.
- **What the examples show:**
  - A smaller `ρ(T_J)` means faster convergence (Example 2, ρ ≈ 0.32, vs. Example 3, ρ ≈ 0.41).
  - If `ρ(T_J) > 1` the method diverges (Example 3, original row order).
  - Reordering the equations to get diagonal dominance can turn a divergent problem into a convergent one.
  - Gauss–Seidel usually converges about twice as fast on the same systems, but its updates are sequential and harder to run in parallel.

---

## How to Run

1. Install MATLAB (R2016b or later) or GNU Octave.
2. Save `jacobi.m` and `main.m` in the same folder.
3. In the MATLAB command window, run:
   ```matlab
   main
   ```

---

## References

1. Burden, R. L., Faires, J. D., & Burden, A. M. (2016). *Numerical Analysis* (10th ed.). Cengage Learning.
2. Saad, Y. (2003). *Iterative Methods for Sparse Linear Systems* (2nd ed.). SIAM.
3. Golub, G. H., & Van Loan, C. F. (2013). *Matrix Computations* (4th ed.). Johns Hopkins University Press.
4. Varga, R. S. (2000). *Matrix Iterative Analysis* (2nd ed.). Springer.
5. Jacobi, C. G. J. (1845). Ueber eine neue Auflösungsart der bei der Methode der kleinsten Quadrate vorkommenden linearen Gleichungen. *Astronomische Nachrichten*, 22, 297–306.
6. Chapra, S. C., & Canale, R. P. (2015). *Numerical Methods for Engineers* (7th ed.). McGraw-Hill.

---

## License

Distributed under the Eclipse Public License 2.0. See [LICENSE](LICENSE).
