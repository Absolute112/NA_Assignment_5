# Assignment 5 Report: Jacobi and Gauss–Seidel

## Group and files

| Member | Name | ERP | Report section(s) | Code |
| --- | --- | --- | --- | --- |
| 1 |  |  | Problem 1: Jacobi, input checks | iterative.py (`jacobi`) |
| 2 |  |  | Problem 1: Gauss–Seidel, dominance, spectral radii | iterative.py (`gauss_seidel`, helpers) |
| 3 |  |  | Test (i) | iterative.py (`__main__`, part i) |
| 4 |  |  | Test (ii) | iterative.py (`__main__`, part ii) |
| 5 |  |  | Test (iii) | iterative.py (`__main__`, part iii) |

Files: `iterative.py`, `figures/error_plot.png` and this report. Run `python iterative.py` to get every number and the plot.

---

## Problem 1: Jacobi and Gauss–Seidel

*Members 1 and 2. A few sentences on how each solver works and how they differ.*

- **Jacobi:** *each new component only uses the old iterate. Mention whether it's vectorised.*
- **Gauss–Seidel:** *uses new values as soon as they're computed, so it loops over the rows.*
- **Stopping rule:** stops when ‖x⁽ᵏ⁾ − x⁽ᵏ⁻¹⁾‖∞ / ‖x⁽ᵏ⁾‖∞ < tol.
- **Input checks:** *what raises a ValueError (non-square A, size mismatch, zero on the diagonal, and which row it reports).*
- **Divergence:** *what happens when it doesn't converge (stops at max_iter or when values blow up, converged = False).*
- **Helpers:** *how `is_strictly_diagonally_dominant` and `spectral_radii` work (how T_J and T_G are built).*

---

## Test (i): A well-behaved system

Both methods start from x⁽⁰⁾ = 0 with tol = 1e-8. The exact solution is (1, −1, 2, 1).

| Method | Iterations | Final x | ρ(T) | log₁₀ ρ(T) | Measured slope |
| --- | --- | --- | --- | --- | --- |
| Jacobi |  |  |  |  |  |
| Gauss–Seidel |  |  |  |  |  |

![Error against iteration](figures/error_plot.png)

*How the slopes were measured (which iterations were fitted), and how closely they match log₁₀ ρ(T).*

*Which method is faster and by how much? Compare the iteration counts and connect the ratio to the ratio of the slopes.*

---

## Test (ii): Same equations, different order

Equations reordered as 3, 1, 4, 2 (rows of A and entries of b).

| Ordering | Strictly diagonally dominant? | ρ(T_J) | ρ(T_G) | Jacobi | Gauss–Seidel |
| --- | --- | --- | --- | --- | --- |
| Original (1, 2, 3, 4) |  |  |  |  |  |
| Reordered (3, 1, 4, 2) |  |  |  |  |  |

*What happened and why: the solution is the same, but the diagonal changes, so T and ρ(T) change.*

*What should a program do before it starts iterating?*

---

## Test (iii): Is diagonal dominance necessary? Is Gauss–Seidel always better?

b was chosen so the exact solution is (1, 2, 3): b₁ = (−1, 6, 9) for A1 and b₂ = (3, 12, 3) for A2.

| Matrix | ρ(T_J) | ρ(T_G) | Jacobi | Gauss–Seidel |
| --- | --- | --- | --- | --- |
| A1 |  |  |  |  |
| A2 |  |  |  |  |

*What each method did on each matrix (converged or diverged, iterations, final x).*

**(a) Diagonal dominance:** *is it necessary for convergence? Use the fact that neither matrix is dominant.*

**(b) Which method to choose:** *is Gauss–Seidel always better? What should you check instead?*

---

## Limitations

- *Each member adds one bullet for something their part doesn't handle well.*

## AI Usage Declaration

| Tool used | Which part of the assignment | Nature of the assistance (be specific) | Est. % of that part AI-assisted |
| --- | --- | --- | --- |
|  |  |  |  |
