# Assignment 5 Report: Jacobi and Gauss–Seidel

## Group and files

| Member | Name | ERP | Report section(s) | Code |
| --- | --- | --- | --- | --- |
| 1 |  |  | Problem 1: Jacobi, input checks | iterative.py (`jacobi`) |
| 2 |  |  | Problem 1: Gauss–Seidel, dominance, spectral radii | iterative.py (`gauss_seidel`, helpers) |
| 3 |  |  | Test (i) | iterative.py (`__main__`, part i) |
| 4 |Emaan Shahbaz| 31777 | Test (ii) | iterative.py (`__main__`, part ii) |
| 5 | Nayab mahmood |  | Test (iii) | iterative.py (`__main__`, part iii) |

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
| Original (1, 2, 3, 4) | yes | 0.54615 | 0.18094 | converges | converges |
| Reordered (3, 1, 4, 2) | no | 5.80626 | 43.16415 | Diverged after 131 iterations | Diverged after 61 iterations |

*What happened and why: the solution is the same, but the diagonal changes, so T and ρ(T) change.*
Reordering kept the same solution, but it changed the diagonal entries and therefore the iteration matrices, raising both spectral radii above 1 and causing both methods to diverge.

*What should a program do before it starts iterating?*
It should check for zero diagonal entries and strict diagonal dominance, then compute the spectral radius if needed and try reordering the rows to put larger entries on the diagonal if the radius is 1 or more.

---

## Test (iii): Is diagonal dominance necessary? Is Gauss–Seidel always better?

he vector b was chosen so that the exact solution is (1, 2, 3). By multiplying each matrix by the exact solution, we obtained b₁ = (−1, 6, 9) for A1 and b₂ = (3, 12, 3) for A2. Both methods started with an initial guess of (0, 0, 0) and a tolerance of 10⁻⁸.
Matrix	ρ(T_J)	ρ(T_G)	Jacobi	Gauss–Seidel
A1	≈ 0	2	Converged in 4 iterations	Diverged after 322 iterations
A2	1.118034	0.5	Diverged after 1000 iterations	Converged in 34 iterations
For A1, Jacobi converged in 4 iterations and gave the exact solution x = (1, 2, 3). Gauss–Seidel diverged and stopped after 322 iterations because the values exceeded the limit of 10¹⁰⁰. Its final x was approximately (−1.235 × 10¹⁰⁰, 1.236 × 10¹⁰⁰, −2.563 × 10⁹⁷).

For A2, Jacobi diverged and reached the maximum limit of 1000 iterations. Its final x was approximately (−6.272 × 10⁴⁸, −2.281 × 10⁴⁸, −5.132 × 10⁴⁸). Gauss–Seidel converged in 34 iterations and gave x = (1.00000001, 1.99999999, 3), which is very close to the exact solution.

(a) Diagonal dominance

Neither A1 nor A2 is diagonally dominant. However, Jacobi converged for A1 and Gauss–Seidel converged for A2. This shows that strict diagonal dominance is a sufficient condition but not a necessary condition for convergence.

(b) Which method to choose

Gauss–Seidel is not always better than Jacobi. For A1, Jacobi converged while Gauss–Seidel diverged. For A2, the opposite happened. Therefore, we should check the spectral radius of both methods before choosing one. If the spectral radius is less than 1, the method is guaranteed to converge for any initial guess.

## Limitations

- *Each member adds one bullet for something their part doesn't handle well.*

## AI Usage Declaration

| Tool used | Which part of the assignment | Nature of the assistance (be specific) | Est. % of that part AI-assisted |
| --- | --- | --- | --- |
|  |  |  |  |
