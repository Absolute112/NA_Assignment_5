# Assignment 5 Report: Jacobi and Gauss–Seidel

## Group and files

| Member | Name | ERP | Report section(s) | Code |
| --- | --- | --- | --- | --- |
| 1 | Muhammad Rufile | 33465 | Problem 1: Jacobi, input checks | iterative.py (`jacobi`) |
| 2 | Arham Shah | 33459 | Problem 1: Gauss–Seidel, dominance, spectral radii | iterative.py (`gauss_seidel`, helpers) |
| 3 | Abdul Ahad | 33478 | Test (i) | iterative.py (`__main__`, part i) |
| 4 |Emaan Shahbaz| 31777 | Test (ii) | iterative.py (`__main__`, part ii) |
| 5 | Nayab mahmood | 33427 | Test (iii) | iterative.py (`__main__`, part iii) |

Files: `iterative.py`, `figures/error_plot.png` and this report. Run `python iterative.py` to get every number and the plot. 

---

## Problem 1: Jacobi and Gauss–Seidel

Both functions take A, b, x0, tol and max_iter, and return the final x, the number of iterations, whether it converged, and the history of all iterates.

- **Jacobi:** each new value only uses the old iterate, so we work out the whole new vector at once.
- **Gauss–Seidel:** uses the new values straight away, so it goes row by row and updates x as it goes.
- **Stopping:** both stop when ‖x⁽ᵏ⁾ − x⁽ᵏ⁻¹⁾‖∞ / ‖x⁽ᵏ⁾‖∞ < tol.
- **Errors:** a ValueError is raised if A isn't square, the sizes don't match, or there's a 0 on the diagonal (it says which row).
- **Diverging:** if any value goes over 10¹⁰⁰ we stop and return `converged = False`, so it doesn't overflow.
- **Helpers:** `is_strictly_diagonally_dominant` checks each row, and `spectral_radii` builds T_J and T_G and takes the largest |eigenvalue|. We built T_G with forward substitution instead of `numpy.linalg.inv`.

---

## Test (i): A well-behaved system

Both methods start from x⁽⁰⁾ = 0 with tol = 1e-8. The exact solution is (1, −1, 2, 1).

| Method | Iterations | ρ(T) | log₁₀ ρ(T) | Measured slope |
| --- | --- | --- | --- | --- |
| Jacobi | 31 | 0.546 | −0.263 | −0.265 |
| Gauss–Seidel | 13 | 0.181 | −0.742 | −0.746 |

![Error against iteration](figures/error_plot.png)

Both lines are straight on the log plot, since the error gets multiplied by about ρ(T) every iteration. We fitted the slope after skipping the first 2 iterations, and both slopes came out really close to log₁₀ ρ(T).

Gauss–Seidel is faster: 13 iterations vs 31, so about 2.4 times fewer. That's because its ρ is much smaller (0.18 vs 0.55), so it cuts the error down a lot more each step.

---

## Test (ii): Same equations, different order

Equations reordered as 3, 1, 4, 2 (rows of A and entries of b).

| Ordering | Strictly diagonally dominant? | ρ(T_J) | ρ(T_G) | Jacobi | Gauss–Seidel |
| --- | --- | --- | --- | --- | --- |
| Original (1, 2, 3, 4) | yes | 0.54615 | 0.18094 | converges | converges |
| Reordered (3, 1, 4, 2) | no | 5.80626 | 43.16415 | Diverged after 131 iterations | Diverged after 61 iterations |

Reordering kept the same solution, but it changed the diagonal entries and therefore the iteration matrices, raising both spectral radii above 1 and causing both methods to diverge.

**What should a program do before it starts iterating?**
It should check for zero diagonal entries and strict diagonal dominance, then compute the spectral radius if needed and try reordering the rows to put larger entries on the diagonal if the radius is 1 or more.

---

## Test (iii): Is diagonal dominance necessary? Is Gauss–Seidel always better?

The vector b was chosen so that the exact solution is (1, 2, 3). By multiplying each matrix by the exact solution, we obtained b₁ = (−1, 6, 9) for A1 and b₂ = (3, 12, 3) for A2. Both methods started with an initial guess of (0, 0, 0) and a tolerance of 10⁻⁸.

| Matrix | ρ(T_J) | ρ(T_G) | Jacobi | Gauss–Seidel |
| --- | --- | --- | --- | --- |
| A1 | ≈ 0 | 2 | Converged in 4 iterations | Diverged after 322 iterations |
| A2 | 1.118034 | 0.5 | Diverged after 1000 iterations | Converged in 34 iterations |

For A1, Jacobi converged in 4 iterations and gave the exact solution x = (1, 2, 3). Gauss–Seidel diverged and stopped after 322 iterations because the values exceeded the limit of 10¹⁰⁰. Its final x was approximately (−1.235 × 10¹⁰⁰, 1.236 × 10¹⁰⁰, −2.563 × 10⁹⁷).

For A2, Jacobi diverged and reached the maximum limit of 1000 iterations. Its final x was approximately (−6.272 × 10⁴⁸, −2.281 × 10⁴⁸, −5.132 × 10⁴⁸). Gauss–Seidel converged in 34 iterations and gave x = (1.00000001, 1.99999999, 3), which is very close to the exact solution.

**(a) Diagonal dominance**

Neither A1 nor A2 is diagonally dominant. However, Jacobi converged for A1 and Gauss–Seidel converged for A2. This shows that strict diagonal dominance is a sufficient condition but not a necessary condition for convergence.

**(b) Which method to choose**

Gauss–Seidel is not always better than Jacobi. For A1, Jacobi converged while Gauss–Seidel diverged. For A2, the opposite happened. Therefore, we should check the spectral radius of both methods before choosing one. If the spectral radius is less than 1, the method is guaranteed to converge for any initial guess.

## Limitations

- We only call it diverged once a value passes 10¹⁰⁰, so slow divergence (like Jacobi on A2) just runs all 1000 iterations.
- If ρ(T) is close to 1 it converges really slowly and might hit max_iter first.
- The stopping test checks the change between iterates, not the actual error.
- The code doesn't reorder rows itself, so a bad row order (Test (ii)) just diverges.
- Gauss–Seidel loops through rows in Python, so it would be slow for really big systems.

## AI Usage Declaration

| Tool used | Which part of the assignment | Nature of the assistance (be specific) | Est. % of that part AI-assisted |
| --- | --- | --- | --- |
| Claude | Report | Making the report skeleton and format | 70 |
| Claude | Jacobi | My stopping test was very bad and had the function crashing so had some help understading that | 25 |
| Claude | Jacobi | Having some ingsight as to when to stop the convergence test as it diverged for too long | 15 |
|Gemini | Gauss | Had trouble with the splicing of A, so answers came out wrong for the function | 30 |
|Gemini | Gauss | Couldn't fully understand the spectral radii being the largest eigenvalue of T so, understood the concept | 35 |
| ChatGPT | Test 1 | Choosing the points for the slope, as the first few iterations skew the slope | 15 |
| ChatGPT | Test 1 | Refining the plot image | 20 |
|Claude | Test 2 | Just understanding how to properly deal with the divergence case | 10 |
|ChatGPT | Test 3 | Built b wrong few times, so had help in building it | 35 |
| Claude | Report | Making the report readable and formatted correctly | 60 |
