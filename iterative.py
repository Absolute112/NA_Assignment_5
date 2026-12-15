import numpy as np

BIG = 1e100   # past this the iteration has clearly blown up


def check_system(A, b, x0, tol, max_iter):
    """Check the inputs for jacobi and gauss_seidel.

    Parameters:
        A: square matrix
        b: right-hand side, same length as A
        x0: starting guess, or None to start from zeros
        tol: stopping tolerance (positive)
        max_iter: max number of iterations (positive whole number)
    Returns:
        A, b, x0 as float arrays
    Raises:
        ValueError if A isn't square, b or x0 is the wrong size, tol or
        max_iter don't make sense, or there's a 0 on the diagonal (says which row)
    Example:
        A, b, x = check_system([[2, 1], [1, 3]], [3, 4], None, 1e-8, 100)
        # x is [0, 0]
    """
    A = np.array(A, dtype=float)   # floats, otherwise int matrices get rounded
    b = np.array(b, dtype=float)
    n = len(A)

    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError(f"A needs to be square, got shape {A.shape}")
    if len(b) != n:
        raise ValueError(f"b has {len(b)} entries but A is {n}x{n}")

    if x0 is None:
        x0 = np.zeros(n)
    else:
        x0 = np.array(x0, dtype=float)
        if len(x0) != n:
            raise ValueError(f"x0 has {len(x0)} entries but A is {n}x{n}")

    if tol <= 0:
        raise ValueError("tol has to be positive")
    if not isinstance(max_iter, int) or max_iter < 1:
        raise ValueError("max_iter has to be a positive whole number")

    for i in range(n):
        if A[i, i] == 0:
            raise ValueError(f"row {i + 1} has a 0 on the diagonal, try swapping it with another row")

    return A, b, x0


def rel_change(new, old):
    """||new - old||_inf / ||new||_inf, the stopping test from the sheet.

    Parameters:
        new, old: the last two iterates
    Returns:
        the relative change (just the plain change if new is all zeros)
    Raises:
        nothing
    Example:
        rel_change(np.array([2.0]), np.array([1.0]))   # 0.5
    """
    diff = np.max(np.abs(new - old))
    size = np.max(np.abs(new))
    if size == 0:
        return diff
    return diff / size


def jacobi(A, b, x0=None, tol=1e-8, max_iter=1000):
    """Solve Ax = b with Jacobi (B&F Algorithm 7.1).

    Every new value only uses the previous iterate:
        x_i(k) = (b_i - sum_{j != i} a_ij x_j(k-1)) / a_ii
    Stops when ||x(k) - x(k-1)||_inf / ||x(k)||_inf < tol.

    Parameters:
        A: square matrix, no zeros on the diagonal
        b: right-hand side
        x0: starting guess (zeros if not given)
        tol: stopping tolerance, default 1e-8
        max_iter: max iterations, default 1000
    Returns:
        dict with
            "x": final iterate
            "iterations": how many iterations it did
            "converged": True / False (False if it hit max_iter or blew up)
            "history": every iterate, starting with x0
    Raises:
        ValueError if A isn't square, sizes don't match, or there's a
        0 on the diagonal (says which row)
    Example:
        out = jacobi([[4, 1], [2, 5]], [5, 7])
        out["x"]           # about [1, 1]
        out["converged"]   # True
    """
    A, b, x = check_system(A, b, x0, tol, max_iter)
    d = np.diag(A)
    rest = A - np.diag(d)   # everything except the diagonal

    history = [x.copy()]
    converged = False

    for k in range(1, max_iter + 1):
        # whole new vector at once, so only old values get used
        new_x = (b - rest @ x) / d
        history.append(new_x)

        if np.max(np.abs(new_x)) > BIG:
            x = new_x
            break

        done = rel_change(new_x, x) < tol
        x = new_x
        if done:
            converged = True
            break

    return {"x": x, "iterations": k, "converged": converged, "history": history}


def gauss_seidel(A, b, x0=None, tol=1e-8, max_iter=1000):
    """Solve Ax = b with Gauss-Seidel (B&F Algorithm 7.2).

    Like Jacobi, but each new value gets used straight away:
        x_i(k) = (b_i - sum_{j < i} a_ij x_j(k) - sum_{j > i} a_ij x_j(k-1)) / a_ii
    Stops when ||x(k) - x(k-1)||_inf / ||x(k)||_inf < tol.

    Parameters:
        A: square matrix, no zeros on the diagonal
        b: right-hand side
        x0: starting guess (zeros if not given)
        tol: stopping tolerance, default 1e-8
        max_iter: max iterations, default 1000
    Returns:
        dict with
            "x": final iterate
            "iterations": how many iterations it did
            "converged": True / False (False if it hit max_iter or blew up)
            "history": every iterate, starting with x0
    Raises:
        ValueError if A isn't square, sizes don't match, or there's a
        0 on the diagonal (says which row)
    Example:
        out = gauss_seidel([[4, 1], [2, 5]], [5, 7])
        out["x"]            # about [1, 1]
        out["iterations"]   # fewer than jacobi here
    """
    A, b, x = check_system(A, b, x0, tol, max_iter)
    n = len(b)

    history = [x.copy()]
    converged = False

    for k in range(1, max_iter + 1):
        old = x.copy()
        # x gets overwritten row by row, so x[:i] is already the new stuff
        for i in range(n):
            s = A[i, :i] @ x[:i] + A[i, i + 1:] @ old[i + 1:]
            x[i] = (b[i] - s) / A[i, i]
        history.append(x.copy())

        if np.max(np.abs(x)) > BIG:
            break
        if rel_change(x, old) < tol:
            converged = True
            break

    return {"x": x, "iterations": k, "converged": converged, "history": history}


def is_strictly_diagonally_dominant(A):
    """Return True if |a_ii| > sum_{j != i} |a_ij| for every row i.

    Parameters:
        A: square matrix
    Returns:
        True or False
    Raises:
        ValueError if A isn't square
    Example:
        is_strictly_diagonally_dominant([[4, 1], [2, 5]])   # True
        is_strictly_diagonally_dominant([[1, 2], [3, 4]])   # False
    """
    A = np.abs(np.array(A, dtype=float))
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError(f"A needs to be square, got shape {A.shape}")

    for i in range(len(A)):
        others = A[i].sum() - A[i, i]
        if A[i, i] <= others:
            return False
    return True


def spectral_radii(A):
    """Return (rho(T_J), rho(T_G)) for the matrix A.

    Split A = D - L - U, then
        T_J = D^-1 (L + U)
        T_G = (D - L)^-1 U
    No numpy.linalg.inv: for T_J we just divide each row by a_ii, and for
    T_G we do forward substitution since D - L is lower triangular.
    The eigenvalues come from numpy.linalg.eigvals.

    Parameters:
        A: square matrix, no zeros on the diagonal
    Returns:
        (rho_J, rho_G)
    Raises:
        ValueError if A isn't square or has a 0 on the diagonal
    Example:
        spectral_radii([[4, 1], [2, 5]])   # (0.316..., 0.1)
    """
    A = np.array(A, dtype=float)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError(f"A needs to be square, got shape {A.shape}")
    n = len(A)
    d = np.diag(A)
    for i in range(n):
        if d[i] == 0:
            raise ValueError(f"row {i + 1} has a 0 on the diagonal")

    # careful with signs: L and U are MINUS the lower and upper parts of A
    L = -np.tril(A, -1)
    U = -np.triu(A, 1)

    T_J = (L + U) / d[:, None]

    # (D - L) T_G = U, solved one row at a time from the top
    DL = np.diag(d) - L
    T_G = np.zeros((n, n))
    for i in range(n):
        T_G[i] = (U[i] - DL[i, :i] @ T_G[:i]) / DL[i, i]

    # eigenvalues can be complex, so take abs before the max
    rho_J = max(abs(np.linalg.eigvals(T_J)))
    rho_G = max(abs(np.linalg.eigvals(T_G)))
    return float(rho_J), float(rho_G)


def test_reorder(a, b, x0, tol, max_iter):
    """Run Test (ii) on the four equations from Test (i).
    Parameters: a is the 4 by 4 matrix, b is the right side,
    x0 is the first guess, tol is the tolerance, and max_iter is the step limit.
    Returns: None. The results are printed.
    Raises: ValueError for bad solver inputs or a system with the wrong size.
    Raises: AssertionError if either method reports convergence after reordering.
    Example: test_reorder(a, b, np.zeros(4), 1e-8, 1000)
    """
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.shape != (4, 4) or b.shape != (4,): raise ValueError("This test needs four equations with four unknowns.")
    order = [2, 0, 3, 1]
    new_a = a[order]
    new_b = b[order]
    print("Test (ii) - Same equations, reordered")
    print("Reordered equations: 3, 1, 4, 2")
    print("Reordered A:", new_a, sep="\n")
    print("Reordered b:", new_b)
    for name, matrix in [("Original", a), ("Reordered", new_a)]:
        dom = is_strictly_diagonally_dominant(matrix)
        jac_rho, gs_rho = spectral_radii(matrix)
        print(f"{name}: strictly diagonally dominant = {dom}")
        print(f"  Jacobi radius = {jac_rho:.5f}, Gauss-Seidel radius = {gs_rho:.5f}")
    for name, solve in [("Jacobi", jacobi), ("Gauss-Seidel", gauss_seidel)]:
        result = solve(new_a, new_b, np.copy(x0), tol, max_iter)
        print(f"{name}: converged = {result['converged']}, iterations = {result['iterations']}")
        if result["converged"]: raise AssertionError(f"{name} should diverge for the reordered equations.")

if __name__ == "__main__":
    # small sanity check, the answer is [1, 1]
    A = [[4, 1], [2, 5]]
    b = [5, 7]
    out = jacobi(A, b)
    print("Jacobi:", out["x"], "in", out["iterations"], "iterations, converged:", out["converged"])
    out = gauss_seidel(A, b)
    print("Gauss-Seidel:", out["x"], "in", out["iterations"], "iterations, converged:", out["converged"])
    print("diagonally dominant?", is_strictly_diagonally_dominant(A))
    print("spectral radii:", spectral_radii(A))
    # making sure bad inputs give a proper error
    for bad_A, bad_b in [([[1, 2, 3], [4, 5, 6]], [1, 2]),([[1, 2], [3, 4]], [1, 2, 3]),([[2, 1], [1, 0]], [1, 1])]:
        try:
            jacobi(bad_A, bad_b)
        except ValueError as e:
            print("error:", e)

    # tests (i), (ii) and (iii) go below
    
    
    # Test (i)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from pathlib import Path

    print("\nTest (i)")
    a = np.array([[8, -2, 1, 0], [-1, 7, -2, 1], [2, -1, 9, -3], [0, 1, -2, 6]], dtype=float)
    b = np.array([12, -11, 18, 1], dtype=float)
    exact = np.array([1, -1, 2, 1])
    print("Diagonally dominant:", is_strictly_diagonally_dominant(a))

    rho_J, rho_G = spectral_radii(a)
    jac = jacobi(a, b, np.zeros(4), 1e-8, 1000)
    gs = gauss_seidel(a, b, np.zeros(4), 1e-8, 1000)

    # error of every iterate compared to the exact answer
    jac_err = [np.max(np.abs(x - exact)) for x in jac["history"]]
    gs_err = [np.max(np.abs(x - exact)) for x in gs["history"]]

    # slope of log10(error) vs k, leaving out the first 2 iterations
    # since the line isn't straight yet at the start
    jac_slope = np.polyfit(range(2, len(jac_err)), np.log10(jac_err[2:]), 1)[0]
    gs_slope = np.polyfit(range(2, len(gs_err)), np.log10(gs_err[2:]), 1)[0]

    print("\nJacobi")
    print("Iterations:", jac["iterations"])
    print("Final x:", jac["x"])
    print("Spectral radius:", rho_J, "  log10:", np.log10(rho_J))
    print("Measured slope:", jac_slope)

    print("\nGauss-Seidel")
    print("Iterations:", gs["iterations"])
    print("Final x:", gs["x"])
    print("Spectral radius:", rho_G, "  log10:", np.log10(rho_G))
    print("Measured slope:", gs_slope)

    print("\nGauss-Seidel needed", round(jac["iterations"] / gs["iterations"], 1), "times fewer iterations")

    plt.figure(figsize=(8, 5))
    plt.semilogy(jac_err, "o-", label="Jacobi")
    plt.semilogy(gs_err, "o-", label="Gauss-Seidel")
    plt.xlabel("Iteration k")
    plt.ylabel("Error ||x(k) - x|| (inf norm, no units)")
    plt.title("Error vs iteration")
    plt.grid(True, alpha=0.3)
    plt.legend()
    folder = Path(__file__).parent / "figures"
    folder.mkdir(exist_ok=True)
    plt.savefig(folder / "error_plot.png", dpi=200)
    plt.close()
    print("Saved figures/error_plot.png\n")
    
    
    
    # Test (ii)
    test_reorder(a, b, np.zeros(4), 1e-8, 1000)
    
    
    

    # Test (iii)
    print("\nTest (iii)")

    A1 = np.array([[1, 2, -2],
                   [1, 1, 1],
                   [2, 2, 1]])

    A2 = np.array([[2, -1, 1],
                   [2, 2, 2],
                   [-1, -1, 2]])

    x = np.array([1, 2, 3])

    b1 = A1 @ x
    b2 = A2 @ x

    x0 = np.zeros(3)
    tol = 1e-8
    max_iter = 1000

    print("\nMatrix A1")
    print("b1:", b1)
    print("Diagonally dominant:", is_strictly_diagonally_dominant(A1))

    rho_J, rho_G = spectral_radii(A1)

    print("\nJacobi Method")
    out = jacobi(A1, b1, x0, tol, max_iter)
    print("Spectral radius:", rho_J)
    print("Converged:", out["converged"])
    print("Iterations:", out["iterations"])
    print("Final x:", out["x"])

    print("\nGauss-Seidel Method")
    out = gauss_seidel(A1, b1, x0, tol, max_iter)
    print("Spectral radius:", rho_G)
    print("Converged:", out["converged"])
    print("Iterations:", out["iterations"])
    print("Final x:", out["x"])

    print("\nMatrix A2")
    print("b2:", b2)
    print("Diagonally dominant:", is_strictly_diagonally_dominant(A2))

    rho_J, rho_G = spectral_radii(A2)

    print("\nJacobi Method")
    out = jacobi(A2, b2, x0, tol, max_iter)
    print("Spectral radius:", rho_J)
    print("Converged:", out["converged"])
    print("Iterations:", out["iterations"])
    print("Final x:", out["x"])

    print("\nGauss-Seidel Method")
    out = gauss_seidel(A2, b2, x0, tol, max_iter)
    print("Spectral radius:", rho_G)
    print("Converged:", out["converged"])
    print("Iterations:", out["iterations"])
    print("Final x:", out["x"])