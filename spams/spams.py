"""Python interface to SPAMS, the SPArse Modeling Software.

All functions work on Fortran-ordered (column-major) numpy arrays of dtype
float32 or float64; one column is one signal. Inputs are never converted or
copied: an array with the wrong dtype or memory order raises a ``TypeError``
(use ``np.asfortranarray(X, dtype=...)``). Sparse inputs must be scipy CSC
matrices or arrays with int32 indices; sparse results are ``scipy.sparse.csc_array``.

The computations release the GIL, so they can run in parallel from several
python threads. ``numThreads=-1`` uses all cores through OpenMP.

The mathematical formulations are only summarized here; see the SPAMS
documentation (http://thoth.inrialpes.fr/people/mairal/spams/) for details.
"""

from collections.abc import Callable
from typing import Any, Literal, overload

import numpy as np
import numpy.typing as npt
import scipy.sparse as ssp

import spams_wrap

type Array = npt.NDArray[np.floating]
type IntArray = npt.NDArray[np.int32]
type SparseCSC = ssp.csc_array | ssp.csc_matrix
type Tree = dict[str, Any]
"""Tree structure: dict with keys ``eta_g``, ``groups``, ``own_variables`` and
``N_own_variables``, as made by :func:`treeOfGroupStruct`."""
type Graph = dict[str, Any]
"""Graph structure: dict with keys ``eta_g``, ``groups`` and ``groups_var``, as
made by :func:`graphOfGroupStruct`."""
type GroupStruct = list[tuple[int, float, list[int], list[int]]]
"""Group structure: list of ``(id, weight, variables, children)`` nodes, as made by
:func:`groupStructOfString`, :func:`readGroupStruct` or :func:`simpleGroupTree`."""


def _append_doc[F: Callable](doc: str) -> Callable[[F], F]:
    """Decorator appending a shared section to the docstring of a function."""
    def deco(f: F) -> F:
        f.__doc__ = (f.__doc__ or "") + doc
        return f
    return deco


def _csc(t: tuple) -> ssp.csc_array:
    """Builds a scipy csc_array from the (indptr, indices, data, shape) tuple of spams_wrap."""
    indptr, indices, data, shape = t
    return ssp.csc_array((data, indices, indptr), shape)


# ---------------------------------------------------------------------------------- linalg

def sort(X: Array, mode: bool = True) -> Array:
    """Returns a sorted copy of the 1-D array ``X``: increasing if ``mode`` is
    True, decreasing otherwise."""
    y = np.copy(X)
    spams_wrap.sort(y, mode)
    return y


def calcAAt(A: SparseCSC) -> Array:
    """Returns ``A @ A.T`` for a sparse CSC matrix ``A``, as a dense array."""
    if A.ndim != 2:
        raise ValueError("calcAAt: not a matrix")
    m = A.shape[0]
    AAt = np.empty((m, m), dtype=A.dtype, order="F")
    spams_wrap.AAt(A, AAt)
    return AAt


def calcXAt(X: Array, A: SparseCSC) -> Array:
    """Returns ``X @ A.T`` for a dense ``X`` and a sparse CSC matrix ``A``."""
    if A.ndim != 2:
        raise ValueError("calcXAt: not a matrix")
    m = X.shape[0]
    n = A.shape[0]
    XAt = np.empty((m, n), dtype=A.dtype, order="F")
    spams_wrap.XAt(A, X, XAt)
    return XAt


def mult(X: Array, Y: Array, transX: bool = False, transY: bool = False) -> Array:
    """Returns the product ``op(X) @ op(Y)``, where ``op`` transposes its argument
    when ``transX`` / ``transY`` is True."""
    m = X.shape[1] if transX else X.shape[0]
    n = Y.shape[0] if transY else Y.shape[1]
    XY = np.empty((m, n), dtype=X.dtype, order="F")
    spams_wrap.mult(X, Y, XY, transX, transY, 1, 0)
    return XY


def calcXY(X: Array, Y: Array) -> Array:
    """Returns ``X @ Y``."""
    return mult(X, Y, False, False)


def calcXYt(X: Array, Y: Array) -> Array:
    """Returns ``X @ Y.T``."""
    return mult(X, Y, False, True)


def calcXtY(X: Array, Y: Array) -> Array:
    """Returns ``X.T @ Y``."""
    return mult(X, Y, True, False)


def bayer(X: Array, offset: int) -> Array:
    """Applies a Bayer mosaic to a copy of ``X``, a flattened square RGB patch
    (three channels of n*n pixels each): only one of the three channels of each
    pixel is kept, the others are set to 0. ``offset`` (0 to 3) selects the
    position of the 2x2 pattern."""
    y = np.copy(X)
    spams_wrap.applyBayerPattern(y, offset)
    return y


def conjGrad(A: Array, b: Array, x0: Array | None = None, tol: float = 1e-10,
             itermax: int | None = None) -> Array:
    """Solves ``A x = b`` for a symmetric positive definite ``A`` with the
    conjugate gradient method.

    Parameters
    ----------
    A, b : the system to solve.
    x0 : starting point (default: zeros).
    tol : stops when the squared norm of the residual ``||b - A x||^2`` is below ``tol``.
    itermax : maximum number of iterations (default: size of ``b``).
    """
    n = A.shape[1]
    x = np.zeros(n, dtype=A.dtype) if x0 is None else np.copy(x0)
    if itermax is None:
        itermax = n
    spams_wrap.conjugateGradient(A, b, x, tol, itermax)
    return x


def invSym(A: Array) -> Array:
    """Returns the inverse of the symmetric matrix ``A``."""
    B = np.copy(A)
    spams_wrap.invSym(B)
    return B


def normalize(A: Array) -> Array:
    """Returns a copy of ``A`` with columns scaled to unit l2-norm."""
    B = np.copy(A)
    spams_wrap.normalize(B)
    return B


# ---------------------------------------------------------------------------------- decomp

# values of the ``mode`` argument of lasso, cd, l1L2BCD, trainDL...
L1COEFFS = spams_wrap.L1COEFFS
"""``min ||x - D alpha||_2^2  s.t.  ||alpha||_1 <= lambda1``"""
L2ERROR = spams_wrap.L2ERROR
"""``min ||alpha||_1  s.t.  ||x - D alpha||_2^2 <= lambda1``"""
PENALTY = spams_wrap.PENALTY
"""``min 0.5 ||x - D alpha||_2^2 + lambda1 ||alpha||_1 + 0.5 lambda2 ||alpha||_2^2``"""
SPARSITY = spams_wrap.SPARSITY
L2ERROR2 = spams_wrap.L2ERROR2
PENALTY2 = spams_wrap.PENALTY2


def sparseProject(U: Array, thrs: float = 1.0, mode: int = 1, lambda1: float = 0.0,
                  lambda2: float = 0.0, lambda3: float = 0.0, pos: bool = False,
                  numThreads: int = -1) -> Array:
    """Projects each column ``u`` of ``U`` onto a sparsity-inducing set.

    ``mode`` selects the problem solved for each column, returning ``v``:

    - 1: ``min ||u - v||_2^2  s.t.  ||v||_1 <= thrs``
    - 2: ``min ||u - v||_2^2  s.t.  ||v||_2^2 + lambda1 ||v||_1 <= thrs``
    - 3: ``min ||u - v||_2^2  s.t.  ||v||_1 + 0.5 lambda1 ||v||_2^2 <= thrs``
    - 4: ``min 0.5 ||u - v||_2^2 + lambda1 ||v||_1  s.t.  ||v||_2^2 <= thrs``
    - 5: ``min 0.5 ||u - v||_2^2 + lambda1 ||v||_1 + lambda2 FL(v) + 0.5 lambda3 ||v||_2^2``
    - 6: ``min ||u - v||_2^2  s.t.  lambda1 ||v||_1 + lambda2 FL(v) + 0.5 lambda3 ||v||_2^2 <= thrs``

    where ``FL`` is the fused-lasso penalty. With ``pos``, ``v`` is constrained to
    be non-negative.
    """
    V = np.empty(U.shape, dtype=U.dtype, order="F")
    spams_wrap.sparseProject(U, V, thrs, mode, lambda1, lambda2, lambda3, pos, numThreads)
    return V


@overload
def lasso(X: Array | SparseCSC, D: Array | None = ..., Q: Array | None = ...,
          q: Array | None = ..., return_reg_path: Literal[False] = False, L: int = ...,
          lambda1: float | None = ..., lambda2: float = ..., mode: int = ..., pos: bool = ...,
          ols: bool = ..., numThreads: int = ..., max_length_path: int = ...,
          verbose: bool = ..., cholesky: bool = ...) -> ssp.csc_array: ...
@overload
def lasso(X: Array | SparseCSC, D: Array | None = ..., Q: Array | None = ...,
          q: Array | None = ..., *, return_reg_path: Literal[True], L: int = ...,
          lambda1: float | None = ..., lambda2: float = ..., mode: int = ..., pos: bool = ...,
          ols: bool = ..., numThreads: int = ..., max_length_path: int = ...,
          verbose: bool = ..., cholesky: bool = ...) -> tuple[ssp.csc_array, Array]: ...
@overload
def lasso(X: Array | SparseCSC, D: Array | None = ..., Q: Array | None = ...,
          q: Array | None = ..., return_reg_path: bool = ..., L: int = ...,
          lambda1: float | None = ..., lambda2: float = ..., mode: int = ..., pos: bool = ...,
          ols: bool = ..., numThreads: int = ..., max_length_path: int = ...,
          verbose: bool = ..., cholesky: bool = ...) -> ssp.csc_array | tuple[ssp.csc_array, Array]: ...
def lasso(X: Array | SparseCSC, D: Array | None = None, Q: Array | None = None,
          q: Array | None = None, return_reg_path: bool = False, L: int = -1,
          lambda1: float | None = None, lambda2: float = 0., mode: int = PENALTY,
          pos: bool = False, ols: bool = False, numThreads: int = -1,
          max_length_path: int = -1, verbose: bool = False,
          cholesky: bool = False) -> ssp.csc_array | tuple[ssp.csc_array, Array]:
    """Sparse coding of the columns of ``X`` on the dictionary ``D`` with the
    LARS / homotopy algorithm.

    For each column ``x`` of ``X``, solves, depending on ``mode``:

    - ``L1COEFFS``: ``min ||x - D alpha||_2^2  s.t.  ||alpha||_1 <= lambda1``
    - ``L2ERROR``: ``min ||alpha||_1  s.t.  ||x - D alpha||_2^2 <= lambda1``
    - ``PENALTY`` (default): ``min 0.5 ||x - D alpha||_2^2 + lambda1 ||alpha||_1 + 0.5 lambda2 ||alpha||_2^2``

    Instead of ``D``, the Gram matrix ``Q = D.T @ D`` and the correlations
    ``q = D.T @ X`` can be given.

    Parameters
    ----------
    X : signals, one per column.
    D : dictionary, one atom per column.
    Q, q : ``D.T @ D`` and ``D.T @ X``, to use instead of ``D``.
    return_reg_path : also return the regularization path (one column only).
    L : maximum number of non-zero coefficients (default: all).
    lambda1, lambda2 : regularization parameters; ``lambda1`` is required.
    mode : one of ``L1COEFFS``, ``L2ERROR``, ``PENALTY``.
    pos : constrain the coefficients to be non-negative.
    ols : re-fit the coefficients by least squares on their support.
    numThreads : number of threads (-1: all cores).
    max_length_path : maximum number of steps of the homotopy (default: 4 * L).
    verbose : print progress.
    cholesky : use a Cholesky decomposition instead of a matrix inversion.

    Returns
    -------
    alpha : sparse coefficients, ``(D.shape[1], X.shape[1])``.
    path : the regularization path, only if ``return_reg_path``.
    """
    if Q is not None:
        if q is None:
            raise ValueError("lasso : q is needed when Q is given")
    elif D is None:
        raise ValueError("lasso : you must give D or Q and q")
    if lambda1 is None:
        raise ValueError("lasso : lambda1 must be defined")
    # L and max_length_path default to -1: their effective values are set in spams.h
    if q is not None:
        x = spams_wrap.lassoQq(X, Q, q, return_reg_path, L, lambda1, lambda2, mode, pos, ols,
                               numThreads, max_length_path, verbose, cholesky)
    else:
        x = spams_wrap.lassoD(X, D, return_reg_path, L, lambda1, lambda2, mode, pos, ols,
                              numThreads, max_length_path, verbose, cholesky)
    if return_reg_path:
        alpha, path = x
        return _csc(alpha), path
    return _csc(x)


def lassoMask(X: Array, D: Array, B: npt.NDArray[np.bool_], L: int = -1,
              lambda1: float | None = None, lambda2: float = 0., mode: int = PENALTY,
              pos: bool = False, numThreads: int = -1,
              verbose: bool = False) -> ssp.csc_array:
    """Like :func:`lasso`, with missing data: only the entries of ``X`` where the
    boolean mask ``B`` (same shape as ``X``) is True are used."""
    if lambda1 is None:
        raise ValueError("lassoMask : lambda1 must be defined")
    return _csc(spams_wrap.lassoMask(X, D, B, L, lambda1, lambda2, mode, pos, numThreads, verbose))


def lassoWeighted(X: Array, D: Array, W: Array, L: int = -1, lambda1: float | None = None,
                  mode: int = PENALTY, pos: bool = False, numThreads: int = -1,
                  verbose: bool = False) -> ssp.csc_array:
    """Like :func:`lasso`, with a weighted l1-norm: the penalty of coefficient ``j``
    of signal ``i`` is multiplied by ``W[j, i]`` (``W`` has shape
    ``(D.shape[1], X.shape[1])``)."""
    if lambda1 is None:
        raise ValueError("lassoWeighted : lambda1 must be defined")
    return _csc(spams_wrap.lassoWeighted(X, D, W, L, lambda1, mode, pos, numThreads, verbose))


def _omp_args(X: Array, L, eps, lambda1):
    """L, eps and lambda1 may be scalars (same value for all signals) or
    1-D arrays (one value per signal)."""
    given_L = L is not None
    given_eps = eps is not None
    given_lambda1 = lambda1 is not None
    L = np.atleast_1d(np.asarray(L if given_L else 0, dtype=np.int32))
    eps = np.atleast_1d(np.asarray(eps if given_eps else 0., dtype=X.dtype))
    lambda1 = np.atleast_1d(np.asarray(lambda1 if given_lambda1 else 0., dtype=X.dtype))
    return given_L, L, given_eps, eps, given_lambda1, lambda1


@overload
def omp(X: Array, D: Array, L: int | npt.ArrayLike | None = ...,
        eps: float | npt.ArrayLike | None = ..., lambda1: float | npt.ArrayLike | None = ...,
        return_reg_path: Literal[False] = False, numThreads: int = ...) -> ssp.csc_array: ...
@overload
def omp(X: Array, D: Array, L: int | npt.ArrayLike | None = ...,
        eps: float | npt.ArrayLike | None = ..., lambda1: float | npt.ArrayLike | None = ..., *,
        return_reg_path: Literal[True], numThreads: int = ...) -> tuple[ssp.csc_array, Array]: ...
@overload
def omp(X: Array, D: Array, L: int | npt.ArrayLike | None = ...,
        eps: float | npt.ArrayLike | None = ..., lambda1: float | npt.ArrayLike | None = ...,
        return_reg_path: bool = ..., numThreads: int = ...) -> ssp.csc_array | tuple[ssp.csc_array, Array]: ...
def omp(X: Array, D: Array, L: int | npt.ArrayLike | None = None,
        eps: float | npt.ArrayLike | None = None,
        lambda1: float | npt.ArrayLike | None = None, return_reg_path: bool = False,
        numThreads: int = -1) -> ssp.csc_array | tuple[ssp.csc_array, Array]:
    """Orthogonal matching pursuit: greedy sparse coding of the columns ``x`` of
    ``X`` on the dictionary ``D`` (whose columns must have unit l2-norm).

    Solves approximately, depending on the parameters given:

    - ``L``: ``min ||x - D alpha||_2^2  s.t.  ||alpha||_0 <= L``
    - ``eps``: ``min ||alpha||_0  s.t.  ||x - D alpha||_2^2 <= eps``
    - ``lambda1``: ``min 0.5 ||x - D alpha||_2^2 + lambda1 ||alpha||_0``

    Each of ``L``, ``eps`` and ``lambda1`` can be a scalar or a 1-D array with
    one value per signal.

    Returns
    -------
    alpha : sparse coefficients, ``(D.shape[1], X.shape[1])``.
    path : the regularization path, only if ``return_reg_path``.
    """
    given_L, L, given_eps, eps, given_lambda1, lambda1 = _omp_args(X, L, eps, lambda1)
    x = spams_wrap.omp(X, D, return_reg_path, given_L, L, given_eps, eps, given_lambda1, lambda1, numThreads)
    if return_reg_path:
        alpha, path = x
        return _csc(alpha), path
    return _csc(x)


@overload
def ompMask(X: Array, D: Array, B: npt.NDArray[np.bool_], L: int | npt.ArrayLike | None = ...,
            eps: float | npt.ArrayLike | None = ...,
            lambda1: float | npt.ArrayLike | None = ...,
            return_reg_path: Literal[False] = False, numThreads: int = ...) -> ssp.csc_array: ...
@overload
def ompMask(X: Array, D: Array, B: npt.NDArray[np.bool_], L: int | npt.ArrayLike | None = ...,
            eps: float | npt.ArrayLike | None = ...,
            lambda1: float | npt.ArrayLike | None = ..., *, return_reg_path: Literal[True],
            numThreads: int = ...) -> tuple[ssp.csc_array, Array]: ...
@overload
def ompMask(X: Array, D: Array, B: npt.NDArray[np.bool_], L: int | npt.ArrayLike | None = ...,
            eps: float | npt.ArrayLike | None = ...,
            lambda1: float | npt.ArrayLike | None = ..., return_reg_path: bool = ...,
            numThreads: int = ...) -> ssp.csc_array | tuple[ssp.csc_array, Array]: ...
def ompMask(X: Array, D: Array, B: npt.NDArray[np.bool_], L: int | npt.ArrayLike | None = None,
            eps: float | npt.ArrayLike | None = None,
            lambda1: float | npt.ArrayLike | None = None, return_reg_path: bool = False,
            numThreads: int = -1) -> ssp.csc_array | tuple[ssp.csc_array, Array]:
    """Like :func:`omp`, with missing data: only the entries of ``X`` where the
    boolean mask ``B`` (same shape as ``X``) is True are used."""
    given_L, L, given_eps, eps, given_lambda1, lambda1 = _omp_args(X, L, eps, lambda1)
    x = spams_wrap.ompMask(X, D, B, return_reg_path, given_L, L, given_eps, eps, given_lambda1, lambda1, numThreads)
    if return_reg_path:
        alpha, path = x
        return _csc(alpha), path
    return _csc(x)


def cd(X: Array, D: Array, A0: SparseCSC, lambda1: float | None = None, mode: int = PENALTY,
       itermax: int = 100, tol: float = 0.001, numThreads: int = -1) -> ssp.csc_array:
    """Sparse coding by coordinate descent (soft-thresholding), starting from the
    sparse coefficients ``A0``. Solves the same problems as :func:`lasso` for
    ``mode`` ``L1COEFFS`` or ``PENALTY``. The columns of ``D`` must have unit
    l2-norm."""
    if lambda1 is None:
        raise ValueError("cd : lambda1 must be defined")
    return _csc(spams_wrap.cd(X, D, A0, lambda1, mode, itermax, tol, numThreads))


def somp(X: Array, D: Array, list_groups: IntArray, L: int | None = None, eps: float = 0.,
         numThreads: int = -1) -> ssp.csc_array:
    """Simultaneous orthogonal matching pursuit: like :func:`omp` with ``L`` (and
    optionally ``eps``), but the signals of a group share the same support.

    Parameters
    ----------
    list_groups : int32 array with the index of the first signal of each group;
        it must start with 0 and be strictly increasing.
    L : maximum number of atoms per group (required).
    eps : stop when the reconstruction error of the group is below ``eps``
        times its number of signals.

    The columns of ``D`` must have unit l2-norm.
    """
    if L is None:
        raise ValueError("somp : L must be defined")
    return _csc(spams_wrap.somp(X, D, list_groups, L, eps, numThreads))


def l1L2BCD(X: Array, D: Array, alpha0: Array, list_groups: IntArray,
            lambda1: float | None = None, mode: int = PENALTY, itermax: int = 100,
            tol: float = 1e-3, numThreads: int = -1) -> Array:
    """Sparse coding with the l1/l2 mixed norm by block coordinate descent: the
    signals of a group (see ``list_groups`` in :func:`somp`) share the same
    support. ``alpha0`` (dense) is the starting point and is not modified. The
    columns of ``D`` must have unit l2-norm."""
    if lambda1 is None:
        raise ValueError("l1L2BCD : lambda1 must be defined")
    alpha = np.copy(alpha0)
    spams_wrap.l1L2BCD(X, D, alpha, list_groups, lambda1, mode, itermax, tol, numThreads)
    return alpha


# ---------------------------------------------------------------------------------- prox

_FISTA_DOC = """
    Parameters
    ----------
    Y : observations, one problem per column, ``(m, n)``.
    X : design matrix, ``(m, p)``.
    W0 : starting point, ``(p, n)``.
    return_optim_info : also return a ``(4, n)`` array with, for each problem,
        the final loss, the dual loss, the relative duality gap and the number
        of iterations.
    loss : ``'square'``, ``'square-missing'``, ``'logistic'``, ``'weighted-logistic'``,
        ``'poisson'``, ``'hinge'``, ``'multi-logistic'`` or ``'cur'``.
    regul : the regularization, e.g. ``'l0'``, ``'l1'``, ``'l2'``, ``'linf'``,
        ``'elastic-net'``, ``'fused-lasso'``, ``'group-lasso-l2'``,
        ``'group-lasso-linf'``, ``'sparse-group-lasso-l2'``, ``'trace-norm'``,
        ``'rank'``, ``'none'``... (see the SPAMS documentation for all of them).
    lambda1, lambda2, lambda3 : regularization parameters.
    max_it, tol, it0 : maximum number of iterations, tolerance on the relative
        duality gap, and how often (in iterations) it is computed.
    L0, gamma, fixed_step, linesearch_mode : initial Lipschitz constant, its
        multiplicative step and line search options.
    ista, subgrad, admm, lin_admm : use ISTA, subgradient descent or ADMM
        instead of FISTA.
    intercept : do not regularize the last row of W.
    pos : constrain W to be non-negative.
    compute_gram : precompute ``X.T @ X``.
    numThreads : number of threads (-1: all cores).

    The other parameters are as in the SPAMS documentation.

    Returns
    -------
    W : the solution, ``(p, n)``.
    optim_info : only if ``return_optim_info``.
"""


@overload
def fistaFlat(Y: Array, X: Array | SparseCSC, W0: Array,
              return_optim_info: Literal[False] = False, numThreads: int = ...,
              max_it: int = ..., L0: float = ..., fixed_step: bool = ..., gamma: float = ...,
              lambda1: float = ..., delta: float = ..., lambda2: float = ...,
              lambda3: float = ..., a: float = ..., b: float = ..., c: float = ...,
              tol: float = ..., it0: int = ..., max_iter_backtracking: int = ...,
              compute_gram: bool = ..., lin_admm: bool = ..., admm: bool = ...,
              intercept: bool = ..., resetflow: bool = ..., regul: str = ..., loss: str = ...,
              verbose: bool = ..., pos: bool = ..., clever: bool = ..., log: bool = ...,
              ista: bool = ..., subgrad: bool = ..., logName: str = ...,
              is_inner_weights: bool = ..., inner_weights: Array | None = ...,
              size_group: int = ..., groups: IntArray | None = ..., sqrt_step: bool = ...,
              transpose: bool = ..., linesearch_mode: int = ...) -> Array: ...
@overload
def fistaFlat(Y: Array, X: Array | SparseCSC, W0: Array, return_optim_info: Literal[True],
              numThreads: int = ..., max_it: int = ..., L0: float = ..., fixed_step: bool = ...,
              gamma: float = ..., lambda1: float = ..., delta: float = ...,
              lambda2: float = ..., lambda3: float = ..., a: float = ..., b: float = ...,
              c: float = ..., tol: float = ..., it0: int = ...,
              max_iter_backtracking: int = ..., compute_gram: bool = ..., lin_admm: bool = ...,
              admm: bool = ..., intercept: bool = ..., resetflow: bool = ..., regul: str = ...,
              loss: str = ..., verbose: bool = ..., pos: bool = ..., clever: bool = ...,
              log: bool = ..., ista: bool = ..., subgrad: bool = ..., logName: str = ...,
              is_inner_weights: bool = ..., inner_weights: Array | None = ...,
              size_group: int = ..., groups: IntArray | None = ..., sqrt_step: bool = ...,
              transpose: bool = ..., linesearch_mode: int = ...) -> tuple[Array, Array]: ...
@overload
def fistaFlat(Y: Array, X: Array | SparseCSC, W0: Array, return_optim_info: bool = ...,
              numThreads: int = ..., max_it: int = ..., L0: float = ..., fixed_step: bool = ...,
              gamma: float = ..., lambda1: float = ..., delta: float = ...,
              lambda2: float = ..., lambda3: float = ..., a: float = ..., b: float = ...,
              c: float = ..., tol: float = ..., it0: int = ...,
              max_iter_backtracking: int = ..., compute_gram: bool = ..., lin_admm: bool = ...,
              admm: bool = ..., intercept: bool = ..., resetflow: bool = ..., regul: str = ...,
              loss: str = ..., verbose: bool = ..., pos: bool = ..., clever: bool = ...,
              log: bool = ..., ista: bool = ..., subgrad: bool = ..., logName: str = ...,
              is_inner_weights: bool = ..., inner_weights: Array | None = ...,
              size_group: int = ..., groups: IntArray | None = ..., sqrt_step: bool = ...,
              transpose: bool = ..., linesearch_mode: int = ...) -> Array | tuple[Array, Array]: ...
@_append_doc(_FISTA_DOC)
def fistaFlat(
    Y: Array, X: Array | SparseCSC, W0: Array, return_optim_info: bool = False,
    numThreads: int = -1, max_it: int = 1000, L0: float = 1.0, fixed_step: bool = False,
    gamma: float = 1.5, lambda1: float = 1.0, delta: float = 1.0, lambda2: float = 0.,
    lambda3: float = 0., a: float = 1.0, b: float = 0., c: float = 1.0, tol: float = 0.000001,
    it0: int = 100, max_iter_backtracking: int = 1000, compute_gram: bool = False,
    lin_admm: bool = False, admm: bool = False, intercept: bool = False,
    resetflow: bool = False, regul: str = "", loss: str = "", verbose: bool = False,
    pos: bool = False, clever: bool = False, log: bool = False, ista: bool = False,
    subgrad: bool = False, logName: str = "", is_inner_weights: bool = False,
    inner_weights: Array | None = None, size_group: int = 1,
    groups: IntArray | None = None, sqrt_step: bool = True, transpose: bool = False,
    linesearch_mode: int = 0) -> Array | tuple[Array, Array]:
    """Regularized empirical risk minimization with FISTA (or ISTA, ADMM...):
    ``min_W loss(Y, X @ W) + lambda1 * regul(W)``, one problem per column of ``Y``.

    ``groups`` (int32, one group index per variable) or ``size_group`` define
    the groups of the group-lasso regularizations.
    """
    if groups is None:
        groups = np.empty(0, dtype=np.int32)
    if inner_weights is None:
        inner_weights = np.array([0.], dtype=X.dtype)
    W = np.zeros(W0.shape, dtype=W0.dtype, order="F")
    optim_info = spams_wrap.fistaFlat(
        Y, X, W0, W, groups, numThreads, max_it, L0, fixed_step, gamma, lambda1, delta, lambda2,
        lambda3, a, b, c, tol, it0, max_iter_backtracking, compute_gram, lin_admm, admm,
        intercept, resetflow, regul, loss, verbose, pos, clever, log, ista, subgrad, logName,
        is_inner_weights, inner_weights, size_group, sqrt_step, transpose, linesearch_mode)
    return (W, optim_info) if return_optim_info else W


@overload
def fistaTree(Y: Array, X: Array | SparseCSC, W0: Array, tree: Tree,
              return_optim_info: Literal[False] = False, numThreads: int = ...,
              max_it: int = ..., L0: float = ..., fixed_step: bool = ..., gamma: float = ...,
              lambda1: float = ..., delta: float = ..., lambda2: float = ...,
              lambda3: float = ..., a: float = ..., b: float = ..., c: float = ...,
              tol: float = ..., it0: int = ..., max_iter_backtracking: int = ...,
              compute_gram: bool = ..., lin_admm: bool = ..., admm: bool = ...,
              intercept: bool = ..., resetflow: bool = ..., regul: str = ..., loss: str = ...,
              verbose: bool = ..., pos: bool = ..., clever: bool = ..., log: bool = ...,
              ista: bool = ..., subgrad: bool = ..., logName: str = ...,
              is_inner_weights: bool = ..., inner_weights: Array | None = ...,
              size_group: int = ..., sqrt_step: bool = ..., transpose: bool = ...,
              linesearch_mode: int = ...) -> Array: ...
@overload
def fistaTree(Y: Array, X: Array | SparseCSC, W0: Array, tree: Tree,
              return_optim_info: Literal[True], numThreads: int = ..., max_it: int = ...,
              L0: float = ..., fixed_step: bool = ..., gamma: float = ..., lambda1: float = ...,
              delta: float = ..., lambda2: float = ..., lambda3: float = ..., a: float = ...,
              b: float = ..., c: float = ..., tol: float = ..., it0: int = ...,
              max_iter_backtracking: int = ..., compute_gram: bool = ..., lin_admm: bool = ...,
              admm: bool = ..., intercept: bool = ..., resetflow: bool = ..., regul: str = ...,
              loss: str = ..., verbose: bool = ..., pos: bool = ..., clever: bool = ...,
              log: bool = ..., ista: bool = ..., subgrad: bool = ..., logName: str = ...,
              is_inner_weights: bool = ..., inner_weights: Array | None = ...,
              size_group: int = ..., sqrt_step: bool = ..., transpose: bool = ...,
              linesearch_mode: int = ...) -> tuple[Array, Array]: ...
@overload
def fistaTree(Y: Array, X: Array | SparseCSC, W0: Array, tree: Tree,
              return_optim_info: bool = ..., numThreads: int = ..., max_it: int = ...,
              L0: float = ..., fixed_step: bool = ..., gamma: float = ..., lambda1: float = ...,
              delta: float = ..., lambda2: float = ..., lambda3: float = ..., a: float = ...,
              b: float = ..., c: float = ..., tol: float = ..., it0: int = ...,
              max_iter_backtracking: int = ..., compute_gram: bool = ..., lin_admm: bool = ...,
              admm: bool = ..., intercept: bool = ..., resetflow: bool = ..., regul: str = ...,
              loss: str = ..., verbose: bool = ..., pos: bool = ..., clever: bool = ...,
              log: bool = ..., ista: bool = ..., subgrad: bool = ..., logName: str = ...,
              is_inner_weights: bool = ..., inner_weights: Array | None = ...,
              size_group: int = ..., sqrt_step: bool = ..., transpose: bool = ...,
              linesearch_mode: int = ...) -> Array | tuple[Array, Array]: ...
@_append_doc(_FISTA_DOC)
def fistaTree(
    Y: Array, X: Array | SparseCSC, W0: Array, tree: Tree, return_optim_info: bool = False,
    numThreads: int = -1, max_it: int = 1000, L0: float = 1.0, fixed_step: bool = False,
    gamma: float = 1.5, lambda1: float = 1.0, delta: float = 1.0, lambda2: float = 0.,
    lambda3: float = 0., a: float = 1.0, b: float = 0., c: float = 1.0, tol: float = 0.000001,
    it0: int = 100, max_iter_backtracking: int = 1000, compute_gram: bool = False,
    lin_admm: bool = False, admm: bool = False, intercept: bool = False,
    resetflow: bool = False, regul: str = "", loss: str = "", verbose: bool = False,
    pos: bool = False, clever: bool = False, log: bool = False, ista: bool = False,
    subgrad: bool = False, logName: str = "", is_inner_weights: bool = False,
    inner_weights: Array | None = None, size_group: int = 1, sqrt_step: bool = True,
    transpose: bool = False, linesearch_mode: int = 0) -> Array | tuple[Array, Array]:
    """Like :func:`fistaFlat`, with a tree-structured regularization
    (``regul`` ``'tree-l0'``, ``'tree-l2'``, ``'tree-linf'`` or
    ``'multi-task-tree'``) defined by ``tree`` (see :func:`treeOfGroupStruct`).
    """
    if len(tree) != 4:
        raise ValueError("fistaTree : tree should be a list of 4 elements")
    if inner_weights is None:
        inner_weights = np.array([0.], dtype=X.dtype)
    W = np.zeros(W0.shape, dtype=W0.dtype, order="F")
    optim_info = spams_wrap.fistaTree(
        Y, X, W0, W, tree['eta_g'], tree['groups'], tree['own_variables'],
        tree['N_own_variables'], numThreads, max_it, L0, fixed_step, gamma, lambda1, delta,
        lambda2, lambda3, a, b, c, tol, it0, max_iter_backtracking, compute_gram, lin_admm,
        admm, intercept, resetflow, regul, loss, verbose, pos, clever, log, ista, subgrad,
        logName, is_inner_weights, inner_weights, size_group, sqrt_step, transpose,
        linesearch_mode)
    return (W, optim_info) if return_optim_info else W


@overload
def fistaGraph(Y: Array, X: Array | SparseCSC, W0: Array, graph: Graph,
               return_optim_info: Literal[False] = False, numThreads: int = ...,
               max_it: int = ..., L0: float = ..., fixed_step: bool = ..., gamma: float = ...,
               lambda1: float = ..., delta: float = ..., lambda2: float = ...,
               lambda3: float = ..., a: float = ..., b: float = ..., c: float = ...,
               tol: float = ..., it0: int = ..., max_iter_backtracking: int = ...,
               compute_gram: bool = ..., lin_admm: bool = ..., admm: bool = ...,
               intercept: bool = ..., resetflow: bool = ..., regul: str = ..., loss: str = ...,
               verbose: bool = ..., pos: bool = ..., clever: bool = ..., log: bool = ...,
               ista: bool = ..., subgrad: bool = ..., logName: str = ...,
               is_inner_weights: bool = ..., inner_weights: Array | None = ...,
               size_group: int = ..., sqrt_step: bool = ..., transpose: bool = ...,
               linesearch_mode: int = ...) -> Array: ...
@overload
def fistaGraph(Y: Array, X: Array | SparseCSC, W0: Array, graph: Graph,
               return_optim_info: Literal[True], numThreads: int = ..., max_it: int = ...,
               L0: float = ..., fixed_step: bool = ..., gamma: float = ...,
               lambda1: float = ..., delta: float = ..., lambda2: float = ...,
               lambda3: float = ..., a: float = ..., b: float = ..., c: float = ...,
               tol: float = ..., it0: int = ..., max_iter_backtracking: int = ...,
               compute_gram: bool = ..., lin_admm: bool = ..., admm: bool = ...,
               intercept: bool = ..., resetflow: bool = ..., regul: str = ..., loss: str = ...,
               verbose: bool = ..., pos: bool = ..., clever: bool = ..., log: bool = ...,
               ista: bool = ..., subgrad: bool = ..., logName: str = ...,
               is_inner_weights: bool = ..., inner_weights: Array | None = ...,
               size_group: int = ..., sqrt_step: bool = ..., transpose: bool = ...,
               linesearch_mode: int = ...) -> tuple[Array, Array]: ...
@overload
def fistaGraph(Y: Array, X: Array | SparseCSC, W0: Array, graph: Graph,
               return_optim_info: bool = ..., numThreads: int = ..., max_it: int = ...,
               L0: float = ..., fixed_step: bool = ..., gamma: float = ...,
               lambda1: float = ..., delta: float = ..., lambda2: float = ...,
               lambda3: float = ..., a: float = ..., b: float = ..., c: float = ...,
               tol: float = ..., it0: int = ..., max_iter_backtracking: int = ...,
               compute_gram: bool = ..., lin_admm: bool = ..., admm: bool = ...,
               intercept: bool = ..., resetflow: bool = ..., regul: str = ..., loss: str = ...,
               verbose: bool = ..., pos: bool = ..., clever: bool = ..., log: bool = ...,
               ista: bool = ..., subgrad: bool = ..., logName: str = ...,
               is_inner_weights: bool = ..., inner_weights: Array | None = ...,
               size_group: int = ..., sqrt_step: bool = ..., transpose: bool = ...,
               linesearch_mode: int = ...) -> Array | tuple[Array, Array]: ...
@_append_doc(_FISTA_DOC)
def fistaGraph(
    Y: Array, X: Array | SparseCSC, W0: Array, graph: Graph, return_optim_info: bool = False,
    numThreads: int = -1, max_it: int = 1000, L0: float = 1.0, fixed_step: bool = False,
    gamma: float = 1.5, lambda1: float = 1.0, delta: float = 1.0, lambda2: float = 0.,
    lambda3: float = 0., a: float = 1.0, b: float = 0., c: float = 1.0, tol: float = 0.000001,
    it0: int = 100, max_iter_backtracking: int = 1000, compute_gram: bool = False,
    lin_admm: bool = False, admm: bool = False, intercept: bool = False,
    resetflow: bool = False, regul: str = "", loss: str = "", verbose: bool = False,
    pos: bool = False, clever: bool = False, log: bool = False, ista: bool = False,
    subgrad: bool = False, logName: str = "", is_inner_weights: bool = False,
    inner_weights: Array | None = None, size_group: int = 1, sqrt_step: bool = True,
    transpose: bool = False, linesearch_mode: int = 0) -> Array | tuple[Array, Array]:
    """Like :func:`fistaFlat`, with a graph-structured regularization
    (``regul`` ``'graph'``, ``'graph-ridge'``, ``'graph-l2'`` or
    ``'multi-task-graph'``) defined by ``graph`` (see :func:`graphOfGroupStruct`).
    """
    if len(graph) != 3:
        raise ValueError("fistaGraph : graph should be a list of 3 elements")
    groups = graph['groups']
    if groups is None:
        groups = np.empty(0, dtype=np.int32)
    if inner_weights is None:
        inner_weights = np.array([0.], dtype=X.dtype)
    W = np.zeros(W0.shape, dtype=W0.dtype, order="F")
    optim_info = spams_wrap.fistaGraph(
        Y, X, W0, W, graph['eta_g'], groups, graph['groups_var'], numThreads, max_it, L0,
        fixed_step, gamma, lambda1, delta, lambda2, lambda3, a, b, c, tol, it0,
        max_iter_backtracking, compute_gram, lin_admm, admm, intercept, resetflow, regul, loss,
        verbose, pos, clever, log, ista, subgrad, logName, is_inner_weights, inner_weights,
        size_group, sqrt_step, transpose, linesearch_mode)
    return (W, optim_info) if return_optim_info else W


@overload
def proximalFlat(U: Array, return_val_loss: Literal[False] = False, numThreads: int = ...,
                 lambda1: float = ..., lambda2: float = ..., lambda3: float = ...,
                 intercept: bool = ..., resetflow: bool = ..., regul: str = ...,
                 verbose: bool = ..., pos: bool = ..., clever: bool = ...,
                 size_group: int = ..., groups: IntArray | None = ..., transpose: bool = ...) -> Array: ...
@overload
def proximalFlat(U: Array, return_val_loss: Literal[True], numThreads: int = ...,
                 lambda1: float = ..., lambda2: float = ..., lambda3: float = ...,
                 intercept: bool = ..., resetflow: bool = ..., regul: str = ...,
                 verbose: bool = ..., pos: bool = ..., clever: bool = ...,
                 size_group: int = ..., groups: IntArray | None = ..., transpose: bool = ...) -> tuple[Array, Array]: ...
@overload
def proximalFlat(U: Array, return_val_loss: bool = ..., numThreads: int = ...,
                 lambda1: float = ..., lambda2: float = ..., lambda3: float = ...,
                 intercept: bool = ..., resetflow: bool = ..., regul: str = ...,
                 verbose: bool = ..., pos: bool = ..., clever: bool = ...,
                 size_group: int = ..., groups: IntArray | None = ..., transpose: bool = ...) -> Array | tuple[Array, Array]: ...
def proximalFlat(U: Array, return_val_loss: bool = False, numThreads: int = -1,
                 lambda1: float = 1.0, lambda2: float = 0., lambda3: float = 0.,
                 intercept: bool = False, resetflow: bool = False, regul: str = "",
                 verbose: bool = False, pos: bool = False, clever: bool = True,
                 size_group: int = 1, groups: IntArray | None = None,
                 transpose: bool = False) -> Array | tuple[Array, Array]:
    """Proximal operator of ``lambda1 * regul``, applied to each column ``u`` of ``U``:
    ``argmin_v 0.5 ||u - v||_2^2 + lambda1 * regul(v)``.

    ``regul`` is one of the regularizations of :func:`fistaFlat`. With
    ``return_val_loss``, also returns the value of the regularization at the
    solution, for each column.
    """
    if groups is None:
        groups = np.empty(0, dtype=np.int32)
    alpha = np.zeros(U.shape, dtype=U.dtype, order="F")
    val_loss = spams_wrap.proximalFlat(U, alpha, groups, numThreads, lambda1, lambda2, lambda3,
                                       intercept, resetflow, regul, verbose, pos, clever,
                                       return_val_loss, size_group, transpose)
    return (alpha, val_loss) if return_val_loss else alpha


@overload
def proximalTree(U: Array, tree: Tree, return_val_loss: Literal[False] = False,
                 numThreads: int = ..., lambda1: float = ..., lambda2: float = ...,
                 lambda3: float = ..., intercept: bool = ..., resetflow: bool = ...,
                 regul: str = ..., verbose: bool = ..., pos: bool = ..., clever: bool = ...,
                 size_group: int = ..., transpose: bool = ...) -> Array: ...
@overload
def proximalTree(U: Array, tree: Tree, return_val_loss: Literal[True], numThreads: int = ...,
                 lambda1: float = ..., lambda2: float = ..., lambda3: float = ...,
                 intercept: bool = ..., resetflow: bool = ..., regul: str = ...,
                 verbose: bool = ..., pos: bool = ..., clever: bool = ...,
                 size_group: int = ..., transpose: bool = ...) -> tuple[Array, Array]: ...
@overload
def proximalTree(U: Array, tree: Tree, return_val_loss: bool = ..., numThreads: int = ...,
                 lambda1: float = ..., lambda2: float = ..., lambda3: float = ...,
                 intercept: bool = ..., resetflow: bool = ..., regul: str = ...,
                 verbose: bool = ..., pos: bool = ..., clever: bool = ...,
                 size_group: int = ..., transpose: bool = ...) -> Array | tuple[Array, Array]: ...
def proximalTree(U: Array, tree: Tree, return_val_loss: bool = False, numThreads: int = -1,
                 lambda1: float = 1.0, lambda2: float = 0., lambda3: float = 0.,
                 intercept: bool = False, resetflow: bool = False, regul: str = "",
                 verbose: bool = False, pos: bool = False, clever: bool = True,
                 size_group: int = 1, transpose: bool = False) -> Array | tuple[Array, Array]:
    """Like :func:`proximalFlat`, for a tree-structured regularization defined by
    ``tree`` (see :func:`fistaTree`)."""
    if len(tree) != 4:
        raise ValueError("proximalTree : tree should be a named list of 4 elements")
    alpha = np.zeros(U.shape, dtype=U.dtype, order="F")
    val_loss = spams_wrap.proximalTree(U, alpha, tree['eta_g'], tree['groups'],
                                       tree['own_variables'], tree['N_own_variables'],
                                       numThreads, lambda1, lambda2, lambda3, intercept,
                                       resetflow, regul, verbose, pos, clever, return_val_loss,
                                       size_group, transpose)
    return (alpha, val_loss) if return_val_loss else alpha


@overload
def proximalGraph(U: Array, graph: Graph, return_val_loss: Literal[False] = False,
                  numThreads: int = ..., lambda1: float = ..., lambda2: float = ...,
                  lambda3: float = ..., intercept: bool = ..., resetflow: bool = ...,
                  regul: str = ..., verbose: bool = ..., pos: bool = ..., clever: bool = ...,
                  eval: Any = ..., size_group: int = ..., transpose: bool = ...) -> Array: ...
@overload
def proximalGraph(U: Array, graph: Graph, return_val_loss: Literal[True], numThreads: int = ...,
                  lambda1: float = ..., lambda2: float = ..., lambda3: float = ...,
                  intercept: bool = ..., resetflow: bool = ..., regul: str = ...,
                  verbose: bool = ..., pos: bool = ..., clever: bool = ..., eval: Any = ...,
                  size_group: int = ..., transpose: bool = ...) -> tuple[Array, Array]: ...
@overload
def proximalGraph(U: Array, graph: Graph, return_val_loss: bool = ..., numThreads: int = ...,
                  lambda1: float = ..., lambda2: float = ..., lambda3: float = ...,
                  intercept: bool = ..., resetflow: bool = ..., regul: str = ...,
                  verbose: bool = ..., pos: bool = ..., clever: bool = ..., eval: Any = ...,
                  size_group: int = ..., transpose: bool = ...) -> Array | tuple[Array, Array]: ...
def proximalGraph(U: Array, graph: Graph, return_val_loss: bool = False, numThreads: int = -1,
                  lambda1: float = 1.0, lambda2: float = 0., lambda3: float = 0.,
                  intercept: bool = False, resetflow: bool = False, regul: str = "",
                  verbose: bool = False, pos: bool = False, clever: bool = True,
                  eval: Any = None, size_group: int = 1,
                  transpose: bool = False) -> Array | tuple[Array, Array]:
    """Like :func:`proximalFlat`, for a graph-structured regularization defined
    by ``graph`` (see :func:`fistaGraph`). ``eval`` is ignored (kept for
    compatibility): use ``return_val_loss``."""
    if len(graph) != 3:
        raise ValueError("proximalGraph : graph should be a named list of 3 elements")
    alpha = np.zeros(U.shape, dtype=U.dtype, order="F")
    val_loss = spams_wrap.proximalGraph(U, alpha, graph['eta_g'], graph['groups'],
                                        graph['groups_var'], numThreads, lambda1, lambda2,
                                        lambda3, intercept, resetflow, regul, verbose, pos,
                                        clever, return_val_loss, size_group, transpose)
    return (alpha, val_loss) if return_val_loss else alpha


# ---------------------------------------------------------------------------------- dictLearn

def _allTrainDL(X, return_model=None, model=None, in_memory=False, D=None, graph=None,
                tree=None, numThreads=-1, tol=0.000001, fixed_step=True, ista=False,
                batchsize=-1, K=-1, lambda1=None, lambda2=10e-10, lambda3=0., iter=-1, t0=1e-5,
                mode=PENALTY, regul="none", posAlpha=False, posD=False, expand=False,
                modeD=spams_wrap.L2, whiten=False, clean=True, verbose=True, gamma1=0.,
                gamma2=0., rho=1.0, iter_updateD=1, stochastic_deprecated=False, modeParam=0,
                batch=False, log_deprecated=False, logName=''):
    """Common implementation of trainDL, structTrainDL and trainDL_Memory."""
    if D is None:
        D = np.empty((2, 0), dtype=X.dtype, order="F")
    if lambda1 is None:
        raise ValueError("trainDL : lambda1 must be defined")

    if tree is None and graph is None:
        eta_g = np.empty(0, dtype=X.dtype)
        groups = ssp.csc_array((2, 1), dtype=bool)
    if tree is not None:
        if not {'eta_g', 'groups', 'own_variables', 'N_own_variables'} <= tree.keys():
            raise ValueError("structTrainDL : incorrect tree structure")
        if graph is not None:
            raise ValueError("structTrainDL : only one of tree or graph can be given")
        eta_g = tree['eta_g']
        groups = tree['groups']
        own_variables = tree['own_variables']
        N_own_variables = tree['N_own_variables']
    else:
        own_variables = np.empty(0, dtype=np.int32)
        N_own_variables = np.empty(0, dtype=np.int32)

    if graph is not None:
        if not {'eta_g', 'groups', 'groups_var'} <= graph.keys():
            raise ValueError("structTrainDL : incorrect graph structure")
        eta_g = graph['eta_g']
        groups = graph['groups']
        groups_var = graph['groups_var']
    else:
        groups_var = ssp.csc_array((2, 1), dtype=bool)

    if model is None:
        m_A = np.empty((2, 0), dtype=X.dtype, order="F")
        m_B = np.empty((2, 0), dtype=X.dtype, order="F")
        m_iter = 0
    else:
        m_A = model['A']
        m_B = model['B']
        m_iter = int(model['iter'])
    x = spams_wrap.alltrainDL(
        X, in_memory, return_model, m_A, m_B, m_iter, D,
        eta_g, groups, groups_var, own_variables, N_own_variables,
        numThreads, tol, fixed_step, ista, batchsize, K, lambda1, lambda2, lambda3,
        iter, t0, mode, regul, posAlpha, posD,
        expand, modeD, whiten, clean, verbose, gamma1, gamma2, rho, iter_updateD,
        stochastic_deprecated, modeParam, batch, log_deprecated, logName)

    if return_model:
        D, A, B, iter = x
        return D, {'A': A, 'B': B, 'iter': iter[0]}
    return x


_TRAINDL_DOC = """
    Parameters
    ----------
    X : training signals, one per column (dense, or sparse CSC).
    return_model : also return the model ``{'A', 'B', 'iter'}`` (sufficient
        statistics), to resume the training later with ``model``.
    model : a model returned by a previous call, to resume the training.
    D : initial dictionary (default: K random columns of X).
    K : number of atoms of the dictionary.
    lambda1, lambda2 : regularization parameters of the sparse coding;
        ``lambda1`` is required.
    iter : number of iterations; a negative value -n means n seconds.
    batchsize : size of the mini-batches (default: 256 * (number of threads + 1)).
    mode : the sparse coding problem (see :func:`lasso`).
    modeD : constraint on the atoms: ``L2`` (unit l2-norm), ``L1L2``, ``L1L2FL``
        or ``L1L2MU`` (see the SPAMS documentation).
    posAlpha, posD : non-negativity constraints on the codes / the dictionary.
    numThreads : number of threads (-1: all cores).
    verbose : print progress.

    The other parameters are as in the SPAMS documentation. Random draws use a
    fixed seed: results are reproducible from call to call.

    Returns
    -------
    D : the dictionary, one atom per column.
    model : only if ``return_model``.
"""


@overload
def trainDL(X: Array | SparseCSC, return_model: Literal[False] = False,
            model: dict | None = ..., D: Array | None = ..., numThreads: int = ...,
            batchsize: int = ..., K: int = ..., lambda1: float | None = ...,
            lambda2: float = ..., iter: int = ..., t0: float = ..., mode: int = ...,
            posAlpha: bool = ..., posD: bool = ..., expand: bool = ..., modeD: int = ...,
            whiten: bool = ..., clean: bool = ..., verbose: bool = ..., gamma1: float = ...,
            gamma2: float = ..., rho: float = ..., iter_updateD: int | None = ...,
            stochastic_deprecated: bool = ..., modeParam: int = ..., batch: bool = ...,
            log_deprecated: bool = ..., logName: str = ...) -> Array: ...
@overload
def trainDL(X: Array | SparseCSC, return_model: Literal[True], model: dict | None = ...,
            D: Array | None = ..., numThreads: int = ..., batchsize: int = ..., K: int = ...,
            lambda1: float | None = ..., lambda2: float = ..., iter: int = ..., t0: float = ...,
            mode: int = ..., posAlpha: bool = ..., posD: bool = ..., expand: bool = ...,
            modeD: int = ..., whiten: bool = ..., clean: bool = ..., verbose: bool = ...,
            gamma1: float = ..., gamma2: float = ..., rho: float = ...,
            iter_updateD: int | None = ..., stochastic_deprecated: bool = ...,
            modeParam: int = ..., batch: bool = ..., log_deprecated: bool = ...,
            logName: str = ...) -> tuple[Array, dict]: ...
@overload
def trainDL(X: Array | SparseCSC, return_model: bool = ..., model: dict | None = ...,
            D: Array | None = ..., numThreads: int = ..., batchsize: int = ..., K: int = ...,
            lambda1: float | None = ..., lambda2: float = ..., iter: int = ..., t0: float = ...,
            mode: int = ..., posAlpha: bool = ..., posD: bool = ..., expand: bool = ...,
            modeD: int = ..., whiten: bool = ..., clean: bool = ..., verbose: bool = ...,
            gamma1: float = ..., gamma2: float = ..., rho: float = ...,
            iter_updateD: int | None = ..., stochastic_deprecated: bool = ...,
            modeParam: int = ..., batch: bool = ..., log_deprecated: bool = ...,
            logName: str = ...) -> Array | tuple[Array, dict]: ...
@_append_doc(_TRAINDL_DOC)
def trainDL(
    X: Array | SparseCSC, return_model: bool = False, model: dict | None = None,
    D: Array | None = None, numThreads: int = -1, batchsize: int = -1, K: int = -1,
    lambda1: float | None = None, lambda2: float = 10e-10, iter: int = -1, t0: float = 1e-5,
    mode: int = PENALTY, posAlpha: bool = False, posD: bool = False, expand: bool = False,
    modeD: int = spams_wrap.L2, whiten: bool = False, clean: bool = True, verbose: bool = True,
    gamma1: float = 0., gamma2: float = 0., rho: float = 1.0, iter_updateD: int | None = None,
    stochastic_deprecated: bool = False, modeParam: int = 0, batch: bool = False,
    log_deprecated: bool = False, logName: str = '') -> Array | tuple[Array, dict]:
    """Online dictionary learning: learns ``D`` such that the columns ``x`` of ``X``
    have sparse decompositions ``x ~ D alpha``, i.e. (for ``mode=PENALTY``)
    ``min_{D, alpha} sum_i 0.5 ||x_i - D alpha_i||_2^2 + lambda1 ||alpha_i||_1``
    with unit-norm atoms.
    """
    if iter_updateD is None:
        iter_updateD = 5 if batch else 1
    return _allTrainDL(X, return_model, model, False, D, None, None, numThreads, 0.000001, True,
                       False, batchsize, K, lambda1, lambda2, 0., iter, t0, mode, None, posAlpha,
                       posD, expand, modeD, whiten, clean, verbose, gamma1, gamma2, rho,
                       iter_updateD, stochastic_deprecated, modeParam, batch, log_deprecated,
                       logName)


@overload
def structTrainDL(X: Array | SparseCSC, return_model: Literal[False] = False,
                  model: dict | None = ..., D: Array | None = ..., graph: Graph | None = ...,
                  tree: Tree | None = ..., numThreads: int = ..., tol: float = ...,
                  fixed_step: bool = ..., ista: bool = ..., batchsize: int = ..., K: int = ...,
                  lambda1: float | None = ..., lambda2: float = ..., lambda3: float = ...,
                  iter: int = ..., t0: float = ..., regul: str | None = ...,
                  posAlpha: bool = ..., posD: bool = ..., expand: bool = ..., modeD: int = ...,
                  whiten: bool = ..., clean: bool = ..., verbose: bool = ...,
                  gamma1: float = ..., gamma2: float = ..., rho: float = ...,
                  iter_updateD: int | None = ..., stochastic_deprecated: bool = ...,
                  modeParam: int = ..., batch: bool = ..., log_deprecated: bool = ...,
                  logName: str = ...) -> Array: ...
@overload
def structTrainDL(X: Array | SparseCSC, return_model: Literal[True], model: dict | None = ...,
                  D: Array | None = ..., graph: Graph | None = ..., tree: Tree | None = ...,
                  numThreads: int = ..., tol: float = ..., fixed_step: bool = ...,
                  ista: bool = ..., batchsize: int = ..., K: int = ...,
                  lambda1: float | None = ..., lambda2: float = ..., lambda3: float = ...,
                  iter: int = ..., t0: float = ..., regul: str | None = ...,
                  posAlpha: bool = ..., posD: bool = ..., expand: bool = ..., modeD: int = ...,
                  whiten: bool = ..., clean: bool = ..., verbose: bool = ...,
                  gamma1: float = ..., gamma2: float = ..., rho: float = ...,
                  iter_updateD: int | None = ..., stochastic_deprecated: bool = ...,
                  modeParam: int = ..., batch: bool = ..., log_deprecated: bool = ...,
                  logName: str = ...) -> tuple[Array, dict]: ...
@overload
def structTrainDL(X: Array | SparseCSC, return_model: bool = ..., model: dict | None = ...,
                  D: Array | None = ..., graph: Graph | None = ..., tree: Tree | None = ...,
                  numThreads: int = ..., tol: float = ..., fixed_step: bool = ...,
                  ista: bool = ..., batchsize: int = ..., K: int = ...,
                  lambda1: float | None = ..., lambda2: float = ..., lambda3: float = ...,
                  iter: int = ..., t0: float = ..., regul: str | None = ...,
                  posAlpha: bool = ..., posD: bool = ..., expand: bool = ..., modeD: int = ...,
                  whiten: bool = ..., clean: bool = ..., verbose: bool = ...,
                  gamma1: float = ..., gamma2: float = ..., rho: float = ...,
                  iter_updateD: int | None = ..., stochastic_deprecated: bool = ...,
                  modeParam: int = ..., batch: bool = ..., log_deprecated: bool = ...,
                  logName: str = ...) -> Array | tuple[Array, dict]: ...
@_append_doc(_TRAINDL_DOC)
def structTrainDL(
    X: Array | SparseCSC, return_model: bool = False, model: dict | None = None,
    D: Array | None = None, graph: Graph | None = None, tree: Tree | None = None,
    numThreads: int = -1, tol: float = 0.000001, fixed_step: bool = True, ista: bool = False,
    batchsize: int = -1, K: int = -1, lambda1: float | None = None, lambda2: float = 10e-10,
    lambda3: float = 0., iter: int = -1, t0: float = 1e-5, regul: str | None = "none",
    posAlpha: bool = False, posD: bool = False, expand: bool = False,
    modeD: int = spams_wrap.L2, whiten: bool = False, clean: bool = True,
    verbose: bool = True, gamma1: float = 0., gamma2: float = 0., rho: float = 1.0,
    iter_updateD: int | None = None, stochastic_deprecated: bool = False, modeParam: int = 0,
    batch: bool = False, log_deprecated: bool = False,
    logName: str = '') -> Array | tuple[Array, dict]:
    """Like :func:`trainDL`, with a structured sparse regularization ``regul`` of
    the codes (one of those of :func:`fistaFlat`, or a tree / graph
    regularization with ``tree`` or ``graph``), solved with FISTA.
    """
    if iter_updateD is None:
        iter_updateD = 5 if batch else 1
    if regul is None:
        regul = "none"
    return _allTrainDL(X, return_model, model, False, D, graph, tree, numThreads, tol, fixed_step,
                       ista, batchsize, K, lambda1, lambda2, lambda3, iter, t0,
                       spams_wrap.FISTAMODE, regul, posAlpha, posD, expand, modeD, whiten, clean,
                       verbose, gamma1, gamma2, rho, iter_updateD, stochastic_deprecated,
                       modeParam, batch, log_deprecated, logName)


def trainDL_Memory(
    X: Array, D: Array | None = None, numThreads: int = -1, batchsize: int = -1, K: int = -1,
    lambda1: float | None = None, iter: int = -1, t0: float = 1e-5, mode: int = PENALTY,
    posD: bool = False, expand: bool = False, modeD: int = spams_wrap.L2, whiten: bool = False,
    clean: bool = True, gamma1: float = 0., gamma2: float = 0., rho: float = 1.0,
    iter_updateD: int = 1, stochastic_deprecated: bool = False, modeParam: int = 0,
    batch: bool = False, log_deprecated: bool = False, logName: str = '') -> Array:
    """Like :func:`trainDL`, using more memory to go faster (it keeps the codes
    of all the signals)."""
    return _allTrainDL(X, False, None, True, D, None, None, numThreads, 0.000001, True, False,
                       batchsize, K, lambda1, 10e-10, 0., iter, t0, mode, None, False, posD,
                       expand, modeD, whiten, clean, False, gamma1, gamma2, rho, iter_updateD,
                       stochastic_deprecated, modeParam, batch, log_deprecated, logName)


@overload
def nmf(X: Array | SparseCSC, return_lasso: Literal[False] = False, model: dict | None = ...,
        numThreads: int = ..., batchsize: int = ..., K: int = ..., iter: int = ...,
        t0: float = ..., clean: bool = ..., rho: float = ..., modeParam: int = ...,
        batch: bool = ...) -> Array: ...
@overload
def nmf(X: Array | SparseCSC, return_lasso: Literal[True], model: dict | None = ...,
        numThreads: int = ..., batchsize: int = ..., K: int = ..., iter: int = ...,
        t0: float = ..., clean: bool = ..., rho: float = ..., modeParam: int = ...,
        batch: bool = ...) -> tuple[Array, ssp.csc_array]: ...
@overload
def nmf(X: Array | SparseCSC, return_lasso: bool = ..., model: dict | None = ...,
        numThreads: int = ..., batchsize: int = ..., K: int = ..., iter: int = ...,
        t0: float = ..., clean: bool = ..., rho: float = ..., modeParam: int = ...,
        batch: bool = ...) -> Array | tuple[Array, ssp.csc_array]: ...
def nmf(X: Array | SparseCSC, return_lasso: bool = False, model: dict | None = None,
        numThreads: int = -1, batchsize: int = -1, K: int = -1, iter: int = -1,
        t0: float = 1e-5, clean: bool = True, rho: float = 1.0, modeParam: int = 0,
        batch: bool = False) -> Array | tuple[Array, ssp.csc_array]:
    """Non-negative matrix factorization: ``X ~ U @ V`` with ``U >= 0`` (``K``
    columns) and ``V >= 0``. Returns ``U``, and ``V`` if ``return_lasso`` (dense
    ``X`` only). The other parameters are those of :func:`trainDL`."""
    lambda1 = 0
    U = trainDL(X, model=model, numThreads=numThreads, batchsize=batchsize, K=K, iter=iter,
                t0=t0, clean=clean, rho=rho, verbose=False, modeParam=modeParam, batch=batch,
                lambda1=lambda1, mode=PENALTY, posAlpha=True, posD=True, whiten=False)
    if not return_lasso:
        return U
    if ssp.issparse(X):
        raise ValueError("sparse matrix for lasso not yet implemented")
    V = lasso(X, D=U, return_reg_path=False, numThreads=numThreads, lambda1=lambda1,
              mode=PENALTY, pos=True)
    return U, V


@overload
def nnsc(X: Array, return_lasso: Literal[False] = False, model: dict | None = ...,
         lambda1: float | None = ..., numThreads: int = ..., batchsize: int = ..., K: int = ...,
         iter: int = ..., t0: float = ..., clean: bool = ..., rho: float = ...,
         modeParam: int = ..., batch: bool = ...) -> Array: ...
@overload
def nnsc(X: Array, return_lasso: Literal[True], model: dict | None = ...,
         lambda1: float | None = ..., numThreads: int = ..., batchsize: int = ..., K: int = ...,
         iter: int = ..., t0: float = ..., clean: bool = ..., rho: float = ...,
         modeParam: int = ..., batch: bool = ...) -> tuple[Array, ssp.csc_array]: ...
@overload
def nnsc(X: Array, return_lasso: bool = ..., model: dict | None = ...,
         lambda1: float | None = ..., numThreads: int = ..., batchsize: int = ..., K: int = ...,
         iter: int = ..., t0: float = ..., clean: bool = ..., rho: float = ...,
         modeParam: int = ..., batch: bool = ...) -> Array | tuple[Array, ssp.csc_array]: ...
def nnsc(X: Array, return_lasso: bool = False, model: dict | None = None,
         lambda1: float | None = None, numThreads: int = -1, batchsize: int = -1, K: int = -1,
         iter: int = -1, t0: float = 1e-5, clean: bool = True, rho: float = 1.0,
         modeParam: int = 0, batch: bool = False) -> Array | tuple[Array, ssp.csc_array]:
    """Non-negative sparse coding: ``min 0.5 ||X - U V||_F^2 + lambda1 ||V||_1``
    with ``U >= 0`` (``K`` columns) and ``V >= 0``. Returns ``U``, and ``V`` if
    ``return_lasso``. The other parameters are those of :func:`trainDL`."""
    if lambda1 is None:
        raise ValueError("nnsc : lambda1 must be defined")
    U = trainDL(X, model=model, numThreads=numThreads, batchsize=batchsize, K=K, iter=iter,
                t0=t0, clean=clean, rho=rho, verbose=False, modeParam=modeParam, batch=batch,
                lambda1=lambda1, mode=PENALTY, posAlpha=True, posD=True, whiten=False)
    if not return_lasso:
        return U
    V = lasso(X, D=U, return_reg_path=False, numThreads=numThreads, lambda1=lambda1,
              mode=PENALTY, pos=True)
    return U, V


@overload
def archetypalAnalysis(X: Array, p: int = ..., Z0: Array | None = ...,
                       returnAB: Literal[False] = False, robust: bool = ...,
                       epsilon: float = ..., computeXtX: bool = ..., stepsFISTA: int = ...,
                       stepsAS: int = ..., randominit: bool = ..., numThreads: int = ...) -> Array: ...
@overload
def archetypalAnalysis(X: Array, p: int = ..., Z0: Array | None = ..., *,
                       returnAB: Literal[True], robust: bool = ..., epsilon: float = ...,
                       computeXtX: bool = ..., stepsFISTA: int = ..., stepsAS: int = ...,
                       randominit: bool = ..., numThreads: int = ...) -> tuple[Array, ssp.csc_array, ssp.csc_array]: ...
@overload
def archetypalAnalysis(X: Array, p: int = ..., Z0: Array | None = ..., returnAB: bool = ...,
                       robust: bool = ..., epsilon: float = ..., computeXtX: bool = ...,
                       stepsFISTA: int = ..., stepsAS: int = ..., randominit: bool = ...,
                       numThreads: int = ...) -> Array | tuple[Array, ssp.csc_array, ssp.csc_array]: ...
def archetypalAnalysis(
    X: Array, p: int = 10, Z0: Array | None = None, returnAB: bool = False,
    robust: bool = False, epsilon: float = 1e-3, computeXtX: bool = False,
    stepsFISTA: int = 3, stepsAS: int = 50, randominit: bool = False,
    numThreads: int = -1) -> Array | tuple[Array, ssp.csc_array, ssp.csc_array]:
    """Archetypal analysis: learns ``p`` archetypes ``Z = X @ B``, convex
    combinations of the signals, such that each signal is close to a convex
    combination of the archetypes, ``X ~ Z @ A``.

    Parameters
    ----------
    p : number of archetypes (ignored if ``Z0`` is given).
    Z0 : initial archetypes.
    returnAB : also return the sparse matrices ``A`` and ``B``.
    robust : use a Huber loss of width ``epsilon`` instead of the square loss.
    computeXtX : precompute ``X.T @ X`` (faster, uses more memory).
    stepsFISTA, stepsAS : number of alternations solved with FISTA, then with
        the (exact) active-set method.
    randominit : random initialization instead of the first ``p`` signals.
    """
    if Z0 is None:
        Z, A, B = spams_wrap.archetypalAnalysis(X, p, robust, epsilon, computeXtX, stepsFISTA,
                                                stepsAS, randominit, numThreads)
    else:
        Z, A, B = spams_wrap.archetypalAnalysisInit(X, Z0, robust, epsilon, computeXtX,
                                                    stepsFISTA, stepsAS, numThreads)
    if returnAB:
        return Z, _csc(A), _csc(B)
    return Z


def decompSimplex(X: Array, Z: Array, computeXtX: bool = False,
                  numThreads: int = -1) -> ssp.csc_array:
    """Decomposes each column of ``X`` as a convex combination of the columns of
    ``Z``: ``min ||x - Z alpha||_2^2  s.t.  alpha >= 0, sum(alpha) = 1``."""
    return _csc(spams_wrap.decompSimplex(X, Z, computeXtX, numThreads))


def im2col_sliding(A: Array, m: int, n: int, RGB: bool = False) -> Array:
    """Extracts all the overlapping ``m x n`` patches of the image ``A`` as the
    columns of a matrix. For an RGB image, ``A`` has shape ``(height, 3 * width)``
    (the three channels side by side) and the patches are ``m x n x 3``."""
    mm, nn = A.shape[:2]
    M = m * n
    N = (mm - m + 1) * (nn - n + 1)
    B = np.empty((M, N), dtype=A.dtype, order="F")
    spams_wrap.im2col_sliding(A, B, m, n, RGB)
    return B


def displayPatches(D: Array) -> npt.NDArray[np.float64]:
    """Arranges the columns of ``D`` (square grayscale patches, or square RGB
    patches with 3 * n * n rows) in a grid image with values in [0, 1], for
    display. Returns an array of shape ``(height, width, channels)``."""
    n, K = D.shape
    V = 1
    sizeEdge = int(np.sqrt(n))
    if sizeEdge * sizeEdge != n:
        V = 3
        sizeEdge = int(np.sqrt(n / V))

    p = 4.5
    if np.min(D) >= 0:
        me = 0
        sig = np.sqrt(np.mean(D * D))
    else:
        me = np.mean(D)
        sig = np.sqrt(np.mean((D - me) * (D - me)))
    D = D - me
    D = np.minimum(np.maximum(D, -p * sig), p * sig)
    M = np.max(D)
    m = np.min(D)
    D = (D - m) / (M - m)
    nBins = int(np.ceil(np.sqrt(K)))
    tmp = np.zeros(((sizeEdge + 1) * nBins + 1, (sizeEdge + 1) * nBins + 1, V), order='F')
    for ii in range(nBins):
        for jj in range(nBins):
            ix = ii * nBins + jj
            if ix >= K:
                break
            patch = D[0:n, ix].reshape((sizeEdge, sizeEdge, V), order='F')
            tmp[ii * (sizeEdge + 1) + 1:(ii + 1) * (sizeEdge + 1),
                jj * (sizeEdge + 1) + 1:(jj + 1) * (sizeEdge + 1), :] = patch
    return tmp


# ---------------------------------------------------------------------------------- group structures

def simpleGroupTree(degrees: list[int] | npt.ArrayLike) -> GroupStruct:
    """Makes a complete tree group structure in which the nodes of depth ``k``
    have ``degrees[k]`` children."""
    return spams_wrap.simpleGroupTree(degrees)


def readGroupStruct(file: str) -> GroupStruct:
    """Reads a group structure from a text file (same format as
    :func:`groupStructOfString`)."""
    return spams_wrap.readGroupStruct(file)


def groupStructOfString(s: str) -> GroupStruct:
    """Parses a group structure. Each line describes a group::

        id weight [variables] -> children

    e.g. ``"0 1. [] -> 1 4"`` or ``"1 1. [0 1 2] -> 2"``."""
    return spams_wrap.groupStructOfString(s)


def graphOfGroupStruct(gstruct: GroupStruct) -> Graph:
    """Converts a group structure into the graph structure used by
    :func:`fistaGraph`, :func:`proximalGraph` and :func:`structTrainDL`."""
    eta_g, groups, groups_var = spams_wrap.graphOfGroupStruct(gstruct)
    return {'eta_g': eta_g, 'groups': _csc(groups), 'groups_var': _csc(groups_var)}


def treeOfGroupStruct(gstruct: GroupStruct) -> tuple[IntArray, Tree, int]:
    """Converts a tree group structure into the tree structure used by
    :func:`fistaTree`, :func:`proximalTree` and :func:`structTrainDL`.

    Returns ``(perm, tree, nbvars)``: the variables must be reordered by the
    permutation ``perm`` (empty if not needed), and ``nbvars`` is their number.
    """
    nbvars, perm, eta_g, groups, own_variables, N_own_variables = \
        spams_wrap.treeOfGroupStruct(gstruct)
    tree = {'eta_g': eta_g, 'groups': _csc(groups), 'own_variables': own_variables,
            'N_own_variables': N_own_variables}
    return perm, tree, nbvars
