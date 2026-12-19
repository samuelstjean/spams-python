import numpy as np
import scipy.sparse as ssp
import scipy.linalg
import spams
import time


import pytest
from numpy.testing import assert_allclose

FLOATS = [np.float32, np.float64]


def sprand(m, n, density, dtype):
    """Random CSC array with int32 indices (scipy < 1.13 makes int64 ones, which
    SPAMS refuses rather than copy)."""
    A = ssp.random_array((m, n), density=density, format="csc", dtype=dtype)
    A.indices = A.indices.astype(np.int32)
    A.indptr = A.indptr.astype(np.int32)
    return A


def assert_close(actual, expected, myfloat):
    """Elementwise comparison with a tolerance suited to the precision: float32
    sums of many terms are only good to ~1e-5 of the largest entry."""
    if myfloat == np.float32:
        assert_allclose(actual, expected, rtol=1e-4, atol=1e-4 * np.abs(expected).max())
    else:
        assert_allclose(actual, expected, rtol=1e-7, atol=1e-10 * np.abs(expected).max())

@pytest.mark.parametrize("myfloat", FLOATS)
def test_sort(myfloat):
    n = 2000000
    X = np.asfortranarray(np.random.normal(size=(n,)), dtype=myfloat)
    return assert_allclose(np.sort(X), spams.sort(X,True))


@pytest.mark.parametrize("myfloat", FLOATS)
def test_calcAAt(myfloat):
    """
    test A * A'
    """
    m = 200
    n = 200000
    d = 0.05
    A = sprand(m, n, d, myfloat)
    assert_close(spams.calcAAt(A), (A @ A.T).toarray(), myfloat)


@pytest.mark.parametrize("myfloat", FLOATS)
def test_calcXAt(myfloat):
    m = 200
    n = 200000
    d = 0.05
    A = sprand(m, n, d, myfloat)
    X = np.asfortranarray(np.random.normal(size=(64, n)), dtype=myfloat)
    assert_close(spams.calcXAt(X,A), X @ A.T, myfloat)


@pytest.mark.parametrize("myfloat", FLOATS)
def test_calcXY(myfloat):
    X = np.asfortranarray(np.random.normal(size=(64, 200)), dtype=myfloat)
    Y = np.asfortranarray(np.random.normal(size=(200, 20000)), dtype=myfloat)
    assert_close(spams.calcXY(X,Y), X @ Y, myfloat)


@pytest.mark.parametrize("myfloat", FLOATS)
def test_calcXYt(myfloat):
    X = np.asfortranarray(np.random.normal(size=(64, 200)), dtype=myfloat)
    Y = np.asfortranarray(np.random.normal(size=(20000, 200)), dtype=myfloat)
    assert_close(spams.calcXYt(X,Y), X @ Y.T, myfloat)


@pytest.mark.parametrize("myfloat", FLOATS)
def test_calcXtY(myfloat):
    X = np.asfortranarray(np.random.normal(size=(200, 64)), dtype=myfloat)
    Y = np.asfortranarray(np.random.normal(size=(200, 20000)), dtype=myfloat)
    assert_close(spams.calcXtY(X,Y), X.T @ Y, myfloat)


@pytest.mark.parametrize("myfloat", FLOATS)
@pytest.mark.parametrize("offset", [0, 1, 2, 3])
def test_bayer(myfloat, offset):
    # a patch of k x k RGB pixels; the Bayer mosaic keeps exactly one of the
    # three channels of each pixel
    k = 512
    X = np.asfortranarray(np.random.uniform(1, 2, size=(3 * k * k,)), dtype=myfloat)
    X0 = X.copy()
    Z = spams.bayer(X, offset)
    assert np.array_equal(X, X0)
    kept = (Z != 0).reshape(3, k * k)
    assert np.array_equal(kept.sum(axis=0), np.ones(k * k))
    # each channel holds the samples it kept unchanged, in a 2x2 periodic pattern
    assert np.array_equal(Z[Z != 0], X[Z != 0])
    channel = kept.argmax(axis=0).reshape(k, k)
    assert np.array_equal(channel, np.tile(channel[:2, :2], (k // 2, k // 2)))


@pytest.mark.parametrize("myfloat", FLOATS)
def test_conjGrad(myfloat):
    rng = np.random.default_rng(0)
    A = rng.normal(size=(5000, 500))
    A = np.asfortranarray(A.T @ A, dtype=myfloat)
    b = np.ones((A.shape[1],), dtype=myfloat)
    x0 = b
    tol = 1e-4
    itermax = int(0.5 * len(b))

    tic = time.time()
    y2 = spams.conjGrad(A, b, x0, tol, itermax)
    tac = time.time()
    print("  Time (spams): ", tac - tic)
    assert y2.dtype == myfloat
    residual = np.linalg.norm(b - A @ y2) / np.linalg.norm(b)
    print("relative residual", residual)
    # conjGrad stops when ||r||^2 <= tol, i.e. ||r|| / ||b|| <= sqrt(tol) / ||b||;
    # in float32 the recursively updated r also drifts from b - Ax (A ~ 5000)
    bound = np.sqrt(tol) / np.linalg.norm(b)
    assert residual < (20 * bound if myfloat == np.float32 else 1.01 * bound)
    # a small residual bounds the error in norm only: ||x - y|| / ||x|| <= cond(A)
    # * residual. Entry-wise, the smallest entries of x can be off by 10% or more.
    A64 = A.astype(np.float64)
    x = np.linalg.solve(A64, b)
    error = np.linalg.norm(y2 - x) / np.linalg.norm(x)
    residual64 = np.linalg.norm(b - A64 @ y2) / np.linalg.norm(b)
    assert error <= 1.01 * np.linalg.cond(A64) * residual64


@pytest.mark.parametrize("myfloat", FLOATS)
def test_invSym(myfloat):
    # a well-conditioned symmetric positive definite matrix (cond ~ 30), so
    # float32 can be checked too
    rng = np.random.default_rng(0)
    A = rng.normal(size=(2000, 1000))
    A = np.asfortranarray(A.T @ A / 2000, dtype=myfloat)
    Ainv = spams.invSym(A)
    assert Ainv.dtype == myfloat
    assert_close(Ainv, np.linalg.inv(A.astype(np.float64)), myfloat)
    eye = np.eye(A.shape[0])
    assert np.abs(A.astype(np.float64) @ Ainv - eye).max() < (1e-3 if myfloat == np.float32 else 1e-10)


@pytest.mark.parametrize("myfloat", FLOATS)
def test_normalize(myfloat):
    A = np.asfortranarray(np.random.random(size=(100, 1000)), dtype=myfloat)
    A0 = A.copy()
    B = spams.normalize(A)
    assert np.array_equal(A, A0)
    assert B.dtype == myfloat and B.flags.f_contiguous
    assert_close(np.linalg.norm(B, axis=0), np.ones(A.shape[1]), myfloat)
    assert_close(B, A / np.linalg.norm(A.astype(np.float64), axis=0), myfloat)


@pytest.mark.parametrize("myfloat", FLOATS)
@pytest.mark.parametrize("transX", [False, True])
@pytest.mark.parametrize("transY", [False, True])
def test_mult(myfloat, transX, transY):
    rng = np.random.default_rng(0)
    X = np.asfortranarray(rng.normal(size=(30, 40) if not transX else (40, 30)), dtype=myfloat)
    Y = np.asfortranarray(rng.normal(size=(40, 50) if not transY else (50, 40)), dtype=myfloat)
    XY = spams.mult(X, Y, transX, transY)
    assert XY.shape == (30, 50) and XY.flags.f_contiguous
    assert_close(XY, (X.T if transX else X) @ (Y.T if transY else Y), myfloat)


@pytest.mark.parametrize("myfloat", FLOATS)
def test_sort_descending(myfloat):
    X = np.asfortranarray(np.random.normal(size=(10000,)), dtype=myfloat)
    X0 = X.copy()
    assert np.array_equal(spams.sort(X, False), np.sort(X)[::-1])
    assert np.array_equal(X, X0)
