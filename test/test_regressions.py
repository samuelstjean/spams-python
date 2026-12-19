"""Regression tests for bugs of the former SWIG wrapper and of SPAMS itself.

Each test names the bug it guards against. Tests that used to hang or abort
the interpreter run in a subprocess, so a regression fails the test instead
of killing the test session.
"""
import gc
import subprocess
import sys

import numpy as np
import pytest
import scipy.sparse as ssp

import spams

FLOATS = [np.float32, np.float64]


def fortran(a, dtype=np.float64):
    return np.asfortranarray(a, dtype=dtype)


def data(myfloat, m=16, n=40, k=8, seed=0):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(m, n))
    D = rng.normal(size=(m, k))
    return (fortran(X / np.linalg.norm(X, axis=0), myfloat),
            fortran(D / np.linalg.norm(D, axis=0), myfloat))


def run_isolated(code, timeout=60):
    """Runs code in a fresh interpreter; returns the CompletedProcess.

    -P keeps the working directory off sys.path: run from the repository root,
    the source tree would otherwise shadow the installed package."""
    return subprocess.run([sys.executable, "-P", "-c","import numpy as np, spams\n" + code],
                          capture_output=True, text=True, errors="replace", timeout=timeout)


# --------------------------------------------------------------------------- results

@pytest.mark.parametrize("myfloat", FLOATS)
def test_omp_without_eps(myfloat):
    """omp read a dangling pointer when eps/lambda1 were not given: the float32
    result was all zeros."""
    # sizes for which the old build returned all zeros (the bug being undefined
    # behaviour, other sizes may not show it)
    X, D = data(myfloat, m=32, n=300, k=50, seed=1)
    alpha = spams.omp(X, D, L=5, numThreads=1)
    assert alpha.nnz == 5 * X.shape[1]
    ref = spams.omp(X.astype(np.float64, order="F"), D.astype(np.float64, order="F"), L=5)
    np.testing.assert_allclose(alpha.toarray(), ref.toarray(), rtol=1e-3, atol=1e-4)


@pytest.mark.parametrize("myfloat", FLOATS)
def test_omp_per_signal_arrays(myfloat):
    """Per-signal L / eps / lambda1 arrays were wrapped in a 2-D array and rejected."""
    X, D = data(myfloat)
    L = np.arange(X.shape[1]) % 4
    alpha = spams.omp(X, D, L=L)
    np.testing.assert_array_equal(np.diff(alpha.indptr), L)
    B = fortran(np.ones(X.shape), bool)
    alpha = spams.ompMask(X, D, B, L=L)
    np.testing.assert_array_equal(np.diff(alpha.indptr), L)
    alpha = spams.omp(X, D, eps=np.full(X.shape[1], 0.5, dtype=myfloat))
    assert alpha.shape == (D.shape[1], X.shape[1])


@pytest.mark.parametrize("myfloat", FLOATS)
def test_sparseProject_defaults(myfloat):
    """The default pos=0 (an int) was rejected for a bool parameter."""
    X, _ = data(myfloat)
    V = spams.sparseProject(X)
    assert V.shape == X.shape and V.dtype == myfloat


@pytest.mark.parametrize("myfloat", FLOATS)
def test_sparse_input_formats(myfloat):
    """CSR matrices were silently read as CSC (wrong result). CSC (array or
    matrix) is used as a view, other formats are refused rather than copied."""
    X, D = data(myfloat)
    W0 = np.zeros((D.shape[1], X.shape[1]), dtype=myfloat, order="F")
    kw = dict(loss="square", regul="l1", lambda1=0.05, max_it=100, numThreads=1)
    ref = spams.fistaFlat(X, D, W0, **kw)
    for sparse in (ssp.csc_array(D), ssp.csc_matrix(D)):
        np.testing.assert_allclose(spams.fistaFlat(X, sparse, W0, **kw), ref, rtol=1e-4, atol=1e-5)
    for sparse in (ssp.csr_array(D), ssp.csr_matrix(D), ssp.coo_array(D)):
        with pytest.raises(TypeError, match="tocsc"):
            spams.fistaFlat(X, sparse, W0, **kw)
    with pytest.raises(TypeError, match="tocsc"):
        spams.calcAAt(ssp.csr_array(D))


@pytest.mark.parametrize("myfloat", FLOATS)
def test_int64_sparse_indices(myfloat):
    """int64 index arrays were read as int32 (garbage); they are now refused
    rather than silently converted."""
    X, D = data(myfloat)
    A0 = spams.lasso(X, D=D, lambda1=0.1)
    A64 = ssp.csc_array((A0.data, A0.indices.astype(np.int64), A0.indptr.astype(np.int64)),
                        shape=A0.shape)
    assert A64.indices.dtype == np.int64
    with pytest.raises(TypeError, match="int32"):
        spams.cd(X, D, A64, lambda1=0.1)
    with pytest.raises(TypeError, match="int32"):
        spams.calcAAt(A64)


@pytest.mark.parametrize("myfloat", FLOATS)
def test_result_types(myfloat):
    """Sparse results are csc_array, dtypes follow the input dtype."""
    X, D = data(myfloat)
    alpha, path = spams.lasso(X[:, :2].copy(order="F"), D=D, lambda1=0.1, return_reg_path=True)
    assert isinstance(alpha, ssp.csc_array) and alpha.dtype == myfloat
    assert path.dtype == myfloat and path.flags.f_contiguous
    assert spams.calcXY(D.T.copy(order="F"), X).dtype == myfloat
    # large (zero-copy) and small (copied) results must both stay valid after gc
    big = spams.lasso(fortran(np.tile(X, 50), myfloat), D=D, lambda1=0.1)
    small = spams.lasso(X, D=D, lambda1=0.1)
    gc.collect()
    np.testing.assert_allclose(big[:, :X.shape[1]].toarray(), small.toarray())


# --------------------------------------------------------------------------- input checks

@pytest.mark.parametrize("myfloat", FLOATS)
def test_no_hidden_copies(myfloat):
    """Inputs are never converted: wrong layout or dtype must raise, not copy."""
    X, D = data(myfloat)
    with pytest.raises(TypeError, match="Fortran"):
        spams.lasso(np.ascontiguousarray(X), D=D, lambda1=0.1)
    with pytest.raises(TypeError):
        spams.lasso(X.astype(np.int64, order="F"), D=D, lambda1=0.1)
    other = np.float64 if myfloat == np.float32 else np.float32
    with pytest.raises(TypeError):
        spams.lasso(X, D=D.astype(other, order="F"), lambda1=0.1)
    with pytest.raises(TypeError):
        spams.lasso(X.tolist(), D=D, lambda1=0.1)
    with pytest.raises(TypeError):
        spams.lassoMask(X, D, fortran(np.ones(X.shape), myfloat), lambda1=0.1)


def test_read_only_arrays():
    """Read-only arrays are fine as inputs but refused where results are written
    (the SWIG wrapper wrote into them)."""
    X, D = data(np.float64)
    X.setflags(write=False)
    D.setflags(write=False)
    assert spams.lasso(X, D=D, lambda1=0.1).nnz > 0
    v = np.arange(5.0)[::-1].copy()
    v.setflags(write=False)
    import spams_wrap
    with pytest.raises(TypeError, match="writable"):
        spams_wrap.sort(v, True)
    np.testing.assert_array_equal(v, np.arange(5.0)[::-1])


@pytest.mark.parametrize("call", [
    "spams.lasso(X, D=D[:-1].copy(order='F'), lambda1=0.1)",
    "spams.cd(X, D, ssp.csc_array((D.shape[1] + 1, X.shape[1])), lambda1=0.1)",
    "spams.fistaFlat(X, D, np.zeros((D.shape[1], X.shape[1]), order='F'), loss='square', regul='nope')",
    "spams.trainDL(X, K=-5, lambda1=0.1, iter=2, verbose=False)",
    "spams.readGroupStruct('/nonexistent/spams/file')",
    "spams.graphOfGroupStruct([(0, 1., [5], [3])])",
])
def test_cpp_errors_raise(call):
    """C++ exceptions used to abort the interpreter (SIGABRT)."""
    p = run_isolated(
        "import scipy.sparse as ssp\n"
        "rng = np.random.default_rng(0)\n"
        "X = np.asfortranarray(rng.normal(size=(16, 20)))\n"
        "D = np.asfortranarray(rng.normal(size=(16, 8)))\n"
        "try:\n"
        f"    {call}\n"
        "except RuntimeError as e:\n"
        "    print('RuntimeError', e)\n")
    assert p.returncode == 0, f"crashed (code {p.returncode}): {p.stderr[-300:]}"
    assert "RuntimeError" in p.stdout


# --------------------------------------------------------------------------- group structures

TREE = """0 1. [] -> 1 4
1 1. [0 1 2] -> 2 3
4 2. [] -> 5 6
2 1. [3 4]
3 2. [5]
5 2. [6 7]
6 2.5 [8] -> 7
7 2.5 [9]
"""


def test_group_struct_roundtrip():
    gstruct = spams.groupStructOfString(TREE)
    assert len(gstruct) == 8 and gstruct[1] == (1, 1.0, [0, 1, 2], [2, 3])
    perm, tree, nbvars = spams.treeOfGroupStruct(gstruct)
    assert nbvars == 10 and perm.dtype == np.int32
    assert isinstance(tree["groups"], ssp.csc_array) and tree["groups"].dtype == bool
    graph = spams.graphOfGroupStruct(gstruct)
    assert graph["groups_var"].shape == (10, 8)


@pytest.mark.parametrize("text, msg", [
    ("abc", "Bad inode line"),               # threw an uninitialized buffer (abort)
    ("0 1. [a b] ->", "Bad integer list"),   # infinite loop
])
def test_group_struct_bad_strings(text, msg):
    p = run_isolated(f"""
try:
    spams.groupStructOfString({text!r})
except RuntimeError as e:
    print(e)
""", timeout=30)
    assert p.returncode == 0, f"crashed (code {p.returncode}): {p.stderr[-300:]}"
    assert msg in p.stdout


def test_group_struct_long_line():
    """Lines longer than 1023 characters broke the parser."""
    p = run_isolated("""
s = '0 1. [' + ' '.join(map(str, range(400))) + ']\\n'
print(len(spams.groupStructOfString(s)[0][2]))
""", timeout=30)
    assert p.returncode == 0, f"crashed (code {p.returncode}): {p.stderr[-300:]}"
    assert p.stdout.strip() == "400"


# --------------------------------------------------------------------------- float32 / dictionaries

def groups_of(n, size=10):
    return np.arange(0, n, size, dtype=np.int32)


@pytest.mark.parametrize("myfloat", FLOATS)
def test_unnormalized_dictionary_raises(myfloat):
    """With a D whose columns are not unit-norm, somp returned uninitialized
    memory and cd / l1L2BCD silently returned their starting point."""
    X, D = data(myfloat)
    D2 = fortran(D * 1.1, myfloat)
    groups = groups_of(X.shape[1])
    A0 = ssp.csc_array((D.shape[1], X.shape[1]), dtype=myfloat)
    W0 = np.zeros((D.shape[1], X.shape[1]), dtype=myfloat, order="F")
    with pytest.raises(RuntimeError, match="unit l2-norm"):
        spams.somp(X, D2, groups, L=2)
    with pytest.raises(RuntimeError, match="unit l2-norm"):
        spams.cd(X, D2, A0, lambda1=0.1)
    with pytest.raises(RuntimeError, match="unit l2-norm"):
        spams.l1L2BCD(X, D2, W0, groups, lambda1=0.1)


@pytest.mark.parametrize("myfloat", FLOATS)
def test_normalization_tolerance(myfloat):
    """The unit-norm check used 1e-6 for both dtypes, below what float32 rounding
    alone produces on tall dictionaries: float32 somp / cd / l1L2BCD failed at
    random depending on the BLAS. float64 keeps the 1e-6 tolerance."""
    X, D = data(myfloat, m=64)
    D = fortran(D.astype(np.float64) * (1 + 5e-6), myfloat)
    groups = groups_of(X.shape[1])
    A0 = ssp.csc_array((D.shape[1], X.shape[1]), dtype=myfloat)
    W0 = np.zeros((D.shape[1], X.shape[1]), dtype=myfloat, order="F")
    if myfloat == np.float64:
        with pytest.raises(RuntimeError, match="unit l2-norm"):
            spams.somp(X, D, groups, L=2)
        return
    assert spams.somp(X, D, groups, L=2).nnz > 0
    assert spams.cd(X, D, A0, lambda1=0.01).nnz > 0
    W = spams.l1L2BCD(X, D, W0, groups, lambda1=0.01)
    assert np.abs(W).max() > 0


@pytest.mark.parametrize("myfloat", FLOATS)
def test_somp_L0(myfloat):
    """somp with L=0 returned uninitialized column pointers."""
    X, D = data(myfloat)
    alpha = spams.somp(X, D, groups_of(X.shape[1]), L=0)
    assert alpha.shape == (D.shape[1], X.shape[1])
    assert alpha.nnz == 0
    np.testing.assert_array_equal(alpha.indptr, 0)


@pytest.mark.parametrize("myfloat", FLOATS)
@pytest.mark.parametrize("groups, msg", [
    ([], "empty"),
    ([1, 20], "zero"),
    ([0, 20, 20], "increasing"),
    ([0, 40], "consistent"),     # X has 40 signals: a group starting at 40 is past the end
])
def test_invalid_groups(myfloat, groups, msg):
    """somp / l1L2BCD read past the group list (empty list) or past X (last group
    start not checked), and leaked when a check failed."""
    X, D = data(myfloat)
    groups = np.array(groups, dtype=np.int32)
    W0 = np.zeros((D.shape[1], X.shape[1]), dtype=myfloat, order="F")
    with pytest.raises(RuntimeError, match=msg):
        spams.somp(X, D, groups, L=2)
    with pytest.raises(RuntimeError, match=msg):
        spams.l1L2BCD(X, D, W0, groups, lambda1=0.1)


def test_archetypal_float32_terminates():
    """The active-set solver stopped on a step below 1e-10, which float32 never
    reaches: float32 archetypalAnalysis / decompSimplex ran up to 100*p
    iterations each (hours). Takes ~0.2 s now."""
    p = run_isolated("""
rng = np.random.default_rng(0)
X = rng.normal(size=(64, 1000))
X = np.asfortranarray(X / np.linalg.norm(X, axis=0), dtype=np.float32)
Z = spams.archetypalAnalysis(X, p=16, computeXtX=True, stepsFISTA=0, stepsAS=10, numThreads=1)
alpha = spams.decompSimplex(X, Z, computeXtX=True, numThreads=1)
print(Z.dtype, alpha.dtype, np.isfinite(Z).all())
""", timeout=60)
    assert p.returncode == 0, p.stderr[-300:]
    assert p.stdout.split()[-3:] == ["float32", "float32", "True"]


def test_multithreaded_blas_calls():
    """SPAMS calls BLAS from its OpenMP threads. An OpenBLAS with another
    threading layer (pthreads, or another OpenMP runtime, as on Windows with
    MSVC's vcomp) can oversubscribe, hang or corrupt memory there. Results
    with 4 threads must match the single-threaded ones, run after run."""
    p = run_isolated("""
rng = np.random.default_rng(0)
unit = lambda a: np.asfortranarray(a / np.linalg.norm(a, axis=0))
X, D = unit(rng.normal(size=(256, 2000))), unit(rng.normal(size=(256, 512)))
Y, W0 = np.asfortranarray(rng.normal(size=(256, 64))), np.zeros((512, 64), order="F")
cases = {
    "lasso": lambda t: spams.lasso(X, D, lambda1=0.1, numThreads=t).toarray(),
    "omp": lambda t: spams.omp(X, D, L=20, numThreads=t).toarray(),
    "fistaFlat": lambda t: spams.fistaFlat(Y, D, W0, lambda1=0.05, regul="l1",
                                           loss="square", max_it=50, numThreads=t),
}
worst = 0.0
for name, f in cases.items():
    ref = f(1)
    for _ in range(10):
        worst = max(worst, np.abs(f(4) - ref).max() / np.abs(ref).max())
print("worst", worst)
""", timeout=300)
    assert p.returncode == 0, p.stderr[-300:]
    assert float(p.stdout.split()[-1]) < 1e-10, p.stdout


@pytest.mark.parametrize("myfloat", FLOATS)
def test_archetypal_dtypes_agree(myfloat):
    """float32 archetypes are a sensible approximation of the float64 ones."""
    rng = np.random.default_rng(0)
    X = rng.normal(size=(32, 500))
    X = X / np.linalg.norm(X, axis=0)
    kw = dict(p=8, computeXtX=True, stepsFISTA=0, stepsAS=10, numThreads=1)
    Z = spams.archetypalAnalysis(fortran(X, myfloat), **kw)
    alpha = spams.decompSimplex(fortran(X, myfloat), Z, computeXtX=True)
    assert Z.dtype == myfloat and alpha.dtype == myfloat
    # convex combinations: alpha >= 0 (up to rounding), columns summing to 1
    assert alpha.data.min() >= -100 * np.finfo(myfloat).eps
    np.testing.assert_allclose(alpha.sum(axis=0), 1, rtol=1e-4)
    Z64 = spams.archetypalAnalysis(fortran(X), **kw)
    a64 = spams.decompSimplex(fortran(X), Z64, computeXtX=True)
    err = np.linalg.norm(X - Z @ alpha)
    err64 = np.linalg.norm(X - Z64 @ a64)
    assert err <= 1.01 * err64


def test_nnsc_codes_non_negative():
    """nnsc (non-negative sparse coding) returned codes V with negative entries:
    its lasso step did not pass pos=True."""
    rng = np.random.default_rng(0)
    X = fortran(np.abs(rng.normal(size=(32, 500))))
    U, V = spams.nnsc(X, return_lasso=True, lambda1=0.1, K=10, iter=20, numThreads=1)
    assert U.min() >= 0
    assert V.min() >= 0
    U, V = spams.nmf(X, return_lasso=True, K=10, iter=20, numThreads=1)
    assert U.min() >= 0 and V.min() >= 0


# --------------------------------------------------------------------------- python API

@pytest.mark.parametrize("channels", [1, 3])
def test_displayPatches(channels):
    """displayPatches never detected RGB patches (3 * n * n rows) and failed on them."""
    k, K = 8, 10
    D = fortran(np.random.default_rng(0).normal(size=(channels * k * k, K)))
    img = spams.displayPatches(D)
    bins = 4                                  # ceil(sqrt(10))
    assert img.shape == ((k + 1) * bins + 1, (k + 1) * bins + 1, channels)
    assert img.min() >= 0 and img.max() <= 1
    # first patch, first channel, in place
    patch = img[1:k + 1, 1:k + 1, 0]
    assert np.corrcoef(patch.ravel(order="F"), D[:k * k, 0])[0, 1] > 0.99


def test_public_api_documented():
    import inspect
    public = [f for name, f in inspect.getmembers(spams, inspect.isfunction)
              if not name.startswith("_")]
    assert len(public) >= 40
    missing = [f.__name__ for f in public if not (f.__doc__ or "").strip()]
    assert not missing, f"functions without docstring: {missing}"


# --------------------------------------------------------------------------- memory leaks

def rss_mb():
    try:
        import psutil
        return psutil.Process().memory_info().rss / 2**20
    except ImportError:
        pass
    try:
        with open("/proc/self/statm") as f:
            import os
            return int(f.read().split()[1]) * os.sysconf("SC_PAGE_SIZE") / 2**20
    except OSError:
        pytest.skip("no way to measure memory on this platform (install psutil)")


@pytest.mark.parametrize("name, call, n", [
    # the SWIG wrapper leaked every array returned through an output argument
    ("lasso path", lambda X, D: spams.lasso(X[:, :1].copy(order="F"), D=D, lambda1=0.1,
                                            return_reg_path=True), 400),
    ("trainDL model", lambda X, D: spams.trainDL(X, return_model=True, K=256, lambda1=0.1, iter=2,
                                                 verbose=False), 100),
    ("archetypal A, B", lambda X, D: spams.archetypalAnalysis(X, p=8, returnAB=True, stepsAS=2,
                                                              numThreads=1), 300),
    ("group structures", lambda X, D: (spams.treeOfGroupStruct(spams.groupStructOfString(TREE)),
                                       spams.graphOfGroupStruct(spams.groupStructOfString(TREE))),
     5000),
])
def test_no_leaks(name, call, n):
    rng = np.random.default_rng(0)
    X = fortran(rng.normal(size=(64, 500)))
    D = fortran(rng.normal(size=(64, 256)))
    call(X, D)
    gc.collect()
    before = rss_mb()
    for _ in range(n):
        call(X, D)
    gc.collect()
    growth = rss_mb() - before
    # the old wrapper leaked 12 MB to 200 MB here
    assert growth < 5, f"{name}: memory grew by {growth:.1f} MB over {n} calls"
