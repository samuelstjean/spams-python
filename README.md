spams-python
============

# Install

This (unofficial) version includes pre-built wheels for python 3 on windows, mac (with openmp support) and linux and can be installed with ``pip install spams-bin``.

The source code for this fork is also available at https://github.com/samuelstjean/spams-python/

# What is it?

A swig-regenerated rehost of the python version of SPArse Modeling Software (SPAMS) 2.6, available at http://spams-devel.gforge.inria.fr/downloads.html

Disclaimer : I am not the author of the package, I just host a patched version which builds on recent gcc and python 3 for (mostly my) convenience. Most of the patches were taken from https://aur.archlinux.org/packages/python-spams-svn/

As such, I can probably help out with small stuff, but for technical and theoretical details please contact the original authors at http://spams-devel.gforge.inria.fr/contacts.html

You can find the original swig wrapper to re-generate these files on the branch swig_generator at https://github.com/samuelstjean/spams-python/tree/swig_generator

# Improvements from the original version

+ Automatic build system with meson
+ Pytest for testing
+ Newer swig wrappers
+ Fixed internal naming clash for newer openmp namespace and the orthogonal matching pursuit (omp) function
+ Fixed C++20 deprecation issues with templates
+ Fixed undefined behavior with openmp and passing 0 as the number of cores (it now defaults to 1)
+ Fixed a positivity bug with spams.lassoWeighted
+ Probably other stuff

# AI-assisted changes (nanobind rewrite, version 2.7.0)

The changes below were made with the help of an AI coding assistant (Claude Code), i.e. they are largely "vibecoded": they were tested (see the test suite), but not written by hand. The sections above describe the fork before these changes; some of their statements (e.g. the SWIG wrappers) no longer apply.

+ New python wrapper written with [nanobind](https://github.com/wjakob/nanobind) in `spams_wrap/bindings.cpp`, replacing the generated SWIG code (the SWIG wrapper is still on the swig_generator branch)
    + numpy is only used through its python API: it is needed at runtime but not to build the package, and there is no numpy ABI to match
    + C++ errors are raised as python exceptions instead of aborting the interpreter
    + No more memory leaks of returned arrays (trainDL models, regularization paths, archetypal analysis, group structures)
    + Large results are handed to numpy without copies; the GIL is released during computations
    + Inputs are never copied: arrays with the wrong dtype, order or shape raise a clear error; read-only arrays are refused where results are written
+ Stable ABI: a single `cp312-abi3` wheel per platform works on every python >= 3.12
+ Requires python >= 3.12, numpy >= 1.26 and scipy >= 1.12 (the oldest versions are tested in CI)
+ Windows wheels are built with clang-cl instead of MSVC, against the OpenMP build of OpenBLAS from conda-forge: SPAMS and OpenBLAS now share a single OpenMP runtime (LLVM's libomp) instead of mixing MSVC's vcomp with OpenBLAS's own threads, which could oversubscribe the CPU or hang with `numThreads > 1`
+ Linux and Windows wheels bundle an OpenBLAS built by the CI with OpenMP (version set by `OPENBLAS_VERSION` in the workflow), with OpenBLAS's recommended options for redistributed builds, limited to what SPAMS uses (real single and double precision BLAS and LAPACK) and to x86_64 CPUs from Intel Haswell (2013) and AMD Zen (2017) on, and tested, instead of the Fedora and conda-forge packages
+ Linux and Windows wheels are compiled for x86-64-v3 (AVX2, FMA) like their OpenBLAS (meson option `cpu_baseline`): on an older CPU, importing spams raises an ImportError instead of crashing Python; build from source there (`pip install --no-binary spams-bin spams-bin`)
+ Sparse matrices are now returned as scipy sparse arrays (`csc_array`) instead of `csc_matrix`. Note that for sparse arrays `*` is the elementwise product: use `@` for matrix products (e.g. `D @ alpha`). Both `csc_array` and `csc_matrix` are accepted as inputs; other sparse formats or int64 indices raise an error instead of being silently copied (convert with `.tocsc()`, and `A.indices = A.indices.astype(np.int32); A.indptr = A.indptr.astype(np.int32)` for indices: some scipy < 1.13 functions such as `random_array` make int64 ones)
+ Sparse inputs in CSR (or other) format are now refused; they were misread as CSC, giving wrong results
+ Docstrings and type hints for the python API (checked with mypy in CI), with exact return types for the functions whose result depends on a flag (e.g. `lasso(..., return_reg_path=True)` returns a tuple); type stubs with argument names for the compiled module, and `py.typed` markers
+ Bug fixes
    + omp and ompMask read a dangling pointer when eps or lambda1 was not given (float32 results were all zeros)
    + omp and ompMask rejected per-signal arrays for L, eps and lambda1
    + sparseProject failed with its default arguments
    + Hangs and crashes when parsing malformed group structures
    + float32 archetypalAnalysis and decompSimplex never converged (they ran for hours): the active-set stopping threshold was below float32 precision
    + float32 somp, cd and l1L2BCD failed at random on tall dictionaries: the unit-norm check of D now uses a tolerance suited to float32 (float64 is unchanged)
    + somp, cd and l1L2BCD now raise an error when the columns of D are not unit-norm; somp returned garbage and cd / l1L2BCD returned their starting point unchanged
    + somp with L=0 returned garbage, and somp / l1L2BCD read out of bounds on empty or inconsistent group lists (they now raise an error)
    + nnsc returned negative codes (V); they are now constrained to be non-negative like in nmf
    + displayPatches failed on RGB patches
+ Tests: all tests run in both float32 and float64 and check their results, plus regression tests for each bug above (`test/test_regressions.py`)
