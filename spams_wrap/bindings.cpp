// nanobind bindings for the SPAMS C++ library.
//
// This module is the low-level layer used by the `spams` Python package and
// is not meant to be called directly. Each function forwards to one of the
// `_xxx<T>` templates of spams.h / groups-graph.h.
//
// Conventions
// -----------
// * Dense matrices are 2-D Fortran-contiguous numpy arrays, vectors are 1-D
//   contiguous arrays. Inputs are never copied: SPAMS works on views of the
//   numpy buffers. The dtype must match exactly (float32 or float64; int32
//   for index vectors; bool for masks), as with the former SWIG wrapper.
// * Sparse matrices are scipy CSC objects (csc_array or csc_matrix) with int32
//   indices; other formats are refused, never converted. Sparse results are returned as
//   (indptr, indices, data, (m, n)) tuples and wrapped by the Python layer.
// * Inputs are read through the Python buffer protocol, outputs are numpy
//   arrays: small results are copied into a fresh numpy array (cheapest for
//   tiny problems), large ones are handed to numpy without copying, the C++
//   object owning the buffer being freed by a capsule when the last numpy
//   array referencing it dies.
// * Only the stable ABI of Python 3.12 is used (meson builds with
//   Py_LIMITED_API): keep it that way, so that one abi3 wheel serves every
//   Python >= 3.12.
// * After changing a signature, regenerate the stubs:
//   python -m nanobind.stubgen -m spams_wrap._spams_wrap -o spams_wrap/_spams_wrap.pyi, then
//   replace "-> object" by "-> Any" (and import Any): the results are tuples typed in spams.py
// * The GIL is released for the whole duration of every computation.
// * The float32 or float64 implementation is chosen from the dtype of the
//   first argument.

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>

#include <climits>
#include <cstring>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "spams.h"
#include "groups-graph.h"

namespace nb = nanobind;

namespace {

// ---------------------------------------------------------------------------
// numpy objects, looked up once at import time (numpy is only used through
// its Python API: no numpy headers are needed to build this module).

struct Numpy {
  nb::object empty, f64, f32, i32, b;
  nb::object s_dtype = nb::steal(PyUnicode_InternFromString("dtype"));
  nb::object s_format = nb::steal(PyUnicode_InternFromString("format"));
} *np_ = nullptr;

void init_numpy() {
  nb::module_ np = nb::module_::import_("numpy");
  nb::object dtype = np.attr("dtype");
  np_ = new Numpy{np.attr("empty"), dtype("float64"), dtype("float32"), dtype("int32"),
                  dtype("bool")};
}

template <typename T> nb::handle np_dtype() {
  if constexpr (std::is_same_v<T, double>) return np_->f64;
  else if constexpr (std::is_same_v<T, float>) return np_->f32;
  else if constexpr (std::is_same_v<T, int>) return np_->i32;
  else return np_->b;
}

template <typename T> constexpr const char *dtype_name() {
  if constexpr (std::is_same_v<T, double>) return "float64";
  else if constexpr (std::is_same_v<T, float>) return "float32";
  else if constexpr (std::is_same_v<T, int>) return "int32";
  else return "bool";
}

// True if obj (numpy array or scipy sparse matrix) has a float32 dtype.
bool is_float32(nb::handle obj) {
  PyObject *dt = PyObject_GetAttr(obj.ptr(), np_->s_dtype.ptr());
  if (!dt) {
    PyErr_Clear();
    return false;
  }
  nb::object d = nb::steal(dt);
  if (dt == np_->f64.ptr()) return false;  // fast paths: builtin dtypes are singletons
  if (dt == np_->f32.ptr()) return true;
  return d.equal(np_->f32);
}

// Does a PEP 3118 format string describe T (native byte order)?
template <typename T> bool format_is(const char *fmt, Py_ssize_t itemsize) {
  if (!fmt) return false;
  if (*fmt == '@' || *fmt == '=') ++fmt;
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
  else if (*fmt == '>' || *fmt == '!') ++fmt;
#else
  else if (*fmt == '<') ++fmt;
#endif
  if (fmt[0] == 0 || fmt[1] != 0 || itemsize != (Py_ssize_t) sizeof(T)) return false;
  char c = fmt[0];
  if constexpr (std::is_same_v<T, double>) return c == 'd';
  else if constexpr (std::is_same_v<T, float>) return c == 'f';
  else if constexpr (std::is_same_v<T, int>) return c == 'i' || c == 'l';
  else return c == '?';
}

[[noreturn]] void bad_arg(const char *name, const char *what, const char *dtype) {
  std::string msg = std::string("argument '") + name + "' must be a " + what +
                    " of dtype " + dtype;
  throw nb::type_error(msg.c_str());
}

// ---------------------------------------------------------------------------
// Inputs: zero-copy views on numpy arrays, through the buffer protocol. A
// holder keeps the buffer acquired for the duration of the call; holders must
// be created and destroyed while the GIL is held.

template <typename T> struct Buffer {
  Py_buffer view{};
  bool acquired = false;

  Buffer() = default;
  Buffer(const Buffer &) = delete;
  Buffer &operator=(const Buffer &) = delete;
  ~Buffer() { release(); }
  void release() {
    if (acquired) PyBuffer_Release(&view);
    acquired = false;
  }

  // Acquires an ndim-dimensional buffer of T, contiguous in `order` ('C' or
  // 'F'); returns false (with no Python error set) if obj does not match.
  bool acquire(nb::handle obj, int ndim, char order, bool writable) {
    release();
    int flags = PyBUF_FORMAT | PyBUF_STRIDES | (writable ? PyBUF_WRITABLE : 0);
    if (PyObject_GetBuffer(obj.ptr(), &view, flags) != 0) {
      PyErr_Clear();
      return false;
    }
    acquired = true;
    return view.ndim == ndim && format_is<T>(view.format, view.itemsize) &&
           PyBuffer_IsContiguous(&view, order);
  }

  void require(nb::handle obj, int ndim, char order, bool writable, const char *name) {
    if (!acquire(obj, ndim, order, writable)) {
      std::string what = std::string(writable ? "writable " : "") +
                         (ndim == 2 ? "2-D Fortran-ordered array" : "contiguous 1-D array");
      bad_arg(name, what.c_str(), dtype_name<T>());
    }
    for (int i = 0; i < ndim; ++i)
      if (view.shape[i] > INT_MAX)
        throw nb::value_error("array too large for SPAMS (dimension > 2^31)");
  }

  T *data() const { return static_cast<T *>(view.buf); }
  int dim(int i) const { return (int) view.shape[i]; }
};

template <typename T, bool Writable = false> struct DenseIn {
  Buffer<T> buf;
  std::optional<Matrix<T>> mat;

  DenseIn(nb::handle h, const char *name) {
    buf.require(h, 2, 'F', Writable, name);
    mat.emplace(buf.data(), buf.dim(0), buf.dim(1));
  }
  Matrix<T> *get() { return &*mat; }
};

template <typename T, bool Writable = false> struct VectorIn {
  Buffer<T> buf;
  std::optional<Vector<T>> vec;

  VectorIn(nb::handle h, const char *name) {
    buf.require(h, 1, 'C', Writable, name);
    vec.emplace(buf.data(), buf.dim(0));
  }
  Vector<T> *get() { return &*vec; }
};

// True if obj looks like a scipy sparse matrix or array (has a `format`).
bool is_sparse(nb::handle obj) {
  PyObject *fmt = PyObject_GetAttr(obj.ptr(), np_->s_format.ptr());
  if (!fmt) {
    PyErr_Clear();
    return false;
  }
  Py_DECREF(fmt);
  return true;
}

// A scipy CSC sparse matrix (csc_array or csc_matrix) with int32 indices, used
// as a view. Other formats or index types are refused rather than converted,
// so that no large copy is ever made behind the caller's back.
template <typename T> struct SparseIn {
  Buffer<T> data;
  Buffer<int> indptr, indices;
  std::unique_ptr<SpMatrix<T>> mat;

  SparseIn(nb::handle h, const char *name) {
    PyObject *fmt = PyObject_GetAttr(h.ptr(), np_->s_format.ptr());
    if (!fmt) {
      PyErr_Clear();
      bad_arg(name, "scipy CSC sparse matrix", dtype_name<T>());
    }
    nb::object format = nb::steal(fmt);
    if (!PyUnicode_Check(fmt) || PyUnicode_CompareWithASCIIString(fmt, "csc") != 0) {
      std::string msg = std::string("argument '") + name +
                        "' must be a CSC sparse matrix (got format '" +
                        nb::cast<std::string>(nb::str(format)) +
                        "'); convert it with .tocsc()";
      throw nb::type_error(msg.c_str());
    }

    nb::tuple shape = nb::cast<nb::tuple>(h.attr("shape"));
    long long m = nb::cast<long long>(shape[0]), n = nb::cast<long long>(shape[1]);
    if (m > INT_MAX || n > INT_MAX)
      throw nb::value_error("sparse matrix too large for SPAMS (dimension > 2^31)");

    if (!data.acquire(h.attr("data"), 1, 'C', false))
      bad_arg(name, "CSC sparse matrix", dtype_name<T>());
    if (!indptr.acquire(h.attr("indptr"), 1, 'C', false) ||
        !indices.acquire(h.attr("indices"), 1, 'C', false)) {
      std::string msg = std::string("argument '") + name +
                        "' must have int32 index arrays (indptr, indices); SPAMS does not "
                        "support int64 indices (some scipy operations make them): convert with "
                        "A.indices = A.indices.astype(np.int32); A.indptr = A.indptr.astype(np.int32)";
      throw nb::type_error(msg.c_str());
    }

    if (indptr.view.shape[0] != n + 1)
      throw nb::value_error("sparse matrix: indptr must have n + 1 entries");
    if (indices.view.shape[0] != data.view.shape[0])
      throw nb::value_error("sparse matrix: indices and data sizes differ");
    if (indptr.data()[0] != 0 || indptr.data()[n] > data.view.shape[0])
      throw nb::value_error("sparse matrix: inconsistent indptr");

    int *pB = indptr.data();
    mat = std::make_unique<SpMatrix<T>>(data.data(), indices.data(), pB, pB + 1, (int) m,
                                        (int) n, (int) data.view.shape[0]);
  }
  SpMatrix<T> *get() { return mat.get(); }
};

// Either a dense or a sparse matrix (SPAMS Data<T> / AbstractMatrixB<T>).
template <typename T> struct AnyIn {
  std::optional<DenseIn<T>> dense;
  std::optional<SparseIn<T>> sparse;

  AnyIn(nb::handle h, const char *name) {
    if (is_sparse(h)) sparse.emplace(h, name);
    else dense.emplace(h, name);
  }
  Data<T> *data() {
    return dense ? static_cast<Data<T> *>(dense->get()) : sparse->get();
  }
  AbstractMatrixB<T> *absb() {
    return dense ? static_cast<AbstractMatrixB<T> *>(dense->get()) : sparse->get();
  }
};

// Python str or None, passed to SPAMS as char* (nullptr for None).
using OptStr = std::optional<std::string>;
struct CStr {
  OptStr s;
  explicit CStr(OptStr v) : s(std::move(v)) {}
  char *get() { return s ? s->data() : nullptr; }
};

std::vector<int> int_list(nb::handle seq) {
  std::vector<int> out;
  for (nb::handle item : seq) out.push_back(nb::cast<int>(item));
  return out;
}

// Group structure: list of (node, weight, [vars], [children]) tuples.
template <typename T> struct TreeDel {
  void operator()(std::vector<StructNodeElem<T> *> *t) const { del_gstruct(t); }
};
template <typename T>
using TreePtr = std::unique_ptr<std::vector<StructNodeElem<T> *>, TreeDel<T>>;

template <typename T> TreePtr<T> tree_in(nb::handle h) {
  if (!nb::isinstance<nb::list>(h) && !nb::isinstance<nb::tuple>(h))
    throw nb::type_error("group structure must be a list of 4-tuples");
  TreePtr<T> tree(new std::vector<StructNodeElem<T> *>);
  for (nb::handle node : h) {
    if (!nb::isinstance<nb::tuple>(node) || nb::len(node) != 4)
      throw nb::type_error("group structure elements must be tuples of size 4");
    nb::tuple t = nb::borrow<nb::tuple>(node);
    auto vars = std::make_unique<std::vector<int>>(int_list(t[2]));
    auto children = std::make_unique<std::vector<int>>(int_list(t[3]));
    tree->push_back(new StructNodeElem<T>(nb::cast<int>(t[0]), nb::cast<double>(t[1]),
                                          vars.release(), children.release()));
  }
  return tree;
}

// ---------------------------------------------------------------------------
// Outputs.
//
// Results up to COPY_LIMIT bytes are copied into a new numpy array (about
// 3x cheaper than exporting the buffer); larger ones are exported without
// copy, numpy then owning the C++ object through a capsule.

constexpr size_t COPY_LIMIT = 4096;

// New numpy array of `shape`, filled with a copy of src (F order if 2-D).
template <typename T> nb::object copy_out(const T *src, size_t rows, size_t cols, bool is2d) {
  nb::object a = is2d ? np_->empty(nb::make_tuple(rows, cols), np_dtype<T>(), "F")
                      : np_->empty(rows, np_dtype<T>());
  size_t n = is2d ? rows * cols : rows;
  if (n) {
    Buffer<T> buf;
    if (!buf.acquire(a, is2d ? 2 : 1, is2d ? 'F' : 'C', true))
      throw nb::type_error("internal error: cannot fill numpy array");
    std::memcpy(buf.data(), src, n * sizeof(T));
  }
  return a;
}

template <typename Obj> nb::capsule owner(Obj *p) {
  return nb::capsule(p, [](void *q) noexcept { delete static_cast<Obj *>(q); });
}

// numpy view on data owned by `own`.
template <typename T, typename Order = nb::c_contig>
nb::object view_out(T *data, std::initializer_list<size_t> shape, nb::handle own) {
  return nb::ndarray<nb::numpy, T, Order>(data, shape, own).cast();
}

template <typename T> nb::object vector_out(std::unique_ptr<Vector<T>> v) {
  if (!v) return nb::none();
  size_t n = (size_t) v->n();
  if (n * sizeof(T) <= COPY_LIMIT) return copy_out<T>(v->rawX(), n, 0, false);
  T *p = v->rawX();
  return view_out<T>(p, {n}, owner(v.release()));
}

template <typename T> nb::object matrix_out(std::unique_ptr<Matrix<T>> m) {
  if (!m) return nb::none();
  size_t rows = (size_t) m->m(), cols = (size_t) m->n();
  if (rows * cols * sizeof(T) <= COPY_LIMIT) return copy_out<T>(m->rawX(), rows, cols, true);
  T *p = m->rawX();
  return view_out<T, nb::f_contig>(p, {rows, cols}, owner(m.release()));
}

template <typename T> nb::object sparse_out(std::unique_ptr<SpMatrix<T>> s) {
  if (!s) return nb::none();
  size_t m = (size_t) s->m(), n = (size_t) s->n(), nz = (size_t) s->nzmax();
  nb::object shape = nb::make_tuple(m, n);
  int *pB = s->pB();
  if (pB == nullptr) {  // never filled: all columns empty
    std::vector<int> zeros(n + 1, 0);
    return nb::make_tuple(copy_out<int>(zeros.data(), n + 1, 0, false),
                          copy_out<int>(nullptr, 0, 0, false), copy_out<T>(nullptr, 0, 0, false),
                          shape);
  }
  if (nz * (sizeof(T) + sizeof(int)) + (n + 1) * sizeof(int) <= COPY_LIMIT)
    return nb::make_tuple(copy_out<int>(pB, n + 1, 0, false), copy_out<int>(s->r(), nz, 0, false),
                          copy_out<T>(s->v(), nz, 0, false), shape);
  int *r = s->r();
  T *v = s->v();
  nb::capsule own = owner(s.release());
  return nb::make_tuple(view_out<int>(pB, {n + 1}, own), view_out<int>(r, {nz}, own),
                        view_out<T>(v, {nz}, own), shape);
}

template <typename T> nb::list tree_out(TreePtr<T> tree) {
  nb::list out;
  for (StructNodeElem<T> *node : *tree) {
    nb::list vars, children;
    for (int v : *node->vars) vars.append(v);
    for (int c : *node->children) children.append(c);
    out.append(nb::make_tuple(node->node_num, (double) node->weight, vars, children));
  }
  return out;
}

// Runs f() without the GIL.
template <typename F> auto nogil(F &&f) {
  nb::gil_scoped_release release;
  return f();
}

// ---------------------------------------------------------------------------
// float32 / float64 dispatch on the dtype of the first argument.

template <auto FD, auto FF> struct dispatch;
template <typename... A, nb::object (*FD)(nb::handle, A...),
          nb::object (*FF)(nb::handle, A...)>
struct dispatch<FD, FF> {
  static nb::object call(nb::handle first, A... args) {
    return is_float32(first) ? FF(first, args...) : FD(first, args...);
  }
};

// DEF(name, nb::arg(...)...): binds py_name<double> / py_name<float>, with the
// argument names of py_name (shown in error messages and in the type stubs).
#define DEF(name, ...) \
  m.def(#name, &dispatch<&py_##name<double>, &py_##name<float>>::call, __VA_ARGS__)

// ---------------------------------------------------------------------------
// linalg

template <typename T> nb::object py_sort(nb::handle v, bool mode) {
  VectorIn<T, true> V(v, "v");
  nogil([&] { _sort<T>(V.get(), mode); });
  return nb::none();
}

template <typename T> nb::object py_AAt(nb::handle A, nb::handle B) {
  SparseIn<T> a(A, "A");
  DenseIn<T, true> b(B, "B");
  nogil([&] { _AAt<T>(a.get(), b.get()); });
  return nb::none();
}

template <typename T> nb::object py_XAt(nb::handle A, nb::handle X, nb::handle XAt_) {
  SparseIn<T> a(A, "A");
  DenseIn<T> x(X, "X");
  DenseIn<T, true> out(XAt_, "XAt");
  nogil([&] { _XAt<T>(a.get(), x.get(), out.get()); });
  return nb::none();
}

template <typename T>
nb::object py_mult(nb::handle X, nb::handle Y, nb::handle XY, bool transX, bool transY,
                double a, double b) {
  DenseIn<T> x(X, "X"), y(Y, "Y");
  DenseIn<T, true> xy(XY, "XY");
  nogil([&] { _mult<T>(x.get(), y.get(), xy.get(), transX, transY, (T) a, (T) b); });
  return nb::none();
}

template <typename T> nb::object py_applyBayerPattern(nb::handle v, int offset) {
  VectorIn<T, true> V(v, "v");
  nogil([&] { _applyBayerPattern<T>(V.get(), offset); });
  return nb::none();
}

template <typename T>
nb::object py_conjugateGradient(nb::handle A, nb::handle b, nb::handle x, double tol,
                             int itermax) {
  DenseIn<T> a(A, "A");
  VectorIn<T> B(b, "b");
  VectorIn<T, true> X(x, "x");
  nogil([&] { _conjugateGradient<T>(a.get(), B.get(), X.get(), (T) tol, itermax); });
  return nb::none();
}

template <typename T> nb::object py_invSym(nb::handle A) {
  DenseIn<T, true> a(A, "A");
  nogil([&] { _invSym<T>(a.get()); });
  return nb::none();
}

template <typename T> nb::object py_normalize(nb::handle A) {
  DenseIn<T, true> a(A, "A");
  nogil([&] { _normalize<T>(a.get()); });
  return nb::none();
}

// ---------------------------------------------------------------------------
// decomp

template <typename T>
nb::object py_sparseProject(nb::handle U, nb::handle V, double thrs, int mode, double lambda1,
                         double lambda2, double lambda3, bool pos, int numThreads) {
  DenseIn<T> u(U, "U");
  DenseIn<T, true> v(V, "V");
  nogil([&] {
    _sparseProject<T>(u.get(), v.get(), (T) thrs, mode, (T) lambda1, (T) lambda2,
                      (T) lambda3, pos, numThreads);
  });
  return nb::none();
}

// Result of the solvers that may also return a regularization path.
template <typename T>
nb::object with_path(std::unique_ptr<SpMatrix<T>> alpha, Matrix<T> *path) {
  std::unique_ptr<Matrix<T>> p(path);
  nb::object a = sparse_out(std::move(alpha));
  if (!p) return a;
  return nb::make_tuple(a, matrix_out(std::move(p)));
}

template <typename T>
nb::object py_lassoD(nb::handle X, nb::handle D, bool return_reg_path, int L, double lambda1,
                  double lambda2, int mode, bool pos, bool ols, int numThreads,
                  int max_length_path, bool verbose, bool cholesky) {
  DenseIn<T> x(X, "X"), d(D, "D");
  Matrix<T> *path = nullptr;
  std::unique_ptr<SpMatrix<T>> alpha(nogil([&] {
    return _lassoD<T>(x.get(), d.get(), &path, return_reg_path, L, (T) lambda1, (T) lambda2,
                      (constraint_type) mode, pos, ols, numThreads, max_length_path,
                      verbose, cholesky);
  }));
  return with_path(std::move(alpha), path);
}

template <typename T>
nb::object py_lassoQq(nb::handle X, nb::handle Q, nb::handle q, bool return_reg_path, int L,
                   double lambda1, double lambda2, int mode, bool pos, bool ols,
                   int numThreads, int max_length_path, bool verbose, bool cholesky) {
  DenseIn<T> x(X, "X"), Qm(Q, "Q"), qm(q, "q");
  Matrix<T> *path = nullptr;
  std::unique_ptr<SpMatrix<T>> alpha(nogil([&] {
    return _lassoQq<T>(x.get(), Qm.get(), qm.get(), &path, return_reg_path, L, (T) lambda1,
                       (T) lambda2, (constraint_type) mode, pos, ols, numThreads,
                       max_length_path, verbose, cholesky);
  }));
  return with_path(std::move(alpha), path);
}

template <typename T>
nb::object py_lassoMask(nb::handle X, nb::handle D, nb::handle B, int L, double lambda1,
                     double lambda2, int mode, bool pos, int numThreads, bool verbose) {
  DenseIn<T> x(X, "X"), d(D, "D");
  DenseIn<bool> b(B, "B");
  return sparse_out(std::unique_ptr<SpMatrix<T>>(nogil([&] {
    return _lassoMask<T>(x.get(), d.get(), b.get(), L, (T) lambda1, (T) lambda2,
                         (constraint_type) mode, pos, numThreads, verbose);
  })));
}

template <typename T>
nb::object py_lassoWeighted(nb::handle X, nb::handle D, nb::handle W, int L, double lambda1,
                         int mode, bool pos, int numThreads, bool verbose) {
  DenseIn<T> x(X, "X"), d(D, "D"), w(W, "W");
  return sparse_out(std::unique_ptr<SpMatrix<T>>(nogil([&] {
    return _lassoWeighted<T>(x.get(), d.get(), w.get(), L, (T) lambda1,
                             (constraint_type) mode, pos, numThreads, verbose);
  })));
}

template <typename T>
nb::object py_omp(nb::handle X, nb::handle D, bool return_reg_path, bool given_L, nb::handle L,
               bool given_eps, nb::handle eps, bool given_lambda1, nb::handle lambda1,
               int numThreads) {
  DenseIn<T> x(X, "X"), d(D, "D");
  VectorIn<int> l(L, "L");
  VectorIn<T> e(eps, "eps"), lam(lambda1, "lambda1");
  Matrix<T> *path = nullptr;
  std::unique_ptr<SpMatrix<T>> alpha(nogil([&] {
    return _omp<T>(x.get(), d.get(), &path, return_reg_path, given_L, l.get(), given_eps,
                   e.get(), given_lambda1, lam.get(), numThreads);
  }));
  return with_path(std::move(alpha), path);
}

template <typename T>
nb::object py_ompMask(nb::handle X, nb::handle D, nb::handle B, bool return_reg_path,
                   bool given_L, nb::handle L, bool given_eps, nb::handle eps,
                   bool given_lambda1, nb::handle lambda1, int numThreads) {
  DenseIn<T> x(X, "X"), d(D, "D");
  DenseIn<bool> b(B, "B");
  VectorIn<int> l(L, "L");
  VectorIn<T> e(eps, "eps"), lam(lambda1, "lambda1");
  Matrix<T> *path = nullptr;
  std::unique_ptr<SpMatrix<T>> alpha(nogil([&] {
    return _ompMask<T>(x.get(), d.get(), b.get(), &path, return_reg_path, given_L, l.get(),
                       given_eps, e.get(), given_lambda1, lam.get(), numThreads);
  }));
  return with_path(std::move(alpha), path);
}

template <typename T>
nb::object py_cd(nb::handle X, nb::handle D, nb::handle A0, double lambda1, int mode,
              int itermax, double tol, int numThreads) {
  DenseIn<T> x(X, "X"), d(D, "D");
  SparseIn<T> a0(A0, "A0");
  return sparse_out(std::unique_ptr<SpMatrix<T>>(nogil([&] {
    return _cd<T>(x.get(), d.get(), a0.get(), (T) lambda1, (constraint_type) mode, itermax,
                  (T) tol, numThreads);
  })));
}

template <typename T>
nb::object py_somp(nb::handle X, nb::handle D, nb::handle list_groups, int L, double eps,
                int numThreads) {
  DenseIn<T> x(X, "X"), d(D, "D");
  VectorIn<int> g(list_groups, "list_groups");
  return sparse_out(std::unique_ptr<SpMatrix<T>>(nogil([&] {
    return _somp<T>(x.get(), d.get(), g.get(), L, (T) eps, numThreads);
  })));
}

template <typename T>
nb::object py_l1L2BCD(nb::handle X, nb::handle D, nb::handle alpha0, nb::handle list_groups,
                   double lambda1, int mode, int itermax, double tol, int numThreads) {
  DenseIn<T> x(X, "X"), d(D, "D");
  DenseIn<T, true> a(alpha0, "alpha0");
  VectorIn<int> g(list_groups, "list_groups");
  nogil([&] {
    _l1L2BCD<T>(x.get(), d.get(), a.get(), g.get(), (T) lambda1, (constraint_type) mode,
                itermax, (T) tol, numThreads);
  });
  return nb::none();
}

// ---------------------------------------------------------------------------
// prox
//
// fistaFlat/Tree/Graph share their 36 trailing parameters; they are taken as
// the same list of Python values and unpacked by FistaParams.

#define FISTA_PARAMS                                                                     \
  int numThreads, int max_it, double L0, bool fixed_step, double gamma, double lambda1,  \
      double delta, double lambda2, double lambda3, double a, double b, double c,        \
      double tol, int it0, int max_iter_backtracking, bool compute_gram, bool lin_admm,  \
      bool admm, bool intercept, bool resetflow, OptStr regul, OptStr loss,      \
      bool verbose, bool pos, bool clever, bool log, bool ista, bool subgrad,            \
      OptStr logName, bool is_inner_weights, nb::handle inner_weights,               \
      int size_group, bool sqrt_step, bool transpose, int linesearch_mode

#define FISTA_ARGS                                                                       \
  numThreads, max_it, (T) L0, fixed_step, (T) gamma, (T) lambda1, (T) delta, (T) lambda2, \
      (T) lambda3, (T) a, (T) b, (T) c, (T) tol, it0, max_iter_backtracking,             \
      compute_gram, lin_admm, admm, intercept, resetflow, sregul.get(), sloss.get(),     \
      verbose, pos, clever, log, ista, subgrad, slog.get(), is_inner_weights, iw.get(),  \
      size_group, sqrt_step, transpose, linesearch_mode

#define FISTA_LOCALS                                                                     \
  CStr sregul(regul), sloss(loss), slog(logName);                                        \
  VectorIn<T> iw(inner_weights, "inner_weights")

template <typename T>
nb::object py_fistaFlat(nb::handle Y, nb::handle X, nb::handle W0, nb::handle W,
                     nb::handle groups, FISTA_PARAMS) {
  DenseIn<T> y(Y, "Y"), w0(W0, "W0");
  AnyIn<T> x(X, "X");
  DenseIn<T, true> w(W, "W");
  VectorIn<int> g(groups, "groups");
  FISTA_LOCALS;
  return matrix_out(std::unique_ptr<Matrix<T>>(nogil([&] {
    return _fistaFlat<T>(y.get(), x.absb(), w0.get(), w.get(), g.get(), FISTA_ARGS);
  })));
}

template <typename T>
nb::object py_fistaTree(nb::handle Y, nb::handle X, nb::handle W0, nb::handle W,
                     nb::handle eta_g, nb::handle groups, nb::handle own_variables,
                     nb::handle N_own_variables, FISTA_PARAMS) {
  DenseIn<T> y(Y, "Y"), w0(W0, "W0");
  AnyIn<T> x(X, "X");
  DenseIn<T, true> w(W, "W");
  VectorIn<T> eta(eta_g, "eta_g");
  SparseIn<bool> grp(groups, "groups");
  VectorIn<int> own(own_variables, "own_variables"), nown(N_own_variables, "N_own_variables");
  FISTA_LOCALS;
  return matrix_out(std::unique_ptr<Matrix<T>>(nogil([&] {
    return _fistaTree<T>(y.get(), x.absb(), w0.get(), w.get(), eta.get(), grp.get(),
                         own.get(), nown.get(), FISTA_ARGS);
  })));
}

template <typename T>
nb::object py_fistaGraph(nb::handle Y, nb::handle X, nb::handle W0, nb::handle W,
                      nb::handle eta_g, nb::handle groups, nb::handle groups_var,
                      FISTA_PARAMS) {
  DenseIn<T> y(Y, "Y"), w0(W0, "W0");
  AnyIn<T> x(X, "X");
  DenseIn<T, true> w(W, "W");
  VectorIn<T> eta(eta_g, "eta_g");
  SparseIn<bool> grp(groups, "groups"), grpv(groups_var, "groups_var");
  FISTA_LOCALS;
  return matrix_out(std::unique_ptr<Matrix<T>>(nogil([&] {
    return _fistaGraph<T>(y.get(), x.absb(), w0.get(), w.get(), eta.get(), grp.get(),
                          grpv.get(), FISTA_ARGS);
  })));
}

#define PROX_PARAMS                                                                      \
  int numThreads, double lambda1, double lambda2, double lambda3, bool intercept,        \
      bool resetflow, OptStr regul, bool verbose, bool pos, bool clever, bool eval,  \
      int size_group, bool transpose

#define PROX_ARGS                                                                        \
  numThreads, (T) lambda1, (T) lambda2, (T) lambda3, intercept, resetflow, sregul.get(), \
      verbose, pos, clever, eval, size_group, transpose

template <typename T>
nb::object py_proximalFlat(nb::handle U, nb::handle alpha, nb::handle groups, PROX_PARAMS) {
  DenseIn<T> u(U, "U");
  DenseIn<T, true> a(alpha, "alpha");
  VectorIn<int> g(groups, "groups");
  CStr sregul(regul);
  return vector_out(std::unique_ptr<Vector<T>>(nogil([&] {
    return _proximalFlat<T>(u.get(), a.get(), g.get(), PROX_ARGS);
  })));
}

template <typename T>
nb::object py_proximalTree(nb::handle U, nb::handle alpha, nb::handle eta_g, nb::handle groups,
                        nb::handle own_variables, nb::handle N_own_variables, PROX_PARAMS) {
  DenseIn<T> u(U, "U");
  DenseIn<T, true> a(alpha, "alpha");
  VectorIn<T> eta(eta_g, "eta_g");
  SparseIn<bool> grp(groups, "groups");
  VectorIn<int> own(own_variables, "own_variables"), nown(N_own_variables, "N_own_variables");
  CStr sregul(regul);
  return vector_out(std::unique_ptr<Vector<T>>(nogil([&] {
    return _proximalTree<T>(u.get(), a.get(), eta.get(), grp.get(), own.get(), nown.get(),
                            PROX_ARGS);
  })));
}

template <typename T>
nb::object py_proximalGraph(nb::handle U, nb::handle alpha, nb::handle eta_g, nb::handle groups,
                         nb::handle groups_var, PROX_PARAMS) {
  DenseIn<T> u(U, "U");
  DenseIn<T, true> a(alpha, "alpha");
  VectorIn<T> eta(eta_g, "eta_g");
  SparseIn<bool> grp(groups, "groups"), grpv(groups_var, "groups_var");
  CStr sregul(regul);
  return vector_out(std::unique_ptr<Vector<T>>(nogil([&] {
    return _proximalGraph<T>(u.get(), a.get(), eta.get(), grp.get(), grpv.get(), PROX_ARGS);
  })));
}

// ---------------------------------------------------------------------------
// dictLearn

template <typename T>
nb::object py_alltrainDL(nb::handle X, bool in_memory, bool return_model, nb::handle m_A,
                      nb::handle m_B, int m_iter, nb::handle D, nb::handle eta_g,
                      nb::handle groups, nb::handle groups_var, nb::handle own_variables,
                      nb::handle N_own_variables, int numThreads, double tol,
                      bool fixed_step, bool ista, int batchsize, int K, double lambda1,
                      double lambda2, double lambda3, int iter, double t0, int mode,
                      OptStr regul, bool posAlpha, bool posD, bool expand, int modeD,
                      bool whiten, bool clean, bool verbose, double gamma1, double gamma2,
                      double rho, int iter_updateD, bool stochastic, int modeParam,
                      bool batch, bool log, OptStr logName) {
  AnyIn<T> x(X, "X");
  DenseIn<T> mA(m_A, "m_A"), mB(m_B, "m_B"), d(D, "D");
  VectorIn<T> eta(eta_g, "eta_g");
  SparseIn<bool> grp(groups, "groups"), grpv(groups_var, "groups_var");
  VectorIn<int> own(own_variables, "own_variables"), nown(N_own_variables, "N_own_variables");
  CStr sregul(regul), slog(logName);
  Matrix<T> *A = nullptr, *B = nullptr;
  Vector<int> *it = nullptr;
  std::unique_ptr<Matrix<T>> Dout(nogil([&] {
    return _alltrainDL<T>(x.data(), in_memory, &A, &B, &it, return_model, mA.get(), mB.get(),
                          m_iter, d.get(), eta.get(), grp.get(), grpv.get(), own.get(),
                          nown.get(), numThreads, (T) tol, fixed_step, ista, batchsize, K,
                          lambda1, lambda2, lambda3, iter, t0, (constraint_type) mode,
                          sregul.get(), posAlpha, posD, expand, (constraint_type_D) modeD,
                          whiten, clean, verbose, gamma1, gamma2, (T) rho, iter_updateD,
                          stochastic, modeParam, batch, log, slog.get());
  }));
  std::unique_ptr<Matrix<T>> Aout(A), Bout(B);
  std::unique_ptr<Vector<int>> itout(it);
  nb::object Dobj = matrix_out(std::move(Dout));
  if (!Aout) return Dobj;
  return nb::make_tuple(Dobj, matrix_out(std::move(Aout)), matrix_out(std::move(Bout)),
                        vector_out(std::move(itout)));
}

template <typename T>
nb::object py_archetypalAnalysis(nb::handle X, int p, bool robust, double epsilon,
                              bool computeXtX, int stepsFISTA, int stepsAS, bool randominit,
                              int numThreads) {
  DenseIn<T> x(X, "X");
  SpMatrix<T> *A = nullptr, *B = nullptr;
  std::unique_ptr<Matrix<T>> Z(nogil([&] {
    return _archetypalAnalysis<T>(x.get(), p, &A, &B, robust, (T) epsilon, computeXtX,
                                  stepsFISTA, stepsAS, randominit, numThreads);
  }));
  std::unique_ptr<SpMatrix<T>> Ao(A), Bo(B);
  return nb::make_tuple(matrix_out(std::move(Z)), sparse_out(std::move(Ao)),
                        sparse_out(std::move(Bo)));
}

template <typename T>
nb::object py_archetypalAnalysisInit(nb::handle X, nb::handle Z0, bool robust, double epsilon,
                                  bool computeXtX, int stepsFISTA, int stepsAS,
                                  int numThreads) {
  DenseIn<T> x(X, "X"), z0(Z0, "Z0");
  SpMatrix<T> *A = nullptr, *B = nullptr;
  std::unique_ptr<Matrix<T>> Z(nogil([&] {
    return _archetypalAnalysisInit<T>(x.get(), z0.get(), &A, &B, robust, (T) epsilon,
                                      computeXtX, stepsFISTA, stepsAS, numThreads);
  }));
  std::unique_ptr<SpMatrix<T>> Ao(A), Bo(B);
  return nb::make_tuple(matrix_out(std::move(Z)), sparse_out(std::move(Ao)),
                        sparse_out(std::move(Bo)));
}

template <typename T>
nb::object py_decompSimplex(nb::handle X, nb::handle Z, bool computeXtX, int numThreads) {
  DenseIn<T> x(X, "X"), z(Z, "Z");
  return sparse_out(std::unique_ptr<SpMatrix<T>>(nogil([&] {
    return _decompSimplex<T>(x.get(), z.get(), computeXtX, numThreads);
  })));
}

template <typename T>
nb::object py_im2col_sliding(nb::handle A, nb::handle B, int m, int n, bool RGB) {
  DenseIn<T> a(A, "A");
  DenseIn<T, true> b(B, "B");
  nogil([&] { _im2col_sliding<T>(a.get(), b.get(), m, n, RGB); });
  return nb::none();
}

// ---------------------------------------------------------------------------
// group structures (always float64, as with the former wrapper)

nb::list py_simpleGroupTree(nb::handle degrees) {
  std::vector<int> degr = int_list(degrees);
  return tree_out(TreePtr<double>(nogil([&] {
    return _simpleGroupTree<double>(degr.data(), (int) degr.size());
  })));
}

nb::list py_readGroupStruct(const std::string &file) {
  return tree_out(TreePtr<double>(nogil([&] {
    return _readGroupStruct<double>(file.c_str());
  })));
}

nb::list py_groupStructOfString(const std::string &data) {
  return tree_out(TreePtr<double>(nogil([&] {
    return _groupStructOfString<double>(data.c_str());
  })));
}

nb::object py_graphOfGroupStruct(nb::handle gstruct) {
  TreePtr<double> tree = tree_in<double>(gstruct);
  SpMatrix<bool> *groups = nullptr, *groups_var = nullptr;
  std::unique_ptr<Vector<double>> eta(nogil([&] {
    return _graphOfGroupStruct<double>(tree.get(), &groups, &groups_var);
  }));
  std::unique_ptr<SpMatrix<bool>> g(groups), gv(groups_var);
  return nb::make_tuple(vector_out(std::move(eta)), sparse_out(std::move(g)),
                        sparse_out(std::move(gv)));
}

nb::object py_treeOfGroupStruct(nb::handle gstruct) {
  TreePtr<double> tree = tree_in<double>(gstruct);
  int *perm = nullptr, nb_perm = 0;
  Vector<double> *eta = nullptr;
  SpMatrix<bool> *groups = nullptr;
  Vector<int> *own = nullptr, *nown = nullptr;
  int nbvars = nogil([&] {
    return _treeOfGroupStruct<double>(tree.get(), &perm, &nb_perm, &eta, &groups, &own, &nown);
  });
  std::unique_ptr<Vector<double>> eta_o(eta);
  std::unique_ptr<SpMatrix<bool>> g(groups);
  std::unique_ptr<Vector<int>> own_o(own), nown_o(nown);
  // perm (new[]-allocated, possibly null) is owned by a Vector<int>.
  auto perm_v = std::make_unique<Vector<int>>();
  if (perm) {
    perm_v->resize(nb_perm);
    std::memcpy(perm_v->rawX(), perm, nb_perm * sizeof(int));
    delete[] perm;
  }
  return nb::make_tuple(nbvars, vector_out(std::move(perm_v)), vector_out(std::move(eta_o)),
                        sparse_out(std::move(g)), vector_out(std::move(own_o)),
                        vector_out(std::move(nown_o)));
}

}  // namespace

NB_MODULE(_spams_wrap, m) {
  init_numpy();
  m.doc() =
      "This module gives access to some functions of the spams C++ library.\n"
      "The functions defined here should not be called directly.\n"
      "Use of spams functions should only be done through module spams.";

  // constraint_type
  m.attr("L1COEFFS") = (int) L1COEFFS;
  m.attr("L2ERROR") = (int) L2ERROR;
  m.attr("PENALTY") = (int) PENALTY;
  m.attr("SPARSITY") = (int) SPARSITY;
  m.attr("L2ERROR2") = (int) L2ERROR2;
  m.attr("PENALTY2") = (int) PENALTY2;
  m.attr("FISTAMODE") = (int) FISTAMODE;
  // constraint_type_D
  m.attr("L2") = (int) L2;
  m.attr("L1L2") = (int) L1L2;
  m.attr("L1L2FL") = (int) L1L2FL;
  m.attr("L1L2MU") = (int) L1L2MU;

  // linalg
  DEF(sort, nb::arg("v"), nb::arg("mode"));
  DEF(AAt, nb::arg("A"), nb::arg("B"));
  DEF(XAt, nb::arg("A"), nb::arg("X"), nb::arg("XAt"));
  DEF(mult,
      nb::arg("X"), nb::arg("Y"), nb::arg("XY"), nb::arg("transX"), nb::arg("transY"), nb::arg("a"),
      nb::arg("b"));
  DEF(applyBayerPattern, nb::arg("v"), nb::arg("offset"));
  DEF(conjugateGradient,
      nb::arg("A"), nb::arg("b"), nb::arg("x"), nb::arg("tol"), nb::arg("itermax"));
  DEF(invSym, nb::arg("A"));
  DEF(normalize, nb::arg("A"));
  // decomp
  DEF(sparseProject,
      nb::arg("U"), nb::arg("V"), nb::arg("thrs"), nb::arg("mode"), nb::arg("lambda1"),
      nb::arg("lambda2"), nb::arg("lambda3"), nb::arg("pos"), nb::arg("numThreads"));
  DEF(lassoD,
      nb::arg("X"), nb::arg("D"), nb::arg("return_reg_path"), nb::arg("L"), nb::arg("lambda1"),
      nb::arg("lambda2"), nb::arg("mode"), nb::arg("pos"), nb::arg("ols"), nb::arg("numThreads"),
      nb::arg("max_length_path"), nb::arg("verbose"), nb::arg("cholesky"));
  DEF(lassoQq,
      nb::arg("X"), nb::arg("Q"), nb::arg("q"), nb::arg("return_reg_path"), nb::arg("L"),
      nb::arg("lambda1"), nb::arg("lambda2"), nb::arg("mode"), nb::arg("pos"), nb::arg("ols"),
      nb::arg("numThreads"), nb::arg("max_length_path"), nb::arg("verbose"), nb::arg("cholesky"));
  DEF(lassoMask,
      nb::arg("X"), nb::arg("D"), nb::arg("B"), nb::arg("L"), nb::arg("lambda1"),
      nb::arg("lambda2"), nb::arg("mode"), nb::arg("pos"), nb::arg("numThreads"), nb::arg("verbose"));
  DEF(lassoWeighted,
      nb::arg("X"), nb::arg("D"), nb::arg("W"), nb::arg("L"), nb::arg("lambda1"), nb::arg("mode"),
      nb::arg("pos"), nb::arg("numThreads"), nb::arg("verbose"));
  DEF(omp,
      nb::arg("X"), nb::arg("D"), nb::arg("return_reg_path"), nb::arg("given_L"), nb::arg("L"),
      nb::arg("given_eps"), nb::arg("eps"), nb::arg("given_lambda1"), nb::arg("lambda1"),
      nb::arg("numThreads"));
  DEF(ompMask,
      nb::arg("X"), nb::arg("D"), nb::arg("B"), nb::arg("return_reg_path"), nb::arg("given_L"),
      nb::arg("L"), nb::arg("given_eps"), nb::arg("eps"), nb::arg("given_lambda1"),
      nb::arg("lambda1"), nb::arg("numThreads"));
  DEF(somp,
      nb::arg("X"), nb::arg("D"), nb::arg("list_groups"), nb::arg("L"), nb::arg("eps"),
      nb::arg("numThreads"));
  DEF(cd,
      nb::arg("X"), nb::arg("D"), nb::arg("A0"), nb::arg("lambda1"), nb::arg("mode"),
      nb::arg("itermax"), nb::arg("tol"), nb::arg("numThreads"));
  DEF(l1L2BCD,
      nb::arg("X"), nb::arg("D"), nb::arg("alpha0"), nb::arg("list_groups"), nb::arg("lambda1"),
      nb::arg("mode"), nb::arg("itermax"), nb::arg("tol"), nb::arg("numThreads"));
  // prox
  DEF(fistaFlat,
      nb::arg("Y"), nb::arg("X"), nb::arg("W0"), nb::arg("W"), nb::arg("groups"),
      nb::arg("numThreads"), nb::arg("max_it"), nb::arg("L0"), nb::arg("fixed_step"),
      nb::arg("gamma"), nb::arg("lambda1"), nb::arg("delta"), nb::arg("lambda2"),
      nb::arg("lambda3"), nb::arg("a"), nb::arg("b"), nb::arg("c"), nb::arg("tol"), nb::arg("it0"),
      nb::arg("max_iter_backtracking"), nb::arg("compute_gram"), nb::arg("lin_admm"),
      nb::arg("admm"), nb::arg("intercept"), nb::arg("resetflow"), nb::arg("regul").none(),
      nb::arg("loss").none(), nb::arg("verbose"), nb::arg("pos"), nb::arg("clever"), nb::arg("log"),
      nb::arg("ista"), nb::arg("subgrad"), nb::arg("logName").none(), nb::arg("is_inner_weights"),
      nb::arg("inner_weights"), nb::arg("size_group"), nb::arg("sqrt_step"), nb::arg("transpose"),
      nb::arg("linesearch_mode"));
  DEF(fistaTree,
      nb::arg("Y"), nb::arg("X"), nb::arg("W0"), nb::arg("W"), nb::arg("eta_g"), nb::arg("groups"),
      nb::arg("own_variables"), nb::arg("N_own_variables"), nb::arg("numThreads"),
      nb::arg("max_it"), nb::arg("L0"), nb::arg("fixed_step"), nb::arg("gamma"), nb::arg("lambda1"),
      nb::arg("delta"), nb::arg("lambda2"), nb::arg("lambda3"), nb::arg("a"), nb::arg("b"),
      nb::arg("c"), nb::arg("tol"), nb::arg("it0"), nb::arg("max_iter_backtracking"),
      nb::arg("compute_gram"), nb::arg("lin_admm"), nb::arg("admm"), nb::arg("intercept"),
      nb::arg("resetflow"), nb::arg("regul").none(), nb::arg("loss").none(), nb::arg("verbose"),
      nb::arg("pos"), nb::arg("clever"), nb::arg("log"), nb::arg("ista"), nb::arg("subgrad"),
      nb::arg("logName").none(), nb::arg("is_inner_weights"), nb::arg("inner_weights"),
      nb::arg("size_group"), nb::arg("sqrt_step"), nb::arg("transpose"), nb::arg("linesearch_mode"));
  DEF(fistaGraph,
      nb::arg("Y"), nb::arg("X"), nb::arg("W0"), nb::arg("W"), nb::arg("eta_g"), nb::arg("groups"),
      nb::arg("groups_var"), nb::arg("numThreads"), nb::arg("max_it"), nb::arg("L0"),
      nb::arg("fixed_step"), nb::arg("gamma"), nb::arg("lambda1"), nb::arg("delta"),
      nb::arg("lambda2"), nb::arg("lambda3"), nb::arg("a"), nb::arg("b"), nb::arg("c"),
      nb::arg("tol"), nb::arg("it0"), nb::arg("max_iter_backtracking"), nb::arg("compute_gram"),
      nb::arg("lin_admm"), nb::arg("admm"), nb::arg("intercept"), nb::arg("resetflow"),
      nb::arg("regul").none(), nb::arg("loss").none(), nb::arg("verbose"), nb::arg("pos"),
      nb::arg("clever"), nb::arg("log"), nb::arg("ista"), nb::arg("subgrad"),
      nb::arg("logName").none(), nb::arg("is_inner_weights"), nb::arg("inner_weights"),
      nb::arg("size_group"), nb::arg("sqrt_step"), nb::arg("transpose"), nb::arg("linesearch_mode"));
  DEF(proximalFlat,
      nb::arg("U"), nb::arg("alpha"), nb::arg("groups"), nb::arg("numThreads"), nb::arg("lambda1"),
      nb::arg("lambda2"), nb::arg("lambda3"), nb::arg("intercept"), nb::arg("resetflow"),
      nb::arg("regul").none(), nb::arg("verbose"), nb::arg("pos"), nb::arg("clever"),
      nb::arg("eval"), nb::arg("size_group"), nb::arg("transpose"));
  DEF(proximalTree,
      nb::arg("U"), nb::arg("alpha"), nb::arg("eta_g"), nb::arg("groups"), nb::arg("own_variables"),
      nb::arg("N_own_variables"), nb::arg("numThreads"), nb::arg("lambda1"), nb::arg("lambda2"),
      nb::arg("lambda3"), nb::arg("intercept"), nb::arg("resetflow"), nb::arg("regul").none(),
      nb::arg("verbose"), nb::arg("pos"), nb::arg("clever"), nb::arg("eval"), nb::arg("size_group"),
      nb::arg("transpose"));
  DEF(proximalGraph,
      nb::arg("U"), nb::arg("alpha"), nb::arg("eta_g"), nb::arg("groups"), nb::arg("groups_var"),
      nb::arg("numThreads"), nb::arg("lambda1"), nb::arg("lambda2"), nb::arg("lambda3"),
      nb::arg("intercept"), nb::arg("resetflow"), nb::arg("regul").none(), nb::arg("verbose"),
      nb::arg("pos"), nb::arg("clever"), nb::arg("eval"), nb::arg("size_group"),
      nb::arg("transpose"));
  // dictLearn
  DEF(alltrainDL,
      nb::arg("X"), nb::arg("in_memory"), nb::arg("return_model"), nb::arg("m_A"), nb::arg("m_B"),
      nb::arg("m_iter"), nb::arg("D"), nb::arg("eta_g"), nb::arg("groups"), nb::arg("groups_var"),
      nb::arg("own_variables"), nb::arg("N_own_variables"), nb::arg("numThreads"), nb::arg("tol"),
      nb::arg("fixed_step"), nb::arg("ista"), nb::arg("batchsize"), nb::arg("K"),
      nb::arg("lambda1"), nb::arg("lambda2"), nb::arg("lambda3"), nb::arg("iter"), nb::arg("t0"),
      nb::arg("mode"), nb::arg("regul").none(), nb::arg("posAlpha"), nb::arg("posD"),
      nb::arg("expand"), nb::arg("modeD"), nb::arg("whiten"), nb::arg("clean"), nb::arg("verbose"),
      nb::arg("gamma1"), nb::arg("gamma2"), nb::arg("rho"), nb::arg("iter_updateD"),
      nb::arg("stochastic"), nb::arg("modeParam"), nb::arg("batch"), nb::arg("log"),
      nb::arg("logName").none());
  DEF(archetypalAnalysis,
      nb::arg("X"), nb::arg("p"), nb::arg("robust"), nb::arg("epsilon"), nb::arg("computeXtX"),
      nb::arg("stepsFISTA"), nb::arg("stepsAS"), nb::arg("randominit"), nb::arg("numThreads"));
  DEF(archetypalAnalysisInit,
      nb::arg("X"), nb::arg("Z0"), nb::arg("robust"), nb::arg("epsilon"), nb::arg("computeXtX"),
      nb::arg("stepsFISTA"), nb::arg("stepsAS"), nb::arg("numThreads"));
  DEF(decompSimplex, nb::arg("X"), nb::arg("Z"), nb::arg("computeXtX"), nb::arg("numThreads"));
  DEF(im2col_sliding, nb::arg("A"), nb::arg("B"), nb::arg("m"), nb::arg("n"), nb::arg("RGB"));
  // group structures
  m.def("simpleGroupTree", &py_simpleGroupTree, nb::arg("degrees"));
  m.def("readGroupStruct", &py_readGroupStruct, nb::arg("file"));
  m.def("groupStructOfString", &py_groupStructOfString, nb::arg("data"));
  m.def("graphOfGroupStruct", &py_graphOfGroupStruct, nb::arg("gstruct"));
  m.def("treeOfGroupStruct", &py_treeOfGroupStruct, nb::arg("gstruct"));
}
