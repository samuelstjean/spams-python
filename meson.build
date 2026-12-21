project('_spams_wrap',
        'cpp',
        version: '2.7.0',     # the package version (pyproject.toml reads it from here)
        meson_version: '>= 1.3.0',
        default_options : [
                            'warning_level=1',
                            'buildtype=release',
                            'b_ndebug=if-release',
                            'cpp_std=c++17',
                          ])

cpp_compiler = meson.get_compiler('cpp')

# Find some macos libs
m_dep = cpp_compiler.find_library('m', required : false)
dl_dep = cpp_compiler.find_library('dl', required : false)

python_sources = [
    'spams/__init__.py',
    'spams/spams.py',
    'spams/_cpu.py',
    'spams/py.typed',
]

# _spams_wrap.pyi: type stubs of the compiled module, regenerate after changing
# the bindings with: python -m nanobind.stubgen -m spams_wrap._spams_wrap -o spams_wrap/_spams_wrap.pyi, then
# replace "-> object" by "-> Any" (and import Any): the results are tuples typed in spams.py
python_wrap_sources = [
    'spams_wrap/__init__.py',
    'spams_wrap/_spams_wrap.pyi',
    'spams_wrap/py.typed',
]

test_sources = [
  'test/test_decomp.py',
  'test/test_dictLearn.py',
  'test/test_linalg.py',
  'test/test_prox.py',
  'test/test_regressions.py',
  'test/test_cpu.py',
  'test/boat.png',
  'test/lena.png',
]

spams_include = [
                'spams_wrap',
                'spams_wrap/spams/decomp',
                'spams_wrap/spams/dictLearn',
                'spams_wrap/spams/linalg',
                'spams_wrap/spams/prox'
                ]

py = import('python').find_installation(pure: false)
py_dep = py.dependency()

# Build for the stable ABI: one abi3 wheel for every Python >= 3.12. Disable
# with -Dpython.allow_limited_api=false (e.g. for free-threaded Python, which
# has no abi3).
limited_api = get_option('python.allow_limited_api')
limited_api_args = limited_api ? ['-DPy_LIMITED_API=0x030C0000'] : []

# nanobind is header-only plus one source file (nb_combined.cpp), taken from
# the nanobind Python package installed in the build environment.
nanobind_dir = run_command(py,
  ['-c', 'import os, nanobind; print(os.path.dirname(nanobind.__file__))'],
  check : true
).stdout().strip()

nanobind_inc = include_directories(
  nanobind_dir / 'include',
  nanobind_dir / 'ext' / 'robin_map' / 'include',
  is_system : true,
)

# Only the Python headers: the extension module links to Python itself (to
# python3.dll on Windows for the stable ABI, not python3XY.dll).
py_headers = py_dep.partial_dependency(compile_args : true, includes : true)

nanobind_lib = static_library('nanobind',
  nanobind_dir / 'src' / 'nb_combined.cpp',
  include_directories : nanobind_inc,
  dependencies : py_headers,
  cpp_args : limited_api_args + cpp_compiler.get_supported_arguments(
    '-fno-strict-aliasing', '-ffunction-sections', '-fdata-sections'),
  override_options : ['warning_level=0'],
  gnu_symbol_visibility : 'hidden',
  pic : true,
)

nanobind_dep = declare_dependency(
  include_directories : nanobind_inc,
  link_with : nanobind_lib,
)

openmp = dependency('openmp')
blas = dependency('blas', required: false)
lapack = dependency('lapack', required: false)

# centos has no pkg-config file apparently, so look for openblas if it was not found previously
if not blas.found()
  blas = cpp_compiler.find_library('openblaso', required: false)
  if not blas.found()
    blas = dependency('openblas', required: true)
  endif
endif

if not lapack.found()
  lapack = cpp_compiler.find_library('openblaso', required: false)
  if not lapack.found()
    lapack = dependency('openblas', required: true)
  endif
endif

if not (blas.found() or lapack.found())
  error('Neither BLAS nor LAPACK found. Please install OpenBLAS or another BLAS/LAPACK library.')
endif

# The instruction set to compile for (meson.options), recorded for the check at
# import (spams/_cpu.py). -ffp-contract=off: the compiler does not fuse a*b+c
# into one FMA instruction by itself, so results do not depend on where it does.
cpu_baseline = get_option('cpu_baseline')
cpu_args = []
if cpu_baseline != 'none'
  if cpp_compiler.get_id() == 'clang-cl'
    cpu_args = ['/clang:-march=' + cpu_baseline, '/clang:-ffp-contract=off']
  elif cpp_compiler.get_id() in ['gcc', 'clang']
    cpu_args = ['-march=' + cpu_baseline, '-ffp-contract=off']
  else
    error('cpu_baseline=' + cpu_baseline + ' needs gcc, clang or clang-cl')
  endif
endif
configure_file(input : 'spams/_cpu_baseline.py.in',
               output : '_cpu_baseline.py',
               configuration : {'CPU_BASELINE' : cpu_baseline},
               install : true,
               install_dir : py.get_install_dir() / 'spams')

py.extension_module('_spams_wrap',
                     [
                      'spams_wrap/bindings.cpp'
                     ],
                     include_directories: spams_include,
                     dependencies : [
                     nanobind_dep,
                     m_dep,
                     dl_dep,
                     openmp,
                     blas,
                     lapack,
                     ],
                     cpp_args : cpp_compiler.get_supported_arguments('/bigobj') + cpu_args,
                     link_args : cpp_compiler.get_supported_link_arguments('-Wl,--gc-sections'),
                     gnu_symbol_visibility : 'hidden',
                     limited_api : limited_api ? '3.12' : '',
                     install : true,
                     subdir: 'spams_wrap')

py.install_sources(
  python_sources,
  pure: false,             # Will be installed next to binaries
  subdir: 'spams'  # Folder relative to site-packages to install to
)

py.install_sources(
  python_wrap_sources,
  pure: false,             # Will be installed next to binaries
  subdir: 'spams_wrap'  # Folder relative to site-packages to install to
)

py.install_sources(
  test_sources,
  pure: false,             # Will be installed next to binaries
  subdir: 'test'  # Folder relative to site-packages to install to
)
