# before the compiled module is loaded: on a CPU without the instructions it was
# built for, loading it would crash Python
from ._cpu import check_cpu as _check_cpu
_check_cpu()

from .spams import *
