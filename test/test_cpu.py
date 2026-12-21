import pytest

from spams import _cpu

V3 = {'AVX': True, 'AVX2': True, 'FMA3': True, 'F16C': True}


def test_cpu_with_the_baseline():
    _cpu.check_cpu('x86-64-v3', V3)


def test_cpu_without_the_baseline():
    with pytest.raises(ImportError, match='lacks AVX2, FMA3'):
        _cpu.check_cpu('x86-64-v3', V3 | {'AVX2': False, 'FMA3': False})
    # a feature missing from what numpy reports counts as missing
    with pytest.raises(ImportError, match='lacks F16C'):
        _cpu.check_cpu('x86-64-v3', {k: v for k, v in V3.items() if k != 'F16C'})


def test_no_baseline():
    _cpu.check_cpu('none', {})


def test_this_cpu_and_build():
    # spams imported, so this CPU runs this build: the check passes here too
    assert _cpu.build_baseline() in ('none', *_cpu.REQUIRED)
    _cpu.check_cpu()
    features = _cpu.cpu_features()
    assert features is None or 'AVX2' in features
