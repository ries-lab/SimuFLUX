""" Fast regression tests for the vectorial-PSF bug fixes (review P1-P5,
P9-P12, E1). None of these builds a full vectorial PSF.

Run with pytest from the parent directory of the repository, e.g.
    cd /path/to/parent && python -m pytest SimuFLUX/python/test/test_bugfixes_psf.py
or without pytest:
    python -m SimuFLUX.python.test.test_bugfixes_psf
"""
import copy
import math
import warnings

import numpy as np

from ..psfs import psf_vectorial as pv
from ..psfs.library import modifiers as libmodifiers
from ..psfs.library import effField


def _synthetic_interpolator():
    x = np.linspace(-100, 100, 21)
    y = np.linspace(-80, 80, 17)
    z = np.linspace(-50, 50, 11)
    X, Y, Z = np.meshgrid(x, y, z, indexing='ij')
    values = np.exp(-(X**2 + Y**2) / 80**2 - Z**2 / 60**2) + 0.001 * X
    return pv.Interpolator((x, y, z), values), (x, y, z), values


def test_interpolator_per_point_fallback():
    """ P1: out-of-grid points must not switch in-grid points to nearest. """
    interp, (x, y, z), values = _synthetic_interpolator()
    near = np.array([[3., 4., 0.], [-33., 21., 7.]])
    far = np.array([[1000., 0., 0.], [0., -500., 2000.]])
    alone = interp(near)
    mixed = interp(np.vstack([far[:1], near, far[1:]]))
    np.testing.assert_allclose(mixed[1:3], alone, rtol=0, atol=0)
    # in-grid points are interpolated (not snapped to the nearest node)
    assert not np.isclose(alone[0], interp.outofbounds_interp(near[:1])[0])
    np.testing.assert_allclose(alone, interp.inbounds_interp(near))
    # out-of-grid points get the value of the nearest grid node (clamped)
    np.testing.assert_allclose(mixed[0], values[-1, np.argmin(np.abs(y)), np.argmin(np.abs(z))])
    np.testing.assert_allclose(mixed[3], values[np.argmin(np.abs(x)), 0, -1])
    # points exactly on the grid boundary use the cubic interpolant (note:
    # scipy's cubic RegularGridInterpolator is built with an iterative solver,
    # so it reproduces the node values only to ~1e-5 relative)
    edge = np.array([[100., 80., -50.], [-100., 0., 50.]])
    np.testing.assert_allclose(interp(edge), interp.inbounds_interp(edge), rtol=0, atol=0)
    np.testing.assert_allclose(interp(edge), [values[-1, -1, 0], values[0, 8, -1]], rtol=1e-4)


def test_interpolator_shapes():
    interp, _, _ = _synthetic_interpolator()
    assert interp(np.array([1., 2., 3.])).shape == ()
    assert interp(np.zeros((4, 3))).shape == (4,)
    assert interp(np.zeros((2, 5, 3))).shape == (2, 5)
    assert interp(np.zeros((0, 3))).shape == (0,)
    assert interp.method == 'cubic'
    assert len(interp.grid) == 3 and interp.values.shape == (21, 17, 11)


def test_genkey_canonical():
    """ P11: the same zero position must give the same cache key. """
    for L in (0, 0.0, [0], [0.0], np.array([0]), np.array([0.]), np.array([[0.]]), np.float64(0)):
        assert pv.genkey('vortex', L) == 'vortex0', L
    assert pv.genkey('tophat', np.array([-12.5])) == 'tophat-12.5'
    assert pv.genkey('halfmoonx', 40.0) == 'halfmoonx40'
    assert pv.genkey('vortex', None) == 'vortex'
    # pinhole: [diameter, offset] and [diameter, *offset] agree; same format
    # as before the fix (example8 uses psf.PSFs["pinhole63300"])
    assert pv.genkey('pinhole', [633, [0, 0]]) == pv.genkey('pinhole', [633., 0.0, 0]) == 'pinhole63300'
    assert pv.genkey('pinhole', [506, [360.0, -2.5]]) == 'pinhole506360-2.5'
    # different non-integer values never collide
    assert pv.genkey('tophat', 0.1) != pv.genkey('tophat', 0.10000001)


def test_flatten_numbers_no_array_to_scalar():
    """ P2/E1: no float(<array>) (an error in numpy >= 2.4). """
    assert pv.flatten_numbers(np.array([[3.5]])) == [3.5]
    assert pv.flatten_numbers([600, np.array([1, 2])]) == [600., 1., 2.]
    assert pv.flatten_numbers(None) == []
    assert pv.flatten_numbers(7) == [7.]


def _matlab_round(v):
    return math.floor(v + 0.5)


def test_focusplaneindex_matches_matlab():
    """ P3 (ceil(nz/2)) and P9 (round(end/2)), MATLAB 1-based -> 0-based. """
    for nz in range(1, 40):
        idx = pv.focusplaneindex(nz)
        assert idx == math.ceil(nz / 2) - 1
        assert idx == _matlab_round(nz / 2) - 1
        if nz % 2:
            assert idx == nz // 2  # central plane for odd nz (always the case in effField)


def test_parse_pinhole_args():
    p = pv.parse_pinhole_args
    default = {'AU': 1.0, 'diameter': None, 'offset': [0.0, 0.0]}
    assert p() == default
    assert p("AU", 1) == default                       # MATLAB style (used in examples)
    assert p(AU=1) == default
    assert p("AU", 0.8, "offset", [360, 0]) == {'AU': 0.8, 'diameter': None, 'offset': [360.0, 0.0]}
    assert p(AU=1, offset=np.array([5, -3])) == {'AU': 1.0, 'diameter': None, 'offset': [5.0, -3.0]}
    assert p(diameter=600.0, offset=[0, 0]) == {'AU': 1.0, 'diameter': 600, 'offset': [0.0, 0.0]}
    assert p(diameter=[]) == default                   # MATLAB: [] -> computed from AU
    assert p("au", 2)['AU'] == 2.0                     # case-insensitive names
    assert p(**{"AU": 1})['AU'] == 1.0
    # old positional signature (lambda_nm, AU, diameter, offset); lambda is ignored
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        assert p(600, 1.5) == {'AU': 1.5, 'diameter': None, 'offset': [0.0, 0.0]}
        assert p(**{'lambda': 650}) == default
        assert len(w) == 2
    for bad_args, bad_kwargs in ((("AU",), {}), (("AU", 1), {'AU': 2}), ((), {'foo': 1}),
                                 ((), {'offset': [1, 2, 3]}), ((), {'diameter': [1, 2]})):
        try:
            p(*bad_args, **bad_kwargs)
        except (TypeError, ValueError):
            pass
        else:
            raise AssertionError(f"no error for {bad_args} {bad_kwargs}")


def test_setpinhole_call_semantics():
    """ setpinhole computes the diameter from AU and sys.loem/NA, passes
    [diameter, *offset] to calculatePSFs and caches; no PSF is built here. """
    psf = pv.PsfVectorial()
    calls = []

    def fake_calculatePSFs(phasepattern, Lxs=None, forcecalculation=False):
        calls.append((phasepattern, list(Lxs)))
        key = pv.genkey(phasepattern, Lxs)
        psf.PSFs[key] = None
        return key

    psf.calculatePSFs = fake_calculatePSFs
    sysp = psf.parameters['sys']
    d1 = int(round(1.22 * sysp['loem'] * 1e9 / sysp['NA']))
    psf.setpinhole("AU", 1)
    assert calls[-1] == ('pinhole', [d1, 0.0, 0.0])
    assert psf.PSFph == pv.genkey('pinhole', [d1, 0, 0])
    assert psf.pinholepar == {'offset': [0.0, 0.0], 'diameter': d1}
    psf.setpinhole(AU=1, offset=np.array([0, 0]))      # unchanged -> cached
    assert len(calls) == 1
    psf.setpinhole("AU", 0.8, "offset", [360, 0])
    d08 = int(round(0.8 * 1.22 * sysp['loem'] * 1e9 / sysp['NA']))
    assert calls[-1] == ('pinhole', [d08, 360.0, 0.0])
    psf.setpinhole(**psf.pinholepar)                    # as done by setpar
    assert len(calls) == 2
    psf.setpinhole(diameter=500)
    assert calls[-1] == ('pinhole', [500, 0.0, 0.0])


def test_addzernikeaberrations_empty_and_list():
    """ P10 """
    for Zr in ([], None, np.zeros((0, 3))):
        assert pv.addzernikeaberrations({'Ei': ['circular']}, {'Zr': Zr})['Ei'] == ['circular']
        assert pv.addzernikeaberrations({'Ei': ['circular'], 'Zr': Zr}, {})['Ei'] == ['circular']
    sys = pv.addzernikeaberrations({'Ei': ['circular']}, {'Zr': [[2, 2, 0.1]]})
    assert sys['Ei'] == ['circular', 'zernike'] and sys['Zr'] == [[2, 2, 0.1]]
    # does not modify the list it was given
    Ei = ['circular']
    pv.addzernikeaberrations({'Ei': Ei, 'Zr': [2, 2, 0.1]}, {})
    assert Ei == ['circular']


def _sys():
    psf = pv.PsfVectorial()
    sys = copy.deepcopy(psf.parameters['sys'])
    sys['delshift'] = 0.3
    return sys, psf.parameters


def test_modifier_order_and_zernike_list():
    """ P5: gauss/phaseramp work after the polarization modifier;
    P10: a list Zr works in the zernike modifier. """
    sys, _ = _sys()
    M, N = 30., 100

    def E(Ei, **kw):
        return libmodifiers.modifiers(dict(sys, Ei=Ei, **kw), M, N)[0]

    np.testing.assert_allclose(E(['circular', 'phaseramp']), E(['phaseramp', 'circular']), atol=1e-12)
    np.testing.assert_allclose(E(['circular', 'gauss']), E(['gauss', 'circular']), rtol=1e-12)
    np.testing.assert_allclose(E(['linear', 'gauss', 'phaseramp']), E(['gauss', 'phaseramp', 'linear']), rtol=1e-12)
    np.testing.assert_allclose(E(['circular', 'pishift']), E(['pishift', 'circular']), atol=1e-12)
    Zr = [[2, 2, 0.1], [4, 0, 0.05]]
    np.testing.assert_allclose(E(['circular', 'zernike'], Zr=Zr),
                               E(['circular', 'zernike'], Zr=np.array(Zr, float)))
    np.testing.assert_allclose(E(['circular', 'zernike'], Zr=[2, 2, 0.1]),
                               E(['circular', 'zernike'], Zr=np.array([[2, 2, 0.1]])))
    assert E(['phaseramp', 'circular']).shape == (3, 2 * int(np.ceil(M + 2)) + 1, 2 * int(np.ceil(M + 2)) + 1)


def test_effField_does_not_modify_inputs():
    """ P4 """
    sys, par = _sys()
    sys.pop('zo'); sys.pop('ns')
    sys.update(Ei=['circular'], rx=40e-9, ry=40e-9, rz=40e-9, Na=30)
    out = {'dr': 20e-9, 'dz': 20e-9}
    sys0, out0 = copy.deepcopy(sys), copy.deepcopy(out)
    res = effField(sys, out, par['opt'])
    assert res['E'].shape[0] == 3
    assert sys.keys() == sys0.keys() and out == out0


if __name__ == '__main__':
    for name, f in list(globals().items()):
        if name.startswith('test_') and callable(f):
            f()
            print(f"{name}: ok")
