"""Fast regression tests for the core bug fixes (docs/REVIEW_MATLAB_vs_Python.md).

Run from the parent of the repository, e.g.
    cd /path/to/parent && python -m pytest SimuFLUX/python/test/test_bugfixes_core.py
Only analytic PSFs are used, so the whole file runs in well under a minute.
"""
import os
import warnings

import numpy as np
import pytest

from ..simulators.simulator import Simulator
from ..simulators.sim_sequencefile import SimSequencefile
from ..simulators.sim_sequencefile_abberior import SimSequencefileAbberior
from ..psfs import PsfDonut2D, PsfGauss2D
from ..fluorophores import FlStatic, FlBleach, FlCollection
from ..estimators import (est_qLSQiter2D, est_qLSQiter1D, est_qLSQ1_2D, est_GaussLSQ1_2D,
                          est_donutLSQ1_2D, est_qMLE1D, est_qDirectFitBg1D, est_zline,
                          est_octahedron, est_pinholeorbit)

EXAMPLES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'examples')


@pytest.fixture(autouse=True)
def _quiet():
    np.random.seed(0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        yield


def make_sim(pos=(5, 3, 0), estimator=est_qLSQiter2D, parameters=('L', 'probecenter'), dim=(0, 1),
             fl=None, pointdwelltime=0.1):
    fl = fl if fl is not None else FlStatic(pos=list(pos), brightness=1000)
    sim = Simulator(fluorophores=fl)
    sim.definePattern("donut", PsfDonut2D(), makepattern="orbitscan", orbitpoints=4,
                      probecenter=True, orbitL=100, pointdwelltime=pointdwelltime)
    sim.defineComponent("est", "estimator", estimator, parameters=list(parameters), dim=dim)
    return sim


# ---------------------------------------------------------------- A1, A2, A8
@pytest.mark.parametrize("maxlocs", [1, 10])
def test_A1_A2_A8_number_of_localizations(maxlocs):
    sim = make_sim()
    out = sim.runSequence(["donut", "est"], maxlocs=maxlocs)
    assert out.loc.xnm.shape == (maxlocs, 1)
    assert out.raw.shape[0] == maxlocs
    assert out.bg_photons_gt.shape == (1, maxlocs)
    assert out.loc.abortcondition[-1, 0] == 1
    assert np.all(out.raw[-1] >= 0)  # last row is filled, not the -1 placeholder
    # A8: par is stored from the first localization
    assert len(out.par) >= 1 and not isinstance(out.par[0], list)


# ---------------------------------------------------------------- A3, A13
def test_A3_A13_repetitions_and_fluorophore_arrays():
    sim = make_sim()
    out = sim.runSequence(["donut", "est"], maxlocs=5, repetitions=3)
    assert out.loc.xnm.shape == (15, 1)
    assert out.fluorophores.pos.shape == (15, 1, 3)
    assert out.fluorophores.int.shape == (15, 1)  # (loc, numfl) as MATLAB
    assert np.ravel(out.bg_photons_est).shape == (3,)
    st = sim.summarize_results(out, display=False)
    assert np.all(np.isfinite(st.std[:2]))


# ---------------------------------------------------------------- A4, A5
def _zscan_intensity(nfl):
    if nfl == 0:
        fl = FlStatic(pos=[150, 0, 0])
    else:
        fl = FlCollection()
        fl.set([FlStatic(pos=[150, 0, 0]) for _ in range(nfl)])
    sim = Simulator(fluorophores=fl)
    psf = PsfDonut2D()
    psf.sigmaz = 300  # z-dependent pinhole factor
    sim.definePattern("z", psf, makepattern="zscan", probecenter=False, orbitL=400, pointdwelltime=1)
    sim.posEOD = [0, 0, 100]
    out = sim.patternscan("z")
    return np.ravel(out.intensity) / max(nfl, 1)


def test_A4_collection_z_handling():
    single = _zscan_intensity(0)
    for nfl in (1, 2, 3):
        np.testing.assert_allclose(_zscan_intensity(nfl), single, rtol=1e-12)
    # A5: the two z points are at -L/2 and +L/2, so they differ
    assert not np.isclose(single[0], single[1])


def test_A5_zscan_pattern():
    p = Simulator().make_orbit_pattern("zscan", 2, True)
    np.testing.assert_array_equal(p, [[0, 0, -1], [0, 0, 1], [0, 0, 0]])


# ---------------------------------------------------------------- A6
def test_A6_pointdwelltime_per_point_and_scalar_zeropos():
    sim = Simulator(fluorophores=FlStatic(pos=[5, 3, 0]))
    sim.definePattern("p", PsfDonut2D(), makepattern="orbitscan", orbitpoints=4, probecenter=True,
                      orbitL=100, pointdwelltime=[0.1, 0.1, 0.1, 0.1, 0.2], zeropos=0)
    assert sim.patterns["p"].pointdwelltime.shape == (1, 5)
    out = sim.patternscan("p")
    assert out.phot.shape == (5, 1)


# ---------------------------------------------------------------- A7
def test_A7_crbdirect_absolute_dims():
    psf = PsfDonut2D()
    psf.sigmaz = 300
    sim = Simulator(fluorophores=FlStatic(pos=[20, 10, 30]))
    sim.definePattern("p", psf, patternpos=np.array([[-50, 0, -100], [50, 0, -100], [0, 0, 100],
                                                     [0, 50, 0], [0, -50, 0]]))
    lp = sim.calculateCRBdirect("p", dim=(0, 2))
    assert lp.shape == (3,) and lp[1] == 0 and np.all(np.isfinite(lp[[0, 2]]))
    lp = sim.calculateCRBdirect("p", dim=(1,))
    assert lp[0] == 0 and lp[2] == 0 and np.isfinite(lp[1]) and lp[1] > 0


# ---------------------------------------------------------------- A10
def test_A10_std_uses_N_minus_1():
    sim = make_sim()
    out = sim.runSequence(["donut", "est"], maxlocs=50)
    st = sim.summarize_results(out, display=False)
    d = np.ravel(out.loc.xnm) - np.ravel(out.loc.xfl1)
    np.testing.assert_allclose(st.std[0], np.nanstd(d, ddof=1))


# ---------------------------------------------------------------- A14
def test_A14_simsequencefile_float_estimates():
    sim = SimSequencefile(fluorophores=FlStatic(pos=[10, 5, 0]))
    sim.loadsequence(os.path.join(EXAMPLES, 'Imaging_2D.json'))
    sim.sequence['locLimit'] = 60
    out = sim.runSequence()
    x = np.ravel(out.loc.xnm)
    x = x[np.isfinite(x)]
    assert np.any(np.abs(x - np.round(x)) > 1e-6)


# ---------------------------------------------------------------- A22
def test_A22_qLSQ1_2D_returns_xyz():
    pp = np.array([[50, 0, 0], [-50, 0, 0], [0, 50, 0], [0, -50, 0]], float)
    xest = est_qLSQ1_2D(np.array([[1.], [3.], [2.], [2.]]), pp)
    np.testing.assert_allclose(xest, [12.5, 0, 0])
    sim = make_sim(estimator=est_qLSQ1_2D, parameters=['patternpos'])
    out = sim.runSequence(["donut", "est"], maxlocs=3)
    assert out.loc.xnm.shape == (3, 1)


# ---------------------------------------------------------------- B5
def test_B5_gauss_centre_correction():
    s, L, x0 = 120.0, 100.0, 10.0
    pp = np.array([[50, 0, 0], [-50, 0, 0], [0, 50, 0], [0, -50, 0], [0, 0, 0]], float)
    intensity = np.exp(-np.sum((np.array([x0, 0, 0]) - pp) ** 2, 1) / 2 / s ** 2)
    with_c = est_GaussLSQ1_2D(intensity, pp, L, s, True)
    without = est_GaussLSQ1_2D(intensity, pp, L, s, False)
    np.testing.assert_allclose(with_c[0], x0, rtol=0.02)
    assert without[0] < 0.9 * x0  # uncorrected estimate is biased low by K/(K+exp(Ls2))
    np.testing.assert_allclose(est_pinholeorbit(intensity, pp, L, s, True), -with_c)


# ---------------------------------------------------------------- B6
def test_B6_budget_never_negative_with_pinhole_factor():
    fl = FlBleach(pos=[0, 0, 0], brightness=1000)
    fl.photonbudget = 100
    fl.remainingphotons = 100.0
    detected = 0.0
    for _ in range(20):
        detected += np.sum(fl.intensity(np.array([1.0]), 0.1, 0, 0.5))
        assert np.all(np.ravel(fl.remainingphotons) >= -1e-9)
    # emitted = detected / phfac must equal the whole budget
    np.testing.assert_allclose(detected / 0.5, 100.0)
    # phfac == 0 with infinite budget must not produce NaN
    fl2 = FlBleach()
    out = fl2.intensity(np.array([0.0]), 0.1, 0, np.array([0.0]))
    assert np.all(np.isfinite(out)) and fl2.remainingphotons == np.inf


# ---------------------------------------------------------------- B1, B8 (Abberior)
def test_B1_recentering_continues_after_invalid_localization():
    np.random.seed(3)
    sim = SimSequencefileAbberior(fluorophores=FlStatic(pos=[5, 5, 0]), background=800)
    sim.psfvec = PsfDonut2D()
    sim.loadsequence(os.path.join(EXAMPLES, 'Tracking_2D.json'))
    sim.sequence['locLimit'] = 300
    out = sim.runSequence()
    vld = np.ravel(out.loc.vld)
    inv = np.where(vld == 0)[0]
    if len(inv) == 0 or inv[0] > len(vld) - 20:
        pytest.skip("no early invalid localization with this seed")
    eod = np.ravel(out.loc.xeod)[inv[0] + 1:]
    assert np.sum(np.abs(np.diff(eod)) > 0) > 0  # EOD still updated
    # B8: efo is per localization, consistent with its own row
    loc = out.loc
    pdt = np.ravel(sim.patterns["itr2"].pointdwelltime)
    rows = np.where(np.ravel(loc.itr) == 2)[0]
    reps = np.ravel(loc.patternrepeat)[rows] * sim.sequence['Itr'][2]['patRepeat']
    np.testing.assert_allclose(np.ravel(loc.efo)[rows], np.ravel(loc.eco)[rows] / np.sum(pdt[:-1]) / reps)
    np.testing.assert_allclose(np.ravel(loc.efc)[rows], np.ravel(loc.ecc)[rows] / pdt[-1] / reps)
    other = np.where(np.ravel(loc.ecc) == -1)[0]  # iterations without centre probing
    assert np.all(np.ravel(loc.efc)[other] == -1)


def test_B2_B3_background_abort():
    # only background (1 kHz), no fluorescence: the trace must end after maxOffTime
    sim = SimSequencefileAbberior(fluorophores=FlStatic(pos=[0, 0, 0], brightness=0), background=1)
    sim.psfvec = PsfDonut2D()
    sim.loadsequence(os.path.join(EXAMPLES, 'Tracking_2D.json'))
    sim.sequence['locLimit'] = 2000
    sim.sequence['maxOffTime'] = 0.005  # s -> 5 ms
    out = sim.runSequence()
    assert out.loc.xnm.shape[0] < 10
    assert np.ravel(out.loc.abortcondition)[-1] == 1
    assert sim.time < 20  # ms; with the old *1e6 factor this ran for seconds


# ---------------------------------------------------------------- C12
def test_C12_scan_fov_restores_position():
    sim = make_sim(pos=(5, 3, 0))
    sim.scan_fov(["donut", "est"], [0, 20], maxlocs=5, display=False)
    np.testing.assert_array_equal(sim.fluorophores.pos, [5, 3, 0])


# ---------------------------------------------------------------- E1
def test_E1_estimators_accept_column_and_flat_input():
    rng = np.random.default_rng(1)
    pp4c = np.array([[50, 0, 0], [0, 50, 0], [-50, 0, 0], [0, -50, 0], [0, 0, 0]], float)
    cases = [
        (est_qLSQiter2D, rng.uniform(5, 10, 5), (100, True)),
        (est_qLSQiter2D, rng.uniform(5, 10, 6), (100, False)),
        (est_qLSQiter1D, rng.uniform(5, 10, 3), (100,)),
        (est_qMLE1D, rng.uniform(5, 10, 3), (100,)),
        (est_qDirectFitBg1D, rng.uniform(5, 10, 3), (100,)),
        (est_donutLSQ1_2D, rng.uniform(5, 10, 5), (pp4c, 100, 310)),
        (est_GaussLSQ1_2D, rng.uniform(5, 10, 5), (pp4c, 100, 120, True)),
        (est_qLSQ1_2D, rng.uniform(5, 10, 5), (pp4c,)),
        (est_zline, rng.uniform(5, 10, 5), (np.array([150., 150.]),)),
        (est_octahedron, rng.uniform(5, 10, 7),
         (np.vstack([pp4c[:4], [[0, 0, -50], [0, 0, 50], [0, 0, 0]]]), 100, 310)),
    ]
    for f, p, args in cases:
        a = np.atleast_1d(f(p.reshape(-1, 1), *args))
        b = np.atleast_1d(f(p, *args))
        assert a.ndim == 1 and a.shape == b.shape, f.__name__
        np.testing.assert_allclose(a, b, err_msg=f.__name__)


def test_E1_simulator_time_is_scalar():
    sim = make_sim()
    sim.runSequence(["donut", "est"], maxlocs=2)
    assert np.ndim(sim.time) == 0
