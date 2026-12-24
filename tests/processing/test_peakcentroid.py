#
# Copyright 2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Tests for the offset between the centroid and the peak of the arc lines"""

import json
import logging

import numpy
import pytest
from numina.array.wavecalib.solutionarc import CrLinear, SolutionArcCalibration

from megaradrp.processing import peakcentroid
from megaradrp.products.tracemap import GeometricTrace, TraceMap
from megaradrp.products.wavecalibration import FiberSolutionArcCalibration, WavelengthCalibration

NCOLS = 800
NFIBERS = 48
FIBERS = list(range(1, NFIBERS + 1))
# lines every 60 pixels of the RSS, separated more than the isolation distance
CENTRES = numpy.arange(40.3, NCOLS - 40, 60.0)
SIGMA = 1.3
BACK = 100.0


def wing_fraction(x):
    """Flux of the wing relative to the core, growing towards the start of the RSS"""
    return 0.15 * (1 - x / NCOLS)


def line(x, xc, amp, wing=0.0):
    """Gaussian core plus a broad Gaussian wing, 3 pixels redward (to larger x)"""
    core = numpy.exp(-0.5 * ((x - xc) / SIGMA) ** 2)
    broad = (wing * SIGMA / 3.0) * numpy.exp(-0.5 * ((x - xc - 3.0) / 3.0) ** 2)
    return amp * (core + broad)


def expected_offset(xc, wing):
    """Centroid of the profile within +-12 pixels minus its maximum, sampled finely"""
    x = numpy.linspace(xc - 12, xc + 12, 24001)
    y = line(x, xc, 1.0, wing)
    return (x * y).sum() / y.sum() - x[numpy.argmax(y)]


def make_rss(amp=20000.0, wings=True, extra=(), noise=None):
    x = numpy.arange(NCOLS)
    rss = numpy.full((NFIBERS, NCOLS), BACK)
    for fibid in FIBERS:
        for xc in CENTRES:
            rss[fibid - 1] += line(x, xc, amp, wing_fraction(xc) if wings else 0.0)
        for xc, a in extra:
            rss[fibid - 1] += line(x, xc, a)
    if noise is not None:
        rss = noise.poisson(rss).astype(float)
    return rss


def make_wlcalib():
    wlcalib = WavelengthCalibration(instrument="MEGARA")
    wlcalib.total_fibers = NFIBERS
    for fibid in FIBERS:
        sol = SolutionArcCalibration([], [6000.0, 0.3], 0.0, CrLinear(0, 0, 0, 0, 0))
        wlcalib.contents.append(FiberSolutionArcCalibration(fibid, sol))
    return wlcalib


def make_tracemap():
    tracemap = TraceMap(instrument="MEGARA")
    tracemap.total_fibers = NFIBERS
    for fibid in FIBERS:
        tracemap.contents.append(GeometricTrace(fibid, 1, 1, NCOLS, fitparms=[5.0 + 10.0 * fibid]))
    return tracemap


def test_symmetric_lines():
    """Gaussian lines have the centroid at the peak"""
    lines = peakcentroid.measure_peak_centroid(make_rss(wings=False), make_wlcalib())
    assert len(lines) == NFIBERS * len(CENTRES)
    assert numpy.all(numpy.abs(lines["dc"]) < 0.005)
    # wavelength with the solution, 1-based pixels
    assert numpy.allclose(lines["wavelength"], 6000.0 + 0.3 * (lines["x"] + 1))
    assert numpy.allclose(lines["dispersion"], 0.3)


def test_asymmetric_lines():
    """The offset follows the centroid of the profile minus its peak, positive towards the wing"""
    lines = peakcentroid.measure_peak_centroid(make_rss(), make_wlcalib())
    assert len(lines) == NFIBERS * len(CENTRES)
    for xc in CENTRES:
        sel = numpy.abs(lines["x"] - xc) < 1
        assert numpy.median(lines["dc"][sel]) == pytest.approx(expected_offset(xc, wing_fraction(xc)), abs=0.02)
    kms = peakcentroid.C_KMS * lines["dc"] * lines["dispersion"] / lines["wavelength"]
    assert numpy.allclose(lines["dc_kms"], kms, rtol=1e-5)
    assert numpy.all(lines["dc"][numpy.abs(lines["x"] - CENTRES[0]) < 1] > 0.2)


def test_isolation():
    """A neighbour of 2 % within the isolation distance, even without prominence, rejects the line"""
    rss = make_rss(extra=[(CENTRES[3] + 9.0, 400.0)])
    lines = peakcentroid.measure_peak_centroid(rss, make_wlcalib())
    assert not numpy.any(numpy.abs(lines["x"] - CENTRES[3]) < 2)
    assert len(lines) == NFIBERS * (len(CENTRES) - 1)


def test_error_cut():
    """Faint lines, with a centroid error over MAX_ERROR, are not used"""
    rng = numpy.random.default_rng(1)
    bright = peakcentroid.measure_peak_centroid(make_rss(noise=rng), make_wlcalib())
    # the noise makes local maxima on the wings of some lines, which are then not isolated
    assert len(bright) > 0.95 * NFIBERS * len(CENTRES)
    assert numpy.all(bright["error"] < peakcentroid.MAX_ERROR)
    faint = peakcentroid.measure_peak_centroid(make_rss(amp=300.0, noise=rng), make_wlcalib())
    assert len(faint) == 0


def test_saturated():
    """A line with a saturated pixel near its trace is not used"""
    saturated = numpy.zeros((NFIBERS * 10 + 20, NCOLS), dtype=bool)
    fibid = 4
    x = CENTRES[5]
    column = int(round(NCOLS - 1 - x))
    saturated[5 + 10 * fibid + 2, column + 1] = True
    lines = peakcentroid.measure_peak_centroid(
        make_rss(), make_wlcalib(), apertures=make_tracemap(), saturated=saturated
    )
    assert len(lines) == NFIBERS * len(CENTRES) - 1
    assert not numpy.any((lines["fiber"] == fibid) & (numpy.abs(lines["x"] - x) < 1))


def test_valid_solutions():
    wlcalib = make_wlcalib()
    wlcalib.contents[0].add_flag("deviant")
    lines = peakcentroid.measure_peak_centroid(make_rss(), wlcalib)
    assert set(lines["fiber"]) == set(FIBERS[1:])


def test_no_lines():
    lines = peakcentroid.measure_peak_centroid(numpy.full((NFIBERS, NCOLS), BACK), make_wlcalib())
    assert len(lines) == 0
    assert peakcentroid.peak_centroid_table(lines, NFIBERS) is None


def test_table_and_evaluation():
    """Median per line and band, linear interpolation between lines and bands, border values outside"""
    lines = peakcentroid.measure_peak_centroid(make_rss(), make_wlcalib())
    table = peakcentroid.peak_centroid_table(lines, NFIBERS, nbands=4)
    json.dumps(table)
    wl = 6000.0 + 0.3 * (CENTRES + 1)
    assert table["wavelengths"] == pytest.approx(wl, abs=0.02)
    assert table["fibers"] == [[1, 12], [13, 24], [25, 36], [37, 48]]
    assert table["nlines"] == len(lines)
    dc = numpy.array(table["dc_kms"])
    assert dc.shape == (len(CENTRES), 4)
    # the offset decreases with the wavelength, as the wing
    assert numpy.all(numpy.diff(dc[:, 0]) < 0)
    mid = 0.5 * (table["wavelengths"][0] + table["wavelengths"][1])
    value = peakcentroid.evaluate_peak_centroid(table, mid, 18.5)
    assert value == pytest.approx(0.5 * (dc[0, 1] + dc[1, 1]), abs=1e-6)
    assert peakcentroid.evaluate_peak_centroid(table, wl[0] - 100.0, 1) == pytest.approx(dc[0, 0])
    assert peakcentroid.evaluate_peak_centroid(table, wl[-1] + 100.0, 48) == pytest.approx(dc[-1, 3])
    grid = peakcentroid.evaluate_peak_centroid(table, wl[:, None], numpy.array([1, 48])[None, :])
    assert grid.shape == (len(CENTRES), 2)
    blue, red = peakcentroid.peak_centroid_ends(table)
    assert blue == pytest.approx(numpy.median(dc[0]))
    assert red == pytest.approx(numpy.median(dc[-1]))


def test_table_missing_bands():
    """A band without measurements of a line takes the value interpolated from the other bands"""
    table = {
        "wavelengths": [6000.0, 6100.0],
        "fibers": [[1, 10], [11, 20], [21, 30]],
        "dc_kms": [[1.0, None, 3.0], [None, 2.0, None]],
    }
    assert peakcentroid.evaluate_peak_centroid(table, 6000.0, 15.5) == pytest.approx(2.0)
    assert peakcentroid.evaluate_peak_centroid(table, 6100.0, 1) == pytest.approx(2.0)


def test_broad_line_shift():
    """Shift in wavelength units, scaled by the fraction picked up by the measurement"""
    wlcalib = make_wlcalib()
    assert peakcentroid.broad_line_shift(wlcalib, 6050.0, 3) is None
    wlcalib.peak_centroid = {"wavelengths": [6000.0, 6100.0], "fibers": [[1, 24]], "dc_kms": [[10.0], [0.0]]}
    assert peakcentroid.broad_line_shift(wlcalib, 6050.0, 3) == pytest.approx(5.0 * 6050.0 / peakcentroid.C_KMS)
    half = peakcentroid.broad_line_shift(wlcalib, 6050.0, 3, fraction=0.5)
    assert half == pytest.approx(2.5 * 6050.0 / peakcentroid.C_KMS)


def test_wlcalib_state():
    """The field is saved only when measured, and read back"""
    wlcalib = make_wlcalib()
    assert "peak_centroid" not in wlcalib.__getstate__()
    table = {"wavelengths": [6000.0], "fibers": [[1, 24]], "dc_kms": [[1.5]], "nlines": 30}
    wlcalib.peak_centroid = table
    state = wlcalib.__getstate__()
    new = WavelengthCalibration.__new__(WavelengthCalibration)
    new.__setstate__(state)
    assert new.peak_centroid == table
    del state["peak_centroid"]
    new.__setstate__(state)
    assert new.peak_centroid == {}


def test_arc_recipe_stores_peak_centroid(caplog):
    from megaradrp.recipes.calibration.arc import ArcCalibrationRecipe

    recipe = ArcCalibrationRecipe()
    wlcalib = make_wlcalib()
    saturated = numpy.zeros((NFIBERS * 10 + 20, NCOLS), dtype=bool)
    with caplog.at_level(logging.INFO):
        recipe.store_peak_centroid(make_rss(), saturated, make_tracemap(), wlcalib)
    assert len(wlcalib.peak_centroid["wavelengths"]) == len(CENTRES)
    assert len(wlcalib.peak_centroid["fibers"]) == peakcentroid.NBANDS
    assert "offset between the centroid and the peak" in caplog.text
    wlcalib = make_wlcalib()
    with caplog.at_level(logging.INFO):
        recipe.store_peak_centroid(numpy.full((NFIBERS, NCOLS), BACK), saturated, make_tracemap(), wlcalib)
    assert wlcalib.peak_centroid == {}
    assert "no isolated lines" in caplog.text
