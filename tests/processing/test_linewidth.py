#
# Copyright 2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Tests for the width of the arc lines (megaradrp#422, megaradrp#421)"""

import json

import numpy
import pytest
from astropy.io import fits
from astropy.table import Table
from numina.array.wavecalib.solutionarc import CrLinear, SolutionArcCalibration

from megaradrp.processing import linewidth
from megaradrp.products.tracemap import GeometricTrace, TraceMap
from megaradrp.products.wavecalibration import FiberSolutionArcCalibration, WavelengthCalibration

NCOLS = 600
NFIBERS = 60
FIBERS = list(range(1, NFIBERS + 1))
# lines every 40 pixels of the RSS
CENTRES = numpy.arange(20.3, NCOLS - 20, 40.0)


def true_fwhm(column, fiber):
    """FWHM of the lines, growing with the column of the detector and the fiber"""
    return 2.6 + 1.0 * (column / (NCOLS - 1)) ** 2 + 0.2 * fiber / NFIBERS


def make_rss(peak=1000.0, extra=()):
    x = numpy.arange(NCOLS)
    rss = numpy.full((NFIBERS, NCOLS), 10.0)
    for fibid in FIBERS:
        for xc in list(CENTRES) + list(extra):
            # the RSS is flipped, the column of the detector is NCOLS - 1 - x
            sigma = true_fwhm(NCOLS - 1 - xc, fibid) / linewidth.GAUSS_TO_FWHM
            rss[fibid - 1] += peak * numpy.exp(-0.5 * ((x - xc) / sigma) ** 2)
    return rss


def make_tracemap():
    tracemap = TraceMap(instrument="MEGARA")
    tracemap.total_fibers = NFIBERS
    for fibid in FIBERS:
        tracemap.contents.append(GeometricTrace(fibid, 1, 1, NCOLS, fitparms=[5.0 + 10.0 * fibid]))
    return tracemap


def make_wlcalib():
    wlcalib = WavelengthCalibration(instrument="MEGARA")
    wlcalib.total_fibers = NFIBERS
    for fibid in FIBERS:
        sol = SolutionArcCalibration([], [6000.0, 0.3], 0.0, CrLinear(0, 0, 0, 0, 0))
        wlcalib.contents.append(FiberSolutionArcCalibration(fibid, sol))
    return wlcalib


def test_measure_line_widths():
    """The Gaussian FWHM of the lines, in one of every three fibers"""
    lines = linewidth.measure_line_widths(make_rss(), make_tracemap(), make_wlcalib())
    assert set(lines["fiber"]) == set(FIBERS[::3])
    assert len(lines) == len(FIBERS[::3]) * len(CENTRES)
    assert numpy.allclose(lines["column"], NCOLS - 1 - lines["x"])
    assert numpy.allclose(lines["fwhm"], true_fwhm(lines["column"], lines["fiber"]), rtol=1e-3)
    # wavelength and FWHM in wavelength with the solution, 1-based pixels
    assert numpy.allclose(lines["wavelength"], 6000.0 + 0.3 * (lines["x"] + 1))
    assert numpy.allclose(lines["fwhm_wl"], 0.3 * lines["fwhm"], rtol=1e-6)
    assert numpy.allclose(lines["peak"], 1000.0, rtol=1e-3)


def test_measure_line_widths_isolated():
    """A line with a neighbour brighter than 3 % of its height within 10 pixels is not used"""
    rss = make_rss(extra=[CENTRES[3] + 8.0])
    lines = linewidth.measure_line_widths(rss, make_tracemap(), make_wlcalib(), fiber_step=1)
    near = numpy.abs(lines["x"] - CENTRES[3]) < 12
    assert not near.any()
    assert len(lines) == NFIBERS * (len(CENTRES) - 1)


def test_measure_line_widths_saturated():
    """A line with a saturated pixel of the reduced image near its trace is not used"""
    image = numpy.zeros((NFIBERS * 10 + 20, NCOLS))
    fibid = 4
    x = CENTRES[5]
    column = int(round(NCOLS - 1 - x))
    image[5 + 10 * fibid + 2, column + 1] = linewidth.SATURATION
    lines = linewidth.measure_line_widths(make_rss(), make_tracemap(), make_wlcalib(), image=image)
    assert len(lines) == len(FIBERS[::3]) * len(CENTRES) - 1
    assert not numpy.any((lines["fiber"] == fibid) & (numpy.abs(lines["x"] - x) < 1))


def test_measure_line_widths_valid_solutions():
    """Only the fibers with a valid solution and trace are measured"""
    wlcalib = make_wlcalib()
    wlcalib.contents[0].add_flag("deviant")
    tracemap = make_tracemap()
    tracemap.contents[1].fitparms = []
    lines = linewidth.measure_line_widths(make_rss(), tracemap, wlcalib, fiber_step=1)
    assert set(lines["fiber"]) == set(FIBERS[2:])


def test_measure_line_widths_no_lines():
    lines = linewidth.measure_line_widths(numpy.full((NFIBERS, NCOLS), 10.0), make_tracemap(), make_wlcalib())
    assert len(lines) == 0
    assert linewidth.fit_width_model(lines, NCOLS, NFIBERS) is None


def test_fit_width_model():
    """The model reproduces the FWHM over the detector"""
    lines = linewidth.measure_line_widths(make_rss(), make_tracemap(), make_wlcalib())
    model = linewidth.fit_width_model(lines, NCOLS, NFIBERS)
    assert model["degree"] == linewidth.MODEL_DEGREE
    assert model["used"].all()
    assert model["rms"] < 0.01
    columns, fibers = numpy.meshgrid(numpy.linspace(20, 580, 15), numpy.linspace(1, 58, 10))
    expected = true_fwhm(columns, fibers)
    assert numpy.allclose(linewidth.evaluate_width_model(model, columns, fibers), expected, rtol=0.005)


def test_fit_width_model_outliers():
    """The lines far from the model are rejected"""
    lines = linewidth.measure_line_widths(make_rss(), make_tracemap(), make_wlcalib())
    lines["fwhm"][[3, 30, 60]] *= 1.5
    model = linewidth.fit_width_model(lines, NCOLS, NFIBERS)
    assert numpy.flatnonzero(~model["used"]).tolist() == [3, 30, 60]


def test_fit_width_model_few_lines():
    """With few lines the degree is lowered, down to a constant"""
    lines = Table({"column": [100.0, 300.0, 500.0], "fiber": [10, 20, 30], "fwhm": [3.0, 3.2, 3.1]})
    model = linewidth.fit_width_model(lines, NCOLS, NFIBERS)
    assert model["degree"] == (0, 0)
    assert linewidth.evaluate_width_model(model, 50.0, 1) == pytest.approx(3.1)


def test_evaluate_width_model_limits():
    """Out of the lines, the column and fiber are those of the border, and the FWHM is in the range of the lines"""
    lines = Table({"column": numpy.repeat([100.0, 200.0, 300.0], 10), "fiber": numpy.tile(numpy.arange(10, 20), 3)})
    lines["fwhm"] = 2.0 + 0.01 * lines["column"]
    model = linewidth.fit_width_model(lines, NCOLS, NFIBERS, degree=(2, 1))
    assert linewidth.evaluate_width_model(model, 0.0, 15) == pytest.approx(3.0)
    assert linewidth.evaluate_width_model(model, 599.0, 50) == pytest.approx(5.0)
    assert model["columns"] == (100.0, 300.0)
    assert model["fibers"] == (10.0, 19.0)


def test_width_image():
    """The model in the pixels of the detector, with the fiber of each pixel from the traces"""
    lines = linewidth.measure_line_widths(make_rss(), make_tracemap(), make_wlcalib())
    model = linewidth.fit_width_model(lines, NCOLS, NFIBERS)
    shape = (NFIBERS * 10 + 20, NCOLS)
    image = linewidth.width_image(model, make_tracemap(), shape)
    assert image.shape == shape
    assert image.dtype == numpy.float32
    # the row of the trace of fiber 30, and midway between fibers 30 and 31
    cols = numpy.arange(NCOLS)
    assert numpy.allclose(image[305], linewidth.evaluate_width_model(model, cols, 30), rtol=1e-5)
    assert numpy.allclose(image[310], linewidth.evaluate_width_model(model, cols, 30.5), rtol=1e-5)
    # below the first trace, the first fiber
    assert numpy.allclose(image[0], linewidth.evaluate_width_model(model, cols, 1), rtol=1e-5)


def test_width_image_without_model():
    image = linewidth.width_image(None, make_tracemap(), (10, 20))
    assert numpy.isnan(image).all()


def test_width_hdulist():
    """The image, the model in the header and the lines in the extension LINES"""
    lines = linewidth.measure_line_widths(make_rss(), make_tracemap(), make_wlcalib())
    lines["fwhm"][3] *= 1.5
    model = linewidth.fit_width_model(lines, NCOLS, NFIBERS)
    image = linewidth.width_image(model, make_tracemap(), (NFIBERS * 10 + 20, NCOLS))
    hdul = linewidth.width_hdulist(image, lines, model)
    hdr = hdul[0].header
    assert hdr["BUNIT"] == "pixel"
    assert (hdr["FWNLINES"], hdr["FWNUSED"]) == (len(lines), len(lines) - 1)
    assert (hdr["FWDEG1"], hdr["FWDEG2"]) == linewidth.MODEL_DEGREE
    assert (hdr["FWNCOL"], hdr["FWNFIB"]) == (NCOLS, NFIBERS)
    assert hdr["FWC0_0"] == model["coeff"][0, 0]
    assert hdr["FWC6_4"] == model["coeff"][6, 4]
    assert hdr["FWMEDIAN"] == pytest.approx(numpy.median(lines["fwhm"][model["used"]]), abs=1e-4)
    table = hdul["LINES"].data
    assert len(table) == len(lines)
    assert table["used"].tolist() == model["used"].tolist()
    # the model can be evaluated from the header
    header_model = {
        "degree": (hdr["FWDEG1"], hdr["FWDEG2"]),
        "coeff": numpy.array([[hdr[f"FWC{i}_{j}"] for j in range(5)] for i in range(7)]),
        "ncols": hdr["FWNCOL"],
        "nfibers": hdr["FWNFIB"],
        "columns": (hdr["FWCOL1"], hdr["FWCOL2"]),
        "fibers": (hdr["FWFIB1"], hdr["FWFIB2"]),
        "fwhm": (hdr["FWMIN"], hdr["FWMAX"]),
    }
    assert linewidth.evaluate_width_model(header_model, 300.0, 30) == pytest.approx(
        linewidth.evaluate_width_model(model, 300.0, 30), rel=1e-3
    )


def test_width_hdulist_without_lines():
    lines = linewidth.measure_line_widths(numpy.full((NFIBERS, NCOLS), 10.0), make_tracemap(), make_wlcalib())
    hdul = linewidth.width_hdulist(numpy.full((5, 5), numpy.nan, dtype="float32"), lines, None)
    assert hdul[0].header["FWNLINES"] == 0
    assert "FWDEG1" not in hdul[0].header
    assert len(hdul["LINES"].data) == 0


def reference_lines(reference, factor=1.0, centre=1.0, step=(200, 30)):
    """Lines over the detector with the FWHM of the reference times `factor`, and times `centre` in the centre"""
    columns, fibers = numpy.meshgrid(numpy.arange(50, 4096, step[0]), numpy.arange(1, 624, step[1]))
    columns, fibers = columns.ravel().astype(float), fibers.ravel()
    fwhm = factor * linewidth.evaluate_width_model(reference, columns, fibers)
    mid = (columns > 4096 / 3) & (columns < 2 * 4096 / 3) & (fibers > 623 / 3) & (fibers < 2 * 623 / 3)
    fwhm[mid] *= centre
    return Table({"column": columns, "fiber": fibers, "fwhm": fwhm})


def test_width_reference():
    """The references of the LCB, with the FWHM of the lines of the archive arcs"""
    reference = linewidth.width_reference("LCB", "LR-R", "ThAr")
    assert reference["degree"] == linewidth.MODEL_DEGREE
    assert reference["coeff"].shape == (7, 5)
    assert (reference["ncols"], reference["nfibers"]) == (4096, 623)
    assert 2.5 < linewidth.evaluate_width_model(reference, 2048.0, 312) < 5.0
    assert linewidth.width_reference("LCB", "LR-R", "XX") is None
    assert linewidth.width_reference("MOS", "LR-R", "ThAr") is None
    assert linewidth.width_reference("LCB", None, None) is None


def test_width_references_all():
    """All the references can be evaluated, with a FWHM between 2 and 6 pixels"""
    for vphs in linewidth._width_references()["references"].values():
        for vph, lamps in vphs.items():
            for lamp in lamps:
                reference = linewidth.width_reference("LCB", vph, lamp)
                columns, fibers = numpy.meshgrid(numpy.linspace(0, 4095, 9), numpy.linspace(1, 623, 9))
                fwhm = linewidth.evaluate_width_model(reference, columns, fibers)
                assert numpy.all((fwhm > 2.0) & (fwhm < 6.0)), (vph, lamp)


def test_width_model_dict():
    """The model stored as JSON gives the same FWHM"""
    lines = linewidth.measure_line_widths(make_rss(), make_tracemap(), make_wlcalib())
    model = linewidth.fit_width_model(lines, NCOLS, NFIBERS)
    data = json.loads(json.dumps(linewidth.width_model_to_dict(model)))
    restored = linewidth.width_model_from_dict(data)
    assert restored["degree"] == model["degree"]
    assert linewidth.evaluate_width_model(restored, 300.0, 30) == linewidth.evaluate_width_model(model, 300.0, 30)


def test_width_index():
    """The median ratio to the reference, in all the detector, the centre and the corners"""
    reference = linewidth.width_reference("LCB", "LR-R", "ThAr")
    index = linewidth.width_index(reference_lines(reference, factor=1.05), reference)
    assert index["total"] == pytest.approx(1.05)
    assert index["centre"] == pytest.approx(1.05)
    assert index["corners"] == pytest.approx(1.05)
    assert index["nlines"] == 21 * 21
    assert 0 < index["ncentre"] < index["ncorners"] < index["nlines"]


def test_width_index_centre():
    """Wider lines only in the centre of the detector"""
    reference = linewidth.width_reference("LCB", "LR-R", "ThAr")
    index = linewidth.width_index(reference_lines(reference, centre=1.2), reference)
    assert index["total"] == pytest.approx(1.0)
    assert index["centre"] == pytest.approx(1.2)
    assert index["corners"] == pytest.approx(1.0)


def test_width_index_few_lines():
    """A zone with fewer than MIN_INDEX_LINES lines has no index"""
    reference = linewidth.width_reference("LCB", "LR-R", "ThAr")
    lines = Table({"column": numpy.full(12, 100.0), "fiber": numpy.arange(1, 13), "fwhm": numpy.full(12, 3.0)})
    index = linewidth.width_index(lines, reference)
    assert index["total"] is not None
    assert index["centre"] is None and index["ncentre"] == 0
    assert index["corners"] is not None


def test_width_index_header():
    reference = linewidth.width_reference("LCB", "LR-R", "ThAr")
    lines = reference_lines(reference, factor=1.1)
    lines = lines[lines["fiber"] < 200]
    index = linewidth.width_index(lines, reference)
    header = linewidth.width_index_header(fits.Header(), index, "LCB LR-R ThAr")
    assert header["FWREF"] == "LCB LR-R ThAr"
    assert header["FWINDEX"] == pytest.approx(1.1)
    assert header["FWINDCOR"] == pytest.approx(1.1)
    # no lines in the centre
    assert "FWINDCEN" not in header
