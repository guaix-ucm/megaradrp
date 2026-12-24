#
# Copyright 2015-2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Tests for the arc mode recipe module."""

import pathlib

from astropy.io import fits
import matplotlib.pyplot as plt
import numpy
import numpy.polynomial.polynomial as nppol
import pytest
from astropy.table import Table
from numina.array.wavecalib.solutionarc import CrLinear, SolutionArcCalibration
from numina.core import DataFrame
from numina.user.cli import main
from numina.util.node import Node

import megaradrp.recipes.calibration.arc as arcmod
from megaradrp.loader import load_drp
from megaradrp.processing import linewidth
from megaradrp.products.tracemap import GeometricTrace, TraceMap
from megaradrp.products.wavecalibration import FiberSolutionArcCalibration, WavelengthCalibration
from megaradrp.recipes.calibration.arc import ArcCalibrationRecipe
from megaradrp.testing.common import make_obresult, raw_header

BASE_URL = "https://guaix.fis.ucm.es/~spr/megara_test/"


def run_recipe():

    main(["run", "obsrun.yaml", "-r", "control.yaml"])


@pytest.mark.remote_data
@pytest.mark.usefixtures("numinatpldir")
def test_mode_arc_calibration_set0(drpmocker):

    drpmocker.add_drp("MEGARA", load_drp)

    run_recipe()


# The wavelength calibration with a synthetic arc


DATA = pathlib.Path(__file__).parent / "data"


def wl_true(channel, fibid):
    """The wavelength of the channel (1-based pixel) of the fiber"""
    return 6030.0 + 0.002 * fibid + 0.31 * (channel - 1) - 2e-6 * (channel - 1) ** 2


# fibers with a trace, the others are missing
VALID = list(range(10, 130, 10))


def load_catalog(name):
    """Wavelength, flag and intensity of the lines"""
    return numpy.loadtxt(DATA / name, usecols=(0, 1, 2))


def arc_rss(catalog):
    """RSS of an arc with the lines of the catalog, with their intensities"""
    x = numpy.arange(4096)
    rss = numpy.zeros((623, 4096))
    for fibid in VALID:
        wl = wl_true(x + 1, fibid)
        for wavelength, _, intensity in catalog:
            center = numpy.interp(wavelength, wl, x)
            rss[fibid - 1] += intensity * numpy.exp(-0.5 * ((x - center) / 1.5) ** 2)
        rss[fibid - 1] += 5.0
    return rss


@pytest.fixture(scope="module")
def thne():
    """All the lines have flag 1"""
    catalog = load_catalog("LR-R_ThNe.lis")
    return catalog, arc_rss(catalog)


@pytest.fixture(scope="module")
def thar():
    """The lines with flag 0 are only used to refine the calibration"""
    catalog = load_catalog("LR-R_ThAr.lis")
    return catalog, arc_rss(catalog)


def make_tracemap(valid=VALID, slope=0.0):
    tracemap = TraceMap(instrument="MEGARA")
    tracemap.total_fibers = 623
    for fibid in range(1, 624):
        fitparms = [10.0 + 6.5 * fibid, slope] if fibid in valid else []
        tracemap.contents.append(GeometricTrace(fibid, 1, 1, 4096, fitparms=fitparms))
    return tracemap


@pytest.fixture
def recipe():
    return ArcCalibrationRecipe()


def wl_error(solution, fibid):
    channels = numpy.array([1.0, 2000.0, 4096.0])
    return numpy.abs(nppol.polyval(channels, solution.coeff) - wl_true(channels, fibid)).max()


def test_calibrate_wl(thne, recipe):
    """Without lines with flag 0, there is no refinement"""
    catalog, rss = thne
    # fiber 5 has a trace but no lines
    initial, refined = recipe.calibrate_wl(rss, catalog, [3], make_tracemap(VALID + [5]), [0])
    assert refined is None
    assert initial.error_fitting == [5]
    assert len(initial.missing_fibers) == 623 - len(VALID) - 1
    assert [sol.fibid for sol in initial.contents] == VALID
    for fibsol in initial.contents:
        assert wl_error(fibsol.solution, fibsol.fibid) < 1e-3
        # the position of the line in the trace, and its FWHM
        for feature in fibsol.solution.features:
            assert feature.ypos == 10.0 + 6.5 * fibsol.fibid
            assert feature.fwhm > 0


def test_calibrate_wl_fwhm(thne, recipe):
    """The FWHM of the lines is measured in their pixel of the RSS (#367)"""
    catalog, rss = thne
    initial, _ = recipe.calibrate_wl(rss, catalog, [3], make_tracemap([10]), [0])
    features = [feature for feature in initial.contents[0].solution.features if 100 < feature.xpos < 4000]
    # the FWHM is measured around the pixel of the peak, it is overestimated up to 0.2
    # pixels when the line is in the border of a pixel
    assert numpy.median([feature.fwhm for feature in features]) == pytest.approx(1.5 * 2.3548, abs=0.15)


def test_calibrate_wl_ypos(thne, recipe):
    """The y of the lines is that of the trace in their column of the detector, the RSS is flipped (#367)"""
    catalog, rss = thne
    initial, _ = recipe.calibrate_wl(rss, catalog, [3], make_tracemap([10], slope=0.001), [0])
    for feature in initial.contents[0].solution.features:
        column = 4096 - feature.xpos
        assert feature.ypos == pytest.approx(10.0 + 6.5 * 10 + 0.001 * column)


def test_calc_fwhm_of_line_border(recipe):
    """The FWHM of a line near the border of the spectrum is measured"""
    x = numpy.arange(4096)
    peak, fwhm = recipe.calc_fwhm_of_line(5.0 + 100 * numpy.exp(-0.5 * ((x - 3) / 1.5) ** 2), 3)
    assert peak == pytest.approx(105.0)
    assert fwhm == pytest.approx(1.5 * 2.3548, abs=0.15)


@pytest.mark.parametrize("npoints", [3, 4])
def test_calibrate_wl_refined_few_lines(thar, recipe, monkeypatch, npoints):
    """A refined solution fitted with no more lines than coefficients is an error (#367)"""
    catalog, rss = thar

    def refine_arccalibration(sp, poly_initial, **kwds):
        return poly_initial, {"npoints": npoints, "robust_std": 0.0}

    monkeypatch.setattr(arcmod, "refine_arccalibration", refine_arccalibration)
    _, refined = recipe.calibrate_wl(rss, catalog, [3, 3], make_tracemap(), [30])
    assert refined.contents == []
    assert refined.error_fitting == VALID


def test_calibrate_wl_refined_enough_lines(thar, recipe, monkeypatch):
    """A refined solution fitted with more lines than coefficients is accepted"""
    catalog, rss = thar

    def refine_arccalibration(sp, poly_initial, **kwds):
        return poly_initial, {"npoints": 5, "robust_std": 0.1}

    monkeypatch.setattr(arcmod, "refine_arccalibration", refine_arccalibration)
    _, refined = recipe.calibrate_wl(rss, catalog, [3, 3], make_tracemap(), [30])
    assert [fiber.fibid for fiber in refined.contents] == VALID
    assert refined.error_fitting == []
    assert all(fiber.solution.npoints_eff == 5 for fiber in refined.contents)


def test_calibrate_wl_old_format(thne, recipe):
    """The catalog of two columns has no flags, there is no refinement"""
    catalog, rss = thne
    initial, refined = recipe.calibrate_wl(rss, catalog[:, [0, 2]], [3], make_tracemap(), [0])
    assert refined is None
    assert all(wl_error(sol.solution, sol.fibid) < 1e-3 for sol in initial.contents)


def test_calibrate_wl_refined(thar, recipe):
    """The lines with flag 0 are used to refine the calibration"""
    catalog, rss = thar
    initial, refined = recipe.calibrate_wl(rss, catalog, [3, 3], make_tracemap(), [30])
    assert [sol.fibid for sol in initial.contents] == VALID
    assert [sol.fibid for sol in refined.contents] == VALID
    assert len(refined.missing_fibers) == 623 - len(VALID)
    assert refined.total_fibers == 623
    nflag1 = int(catalog[:, 1].sum())
    for fibsol in refined.contents:
        assert wl_error(fibsol.solution, fibsol.fibid) < 1e-3
        # more lines than those with flag 1
        assert fibsol.solution.npoints_eff > nflag1


def test_calibrate_wl_untraced_fibers(thar, recipe):
    """The fibers without an entry in the traces, as in a ModelMap, are missing (#402)"""
    catalog, rss = thar
    tracemap = make_tracemap()
    tracemap.contents = [trace for trace in tracemap.contents if trace.fibid in VALID]
    initial, refined = recipe.calibrate_wl(rss, catalog, [3, 3], tracemap, [30])
    for wlcalib in [initial, refined]:
        assert [sol.fibid for sol in wlcalib.contents] == VALID
        assert sorted(wlcalib.missing_fibers) == [fibid for fibid in range(1, 624) if fibid not in VALID]
        assert wlcalib.error_fitting == []


def test_add_untraced_fibers():
    """Only the fibers without an entry and not already missing are added"""
    tracemap = make_tracemap()
    tracemap.contents = [trace for trace in tracemap.contents if trace.fibid != 623]
    wlcalib = WavelengthCalibration(instrument="MEGARA")
    wlcalib.missing_fibers = [1]
    assert arcmod.add_untraced_fibers(tracemap, wlcalib) == 1
    assert wlcalib.missing_fibers == [1, 623]


@pytest.mark.parametrize(
    "ncols, poldeg, message",
    [
        (2, [3, 4, 5], "Unexpected list length"),
        (2, [4, 3], "Unexpected poldeg_initial"),
        (4, [3], "expected number of columns"),
    ],
)
def test_calibrate_wl_errors(thne, recipe, ncols, poldeg, message):
    catalog, rss = thne
    catalog = numpy.column_stack([catalog[:, 0]] + [catalog[:, 1]] * (ncols - 1))
    with pytest.raises(ValueError, match=message):
        recipe.calibrate_wl(rss, catalog, poldeg, make_tracemap(), [0])


def test_model_coeff_vs_fiber_degree():
    wlcalib = WavelengthCalibration(instrument="MEGARA")
    sol = SolutionArcCalibration([], [6000.0, 0.3], 0.0, CrLinear(0, 0, 0, 0, 0))
    wlcalib.contents.append(FiberSolutionArcCalibration(1, sol))
    with pytest.raises(ValueError, match="Unexpected number of polynomial coefficients"):
        ArcCalibrationRecipe().model_coeff_vs_fiber(wlcalib, 3)


def smooth_wlcalib(nfib=60, outlier=None):
    """Solutions with coefficients that vary smoothly with the fiber, and one outlier"""
    wlcalib = WavelengthCalibration(instrument="MEGARA")
    rng = numpy.random.default_rng(1)
    for fibid in range(1, nfib + 1):
        noise = rng.normal(0.0, 1.0, 4) * [0.01, 1e-6, 1e-9, 1e-12]
        coeff = list(numpy.array([6000.0 + 0.01 * fibid, 0.3 + 1e-5 * fibid, 1e-7, 0.0]) + noise)
        if fibid == outlier:
            coeff[0] += 5.0
        sol = SolutionArcCalibration([], coeff, 0.0, CrLinear(0, 0, 0, 0, 0))
        wlcalib.contents.append(FiberSolutionArcCalibration(fibid, sol))
    return wlcalib


def test_model_coeff_vs_fiber_rejected():
    """The fibers rejected by the model of the coefficients"""
    recipe = ArcCalibrationRecipe()
    polys, rejected = recipe.model_coeff_vs_fiber(smooth_wlcalib(outlier=17), 3, return_rejected=True)
    # the outlier; the rejection at 5 sigma of each coefficient can also take a few fibers with noise
    assert 17 in rejected
    assert len(rejected) <= 3
    assert len(polys) == 4
    # by default, only the polynomials
    assert len(recipe.model_coeff_vs_fiber(smooth_wlcalib(outlier=17), 3)) == 4


def test_plot_vs_fiber():
    """The marked fibers are highlighted, with their number in the legend"""
    fig = arcmod.plot_vs_fiber([1, 2, 3, 4], [1.0, 2.0, 9.0, 4.0], "value", marked=[3], label="interpolated")
    ax = fig.axes[0]
    assert ax.get_legend().get_texts()[0].get_text() == "interpolated (1)"
    assert list(ax.lines[-1].get_xdata()) == [3]
    # without marked fibers, no legend
    assert arcmod.plot_vs_fiber([1, 2], [1.0, 2.0], "value").axes[0].get_legend() is None


@pytest.mark.slow
def test_calibrate_wl_interpolated(thar, recipe, monkeypatch, tmp_path):
    """The fibers rejected by the model are flagged in the final calibration and marked in the plots"""
    catalog, rss = thar
    original = recipe.model_coeff_vs_fiber
    marked = VALID[2]

    def model(*args, **kwds):
        polys, _ = original(*args, **kwds)
        return polys, [marked]

    monkeypatch.setattr(recipe, "model_coeff_vs_fiber", model)
    monkeypatch.chdir(tmp_path)
    recipe.intermediate_results = True
    initial, refined = recipe.calibrate_wl(rss, catalog, [3, 3], make_tracemap(), [30])
    flags = {sol.fibid: sol.flags for sol in refined.contents}
    assert flags[marked] == ["interpolated"]
    assert all(flag == [] for fibid, flag in flags.items() if fibid != marked)
    # the solution is still valid
    assert marked not in refined.invalid_fibers()
    assert (tmp_path / "wavecal_iter1.pdf").exists()
    assert (tmp_path / "wavecal_iter2.pdf").exists()


class Extractor(Node):
    """The extraction returns the RSS of the arc, before the flip"""

    rss = None
    offset = None

    def __init__(self, tracemap, datamodel, offset):
        super().__init__()
        Extractor.offset = offset

    def run(self, img):
        return fits.HDUList([fits.PrimaryHDU(self.rss[:, ::-1].astype("float32"), header=img[0].header)])


@pytest.fixture
def run_arc(monkeypatch, thar):
    """Run the recipe, with the reduction and the extraction replaced"""

    def run(recipe, vph="LR-R", speclamp=None, rspeed="SLOW", **kwds):
        catalog, rss = thar
        reduced = fits.HDUList([fits.PrimaryHDU(numpy.zeros((10, 10)))])
        reduced[0].header["RSPEED"] = rspeed
        monkeypatch.setattr(recipe, "init_filters", lambda rinput, conf: None)
        monkeypatch.setattr(
            arcmod, "basic_processing_with_combination", lambda rinput, flow, method, method_kwargs: reduced
        )
        monkeypatch.setattr(Extractor, "rss", rss)
        monkeypatch.setattr(arcmod, "ApertureExtractor", Extractor)
        header = raw_header(vph=vph, insmode="LCB")
        obresult = make_obresult("MegaraArcCalibration", header=header)
        obresult.tags = {"vph": vph, "insmode": "LCB"}
        if speclamp is not None:
            obresult.tags["speclamp"] = speclamp
        raw = fits.PrimaryHDU(header=header)
        raw.header["UUID"] = "11111111-2222-3333-4444-555555555555"
        obresult.frames = [DataFrame(frame=fits.HDUList([raw]))]
        values = dict(
            # the bias is not used, the reduction is replaced
            master_bias=DataFrame(frame=fits.HDUList([fits.PrimaryHDU()])),
            master_apertures=make_tracemap(),
            lines_catalog=catalog,
            polynomial_degree=[3, 3],
            nlines=[30],
        )
        values.update(kwds)
        rinput = recipe.create_input(obresult=obresult, **values)
        return recipe.run(rinput)

    return run


def test_arc_run(run_arc, recipe):
    """The RSS is flipped, the calibration is the refined one with the metadata of the initial"""
    result = run_arc(recipe)
    wlcalib = result.master_wlcalib
    assert [sol.fibid for sol in wlcalib.contents] == VALID
    assert all(wl_error(sol.solution, sol.fibid) < 1e-3 for sol in wlcalib.contents)
    assert wlcalib.tags == {"vph": "LR-R", "insmode": "LCB"}
    assert wlcalib.meta_info["origin"]["insconf_uuid"] == raw_header()["INSCONF"]
    rss = result.reduced_rss.open()[0].data
    assert numpy.allclose(rss[VALID[0] - 1], Extractor.rss[VALID[0] - 1])


def test_arc_run_fwhm_image(run_arc, recipe):
    """fwhm_image has the FWHM of the lines in the pixels of the reduced image, the model and the lines"""
    result = run_arc(recipe)
    fwhm_image = result.fwhm_image.open()
    # the reduced image of run_arc is 10 x 10
    assert fwhm_image[0].data.shape == (10, 10)
    assert fwhm_image[0].header["FWMEDIAN"] == pytest.approx(1.5 * 2.3548, rel=0.02)
    lines = fwhm_image["LINES"].data
    # one of every three fibers
    assert set(lines["fiber"]) == set(VALID[::3])
    assert numpy.allclose(fwhm_image[0].data, 1.5 * 2.3548, rtol=0.03)


@pytest.mark.parametrize("rspeed, gains", [("SLOW", (1.76, 1.63)), ("FAST", (3.70, 3.43))])
def test_arc_run_saturation(run_arc, recipe, monkeypatch, rspeed, gains):
    """The saturated pixels depend on the gain of the readout mode, and are used in both measurements"""
    calls = []
    masks = []

    def saturated_pixels(image, gain1, gain2):
        calls.append((image.shape, gain1, gain2))
        masks.append(numpy.zeros(image.shape, dtype=bool))
        return masks[-1]

    used = []

    def spy(function):
        def measure(*args, saturated=None, **kwds):
            used.append(saturated)
            return function(*args, saturated=saturated, **kwds)

        return measure

    monkeypatch.setattr(arcmod, "saturated_pixels", saturated_pixels)
    monkeypatch.setattr(arcmod, "measure_line_widths", spy(arcmod.measure_line_widths))
    monkeypatch.setattr(arcmod, "measure_peak_centroid", spy(arcmod.measure_peak_centroid))
    run_arc(recipe, rspeed=rspeed)
    assert calls == [((10, 10), *gains)]
    assert len(used) == 2
    assert all(mask is masks[0] for mask in used)


def test_arc_run_line_width(run_arc, recipe):
    """The width of the lines relative to the reference, in master_wlcalib and in fwhm_image"""
    result = run_arc(recipe, speclamp="ThAr")
    line_width = result.master_wlcalib.line_width
    assert line_width["reference"] == "LCB LR-R ThAr"
    lines = result.fwhm_image.open()["LINES"].data
    reference = linewidth.width_reference("LCB", "LR-R", "ThAr")
    expected = numpy.median(lines["fwhm"] / linewidth.evaluate_width_model(reference, lines["column"], lines["fiber"]))
    assert line_width["total"] == pytest.approx(expected, abs=1e-4)
    assert line_width["nlines"] == len(lines)
    # the synthetic traces are in fibers 10 to 120, none in the centre
    assert line_width["centre"] is None
    header = result.fwhm_image.open()[0].header
    assert header["FWREF"] == "LCB LR-R ThAr"
    assert header["FWINDEX"] == line_width["total"]
    # the QC does not depend on the width
    state = result.master_wlcalib.__getstate__()
    assert state["line_width"] == line_width


def test_arc_run_line_width_without_lamp(run_arc, recipe):
    """Without the lamp in the tags there is no reference"""
    result = run_arc(recipe)
    assert result.master_wlcalib.line_width == {}
    assert "FWINDEX" not in result.fwhm_image.open()[0].header
    assert "line_width" not in result.master_wlcalib.__getstate__()


def width_lines(factor, centre=1.0):
    """Lines with the FWHM of the reference LCB LR-R ThAr times `factor`, and times `centre` in the centre"""
    reference = linewidth.width_reference("LCB", "LR-R", "ThAr")
    columns, fibers = numpy.meshgrid(numpy.arange(50, 4096, 200), numpy.arange(1, 624, 30))
    columns, fibers = columns.ravel().astype(float), fibers.ravel()
    fwhm = factor * linewidth.evaluate_width_model(reference, columns, fibers)
    mid = (columns > 4096 / 3) & (columns < 2 * 4096 / 3) & (fibers > 623 / 3) & (fibers < 2 * 623 / 3)
    fwhm[mid] *= centre
    return Table({"column": columns, "fiber": fibers, "fwhm": fwhm})


def lr_r_thar():
    wlcalib = WavelengthCalibration(instrument="MEGARA")
    wlcalib.tags = {"insmode": "LCB", "vph": "LR-R", "speclamp": "ThAr"}
    return wlcalib


@pytest.mark.parametrize(
    "factor, centre, message",
    [
        (1.0, 1.0, None),
        (1.1, 1.0, "wider than the reference LCB LR-R ThAr (total 1.100, centre 1.100, corners 1.100"),
        (1.0, 1.2, "wider than the reference LCB LR-R ThAr (centre 1.200, limit 1.07), check the focus"),
        (0.9, 1.0, "narrower than the reference LCB LR-R ThAr (0.900, limit 0.94), the reference may not apply"),
    ],
)
def test_store_line_width_warnings(recipe, caplog, factor, centre, message):
    """Warnings for lines wider (in any zone) or narrower than the reference"""
    wlcalib = lr_r_thar()
    header = fits.Header()
    with caplog.at_level("INFO"):
        recipe.store_line_width(width_lines(factor, centre), wlcalib, header)
    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]
    if message is None:
        assert warnings == []
    else:
        assert len(warnings) == 1 and message in warnings[0]
    assert wlcalib.line_width["total"] == pytest.approx(factor)
    assert header["FWINDEX"] == wlcalib.line_width["total"]


def test_store_line_width_no_reference(recipe, caplog):
    wlcalib = lr_r_thar()
    wlcalib.tags["speclamp"] = "HgAr"
    with caplog.at_level("INFO"):
        recipe.store_line_width(width_lines(1.2), wlcalib, fits.Header())
    assert wlcalib.line_width == {}
    assert "no reference of the width of the lines for LCB LR-R HgAr" in caplog.text
    assert "WARNING" not in [r.levelname for r in caplog.records]


def test_store_line_width_few_lines(recipe, caplog):
    wlcalib = lr_r_thar()
    lines = width_lines(1.2)[:5]
    with caplog.at_level("INFO"):
        recipe.store_line_width(lines, wlcalib, fits.Header())
    assert wlcalib.line_width == {}
    assert "too few lines (5) to compare their width" in caplog.text


def test_wlcalib_line_width_state():
    """line_width is stored, and empty in calibrations made before it"""
    wlcalib = lr_r_thar()
    wlcalib.line_width = {"reference": "LCB LR-R ThAr", "total": 1.02}
    state = wlcalib.__getstate__()
    new = WavelengthCalibration.__new__(WavelengthCalibration)
    new.__setstate__(state)
    assert new.line_width == wlcalib.line_width
    del state["line_width"]
    new.__setstate__(state)
    assert new.line_width == {}


def test_arc_run_extraction_offset(run_arc, recipe):
    """The offset given is used in the extraction"""
    run_arc(recipe, extraction_offset=[0.5, 1e-4])
    assert Extractor.offset == [0.5, 1e-4]


def test_arc_run_extraction_offset_auto(run_arc, recipe, monkeypatch):
    """With "auto", the offset measured in the images is used, and recorded in the HISTORY of the RSS"""
    calls = []

    def resolve(rinput, trace_repr, flow=None):
        calls.append((rinput.extraction_offset, trace_repr))
        return [1.25, 0.0], ["extraction_offset measured: 1.25"]

    monkeypatch.setattr(recipe, "resolve_extraction_offset", resolve)
    result = run_arc(recipe, extraction_offset="auto")
    assert calls[0][0] == "auto"
    assert len(calls[0][1].contents) == 623
    assert Extractor.offset == [1.25, 0.0]
    assert "extraction_offset measured: 1.25" in str(result.reduced_rss.open()[0].header["HISTORY"])


def test_arc_run_unknown_vph(run_arc, recipe):
    """Without refinement, the result is the initial calibration"""
    result = run_arc(recipe, vph="XX-X", polynomial_degree=[3])
    assert len(result.master_wlcalib.contents) == len(VALID)


@pytest.mark.slow
# the lines not identified have funcost=inf
@pytest.mark.filterwarnings("ignore:Converting funcost=inf:RuntimeWarning")
def test_arc_run_intermediate(run_arc, tmp_path, monkeypatch):
    """The plots of the calibration are saved"""
    monkeypatch.chdir(tmp_path)
    recipe = ArcCalibrationRecipe(intermediate_results=True)
    before = plt.get_fignums()
    run_arc(recipe, store_pdf_with_refined_fits=1)
    names = {path.name for path in tmp_path.iterdir()}
    expected = {"wavecal_iter1.pdf", "wavecal_iter2.pdf", "wavecal_refine_iter1.pdf", "initial_master_wlcalib.json"}
    assert expected <= names
    assert {path.name for path in (tmp_path / "refined_wavecal").iterdir()} == {f"{fibid:03d}.pdf" for fibid in VALID}
    # the figures are saved without pyplot
    assert plt.get_fignums() == before
