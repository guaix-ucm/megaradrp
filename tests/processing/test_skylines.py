import logging

from astropy.io import fits
import numpy
from numpy.polynomial import Polynomial
import pytest

from megaradrp.processing.skylines import (
    SkyLinesCheck,
    expected_positions,
    measure_sky_offset,
    report_sky_offset,
    sky_lines,
)
from megaradrp.processing.wavecalibration import shift_wavelengths
from megaradrp.products.wavecalibration import FiberSolutionArcCalibration, WavelengthCalibration
from megaradrp.testing.create_wavecalib import create_solution, orig

NFIBERS = 623
NPIX = 4096
CRVAL = 5140.0
CDELT = 0.27
COEFF = [CRVAL - CDELT, CDELT]


def make_wavecalib(nfibers=NFIBERS):
    """Linear solution, the same in all the fibers: the 0-based pixel 0 is at CRVAL"""
    wlcalib = WavelengthCalibration("MEGARA")
    for fibid in range(1, nfibers + 1):
        wlcalib.contents.append(FiberSolutionArcCalibration(fibid, create_solution(dict(orig, coeff=COEFF))))
    return wlcalib


def make_spectra(offset=0.0, tilt=0.0, flux=200.0, noise=5.0):
    """Spectra with the sky lines of LR-V, at offset + tilt * u of the solution"""
    rng = numpy.random.default_rng(1)
    wavelengths, fwhm = sky_lines("LR-V")
    u = numpy.linspace(-1, 1, NFIBERS)[:, None]
    x = numpy.arange(NPIX)
    data = 50.0 + rng.normal(0, noise, (NFIBERS, NPIX))
    for wavelength in wavelengths:
        centre = (wavelength - CRVAL) / CDELT + offset + tilt * u
        data += flux * numpy.exp(-0.5 * ((x - centre) / (fwhm / 2.3548)) ** 2)
    return data


def make_rss(data, vph="LR-V"):
    return fits.HDUList([fits.PrimaryHDU(data.astype("float32"), header=fits.Header({"VPH": vph}))])


@pytest.fixture(scope="module")
def wlcalib():
    return make_wavecalib()


@pytest.mark.parametrize("vph", ["LR-V", "LR-R", "LR-I", "LR-Z", "MR-V", "MR-R", "MR-RI", "HR-R", "HR-I"])
def test_sky_lines(vph):
    wavelengths, fwhm = sky_lines(vph)
    assert len(wavelengths) >= 5
    assert numpy.all(numpy.diff(wavelengths) > 0)
    assert 3 < fwhm < 4


def test_expected_positions():
    """Linear solution with global offset; the fibers without a valid solution are NaN"""
    wlcalib = make_wavecalib(4)
    wlcalib.contents[1].add_flag("high_residual")
    del wlcalib.contents[2]
    wlcalib.global_offset = Polynomial([CDELT])
    wavelengths = [CRVAL + 10 * CDELT, CRVAL - 100.0]
    positions = expected_positions(wlcalib, wavelengths, nfibers=5, npix=100)
    # the global offset is subtracted from the wavelength
    assert positions[[0, 3], 0] == pytest.approx([11, 11])
    assert numpy.isnan(positions[[1, 2, 4]]).all()
    assert numpy.isnan(positions[:, 1]).all()


@pytest.mark.parametrize("offset, tilt", [(0.0, 0.0), (0.4, 0.3), (-7.3, -0.5), (12.0, 0.0)])
def test_measure(wlcalib, offset, tilt):
    result = measure_sky_offset(make_spectra(offset, tilt), wlcalib, *sky_lines("LR-V"))
    assert result["offset"] == pytest.approx(offset, abs=0.02)
    assert result["tilt"] == pytest.approx(tilt, abs=0.03)
    assert result["error"] < 0.02
    assert result["nlines"] == 6


@pytest.mark.parametrize("offset, tilt", [(0.4, 0.3), (-7.3, -0.5)])
def test_wavelength_offset(wlcalib, offset, tilt):
    """The sky lines agree with the calibration after the correction"""
    data = make_spectra(offset, tilt)
    coeffs = measure_sky_offset(data, wlcalib, *sky_lines("LR-V"))["wavelength_offset"]
    values = Polynomial(coeffs)(numpy.array([1, (NFIBERS + 1) / 2, NFIBERS]))
    assert values == pytest.approx(CDELT * (offset + tilt * numpy.array([-1, 0, 1])), abs=0.01)
    corrected = shift_wavelengths(wlcalib, coeffs)
    assert corrected is not wlcalib
    assert corrected.uuid == wlcalib.uuid
    assert wlcalib.global_offset.coef.tolist() == [0.0]
    result = measure_sky_offset(data, corrected, *sky_lines("LR-V"))
    assert result["offset"] == pytest.approx(0, abs=0.01)
    assert result["tilt"] == pytest.approx(0, abs=0.01)


def test_shift_wavelengths_zero(wlcalib):
    assert shift_wavelengths(wlcalib, [0.0]) is wlcalib


def test_measure_line_of_the_object(wlcalib):
    """A bright line of an object, near a sky line, and the pixels not finite do not change the result"""
    data = make_spectra(0.2)
    x = (sky_lines("LR-V")[0][0] - CRVAL) / CDELT
    data[200:350] += 5000 * numpy.exp(-0.5 * ((numpy.arange(NPIX) - x - 3) / 1.4) ** 2)
    data[10:13] = numpy.nan
    data[:, 100] = numpy.nan
    result = measure_sky_offset(data, wlcalib, *sky_lines("LR-V"))
    assert result["offset"] == pytest.approx(0.2, abs=0.03)
    assert result["tilt"] == pytest.approx(0, abs=0.04)


def test_measure_without_lines(wlcalib):
    assert measure_sky_offset(make_spectra(flux=0.0), wlcalib, *sky_lines("LR-V")) is None
    assert measure_sky_offset(numpy.zeros((NFIBERS, NPIX)), wlcalib, *sky_lines("LR-V")) is None


def test_measure_out_of_range(wlcalib):
    assert measure_sky_offset(make_spectra(17.0), wlcalib, *sky_lines("LR-V")) is None


def test_node(wlcalib, caplog):
    """The spectra are not changed, the result is in the header and in the log"""
    rss = make_rss(make_spectra(0.8, 0.2))
    before = rss[0].data.copy()
    with caplog.at_level(logging.INFO):
        assert SkyLinesCheck(wlcalib)(rss) is rss
    assert numpy.array_equal(rss[0].data, before)
    header = rss[0].header
    assert header["WLSKYN"] == 6
    assert header["WLSKYOFF"] == pytest.approx(0.8, abs=0.02)
    assert header["WLSKYERR"] < 0.02
    assert header["WLSKYTLT"] == pytest.approx(0.2, abs=0.03)
    assert header["WLSKYCOR"] is False
    (record,) = caplog.records
    assert record.levelno == logging.WARNING
    assert "+0.80 +/- 0.00 pixels" in record.getMessage()
    # a pixel is 0.27 Angstrom, at 5693 Angstrom
    velocity = record.args[2]
    assert velocity == pytest.approx(0.8 * 14.22, abs=0.3)


def test_node_corrected(wlcalib, caplog):
    """A large offset that will be corrected is not a warning"""
    rss = make_rss(make_spectra(0.8, 0.2))
    check = SkyLinesCheck(wlcalib, corrected=True)
    with caplog.at_level(logging.INFO):
        check(rss)
    assert rss[0].header["WLSKYCOR"] is True
    assert rss[0].header["WLSKYOFF"] == pytest.approx(check.result["offset"], abs=1e-3)
    (record,) = caplog.records
    assert record.levelno == logging.INFO
    assert "not corrected" not in record.getMessage()


def test_node_faint_lines(wlcalib, caplog):
    rss = make_rss(make_spectra(flux=0.0))
    with caplog.at_level(logging.INFO):
        check = SkyLinesCheck(wlcalib)
        check(rss)
    assert check.result is None
    assert rss[0].header["WLSKYN"] == 0
    assert "WLSKYOFF" not in rss[0].header
    assert [record.levelno for record in caplog.records] == [logging.INFO]


def test_node_vph_without_lines(wlcalib, caplog):
    rss = make_rss(numpy.zeros((NFIBERS, 10)), vph="LR-B")
    with caplog.at_level(logging.INFO):
        SkyLinesCheck(wlcalib)(rss)
    assert "WLSKYN" not in rss[0].header
    assert "LR-B does not have sky lines" in caplog.text


@pytest.mark.parametrize(
    "offset, tilt, levels",
    [
        (0.3, 0.2, [logging.INFO]),
        (-0.6, 0.2, [logging.WARNING]),
        (0.3, -0.9, [logging.INFO, logging.WARNING]),
    ],
)
def test_report(caplog, offset, tilt, levels):
    with caplog.at_level(logging.INFO):
        report_sky_offset({"offset": offset, "error": 0.01, "tilt": tilt, "nlines": 5}, velocity=14.0)
    assert [record.levelno for record in caplog.records] == levels
