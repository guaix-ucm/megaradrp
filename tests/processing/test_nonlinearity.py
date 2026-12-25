import logging

import astropy.io.fits as fits
import numpy
import pytest

from megaradrp.processing.nonlinearity import FEW_PIXELS, LOSS_LIMIT, NONLINEARITY, fiber_loss, report_loss
from megaradrp.products.tracemap import GeometricTrace, TraceMap

DETCONF = {"gain": {"SLOW": [1.76, 1.63], "FAST": [3.70, 3.43]}}
GAINS = DETCONF["gain"]["SLOW"]
COEFFS = NONLINEARITY["SLOW"]
SHAPE = (60, 200)
# rows of the fibers 1 and 2, in the amplifiers 1 and 2; the fiber 3 is not valid
CENTERS = (15.0, 45.0)


def make_tracemap(offset=0.0):
    tracemap = TraceMap(instrument="MEGARA")
    tracemap.total_fibers = 4
    tracemap.ref_column = 100
    tracemap.global_offset = numpy.polynomial.Polynomial([offset])
    for fibid, fitparms in [(1, [CENTERS[0]]), (2, [CENTERS[1]]), (3, [])]:
        tracemap.contents.append(GeometricTrace(fibid, 1, 0, SHAPE[1] - 1, fitparms))
    return tracemap


def make_signal(*spectra, offset=0.0):
    """Image in ADU of the fibers with `spectra`, the peak of their profile in each column"""
    rows = numpy.arange(SHAPE[0])[:, numpy.newaxis]
    image = numpy.zeros(SHAPE)
    for center, spectrum in zip(CENTERS, spectra):
        image += numpy.exp(-0.5 * ((rows - center - offset) / 1.2) ** 2) * spectrum
    return image


def electrons(image):
    return image * numpy.repeat(GAINS, SHAPE[0] // 2)[:, numpy.newaxis]


def test_fiber_loss():
    """The loss of the flux of a detector whose response falls with the signal"""
    signal = make_signal(30000.0, numpy.linspace(5000, 30000, SHAPE[1]))
    coeff = numpy.repeat(COEFFS, SHAPE[0] // 2)[:, numpy.newaxis]
    observed = signal * (1 - coeff * signal)
    loss, peak, level, npix = fiber_loss(electrons(observed), *GAINS, COEFFS, make_tracemap())
    for idx, center in enumerate(CENTERS):
        rows = slice(int(center) - 3, int(center) + 4)
        expected = 1 - observed[rows].sum() / signal[rows].sum()
        assert loss[idx] == pytest.approx(expected, rel=0.03)
    # the same everywhere in the fiber 1, larger in the bright end in the fiber 2
    assert peak[0] == pytest.approx(loss[0], rel=1e-3)
    assert peak[1] > 1.2 * loss[1]
    assert level[:2] == pytest.approx([observed[15].max(), observed[45].max()])
    # all the columns of the fiber 1 are below 1 %, the fiber 2 is over it in the bright end:
    # 0.6e-6 S / sqrt(2) > 0.01, S > 23570
    assert npix[0] == 0
    assert npix[1] == pytest.approx(SHAPE[1] * (30000 - 23570) / 25000, abs=5)
    # without a valid trace, and without a trace
    assert loss[2:].tolist() == peak[2:].tolist() == npix[2:].tolist() == [0.0, 0.0]


def test_fiber_loss_offset():
    """The offset of the traces is applied"""
    image = electrons(make_signal(30000.0, 30000.0, offset=4.0))
    expected = fiber_loss(electrons(make_signal(30000.0, 30000.0)), *GAINS, COEFFS, make_tracemap())[0]
    assert fiber_loss(image, *GAINS, COEFFS, make_tracemap(4.0))[0] == pytest.approx(expected)


def test_fiber_loss_line():
    """A line with FWHM 3.6 over the continuum: diluted in the spectrum, not in the peak"""
    columns = numpy.arange(SHAPE[1])
    line = 40000.0 * numpy.exp(-0.5 * ((columns - 100) / 1.53) ** 2)
    zeros = numpy.zeros(SHAPE[1])
    alone = fiber_loss(electrons(make_signal(line, zeros)), *GAINS, COEFFS, make_tracemap())[0][0]
    # sum(S^2) / sum(S) is half of the peak in a gaussian in the two directions
    assert alone == pytest.approx(COEFFS[0] * 40000.0 / 2, rel=0.03)
    loss, peak, *_ = fiber_loss(electrons(make_signal(line + 1000.0, zeros)), *GAINS, COEFFS, make_tracemap())
    assert loss[0] < 0.6 * alone
    assert peak[0] == pytest.approx(alone, rel=0.1)


def test_fiber_loss_cosmic_rays():
    """The pixels of the cosmic rays in a faint spectrum are not its signal"""
    image = make_signal(200.0, 200.0)
    expected = fiber_loss(electrons(image), *GAINS, COEFFS, make_tracemap())[0]
    image[14:17, 50:52] = 60000.0
    image[45, 120] = 60000.0
    # a track along the fiber
    image[44:46, 20:80] = 60000.0
    result = fiber_loss(electrons(image), *GAINS, COEFFS, make_tracemap())[0]
    assert result == pytest.approx(expected, abs=0.005 * LOSS_LIMIT)


def test_fiber_loss_borders():
    """Traces near the border of the image, or out of it"""
    image = electrons(make_signal(30000.0, 30000.0))
    for offset in (-14.0, 14.0, -30.0):
        loss, *_ = fiber_loss(image, *GAINS, COEFFS, make_tracemap(offset))
        assert numpy.all(numpy.isfinite(loss))


def test_fiber_loss_negative():
    """Sky subtracted, or without signal"""
    for value in (0.0, -10.0):
        loss, peak, level, npix = fiber_loss(numpy.full(SHAPE, value), *GAINS, COEFFS, make_tracemap())
        assert not loss.any() and not peak.any() and not level.any() and not npix.any()


def make_image(*spectra, rspeed="SLOW"):
    header = fits.Header({"RSPEED": rspeed, "UUID": "410f6ea0-c3df-481c-9820-5cf9e0ed3d91"})
    return fits.HDUList([fits.PrimaryHDU(electrons(make_signal(*spectra)).astype("float32"), header=header)])


def test_report_loss_warning(caplog):
    """The amplifier 2 is less linear: with the same signal only its fiber is over the limit"""
    img = make_image(29000.0, 29000.0)
    before = img[0].data.copy()
    with caplog.at_level(logging.INFO):
        report_loss(img, DETCONF, make_tracemap())
    (record,) = caplog.records
    assert record.levelno == logging.WARNING
    text = record.getMessage()
    assert "1 fibers (2) lose more than 1 %" in text
    assert "1.2 % in the spectrum of fiber 2" in text
    assert "extrapolated above 25000 ADU" in text
    hdr = img[0].header
    assert hdr["NLLOSS"] == pytest.approx(100 * 0.6e-6 * 29000 / numpy.sqrt(2), rel=0.03)
    assert hdr["NLLOSS"] > 100 * LOSS_LIMIT
    assert hdr["NLPEAK"] == pytest.approx(hdr["NLLOSS"], rel=0.01)
    assert hdr["NLNFIB"] == 1
    assert hdr["NLNPIX"] == SHAPE[1]
    # not corrected
    assert numpy.array_equal(img[0].data, before)


def test_report_loss_few_pixels(caplog):
    """A cosmic ray with the size of an emission line, in a faint fiber"""
    columns = numpy.arange(SHAPE[1])
    impact = 60000.0 * numpy.exp(-0.5 * ((columns - 100) / 1.53) ** 2)
    img = make_image(10.0, 10.0 + impact)
    with caplog.at_level(logging.INFO):
        report_loss(img, DETCONF, make_tracemap())
    (record,) = caplog.records
    assert record.levelno == logging.INFO
    hdr = img[0].header
    assert hdr["NLNFIB"] == 1
    assert 0 < hdr["NLNPIX"] <= FEW_PIXELS
    assert f"in only {hdr['NLNPIX']} pixels, they can be cosmic rays" in record.getMessage()


def test_report_loss_info(caplog):
    img = make_image(10000.0, 5000.0)
    with caplog.at_level(logging.INFO):
        report_loss(img, DETCONF, make_tracemap())
    (record,) = caplog.records
    assert record.levelno == logging.INFO
    assert "0.28 % at most in the spectrum" in record.getMessage()
    assert img[0].header["NLNFIB"] == 0


def test_report_loss_fast(caplog):
    """The non-linearity is not known in the FAST mode"""
    img = make_image(30000.0, 30000.0, rspeed="FAST")
    with caplog.at_level(logging.INFO):
        report_loss(img, DETCONF, make_tracemap())
    (record,) = caplog.records
    assert record.levelno == logging.INFO
    assert "not known in the FAST mode" in record.getMessage()
    assert "NLLOSS" not in img[0].header
