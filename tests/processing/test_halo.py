import logging
from types import SimpleNamespace

import astropy.io.fits as fits
import numpy
import pytest

from megaradrp.processing.halo import (
    RING,
    apply_halo_correction,
    convolve_halo,
    correct_halo,
    halo_kernel,
    measure_halo,
    wavelengths_of_columns,
)
from megaradrp.products.wavecalibration import WavelengthCalibration


def test_kernel_normalised_and_scaled():
    for wl in (6000.0, 8500.0):
        k = halo_kernel(wl)
        assert k.sum() == pytest.approx(1.0)
        c = k.shape[0] // 2
        ray = k[c, c:]
        # the ring dominates along a ray: maximum at the ring radius
        assert numpy.argmax(ray) == pytest.approx(RING[0][1] * wl / 1000.0, abs=2)


def _lines_1d(n=4096, positions=(600, 1300, 2000, 2700, 3400), peak=5000.0, sigma=1.5):
    x = numpy.arange(n)
    s = numpy.full(n, 10.0)
    for p in positions:
        s += peak * numpy.exp(-0.5 * ((x - p) / sigma) ** 2)
    return s


def _add_halo(data, amplitude, wl):
    return (1 - amplitude) * data + amplitude * convolve_halo(data, wl)


@pytest.mark.parametrize("amplitude", [0.05, 0.1, 0.18])
def test_measure_halo_recovers_amplitude(amplitude):
    spec = _lines_1d()
    wl = numpy.linspace(8650.0, 7170.0, spec.size)  # decreasing, as in the raw images
    obs = _add_halo(spec, amplitude, wl)
    measured, nlines = measure_halo(obs, wl)
    assert nlines == 5
    assert measured == pytest.approx(amplitude, abs=0.01)


def test_measure_halo_without_halo():
    spec = _lines_1d()
    wl = numpy.linspace(6100.0, 7300.0, spec.size)
    measured, nlines = measure_halo(spec, wl)
    assert nlines == 5
    assert measured < 0.01


def test_measure_halo_without_lines():
    spec = numpy.full(4096, 100.0)
    measured, nlines = measure_halo(spec, numpy.linspace(6100.0, 7300.0, 4096))
    assert measured is None
    assert nlines == 0


def test_correct_halo_2d():
    ny, nx = 400, 1100
    img = numpy.zeros((ny, nx))
    yy, xx = numpy.mgrid[0:ny, 0:nx]
    for y0, x0 in ((200, 300), (120, 750), (300, 600)):
        img += 1e4 * numpy.exp(-0.5 * (((yy - y0) / 2.0) ** 2 + ((xx - x0) / 1.5) ** 2))
    wl = numpy.linspace(6800.0, 6400.0, nx)
    amplitude = 0.12
    obs = _add_halo(img, amplitude, wl)
    halo = obs - (1 - amplitude) * img
    corr = correct_halo(obs, amplitude, wl)
    # the halo is removed to a few per cent of its level
    ring = numpy.abs(numpy.hypot(yy - 200, xx - 300) - 47) < 5
    assert numpy.abs(corr - img)[ring].max() < 0.05 * halo[ring].max()
    # and the flux is conserved
    assert corr.sum() == pytest.approx(img.sum(), rel=0.01)


def _fake_wlcalib(halo, ncols=4096):
    # lambda = 6100 + 0.3 * x, x the 1-based column of the (flipped) RSS
    sol = SimpleNamespace(coeff=[6100.0, 0.3])
    contents = [SimpleNamespace(fibid=i, valid=True, solution=sol) for i in range(1, 11)]
    return SimpleNamespace(halo=halo, contents=contents)


def test_wavelengths_of_columns_flipped():
    wlcalib = _fake_wlcalib({})
    wl = wavelengths_of_columns(wlcalib, 100)
    assert wl[0] == pytest.approx(6100.0 + 0.3 * 100)
    assert wl[-1] == pytest.approx(6100.0 + 0.3 * 1)
    wl = wavelengths_of_columns(wlcalib, 100, flipped=False)
    assert wl[0] == pytest.approx(6100.3)


def test_apply_halo_correction(caplog):
    img = fits.HDUList([fits.PrimaryHDU(numpy.ones((300, 600), dtype="float32"))])
    with caplog.at_level(logging.WARNING):
        assert apply_halo_correction(img, _fake_wlcalib({})) is None
    assert "has no halo amplitude" in caplog.text
    assert apply_halo_correction(img, _fake_wlcalib({"amplitude": 0.001, "nlines": 4})) is None
    assert "HALOAMP" not in img[0].header
    assert apply_halo_correction(img, _fake_wlcalib({"amplitude": 0.1, "nlines": 4})) == 0.1
    assert img[0].header["HALOAMP"] == 0.1
    assert img[0].data.dtype == numpy.float32


def test_wavelength_calibration_halo_state():
    wlcalib = WavelengthCalibration(instrument="MEGARA")
    assert wlcalib.halo == {}
    assert "halo" not in wlcalib.__getstate__()
    wlcalib.halo = {"amplitude": 0.12, "nlines": 6}
    state = wlcalib.__getstate__()
    assert state["halo"] == {"amplitude": 0.12, "nlines": 6}
    new = WavelengthCalibration.__new__(WavelengthCalibration)
    new.__setstate__(state)
    assert new.halo == {"amplitude": 0.12, "nlines": 6}
    del state["halo"]
    new.__setstate__(state)
    assert new.halo == {}


def test_arc_recipe_stores_halo():
    from megaradrp.recipes.calibration.arc import ArcCalibrationRecipe

    # columns of the RSS (already flipped): lambda = 6100 + 0.3 * (x + 1)
    wl = 6100.0 + 0.3 * (numpy.arange(4096) + 1)
    spec = _add_halo(_lines_1d(), 0.1, wl)
    rss = numpy.tile(spec, (100, 1))
    rss[50] = 0.0  # a dead fiber in the band
    wlcalib = _fake_wlcalib({})
    ArcCalibrationRecipe().store_halo(rss, wlcalib)
    assert wlcalib.halo["nlines"] == 5
    assert wlcalib.halo["amplitude"] == pytest.approx(0.1, abs=0.01)
