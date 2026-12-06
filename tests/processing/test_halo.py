import functools
import logging
from types import SimpleNamespace

import astropy.io.fits as fits
import numpy
import pytest
from numpy.polynomial.polynomial import polyval

from megaradrp.processing.halo import (
    RING,
    apply_halo_correction,
    convolve_halo,
    correct_halo,
    halo_kernel,
    measure_halo,
    measure_halo_profile,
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


def _lines_wings(n=4096, positions=(600, 1300, 2000, 2700, 3400), peak=5000.0, wings=2e-4):
    # lines with normal wings: a Lorentzian component that gives `wings` of
    # the peak at 15-60 px
    x = numpy.arange(n)
    s = _lines_1d(n, positions, peak)
    for p in positions:
        lor = 1.0 / (1.0 + ((x - p) / 20.0) ** 2)
        s += peak * wings * lor / 0.28
    return s


@pytest.mark.parametrize("amplitude", [0.05, 0.1, 0.18, 0.3])
def test_measure_halo_recovers_amplitude(amplitude):
    spec = _lines_1d()
    wl = numpy.linspace(8650.0, 7170.0, spec.size)  # decreasing, as in the raw images
    obs = _add_halo(spec, amplitude, wl)
    measured, nlines = measure_halo(obs, wl, wings=0.0)
    assert nlines == 5
    assert measured == pytest.approx(amplitude, abs=0.003)


def test_measure_halo_one_iteration_overestimates():
    # the halo of the observed spectrum is that of a spectrum with the peaks
    # lowered by 1 - A: without iterations the amplitude is too high
    spec = _lines_1d()
    wl = numpy.linspace(8650.0, 7170.0, spec.size)
    obs = _add_halo(spec, 0.2, wl)
    first, _ = measure_halo(obs, wl, wings=0.0, niter=0)
    measured, _ = measure_halo(obs, wl, wings=0.0)
    assert first > 0.21
    assert measured == pytest.approx(0.2, abs=0.003)


@pytest.mark.parametrize("amplitude", [0.0, 0.15])
def test_measure_halo_normal_wings(amplitude):
    spec = _lines_wings(wings=2e-4)
    wl = numpy.linspace(6100.0, 7300.0, spec.size)
    obs = _add_halo(spec, amplitude, wl)
    # the wings of the lines are not halo when their level is given
    wings = numpy.median([_wings_level(spec, x) for x in (600, 1300, 2000, 2700, 3400)])
    measured, _ = measure_halo(obs, wl, wings=wings)
    assert measured == pytest.approx(amplitude, abs=0.005)
    # and are taken as halo when not
    assert measure_halo(obs, wl, wings=0.0)[0] > amplitude + 0.003


def _wings_level(spec, x):
    from megaradrp.processing.halo import _excess

    excess, outer = _excess(spec, x)
    return excess / (spec[x] - outer)


def test_measure_halo_without_halo():
    spec = _lines_1d()
    wl = numpy.linspace(6100.0, 7300.0, spec.size)
    measured, nlines = measure_halo(spec, wl)
    assert nlines == 5
    assert measured == 0.0


def test_measure_halo_weak_neighbours():
    # neighbours below ISOLATION of the peak do not exclude a line, and their
    # halo is in the model
    spec = _lines_1d()
    x = numpy.arange(spec.size)
    for p in (600, 1300, 2000, 2700, 3400):
        spec += 500.0 * numpy.exp(-0.5 * ((x - p - 90) / 1.5) ** 2)
    wl = numpy.linspace(8650.0, 7170.0, spec.size)
    obs = _add_halo(spec, 0.12, wl)
    measured, nlines = measure_halo(obs, wl, wings=0.0)
    assert nlines == 5
    assert measured == pytest.approx(0.12, abs=0.005)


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


def test_correct_halo_amplitude_per_row():
    ny, nx = 400, 1100
    img = numpy.zeros((ny, nx))
    yy, xx = numpy.mgrid[0:ny, 0:nx]
    for y0, x0 in ((60, 300), (200, 750), (340, 600)):
        img += 1e4 * numpy.exp(-0.5 * (((yy - y0) / 2.0) ** 2 + ((xx - x0) / 1.5) ** 2))
    wl = numpy.linspace(6800.0, 6400.0, nx)
    amp = numpy.linspace(0.18, 0.06, ny)
    # the halo of each point depends on its row
    obs = (1 - amp[:, numpy.newaxis]) * img + convolve_halo(amp[:, numpy.newaxis] * img, wl)
    halo = numpy.abs(obs - img).max()
    corr = correct_halo(obs, amp, wl)
    assert numpy.abs(corr - img).max() < 0.05 * halo
    assert corr.sum() == pytest.approx(img.sum(), rel=0.01)
    # a constant amplitude leaves much more
    assert numpy.abs(correct_halo(obs, amp.mean(), wl) - img).max() > 0.2 * halo


def _curved_rss(amps, nfib=200, ncols=4096):
    """RSS of an arc with curved lines and a halo amplitude amps(fiber).

    The solution of each fiber is shifted by up to 6 A, so that the lines move
    by up to 20 columns between the middle and the ends of the slit.
    """
    rss, contents = _curved_rss_data(amps, nfib, ncols)
    return rss.copy(), SimpleNamespace(halo={}, contents=contents, tags={"vph": "LR-R"})


@functools.lru_cache
def _curved_rss_data(amps, nfib, ncols):
    pix = numpy.arange(ncols) + 1.0
    lines = 6100.0 + 0.3 * numpy.array([600, 1300, 2000, 2700, 3400])
    contents, rss = [], numpy.zeros((nfib, ncols))
    for f in range(1, nfib + 1):
        coeff = [6100.0 + 6.0 * ((f - nfib / 2) / (nfib / 2)) ** 2, 0.3]
        wl = polyval(pix, coeff)
        spec = numpy.full(ncols, 10.0)
        for lam in lines:
            spec += 5000.0 * numpy.exp(-0.5 * ((wl - lam) / 0.45) ** 2)
        # the scale of the kernel changes by 0.1 %: that of the middle fiber
        rss[f - 1] = _add_halo(spec, amps(f), polyval(pix, [6100.0, 0.3]))
        contents.append(SimpleNamespace(fibid=f, valid=True, solution=SimpleNamespace(coeff=coeff)))
    return rss, contents


def _amps(fiber):
    return 0.15 - 0.0004 * fiber


def test_measure_halo_profile():
    rss, wlcalib = _curved_rss(_amps)
    fiber_rows = {f: 10.0 * f for f in range(1, 201)}
    rows, profile = measure_halo_profile(rss, wlcalib, fiber_rows, wings=0.0)
    assert len(rows) == 4
    assert rows == sorted(rows)
    for row, amp in zip(rows, profile):
        assert amp == pytest.approx(_amps(row / 10.0), abs=0.005)
    # less than 3 bands
    few = {f: 10.0 * f for f in range(1, 80)}
    assert measure_halo_profile(rss, wlcalib, few, wings=0.0) == ([], [])


def _fake_wlcalib(halo, ncols=4096, vph="LR-R"):
    # lambda = 6100 + 0.3 * x, x the 1-based column of the (flipped) RSS
    sol = SimpleNamespace(coeff=[6100.0, 0.3])
    contents = [SimpleNamespace(fibid=i, valid=True, solution=sol) for i in range(1, 11)]
    return SimpleNamespace(halo=halo, contents=contents, tags={"vph": vph})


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


def test_apply_halo_correction_profile(caplog):
    data = numpy.zeros((300, 600), dtype="float32")
    data[[50, 250], 300] = 1e4
    halo = {"amplitude": 0.1, "nlines": 4, "rows": [0.0, 299.0], "profile": [0.15, 0.05]}
    img = fits.HDUList([fits.PrimaryHDU(data.copy())])
    with caplog.at_level(logging.INFO):
        assert apply_halo_correction(img, _fake_wlcalib(halo)) == 0.1
    assert "0.0500-0.1500 along the slit" in caplog.text
    assert img[0].header["HALOAMP"] == 0.1
    # the halo removed around each point (the point itself gets its flux back)
    # follows the amplitude of its row
    removed = data - img[0].data
    removed[[50, 250], 300] = 0.0
    low = removed[0:110, 230:370].sum()
    high = removed[190:300, 230:370].sum()
    assert low > 2 * high > 0


def test_apply_halo_correction_vph_not_measured(caplog):
    img = fits.HDUList([fits.PrimaryHDU(numpy.ones((300, 600), dtype="float32"))])
    with caplog.at_level(logging.INFO):
        assert apply_halo_correction(img, _fake_wlcalib({}, vph="LR-V")) is None
    assert "not measured for LR-V" in caplog.text
    assert not [r for r in caplog.records if r.levelno >= logging.WARNING]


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
    # the profile along the slit, with the rows of the apertures
    rss, wlcalib = _curved_rss(_amps)
    apertures = SimpleNamespace(
        contents=[
            SimpleNamespace(fibid=f, valid=True, aper_center=lambda f=f: (lambda x: 10.0 * f)) for f in range(1, 201)
        ]
    )
    ArcCalibrationRecipe().store_halo(rss, wlcalib, apertures)
    assert len(wlcalib.halo["rows"]) == 4
    assert wlcalib.halo["profile"][0] == pytest.approx(_amps(wlcalib.halo["rows"][0] / 10.0), abs=0.005)
    # not measured in the blue VPHs
    wlcalib = _fake_wlcalib({}, vph="LR-B")
    ArcCalibrationRecipe().store_halo(rss, wlcalib)
    assert wlcalib.halo == {}
