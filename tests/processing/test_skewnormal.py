"""The skew-normal profile model (skewnormal)"""

import numpy as np
import pytest
from numina.modeling.gaussbox import GaussBox
from scipy.stats import skewnorm

from megaradrp.processing.modeldesc import config
from megaradrp.processing.modeldesc.skewnormal import SkewNormalBox, SkewNormalModelDescription, skewnormal_mode
from megaradrp.processing.modelmap import aper_extract, calc1d_model, calc_matrix_cols
from megaradrp.products.modelmap import GeometricModel, ModelMap

X = np.arange(-40.0, 41.0)


@pytest.mark.parametrize("alpha", [-6.0, -1.0, 0.0, 2.0, 8.0])
def test_unit_flux(alpha):
    prof = SkewNormalBox.evaluate(X, 1.0, 0.3, 1.5, alpha, 0.5)
    assert prof.sum() == pytest.approx(1.0, abs=1e-9)
    assert np.all(prof >= -1e-12)


def test_gaussian_at_zero_shape():
    ref = GaussBox.evaluate(X, 2.0, 0.3, 1.2, 0.5)
    assert np.allclose(SkewNormalBox.evaluate(X, 2.0, 0.3, 1.2, 0.0, 0.5), ref)


def test_mirror():
    plus = SkewNormalBox.evaluate(X, 1.0, 0.0, 1.5, 4.0, 0.5)
    minus = SkewNormalBox.evaluate(X, 1.0, 0.0, 1.5, -4.0, 0.5)
    assert np.allclose(plus, minus[::-1])
    assert plus[X == 3].item() > 5 * plus[X == -3].item()


@pytest.mark.parametrize("alpha", [-5.0, -1.5, 0.7, 3.0])
def test_mean_is_the_mode(alpha):
    """`mean` is the maximum of the density (to the accuracy of the approximation of the mode)"""
    x = np.linspace(-5, 5, 100001)
    xi = -skewnormal_mode(alpha)
    dens = skewnorm.pdf(x, alpha, loc=xi, scale=1.0)
    assert x[np.argmax(dens)] == pytest.approx(0.0, abs=5e-3)


def test_against_scipy():
    alpha, scale, mode = 3.0, 1.4, 0.2
    xi = mode - scale * skewnormal_mode(alpha)
    ref = skewnorm.cdf(X + 0.5, alpha, loc=xi, scale=scale) - skewnorm.cdf(X - 0.5, alpha, loc=xi, scale=scale)
    assert np.allclose(SkewNormalBox.evaluate(X, 1.0, mode, scale, alpha, 0.5), ref, atol=1e-10)


def test_registered():
    assert config["skewnormal"].endswith("SkewNormalModelDescription")
    desc = SkewNormalModelDescription()
    assert desc.width_param == "stddev"
    assert set(desc.smooth_params) == {"stddev", "alpha"}
    values = desc.init_values(np.ones(200), [50.0, 56.0])
    assert sorted(values) == sorted(SkewNormalBox.param_names)


def _column(nfib, flux, alpha, stddev=1.5, pitch=5.8, first=1000.0):
    centers = first + pitch * np.arange(nfib)
    xl = np.arange(4112, dtype=float)
    column = np.zeros_like(xl)
    for c, f in zip(centers, flux):
        sl = slice(int(c) - 30, int(c) + 30)
        column[sl] += SkewNormalBox.evaluate(xl[sl], f, c, stddev, alpha, 0.5)
    return centers, column


def test_fit_recovers_the_shape():
    rng = np.random.default_rng(1)
    nfib = 40
    flux = rng.uniform(800, 1200, nfib)
    centers, column = _column(nfib, flux, -3.0)
    desc = SkewNormalModelDescription(sigma=1.2)
    valid = list(range(1, nfib + 1))
    np.random.seed(2)
    res = calc1d_model(desc, column, centers, valid, 0, nloop=3, width_limits=(0.8, 3.5), smooth_widths=2)
    inner = valid[5:-5]
    alpha = np.median([res[f]["alpha"] for f in inner])
    stddev = np.median([res[f]["stddev"] for f in inner])
    assert alpha == pytest.approx(-3.0, abs=1.0)
    assert stddev == pytest.approx(1.5, abs=0.2)


def test_extraction():
    rng = np.random.default_rng(3)
    nfib, ncols = 40, 4
    flux = rng.uniform(200, 2000, nfib)
    centers, column = _column(nfib, flux, 4.0)
    img = np.repeat(column[:, np.newaxis], ncols, axis=1)
    mm = ModelMap()
    mm.total_fibers = nfib
    mm.ref_column = ncols // 2
    params = {"mean": centers, "stddev": np.full(nfib, 1.5), "alpha": np.full(nfib, 4.0)}
    for fibid in range(1, nfib + 1):
        fun = {k: (lambda x, v=v[fibid - 1]: np.full(np.shape(x), v, dtype=float)) for k, v in params.items()}
        mm.contents.append(GeometricModel(fibid, 1, 1, ncols, {"model_name": "skewnormal", "params": fun}))
    rss = aper_extract(mm, calc_matrix_cols(mm, img.shape), img)
    assert np.allclose(rss[:, 1], flux, rtol=1e-3)


@pytest.mark.parametrize(
    "params", [[1000.0, 0.3, 1.2, 0.0, 0.5], [1000.0, -0.2, 1.4, 3.5, 0.5], [500.0, 0.1, 1.1, -6.0, 0.5]]
)
def test_derivatives(params):
    analytic = SkewNormalBox.fit_deriv(np.arange(-30.0, 31.0), *params)
    for k, p in enumerate(params):
        step = 1e-6 * max(abs(p), 1.0)
        hi, lo = list(params), list(params)
        hi[k] += step
        lo[k] -= step
        numeric = (
            SkewNormalBox.evaluate(np.arange(-30.0, 31.0), *hi) - SkewNormalBox.evaluate(np.arange(-30.0, 31.0), *lo)
        ) / (2 * step)
        assert np.allclose(analytic[k], numeric, atol=1e-5 * params[0]), SkewNormalBox.param_names[k]
