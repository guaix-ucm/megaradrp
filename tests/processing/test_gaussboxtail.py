"""The profile model with a one-sided tail (gaussboxtail)"""

import numpy as np
import pytest
from numina.modeling.gaussbox import GaussBox

from megaradrp.processing.modeldesc import config
from megaradrp.processing.modeldesc.gaussboxtail import (
    GaussBoxTail,
    GaussBoxTailModelDescription,
    ramp_box,
)
from megaradrp.processing.modelmap import aper_extract, calc1d_model, calc_matrix_cols
from megaradrp.products.modelmap import GeometricModel, ModelMap

X = np.arange(-40.0, 41.0)


@pytest.mark.parametrize("tail_len", [-7.0, -2.5, 0.0, 0.5, 4.0, 9.0])
def test_unit_flux(tail_len):
    prof = GaussBoxTail.evaluate(X, 1.0, 0.3, 1.2, 0.4, tail_len, 0.5)
    assert prof.sum() == pytest.approx(1.0, abs=1e-9)
    assert np.all(prof >= -1e-12)


def test_reduces_to_gaussbox():
    ref = GaussBox.evaluate(X, 2.0, 0.3, 1.2, 0.5)
    # no tail fraction
    assert np.allclose(GaussBoxTail.evaluate(X, 2.0, 0.3, 1.2, 0.0, 5.0, 0.5), ref)
    # tail of zero length
    assert np.allclose(GaussBoxTail.evaluate(X, 2.0, 0.3, 1.2, 0.6, 0.0, 0.5), ref)
    # tiny length, continuous with zero
    assert np.allclose(GaussBoxTail.evaluate(X, 2.0, 0.3, 1.2, 0.6, 2e-3, 0.5), ref, atol=1e-3)


def test_mirror():
    """A tail towards -x is the mirror about the centre of one towards +x"""
    plus = GaussBoxTail.evaluate(X, 1.0, 0.0, 1.1, 0.3, 6.0, 0.5)
    minus = GaussBoxTail.evaluate(X, 1.0, 0.0, 1.1, 0.3, -6.0, 0.5)
    assert np.allclose(plus, minus[::-1])
    # the tail is on its side
    assert plus[X == 5].item() > 10 * plus[X == -5].item()


@pytest.mark.parametrize("mean,stddev,length", [(0.3, 1.2, 6.0), (-0.2, 1.0, -4.0)])
def test_ramp_against_numerical_convolution(mean, stddev, length):
    step = 0.001
    fine = np.arange(-30, 30, step)
    t = fine - mean
    ramp = np.where((np.sign(length) * t >= 0) & (np.abs(t) <= abs(length)), 1 - np.abs(t) / abs(length), 0.0)
    kern = np.arange(-8 * stddev, 8 * stddev + step / 2, step)
    gauss = np.exp(-0.5 * (kern / stddev) ** 2)
    dens = np.convolve(ramp, gauss, mode="same")
    dens /= dens.sum() * step
    # cumulative integral at the edges of the samples
    cdf = np.concatenate([[0.0], np.cumsum(dens) * step])
    edges = np.concatenate([fine - step / 2, [fine[-1] + step / 2]])
    x = np.arange(-10.0, 11.0)
    numerical = np.interp(x + 0.5, edges, cdf) - np.interp(x - 0.5, edges, cdf)
    assert np.allclose(ramp_box(x, mean, stddev, length), numerical, atol=2e-4)


def test_registered():
    assert config["gaussboxtail"].endswith("GaussBoxTailModelDescription")
    desc = GaussBoxTailModelDescription()
    assert desc.width_param == "stddev"
    assert set(desc.smooth_params) == {"stddev", "tail_frac", "tail_len"}
    assert desc.support > 10
    values = desc.init_values(np.ones(200), [50.0, 56.0])
    assert sorted(values) == sorted(GaussBoxTail.param_names)
    # the tails start short, pointing to the centre of the column
    assert np.all(values["tail_len"] == 1.0)
    values = desc.init_values(np.ones(200), [150.0])
    assert values["tail_len"][0] == -1.0


def _column(nfib, flux, tail_frac, tail_len, pitch=5.8, first=1000.0, stddev=1.2):
    centers = first + pitch * np.arange(nfib)
    xl = np.arange(4112, dtype=float)
    column = np.zeros_like(xl)
    for c, f in zip(centers, flux):
        sl = slice(int(c) - 30, int(c) + 30)
        column[sl] += GaussBoxTail.evaluate(xl[sl], f, c, stddev, tail_frac, tail_len, 0.5)
    return centers, column


def test_fit_recovers_the_tail():
    rng = np.random.default_rng(1)
    nfib = 40
    flux = rng.uniform(800, 1200, nfib)
    centers, column = _column(nfib, flux, 0.3, 6.0)
    desc = GaussBoxTailModelDescription(sigma=1.5)
    valid = list(range(1, nfib + 1))
    np.random.seed(2)
    res = calc1d_model(desc, column, centers, valid, 0, nloop=3, width_limits=(0.8, 3.5), smooth_widths=2)
    inner = valid[5:-5]
    tail_len = np.median([res[f]["tail_len"] for f in inner])
    tail_frac = np.median([res[f]["tail_frac"] for f in inner])
    # the tail is found on its side, with about its fraction and length
    assert tail_len > 3
    assert 0.15 < tail_frac < 0.5
    # the local fits trade some light between neighbours; the final fluxes come from the extraction
    amp = np.array([res[f]["amplitude"] for f in inner])
    assert np.median(np.abs(amp / flux[5:-5] - 1)) < 0.03


def _model_map(model_name, nfib, params, ncols):
    mm = ModelMap()
    mm.total_fibers = nfib
    mm.ref_column = ncols // 2
    for fibid in range(1, nfib + 1):
        fun = {k: (lambda x, v=v[fibid - 1]: np.full(np.shape(x), v, dtype=float)) for k, v in params.items()}
        mm.contents.append(GeometricModel(fibid, 1, 1, ncols, {"model_name": model_name, "params": fun}))
    return mm


def test_extraction_with_the_tail():
    """Extraction with the right model recovers the fluxes; gaussbox moves light between neighbours"""
    rng = np.random.default_rng(3)
    nfib, ncols = 40, 4
    flux = rng.uniform(200, 2000, nfib)
    centers, column = _column(nfib, flux, 0.3, 6.0)
    img = np.repeat(column[:, np.newaxis], ncols, axis=1)
    tail = {
        "mean": centers,
        "stddev": np.full(nfib, 1.2),
        "tail_frac": np.full(nfib, 0.3),
        "tail_len": np.full(nfib, 6.0),
    }
    mm = _model_map("gaussboxtail", nfib, tail, ncols)
    rss = aper_extract(mm, calc_matrix_cols(mm, img.shape), img)
    assert np.allclose(rss[:, 1], flux, rtol=1e-3)
    gauss = {"mean": centers, "stddev": np.full(nfib, 1.2)}
    mmg = _model_map("gaussbox", nfib, gauss, ncols)
    rssg = aper_extract(mmg, calc_matrix_cols(mmg, img.shape), img)
    assert np.max(np.abs(rssg[5:-5, 1] / flux[5:-5] - 1)) > 0.05


def test_fixed_tail_table():
    table = [[1, 0.4, 6.0, -0.3], [101, 0.0, 0.0, 0.0], [201, 0.2, -4.0, 0.2]]
    desc = GaussBoxTailModelDescription(sigma=1.2, tail=table)
    assert desc.smooth_params == ("stddev",)
    assert desc.tail_of(51) == pytest.approx((0.2, 3.0, -0.15))
    assert desc.tail_of(300) == pytest.approx((0.2, -4.0, 0.2))
    current = desc.init_values_per_profile(np.ones(4112), [100.0, 2000.0], [1, 201])
    assert current[1]["tail_frac"] == pytest.approx(0.4)
    assert current[1]["mean"] == pytest.approx(99.7)
    assert current[201]["tail_len"] == pytest.approx(-4.0)
    fixed = desc.params_fixed(current[1], 1, 0)
    assert fixed["tail_frac"] and fixed["tail_len"]
    # the class keeps the free tail
    assert GaussBoxTailModelDescription.smooth_params == ("stddev", "tail_frac", "tail_len")
    with pytest.raises(ValueError):
        GaussBoxTailModelDescription(tail=[[2, 0.1, 1.0], [1, 0.1, 1.0]])


def test_fit_with_fixed_tail():
    rng = np.random.default_rng(1)
    nfib = 40
    flux = rng.uniform(800, 1200, nfib)
    centers, column = _column(nfib, flux, 0.3, 6.0)
    desc = GaussBoxTailModelDescription(sigma=1.5, tail=[[1, 0.3, 6.0]])
    valid = list(range(1, nfib + 1))
    np.random.seed(2)
    res = calc1d_model(desc, column, centers, valid, 0, nloop=3, width_limits=(0.8, 3.5), smooth_widths=2)
    inner = valid[5:-5]
    assert all(res[f]["tail_frac"] == 0.3 and res[f]["tail_len"] == 6.0 for f in valid)
    assert np.median([res[f]["stddev"] for f in inner]) == pytest.approx(1.2, abs=0.02)
    amp = np.array([res[f]["amplitude"] for f in inner])
    assert np.median(np.abs(amp / flux[5:-5] - 1)) < 0.01


@pytest.mark.parametrize(
    "params",
    [
        [1000.0, 0.3, 1.2, 0.3, 6.0, 0.5],
        [1000.0, -0.2, 1.4, 0.4, -4.5, 0.5],
        [800.0, 0.4, 1.3, 0.1, 0.7, 0.5],
        [500.0, 0.1, 1.1, 0.2, 0.0, 0.5],
    ],
)
def test_derivatives(params):
    analytic = GaussBoxTail.fit_deriv(np.arange(-30.0, 31.0), *params)
    for k, p in enumerate(params):
        step = 1e-6 * max(abs(p), 1.0)
        hi, lo = list(params), list(params)
        hi[k] += step
        lo[k] -= step
        numeric = (
            GaussBoxTail.evaluate(np.arange(-30.0, 31.0), *hi) - GaussBoxTail.evaluate(np.arange(-30.0, 31.0), *lo)
        ) / (2 * step)
        assert np.allclose(analytic[k], numeric, atol=1e-5 * params[0]), GaussBoxTail.param_names[k]
