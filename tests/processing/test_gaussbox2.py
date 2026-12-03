"""The profile model of two gaussians (gaussbox2)"""

import numpy as np
import pytest
from numina.modeling.gaussbox import GaussBox

from megaradrp.processing.modeldesc import config
from megaradrp.processing.modeldesc.gaussbox2 import GaussBox2, GaussBox2ModelDescription
from megaradrp.processing.modelmap import aper_extract, calc1d_model, calc_matrix_cols
from megaradrp.products.modelmap import GeometricModel, ModelMap

X = np.arange(-40.0, 41.0)
PARAMS = [1000.0, 0.3, 1.2, 0.25, 3.0, 2.0, 0.5]


def test_unit_flux():
    prof = GaussBox2.evaluate(X, 1.0, 0.3, 1.2, 0.3, -3.0, 2.0, 0.5)
    assert prof.sum() == pytest.approx(1.0, abs=1e-9)


def test_reduces_to_gaussbox():
    ref = GaussBox.evaluate(X, 2.0, 0.3, 1.2, 0.5)
    assert np.allclose(GaussBox2.evaluate(X, 2.0, 0.3, 1.2, 0.0, 3.0, 2.0, 0.5), ref)
    # the same gaussian twice
    assert np.allclose(GaussBox2.evaluate(X, 2.0, 0.3, 1.2, 0.4, 0.0, 1.2, 0.5), ref)


def test_derivatives():
    analytic = GaussBox2.fit_deriv(X, *PARAMS)
    for k, p in enumerate(PARAMS):
        step = 1e-6 * max(abs(p), 1.0)
        hi, lo = list(PARAMS), list(PARAMS)
        hi[k] += step
        lo[k] -= step
        numeric = (GaussBox2.evaluate(X, *hi) - GaussBox2.evaluate(X, *lo)) / (2 * step)
        assert np.allclose(analytic[k], numeric, atol=1e-6 * PARAMS[0]), GaussBox2.param_names[k]


def test_registered():
    assert config["gaussbox2"].endswith("GaussBox2ModelDescription")
    desc = GaussBox2ModelDescription(sigma=1.2)
    assert desc.width_param == "stddev"
    assert set(desc.smooth_params) == {"stddev", "frac2", "shift2", "stddev2"}
    values = desc.init_values(np.ones(200), [50.0, 150.0])
    assert sorted(values) == sorted(GaussBox2.param_names)
    # the second component starts towards the centre of the column
    assert values["shift2"][0] > 0 > values["shift2"][1]
    assert desc.params_bounds({k: v[0] for k, v in values.items()}, 1, 0)["frac2"] == (0.0, 0.5)


def _column(nfib, flux, frac2, shift2, stddev2, stddev=1.2, pitch=5.8, first=1000.0):
    centers = first + pitch * np.arange(nfib)
    xl = np.arange(4112, dtype=float)
    column = np.zeros_like(xl)
    for c, f in zip(centers, flux):
        sl = slice(int(c) - 30, int(c) + 30)
        column[sl] += GaussBox2.evaluate(xl[sl], f, c, stddev, frac2, shift2, stddev2, 0.5)
    return centers, column


# with the neighbours free, one of the many local fits may reach the limit of evaluations
@pytest.mark.filterwarnings("ignore:The fit may be unsuccessful")
def test_fit_reproduces_the_column():
    rng = np.random.default_rng(1)
    nfib = 40
    flux = rng.uniform(800, 1200, nfib)
    centers, column = _column(nfib, flux, 0.25, 3.0, 2.0)
    desc = GaussBox2ModelDescription(sigma=1.5)
    valid = list(range(1, nfib + 1))
    np.random.seed(2)
    res = calc1d_model(desc, column, centers, valid, 0, nloop=3, width_limits=(0.8, 3.5), smooth_widths=2)
    # with all the fibers lit the shape of the wings is not unique (a wider centred second component
    # and a shifted one give almost the same column): only the column is checked
    xl = np.arange(len(column), dtype=float)
    model = np.zeros_like(column)
    for f in valid:
        p = res[f]
        sl = slice(int(p["mean"]) - 30, int(p["mean"]) + 30)
        model[sl] += GaussBox2.evaluate(
            xl[sl], p["amplitude"], p["mean"], p["stddev"], p["frac2"], p["shift2"], p["stddev2"], 0.5
        )
    inner = slice(int(centers[5]), int(centers[-5]))
    # the local fits trade some light between neighbours (the final fluxes come from the extraction)
    resid = model[inner] - column[inner]
    assert np.sqrt(np.mean(resid**2)) < 0.02 * column.max()
    assert np.max(np.abs(resid)) < 0.05 * column.max()
    assert np.median(np.abs([res[f]["amplitude"] / flux[f - 1] - 1 for f in valid[5:-5]])) < 0.1


def test_extraction():
    rng = np.random.default_rng(3)
    nfib, ncols = 40, 4
    flux = rng.uniform(200, 2000, nfib)
    centers, column = _column(nfib, flux, 0.25, 3.0, 2.0)
    img = np.repeat(column[:, np.newaxis], ncols, axis=1)
    mm = ModelMap()
    mm.total_fibers = nfib
    mm.ref_column = ncols // 2
    params = {
        "mean": centers,
        "stddev": np.full(nfib, 1.2),
        "frac2": np.full(nfib, 0.25),
        "shift2": np.full(nfib, 3.0),
        "stddev2": np.full(nfib, 2.0),
    }
    for fibid in range(1, nfib + 1):
        fun = {k: (lambda x, v=v[fibid - 1]: np.full(np.shape(x), v, dtype=float)) for k, v in params.items()}
        mm.contents.append(GeometricModel(fibid, 1, 1, ncols, {"model_name": "gaussbox2", "params": fun}))
    rss = aper_extract(mm, calc_matrix_cols(mm, img.shape), img)
    assert np.allclose(rss[:, 1], flux, rtol=1e-3)
