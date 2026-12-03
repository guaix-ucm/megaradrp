from astropy.modeling.functional_models import Moffat1D
import math
import numpy as np
import numpy.polynomial.polynomial as nppol
import pytest
from megaradrp.processing.modelmap import (
    aper_extract,
    calc1d_model,
    calc_matrix,
    calc_matrix_cols,
    smooth_profile_widths,
)
from megaradrp.products.modelmap import GeometricModel, ModelMap
from megaradrp.processing.modeldesc.moffat import MoffatModelDescription
from megaradrp.processing.modeldesc.gaussbox import GaussBoxModelDescription


def create_column(gamma, alpha):
    xval = np.arange(4112, dtype=float)
    box = np.zeros((4112,), dtype=float)
    x_0 = []
    for i in range(623):
        k = 6.33 * (i + 1)
        k0 = int(math.floor(k - 5))
        k1 = int(math.ceil(k + 5))
        x_0.append(k)
        x = xval[k0:k1]
        val = Moffat1D.evaluate(x, x_0=k, amplitude=1, gamma=gamma, alpha=alpha)
        box[k0:k1] += val

    # import matplotlib.pyplot as plt

    # plt.plot(xval, box)
    # plt.show()

    return x_0, box


def test_0():
    gamma = 3.9
    alpha = 3
    x_0, column = create_column(gamma, alpha)
    # valid = range(1, 623 + 1)
    model_desc = MoffatModelDescription(fixed_center=True)
    values = model_desc.init_values(column, x_0)
    assert sorted(values.keys()) == sorted(model_desc.model_cls.param_names)


def _test_1():
    gamma = 3.9
    alpha = 3
    x_0, box = create_column(gamma, alpha)
    valid = range(1, 623 + 1)
    model_desc = MoffatModelDescription(fixed_center=True)
    res = calc1d_model(model_desc, box, x_0, valid, 0, lateral=2, nloop=1)

    ref_values = {
        "x_0": x_0,
        "amplitude": np.ones_like(x_0),
        "gamma": gamma * np.ones_like(x_0),
        "alpha": alpha * np.ones_like(x_0),
    }

    for fibid in valid:
        fiber_fit = res.get(fibid)
        # The fit is done
        assert fiber_fit is not None

        for param in Moffat1D.param_names:
            assert param in fiber_fit
            print(fibid, param, fiber_fit[param], ref_values[param][fibid - 1])


def test_2():
    box = np.zeros((4112,), dtype=float)
    valid = [2, 12, 34]
    centers = np.array([3, 38])
    helper = MoffatModelDescription()
    with pytest.raises(ValueError):
        calc1d_model(helper, box, centers, valid, 0)


def test_calc1():
    import scipy.sparse

    model = GaussBoxModelDescription().model_cls
    g_mean = 100 + 6 * np.arange(623)
    g_std = 1 + np.zeros_like(g_mean)
    # the fibers are numbered from 1
    valid = range(1, 624)
    wshape = (4112, 623)
    params = {}
    params["mean"] = g_mean
    params["stddev"] = g_std
    wm = calc_matrix(wshape, model, params, valid)
    assert isinstance(wm, scipy.sparse.csr_matrix)
    # each fiber is in its column, around its row
    assert wm.shape == wshape
    assert wm[100, 0] > 0.3
    assert wm[106, 1] > 0.3
    assert wm[100, 1] == 0


GAUSSBOX = GaussBoxModelDescription().model_cls


def gaussbox_column(centers, amplitudes, stddev, nrows=4112):
    xl = np.arange(nrows, dtype=float)
    column = np.zeros(nrows)
    for center, amplitude in zip(centers, amplitudes):
        column += GAUSSBOX.evaluate(xl, amplitude, center, stddev, 0.5)
    return column


def test_calc1d_model_gaussbox():
    """The fit recovers the width and amplitude of the profiles"""
    np.random.seed(1)
    valid = list(range(101, 111))
    centers = 6.33 * np.array(valid, dtype=float)
    amplitudes = np.linspace(80.0, 120.0, len(valid))
    column = gaussbox_column(centers, amplitudes, 1.7)

    model_desc = GaussBoxModelDescription(sigma=1.53)
    result = calc1d_model(model_desc, column, centers, valid, 2000, lateral=2, nloop=2)

    assert sorted(result) == valid
    stddev = np.array([result[fibid]["stddev"] for fibid in valid])
    amplitude = np.array([result[fibid]["amplitude"] for fibid in valid])
    assert np.allclose(stddev, 1.7, rtol=1e-3)
    assert np.allclose(amplitude, amplitudes, rtol=1e-3)
    # the centers are fixed
    assert np.allclose([result[fibid]["mean"] for fibid in valid], centers)


def test_smooth_profile_widths():
    """An alternation of wide and narrow profiles is removed, an outlier does not spread"""
    widths = [1.0, 3.0, 1.0, 3.0, 1.0, 3.0, 1.0, 3.0, 1.0, 3.0, 9.0, 2.0, 2.0, 2.0, 2.0]
    current = {fibid: {"stddev": w} for fibid, w in enumerate(widths, 1)}
    smooth_profile_widths(current, list(current), 2)
    smoothed = np.array([current[fibid]["stddev"] for fibid in sorted(current)])
    assert np.allclose(smoothed[:8], 2.0)
    assert smoothed.max() < 6.0
    assert np.allclose(smoothed[-2:], 2.0)


def test_calc1d_model_overlap_background():
    """Overlapping profiles on a background: the background term and the smoothed widths recover the widths

    The extraction with the ModelMap uses the centres and the widths; the amplitudes are fitted again.
    """
    np.random.seed(2)
    valid = list(range(101, 131))
    centers = 6.33 * np.array(valid, dtype=float)
    amplitudes = 100.0 * (1 + 0.1 * np.sin(np.arange(len(valid))))
    column = gaussbox_column(centers, amplitudes, 2.4) + 30.0
    model_desc = GaussBoxModelDescription(sigma=1.53)
    inner = valid[5:-5]

    def fit(**kwargs):
        result = calc1d_model(model_desc, column, centers, valid, 2000, lateral=2, nloop=3, **kwargs)
        stddev = np.array([result[f]["stddev"] for f in inner])
        amp = np.array([result[f]["amplitude"] for f in inner])
        return stddev, np.max(np.abs(amp / amplitudes[5:-5] - 1))

    stddev, amp_new = fit(fit_background=True, width_limits=(0.8, 3.5), smooth_widths=2)
    assert np.all(np.abs(stddev / 2.4 - 1) < 0.07)
    assert np.ptp(stddev) < 0.15
    # the previous fit, without background, puts it in the widths and the amplitudes
    stddev_old, amp_old = fit()
    assert np.ptp(stddev_old) > 0.5
    assert amp_old > 5 * amp_new


def test_calc1d_model_shape():
    column = np.zeros(100)
    with pytest.raises(ValueError):
        calc1d_model(GaussBoxModelDescription(), column, [10.0], [1], 0)


def make_model_map(means, stddev, valid=None, offset=0.0):
    """A ModelMap of gaussbox profiles, constant along the columns"""
    model_map = ModelMap(instrument="MEGARA")
    model_map.total_fibers = len(means)
    model_map.global_offset = nppol.Polynomial([offset])
    model_map.ref_column = 0
    for fibid, mean in enumerate(means, 1):
        if valid is None or fibid in valid:
            params = {"mean": nppol.Polynomial([mean]), "stddev": nppol.Polynomial([stddev])}
            model = {"model_name": "gaussbox", "params": params}
        else:
            model = {}
        model_map.contents.append(GeometricModel(fibid, 1, 0, 7, model))
    return model_map


def make_image(means, stddev, fluxes, nrows=120):
    """Image with the profiles of the fibers, with a flux per fiber and column"""
    rows = np.arange(nrows, dtype=float)
    img = np.zeros((nrows, fluxes.shape[1]))
    for mean, flux in zip(means, fluxes):
        profile = GAUSSBOX.evaluate(rows, 1.0, mean, stddev, 0.5)
        img += profile[:, np.newaxis] * flux
    return img


@pytest.mark.parametrize("offset", [0.0, 1.5])
def test_aper_extract(offset):
    """The extraction with the model recovers the flux of overlapping fibers"""
    means = 20.0 + 6.0 * np.arange(6)
    fluxes = np.outer(np.arange(1.0, 7.0), np.linspace(1.0, 2.0, 8)) * 100
    img = make_image(means + offset, 1.6, fluxes)
    model_map = make_model_map(means, 1.6, offset=offset)

    wcols = calc_matrix_cols(model_map, img.shape)
    assert sorted(wcols) == list(range(8))
    rss = aper_extract(model_map, wcols, img)
    assert rss.shape == (6, 8)
    assert np.allclose(rss, fluxes, rtol=1e-4)


def test_aper_extract_invalid_fiber():
    """The invalid fibers are not extracted"""
    means = 20.0 + 6.0 * np.arange(6)
    fluxes = np.full((6, 8), 100.0)
    fluxes[2] = 0.0
    img = make_image(means, 1.6, fluxes)
    model_map = make_model_map(means, 1.6, valid=[1, 2, 4, 5, 6])

    rss = aper_extract(model_map, calc_matrix_cols(model_map, img.shape), img)
    assert np.all(rss[2] == 0)
    assert np.allclose(rss[[0, 1, 3, 4, 5]], 100.0, rtol=1e-4)


def test_calc_matrix_cols_undefined_model():
    model_map = make_model_map([20.0], 1.6)
    model_map.contents[0].model["model_name"] = "undefined"
    with pytest.raises(ValueError):
        calc_matrix_cols(model_map, (120, 8))


@pytest.mark.slow
def test_calc_matrix_cols_parallel():
    """The matrices computed in a pool of processes, that is closed (#351)"""
    means = 20.0 + 6.0 * np.arange(6)
    fluxes = np.full((6, 8), 100.0)
    img = make_image(means, 1.6, fluxes)
    model_map = make_model_map(means, 1.6)
    wcols = calc_matrix_cols(model_map, img.shape, processes=2)
    assert np.allclose(aper_extract(model_map, wcols, img), 100.0, rtol=1e-4)


def _local_case(model_cls):
    from astropy.modeling import fitting
    from astropy.modeling.functional_models import Const1D

    rng = np.random.default_rng(4)
    x = np.arange(1000, 1060, dtype=float)
    cen = 1030 + 5.83 * np.arange(-2, 3)
    amp = rng.uniform(2.0, 3.0, 5)
    y = sum(model_cls.evaluate(x, a, c, 1.3, 0.5) for a, c in zip(amp, cen)) + 0.01 + rng.normal(0, 0.003, x.size)
    values = [{"amplitude": 1.0, "mean": c, "stddev": 1.53, "hpix": 0.5} for c in cen]
    fixed = [{"mean": True, "hpix": True}] * 5
    # a bound that is reached
    bounds = [{"stddev": (1.4, 3.5), "amplitude": (0, None)}] * 5
    model = Const1D(amplitude=0.0)
    for v, f, b in zip(values, fixed, bounds):
        model = model + model_cls(**v, fixed=f, bounds=b)
    ref = fitting.LevMarLSQFitter()(model, x, y, inplace=True)
    return x, y, values, fixed, bounds, ref


@pytest.mark.parametrize("numerical", [False, True])
def test_fit_profiles_as_astropy(numerical):
    from megaradrp.processing.modeldesc.gaussbox import GaussBox
    from megaradrp.processing.modelmap import fit_profiles

    class NoDeriv(GaussBox):
        fit_deriv = None

    model_cls = NoDeriv if numerical else GaussBox
    x, y, values, fixed, bounds, ref = _local_case(model_cls)
    fitted, bg = fit_profiles(model_cls, x, y, values, fixed, bounds, fit_background=True)
    tol = 1e-6 if numerical else 1e-9
    assert bg == pytest.approx(ref.amplitude_0.value, abs=tol)
    for k, fv in enumerate(fitted, 1):
        for name in ("amplitude", "mean", "stddev"):
            assert fv[name] == pytest.approx(getattr(ref, f"{name}_{k}").value, rel=tol, abs=tol)
        assert fv["stddev"] >= 1.4


def test_gaussbox_as_numina():
    from numina.modeling.gaussbox import GaussBox as NuminaGaussBox
    from megaradrp.processing.modeldesc.gaussbox import GaussBox

    x = np.arange(-20.0, 21.0)
    args = (3.0, 0.3, 1.2, 0.5)
    assert np.allclose(GaussBox.evaluate(x, *args), NuminaGaussBox.evaluate(x, *args), rtol=1e-12, atol=1e-15)
    for a, b in zip(GaussBox.fit_deriv(x, *args), NuminaGaussBox.fit_deriv(x, *args)):
        assert np.allclose(a, b, rtol=1e-12, atol=1e-15)


def test_calc1d_model_skip_last_loop():
    valid = list(range(101, 131))
    centers = 6.33 * np.array(valid, dtype=float)
    column = gaussbox_column(centers, np.linspace(80.0, 120.0, len(valid)), 1.7) + 2.0
    desc = GaussBoxModelDescription(sigma=1.5)
    kwargs = dict(nloop=2, fit_background=True, width_limits=(0.8, 3.5), smooth_widths=2)
    np.random.seed(5)
    full = calc1d_model(desc, column, centers, valid, 0, **kwargs)
    np.random.seed(5)
    fast = calc1d_model(desc, column, centers, valid, 0, refit_amplitudes=False, **kwargs)
    for f in valid:
        assert fast[f]["mean"] == full[f]["mean"]
        assert fast[f]["stddev"] == full[f]["stddev"]


def test_calc1d_model_seed():
    valid = list(range(101, 121))
    centers = 6.33 * np.array(valid, dtype=float)
    column = gaussbox_column(centers, np.linspace(80.0, 120.0, len(valid)), 1.7) + 2.0
    desc = GaussBoxModelDescription(sigma=1.5)
    kwargs = dict(nloop=2, fit_background=True, width_limits=(0.8, 3.5), smooth_widths=2, seed=7)
    np.random.seed(1)
    first = calc1d_model(desc, column, centers, valid, 0, **kwargs)
    np.random.seed(2)
    second = calc1d_model(desc, column, centers, valid, 0, **kwargs)
    # the global random state does not matter
    for f in valid:
        assert first[f] == second[f]
