from megaradrp.processing.trimover import OverscanCorrector
import numpy


def test_OverscanCorrector():

    detconf = {
        "trim1": [[0, 2056], [50, 4146]],
        "trim2": [[2156, 4212], [50, 4146]],
        "bng": [1, 1],
        "overscan1": [[0, 2056], [4149, 4196]],
        "overscan2": [[2156, 4212], [0, 50]],
        "prescan1": [[0, 2056], [0, 50]],
        "prescan2": [[2156, 4212], [4145, 4196]],
        "middle1": [[2056, 2106], [50, 4146]],
        "middle2": [[2106, 2156], [50, 4146]],
    }

    oc = OverscanCorrector(detconf)
    assert oc.trim1 == (slice(0, 2056, None), slice(50, 4146, None))
    assert oc.pcol1 == (slice(0, 2056, None), slice(0, 50, None))
    assert oc.ocol1 == (slice(0, 2056, None), slice(4149, 4196, None))
    assert oc.orow1 == (slice(2056, 2106, None), slice(50, 4146, None))

    assert oc.trim2 == (slice(2156, 4212, None), slice(50, 4146, None))
    assert oc.pcol2 == (slice(2156, 4212, None), slice(4145, 4196, None))
    assert oc.ocol2 == (slice(2156, 4212, None), slice(0, 50, None))
    assert oc.orow2 == (slice(2106, 2156, None), slice(50, 4146, None))


def test_amp_1():

    detconf = {
        "trim1": [[0, 2056], [50, 4146]],
        "trim2": [[2156, 4212], [50, 4146]],
        "bng": [1, 1],
        "overscan1": [[0, 2056], [4149, 4196]],
        "overscan2": [[2156, 4212], [0, 50]],
        "prescan1": [[0, 2056], [0, 50]],
        "prescan2": [[2156, 4212], [4145, 4196]],
        "middle1": [[2056, 2106], [50, 4146]],
        "middle2": [[2106, 2156], [50, 4146]],
    }

    oc = OverscanCorrector(detconf)

    data = 2000.0 + numpy.zeros(shape=(4212, 4196))

    # k,c,deg = spl1._eval_args

    fit1, spl1 = oc.eval_spline_amp1(data)
    data[oc.trim1] -= fit1[:, numpy.newaxis]

    assert fit1.shape == (2056,)

    fit2, spl2 = oc.eval_spline_amp2(data)
    data[oc.trim2] -= fit2[:, numpy.newaxis]

    assert fit2.shape == (2056,)


DETCONF = {
    "trim1": [[0, 2056], [50, 4146]],
    "trim2": [[2156, 4212], [50, 4146]],
    "bng": [1, 1],
    "overscan1": [[0, 2056], [4146, 4196]],
    "overscan2": [[2156, 4212], [0, 50]],
    "prescan1": [[0, 2056], [0, 50]],
    "prescan2": [[2156, 4212], [4146, 4196]],
    "middle1": [[2056, 2106], [50, 4146]],
    "middle2": [[2106, 2156], [50, 4146]],
}


def raw_image(signal=10000.0):
    """A raw image with a zero level that changes along the rows and a charge tail in the serial overscan"""
    import astropy.io.fits as fits

    rows = numpy.arange(4212)
    zero = 2000.0 + 3.0 * numpy.sin(rows / 600.0)
    data = numpy.repeat(zero[:, numpy.newaxis], 4196, axis=1)
    data[0:2056, 50:4146] += signal
    data[2156:4212, 50:4146] += signal
    # tail of the charge of the row in the serial overscan, decreasing away from the image
    tail = 1e-4 * signal * 50.0 / (1.0 + numpy.arange(50.0))
    data[0:2056, 4146:4196] += tail
    data[2156:4212, 0:50] += tail[::-1]
    return fits.HDUList([fits.PrimaryHDU(data.astype("float32"))]), zero


def test_prescan_window():
    """The columns 15-44 of the prescan, counted from the first column read"""
    oc = OverscanCorrector(DETCONF)
    assert oc.method == "prescan"
    assert oc.pwin1 == (slice(0, 2056), slice(15, 45))
    assert oc.pwin2 == (slice(2156, 4212), slice(4151, 4181))


def test_prescan_window_binning():
    detconf = dict(DETCONF, bng=[1, 2])
    oc = OverscanCorrector(detconf)
    assert oc.pwin1[1] == slice(7, 22)
    assert oc.pwin2[1] == slice(2098 - 22, 2098 - 7)


def test_bad_method():
    import pytest

    with pytest.raises(ValueError, match="method must be one of"):
        OverscanCorrector(DETCONF, method="median")


def test_prescan_correction():
    """The zero level of each row is removed, the charge tail of the overscan does not enter"""
    img, zero = raw_image()
    oc = OverscanCorrector(DETCONF)
    result = oc(img)
    data = result[0].data
    assert result[0].header["OVSCMETH"] == "prescan"
    # the running mean of 101 rows smooths a sine of period ~3800 rows by < 0.01 ADU,
    # and the first and last rows, with the slope of the sine, by < 0.1 ADU
    assert numpy.allclose(data[oc.trim1], 10000.0, atol=0.1)
    assert numpy.allclose(data[oc.trim2], 10000.0, atol=0.1)
    assert numpy.allclose(data[oc.trim1][60:-60], 10000.0, atol=0.01)
    assert numpy.allclose(data[oc.trim2][60:-60], 10000.0, atol=0.01)


def test_spline_correction_biased():
    """The spline of the serial overscan includes the charge tail"""
    img, zero = raw_image()
    oc = OverscanCorrector(DETCONF, method="spline")
    result = oc(img)
    assert result[0].header["OVSCMETH"] == "spline"
    excess = 10000.0 - numpy.median(result[0].data[oc.trim1])
    assert excess > 1.0


def test_prescan_level_deviant_row():
    """A row with a deviant prescan does not move the zero level of its neighbours"""
    data = numpy.full((200, 60), 2000.0)
    data[100, 15:45] += 500.0
    level, nbad = OverscanCorrector.prescan_level(data, (slice(0, 200), slice(15, 45)))
    assert nbad == 1
    assert numpy.allclose(level, 2000.0)


def test_prescan_level_noise():
    """With white noise in the prescan, the zero level of the rows has the noise of the mean of the window"""
    rng = numpy.random.default_rng(1234)
    data = 2000.0 + rng.normal(0.0, 1.9, size=(2056, 60))
    level, nbad = OverscanCorrector.prescan_level(data, (slice(0, 2056), slice(15, 45)))
    expected = 1.9 / numpy.sqrt(30 * 101)
    assert nbad == 0
    assert level[100:-100].std() < 1.5 * expected
