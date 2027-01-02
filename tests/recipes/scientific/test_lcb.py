import logging
import types

from astropy.io import fits
import numpy
import pytest
from numina.array.dqflags import DQFlag
from numina.core import DataFrame
from numina.exceptions import RecipeError
from numina.util.node import Node

import megaradrp.recipes.scientific.base as base
from megaradrp.datamodel import create_default_fiber_header
from megaradrp.instrument.focalplane import FocalPlaneConf
from megaradrp.processing.fluxcalib import PIXLIM_KEYS
from megaradrp.products.tracemap import GeometricTrace, TraceMap
from megaradrp.recipes.calibration.lcbstdstar import LCBStandardRecipe
from megaradrp.recipes.scientific.lcb import LCBImageRecipe
from megaradrp.testing.create_image import create_rss

NWL = 100
SKY = 5.0
OBJECT = 100.0
EXPTIME = 10.0
AIRMASS = 1.5


@pytest.fixture(scope="module")
def lcb():
    hdrf = create_default_fiber_header("LCB")
    return hdrf, FocalPlaneConf.from_header(hdrf)


@pytest.fixture(scope="module")
def sky_row(lcb):
    """Row of a sky fiber"""
    return lcb[1].sky_fibers()[0] - 1


def make_rss(lcb, sky=SKY):
    """RSS of the LCB, with a constant sky and an object in fiber 100"""
    hdrf, _ = lcb
    data = numpy.full((623, NWL), sky, dtype="float32")
    data[99] += OBJECT
    rss = create_rss(data, numpy.ones_like(data, dtype="int16"))
    rss["FIBERS"].header = hdrf.copy()
    hdr = rss[0].header
    for key, val in [("CTYPE1", "AWAV"), ("CRPIX1", 1), ("CRVAL1", 4000.0), ("CDELT1", 2.0), ("CUNIT1", "Angstrom")]:
        hdr[key] = val
    hdr["EXPTIME"] = EXPTIME
    hdr["AIRMASS"] = AIRMASS
    hdr["UUID"] = "410f6ea0-c3df-481c-9820-5cf9e0ed3d91"
    return rss


def make_sensitivity(value=4.0):
    hdu = fits.PrimaryHDU(numpy.full(NWL, value, dtype="float32"))
    hdu.header["UUID"] = "11111111-2222-3333-4444-555555555555"
    hdu.header["TUNIT"] = "Jy"
    for key, val in zip(PIXLIM_KEYS, [1, NWL, 1, NWL, 1, NWL]):
        hdu.header[key] = val
    return DataFrame(frame=fits.HDUList([hdu]))


@pytest.fixture
def recipe(monkeypatch, lcb):
    """The recipe, with the 2D reduction and the extraction replaced by a RSS"""
    reduced2d = fits.HDUList([fits.PrimaryHDU(numpy.zeros((10, 10)))])
    # the recipe calls the method of the base class with super()
    monkeypatch.setattr(base.ImageRecipe, "base_run", lambda self, rinput: (reduced2d, make_rss(lcb)))
    return LCBImageRecipe()


def make_input(**kwds):
    values = dict(ignored_sky_bundles=[], sky_rss=None, master_sensitivity=None, reference_extinction=None)
    values.update(kwds)
    return types.SimpleNamespace(**values)


def test_lcb_image(recipe, sky_row):
    """The sky of the SKY bundles is subtracted"""
    result = recipe.run(make_input())
    final = result.final_rss.open()[0].data
    reduced = result.reduced_rss.open()[0].data
    assert numpy.allclose(final[99], OBJECT)
    assert numpy.allclose(final[0], 0.0)
    assert numpy.allclose(reduced[99], OBJECT + SKY)
    # the sky RSS has the data of the sky fibers
    assert numpy.allclose(result.sky_rss.open()[0].data[sky_row], SKY)
    assert result.reduced_image.open()[0].data.shape == (10, 10)


def test_lcb_image_sky_rss(recipe, lcb):
    """The sky RSS is subtracted, if given"""
    sky_rss = make_rss(lcb, sky=2.0)
    sky_rss[0].data[99] = 2.0
    result = recipe.run(make_input(sky_rss=sky_rss))
    final = result.final_rss.open()[0].data
    assert numpy.allclose(final[99], OBJECT + SKY - 2.0)
    assert numpy.allclose(final[0], SKY - 2.0)


def test_lcb_image_flux_calibration(recipe, sky_row):
    """The three RSS are flux calibrated"""
    result = recipe.run(make_input(master_sensitivity=make_sensitivity(4.0)))
    for name, expected in [("final_rss", OBJECT), ("reduced_rss", OBJECT + SKY)]:
        img = getattr(result, name).open()
        assert numpy.allclose(img[0].data[99], expected / EXPTIME / 4.0)
        assert img[0].header["BUNIT"] == "Jy"
    assert numpy.allclose(result.sky_rss.open()[0].data[sky_row], SKY / EXPTIME / 4.0)


def test_lcb_image_extinction(recipe, sky_row):
    """final_rss and reduced_rss are corrected from extinction, not sky_rss"""
    # 0.1 mag / airmass at all wavelengths
    extinction = numpy.array([[3000.0, 0.1], [9000.0, 0.1]])
    result = recipe.run(make_input(reference_extinction=extinction))
    factor = 10 ** (0.4 * 0.1 * AIRMASS)
    assert numpy.allclose(result.final_rss.open()[0].data[99], OBJECT * factor)
    assert numpy.allclose(result.reduced_rss.open()[0].data[99], (OBJECT + SKY) * factor)
    assert numpy.allclose(result.sky_rss.open()[0].data[sky_row], SKY)


class Identity(Node):
    """A flow that does not change the image"""

    def run(self, img):
        return img


IDENTITY = Identity()
# the first flow is applied to each image, the second one to the combination
FLOWS = [IDENTITY, "flow2"]


def make_traces():
    """Trace map with a fiber in the row 5 of the images of `make_frame`"""
    traces = TraceMap()
    traces.total_fibers = 623
    traces.ref_column = 5
    traces.contents.append(GeometricTrace(1, 1, 0, 9, [5.0]))
    return traces


TRACES = make_traces()


def make_base_input(**kwds):
    configuration = types.SimpleNamespace(get_property=lambda name: {"gain": {"SLOW": [1.76, 1.63]}})
    values = dict(
        obresult=types.SimpleNamespace(configuration=configuration, frames=["frame1", "frame2", "frame3"]),
        method="mean",
        method_kwargs={},
        master_apertures=TRACES,
        master_wlcalib="wlcalib",
        master_fiberflat="fiberflat",
        master_twilight=None,
        extraction_offset=[0.5],
        wavelength_offset=[0.0],
        halo_correction=False,
    )
    values.update(kwds)
    return types.SimpleNamespace(**values)


def make_frame(saturated=()):
    """An image in ADU, with the pixels in the list `saturated`"""
    data = numpy.ones((10, 10), dtype="float32")
    for pixel in saturated:
        data[pixel] = 60000.0
    return fits.HDUList(
        [fits.PrimaryHDU(data, header=fits.Header({"RSPEED": "SLOW", "UUID": "frame", "EXPTIME": 20.0}))]
    )


def combine_frames(*frames):
    """Replace the combination, `frames` are processed with the first flow and the first one is the result"""

    def combination(rinput, flows, method, method_kwargs):
        assert flows[1:] == FLOWS[1:]
        return [flows[0](frame) for frame in frames][0]

    return combination


def empty_rss():
    hdu = fits.PrimaryHDU(numpy.ones((623, NWL)))
    hdu.header.update({"CRPIX1": 1, "CRVAL1": 4000.0, "CDELT1": 2.0, "SATNPIX": 0, "SATNIMG": 0})
    return fits.HDUList([hdu])


def test_base_run(monkeypatch):
    """The 2D reduction and the 1D reduction, with their intermediate results"""
    recipe = LCBImageRecipe()
    calls = []
    img2d = make_frame()
    rss = empty_rss()

    def combination(rinput, flows, method, method_kwargs):
        calls.append(("combination", method.__name__, method_kwargs))
        return combine_frames(img2d)(rinput, flows, method, method_kwargs)

    def reduction_1d(img, tracemap, wlcalib, fiberflat, twflat, offset, wavelength_offset):
        calls.append(("reduction_1d", tracemap, wlcalib, fiberflat, twflat, offset, wavelength_offset))
        # the mask of the pixels goes to the extraction
        assert not img["PIXMASK"].data.any()
        return rss

    monkeypatch.setattr(recipe, "init_filters", lambda rinput, conf: FLOWS)
    monkeypatch.setattr(base, "basic_processing_with_combination", combination)
    monkeypatch.setattr(recipe, "run_reduction_1d", reduction_1d)
    monkeypatch.setattr(recipe, "save_intermediate_img", lambda img, name: calls.append(("save", name)))

    reduced2d, reduced_rss = recipe.base_run(make_base_input(wavelength_offset="auto"))

    assert calls == [
        ("combination", "mean", {}),
        ("save", "reduced_image.fits"),
        ("reduction_1d", TRACES, "wlcalib", "fiberflat", None, [0.5], "auto"),
        ("save", "reduced_rss.fits"),
    ]
    # the 2D image is a copy, with the headers of the recipe
    assert reduced2d is not img2d
    assert "NUMXVER" in reduced2d[0].header
    assert "PIXMASK" not in reduced2d
    assert reduced_rss is rss
    # nothing is saturated
    assert (reduced2d[0].header["SATNPIX"], reduced2d[0].header["SATNIMG"]) == (0, 0)
    assert reduced_rss[0].header["SATNFIB"] == 0


@pytest.mark.parametrize("method, expected", [("median", [(2, 3)]), ("mean", [(2, 3), (7, 1)])])
def test_base_run_saturation(monkeypatch, method, expected):
    """The pixels saturated in the combination are flagged in the image that is extracted"""
    recipe = LCBImageRecipe()
    masks = []
    frames = [make_frame(), make_frame([(2, 3), (7, 1)]), make_frame([(2, 3)])]

    def reduction_1d(img, *args, offset, **kwds):
        masks.append(img["PIXMASK"].data)
        rss = empty_rss()
        rss[0].header["SATNPIX"] = img[0].header["SATNPIX"]
        rss[0].header["SATNIMG"] = img[0].header["SATNIMG"]
        return rss

    monkeypatch.setattr(recipe, "init_filters", lambda rinput, conf: FLOWS)
    monkeypatch.setattr(base, "basic_processing_with_combination", combine_frames(*frames))
    monkeypatch.setattr(recipe, "run_reduction_1d", reduction_1d)
    monkeypatch.setattr(recipe, "save_intermediate_img", lambda img, name: None)

    reduced2d, _ = recipe.base_run(make_base_input(method=method))
    (mask,) = masks
    assert [tuple(pixel) for pixel in numpy.argwhere(mask == DQFlag.SATURATED).tolist()] == expected
    assert numpy.count_nonzero(mask) == len(expected)
    assert reduced2d[0].header["SATNPIX"] == len(expected)


class OpenFrame:
    """A frame of the observation result"""

    def __init__(self, hdul):
        self.hdul = hdul

    def open(self):
        return self.hdul


def test_base_run_meancr_auto(monkeypatch, caplog):
    """The cosmic rays of each image are not in the mean, and are recorded"""
    recipe = LCBImageRecipe()
    # a pixel with a cosmic ray in an image, that saturates, and other in two images
    frames = [make_frame(), make_frame([(2, 3), (7, 1)]), make_frame([(2, 3)])]
    images = []

    def reduction_1d(img, *args, offset, **kwds):
        images.append(img)
        return empty_rss()

    monkeypatch.setattr(recipe, "init_filters", lambda rinput, conf: [IDENTITY, IDENTITY])
    monkeypatch.setattr(recipe, "run_reduction_1d", reduction_1d)
    monkeypatch.setattr(recipe, "save_intermediate_img", lambda img, name: None)

    rinput = make_base_input(method="meancr_auto")
    rinput.obresult.frames = [OpenFrame(frame) for frame in frames]
    with caplog.at_level(logging.INFO):
        reduced2d, _ = recipe.base_run(rinput)
    (img,) = images
    assert img[0].data == pytest.approx(numpy.ones((10, 10)), rel=1e-4)
    # only the value of an image is left in the pixel (2, 3), nothing saturated is used
    assert numpy.argwhere(img["PIXMASK"].data).tolist() == [[2, 3]]
    assert img["PIXMASK"].data[2, 3] == DQFlag.COSMIC
    assert reduced2d[0].header["SATNPIX"] == 0
    assert "Pixels with cosmic rays in each image: 0, 2, 1" in str(reduced2d[0].header["HISTORY"])
    assert "not used in the mean: 0, 2, 1" in caplog.text


@pytest.mark.parametrize("method, checked", [("meancr", True), ("mediancr", True), ("median", False)])
def test_base_run_crmasks(monkeypatch, method, checked):
    """With the masks of other images the recipe stops before the reduction"""
    recipe = LCBImageRecipe()
    frames = [make_frame() for _ in range(3)]
    for frame, name in zip(frames, "abc"):
        frame[0].header["UUID"] = name
    calls = []

    def combination(rinput, flows, method, method_kwargs):
        calls.append(method.__name__)
        return combine_frames(*frames)(rinput, flows, method, method_kwargs)

    monkeypatch.setattr(recipe, "init_filters", lambda rinput, conf: FLOWS)
    monkeypatch.setattr(base, "basic_processing_with_combination", combination)
    monkeypatch.setattr(recipe, "run_reduction_1d", lambda *args, **kwds: empty_rss())
    monkeypatch.setattr(recipe, "save_intermediate_img", lambda img, name: None)

    def reduce(images):
        masks = fits.HDUList([fits.PrimaryHDU()])
        for idx, image in enumerate(images, 1):
            masks.append(fits.ImageHDU(numpy.zeros((10, 10), dtype="uint8"), name=f"CRMASK{idx}"))
            masks[-1].header["IMGUUID"] = image
        rinput = make_base_input(method=method, crmasks=OpenFrame(masks))
        rinput.obresult.frames = [OpenFrame(frame) for frame in frames]
        recipe.base_run(rinput)

    reduce("abc")
    assert calls == [method]
    if checked:
        with pytest.raises(RecipeError, match="are of other images"):
            reduce("xyz")
        assert calls == [method]
    else:
        reduce("xyz")
        assert calls == [method, method]


@pytest.mark.parametrize("nimages", [2, 3])
def test_base_run_meancr_auto_not_reliable(monkeypatch, caplog, nimages):
    """With too many pixels with cosmic rays, the reduction is the one of the median, with a warning"""
    frames = [make_frame(), make_frame([(2, 3), (7, 1)]), make_frame([(2, 3)])][:nimages]
    exptimes = []

    def maximum(exptime):
        exptimes.append(exptime)
        return 1

    def reduce(method):
        recipe = LCBImageRecipe()
        images = []

        def reduction_1d(img, *args, offset, **kwds):
            images.append(img)
            return empty_rss()

        monkeypatch.setattr(recipe, "init_filters", lambda rinput, conf: [IDENTITY, IDENTITY])
        monkeypatch.setattr(recipe, "run_reduction_1d", reduction_1d)
        monkeypatch.setattr(recipe, "save_intermediate_img", lambda img, name: None)
        rinput = make_base_input(method=method)
        rinput.obresult.frames = [OpenFrame(frame) for frame in frames]
        recipe.base_run(rinput)
        return images[0]

    monkeypatch.setattr(base, "maximum_number", maximum)
    expected = reduce("median")
    assert "cosmic rays" not in caplog.text
    img = reduce("meancr_auto")
    assert exptimes == [20.0] * nimages
    for name in [0, "VARIANCE", "MAP", "PIXMASK"]:
        assert numpy.array_equal(img[name].data, expected[name].data)
    assert img[0].header["SATNPIX"] == expected[0].header["SATNPIX"]
    history = str(img[0].header["HISTORY"])
    assert f"Combined {nimages} images using 'median'" in history
    assert "Method meancr_auto not used, too many pixels in each image: 0, 2" in history
    assert "too many pixels look like cosmic rays (0, 2" in caplog.text
    assert ("does not remove their cosmic rays" in caplog.text) == (nimages == 2)


def test_base_run_meancr_auto_damaged(monkeypatch, caplog):
    """With many rows with a negative level in an image, the reduction is the one of the median, with a warning"""
    frames = [make_frame(), make_frame(), make_frame()]
    frames[1][0].data[3:5] = -20
    images = []

    def reduction_1d(img, *args, offset, **kwds):
        images.append(img)
        return empty_rss()

    recipe = LCBImageRecipe()
    monkeypatch.setattr(recipe, "init_filters", lambda rinput, conf: [IDENTITY, IDENTITY])
    monkeypatch.setattr(recipe, "run_reduction_1d", reduction_1d)
    monkeypatch.setattr(recipe, "save_intermediate_img", lambda img, name: None)
    rinput = make_base_input(method="meancr_auto")
    rinput.obresult.frames = [OpenFrame(frame) for frame in frames]
    recipe.base_run(rinput)
    assert (images[0][0].data == 1).all()
    history = str(images[0][0].header["HISTORY"])
    assert "Combined 3 images using 'median'" in history
    assert "Method meancr_auto not used, rows with a negative level: 2" in history
    assert "2 rows have a negative level in some image" in caplog.text
    assert "too many pixels" not in caplog.text


def test_base_run_meancr_auto_saturated(monkeypatch, caplog):
    """The pixels saturated in an image are replaced with the others, and recorded"""
    recipe = LCBImageRecipe()
    frames = [make_frame(), make_frame(), make_frame()]
    for frame, level in zip(frames, [50000.0, 50000.0, 55000.0]):
        frame[0].data[4:8] = level
    # like a star with a line, not as a cosmic ray
    for frame, level in zip(frames, [55000.0, 55000.0, 60000.0]):
        frame[0].data[5, 4:7] = level
    masks = []

    def reduction_1d(img, *args, offset, **kwds):
        masks.append(img["PIXMASK"].data)
        return empty_rss()

    monkeypatch.setattr(recipe, "init_filters", lambda rinput, conf: [IDENTITY, IDENTITY])
    monkeypatch.setattr(recipe, "run_reduction_1d", reduction_1d)
    monkeypatch.setattr(recipe, "save_intermediate_img", lambda img, name: None)
    rinput = make_base_input(method="meancr_auto")
    rinput.obresult.frames = [OpenFrame(frame) for frame in frames]
    with caplog.at_level(logging.INFO):
        reduced2d, _ = recipe.base_run(rinput)
    header = reduced2d[0].header
    assert header["SATNPIX"] == numpy.count_nonzero(masks[0]) == 0
    assert "3 saturated pixels of the images not used in the mean" in caplog.text
    assert "Saturated pixels of the images not used in the mean: 3" in str(header["HISTORY"])
    assert reduced2d[0].data[5, 5] == pytest.approx(55000 * 155 / 150, rel=1e-3)


@pytest.mark.parametrize("recipe_class, warned", [(LCBStandardRecipe, True), (LCBImageRecipe, False)])
def test_base_run_light(monkeypatch, caplog, recipe_class, warned):
    """There is a warning if the light of a standard star changes between the images"""
    recipe = recipe_class()
    frames = [make_frame(), make_frame(), make_frame()]
    for frame, level in zip(frames, [1000.0, 1000.0, 400.0]):
        frame[0].data[5:7] = level
    monkeypatch.setattr(recipe, "init_filters", lambda rinput, conf: FLOWS)
    monkeypatch.setattr(base, "basic_processing_with_combination", combine_frames(*frames))
    monkeypatch.setattr(recipe, "run_reduction_1d", lambda *args, offset, **kwds: empty_rss())
    monkeypatch.setattr(recipe, "save_intermediate_img", lambda img, name: None)

    reduced2d, _ = recipe.base_run(make_base_input())
    assert ("the light of the star changes 75 % between the images (1.25, 1.25, 0.50" in caplog.text) == warned
    assert ("relative to the mean: 1.25, 1.25, 0.50" in str(reduced2d[0].header.get("HISTORY", ""))) == warned


@pytest.mark.parametrize("offset, expected", [([0.0], 1), ([-4.0], 0)])
def test_base_run_nonlinearity(monkeypatch, caplog, offset, expected):
    """The loss of flux is estimated in the image that is extracted, with the offset of the traces"""
    recipe = LCBImageRecipe()
    frame = make_frame()
    frame[0].data[5:8] = 1.63 * 40000.0
    images = []

    def reduction_1d(img, *args, offset, **kwds):
        images.append(img)
        return empty_rss()

    monkeypatch.setattr(recipe, "init_filters", lambda rinput, conf: FLOWS)
    monkeypatch.setattr(base, "basic_processing_with_combination", combine_frames(frame))
    monkeypatch.setattr(recipe, "run_reduction_1d", reduction_1d)
    monkeypatch.setattr(recipe, "save_intermediate_img", lambda img, name: None)

    with caplog.at_level(logging.INFO):
        recipe.base_run(make_base_input(extraction_offset=offset))
    (img,) = images
    assert img[0].header["NLNFIB"] == expected
    assert ("lose more than 1 %" in caplog.text) == bool(expected)
    # the traces of the calibration are not changed
    assert TRACES.global_offset.coef.tolist() == [0.0]


def test_base_run_auto_offset(monkeypatch):
    """With extraction_offset "auto", the measured offset is used and recorded in the HISTORY"""
    recipe = LCBImageRecipe()
    offsets = []

    def resolve(rinput, trace_repr, flow=None):
        assert rinput.extraction_offset == "auto"
        assert trace_repr is TRACES
        # without the counter of saturated pixels, the images are not counted twice
        assert flow is FLOWS
        return [-2.1, 1e-4], ["Extraction offset measured: [-2.1000, 0.0001]"]

    monkeypatch.setattr(recipe, "init_filters", lambda rinput, conf: FLOWS)
    monkeypatch.setattr(base, "basic_processing_with_combination", combine_frames(make_frame()))
    monkeypatch.setattr(recipe, "resolve_extraction_offset", resolve)
    monkeypatch.setattr(recipe, "run_reduction_1d", lambda *args, offset, **kwds: offsets.append(offset) or empty_rss())
    monkeypatch.setattr(recipe, "save_intermediate_img", lambda img, name: None)

    _, reduced_rss = recipe.base_run(make_base_input(extraction_offset="auto"))
    assert offsets == [[-2.1, 1e-4]]
    assert "Extraction offset measured: [-2.1000, 0.0001]" in str(reduced_rss[0].header["HISTORY"])


def test_base_run_halo_correction(monkeypatch):
    """With halo_correction, the halo is removed from the 2D image before it is saved and extracted"""
    recipe = LCBImageRecipe()
    calls = []

    def correct(img, wlcalib, logger=None):
        calls.append(("halo", wlcalib))
        img[0].header["HALOAMP"] = 0.1

    monkeypatch.setattr(recipe, "init_filters", lambda rinput, conf: FLOWS)
    monkeypatch.setattr(base, "basic_processing_with_combination", combine_frames(make_frame()))
    monkeypatch.setattr(base, "apply_halo_correction", correct)
    monkeypatch.setattr(recipe, "run_reduction_1d", lambda *args, offset, **kwds: empty_rss())
    monkeypatch.setattr(recipe, "save_intermediate_img", lambda img, name: calls.append(("save", name)))

    reduced2d, _ = recipe.base_run(make_base_input(extraction_offset=[0.0], halo_correction=True))
    assert calls[:2] == [("halo", "wlcalib"), ("save", "reduced_image.fits")]
    assert reduced2d[0].header["HALOAMP"] == 0.1


@pytest.mark.parametrize("twilight", [False, True])
def test_run_reduction_1d(monkeypatch, twilight):
    """The correctors of the 1D reduction, in order"""
    calls = []

    def corrector(name):
        class Corrector(Node):
            def __init__(self, *args, **kwds):
                super().__init__()

            def run(self, img):
                calls.append(name)
                return img

        return Corrector

    names = ["ApertureExtractor", "FlipLR", "SkyLinesCheck", "WavelengthCalibrator"]
    for name in names + ["FiberFlatCorrector", "TwilightCorrector"]:
        monkeypatch.setattr(base, name, corrector(name))

    class Opener:
        def open(self):
            return "opened"

    recipe = LCBImageRecipe()
    img = fits.HDUList([fits.PrimaryHDU(numpy.ones((5, 5)))])
    result = recipe.run_reduction_1d(img, "traces", "wlcalib", Opener(), Opener() if twilight else None, offset=[0.0])
    expected = names + ["FiberFlatCorrector"]
    if twilight:
        expected.append("TwilightCorrector")
    assert calls == expected
    assert result is img


class FakeCalibration:
    """The attribute of the wavelength calibration that is used in the recipe"""

    def __init__(self):
        self.global_offset = numpy.polynomial.Polynomial([0.5])


@pytest.mark.parametrize(
    "value, measured, checked, applied",
    [
        ([0.0], [0.1, 1e-4], [0.5], [0.5]),
        # the sky lines are compared with the calibration and the offset given
        ([0.2], [0.1, 1e-4], [0.7], [0.7]),
        ("auto", [0.1, 1e-4], [0.5], [0.6, 1e-4]),
        ("auto", None, [0.5], [0.5]),
    ],
)
def test_run_reduction_1d_wavelength_offset(monkeypatch, caplog, value, measured, checked, applied):
    offsets = {}

    class Extractor(Node):
        def __init__(self, *args, **kwds):
            super().__init__()

        def run(self, img):
            return img

    class Check(Extractor):
        def __init__(self, solutionwl, *args, corrected, **kwds):
            super().__init__()
            offsets["checked"] = solutionwl.global_offset.coef
            assert corrected == (value == "auto")
            self.result = None

        def run(self, img):
            self.result = None if measured is None else {"wavelength_offset": measured}
            return img

    class Calibrator(Extractor):
        def __init__(self, solutionwl, *args):
            super().__init__()
            offsets["applied"] = solutionwl.global_offset.coef

    for name in ["ApertureExtractor", "FlipLR", "FiberFlatCorrector"]:
        monkeypatch.setattr(base, name, Extractor)
    monkeypatch.setattr(base, "SkyLinesCheck", Check)
    monkeypatch.setattr(base, "WavelengthCalibrator", Calibrator)

    wlcalib = FakeCalibration()
    fiberflat = types.SimpleNamespace(open=lambda: "opened")
    img = fits.HDUList([fits.PrimaryHDU(numpy.ones((5, 5)))])
    with caplog.at_level(logging.INFO):
        result = LCBImageRecipe().run_reduction_1d(img, "traces", wlcalib, fiberflat, wavelength_offset=value)
    assert offsets["checked"] == pytest.approx(checked)
    assert offsets["applied"] == pytest.approx(applied)
    # the calibration is not modified
    assert wlcalib.global_offset.coef.tolist() == [0.5]
    history = str(result[0].header.get("HISTORY", ""))
    assert ("Wavelength offset measured with the sky lines: [0.1, 0.0001]" in history) == (applied == [0.6, 1e-4])
    assert ("Wavelength offset given: [0.2]" in history) == (value == [0.2])
    assert ("can not be measured, they are not corrected" in caplog.text) == (measured is None)
