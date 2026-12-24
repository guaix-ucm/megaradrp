import types

import astropy.io.fits as fits
import numpy
import numina.processing as proc
import pytest
from numina.core import DataFrame
from numina.exceptions import RecipeError
from numina.util.node import IdNode

import megaradrp.core.correctors as cor
from megaradrp.datamodel import MegaraDataModel
from megaradrp.processing.bias import BiasCorrector
from megaradrp.processing.diffuselight import DiffuseLightCorrector
from megaradrp.processing.slitflat import SlitFlatCorrector
from megaradrp.processing.trimover import GainCorrector, OverscanCorrector, TrimImage
from megaradrp.testing.common import make_obresult

UUID = "410f6ea0-c3df-481c-9820-5cf9e0ed3d91"


def calibration(value=2.0):
    hdu = fits.PrimaryHDU(numpy.full((10, 20), value, dtype="float32"))
    hdu.header["UUID"] = UUID
    return DataFrame(frame=fits.HDUList([hdu]))


# key of the requirement, function, class of the corrector
CORRECTORS = [
    ("master_bpm", cor.get_corrector_bpm, proc.BadPixelCorrector),
    ("master_bias", cor.get_corrector_bias, BiasCorrector),
    ("master_dark", cor.get_corrector_dark, proc.DarkCorrector),
    ("master_slitflat", cor.get_corrector_slit_flat, SlitFlatCorrector),
    ("diffuse_light_image", cor.get_corrector_diffuse_light, DiffuseLightCorrector),
]


@pytest.mark.parametrize("key, getter, corrector_class", CORRECTORS)
def test_get_corrector(key, getter, corrector_class):
    """The corrector of the calibration, with its id"""
    rinput = types.SimpleNamespace(**{key: calibration()})
    meta = {key: {"uuid": UUID}}
    corrector = getter(rinput, meta, None, MegaraDataModel())
    assert isinstance(corrector, corrector_class)
    assert corrector.calibid == UUID


@pytest.mark.parametrize("key, getter, corrector_class", CORRECTORS)
def test_get_corrector_missing(key, getter, corrector_class):
    """Without the calibration, the corrector does nothing"""
    rinput = types.SimpleNamespace(**{key: None})
    corrector = getter(rinput, {}, None, MegaraDataModel())
    assert isinstance(corrector, IdNode)


def test_get_corrector_bpm_window():
    """The bad pixels are interpolated along the rows"""
    rinput = types.SimpleNamespace(master_bpm=calibration(0.0))
    corrector = cor.get_corrector_bpm(rinput, {}, None, MegaraDataModel())
    assert (corrector.hwin, corrector.wwin) == (0, 3)


def test_get_corrector_super_deprecated():
    rinput = types.SimpleNamespace(master_bias=calibration())
    with pytest.warns(DeprecationWarning, match="use numina.processing.getters.load_corrector"):
        corrector = cor.get_corrector_super(rinput, {}, "master_bias", proc.BiasCorrector, MegaraDataModel())
    assert isinstance(corrector, proc.BiasCorrector)
    assert corrector.calibid == UUID


def test_get_corrector_slit_flat_applied():
    """The image is divided by the slit flat"""
    rinput = types.SimpleNamespace(master_slitflat=calibration(2.0))
    corrector = cor.get_corrector_slit_flat(rinput, {"master_slitflat": {}}, None, MegaraDataModel())
    img = fits.HDUList([fits.PrimaryHDU(numpy.full((10, 20), 10.0, dtype="float32"))])
    img[0].header["UUID"] = "11111111-2222-3333-4444-555555555555"
    result = corrector(img)
    assert numpy.allclose(result[0].data, 5.0)


@pytest.fixture(scope="module")
def instrument():
    return make_obresult("MegaraBiasImage").configuration


@pytest.mark.parametrize(
    "getter, corrector_class",
    [
        (cor.get_corrector_overscan, OverscanCorrector),
        (cor.get_corrector_trimming, TrimImage),
        (cor.get_corrector_gain, GainCorrector),
    ],
)
def test_get_corrector_detector(instrument, getter, corrector_class):
    """The correctors of the detector have the id of the detector"""
    corrector = getter(None, {}, instrument, MegaraDataModel())
    assert isinstance(corrector, corrector_class)
    assert corrector.calibid == str(instrument.get_device("detector").origin.uuid)


@pytest.mark.parametrize("method, warns", [(None, True), ("spline", True), ("prescan", False)])
def test_get_corrector_bias_method(caplog, method, warns):
    """Warn if the master bias was made with another zero level method"""
    calib = calibration()
    if method is not None:
        calib.frame[0].header["OVSCMETH"] = method
    rinput = types.SimpleNamespace(master_bias=calib)
    with caplog.at_level("WARNING", logger="megaradrp.core.correctors"):
        corrector = cor.get_corrector_bias(rinput, {}, None, MegaraDataModel())
    assert isinstance(corrector, BiasCorrector)
    assert ("make the master bias again" in caplog.text) == warns


def image(rspeed=None, value=100, dtype="uint16"):
    hdu = fits.PrimaryHDU(numpy.full((10, 20), value, dtype=dtype))
    hdu.header["UUID"] = "11111111-2222-3333-4444-555555555555"
    if rspeed is not None:
        hdu.header["RSPEED"] = rspeed
    return fits.HDUList([hdu])


@pytest.mark.parametrize(
    "bias_mode, mode, warns",
    [
        ("SLOW", "SLOW", False),
        ("SLOW", "FAST", True),
        ("FAST", "SLOW", True),
        (None, "FAST", False),
        ("SLOW", None, False),
    ],
)
def test_corrector_bias_readout_mode(caplog, bias_mode, mode, warns):
    """Warn if the image and the master bias were read in different modes"""
    calib = calibration()
    calib.frame[0].header["OVSCMETH"] = "prescan"
    if bias_mode is not None:
        calib.frame[0].header["RSPEED"] = bias_mode
    corrector = cor.get_corrector_bias(types.SimpleNamespace(master_bias=calib), {}, None, MegaraDataModel())
    with caplog.at_level("WARNING", logger="megaradrp"):
        result = corrector(image(mode))
    assert ("use a master bias of the same readout mode" in caplog.text) == warns
    assert numpy.allclose(result[0].data, 98.0)


@pytest.mark.parametrize("mode, gains", [("SLOW", (1.76, 1.63)), ("FAST", (3.70, 3.43)), (None, (1.76, 1.63))])
def test_corrector_gain(caplog, instrument, mode, gains):
    """The gain is the one of the readout mode of the image, SLOW without RSPEED"""
    corrector = cor.get_corrector_gain(None, {}, instrument, MegaraDataModel())
    with caplog.at_level("WARNING", logger="megaradrp"):
        result = corrector(image(mode))
    assert ("has no RSPEED" in caplog.text) == (mode is None)
    assert numpy.allclose(result[0].data[:5], 100 * gains[0])
    assert numpy.allclose(result[0].data[5:], 100 * gains[1])
    header = result[0].header
    assert header["BUNIT"] == "ELECTRON"
    assert header["NUM-GAIN"] == str(instrument.get_device("detector").origin.uuid)
    history = list(header["HISTORY"])
    assert f"Gain correction readout mode {mode or 'SLOW'}" in history
    assert f"Gain1 correction value {gains[0]}" in history
    assert f"Gain2 correction value {gains[1]}" in history


def test_corrector_gain_mixed_modes(instrument):
    """The same corrector uses the gain of each image"""
    corrector = cor.get_corrector_gain(None, {}, instrument, MegaraDataModel())
    values = [corrector(image(mode))[0].data[0, 0] for mode in ("SLOW", "FAST", "SLOW")]
    assert numpy.allclose(values, [176, 370, 176])


def test_corrector_gain_unknown_mode(instrument):
    """The images read in a mode without gain are rejected"""
    corrector = cor.get_corrector_gain(None, {}, instrument, MegaraDataModel())
    with pytest.raises(RecipeError, match="RSPEED='ENG_SPEED'.*the modes are SLOW, FAST"):
        corrector(image("ENG_SPEED"))
