import astropy.io.fits as fits
import numpy
import pytest

from megaradrp.processing.aperture import ApertureExtractor, check_model_conditions
from megaradrp.products.modelmap import GeometricModel, ModelMap
from megaradrp.testing.create_traceoffset import create_offset_tracemap


def test_aperture_extractor_offset_copy():
    """The offset is applied to a copy: the calibration keeps its global offset"""
    tracemap = create_offset_tracemap()
    tracemap.global_offset = numpy.polynomial.Polynomial([0.5])
    extractor = ApertureExtractor(tracemap, offset=[1.5, 1e-3])
    assert numpy.allclose(tracemap.global_offset.coef, [0.5])
    assert numpy.allclose(extractor.trace_repr.global_offset.coef, [2.0, 1e-3])


def test_aperture_extractor_offset_modelmap_matrices():
    """The extraction matrices of a ModelMap, computed with the old offset, are not reused"""
    modelmap = ModelMap(instrument="MEGARA")
    modelmap._wcols = "matrices of the old offset"
    extractor = ApertureExtractor(modelmap, offset=[1.0])
    assert extractor.trace_repr._wcols is None
    assert modelmap._wcols == "matrices of the old offset"


def _modelmap(model_name, date_obs="2019-12-03T04:43:59.96", temp=8.26, focus=None):
    modelmap = ModelMap(instrument="MEGARA")
    modelmap.meta_info["origin"] = {"date_obs": date_obs}
    if focus is not None:
        modelmap.meta_info["origin"]["focus"] = focus
    modelmap.tags = {"temp": temp}
    modelmap.contents.append(GeometricModel(1, 1, 1, 4096, {"model_name": model_name, "params": {}}))
    return modelmap


@pytest.mark.parametrize(
    "date_obs, sentemp4, expected",
    [
        # the same night (from noon to noon), within the limit of temperature
        ("2019-12-02T21:10:00", 273.15 + 10.5, []),
        ("2019-12-03T06:00:00", 273.15 + 6.0, []),
        ("2019-12-03T21:10:00", 273.15 + 8.0, ["night 2019-12-02, the image of 2019-12-03"]),
        ("2019-12-03T02:00:00", 273.15 + 12.0, ["differs by +3.7 K"]),
        # missing keywords are not checked
        (None, 0.0, []),
    ],
)
def test_check_model_conditions(date_obs, sentemp4, expected):
    header = fits.Header({"SENTEMP4": sentemp4})
    if date_obs:
        header["DATE-OBS"] = date_obs
    problems = check_model_conditions(_modelmap("gaussboxtail"), header)
    assert len(problems) == len(expected)
    assert all(e in p for e, p in zip(expected, problems))
    # only the tail is checked
    assert check_model_conditions(_modelmap("gaussbox"), header) == []


def test_check_model_conditions_no_metadata():
    modelmap = _modelmap("gaussboxtail", date_obs="unknown", temp=None)
    assert check_model_conditions(modelmap, fits.Header({"DATE-OBS": "2020-01-01T00:00:00", "SENTEMP4": 280.0})) == []


@pytest.mark.parametrize(
    "focus_image, expected",
    [
        (3500, []),
        (3640, []),
        (3700, ["differs by +200 from the model map (FOCUS)"]),
        (3300, ["differs by -200 from the model map (FOCUS)"]),
        # missing or undefined focus is not checked
        (None, []),
        ("undefined", []),
    ],
)
def test_check_model_conditions_focus(focus_image, expected):
    header = fits.Header({"DATE-OBS": "2019-12-03T02:00:00", "SENTEMP4": 273.15 + 8.0})
    if focus_image is not None:
        header["FOCUS"] = focus_image
    problems = check_model_conditions(_modelmap("gaussboxtail", focus=3500), header)
    assert len(problems) == len(expected)
    assert all(e in p for e, p in zip(expected, problems))
    # a model map without focus (older ones) is not checked for it
    assert check_model_conditions(_modelmap("gaussboxtail"), header) == []
