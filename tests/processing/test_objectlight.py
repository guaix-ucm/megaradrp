import logging

from astropy.io import fits
import numpy
import pytest

from megaradrp.processing.objectlight import ObjectLight, report_light

DETCONF = {"gain": {"SLOW": [1.76, 1.63]}}


def make_image(fluxes, cosmic=False):
    """Image in ADU with the flux of the rows in the dictionary `fluxes`, in electrons"""
    rng = numpy.random.default_rng(1)
    data = rng.normal(0, 2, (100, 160)).astype("float32")
    for row, flux in fluxes.items():
        data[row] += flux / DETCONF["gain"]["SLOW"][row // 50]
    if cosmic:
        data[20:40, 30:35] = 50000.0
    return fits.HDUList([fits.PrimaryHDU(data, header=fits.Header({"RSPEED": "SLOW"}))])


def measure(*images):
    node = ObjectLight(DETCONF)
    for image in images:
        before = image[0].data.copy()
        assert node(image) is image
        assert numpy.array_equal(image[0].data, before)
    return node.relative_light()


def test_light_between_fibers():
    """The light that moves to other fiber, in the other amplifier, does not change the total"""
    light = measure(make_image({10: 1000, 70: 3000}), make_image({10: 2500, 70: 1500}, cosmic=True))
    assert light == pytest.approx([1, 1], abs=0.01)


def test_light_changes():
    light = measure(make_image({10: 1000}), make_image({10: 1000}), make_image({10: 400}))
    assert light == pytest.approx([1.25, 1.25, 0.5], abs=0.01)


def test_no_light(caplog):
    light = measure(make_image({}), make_image({}))
    assert light is None
    header = fits.Header()
    report_light(header, light)
    assert "do not have enough light" in caplog.text
    assert "HISTORY" not in header


@pytest.mark.parametrize("light, level", [([1.1, 0.9], logging.INFO), ([1.2, 1.2, 0.6], logging.WARNING)])
def test_report(caplog, light, level):
    header = fits.Header()
    with caplog.at_level(logging.INFO):
        report_light(header, numpy.array(light))
    (record,) = caplog.records
    assert record.levelno == level
    assert "relative to the mean" in str(header["HISTORY"])


def test_report_one_image(caplog):
    header = fits.Header()
    with caplog.at_level(logging.INFO):
        report_light(header, numpy.array([1.0]))
    assert not caplog.records
    assert "HISTORY" not in header
