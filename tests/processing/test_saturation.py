import logging

import astropy.io.fits as fits
import numpy
import pytest
from numina.array.dqflags import DQFlag

from megaradrp.processing.pixmask import pixmask_hdu
from megaradrp.processing.saturation import ADC_LEVEL, FEW_PIXELS, FULL_WELL, SaturationCounter
from megaradrp.processing.saturation import report_saturation, saturated_pixels, saturated_rss, saturation_level


@pytest.mark.parametrize("gain, level", [(1.76, 1.76 * ADC_LEVEL), (1.63, 1.63 * ADC_LEVEL), (3.70, FULL_WELL)])
def test_saturation_level(gain, level):
    """The converter saturates first in SLOW mode, and the detector in FAST mode"""
    assert saturation_level(gain) == pytest.approx(level)


def test_saturated_pixels():
    """Each half of the image has the level of the gain of its amplifier"""
    # over the level of the amplifier 2, but not of the 1
    image = numpy.full((6, 4), 1.70 * ADC_LEVEL)
    image[0, 1] = 1.77 * ADC_LEVEL
    image[5, 2] = 1.60 * ADC_LEVEL
    mask = saturated_pixels(image, 1.76, 1.63)
    assert mask.dtype == bool
    assert numpy.argwhere(mask[:3]).tolist() == [[0, 1]]
    assert numpy.argwhere(~mask[3:]).tolist() == [[2, 2]]


def test_saturated_pixels_units():
    """The lines of 60000 electrons, 34000 ADU, are not saturated"""
    assert not saturated_pixels(numpy.full((4, 4), 60000.0), 1.76, 1.63).any()


def test_saturated_pixels_adu():
    """The same pixels in ADU and in electrons, in the two readout modes"""
    rng = numpy.random.default_rng(1)
    adu = rng.uniform(20000, 63000, size=(20, 20))
    for gain1, gain2 in [(1.76, 1.63), (3.70, 3.43)]:
        electrons = adu * numpy.repeat([[gain1], [gain2]], 10, axis=0)
        mask = saturated_pixels(adu, gain1, gain2, adu=True)
        assert mask.any() and not mask.all()
        assert numpy.array_equal(mask, saturated_pixels(electrons, gain1, gain2))


DETCONF = {"gain": {"SLOW": [1.76, 1.63], "FAST": [3.70, 3.43]}}


def make_image(saturated=(), rspeed="SLOW", level=60000.0):
    data = numpy.full((10, 40), 100.0, dtype="float32")
    for pixel in saturated:
        data[pixel] = level
    header = fits.Header({"RSPEED": rspeed, "UUID": "410f6ea0-c3df-481c-9820-5cf9e0ed3d91"})
    return fits.HDUList([fits.PrimaryHDU(data, header=header)])


def count(*images):
    counter = SaturationCounter(DETCONF)
    for image in images:
        before = image[0].data.copy()
        assert counter(image) is image
        # the image is not changed
        assert numpy.array_equal(image[0].data, before)
    return counter


@pytest.mark.parametrize(
    "method, nimages, nsaturated, expected",
    [
        ("median", 1, 1, True),
        # the median of two images is their mean
        ("median", 2, 1, True),
        # a cosmic ray in one of three images does not change the median
        ("median", 3, 1, False),
        ("median", 3, 2, True),
        ("median", 4, 1, False),
        ("median", 4, 2, True),
        ("mediancr", 3, 1, False),
        ("mean", 3, 1, True),
        ("sigmaclip", 3, 1, True),
        ("mean", 3, 0, False),
    ],
)
def test_counter_combined_mask(method, nimages, nsaturated, expected):
    images = [make_image([(2, 3)] if idx < nsaturated else []) for idx in range(nimages)]
    mask = count(*images).combined_mask(method)
    assert mask[2, 3] == expected
    assert mask.sum() == expected


def test_counter_readout_mode():
    """In FAST mode the pixels saturate at the full well"""
    level = 1.1 * FULL_WELL / 3.70
    assert count(make_image([(2, 3)], "FAST", level)).npixels == [1]
    assert count(make_image([(2, 3)], "SLOW", level)).npixels == [0]


def test_counter_keywords():
    """The images with a few saturated pixels, as those of the cosmic rays, are not counted"""
    star = [(4, col) for col in range(FEW_PIXELS + 1)]
    counter = count(make_image(star), make_image(star[:3]), make_image(star))
    header = fits.Header()
    counter.write_keywords(header, counter.combined_mask("median"))
    assert header["SATNPIX"] == FEW_PIXELS + 1
    assert header["SATNIMG"] == 2


def make_rss(saturated, satnpix, satnimg):
    hdu = fits.PrimaryHDU(numpy.ones((30, 50)))
    hdu.header.update({"CRPIX1": 1, "CRVAL1": 4000.0, "CDELT1": 2.0, "SATNPIX": satnpix, "SATNIMG": satnimg})
    mask = numpy.zeros((30, 50), dtype=int)
    # other flags are not saturation
    mask[0] = DQFlag.WARM
    mask[saturated] |= DQFlag.SATURATED
    return fits.HDUList([hdu, pixmask_hdu(mask)])


def test_report_saturation(caplog):
    """A warning with the fibers and the wavelengths of the saturated pixels"""
    rss = make_rss((slice(4, 7), slice(10, 21)), 500, 2)
    assert saturated_rss(rss).sum() == 33
    with caplog.at_level(logging.INFO):
        report_saturation(rss, 3)
    (record,) = caplog.records
    assert record.levelno == logging.WARNING
    text = record.getMessage()
    assert "500 saturated pixels" in text
    assert "2 of 3 images" in text
    assert "3 fibers (5, 6, 7) in 4020.0-4040.0" in text
    assert rss[0].header["SATNFIB"] == 3


def test_report_saturation_few(caplog):
    """Without a warning if they can be cosmic rays, silent without saturated pixels"""
    with caplog.at_level(logging.INFO):
        report_saturation(make_rss((4, 10), 3, 0), 1)
        rss = make_rss((slice(0), slice(0)), 0, 0)
        report_saturation(rss, 1)
    (record,) = caplog.records
    assert record.levelno == logging.INFO
    assert "cosmic rays" in record.getMessage()
    assert rss[0].header["SATNFIB"] == 0


def test_report_saturation_hidden(caplog):
    """The combination, a median, is not saturated"""
    with caplog.at_level(logging.INFO):
        report_saturation(make_rss((slice(0), slice(0)), 0, 1), 3)
    assert "1 of 3 images are saturated, but not the fibers" in caplog.text


def test_report_saturation_many_fibers(caplog):
    report_saturation(make_rss((slice(0, 20), 10), 100, 1), 1)
    assert "20 fibers (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, ...)" in caplog.text


def test_saturated_rss_without_mask():
    """The RSS made before the mask"""
    rss = fits.HDUList([fits.PrimaryHDU(numpy.ones((3, 5)))])
    assert not saturated_rss(rss).any()
