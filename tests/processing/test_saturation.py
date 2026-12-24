import numpy
import pytest

from megaradrp.processing.saturation import ADC_LEVEL, FULL_WELL, saturated_pixels, saturation_level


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
