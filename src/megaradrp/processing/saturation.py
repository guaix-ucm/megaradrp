#
# Copyright 2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Saturated pixels of the reduced images

A pixel is saturated when its signal reaches the maximum of the converter,
65535 ADU, or the charge that a pixel of the detector can hold. In the
``SLOW`` readout mode the converter saturates first, at ~105000 electrons.
In ``FAST`` mode, with a gain twice as large, the detector saturates first.
"""

import numpy

#: Signal over the bias of a pixel saturated in the converter, in ADU: raw
#: 60000 ADU, minus a bias level of about 2100 ADU
ADC_LEVEL = 58000.0
#: Signal of a pixel that starts to lose charge to its neighbours, in
#: electrons. In the FAST images of the GTC public archive, the charge spreads
#: along the columns with 125000-130000 electrons, and no pixel holds more
#: than ~165000 (H alpha of MWC 349A, 2022-09-15)
FULL_WELL = 120000.0


def saturation_level(gain):
    """Level of the saturated pixels, in electrons over the bias, with a `gain` in electrons per ADU"""
    return min(ADC_LEVEL * gain, FULL_WELL)


def saturated_pixels(image, gain1, gain2):
    """Mask of the saturated pixels of a reduced image

    Parameters
    ----------
    image : numpy.ndarray
        The reduced image, trimmed and in electrons.
    gain1, gain2 : float
        Gains of the amplifiers 1 (lower half of the image) and 2 (upper
        half) used to reduce the image, in electrons per ADU.

    Returns
    -------
    numpy.ndarray of bool
    """
    part = image.shape[0] // 2
    mask = numpy.empty(image.shape, dtype=bool)
    mask[:part] = image[:part] >= saturation_level(gain1)
    mask[part:] = image[part:] >= saturation_level(gain2)
    return mask
