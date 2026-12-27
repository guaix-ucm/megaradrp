#
# Copyright 2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Change of the light of a star between the exposures that are combined

The exposures of a standard star have to be equivalent. If its light changes a
lot between them (clouds, or a star that moves out of the field of view), no
combination gives its flux: the mean has the exposures with little light, and
the median depends on the fibers with light in each exposure. The light that
moves between fibers does not change the total, and it is not a problem for the mean.

:class:`ObjectLight` measures the light of each exposure in the detector, before
the combination, and :func:`report_light` warns if it changes more than
:data:`MAX_LIGHT_CHANGE`. It happens in 4 % of the groups of exposures of standard
stars of the public archive of GTC.
"""

import logging

import numpy
from numina.processing import Corrector

from megaradrp.processing.cosmicrays import row_gains
from megaradrp.processing.trimover import image_gains

_logger = logging.getLogger(__name__)

#: Maximum change of the light between exposures, as a fraction of its mean
MAX_LIGHT_CHANGE = 0.3
#: Minimum signal of the rows with light, in electrons per pixel
MIN_SIGNAL = 5.0
#: Minimum signal of the rows with light, as a fraction of the brightest ones
MIN_RELATIVE_SIGNAL = 0.01
# the signal of a row is the median in each of these blocks of columns: the
# cosmic rays do not change it
NBLOCKS = 8


class ObjectLight(Corrector):
    """A Node that measures the light in the rows of each image

    The images are not changed. They have to be trimmed, with the zero level
    subtracted and in ADU, so this node goes after the correction of the
    overscan and the trimming.

    Parameters
    ----------
    detconf : dict
        Configuration of the detector, with the gains of each readout mode,
        see :func:`megaradrp.processing.trimover.image_gains`.
    """

    def __init__(self, detconf, datamodel=None):
        super().__init__(datamodel=datamodel)
        self.detconf = detconf
        #: signal of each image, in electrons per pixel, with shape (nrows, NBLOCKS)
        self.signals = []

    def run(self, img):
        _, gain1, gain2 = image_gains(img, self.detconf)
        data = img[0].data
        blocks = numpy.array_split(data, NBLOCKS, axis=1)
        signal = numpy.stack([numpy.median(block, axis=1) for block in blocks], axis=1)
        self.signals.append(signal * row_gains(len(data), gain1, gain2))
        return img

    def relative_light(self):
        """Light of each image, relative to their mean

        It is measured in the rows with light in the mean of the images. If
        there are none, the result is None.
        """
        signals = numpy.stack(self.signals)
        level = signals.mean(axis=0).max(axis=1)
        rows = level > max(MIN_SIGNAL, MIN_RELATIVE_SIGNAL * numpy.percentile(level, 99.9))
        if not rows.any():
            return None
        light = signals[:, rows].sum(axis=(1, 2), dtype="float64")
        return light / light.mean()


def report_light(header, light, logger=None):
    """Log the change of the light between the images, and record it in the HISTORY of `header`

    It is a warning if it is over :data:`MAX_LIGHT_CHANGE`.

    Parameters
    ----------
    header : astropy.io.fits.Header
        Header of the combined image.
    light : numpy.ndarray or None
        Light of each image, see :meth:`ObjectLight.relative_light`.
    """
    logger = logger or _logger
    if light is None:
        logger.warning("the images do not have enough light to compare them")
        return
    if len(light) < 2:
        return
    text = ", ".join(f"{value:.2f}" for value in light)
    change = numpy.ptp(light)
    header.add_history(f"Light of each image, relative to the mean: {text}")
    if change > MAX_LIGHT_CHANGE:
        logger.warning(
            "the light of the star changes %.0f %% between the images (%s, relative to the mean): the flux of "
            "their combination is wrong, check the images",
            100 * change,
            text,
        )
    else:
        logger.info("light of the star in each image, relative to the mean: %s", text)
