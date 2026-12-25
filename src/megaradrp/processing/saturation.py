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

The scientific and standard star recipes look for the saturated pixels in each
image, before the combination (:class:`SaturationCounter`): the median of
several images hides them. The pixels saturated in the combination are flagged
in the extension ``PIXMASK`` of the RSS (:mod:`megaradrp.processing.pixmask`),
and summarized in the keywords:

- ``SATNPIX``, the number of saturated pixels of the detector;
- ``SATNIMG``, the number of images with more than :data:`FEW_PIXELS`
  saturated pixels;
- ``SATNFIB``, the number of fibers with saturated pixels.
"""

import logging

import numpy
from numina.array.dqflags import DQFlag
from numina.processing import Corrector

from megaradrp.processing.pixmask import PIXMASK_EXTNAME
from megaradrp.processing.trimover import image_gains

_logger = logging.getLogger(__name__)

#: Signal over the bias of a pixel saturated in the converter, in ADU: raw
#: 60000 ADU, minus a bias level of about 2100 ADU
ADC_LEVEL = 58000.0
#: Signal of a pixel that starts to lose charge to its neighbours, in
#: electrons. In the FAST images of the GTC public archive, the charge spreads
#: along the columns with 125000-130000 electrons, and no pixel holds more
#: than ~165000 (H alpha of MWC 349A, 2022-09-15)
FULL_WELL = 120000.0
#: An image with this number of saturated pixels, or less, can have only cosmic
#: rays: in the images of the archive with exposures of 900-2400 s they saturate
#: up to 12 pixels. A saturated star has hundreds or thousands
FEW_PIXELS = 20
#: Combination methods whose result is the one of the median. In the other
#: methods, all the images contribute to the combination
MEDIAN_METHODS = ("median", "mediancr")


def saturation_level(gain):
    """Level of the saturated pixels, in electrons over the bias, with a `gain` in electrons per ADU"""
    return min(ADC_LEVEL * gain, FULL_WELL)


def saturated_pixels(image, gain1, gain2, adu=False):
    """Mask of the saturated pixels of a reduced image

    Parameters
    ----------
    image : numpy.ndarray
        The reduced image, trimmed and in electrons.
    gain1, gain2 : float
        Gains of the amplifiers 1 (lower half of the image) and 2 (upper
        half) used to reduce the image, in electrons per ADU.
    adu : bool, optional
        The image is in ADU, not in electrons.

    Returns
    -------
    numpy.ndarray of bool
    """
    part = image.shape[0] // 2
    mask = numpy.empty(image.shape, dtype=bool)
    unit1, unit2 = (gain1, gain2) if adu else (1.0, 1.0)
    mask[:part] = image[:part] >= saturation_level(gain1) / unit1
    mask[part:] = image[part:] >= saturation_level(gain2) / unit2
    return mask


class SaturationCounter(Corrector):
    """A Node that counts in how many images each pixel is saturated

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
        self.counts = None
        #: number of saturated pixels of each image
        self.npixels = []

    def run(self, img):
        _, gain1, gain2 = image_gains(img, self.detconf)
        mask = saturated_pixels(img[0].data, gain1, gain2, adu=True)
        self.npixels.append(int(numpy.count_nonzero(mask)))
        _logger.debug("%d saturated pixels in image %s", self.npixels[-1], self.get_imgid(img))
        if self.counts is None:
            self.counts = mask.astype("int16")
        else:
            self.counts += mask
        return img

    def combined_mask(self, method):
        """The pixels saturated in the combination of the images with `method`

        In the median, those saturated in at least half of the images; with
        an even number of images, the median is the mean of the two central
        values. In the other methods, those saturated in any image.
        """
        nmin = len(self.npixels) / 2 if method in MEDIAN_METHODS else 1
        return self.counts >= nmin

    def saturated_images(self):
        """Number of images with more than :data:`FEW_PIXELS` saturated pixels"""
        return sum(npix > FEW_PIXELS for npix in self.npixels)

    def write_keywords(self, header, mask):
        """Write the keywords of the combined image, `mask` is its :meth:`combined_mask`"""
        header["SATNPIX"] = (int(numpy.count_nonzero(mask)), "Saturated pixels of the detector")
        header["SATNIMG"] = (self.saturated_images(), f"Images with > {FEW_PIXELS} saturated pixels")


def saturated_rss(rss):
    """The saturated pixels of a RSS, a mask of the shape of its data"""
    if PIXMASK_EXTNAME not in rss:
        return numpy.zeros(rss[0].data.shape, dtype=bool)
    return (rss[PIXMASK_EXTNAME].data & int(DQFlag.SATURATED)) != 0


def report_saturation(rss, nimages, logger=None):
    """Write the keyword SATNFIB of a RSS, and log its saturated fibers and wavelengths

    It is a warning if there are more than :data:`FEW_PIXELS` saturated pixels
    in the detector.

    Parameters
    ----------
    rss : astropy.io.fits.HDUList
        The RSS, calibrated in wavelength.
    nimages : int
        Number of images combined.
    """
    logger = logger or _logger
    hdr = rss[0].header
    saturated = saturated_rss(rss)
    fibids = numpy.flatnonzero(saturated.any(axis=1)) + 1
    hdr["SATNFIB"] = (len(fibids), "Fibers with saturated pixels")
    if len(fibids) == 0:
        if hdr["SATNIMG"] > 0:
            logger.info(
                "%d of %d images are saturated, but not the fibers of the combined image", hdr["SATNIMG"], nimages
            )
        return
    pixels = numpy.flatnonzero(saturated.any(axis=0))
    wl1, wl2 = (hdr["CRVAL1"] + hdr["CDELT1"] * (pix + 1 - hdr["CRPIX1"]) for pix in pixels[[0, -1]])
    npix = hdr["SATNPIX"]
    few = npix <= FEW_PIXELS
    logger.log(
        logging.INFO if few else logging.WARNING,
        "%d saturated pixels in the combined image%s (%d of %d images are saturated): "
        "%d fibers (%s) in %.1f-%.1f, their flux is wrong, see the extension %s",
        npix,
        ", they can be cosmic rays" if few else "",
        hdr["SATNIMG"],
        nimages,
        len(fibids),
        _short_list(fibids),
        wl1,
        wl2,
        PIXMASK_EXTNAME,
    )


def _short_list(values, nmax=10):
    """The first values, separated by commas"""
    text = ", ".join(str(value) for value in values[:nmax])
    return text if len(values) <= nmax else text + ", ..."
