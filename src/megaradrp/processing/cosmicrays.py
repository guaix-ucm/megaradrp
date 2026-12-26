#
# Copyright 2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Mean of several exposures without their cosmic rays

The median of three exposures removes the cosmic rays, but its noise is 16 %
larger than the noise of their mean. :class:`CosmicRayMean` looks for the cosmic
rays of each exposure and computes the mean with the other pixels.

A pixel of an exposure has a cosmic ray if its signal is larger than the signal
in the other exposures (:func:`find_cosmic_rays`). Two effects have to be told
apart from the cosmic rays, since the light of an object in a fiber changes with
the seeing and the pointing:

- the changes of the spectrum of the fiber: each row of the exposures is scaled
  with its running median (:func:`row_scales`), and so is its noise;
- the changes of a line with respect to the continuum, and the small shifts of
  the image: a candidate has to stand out also after scaling the signal of the
  other exposures to the pixels around it, and over the change expected by a
  shift of :data:`SHIFT` pixels.

The cosmic rays are found also if they hit the same pixel in two of three
exposures, or in half of them if there are more. The pixels whose value comes from
only one exposure are flagged as ``COSMIC`` in the extension ``PIXMASK`` of the
RSS (:mod:`megaradrp.processing.pixmask`): another cosmic ray there can not be found.

The number of pixels with cosmic rays grows with the exposure time
(:func:`typical_number`). If an image has many more, over :func:`maximum_number`,
the images are not equivalent: an object that is in other fibers, a large change of
its flux or a different level of the first rows read. The masks are not reliable, so
the images are combined with the median, with a warning. It is rare, less than 0.5 %
of the groups of images of the public archive.

The scientific and standard star recipes use it with ``method: meancr_auto``. The
other methods without cosmic rays (``meancr``, ``meancrt``, ``mediancr``) need the
masks computed before by the recipe ``MegaraCrDetection``, with
:mod:`numina.array.crmasks`.

The cosmic rays belong to the raw image, so they can be found only once:
:func:`cosmic_ray_masks` returns the mask of each image, without combining them.
The script ``megaradrp-crmasks`` saves them (:mod:`megaradrp.tools.crmasks`).
"""

import numpy
from numina.array import combine
from scipy.ndimage import binary_dilation, median_filter, uniform_filter1d

from megaradrp.processing.saturation import saturated_pixels

#: Name of this combination method in the recipes
METHOD_NAME = "meancr_auto"
#: Readout noise, in electrons
READOUT_NOISE = 3.4
#: Excess over the other exposures of a cosmic ray, in units of its noise
NSIGMA = 6.0
#: Minimum excess of a cosmic ray, as a fraction of the signal of the other exposures
MIN_FRACTION = 0.25
#: Shift between the exposures that is not taken as a cosmic ray, in pixels
SHIFT = 0.3
#: Excess of the pixels around a cosmic ray that are also masked, in units of its noise
NSIGMA_BORDER = 2.5
#: Maximum change of a line between exposures that is not taken as a cosmic ray
MAX_LINE_RATIO = 2.0
#: Typical number of pixels with cosmic rays: the ones of an image without exposure
#: time (its readout), and the ones added by each second. Measured in 260 groups of
#: images of the public archive of GTC, with all the VPH and exposures of 1-1800 s
TYPICAL_PIXELS = (1000.0, 38.0)
#: Maximum number of pixels with cosmic rays, relative to the typical one
MAX_TYPICAL_RATIO = 2.5
# columns of the running median of the rows
SCALE_COLUMNS = 101
# signal added to the running medians, in electrons: without signal, the scale is 1
SCALE_LEVEL = 10.0
# half side of the box around a candidate
HALF_BOX = 2
# pixels with signal in the box needed to measure the change of a line
MIN_BOX_PIXELS = 6
# the images are processed in blocks of rows, to use less memory
BLOCK_ROWS = 514


def row_scales(images):
    """Level of each image along each row, relative to the mean of the images

    Parameters
    ----------
    images : numpy.ndarray
        Images in electrons, with shape (nimages, nrows, ncols).

    Returns
    -------
    scales : numpy.ndarray
        Its shape is the one of `images`, and its mean in the first axis is 1.
    level : numpy.ndarray
        Mean level of the images, in electrons, with shape (nrows, ncols).
    """
    step = 4
    size = SCALE_COLUMNS // step
    levels = numpy.empty_like(images)
    for level, image in zip(levels, images):
        smooth = uniform_filter1d(median_filter(image[:, ::step], size=(1, size)), 5, axis=1)
        level[:] = numpy.repeat(smooth, step, axis=1)[:, : image.shape[1]]
    levels = numpy.clip(levels, 0, None) + SCALE_LEVEL
    mean = levels.mean(axis=0)
    return levels / mean, mean - SCALE_LEVEL


def _boxes(image, rows, cols):
    """The pixels in the box around each position, shape (npositions, side, side)"""
    padded = numpy.pad(image, HALF_BOX, mode="reflect")
    delta = numpy.arange(2 * HALF_BOX + 1)
    return padded[rows[:, None, None] + delta[:, None], cols[:, None, None] + delta]


def find_cosmic_rays(images, scales, level, rnoise=READOUT_NOISE):
    """Mask of the cosmic rays of each image

    The noise of an image grows when it is scaled: in a fiber that has little light
    in one of the images, it is much larger in that one.

    Parameters
    ----------
    images : numpy.ndarray
        At least two equivalent images, in electrons, scaled to the same level,
        with shape (nimages, nrows, ncols).
    scales, level : numpy.ndarray
        Level of each image, and mean level of all, see :func:`row_scales`.
    rnoise : float, optional
        Readout noise, in electrons.

    Returns
    -------
    numpy.ndarray of bool
    """
    nimages = len(images)
    masks = numpy.zeros(images.shape, dtype=bool)
    # the variance of the image without its Poisson noise, and the factor of the latter
    readout, poisson = (rnoise / scales) ** 2, 1 / scales
    # the other images can have cosmic rays in the same pixel
    nth = (nimages - 2) // 2
    order = numpy.argpartition(images, (nth, nth + 1), axis=0)[nth : nth + 2]
    lower = numpy.take_along_axis(images, order[:1], axis=0)[0]
    for idx, image in enumerate(images):
        # the lower median of the other images: without this one, the value of its
        # place in the order is the next if this image is not over it
        other = numpy.where(image > lower, order[0], order[1])[numpy.newaxis]
        base = numpy.take_along_axis(images, other, axis=0)[0]
        signal = numpy.clip(base, 0, None)
        # the lowest value is often low by its noise, the level of the row is not
        variance = numpy.maximum(signal, level) * (poisson[idx] + numpy.take_along_axis(poisson, other, axis=0)[0])
        variance += readout[idx] + numpy.take_along_axis(readout, other, axis=0)[0]
        excess = image - base
        rows, cols = numpy.nonzero(excess > numpy.hypot(NSIGMA * numpy.sqrt(variance), MIN_FRACTION * signal))
        if len(rows) == 0:
            continue
        # the change of the pixels around the candidate, only where they have signal
        around = _boxes(signal, rows, cols)
        with_signal = around > 10 * rnoise
        ratios = numpy.where(with_signal, _boxes(image, rows, cols) / numpy.maximum(around, 1), numpy.nan)
        ratios[numpy.count_nonzero(with_signal, axis=(1, 2)) < MIN_BOX_PIXELS] = 1
        ratio = numpy.clip(numpy.nanmedian(ratios, axis=(1, 2)), 1, MAX_LINE_RATIO)
        inner = around[:, HALF_BOX - 1 : HALF_BOX + 2, HALF_BOX - 1 : HALF_BOX + 2]
        value = signal[rows, cols]
        shifted = SHIFT * (inner.max(axis=(1, 2)) - value)
        limit = numpy.sqrt(NSIGMA**2 * variance[rows, cols] + (MIN_FRACTION * value) ** 2 + shifted**2)
        good = image[rows, cols] - ratio * base[rows, cols] > ratio * limit
        mask = masks[idx]
        mask[rows[good], cols[good]] = True
        border = binary_dilation(mask, structure=numpy.ones((3, 3)))
        mask |= border & (excess > numpy.hypot(NSIGMA_BORDER * numpy.sqrt(variance), MIN_FRACTION * signal))
    return masks


def _scaled_blocks(arrays, gain1, gain2):
    """The images in blocks of rows, in electrons and scaled to the same level

    For each block, it yields its rows; the scaled images, their scales and their mean
    level, with :data:`HALF_BOX` rows more at each side, if they exist; and the rows
    of the block in them.
    """
    nrows = arrays[0].shape[0]
    gain = row_gains(nrows, gain1, gain2)
    for start in range(0, nrows, BLOCK_ROWS):
        stop = min(start + BLOCK_ROWS, nrows)
        first, last = max(start - HALF_BOX, 0), min(stop + HALF_BOX, nrows)
        images = numpy.stack([array[first:last] for array in arrays]).astype("float32") * gain[first:last]
        scales, level = row_scales(images)
        images /= scales
        yield slice(start, stop), images, scales, level, slice(start - first, stop - first)


def row_gains(nrows, gain1, gain2):
    """Gain of each row of a trimmed image, with shape (nrows, 1)"""
    return numpy.where(numpy.arange(nrows) < nrows // 2, gain1, gain2).astype("float32")[:, numpy.newaxis]


def cosmic_ray_masks(arrays, gain1, gain2, rnoise=READOUT_NOISE):
    """Mask of the cosmic rays of each image, the same that :class:`CosmicRayMean` uses

    Parameters
    ----------
    arrays : list of numpy.ndarray
        At least two equivalent images, trimmed, over the bias and in ADU.
    gain1, gain2 : float
        Gains of the amplifiers 1 (lower half of the image) and 2 (upper
        half), in electrons per ADU.
    rnoise : float, optional
        Readout noise, in electrons.

    Returns
    -------
    numpy.ndarray of bool
        Its shape is (nimages, nrows, ncols).
    """
    if len(arrays) < 2:
        raise ValueError("at least two images are needed to find their cosmic rays")
    masks = numpy.zeros((len(arrays),) + arrays[0].shape, dtype=bool)
    for rows, images, scales, level, block in _scaled_blocks(arrays, gain1, gain2):
        masks[:, rows] = find_cosmic_rays(images, scales, level, rnoise)[:, block]
    return masks


def typical_number(exptime):
    """Typical number of pixels with cosmic rays in an image of `exptime` seconds, see :data:`TYPICAL_PIXELS`"""
    zero, rate = TYPICAL_PIXELS
    return zero + rate * exptime


def maximum_number(exptime):
    """Number of pixels with cosmic rays over which the mask of an image of `exptime` seconds is not reliable"""
    return MAX_TYPICAL_RATIO * typical_number(exptime)


def masked_mean(images, scales, masks):
    """Mean of the images without the masked pixels

    Parameters
    ----------
    images : numpy.ndarray
        Images scaled to the same level, with shape (nimages, nrows, ncols).
    scales : numpy.ndarray
        Level of each image, see :func:`row_scales`.
    masks : numpy.ndarray of bool
        True in the pixels that are not used.

    Returns
    -------
    mean, variance, number : numpy.ndarray
        The mean of the images without the scales, where a masked pixel has the
        mean of the others in its place, or the minimum if all are masked; the
        variance of the values used, and their number.
    """
    number = len(images) - numpy.count_nonzero(masks, axis=0)
    some = numpy.maximum(number, 1)
    level = numpy.where(number > 0, numpy.where(masks, 0, images).sum(axis=0) / some, images.min(axis=0))
    mean = (numpy.where(masks, level, images) * scales).mean(axis=0)
    variance = numpy.where(masks, 0, (images - level) ** 2).sum(axis=0) / numpy.maximum(number - 1, 1)
    return mean, variance, number


class CosmicRayMean:
    """Mean of several equivalent images without their cosmic rays

    It is a combination method, as those of :mod:`numina.array.combine`. A
    pixel masked in an image takes the mean of the other images, scaled to the
    level of the image. If it is masked in all the images, it takes the minimum.
    With only one image, no cosmic rays are found.

    If the masks are not `reliable`, the result is the median of the images.

    Parameters
    ----------
    gain1, gain2 : float
        Gains of the amplifiers 1 (lower half of the image) and 2 (upper
        half), in electrons per ADU. The images are in ADU.
    rnoise : float, optional
        Readout noise, in electrons.
    limits : list of float, optional
        Maximum number of pixels masked in each image, see
        :func:`maximum_number`. By default there is no limit.

    Attributes
    ----------
    counts : list of int
        Number of pixels masked in each image.
    reliable : bool
        False if any of the images has more pixels masked than its limit. Then
        the masks are not used, and `repaired` and `saturated` are None.
    repaired : numpy.ndarray of bool
        The pixels masked in some image whose value comes from only one: the
        cosmic rays of that one, if any, can not be found.
    saturated : numpy.ndarray of bool
        The pixels saturated in any of the images where they are not masked.
    """

    def __init__(self, gain1, gain2, rnoise=READOUT_NOISE, limits=None):
        # the name of the function, for the HISTORY of the image
        self.__name__ = METHOD_NAME
        self.gains = gain1, gain2
        self.rnoise = rnoise
        self.limits = limits
        self.counts = []
        self.reliable = True
        self.repaired = None
        self.saturated = None

    def __call__(self, arrays, dtype="float32"):
        shape = arrays[0].shape
        result = numpy.empty((3,) + shape, dtype=dtype)
        masks = numpy.zeros((len(arrays),) + shape, dtype=bool)
        gain = row_gains(shape[0], *self.gains)
        for rows, images, scales, level, block in _scaled_blocks(arrays, *self.gains):
            if len(arrays) > 1:
                masks[:, rows] = find_cosmic_rays(images, scales, level, self.rnoise)[:, block]
            combined = masked_mean(images[:, block], scales[:, block], masks[:, rows])
            result[0, rows] = combined[0] / gain[rows]
            result[1, rows] = combined[1] / gain[rows] ** 2
            result[2, rows] = combined[2]
        self.counts = numpy.count_nonzero(masks, axis=(1, 2)).tolist()
        if self.limits is not None:
            self.reliable = all(count <= limit for count, limit in zip(self.counts, self.limits, strict=True))
        if not self.reliable:
            self.__name__ = combine.median.__name__
            return combine.median(arrays, dtype=dtype)
        self.repaired = masks.any(axis=0) & (numpy.count_nonzero(masks, axis=0) >= len(arrays) - 1)
        self.saturated = numpy.zeros(shape, dtype=bool)
        for array, mask in zip(arrays, masks):
            self.saturated |= saturated_pixels(array, *self.gains, adu=True) & ~mask
        return result
