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
  with the running median of its ratio to the mean of all (:func:`row_scales`), and so is
  its noise;
- the changes of a line with respect to the continuum, and the small shifts of
  the image: a candidate has to stand out also after scaling the signal of the
  other exposures to the pixels around it, and over the change expected by a
  shift of :data:`SHIFT` pixels.

The candidate has to be over 25 % of the signal, too much for the peaks of the
bright lines and stars: with 30000 electrons it is 7500, and the noise would allow
1500. In the pixels with more than :data:`BRIGHT_SIGNAL` electrons, the signal of
the other exposures is fitted to the pixels around the candidate, with a scale, a
shift in both axes and a change of the shape of the image of the fiber
(:func:`local_fit`). What the fit does not explain is compared with the noise.

The saturated pixels of an exposure are not used either, if there is another one
without saturation or cosmic rays in the pixel. All this is done in the images of the
detector, before combining them and extracting the spectra.

The exposure that saturates is the one with more light in the fiber. The mean of the
others alone would be lower than the mean of all in the pixels around, a false step in
the spectrum. So a saturated pixel takes the signal of the others multiplied by the
ratio of light between the exposures, the same scale used to find the cosmic rays:

- with a few saturated pixels, the scale is the one measured in the other pixels
  around;
- where more than half of the pixels are saturated, in long saturated segments of the row,
  the ratio can not be measured. It is interpolated along the row between the columns
  at both sides, since it changes slowly with the column. Only this ratio is
  interpolated, never the signal of the pixels;
- if less than 5 % of the columns of the row can be used (:data:`MIN_GOOD_COLUMNS`),
  the saturated pixels are used and flagged as ``SATURATED``.

The cosmic rays are found also if they hit the same pixel in two of three
exposures, or in half of them if there are more. The pixels whose value comes from
only one exposure are flagged as ``COSMIC`` in the extension ``PIXMASK`` of the
RSS (:mod:`megaradrp.processing.pixmask`): another cosmic ray there can not be found.

The number of pixels with cosmic rays grows with the exposure time
(:func:`typical_number`). If an image has many more, over :func:`maximum_number`,
the images are not equivalent: an object that is in other fibers, or a large change of
its flux. The masks are not reliable, so the images are combined with the median, with a
warning. It is rare, less than 0.5 % of the groups of images of the public archive.

In some images the first rows read, at the borders of the detector, have a level under
zero. The same rows of the other images look like cosmic rays, up to hundreds of thousands
of pixels, but there are no fibers in them. They are found with their level, since the
light can not be negative (:func:`negative_rows`), and they do not count in the number of
pixels. If there are many (:data:`MAX_NEGATIVE_ROWS`), the image is damaged, and the masks
are not reliable either.

It is the default method of the standard star recipes: the median loses light of a
star that moves between the exposures. The scientific recipes use it with
``method: meancr_auto``. The other methods without cosmic rays (``meancr``,
``meancrt``, ``mediancr``) need the masks computed before by the recipe
``MegaraCrDetection``, with :mod:`numina.array.crmasks`.

The cosmic rays belong to the raw image, so they can be found only once:
:func:`cosmic_ray_masks` returns the mask of each image, without combining them.
The script ``megaradrp-crmasks`` saves them (:mod:`megaradrp.tools.crmasks`).

The masks are only valid for the images they were computed with. The files of masks have
the UUID of these images, and the recipes check them before the combination
(:func:`check_masks_images`).
"""

import numpy
from numina.array import combine
from numina.exceptions import RecipeError
from scipy.ndimage import binary_dilation, maximum_filter, median_filter, uniform_filter1d

from megaradrp.processing.saturation import saturation_level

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
#: Median of a row under which its level is wrong, in electrons
NEGATIVE_LEVEL = -5.0
#: Maximum fraction of rows with a negative level in a group of images
MAX_NEGATIVE_ROWS = 0.05
# columns of the running median of the rows
SCALE_COLUMNS = 101
# columns of the running median measured, one of each SCALE_STEP
SCALE_STEP = 4
#: Minimum fraction of the columns of a row without saturation to interpolate its scales
MIN_GOOD_COLUMNS = 0.05
# signal added to the images to measure their ratios, in electrons: without signal, the scale is 1
SCALE_LEVEL = 10.0
# maximum fraction of saturated pixels in the columns of the running median
MAX_SATURATED = 0.5
# half side of the box around a candidate
HALF_BOX = 2
# pixels with signal in the box needed to measure the change of a line
MIN_BOX_PIXELS = 6
#: Signal where the other exposures are fitted to the pixels around a candidate, in
#: electrons. With less signal the simple comparison finds more cosmic rays
BRIGHT_SIGNAL = 3000.0
#: Minimum excess of a cosmic ray over the local fit, as a fraction of the signal
MIN_FIT_FRACTION = 0.02
#: Expected size of the terms of the local fit: change of the scale, shift in pixels,
#: and change of the shape in pixels**2
FIT_PRIOR = (0.7, 0.5, 0.5)
# half sides of the box of the local fit, in rows and columns
FIT_BOX = (1, 4)
# pixels over the fit that are not used in the next iteration, in units of its noise
FIT_CLIP = 3.0
FIT_ITERATIONS = 4
# number of candidates that are fitted together
FIT_CHUNK = 50000
# the images are processed in blocks of rows, to use less memory
BLOCK_ROWS = 514
# rows added at both sides of a block, the ones needed by the boxes and the derivatives
MARGIN_ROWS = 6


def row_scales(images, limit=numpy.inf):
    """Level of each image along each row, relative to the mean of the images

    It is the running median of the ratio between the image and the mean of all. The ratio of
    the medians would not be valid near a line that fills half of the columns: the median is then
    in the wing of the line, and a cosmic ray or the noise change it a lot.

    Parameters
    ----------
    images : numpy.ndarray
        Images in electrons, with shape (nimages, nrows, ncols).
    limit : float or numpy.ndarray, optional
        Signal of the saturated pixels, a number or with shape (nrows, 1). They are not
        used. Where they are more than half of the pixels of the running median, the scales
        are interpolated along the row. The images are not changed.

    Returns
    -------
    scales : numpy.ndarray
        Its shape is the one of `images`, and its mean in the first axis is 1.
    level : numpy.ndarray
        Mean level of the images, in electrons, with shape (nrows, ncols).
    measured : numpy.ndarray of bool
        False in the rows without enough columns to interpolate the scales, with
        shape (nrows,).
    """
    size = SCALE_COLUMNS // SCALE_STEP
    sample = images[:, :, ::SCALE_STEP]
    mean = sample.mean(axis=0)
    level = numpy.clip(uniform_filter1d(median_filter(mean, size=(1, size)), 5, axis=1), 0, None)
    ratios = numpy.clip(sample + SCALE_LEVEL, 1, None) / numpy.clip(mean + SCALE_LEVEL, 1, None)
    # the saturated pixels do not count in the median: half of them are over any value, and half under it
    saturated = (sample >= limit).any(axis=0)
    unused = numpy.where(numpy.arange(sample.shape[2]) % 2, numpy.inf, -numpy.inf)
    medians = numpy.stack([median_filter(numpy.where(saturated, unused, ratio), size=(1, size)) for ratio in ratios])
    bad = uniform_filter1d(saturated.astype("float32"), size, axis=1) > MAX_SATURATED
    # if there are too many, their ratio is better than nothing: it is the one of the rows that are not measured
    rows = bad.any(axis=1)
    for median, ratio in zip(medians, ratios):
        median[rows] = numpy.where(bad[rows], median_filter(ratio[rows], size=(1, size)), median[rows])
    # the columns whose mean has any of them are interpolated too
    bad = binary_dilation(bad, structure=numpy.ones((1, 5)))
    scales = uniform_filter1d(medians, 5, axis=2)
    scales /= scales.mean(axis=0)
    measured = numpy.count_nonzero(bad, axis=1) <= (1 - MIN_GOOD_COLUMNS) * bad.shape[1]
    columns = numpy.arange(bad.shape[1])
    for row in numpy.flatnonzero(bad.any(axis=1) & measured):
        good = ~bad[row]
        for scale in scales[:, row]:
            scale[~good] = numpy.interp(columns[~good], columns[good], scale[good])
    ncols = images.shape[2]
    scales = numpy.repeat(scales, SCALE_STEP, axis=2)[:, :, :ncols]
    return scales, numpy.repeat(level, SCALE_STEP, axis=1)[:, :ncols], measured


def _boxes(image, rows, cols, half=(HALF_BOX, HALF_BOX)):
    """The pixels in the box around each position, shape (npositions, nrows, ncols)"""
    rows = rows[:, None, None] + numpy.arange(-half[0], half[0] + 1)[:, None]
    cols = cols[:, None, None] + numpy.arange(-half[1], half[1] + 1)
    # the pixels out of the image are the reflected ones
    rows, cols = (numpy.where(x > n - 1, 2 * (n - 1) - x, numpy.abs(x)) for x, n in zip((rows, cols), image.shape))
    return image[rows, cols]


def local_fit(image, signal, variance, rows, cols, mask=None):
    """Fit the signal of other images to the pixels around some positions

    The light in a fiber, its position in the detector and the shape of its image
    change a little between exposures. The image is fitted with the signal and its first
    and second derivatives, in a box of 3 rows and 9 columns. The fit does not use
    the pixel, its four neighbours and the pixels far over the fit, that
    can have the same cosmic ray. The terms are limited by their expected size,
    :data:`FIT_PRIOR`.

    Parameters
    ----------
    image, signal, variance : numpy.ndarray
        The image, the signal of the others and the variance of their difference, in
        electrons, with shape (nrows, ncols).
    rows, cols : numpy.ndarray of int
        Positions of the pixels.
    mask : numpy.ndarray of bool, optional
        Pixels that are not used in the fits.

    Returns
    -------
    model : numpy.ndarray
        Signal expected in the image in each position.
    noise : numpy.ndarray
        Noise of the difference between the image and the model. It is larger if the
        fit does not explain the pixels around.
    """
    if len(rows) == 0:
        return numpy.zeros(0), numpy.zeros(0)
    drow, dcol = numpy.gradient(signal)
    terms = (
        signal,
        dcol,
        drow,
        numpy.gradient(dcol, axis=1),
        numpy.gradient(drow, axis=0),
        numpy.gradient(dcol, axis=0),
    )
    prior = numpy.repeat(FIT_PRIOR, (1, 2, 3)) ** -2.0
    side = 2 * FIT_BOX[0] + 1, 2 * FIT_BOX[1] + 1
    used = numpy.ones(side, dtype=bool)
    used[FIT_BOX[0], FIT_BOX[1] - 1 : FIT_BOX[1] + 2] = False
    used[FIT_BOX[0] - 1 : FIT_BOX[0] + 2, FIT_BOX[1]] = False
    used, center = used.ravel(), used.size // 2
    model, noise = numpy.empty(len(rows)), numpy.empty(len(rows))
    for start in range(0, len(rows), FIT_CHUNK):
        chunk = slice(start, start + FIT_CHUNK)
        position = rows[chunk], cols[chunk]
        npos = len(position[0])

        def around(array):
            return _boxes(array, *position, half=FIT_BOX).reshape(npos, -1)

        matrix = numpy.stack([around(term) for term in terms], axis=-1).astype(float)
        # the scale is measured as its difference to 1
        values = around(image) - matrix[..., 0]
        weights = numpy.where(used, 1 / around(variance), 0)
        if mask is not None:
            weights[around(mask)] = 0
        current = weights
        for iteration in range(FIT_ITERATIONS):
            weighted = matrix * current[..., None]
            normal = numpy.einsum("nki,nkj->nij", weighted, matrix) + numpy.diag(prior)
            coeffs = numpy.linalg.solve(normal, numpy.einsum("nki,nk->ni", weighted, values)[..., None])[..., 0]
            residual = values - numpy.einsum("nki,ni->nk", matrix, coeffs)
            freedom = numpy.maximum(numpy.count_nonzero(current, axis=1) - len(prior), 3)
            chi = numpy.maximum(numpy.sqrt((current * residual**2).sum(axis=1) / freedom), 1)
            if iteration < FIT_ITERATIONS - 1:
                limit = FIT_CLIP * numpy.minimum(chi, 3)
                current = numpy.where(residual * numpy.sqrt(weights) > limit[:, None], 0, weights)
        # the noise of the pixel, larger if the scale is over 1, and the error of the fit
        point = matrix[:, center]
        error = numpy.einsum("ni,ni->n", point, numpy.linalg.solve(normal, point[..., None])[..., 0])
        model[chunk] = image[position] - residual[:, center]
        factor = numpy.maximum(model[chunk] / numpy.maximum(signal[position], 1), 1)
        noise[chunk] = chi * numpy.sqrt(variance[position] * factor + error)
    return model, noise


def _over_local_fit(image, signal, variance, candidates, nsigma, mask=None):
    """Positions of the candidates that stand out over the local fit, see :func:`local_fit`"""
    excess = image - signal
    limit = numpy.hypot(nsigma * numpy.sqrt(variance), MIN_FIT_FRACTION * signal)
    rows, cols = numpy.nonzero(candidates & (excess > limit))
    model, noise = local_fit(image, signal, variance, rows, cols, mask)
    good = image[rows, cols] - model > numpy.hypot(nsigma * noise, MIN_FIT_FRACTION * numpy.maximum(model, 0))
    return rows[good], cols[good]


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
        mask = masks[idx]
        # also the pixels at the border of a bright line, where a small shift is a large change
        bright = maximum_filter(signal, size=3) >= BRIGHT_SIGNAL
        mask[_over_local_fit(image, signal, variance, bright, NSIGMA)] = True
        limit = numpy.hypot(NSIGMA * numpy.sqrt(variance), MIN_FRACTION * signal)
        rows, cols = numpy.nonzero(~bright & (excess > limit))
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
        mask[rows[good], cols[good]] = True
        if not mask.any():
            continue
        border = binary_dilation(mask, structure=numpy.ones((3, 3))) & ~mask
        over = _over_local_fit(image, signal, variance, border & bright, NSIGMA_BORDER, mask)
        limit = numpy.hypot(NSIGMA_BORDER * numpy.sqrt(variance), MIN_FRACTION * signal)
        mask |= border & ~bright & (excess > limit)
        mask[over] = True
    return masks


def _masked_blocks(arrays, gain1, gain2, rnoise):
    """The images in blocks of rows, in electrons and scaled to the same level, and their masks

    For each block, it yields its rows; the scaled images and their scales; the masks
    of the cosmic rays; the masks of the saturated pixels; and the rows where the
    saturated pixels can be replaced with the other images.
    """
    nrows = arrays[0].shape[0]
    gain = row_gains(nrows, gain1, gain2)
    limit = row_values(nrows, saturation_level(gain1), saturation_level(gain2))
    for start in range(0, nrows, BLOCK_ROWS):
        stop = min(start + BLOCK_ROWS, nrows)
        first, last = max(start - MARGIN_ROWS, 0), min(stop + MARGIN_ROWS, nrows)
        images = numpy.stack([array[first:last] for array in arrays]).astype("float32") * gain[first:last]
        saturated = images >= limit[first:last]
        scales, level, measured = row_scales(images, limit[first:last])
        images /= scales
        if len(images) > 1:
            masks = find_cosmic_rays(images, scales, level, rnoise)
            # the signal over other image where the star is saturated is not a cosmic ray
            for idx in numpy.flatnonzero(saturated.any(axis=(1, 2))):
                masks &= ~(saturated[idx] & (images[idx] < images))
        else:
            masks = numpy.zeros(images.shape, dtype=bool)
        block = slice(start - first, stop - first)
        yield (slice(start, stop),) + tuple(x[:, block] for x in (images, scales, masks, saturated)) + (
            measured[block],
        )


def row_values(nrows, value1, value2):
    """A value of each amplifier in the rows of a trimmed image, with shape (nrows, 1)"""
    return numpy.where(numpy.arange(nrows) < nrows // 2, value1, value2).astype("float32")[:, numpy.newaxis]


def row_gains(nrows, gain1, gain2):
    """Gain of each row of a trimmed image, with shape (nrows, 1)"""
    return row_values(nrows, gain1, gain2)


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
    for rows, _, _, cosmic, _, _ in _masked_blocks(arrays, gain1, gain2, rnoise):
        masks[:, rows] = cosmic
    return masks


def typical_number(exptime):
    """Typical number of pixels with cosmic rays in an image of `exptime` seconds, see :data:`TYPICAL_PIXELS`"""
    zero, rate = TYPICAL_PIXELS
    return zero + rate * exptime


def maximum_number(exptime):
    """Number of pixels with cosmic rays over which the mask of an image of `exptime` seconds is not reliable"""
    return MAX_TYPICAL_RATIO * typical_number(exptime)


def negative_rows(arrays, gain1, gain2):
    """Rows whose level is negative in any of the images, under :data:`NEGATIVE_LEVEL`

    Parameters
    ----------
    arrays : list of numpy.ndarray
        Images, trimmed, over the bias and in ADU.
    gain1, gain2 : float
        Gains of the amplifiers 1 (lower half of the image) and 2 (upper
        half), in electrons per ADU.

    Returns
    -------
    numpy.ndarray of bool
        Its shape is (nrows,).
    """
    level = NEGATIVE_LEVEL / row_gains(arrays[0].shape[0], gain1, gain2)[:, 0]
    return numpy.any([numpy.median(array[:, ::SCALE_STEP], axis=1) < level for array in arrays], axis=0)


def too_many_negative_rows(rows):
    """True if the fraction of `rows` with a negative level is over :data:`MAX_NEGATIVE_ROWS`"""
    return bool(numpy.mean(rows) > MAX_NEGATIVE_ROWS)


def masks_images(hdul):
    """UUIDs of the raw images of a file of masks, in the order of the masks

    They are in the keyword ``IMGUUID`` of each mask (``megaradrp-crmasks``), or in the
    ``HISTORY`` (``MegaraCrDetection``), after the line that separates the images.

    Returns
    -------
    list of str
        Empty if the file does not have the UUIDs, as the masks made with other programs.
    """
    masks = [hdu for hdu in hdul if hdu.name.startswith("CRMASK")]
    ids = [hdu.header.get("IMGUUID") for hdu in masks]
    if ids and None not in ids:
        return ids
    history = list(hdul[0].header.get("HISTORY", []))
    return [
        line.removeprefix("Image ").strip()
        for before, line in zip(history, history[1:])
        if before == "---" and line.startswith("Image ")
    ]


def check_masks_images(hdul, images, logger):
    """Check that the masks in `hdul` are of the images that are combined

    Parameters
    ----------
    hdul : astropy.io.fits.HDUList
        The masks of cosmic rays.
    images : list of str
        UUIDs of the raw images, in the order of the combination.
    logger : logging.Logger
        For the warning if the masks do not have the UUIDs of their images.

    Raises
    ------
    RecipeError
        If the masks are of other images, or of the same ones in other order.
    """
    name = hdul[0].header.get("UUID", "without UUID")
    expected = masks_images(hdul)
    if not expected:
        number = sum(hdu.name.startswith("CRMASK") for hdu in hdul)
        if number and number != len(images):
            raise RecipeError(f"the crmasks {name} are of {number} images, but {len(images)} are combined")
        logger.warning(
            "the crmasks %s do not have the UUID of their images: check that they are the images combined, "
            "in the same order",
            name,
        )
        return
    if expected == images:
        return
    if sorted(expected) == sorted(str(image) for image in images):
        reason = "are of the same images in other order"
    else:
        reason = "are of other images"
    raise RecipeError(
        f"the crmasks {name} {reason}: the masks are of {', '.join(expected)}, "
        f"the images combined are {', '.join(str(image) for image in images)}"
    )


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
    With only one image, no cosmic rays are found. The saturated pixels are masked
    too, if there is any other image to replace them.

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
        Number of pixels masked in each image, without the rows with a negative level.
    negative : int
        Number of rows with a negative level in some image, see :func:`negative_rows`.
    damaged : bool
        True if there are too many rows with a negative level, see
        :func:`too_many_negative_rows`.
    reliable : bool
        With `limits`, False if any of the images has more pixels masked than its limit,
        or if they are `damaged`. Then the masks are not used, and `repaired` and
        `saturated` are None.
    replaced : int
        Number of saturated pixels of the images that are not used.
    repaired : numpy.ndarray of bool
        The pixels masked in some image whose value comes from only one: the
        cosmic rays of that one, if any, can not be found.
    saturated : numpy.ndarray of bool
        The pixels with the signal of a saturated image, because there is no other.
    """

    def __init__(self, gain1, gain2, rnoise=READOUT_NOISE, limits=None):
        # the name of the function, for the HISTORY of the image
        self.__name__ = METHOD_NAME
        self.gains = gain1, gain2
        self.rnoise = rnoise
        self.limits = limits
        self.counts = []
        self.negative = 0
        self.damaged = False
        self.reliable = True
        self.replaced = 0
        self.repaired = None
        self.saturated = None

    def __call__(self, arrays, dtype="float32"):
        shape = arrays[0].shape
        result = numpy.empty((3,) + shape, dtype=dtype)
        gain = row_gains(shape[0], *self.gains)
        repaired = numpy.zeros(shape, dtype=bool)
        flagged = numpy.zeros(shape, dtype=bool)
        counts = numpy.zeros(len(arrays), dtype=int)
        replaced = 0
        negative = negative_rows(arrays, *self.gains)
        self.negative = int(numpy.count_nonzero(negative))
        self.damaged = too_many_negative_rows(negative)
        for rows, images, scales, cosmic, saturated, measured in _masked_blocks(arrays, *self.gains, self.rnoise):
            counts += numpy.count_nonzero(cosmic[:, ~negative[rows]], axis=(1, 2))
            # the saturated pixels are not used if there is any good value
            good = ~(cosmic | saturated).all(axis=0) & measured[:, numpy.newaxis]
            unused = saturated & ~cosmic & good
            replaced += int(numpy.count_nonzero(unused))
            mean, variance, number = masked_mean(images, scales, cosmic | unused)
            result[0, rows] = mean / gain[rows]
            result[1, rows] = variance / gain[rows] ** 2
            result[2, rows] = number
            repaired[rows] = cosmic.any(axis=0) & (number <= 1)
            flagged[rows] = (saturated & ~cosmic & ~unused).any(axis=0)
        self.counts = counts.tolist()
        if self.limits is not None:
            few = all(count <= limit for count, limit in zip(self.counts, self.limits, strict=True))
            self.reliable = few and not self.damaged
        if not self.reliable:
            self.__name__ = combine.median.__name__
            return combine.median(arrays, dtype=dtype)
        self.replaced, self.repaired, self.saturated = replaced, repaired, flagged
        return result
