#
# Copyright 2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Mask with the quality of the pixels of the images and the RSS

The extension ``PIXMASK`` has in each pixel the OR of the flags of
:class:`numina.array.dqflags.DQFlag` that apply to it. The mask of an image
of the detector is converted to the fibers by
:class:`~megaradrp.processing.aperture.ApertureExtractor`, and resampled in
wavelength by
:class:`~megaradrp.processing.wavecalibration.WavelengthCalibrator`: a pixel
of a fiber has the flags of all the pixels of the detector that contribute to it.

The scientific and standard star recipes flag the saturated pixels, see
:mod:`megaradrp.processing.saturation`.
"""

import astropy.io.fits as fits
import numpy
from numina.array.dqflags import DQFlag

#: Name of the extension with the mask
PIXMASK_EXTNAME = "PIXMASK"
#: Rows of the detector at each side of the trace of a fiber whose flags are
#: assigned to the fiber: the traces are separated by about 6 pixels
APERTURE_HALF_ROWS = 3
# a pixel resampled in wavelength is flagged if the pixels flagged of the detector
# cover more than this fraction of it
RESAMPLE_THRESHOLD = 0.01


def pixmask_hdu(mask):
    """Extension with the mask, with the meaning of its bits in the header"""
    hdu = fits.ImageHDU(numpy.asarray(mask).astype("int16"), name=PIXMASK_EXTNAME)
    for nbit, flag in enumerate((flag for flag in DQFlag if flag.value), start=1):
        hdu.header[f"BIT{nbit}"] = (flag.name, f"Value {flag.value}")
    hdu.header["COMMENT"] = "Flags of the quality of each pixel, 0 for a good pixel"
    return hdu


def bits_set(mask):
    """The bits set in any pixel of the mask, as a list of integers"""
    value = int(numpy.bitwise_or.reduce(numpy.asarray(mask), axis=None))
    return [1 << k for k in range(value.bit_length()) if value & (1 << k)]


def aperture_rows(trace_repr, ncols, half_rows=APERTURE_HALF_ROWS):
    """The rows of the detector within `half_rows` rows of the centre of the trace of each fiber

    Parameters
    ----------
    trace_repr : TraceMap or ModelMap
        The traces of the fibers, with the offset of the image in its
        `global_offset`.
    ncols : int
        Number of columns of the image.
    half_rows : int, optional

    Yields
    ------
    fibid : int
        The fibers without a valid trace are skipped.
    rows : numpy.ndarray of int
        Its shape is (2 * half_rows + 1, ncols). The rows can be out of the image.
    """
    cols = numpy.arange(ncols)
    delta = numpy.arange(-half_rows, half_rows + 1)[:, numpy.newaxis]
    for aper in trace_repr.contents:
        if not aper.valid:
            continue
        center = aper.aper_center()
        offset = trace_repr.global_offset(center(trace_repr.ref_column))
        rows = numpy.rint(center(cols) + offset)
        if not numpy.all(numpy.isfinite(rows)):
            continue
        yield aper.fibid, rows.astype(int) + delta


def extract_pixmask(mask, trace_repr, half_rows=APERTURE_HALF_ROWS):
    """The mask of the fibers, from the mask of the image of the detector

    Each column of a fiber has the flags of the pixels of the detector within
    `half_rows` rows of the centre of its trace.

    Parameters
    ----------
    mask : numpy.ndarray of int
        Mask of the image of the detector.
    trace_repr : TraceMap or ModelMap
        The traces of the fibers, with the offset of the image in its
        `global_offset`.
    half_rows : int, optional

    Returns
    -------
    numpy.ndarray of int16
        Mask with a row per fiber and the columns of the detector.
    """
    nrows, ncols = mask.shape
    result = numpy.zeros((trace_repr.total_fibers, ncols), dtype="int16")
    if not mask.any():
        return result
    cols = numpy.arange(ncols)
    for fibid, rows in aperture_rows(trace_repr, ncols, half_rows):
        for near in rows:
            inside = (near >= 0) & (near < nrows)
            result[fibid - 1, inside] |= mask[near[inside], cols[inside]]
    return result


def resample_pixmask(mask, npix, resample, threshold=RESAMPLE_THRESHOLD):
    """The mask of the fibers resampled in wavelength

    Parameters
    ----------
    mask : numpy.ndarray of int
        Mask of the fibers, not resampled.
    npix : int
        Number of pixels in wavelength of the result.
    resample : callable
        Function that resamples an array with the shape of `mask` to `npix`
        pixels in wavelength, conserving the flux.
    threshold : float, optional
        A pixel has a flag if the fraction of it covered by the pixels with
        the flag is larger than `threshold`.

    Returns
    -------
    numpy.ndarray of int16
    """
    result = numpy.zeros((mask.shape[0], npix), dtype="int16")
    for bit in bits_set(mask):
        fraction = resample(((mask & bit) != 0).astype(float))
        result[fraction > threshold] |= bit
    return result
