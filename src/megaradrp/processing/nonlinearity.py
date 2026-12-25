#
# Copyright 2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Estimate of the flux lost by the non-linearity of the detector

The response of the detector falls slightly with the signal: a pixel with a
signal S, in ADU, has lost a fraction k S, where k (:data:`NONLINEARITY`) is
~0.4 % (amplifier 1) and ~0.6 % (amplifier 2) per 10000 ADU. The fraction lost
by the flux of several pixels is then::

    loss = sum(k S^2) / sum(S)

The scientific and standard star recipes estimate it in the combined image,
for the spectrum of each fiber (:func:`fiber_loss`), but they do not correct
it, because it is usually smaller than the other errors of the flux calibration.
In a sample of 600 LCB images of the GTC public archive (2018-2024), the fiber
that loses most has a median loss of 0.4 % in the standard stars and of 0.03 %
in the scientific images. There is a warning in the log if it is larger than
:data:`LOSS_LIMIT` in any fiber (:func:`report_loss`), which happens in 15 % of
these images of standard stars and in 1 % of the scientific ones.
It is summarized in the keywords:

- ``NLLOSS``, the loss of the spectrum of the fiber that loses most, in %;
- ``NLPEAK``, the largest loss of any fiber at a given wavelength, in %;
- ``NLNFIB``, the number of fibers with a loss larger than the limit;
- ``NLNPIX``, the number of pixels of the spectra (a fiber in a column) with a
  loss larger than the limit.

The images without an estimate, those of the ``FAST`` readout mode, do not have
the keywords.
"""

import logging

import numpy
from scipy.ndimage import median_filter, uniform_filter1d

from megaradrp.processing.pixmask import aperture_rows
from megaradrp.processing.saturation import short_list
from megaradrp.processing.trimover import image_gains

_logger = logging.getLogger(__name__)

#: Fraction of the signal lost per ADU of signal, of the amplifiers 1 (lower
#: half of the image) and 2 (upper half) in each readout mode. Measured in the
#: arcs and the flats of the GTC public archive. Not measured in FAST
NONLINEARITY = {"SLOW": (0.4e-6, 0.6e-6)}
#: Maximum signal of the pixels in that measurement, in ADU. The loss of
#: brighter pixels is an extrapolation
MEASURED_LEVEL = 25000.0
#: Loss of the spectrum of a fiber that gives a warning
LOSS_LIMIT = 0.01
#: Columns averaged in the loss at a given wavelength, ~3 times the FWHM of a line
PEAK_COLUMNS = 11
# a pixel is taken as a cosmic ray if it is this factor over the median of 5 columns, or of 5
# rows for the tracks along a fiber. The peak of a line, with a FWHM of ~3.6 pixels, is a
# factor 1.2 over it, and the centre of a fiber 1.2-1.4
COSMIC_FACTOR = 2.0
#: With this number of pixels of the spectra over the limit, or less, the loss
#: can be of cosmic rays with the size of an emission line, in a faint fiber: in
#: single images of the archive they have up to 19, the bright sources more than 600
FEW_PIXELS = 50


def fiber_loss(image, gain1, gain2, coeffs, trace_repr):
    """Fraction of the flux of each fiber lost by the non-linearity

    Parameters
    ----------
    image : numpy.ndarray
        The reduced image, trimmed and in electrons.
    gain1, gain2 : float
        Gains of the amplifiers 1 (lower half of the image) and 2 (upper
        half) used to reduce the image, in electrons per ADU.
    coeffs : tuple of float
        Fraction lost per ADU of the two amplifiers, see :data:`NONLINEARITY`.
    trace_repr : TraceMap or ModelMap
        The traces of the fibers, with the offset of the image in its
        `global_offset`.

    Returns
    -------
    loss : numpy.ndarray
        Loss of the spectrum of each fiber, weighted with its flux; 0 in the
        fibers without a valid trace.
    peak : numpy.ndarray
        Largest loss of each fiber in :data:`PEAK_COLUMNS` columns.
    level : numpy.ndarray
        Largest signal of the pixels of each fiber, in ADU.
    npix : numpy.ndarray of int
        Number of columns of each fiber with a loss larger than :data:`LOSS_LIMIT`.
    """
    nrows, ncols = image.shape
    part = nrows // 2
    signal = numpy.array(image, dtype="float32")
    signal[:part] /= gain1
    signal[part:] /= gain2
    # without the cosmic rays, that are not in the flux of the source
    limit = numpy.minimum(median_filter(signal, size=(1, 5)), median_filter(signal, size=(5, 1)))
    signal = numpy.minimum(signal, COSMIC_FACTOR * limit)
    signal = numpy.clip(signal, 0, None)
    coeff_rows = numpy.where(numpy.arange(nrows) < part, coeffs[0], coeffs[1])

    loss, peak, level = numpy.zeros((3, trace_repr.total_fibers))
    npix = numpy.zeros(trace_repr.total_fibers, dtype=int)
    cols = numpy.arange(ncols)
    for fibid, rows in aperture_rows(trace_repr, ncols):
        flux, lost = numpy.zeros((2, ncols))
        for near in rows:
            inside = (near >= 0) & (near < nrows)
            values = signal[near[inside], cols[inside]].astype(float)
            flux[inside] += values
            lost[inside] += coeff_rows[near[inside]] * values**2
            level[fibid - 1] = max(level[fibid - 1], values.max(initial=0))
        if flux.sum() <= 0:
            continue
        loss[fibid - 1] = lost.sum() / flux.sum()
        npix[fibid - 1] = numpy.count_nonzero(lost > LOSS_LIMIT * flux)
        flux = uniform_filter1d(flux, PEAK_COLUMNS, mode="nearest")
        lost = uniform_filter1d(lost, PEAK_COLUMNS, mode="nearest")
        good = flux > 0
        peak[fibid - 1] = numpy.max(lost[good] / flux[good])
    return loss, peak, level, npix


def report_loss(img, detconf, trace_repr, logger=None):
    """Estimate the loss of the fibers of a reduced image, log it and write its keywords

    The data of the image are not changed. The message is a warning if there are
    fibers over :data:`LOSS_LIMIT`, and more than :data:`FEW_PIXELS` pixels.

    Parameters
    ----------
    img : astropy.io.fits.HDUList
        The reduced image, trimmed and in electrons.
    detconf : dict
        Configuration of the detector, with the gains of each readout mode,
        see :func:`megaradrp.processing.trimover.image_gains`.
    trace_repr : TraceMap or ModelMap
        The traces of the fibers, with the offset of the image in its
        `global_offset`.
    """
    logger = logger or _logger
    mode, gain1, gain2 = image_gains(img, detconf)
    if mode not in NONLINEARITY:
        logger.info(
            "the non-linearity of the detector is not known in the %s mode, the flux lost is not estimated", mode
        )
        return
    loss, peak, level, npix = fiber_loss(img[0].data, gain1, gain2, NONLINEARITY[mode], trace_repr)
    fibids = numpy.flatnonzero(loss > LOSS_LIMIT) + 1
    few = npix.sum() <= FEW_PIXELS
    worst = int(numpy.argmax(loss))
    hdr = img[0].header
    hdr["NLLOSS"] = (round(100 * float(loss[worst]), 3), "[%] Maximum loss of a fiber, non-linearity")
    hdr["NLPEAK"] = (round(100 * float(peak.max()), 3), "[%] Maximum loss at a wavelength")
    hdr["NLNFIB"] = (len(fibids), f"Fibers with a loss > {100 * LOSS_LIMIT:g} %")
    hdr["NLNPIX"] = (int(npix.sum()), f"Pixels of the spectra with a loss > {100 * LOSS_LIMIT:g} %")
    if len(fibids) == 0:
        logger.info(
            "flux lost by the non-linearity of the detector: %.2f %% at most in the spectrum of a fiber, "
            "%.2f %% at a wavelength, not corrected",
            hdr["NLLOSS"],
            hdr["NLPEAK"],
        )
        return
    logger.log(
        logging.INFO if few else logging.WARNING,
        "%d fibers (%s) lose more than %g %% of their flux by the non-linearity of the detector: "
        "%.1f %% in the spectrum of fiber %d, %.1f %% at most at a wavelength%s%s. It is not corrected",
        len(fibids),
        short_list(fibids),
        100 * LOSS_LIMIT,
        hdr["NLLOSS"],
        worst + 1,
        hdr["NLPEAK"],
        f" (extrapolated above {MEASURED_LEVEL:.0f} ADU)" if level.max() > MEASURED_LEVEL else "",
        f", in only {npix.sum()} pixels, they can be cosmic rays" if few else "",
    )
