#
# Copyright 2017-2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

import datetime
import logging
import sys

if sys.version_info[:2] <= (3, 10):
    datetime.UTC = datetime.timezone.utc

import astropy.wcs
import astropy.units as u

import numpy
from numina.processing import Corrector
from numina.types.qc import QC
from scipy.ndimage import gaussian_filter

_logger = logging.getLogger(__name__)


PIXLIM_KEYS = ["PIXLIMF1", "PIXLIMF2", "PIXLIMR1", "PIXLIMR2", "PIXLIMM1", "PIXLIMM2"]
WAVLIM_KEYS = ["WAVLIMF1", "WAVLIMF2", "WAVLIMR1", "WAVLIMR2", "WAVLIMM1", "WAVLIMM2"]

# fraction of the region of valid flux lost by the saturation of the star: over
# the first limit the sensitivity is PARTIAL. Over the second it is BAD, and the
# saturated pixels are not skipped, too few are left to fit the smooth sensitivity.
# In five sensitivities of HR-R, LR-B and LR-Z, with 5-19 % of the region lost,
# the maximum error of the smooth sensitivity is typically 0.1-4 %; in the worst
# positions, 1-3 % (HR-R, LR-B) to 30 % (LR-Z, that falls steeply).
SATURATION_PARTIAL = 0.05
SATURATION_BAD = 0.20
# a pixel of the broadened spectrum is lost if more than this fraction of its weight comes from
# saturated pixels: if the star loses 20 % of its flux in them, the error of the others is below 1 %
SATURATION_WEIGHT = 0.05


class FluxCalibration(Corrector):
    """A Node that calibrates absolute flux."""

    def __init__(self, sensitivity, datamodel=None, dtype="float32"):

        self.sensp = sensitivity["primary"]
        self.pixlims = {key: (self.sensp.header[key] - 1) for key in PIXLIM_KEYS}

        calibid = datamodel.get_imgid(sensitivity)
        self.target_unit = self.sensp.header["TUNIT"]
        super(FluxCalibration, self).__init__(datamodel=datamodel, calibid=calibid, dtype=dtype)

    def run(self, img):
        imgid = self.get_imgid(img)
        _logger.debug("calibrate flux in image %s", imgid)
        hdr = img["primary"].header
        exptime = hdr["EXPTIME"]
        img["primary"].data /= exptime
        newdata = numpy.zeros_like(img["primary"].data)
        limr1 = self.pixlims["PIXLIMR1"]
        limr2 = self.pixlims["PIXLIMR2"]
        validr = slice(limr1, limr2 + 1, 1)
        # with numpy.errstate(invalid='ignore', divide='ignore'):
        newdata[:, validr] = img["primary"].data[:, validr] / self.sensp.data[validr]
        img["primary"].data = newdata
        self.header_update(hdr, imgid)

        return img

    def header_update(self, hdr, imgid):
        hdr["BUNIT"] = self.target_unit
        hdr["NUM-STD"] = self.calibid
        hdr["NUM-FLUX"] = self.calibid

        update_flux_limits(hdr, self.pixlims, ref=0)

        hdr["history"] = f"Flux calibration in {imgid}"
        tnow = datetime.datetime.now(datetime.UTC)
        hdr["history"] = f"Flux calibration time {tnow.isoformat()}"


def update_flux_limits(header, pixlims, wcs=None, ref=1):
    """Update keywords used for flux limits"""

    pixlim_coms = [
        "Start of valid flux calibration",
        "End of valid flux calibration",
        "Start of region with at least one fiber",
        "End of region with at least one fiber",
        "Start of region with all fibers",
        "End of region with all fibers",
    ]

    if ref not in [0, 1]:
        raise ValueError("ref must be 0 or 1")

    off = (ref + 1) % 2

    if wcs is None:
        wcs = astropy.wcs.WCS(header)

    for key, com in zip(PIXLIM_KEYS, pixlim_coms):
        header[key] = (pixlims[key] + off, com)

    r1 = numpy.array([pixlims[key] for key in PIXLIM_KEYS])
    r2 = numpy.zeros_like(r1)
    lm = numpy.array([r1, r2])
    # Values are 0-based
    wavelen_ = wcs.all_pix2world(lm.T, ref)
    if wcs.wcs.cunit[0] == u.dimensionless_unscaled:
        # CUNIT is empty, assume Angstroms
        wavelen = wavelen_[:, 0] * u.AA
    else:
        wavelen = wavelen_[:, 0] * wcs.wcs.cunit[0]

    for idx, (key, com) in enumerate(zip(WAVLIM_KEYS, pixlim_coms)):
        header[key] = (wavelen[idx].to(u.AA).value, com)

    return header


def windows_check(value):
    """Check that `value` is a list of wavelength windows [[wl1, wl2], ...], with wl1 < wl2"""
    from numina.exceptions import ValidationError

    for window in value:
        try:
            w1, w2 = (float(v) for v in window)
        except (TypeError, ValueError):
            raise ValidationError(f"each window must be a pair of numbers [wl1, wl2], got {window!r}")
        if not w1 < w2:
            raise ValidationError(f"the window {window!r} must have wl1 < wl2")
    return value


def sensitivity_skip_windows():
    """Default windows (air, Angstrom) skipped by the smoothing of the sensitivity

    The telluric bands of the atmosphere and the strong lines of the standard
    stars, from ``instrument/configs/sensitivity_skip_windows.ecsv``.
    """
    import pkgutil

    from astropy.table import Table

    data = pkgutil.get_data("megaradrp.instrument.configs", "sensitivity_skip_windows.ecsv")
    table = Table.read(data.decode("utf8"), format="ascii.ecsv")
    return [(float(a), float(b)) for a, b in zip(table["wl_min"], table["wl_max"])]


def _cut_at_gaps(lost):
    """Slice of a region without the pixels lost at its borders

    A run of good pixels at a border shorter than the run of pixels lost next to
    it is cut too: it does not constrain the interpolation across the gap.
    """
    edges = numpy.flatnonzero(numpy.diff(lost.astype(int))) + 1
    edges = [0, *edges.tolist(), lost.size]
    runs = list(zip(edges[:-1], edges[1:]))
    while runs:
        for border, inner in ((0, 1), (-1, -2)):
            i1, i2 = runs[border]
            if lost[i1]:
                del runs[border]
                break
            if len(runs) > 1 and i2 - i1 < runs[inner][1] - runs[inner][0]:
                del runs[border]
                break
        else:
            return slice(runs[0][0], runs[-1][1])
    return slice(0, 0)


def exclude_saturated(header, wl, saturated, sigma=0.0, logger=None):
    """Pixels of a sensitivity lost by the saturation of the star

    The spectrum of the star is broadened with a Gaussian of `sigma` pixels: a
    pixel is lost if the saturated pixels have more than 5 % of the weight of
    the Gaussian centred in it (:data:`SATURATION_WEIGHT`). So a wide range of
    saturated pixels is extended about 1.6 `sigma` at each side, and one or two
    isolated pixels, as those of a cosmic ray, may not count.

    If the pixels lost are at a border of the region of valid flux, or closer
    to it than their extent, the region is cut (keywords ``PIXLIMF1``,
    ``PIXLIMF2``, ``WAVLIMF1`` and ``WAVLIMF2``): inside it the sensitivity can
    be interpolated, but not extrapolated. The fraction of the region that is
    lost, with the part cut, is written in the keyword ``SATLOST``.

    Parameters
    ----------
    header : astropy.io.fits.Header
        Header of the sensitivity, updated in place.
    wl : numpy.ndarray
        Wavelength of each pixel, in Angstrom.
    saturated : numpy.ndarray of bool
        Pixels where any fiber of the star is saturated.
    sigma : float, optional
        Sigma of the Gaussian, in pixels.

    Returns
    -------
    numpy.ndarray of bool
        The pixels lost, that :func:`smooth_sensitivity` must not use. None of them
        if the fraction is larger than :data:`SATURATION_BAD`.
    """
    logger = logger or _logger
    start, stop = header["PIXLIMF1"] - 1, header["PIXLIMF2"]
    lost = numpy.array(saturated, dtype=bool)
    if sigma > 0:
        lost = gaussian_filter(lost.astype(float), sigma=sigma) > SATURATION_WEIGHT
    region = lost[start:stop]
    valid = _cut_at_gaps(region)
    fraction = round(1.0 - numpy.count_nonzero(~region[valid]) / region.size, 4)
    header["SATLOST"] = (fraction, "Fraction of the valid flux lost by saturation")
    if fraction == 0:
        return numpy.zeros_like(lost)
    if fraction > SATURATION_BAD:
        logger.warning(
            "the saturation of the star affects %.0f %% of the region of valid flux, the sensitivity is wrong",
            100 * fraction,
        )
        return numpy.zeros_like(lost)
    logger.warning(
        "the saturation of the star affects %.1f %% of the region of valid flux, not used in the smooth sensitivity",
        100 * fraction,
    )
    first, last = start + valid.start, start + valid.stop - 1
    if (first, last) != (start, stop - 1):
        logger.warning("the region of valid flux is cut to %.1f-%.1f by the saturation", wl[first], wl[last])
        for key, pix in (("F1", first), ("F2", last)):
            header[f"PIXLIM{key}"] = int(pix) + 1
            header[f"WAVLIM{key}"] = float(wl[pix])
    return lost


def check_qc_sensitivity(header):
    """Quality of a sensitivity, from the fraction lost by the saturation of the star (``SATLOST``)"""
    fraction = header.get("SATLOST", 0.0)
    if fraction > SATURATION_BAD:
        return QC.BAD
    if fraction > SATURATION_PARTIAL:
        return QC.PARTIAL
    return QC.GOOD


def _knots_with_data(knots, x, weights, min_fraction=0.1):
    """The interior knots, without those of the intervals with few pixels with weight

    An interval is joined to the next one if less than `min_fraction` of its pixels have weight.
    """
    used = x[weights > 0]
    kept = []
    left = x[0]
    for knot in knots:
        inside = numpy.count_nonzero((x >= left) & (x < knot))
        if numpy.count_nonzero((used >= left) & (used < knot)) >= max(min_fraction * inside, 2):
            kept.append(knot)
            left = knot
    while kept:
        inside = numpy.count_nonzero(x >= kept[-1])
        if numpy.count_nonzero(used >= kept[-1]) >= max(min_fraction * inside, 2):
            break
        kept.pop()
    return kept


def _supported(spline, x, weights, min_points=2):
    """The fit is finite and each interval between knots has pixels with weight"""
    if not numpy.all(numpy.isfinite(spline(x))):
        return False
    edges = spline.get_knots()
    used = x[weights > 0]
    counts, _ = numpy.histogram(used, bins=edges)
    return bool(numpy.all(counts >= min_points))


def smooth_sensitivity(wl, sens_raw, header, knots=5, adaptive=False, skip_windows=(), min_fraction=0.3, lost=None):
    """The sensitivity smoothed with a spline fitted in the region of valid flux

    The spline is fitted only between ``PIXLIMF1`` and ``PIXLIMF2`` of
    `header`: outside it the raw sensitivity is 0 or affected by the partial
    coverage of the fibers, and fitting it biases the result (#357). Inside,
    the pixels in `skip_windows` (telluric bands, lines of the star) and those
    without a positive finite value have weight 0. Outside the region, the
    smoothed sensitivity continues with straight lines with the value and
    the slope of the spline at each border.

    If the windows leave less than `min_fraction` of the pixels of the
    region, they are ignored, with a warning.

    Parameters
    ----------
    wl : numpy.ndarray
        Wavelength of each pixel, in Angstrom
    sens_raw : numpy.ndarray
        Raw sensitivity
    header : astropy.io.fits.Header
        Header with the keywords PIXLIMF1 and PIXLIMF2 (1-based)
    knots : int or list of float
        Number of interior knots, or their wavelengths
    adaptive : bool
        Move the knots to their best positions; if False they are fixed
        (equidistant in the region if `knots` is a number)
    skip_windows : iterable of (float, float)
        Wavelength windows with weight 0
    lost : numpy.ndarray of bool, optional
        Pixels never used, even if the windows are ignored, as those where the
        star is saturated (:func:`exclude_saturated`). The knots of the
        intervals left with few data are removed.

    Returns
    -------
    smoothed : numpy.ndarray
    knots : numpy.ndarray
        The interior knots used
    """
    from numina.array.numsplines import AdaptiveLSQUnivariateSpline

    wl = numpy.asarray(wl, dtype=float)
    sens_raw = numpy.asarray(sens_raw, dtype=float)
    start, stop = header["PIXLIMF1"] - 1, header["PIXLIMF2"]
    x, y = wl[start:stop], sens_raw[start:stop]
    usable = numpy.isfinite(y) & (y > 0)
    if lost is not None:
        lost = numpy.asarray(lost, dtype=bool)[start:stop]
        usable &= ~lost
    weights = usable.astype(float)
    skip = numpy.zeros_like(usable)
    for w1, w2 in skip_windows or ():
        skip |= (x >= w1) & (x <= w2)
    if numpy.count_nonzero(usable & ~skip) >= min_fraction * x.size:
        weights[skip] = 0.0
    else:
        _logger.warning(
            "the windows skipped by the smoothing leave %d of %d pixels, they are ignored",
            numpy.count_nonzero(usable & ~skip),
            x.size,
        )
    if not numpy.isscalar(knots):
        inside = [k for k in knots if x[0] < k < x[-1]]
        if len(inside) < len(knots):
            _logger.warning("knots outside the region of valid flux %.1f-%.1f are not used", x[0], x[-1])
        knots = inside
    ysafe = numpy.where(usable, y, 0.0)
    if lost is not None and lost.any():
        if numpy.isscalar(knots):
            knots = numpy.linspace(x[0], x[-1], knots + 2)[1:-1]
        kept = _knots_with_data(knots, x, weights)
        if len(kept) < len(knots):
            _logger.warning(
                "%d of %d knots of the smoothing removed by the saturation", len(knots) - len(kept), len(knots)
            )
        knots = kept
    spline = AdaptiveLSQUnivariateSpline(x=x, y=ysafe, t=knots, w=weights, adaptive=adaptive)
    if numpy.any(skip & usable) and not _supported(spline, x, weights):
        # an interval between knots without data, inside a window
        _logger.warning("the windows leave knots of the smoothing without data, repeating without them")
        weights = usable.astype(float)
        spline = AdaptiveLSQUnivariateSpline(x=x, y=ysafe, t=knots, w=weights, adaptive=adaptive)
    smoothed = spline(wl)
    deriv = spline.derivative()
    for border, side in ((x[0], wl < x[0]), (x[-1], wl > x[-1])):
        if numpy.any(side):
            smoothed[side] = spline(border) + deriv(border) * (wl[side] - border)
    return smoothed, spline.get_knots()[1:-1]
