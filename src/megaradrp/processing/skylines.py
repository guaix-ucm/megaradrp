#
# Copyright 2027 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Zero point of the wavelength calibration, measured with the night sky lines

The wavelength calibration comes from an arc. If the spectrograph moved between the arc
and the science images, the wavelengths of the spectra are shifted. The lines of the
night sky are in the science images, in all the fibers, so they measure this shift.

The lines are measured in the extracted spectra, in pixels, before the spectra are
resampled. The offset is the position of a line minus the position that the calibration
predicts: if it is positive, the wavelengths of the spectra are too large. All the
fibers are used, not only those of the sky bundles, because the offset changes along the
slit. In each group of :data:`FIBER_GROUP` fibers and for each line, the median of the
spectra is fitted with a Gaussian. Then ``offset + tilt * u`` is fitted to
all the lines with rejection of outliers, where ``u`` goes from -1 to 1 along the slit:
``offset`` is the offset in the centre of the slit, and ``tilt`` how much it changes from
the centre to the ends.

The lines of each VPH are in ``sky_lines_reference.json``, in
:mod:`megaradrp.instrument`. They come from the UVES atlas of the sky emission
(`Hanuschik 2003 <https://doi.org/10.1051/0004-6361:20030885>`_), at the resolution of
MEGARA. The VPHs bluer than LR-V and MR-V do not have enough lines.

By default the result is only reported. With ``wavelength_offset: auto`` in the recipe, the
offset is also subtracted from the wavelengths. The offset of the lines is closer to constant
in Angstrom than in pixels along the spectrum, so it is converted with the dispersion at the lines, and
added to the ``global_offset`` of the calibration, a polynomial in the number of the fiber.
Only the zero point is corrected: if the arc and the sky lines differ in the scale of the
wavelengths, this difference is not removed. It is 0.15 pixels in LR-R and MR-RI, the largest ones, and
0.02 to 0.09 pixels in the other VPHs (median of the lines in the public archive).

In the science images of 23 nights of the public archive of GTC the offset was measured in 96 %
of the observing blocks longer than 100 s, with an error of 0.01 pixels. With an arc of the same
night, it was larger than 0.5 pixels (:data:`MAX_OFFSET`) in 13 % of them, and with an arc of
other night in 38 %. A tilt larger than :data:`MAX_TILT` is rare. It happens with arcs of other
epochs, and if the spectra are extracted in the position of other fibers: a shift of one fiber
changes the tilt 0.5 pixels in HR-R and MR-R, and 1 pixel in LR-R.
"""

import functools
import json
import logging
import pkgutil
import warnings

import numpy
from numpy.polynomial.polynomial import polyder, polyval
from numina.processing import Corrector

_logger = logging.getLogger(__name__)

#: Maximum offset in the centre of the slit without a warning, in pixels
MAX_OFFSET = 0.5
#: Maximum change of the offset from the centre to the ends of the slit without a warning, in pixels
MAX_TILT = 0.7
#: Number of neighbouring fibers whose spectra are combined
FIBER_GROUP = 21
#: Maximum offset that can be found, in pixels
MAX_SEARCH = 15

# in megaradrp.instrument (not in configs, where numina reads all the JSON
# files as instrument configurations)
SKY_LINES_REFERENCE = "sky_lines_reference.json"

# a line is fitted in HALF pixels at each side of its maximum, and the
# maximum is at less than MAX_DEVIATION pixels of the common offset
HALF = 7
MAX_DEVIATION = 4
# the background is the median of the pixels farther than HALF, up to WINDOW
WINDOW = 12
# minimum number of fibers in a group, and of the slit with solution
MIN_GROUP_FIBERS = 8
MIN_SLIT_FIBERS = 300
# quality of the fit of a line: maximum error in pixels, minimum signal to
# noise and range of its width, relative to the expected one
MAX_LINE_ERROR = 0.25
MIN_LINE_SNR = 5
LINE_WIDTHS = (0.8, 1.35)
# minimum number of groups with the line
MIN_LINE_GROUPS = 8
# a measurement is used if it has an error under MAX_ERROR, and more than
# MIN_FRACTION of the positions agree with the fit
MAX_ERROR = 0.1
MIN_FRACTION = 0.6
# noise added to the errors of the positions, in pixels
MIN_SCATTER = 0.02

FWHM_TO_SIGMA = 1.0 / (2.0 * numpy.sqrt(2.0 * numpy.log(2.0)))
SPEED_OF_LIGHT = 299792.458  # km / s


@functools.cache
def _sky_lines_reference():
    return json.loads(pkgutil.get_data("megaradrp.instrument", SKY_LINES_REFERENCE))


def sky_lines(vph):
    """Sky lines of the VPH

    Returns
    -------
    tuple or None
        The wavelengths of the lines, in Angstrom, and their FWHM in pixels. None
        if the VPH does not have enough lines.
    """
    data = _sky_lines_reference()["vph"].get(vph)
    if data is None:
        return None
    return numpy.array(data["wavelengths"]), data["fwhm"]


def expected_positions(solutionwl, wavelengths, nfibers, npix):
    """Position of the wavelengths in each fiber, according to the calibration

    Returns
    -------
    numpy.ndarray
        The 0-based pixel, with shape (nfibers, len(wavelengths)). It is NaN in the fibers
        without a valid solution and out of the detector.
    """
    positions = numpy.full((nfibers, len(wavelengths)), numpy.nan)
    pixels = numpy.arange(npix)
    for fibsol in solutionwl.contents:
        if not fibsol.valid or fibsol.fibid > nfibers:
            continue
        # the polynomials use the 1-based pixel
        values = polyval(pixels + 1.0, numpy.asarray(fibsol.solution.coeff, dtype=float))
        values = values - solutionwl.global_offset(fibsol.fibid)
        if numpy.any(numpy.diff(values) <= 0):
            continue
        positions[fibsol.fibid - 1] = numpy.interp(wavelengths, values, pixels, left=numpy.nan, right=numpy.nan)
    return positions


def _dispersion(solutionwl, columns):
    """Wavelength and dispersion in Angstrom per pixel in the 0-based columns, the median of the fibers"""
    columns = numpy.asarray(columns, dtype=float) + 1
    coeffs = [numpy.asarray(fibsol.solution.coeff, dtype=float) for fibsol in solutionwl.contents if fibsol.valid]
    wavelengths = numpy.median([polyval(columns, coeff) for coeff in coeffs], axis=0)
    dispersion = numpy.median([polyval(columns, polyder(coeff)) for coeff in coeffs], axis=0)
    return wavelengths, dispersion


def _velocity_per_pixel(solutionwl, npix):
    """Velocity of a pixel in the centre of the detector, in km/s"""
    wavelength, dispersion = _dispersion(solutionwl, 0.5 * (npix - 1))
    return SPEED_OF_LIGHT * float(dispersion / wavelength)


def _align(data, positions, half):
    """Spectra of the fibers in `half` pixels around the positions, NaN out of the detector"""
    from scipy.ndimage import map_coordinates

    steps = numpy.arange(-half, half + 1.0)
    result = numpy.full((len(data), len(steps)), numpy.nan)
    (fibers,) = numpy.nonzero(numpy.isfinite(positions))
    rows = numpy.repeat(fibers[:, None], len(steps), axis=1)
    columns = positions[fibers, None] + steps
    result[fibers] = map_coordinates(data, [rows, columns], order=1, mode="constant", cval=numpy.nan)
    return result


def _smooth(spectrum, sigma):
    steps = numpy.arange(-3, 4)
    return numpy.convolve(spectrum, numpy.exp(-0.5 * (steps / sigma) ** 2), mode="same")


def _common_offset(data, positions, sigma):
    """Offset of all the lines, to the nearest pixel, with the median of all the fibers"""
    half = MAX_SEARCH + WINDOW
    total = numpy.zeros(2 * MAX_SEARCH + 1)
    for position in positions.T:
        aligned = _align(data, position, half)
        aligned = aligned[numpy.isfinite(aligned).all(axis=1)]
        if len(aligned) < MIN_SLIT_FIBERS:
            continue
        profile = numpy.median(aligned - numpy.median(aligned, axis=1)[:, None], axis=0)
        profile = _smooth(profile, sigma)[WINDOW:-WINDOW]
        peak = profile.max()
        if peak > 0:
            # all the lines count the same
            total += numpy.clip(profile / peak, 0, None)
    return int(numpy.argmax(total)) - MAX_SEARCH


def _line_profile(x, amplitude, centre, sigma, back, slope):
    return amplitude * numpy.exp(-0.5 * ((x - centre) / sigma) ** 2) + back + slope * x


def _fit_line(spectrum, sigma):
    """Position of the line, relative to the centre of `spectrum`, and its error; None if it is not good"""
    from scipy.optimize import OptimizeWarning, curve_fit

    x = numpy.arange(len(spectrum)) - len(spectrum) // 2
    near = numpy.abs(x) <= MAX_DEVIATION
    guess = x[near][numpy.argmax(_smooth(spectrum, sigma)[near])]
    window = numpy.abs(x - guess) <= HALF
    xw, yw = x[window], spectrum[window]
    back = numpy.median(spectrum)
    p0 = (max(spectrum[near].max() - back, 0), guess, sigma, back, 0)
    limit = MAX_DEVIATION + 1
    lower = (0, -limit, 0.7 * sigma, -numpy.inf, -numpy.inf)
    upper = (numpy.inf, limit, 1.5 * sigma, numpy.inf, numpy.inf)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", OptimizeWarning)
            warnings.simplefilter("ignore", RuntimeWarning)
            params, cov = curve_fit(_line_profile, xw, yw, p0=p0, bounds=(lower, upper))
    except (RuntimeError, ValueError):
        return None
    error = numpy.sqrt(cov[1, 1])
    noise = numpy.std(yw - _line_profile(xw, *params))
    good = (
        error < MAX_LINE_ERROR
        and params[0] > MIN_LINE_SNR * noise
        and LINE_WIDTHS[0] < params[2] / sigma < LINE_WIDTHS[1]
    )
    return (params[1], error) if good else None


def _measure_lines(data, positions, sigma):
    """Offset of each line in each group of fibers: index of the line, centre of the group, offset and error"""
    nfibers = len(data)
    rows = []
    for index, position in enumerate(positions.T):
        if numpy.isfinite(position).sum() < MIN_SLIT_FIBERS:
            continue
        aligned = _align(data, position, WINDOW)
        found = []
        for first in range(0, nfibers, FIBER_GROUP):
            group = aligned[first : first + FIBER_GROUP]
            good = numpy.isfinite(group).all(axis=1)
            if good.sum() < MIN_GROUP_FIBERS:
                continue
            group = group[good]
            back = numpy.median(numpy.concatenate([group[:, : WINDOW - HALF], group[:, HALF - WINDOW :]], 1), axis=1)
            fit = _fit_line(numpy.median(group - back[:, None], axis=0), sigma)
            if fit is not None:
                fibers = numpy.arange(first, min(first + FIBER_GROUP, nfibers))
                found.append((index, fibers.mean(), *fit))
        if len(found) >= MIN_LINE_GROUPS:
            rows.extend(found)
    return numpy.array(rows, dtype=float).reshape(-1, 4)


def _fit_offsets(u, offsets, errors):
    """Fit of offset + tilt * u, without the outliers: the parameters, their errors and the points used"""
    matrix = numpy.stack([numpy.ones_like(u), u], axis=1)
    weights = 1 / numpy.hypot(errors, MIN_SCATTER)
    used = numpy.abs(offsets - numpy.median(offsets)) < 1.5
    for _ in range(12):
        if used.sum() < 5 or numpy.ptp(u[used]) < 1:
            return None
        wmatrix = matrix[used] * weights[used, None]
        params = numpy.linalg.lstsq(wmatrix, offsets[used] * weights[used], rcond=None)[0]
        residuals = offsets - matrix @ params
        scatter = max(1.4826 * numpy.median(numpy.abs(residuals[used])), MIN_SCATTER)
        previous, used = used, numpy.abs(residuals) < 3.5 * scatter
        if numpy.array_equal(previous, used):
            break
    # the points of the last fit
    used = previous
    cov = numpy.linalg.inv(wmatrix.T @ wmatrix)
    factor = max(1, numpy.mean((residuals[used] * weights[used]) ** 2))
    return params, numpy.sqrt(numpy.diag(cov) * factor), used


def measure_sky_offset(data, solutionwl, wavelengths, fwhm):
    """Offset of the sky lines from the wavelength calibration

    Parameters
    ----------
    data : numpy.ndarray
        The extracted spectra, not resampled, in the orientation of the
        wavelength calibration.
    solutionwl : megaradrp.products.wavecalibration.WavelengthCalibration
        The wavelength calibration.
    wavelengths : numpy.ndarray
        Wavelengths of the lines, see :func:`sky_lines`.
    fwhm : float
        FWHM of the lines, in pixels.

    Returns
    -------
    dict or None
        "offset", the offset in the centre of the slit in pixels, positive if
        the wavelengths of the spectra are too large, "error", its error, "tilt", the
        change of the offset from the centre to the last fiber, "nlines", the
        number of lines used, and "wavelength_offset", the offset in Angstrom, as
        the coefficients of a polynomial in the number of the fiber. None if it can not
        be measured.
    """
    data = numpy.asarray(data, dtype=float)
    nfibers, npix = data.shape
    sigma = fwhm * FWHM_TO_SIGMA
    positions = expected_positions(solutionwl, wavelengths, nfibers, npix)
    common = _common_offset(data, positions, sigma)
    lines, fibers, offsets, errors = _measure_lines(data, positions + common, sigma).T
    if len(lines) < MIN_LINE_GROUPS:
        return None
    centre = 0.5 * (nfibers - 1)
    fit = _fit_offsets((fibers - centre) / centre, offsets, errors)
    if fit is None:
        return None
    (offset, tilt), (error, _), used = fit
    offset += common
    if error > MAX_ERROR or used.mean() < MIN_FRACTION or abs(offset) > MAX_SEARCH:
        return None
    nlines = len(numpy.unique(lines[used]))
    # the dispersion where the lines are, each one counts as its measurements
    columns = numpy.nanmedian(positions, axis=0)[lines[used].astype(int)] + common
    dispersion = float(numpy.mean(_dispersion(solutionwl, columns)[1]))
    # the fiber number is 1 in the first row
    slope = tilt / centre
    coeffs = [dispersion * float(offset - slope * (centre + 1)), dispersion * float(slope)]
    return {
        "offset": float(offset),
        "error": float(error),
        "tilt": float(tilt),
        "nlines": nlines,
        "wavelength_offset": coeffs,
    }


class SkyLinesCheck(Corrector):
    """A Node that checks the zero point of the wavelength calibration with the sky lines

    It goes between the extraction and the wavelength calibration. The spectra are not
    changed: the offset is written in the keywords ``WLSKYN``, ``WLSKYOFF``, ``WLSKYERR``,
    ``WLSKYTLT`` and ``WLSKYCOR``, and in the log, with a warning if it is large. It is also in
    `result`, see :func:`measure_sky_offset`, which is None if it is not measured.

    Parameters
    ----------
    solutionwl : megaradrp.products.wavecalibration.WavelengthCalibration
        The wavelength calibration.
    corrected : bool
        The wavelengths will be corrected with the offset, for the log and ``WLSKYCOR``.
        The correction is not done here.
    """

    def __init__(self, solutionwl, datamodel=None, logger=None, corrected=False):
        super().__init__(datamodel=datamodel, calibid=solutionwl.calibid)
        self.solutionwl = solutionwl
        self.logger = logger or _logger
        self.corrected = corrected
        self.result = None

    def run(self, rss):
        self.result = None
        header = rss[0].header
        vph = header["VPH"]
        lines = sky_lines(vph)
        if lines is None:
            self.logger.info("%s does not have sky lines to check the wavelength calibration", vph)
            return rss
        self.result = result = measure_sky_offset(rss[0].data, self.solutionwl, *lines)
        header["WLSKYN"] = (result["nlines"] if result else 0, "Sky lines used to check the wavelengths")
        if result is None:
            self.logger.info("the sky lines are too faint to check the wavelength calibration")
            return rss
        header["WLSKYOFF"] = (round(result["offset"], 3), "[pix] Sky lines minus wavelength calibration")
        header["WLSKYERR"] = (round(result["error"], 3), "[pix] Error of WLSKYOFF")
        header["WLSKYTLT"] = (round(result["tilt"], 3), "[pix] WLSKYOFF, change from centre to last fiber")
        header["WLSKYCOR"] = (self.corrected, "Wavelengths corrected with WLSKYOFF, WLSKYTLT")
        velocity = _velocity_per_pixel(self.solutionwl, rss[0].data.shape[1])
        report_sky_offset(result, velocity, logger=self.logger, corrected=self.corrected)
        return rss


def report_sky_offset(result, velocity, logger=None, corrected=False):
    """Log the offset of the sky lines, with a warning if it is large and it is not corrected

    Parameters
    ----------
    result : dict
        The offset, see :func:`measure_sky_offset`.
    velocity : float
        Velocity of a pixel, in km/s.
    corrected : bool
        The wavelengths will be corrected with the offset.
    """
    logger = logger or _logger
    offset, tilt = result["offset"], result["tilt"]
    large = abs(offset) > MAX_OFFSET and not corrected
    logger.log(
        logging.WARNING if large else logging.INFO,
        "the sky lines are at %+.2f +/- %.2f pixels (%+.1f km/s) of the wavelength calibration in the centre of the "
        "slit, and it changes %+.2f pixels from the centre to the last fiber (%d lines)%s",
        offset,
        result["error"],
        offset * velocity,
        tilt,
        result["nlines"],
        (
            ": the wavelengths are not corrected, check if there is an arc closer in time, or use "
            "'wavelength_offset: auto'"
            if large
            else ""
        ),
    )
    if abs(tilt) > MAX_TILT:
        logger.warning(
            "the offset of the sky lines changes a lot along the slit, %+.2f pixels from the centre to the last fiber: "
            "the arc may be of other epoch, or the spectra extracted in the position of other fibers, check the "
            "extraction offset",
            tilt,
        )
