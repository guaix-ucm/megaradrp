#
# Copyright 2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Halo of the bright lines

In cold nights (October to May, SENTEMP4 below ~285.5 K) some VPHs spread a
fraction of the light of every point of the detector into a faint ring around
it: the low-surface-brightness wings of the bright lines described in the
MEGARA cookbook. The ring is the diffraction corona of a layer of droplets in
the collimated beam (condensation in the VPH assembly): its radius is
proportional to the wavelength, about 7.3 px per 1000 A for every VPH, and it
takes 8-14 % of the flux. In the archive arcs (2018-2024) it is present in
about 80 % of them, never above SENTEMP4 ~ 290 K, and all the VPHs of a night
nearly always share the state.

The halo is modelled as::

    observed = (1 - A) * image + K * (A * image)

where K is a normalised 2D kernel, the sum of two Gaussian annuli whose radii
and widths scale with the wavelength (:data:`RING`), and A the amplitude, the
fraction of the flux in the halo. A depends on the position along the slit:
in the archive arcs it is ~20 % lower in the upper part of the slit than in
the lower half, and the profile changes from night to night. The amplitude is
measured in the arc (:func:`measure_halo` at the centre of the slit,
:func:`measure_halo_profile` along it, ArcCalibration recipe) and stored in the
wavelength calibration; :func:`correct_halo` removes the halo from a 2D image.
"""

import functools
import logging

import numpy
from numpy.polynomial.polynomial import polyval
from scipy.signal import fftconvolve, find_peaks
from scipy.stats import trim_mean

_logger = logging.getLogger(__name__)

# Components of the kernel: (weight, radius, sigma), radius and sigma in px per
# 1000 A of wavelength. Fitted to the halo of the bright lines of the archive
# arcs (7 VPHs, 2018-2024): a ring and a broad component
RING = ((0.65, 7.34, 1.27), (0.35, 4.51, 5.80))
# Level of the normal wings of the lines at INNER (minus OUTER), fraction of
# the peak: median of the archive arcs without halo (June to September) of each
# VPH. It is not part of the halo. The halo is measured only for these VPHs: in
# the blue ones (LR-U, LR-B, LR-V, MR-B, MR-G...) the lines are too crowded and
# the measurement gives amplitudes also in summer, when there is no halo
WINGS = 1.5e-4
WINGS_VPH = {
    "HR-I": 1.7e-4,
    "HR-R": 2.1e-4,
    "LR-I": 1.3e-4,
    "LR-R": 1.6e-4,
    "LR-Z": 0.8e-4,
    "MR-R": 1.4e-4,
    "MR-RI": 1.9e-4,
}
# Columns convolved with the same kernel
BLOCK = 512
# Regions to measure the halo around the lines (px), as in the archive study
INNER = (15, 60)
OUTER = (120, 200)
# Lines used to measure the halo: isolated (no other line above ISOLATION of
# the peak within ISO_DIST px) and bright. The neighbours below ISOLATION are
# in the model as well; with 0.02 half of the arcs (HR-R ThAr, LR-I ThNe) had
# no line, and 0.2 gives the same amplitude where both work
ISO_DIST = 220
ISOLATION = 0.2
MIN_PEAK = 500.0
NLINES = 12
# Amplitudes below this are not corrected
MIN_AMPLITUDE = 0.005
# Bands of fibers to measure the amplitude along the slit: width, step and
# minimum number of lines (one line gives outliers in arcs with few lines)
BAND_FIBERS = 40
BAND_STEP = 50
BAND_MIN_LINES = 2


def halo_kernel(wavelength):
    """Normalised 2D kernel of the halo at `wavelength` (A)."""
    scale = wavelength / 1000.0
    half = int(max(r + 4 * s for _, r, s in RING) * scale) + 1
    y, x = numpy.mgrid[-half : half + 1, -half : half + 1]
    rr = numpy.hypot(x, y)
    kernel = numpy.zeros(rr.shape)
    for weight, radius, sigma in RING:
        comp = numpy.exp(-0.5 * ((rr - radius * scale) / (sigma * scale)) ** 2)
        kernel += weight * comp / comp.sum()
    return kernel / kernel.sum()


@functools.lru_cache(maxsize=64)
def _profile_1d(wavelength):
    profile = halo_kernel(wavelength).sum(axis=0)
    profile.flags.writeable = False
    return profile


def halo_profile_1d(wavelength):
    """Projection of the kernel along the slit (illumination uniform along y)."""
    return _profile_1d(round(float(wavelength), 1))


def _blocks(ncols):
    for x0 in range(0, ncols, BLOCK):
        yield x0, min(x0 + BLOCK, ncols)


def convolve_halo(data, wavelengths):
    """K * data, with the kernel at the wavelength of each block of columns.

    Parameters
    ----------
    data : numpy.ndarray
        1D spectrum or 2D image (rows along the slit, columns along the dispersion)
    wavelengths : numpy.ndarray
        Wavelength (A) of each column
    """
    data = numpy.asarray(data, dtype=float)
    one_d = data.ndim == 1
    if one_d:
        data = data[numpy.newaxis, :]
    ncols = data.shape[1]
    out = numpy.zeros_like(data)
    for x0, x1 in _blocks(ncols):
        wl = float(numpy.mean(wavelengths[x0:x1]))
        if one_d:
            kernel = halo_profile_1d(wl)[numpy.newaxis, :]
        else:
            kernel = halo_kernel(wl)
        margin = kernel.shape[1] // 2
        a, b = max(0, x0 - margin), min(ncols, x1 + margin)
        conv = fftconvolve(data[:, a:b], kernel, mode="same")
        out[:, x0:x1] = conv[:, x0 - a : x1 - a]
    return out[0] if one_d else out


def correct_halo(data, amplitude, wavelengths, niter=2):
    """Remove the halo of amplitude `amplitude` from `data`.

    Solves ``data = (1 - A) J + K * (A J)`` for J by fixed-point iteration,
    starting from J = data. `amplitude` is a number, or for a 2D image an
    array with the amplitude of each row: the fraction of the light of a point
    that goes to the halo depends on its position along the slit.
    """
    data = numpy.asarray(data, dtype=float)
    amp = numpy.asarray(amplitude, dtype=float)
    if amp.ndim == 1:
        amp = amp[:, numpy.newaxis]
    result = data
    for _ in range(niter):
        result = (data - convolve_halo(amp * result, wavelengths)) / (1 - amp)
    return result


def _isolated_lines(spec):
    diff = numpy.diff(spec)
    noise = max(1.4826 * numpy.median(numpy.abs(diff - numpy.median(diff))) / numpy.sqrt(2), 1.0)
    base = numpy.median(spec)
    peaks, props = find_peaks(spec - base, height=30 * noise, distance=4)
    heights = props["peak_heights"]
    lines = []
    for idx in numpy.argsort(-heights):
        x = peaks[idx]
        if heights[idx] < MIN_PEAK or x < OUTER[1] + 2 or x > spec.size - OUTER[1] - 3:
            continue
        # flat top: saturated line
        if min(spec[x - 1], spec[x + 1]) > 0.98 * spec[x]:
            continue
        near = (numpy.abs(peaks - x) < ISO_DIST) & (peaks != x)
        if numpy.any(heights[near] > ISOLATION * heights[idx]):
            continue
        lines.append(x)
        if len(lines) == NLINES:
            break
    return lines


def _excess(spec, x):
    """Level at INNER minus level at OUTER around column x."""
    dx = numpy.abs(numpy.arange(spec.size) - x)
    inner = numpy.median(spec[(dx >= INNER[0]) & (dx <= INNER[1])])
    outer = numpy.median(spec[(dx >= OUTER[0]) & (dx <= OUTER[1])])
    return inner - outer, outer


def measure_halo(spectrum, wavelengths, wings=WINGS, niter=3):
    """Amplitude of the halo in an arc spectrum.

    The excess of light at INNER around the isolated bright lines, minus the
    normal wings of the lines, is compared with that of the halo model. The
    model is the halo of the spectrum without halo, which is not known: it is
    computed from the spectrum corrected with the current amplitude, starting
    with the observed spectrum. The observed spectrum alone, with the peaks
    lowered by the halo, overestimates the amplitude (5-10 % in the archive
    arcs, up to a factor 1 / (1 - A)).

    Parameters
    ----------
    spectrum : numpy.ndarray
        Arc spectrum with the illumination uniform along the slit, such as the
        mean of a few central fibers of the extracted RSS. It must be linear in
        the image: a median over many fibers of a not resampled RSS, where the
        lines are curved, overestimates the amplitude
    wavelengths : numpy.ndarray
        Wavelength (A) of each column of `spectrum`
    wings : float
        Level of the normal wings of the lines, fraction of the peak
        (:data:`WINGS_VPH`)
    niter : int
        Number of iterations

    Returns
    -------
    amplitude : float or None
        Fraction of the flux in the halo; None without isolated bright lines
    nlines : int
        Number of lines used
    """
    spec = numpy.asarray(spectrum, dtype=float)
    lines = _isolated_lines(spec)
    if not lines:
        return None, 0
    amplitude = _amplitude(spec, spec, lines, wavelengths, wings)
    if amplitude is None:
        return None, 0
    for _ in range(niter):
        if amplitude <= 0:
            break
        clean = correct_halo(spec, amplitude, wavelengths)
        amplitude = _amplitude(spec, clean, lines, wavelengths, wings)
        if amplitude is None:
            return None, 0
    return max(0.0, amplitude), len(lines)


def _amplitude(spec, clean, lines, wavelengths, wings):
    """A from spec - clean = A (K * clean - clean), with the wings of clean known."""
    model = convolve_halo(clean, wavelengths)
    num = den = 0.0
    for x in lines:
        excess = _excess(spec, x)[0]
        _, outer = _excess(clean, x)
        normal = wings * (clean[x] - outer)
        num += excess - normal
        den += _excess(model, x)[0] - normal
    if den <= 0:
        return None
    return num / den


def measure_halo_profile(rss_data, wlcalib, fiber_rows, wings=WINGS):
    """Amplitude of the halo along the slit, in bands of fibers.

    In each band of BAND_FIBERS fibers, every BAND_STEP fibers, the spectra are
    resampled to the wavelengths of the middle fiber with their own solutions
    (the lines are curved in the RSS: the mean of fibers not aligned
    overestimates the amplitude towards the ends of the slit), and their
    trimmed mean is measured with :func:`measure_halo` (bands with less than
    BAND_MIN_LINES lines are dropped). The amplitudes are smoothed with a
    running median of 3 bands.

    Parameters
    ----------
    rss_data : numpy.ndarray
        Extracted RSS, row i is the fiber i + 1, wavelength solutions in its
        columns
    wlcalib : WavelengthCalibration
    fiber_rows : dict
        Row of the image of each fiber (fibid), at the centre of the detector
    wings : float
        Level of the normal wings of the lines (:data:`WINGS_VPH`)

    Returns
    -------
    rows, amplitudes : list
        Row of the image of the centre of each band, increasing, and the
        amplitude measured in it; empty with less than 3 bands
    """
    solutions = {c.fibid: numpy.asarray(c.solution.coeff, dtype=float) for c in wlcalib.contents if c.valid}
    nfib, ncols = rss_data.shape
    pix = numpy.arange(ncols) + 1.0
    bands = []
    for first in range(1, nfib + 1, BAND_STEP):
        fibers = [f for f in range(first, min(first + BAND_FIBERS, nfib + 1)) if f in solutions and f in fiber_rows]
        if len(fibers) < BAND_FIBERS // 2:
            continue
        reference = polyval(pix, solutions[fibers[len(fibers) // 2]])
        aligned = []
        for f in fibers:
            wl = polyval(pix, solutions[f])
            order = numpy.argsort(wl)
            aligned.append(numpy.interp(reference, wl[order], rss_data[f - 1][order]))
        amplitude, nlines = measure_halo(trim_mean(aligned, 0.1, axis=0), reference, wings=wings)
        if amplitude is not None and nlines >= BAND_MIN_LINES:
            bands.append((float(numpy.median([fiber_rows[f] for f in fibers])), amplitude))
    if len(bands) < 3:
        return [], []
    bands.sort()
    rows = [b[0] for b in bands]
    amps = numpy.array([b[1] for b in bands])
    smooth = amps.copy()
    smooth[1:-1] = numpy.median([amps[:-2], amps[1:-1], amps[2:]], axis=0)
    return rows, [float(a) for a in smooth]


def wavelengths_of_columns(wlcalib, ncols, flipped=True):
    """Wavelength (A) of each column, from the solution of a central fiber.

    The solutions are polynomials of the 1-based column of the extracted RSS,
    which is flipped left-right with respect to the image (`flipped`).
    """
    valid = [c for c in wlcalib.contents if c.valid]
    if not valid:
        return None
    valid.sort(key=lambda c: c.fibid)
    coeff = numpy.asarray(valid[len(valid) // 2].solution.coeff, dtype=float)
    x = numpy.arange(ncols)
    pix = ncols - x if flipped else x + 1
    return polyval(pix, coeff)


def apply_halo_correction(img, wlcalib, logger=None):
    """Remove the halo from the 2D image `img` (HDUList), in place.

    The amplitude is that measured in the arc, stored in `wlcalib.halo`: the
    profile along the slit (``rows``, ``profile``) if present, interpolated to
    every row of the image, or else the amplitude at the centre of the slit.
    Returns the amplitude at the centre of the slit, or None if nothing was
    done.
    """
    logger = logger or _logger
    halo = getattr(wlcalib, "halo", {})
    amplitude = halo.get("amplitude")
    vph = getattr(wlcalib, "tags", {}).get("vph")
    if amplitude is None and vph not in WINGS_VPH:
        logger.info("the halo of the bright lines is not measured for %s: the halo is not corrected", vph)
        return None
    if amplitude is None:
        logger.warning(
            "the wavelength calibration has no halo amplitude (made with an older megaradrp, "
            "or no isolated bright lines in the arc): the halo is not corrected"
        )
        return None
    rows, profile = halo.get("rows", []), halo.get("profile", [])
    if max([amplitude] + list(profile)) < MIN_AMPLITUDE:
        logger.info("halo amplitude %.4f below %.3f: the halo is not corrected", amplitude, MIN_AMPLITUDE)
        return None
    data = img[0].data
    wavelengths = wavelengths_of_columns(wlcalib, data.shape[1])
    if wavelengths is None:
        logger.warning("no valid wavelength solution: the halo is not corrected")
        return None
    hdr = img[0].header
    if len(rows) >= 2:
        amp_rows = numpy.interp(numpy.arange(data.shape[0]), rows, profile)
        logger.info(
            "correcting the halo of the bright lines, amplitude %.4f-%.4f along the slit", min(profile), max(profile)
        )
        hdr["history"] = (
            f"Halo of the bright lines subtracted, amplitude {min(profile):.4f}-{max(profile):.4f} along the slit"
        )
    else:
        amp_rows = amplitude
        logger.info("correcting the halo of the bright lines, amplitude %.4f", amplitude)
        hdr["history"] = f"Halo of the bright lines subtracted, amplitude {amplitude:.4f}"
    img[0].data = correct_halo(data, amp_rows, wavelengths).astype(data.dtype)
    hdr["HALOAMP"] = (round(float(amplitude), 5), "Amplitude of the halo, centre of the slit")
    return amplitude
