#
# Copyright 2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Offset between the centroid and the peak of the arc lines, the shift of broad lines

The wavelength solution of the arc recipe is anchored to the peak of the arc
lines: the vertex of a parabola fitted to the logarithm of the 5 pixels around
the maximum (:func:`numina.array.wavecalib.peaks_spectrum.refine_peaks_spectrum`
with ``method="gaussian"``). Unresolved lines measured by their peak (arc and
sky lines) fall at their wavelength.

The line spread function (LSF) of MEGARA is asymmetric: it has a ramp and a
long wing towards the centre of the detector, so its centroid is not at its
peak. A line broader than the LSF moves towards the centroid of the LSF: the
observed profile is the intrinsic profile convolved with the LSF, which adds
the centroids but does not keep the peak. A very broad line, or any line
measured by its centroid (moments, cross-correlation, a fit with a Gaussian
LSF), appears shifted by the offset between the centroid and the peak of the
LSF; a line of intrinsic width sigma by a fraction g(sigma) of it, from 0
for an unresolved line to 1 for a very broad one.

This module measures that offset, ``dc = centroid - peak``, in the isolated
bright lines of the arc, without a model of the LSF: the first moment of the
line over +-:data:`HALF` pixels, with the background measured at
:data:`BACK_IN`-:data:`ISO_DIST` pixels, minus the peak of the calibration.
In the arcs of the archive the moment converges at 10-12 pixels. The offset
is converted to a velocity with the dispersion of the solution (positive is
redward). The isolated lines are few, at fixed wavelengths (2-20 per VPH), and
the offset grows fast towards the blue end of the LR VPHs, so a polynomial in
wavelength does not describe it: the offset is summarized by its median per
line and band of fibers, and interpolated linearly between them
(:func:`evaluate_peak_centroid`). In the archive it reaches +15-19 km/s at the
bluest lines of LR-R, LR-I and LR-Z and -4 to -6 km/s at their red end; it
changes from night to night (with the focus of the spectrograph, 1-3 km/s at
the blue end of LR) and is stable within the night, so it is measured in each
arc.
"""

import warnings

import numpy
from astropy.table import Table

from megaradrp.processing.linewidth import MIN_NOISE, SAT_COLS, SAT_ROWS

C_KMS = 299792.458
# peaks with a prominence over NSIGMA times the noise
NSIGMA = 100
# isolated: no other local maximum higher than ISO_FRAC of the line within
# ISO_DIST pixels; any local maximum, not only prominent peaks: a neighbour of
# 1-3 % on the wing of the line, without prominence, moves the centroid by
# tenths of a pixel
ISO_DIST = 26
ISO_FRAC = 0.01
# first moment over +-HALF pixels, background median at BACK_IN <= |d| <= ISO_DIST
HALF = 12
BACK_IN = 21
# pixels of the peak of the calibration (refine_peaks_spectrum, nwinwidth)
PEAK_WIDTH = 5
# offsets larger than this, in pixels, are not lines (blends, defects)
MAX_OFFSET = 3.0
# maximum error of the centroid, pixels, from the Poisson noise of the line
# (the RSS is in electrons) and the noise of the background
MAX_ERROR = 0.02
# bands of fibers of the summary
NBANDS = 12
# minimum number of measurements (fibers) of a line in a band
MIN_PER_BAND = 3
# measurements of the same line: wavelengths closer than CLUSTER_GAP times the dispersion
CLUSTER_GAP = 5.0
# definition stored with the model
DEFINITION = "centroid - peak of unresolved lines, km/s, + redward"


def _isolated_peaks(spec):
    """Bright peaks of a spectrum without neighbours within ISO_DIST pixels"""
    from scipy.signal import find_peaks

    noise = 1.4826 * numpy.median(numpy.abs(numpy.diff(spec))) / numpy.sqrt(2)
    if not numpy.isfinite(noise):
        return numpy.array([], dtype=int)
    noise = max(noise, MIN_NOISE)
    peaks, props = find_peaks(spec, prominence=3 * noise)
    bright = peaks[props["prominences"] > NSIGMA * noise]
    maxima, _ = find_peaks(spec)
    result = []
    for x0 in bright:
        if x0 < ISO_DIST or x0 > spec.size - ISO_DIST - 1:
            continue
        near = maxima[(numpy.abs(maxima - x0) <= ISO_DIST) & (maxima != x0)]
        if near.size and numpy.any(spec[near] > ISO_FRAC * spec[x0]):
            continue
        result.append(x0)
    return numpy.array(result, dtype=int)


def _first_moment(spec, x0):
    """First moment of the line at pixel x0 over +-HALF pixels, after subtracting the local background

    Returns the moment and its error, from the Poisson noise of the pixels
    (in electrons) and the noise of the background pixels (NaN, NaN if it
    cannot be computed).
    """
    d = numpy.arange(-ISO_DIST, ISO_DIST + 1)
    window = spec[x0 - ISO_DIST : x0 + ISO_DIST + 1]
    if not numpy.all(numpy.isfinite(window)):
        return numpy.nan, numpy.nan
    background = window[numpy.abs(d) >= BACK_IN]
    back = numpy.median(background)
    noise = 1.4826 * numpy.median(numpy.abs(numpy.diff(background))) / numpy.sqrt(2)
    inner = numpy.abs(d) <= HALF
    flux = window[inner] - back
    total = flux.sum()
    if total <= 0:
        return numpy.nan, numpy.nan
    moment = (d[inner] * flux).sum() / total
    variance = numpy.maximum(window[inner], 0.0) + noise**2
    error = numpy.sqrt((((d[inner] - moment) ** 2) * variance).sum()) / total
    return x0 + moment, error


def measure_peak_centroid(rss, wlcalib, apertures=None, saturated=None):
    """Offset between the centroid and the peak of the isolated bright lines of an arc

    Parameters
    ----------
    rss : numpy.ndarray
        RSS of the arc, not resampled, flipped as in the arc recipe: the
        column of the detector of the RSS pixel x (0-based) is naxis1 - 1 - x.
    wlcalib : WavelengthCalibration
        The wavelength calibration of the arc, the fibers with a valid
        solution are measured.
    apertures : TraceMap or ModelMap, optional
        The traces of the fibers, to reject saturated lines with `saturated`.
    saturated : numpy.ndarray of bool, optional
        Mask of the saturated pixels of the reduced image of the arc, given by
        :func:`megaradrp.processing.saturation.saturated_pixels`. Without it,
        or without `apertures`, the saturation is not checked.

    Returns
    -------
    astropy.table.Table
        A row per line: fiber, x (0-based RSS pixel of the peak), wavelength,
        dispersion (wavelength per pixel), dc (pixels), dc_kms (km/s,
        positive redward) and error (estimated error of dc, pixels). Only
        lines with an error under :data:`MAX_ERROR` are kept.
    """
    from numpy.polynomial.polynomial import polyder, polyval
    from numina.array.wavecalib.peaks_spectrum import refine_peaks_spectrum

    naxis1 = rss.shape[1]
    solutions = {fibsol.fibid: fibsol.solution.coeff for fibsol in wlcalib.contents if fibsol.valid}
    centres = {}
    if apertures is None:
        saturated = None
    elif saturated is not None:
        centres = {ap.fibid: ap.aper_center() for ap in apertures.contents if ap.valid}

    rows = []
    for fibid in sorted(solutions):
        if fibid > rss.shape[0]:
            continue
        spec = numpy.asarray(rss[fibid - 1], dtype=float)
        ixpeaks = _isolated_peaks(spec)
        if saturated is not None:
            keep = []
            for x0 in ixpeaks:
                if fibid not in centres:
                    break
                column = naxis1 - 1 - x0
                yc = float(centres[fibid](column))
                if not numpy.isfinite(yc):
                    continue
                r0, r1 = int(max(yc - SAT_ROWS, 0)), int(max(yc + SAT_ROWS + 1, 0))
                if not saturated[r0:r1, max(column - SAT_COLS, 0) : column + SAT_COLS + 1].any():
                    keep.append(x0)
            ixpeaks = numpy.array(keep, dtype=int)
        if ixpeaks.size == 0:
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            fxpeaks, _ = refine_peaks_spectrum(spec, ixpeaks, nwinwidth=PEAK_WIDTH, method="gaussian")
        coeff = numpy.asarray(solutions[fibid], dtype=float)
        for x0, peak in zip(ixpeaks, fxpeaks):
            centroid, error = _first_moment(spec, x0)
            dc = centroid - peak
            if not numpy.isfinite(dc) or abs(dc) > MAX_OFFSET or not error < MAX_ERROR:
                continue
            # the polynomials of the solution use the 1-based pixel
            wavelength = polyval(peak + 1, coeff)
            dispersion = polyval(peak + 1, polyder(coeff))
            rows.append((fibid, peak, wavelength, dispersion, dc, C_KMS * dc * dispersion / wavelength, error))

    names = ("fiber", "x", "wavelength", "dispersion", "dc", "dc_kms", "error")
    dtypes = ("i2", "f4", "f8", "f4", "f4", "f4", "f4")
    if not rows:
        return Table(names=names, dtype=dtypes)
    return Table(rows=rows, names=names, dtype=dtypes)


def _clusters(wavelengths, gap):
    """Index of the cluster of each wavelength and the median wavelength of each cluster"""
    order = numpy.argsort(wavelengths)
    sorted_wl = wavelengths[order]
    label_sorted = numpy.concatenate([[0], numpy.cumsum(numpy.diff(sorted_wl) > gap)])
    labels = numpy.empty_like(label_sorted)
    labels[order] = label_sorted
    centres = numpy.array([numpy.median(sorted_wl[label_sorted == k]) for k in range(label_sorted[-1] + 1)])
    return labels, centres


def peak_centroid_table(lines, nfibers, nbands=NBANDS):
    """Median offset between the centroid and the peak per line and band of fibers

    The measurements of the same line in different fibers are grouped by
    their wavelength; the fibers 1..`nfibers` are divided in `nbands` bands.

    Returns
    -------
    dict or None
        JSON-serializable: "definition", "window" and "background" (pixels
        of the moment and of its background), "wavelengths" (of the lines,
        increasing), "fibers" (first and last fiber of each band), "dc_kms"
        (median offset, km/s, a list per line with a value per band, None
        without at least :data:`MIN_PER_BAND` measurements) and "nlines"
        (measurements used). None if there are no lines.
    """
    if len(lines) == 0:
        return None
    wl = numpy.asarray(lines["wavelength"], dtype=float)
    fib = numpy.asarray(lines["fiber"], dtype=int)
    dc = numpy.asarray(lines["dc_kms"], dtype=float)
    gap = CLUSTER_GAP * float(numpy.median(numpy.abs(lines["dispersion"])))
    labels, centres = _clusters(wl, gap)
    edges = numpy.linspace(0, nfibers, nbands + 1).round().astype(int)
    band = numpy.clip(numpy.searchsorted(edges, fib, side="left") - 1, 0, nbands - 1)
    table = []
    used = 0
    for k in range(centres.size):
        row = []
        for b in range(nbands):
            sel = (labels == k) & (band == b)
            if sel.sum() >= MIN_PER_BAND:
                row.append(round(float(numpy.median(dc[sel])), 3))
                used += int(sel.sum())
            else:
                row.append(None)
        table.append(row)
    keep = [k for k in range(centres.size) if any(v is not None for v in table[k])]
    if not keep:
        return None
    return {
        "definition": DEFINITION,
        "window": HALF,
        "background": [BACK_IN, ISO_DIST],
        "wavelengths": [round(float(centres[k]), 3) for k in keep],
        "fibers": [[int(edges[b] + 1), int(edges[b + 1])] for b in range(nbands)],
        "dc_kms": [table[k] for k in keep],
        "nlines": used,
    }


def _filled(table):
    """Wavelengths, band centres and offsets with the missing bands of each line interpolated"""
    wl = numpy.asarray(table["wavelengths"], dtype=float)
    centres = numpy.array([0.5 * (f0 + f1) for f0, f1 in table["fibers"]])
    values = numpy.array([[numpy.nan if v is None else v for v in row] for row in table["dc_kms"]], dtype=float)
    for row in values:
        ok = numpy.isfinite(row)
        row[~ok] = numpy.interp(centres[~ok], centres[ok], row[ok])
    return wl, centres, values


def evaluate_peak_centroid(table, wavelength, fiber):
    """Offset between the centroid and the peak (km/s, positive redward) at a wavelength and fiber

    Linear interpolation between the lines and between the centres of the
    bands of fibers of :func:`peak_centroid_table`; out of the range of the
    lines or of the bands, the value at the border. `wavelength` and `fiber`
    can be arrays.
    """
    wl, centres, values = _filled(table)
    wavelength, fiber = numpy.broadcast_arrays(numpy.asarray(wavelength, dtype=float), numpy.asarray(fiber, float))
    # first along the fibers, for each line, then along the wavelength
    per_line = numpy.array([numpy.interp(fiber.ravel(), centres, row) for row in values])
    if wl.size == 1:
        return per_line[0].reshape(fiber.shape)
    w = numpy.clip(wavelength.ravel(), wl[0], wl[-1])
    j = numpy.clip(numpy.searchsorted(wl, w) - 1, 0, wl.size - 2)
    frac = (w - wl[j]) / (wl[j + 1] - wl[j])
    cols = numpy.arange(w.size)
    result = (1 - frac) * per_line[j, cols] + frac * per_line[j + 1, cols]
    return result.reshape(fiber.shape)


def broad_line_shift(wlcalib, wavelength, fiber, fraction=1.0):
    """Shift of a broad line relative to the wavelength calibration, in wavelength units

    A line of wavelength `wavelength` in the fiber `fiber` appears at
    ``wavelength + broad_line_shift(...)`` when it is much broader than the
    LSF (`fraction` 1) or, for a line of intrinsic width sigma, with the
    fraction g(sigma) of the offset that the measurement picks up (0 for an
    unresolved line). Returns None if `wlcalib` has no offset measured.
    """
    table = getattr(wlcalib, "peak_centroid", None)
    if not table:
        return None
    wavelength = numpy.asarray(wavelength, dtype=float)
    return fraction * evaluate_peak_centroid(table, wavelength, fiber) * wavelength / C_KMS


def peak_centroid_ends(table):
    """Median offset over the bands (km/s) of the bluest and of the reddest line: (blue, red)"""
    _, _, values = _filled(table)
    return float(numpy.median(values[0])), float(numpy.median(values[-1]))
