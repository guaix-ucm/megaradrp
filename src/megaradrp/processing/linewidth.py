#
# Copyright 2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Width of the arc lines: Gaussian FWHM of isolated lines and a smooth model over the detector

The FWHM of the lines is measured in the RSS of an arc, not resampled, with
a Gaussian fit plus a constant background, in one of every few fibers. Only
lines that are bright, isolated and not saturated are used. A 2D Legendre
polynomial in the column of the detector and the fiber number, fitted with
sigma clipping, describes the FWHM over the detector.

In the archive arcs, a polynomial of degree 6 in the column and 4 in the fiber
leaves a held-out scatter of 3.4 % of the FWHM, as a binned median, with a
scatter of the measurements of 2.3 %.

The width of the lines of an arc is compared with a reference per
instrument mode, VPH and lamp, a model of the same kind fitted to the lines
of good arcs of the archive (``line_width_reference.json`` in
:mod:`megaradrp.instrument`). The index of the width is the median
ratio of the FWHM of the lines to the reference, in all the detector, in the
centre and in the corners. Wider lines (an index over :data:`WIDTH_HIGH`)
suggest a defocused spectrograph.
"""

import functools
import json
import logging
import pkgutil
import warnings

import numpy
from numpy.polynomial import legendre
from astropy.io import fits
from astropy.table import Table

_logger = logging.getLogger(__name__)

# one of every FIBER_STEP fibers with a solution
FIBER_STEP = 3
# peaks with a prominence over NSIGMA times the noise
NSIGMA = 30
# isolated: no other peak higher than ISO_FRAC of the line within ISO_DIST pixels
ISO_DIST = 10
ISO_FRAC = 0.03
# the fit uses HALF pixels at each side of the peak
HALF = 7
# saturated: a pixel of the reduced image (without overscan and bias) over
# this level within SAT_COLS columns and SAT_ROWS rows of the line. Raw
# 60000 ADU, minus a bias level of about 2100 ADU
SATURATION = 58000.0
SAT_COLS = 3
SAT_ROWS = 4
# degree of the model in the column and in the fiber
MODEL_DEGREE = (6, 4)
# minimum number of lines per coefficient of the model
LINES_PER_COEFF = 5
# minimum rms of the residuals for the sigma clipping, pixels
MIN_RMS = 0.01
# minimum noise of the spectrum, counts (as in megaradrp.processing.halo)
MIN_NOISE = 1.0

GAUSS_TO_FWHM = 2.0 * numpy.sqrt(2.0 * numpy.log(2.0))

# reference of the width of the lines, in megaradrp.instrument (not in configs,
# where numina reads all the JSON files as instrument configurations)
WIDTH_REFERENCE = "line_width_reference.json"
# index of the width: wider lines than the reference over WIDTH_HIGH (the
# good arcs of the archive have a scatter of 1-3 %), and narrower lines than
# the reference under WIDTH_LOW, then the reference is doubtful
WIDTH_HIGH = 1.07
WIDTH_LOW = 0.94
# minimum number of lines for the index of a zone of the detector
MIN_INDEX_LINES = 10
# zones of the detector in the index
WIDTH_ZONES = ("total", "centre", "corners")


def _gauss(x, amp, mu, sigma, back):
    return amp * numpy.exp(-0.5 * ((x - mu) / sigma) ** 2) + back


def _fit_line(spec, x0):
    """Gaussian plus constant fitted around pixel x0; None if the fit fails or is not reasonable"""
    from scipy.optimize import OptimizeWarning, curve_fit

    xx = numpy.arange(x0 - HALF, x0 + HALF + 1)
    yy = spec[xx]
    p0 = (spec[x0] - yy.min(), float(x0), 1.4, yy.min())
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", OptimizeWarning)
            warnings.simplefilter("ignore", RuntimeWarning)
            (amp, mu, sigma, back), _ = curve_fit(_gauss, xx, yy, p0=p0, maxfev=400)
    except (RuntimeError, ValueError):
        return None
    sigma = abs(sigma)
    if not (0.5 < sigma < 4.0) or abs(mu - x0) > 1 or amp <= 0:
        return None
    return amp, mu, sigma


def _isolated_peaks(spec):
    """Bright isolated peaks of a spectrum"""
    from scipy.signal import find_peaks

    noise = 1.4826 * numpy.median(numpy.abs(numpy.diff(spec))) / numpy.sqrt(2)
    if not numpy.isfinite(noise):
        return []
    noise = max(noise, MIN_NOISE)
    peaks, props = find_peaks(spec, prominence=3 * noise)
    bright = peaks[props["prominences"] > NSIGMA * noise]
    result = []
    for x0 in bright:
        if x0 < HALF + 2 or x0 > spec.size - HALF - 3:
            continue
        near = peaks[(numpy.abs(peaks - x0) <= ISO_DIST) & (peaks != x0)]
        if near.size and numpy.any(spec[near] > ISO_FRAC * spec[x0]):
            continue
        result.append(x0)
    return result


def measure_line_widths(rss, apertures, wlcalib, image=None, fiber_step=FIBER_STEP):
    """Gaussian FWHM of the bright isolated lines of an arc

    Parameters
    ----------
    rss : numpy.ndarray
        RSS of the arc, not resampled, flipped as in the arc recipe: the
        column of the detector of the RSS pixel x (0-based) is naxis1 - 1 - x.
    apertures : TraceMap or ModelMap
        The traces of the fibers.
    wlcalib : WavelengthCalibration
        The wavelength calibration of the arc, the fibers with a valid
        solution are measured.
    image : numpy.ndarray, optional
        The reduced image of the arc (without overscan and bias), to reject
        saturated lines. Without it, the saturation is not checked.
    fiber_step : int
        One of every `fiber_step` fibers with a valid solution is measured.

    Returns
    -------
    astropy.table.Table
        A row per line: fiber, x (0-based RSS pixel), column (0-based
        column of the detector), wavelength, fwhm (pixels), fwhm_wl
        (wavelength units) and peak.
    """
    from numpy.polynomial.polynomial import polyder, polyval

    naxis1 = rss.shape[1]
    centres = {ap.fibid: ap.aper_center() for ap in apertures.contents if ap.valid}
    solutions = {fibsol.fibid: fibsol.solution.coeff for fibsol in wlcalib.contents if fibsol.valid}
    fibids = sorted(set(centres) & set(solutions))[::fiber_step]
    saturated = None if image is None else image >= SATURATION

    rows = []
    for fibid in fibids:
        spec = numpy.asarray(rss[fibid - 1], dtype=float)
        coeff = numpy.asarray(solutions[fibid], dtype=float)
        for x0 in _isolated_peaks(spec):
            column = naxis1 - 1 - x0
            if saturated is not None:
                yc = float(centres[fibid](column))
                if not numpy.isfinite(yc):
                    continue
                r0, r1 = int(max(yc - SAT_ROWS, 0)), int(max(yc + SAT_ROWS + 1, 0))
                if saturated[r0:r1, max(column - SAT_COLS, 0) : column + SAT_COLS + 1].any():
                    continue
            fit = _fit_line(spec, x0)
            if fit is None:
                continue
            amp, mu, sigma = fit
            # the polynomials of the solution use the 1-based pixel
            wavelength = polyval(mu + 1, coeff)
            dispersion = abs(polyval(mu + 1, polyder(coeff)))
            fwhm = GAUSS_TO_FWHM * sigma
            rows.append((fibid, mu, naxis1 - 1 - mu, wavelength, fwhm, fwhm * dispersion, amp))

    names = ("fiber", "x", "column", "wavelength", "fwhm", "fwhm_wl", "peak")
    dtypes = ("i2", "f4", "f4", "f8", "f4", "f4", "f4")
    if not rows:
        return Table(names=names, dtype=dtypes)
    return Table(rows=rows, names=names, dtype=dtypes)


def _normalize(column, fiber, ncols, nfibers):
    u = (numpy.asarray(column, dtype=float) - 0.5 * (ncols - 1)) / (0.5 * (ncols - 1))
    v = (numpy.asarray(fiber, dtype=float) - 0.5 * (nfibers + 1)) / (0.5 * (nfibers - 1))
    return u, v


def fit_width_model(lines, ncols, nfibers, degree=MODEL_DEGREE, niter=4, nsigma=3.0):
    """Smooth model of the FWHM of the lines over the detector

    A 2D Legendre polynomial in the column (normalized to [-1, 1] over
    `ncols` columns) and the fiber (normalized over `nfibers`), fitted with
    sigma clipping. With few lines the degree is lowered, down to a
    constant. The model is valid in the ranges of columns and fibers of the
    lines used, and between their minimum and maximum FWHM: it is evaluated
    with the column and fiber limited to those ranges, and the result
    limited to that interval, see :func:`evaluate_width_model`.

    Returns
    -------
    dict
        The degree, the coefficients (array of shape (degree[0] + 1,
        degree[1] + 1)), the size of the domain, the ranges of columns,
        fibers and FWHM of the lines used, the lines used (boolean mask) and
        the robust rms of the residuals, or None if there are no lines.
    """
    nlines = len(lines)
    if nlines == 0:
        return None
    degree = tuple(degree)
    while (degree[0] + 1) * (degree[1] + 1) * LINES_PER_COEFF > nlines and degree != (0, 0):
        degree = (max(degree[0] - 1, 0), max(degree[1] - 1, 0))
    u, v = _normalize(lines["column"], lines["fiber"], ncols, nfibers)
    width = numpy.asarray(lines["fwhm"], dtype=float)
    design = legendre.legvander2d(u, v, degree)
    used = numpy.ones(nlines, dtype=bool)
    for _ in range(niter):
        coeff, *_ = numpy.linalg.lstsq(design[used], width[used], rcond=None)
        resid = width - design @ coeff
        rms = 1.4826 * numpy.median(numpy.abs(resid[used]))
        used = numpy.abs(resid) < nsigma * max(rms, MIN_RMS)
    columns = numpy.asarray(lines["column"], dtype=float)[used]
    fibers = numpy.asarray(lines["fiber"], dtype=float)[used]
    return {
        "degree": degree,
        "coeff": coeff.reshape(degree[0] + 1, degree[1] + 1),
        "ncols": ncols,
        "nfibers": nfibers,
        "columns": (float(columns.min()), float(columns.max())),
        "fibers": (float(fibers.min()), float(fibers.max())),
        "fwhm": (float(width[used].min()), float(width[used].max())),
        "used": used,
        "rms": float(rms),
    }


def evaluate_width_model(model, column, fiber):
    """FWHM of the model at the column of the detector and the fiber (both can be arrays)

    The column and the fiber are limited to the ranges of the lines used,
    and the FWHM to the interval of their FWHM: out of the lines, the
    polynomial is not constrained.
    """
    column, fiber = numpy.broadcast_arrays(numpy.clip(column, *model["columns"]), numpy.clip(fiber, *model["fibers"]))
    u, v = _normalize(column, fiber, model["ncols"], model["nfibers"])
    return numpy.clip(legendre.legval2d(u, v, model["coeff"]), *model["fwhm"])


def fiber_coordinate(apertures, shape):
    """Fiber number of each pixel of the detector, interpolated between the traces in each column

    Above and below the traces, the number of the first and last fiber.
    """
    nrows, ncols = shape
    cols = numpy.arange(ncols)
    fibids = []
    centres = []
    for ap in apertures.contents:
        if ap.valid:
            fibids.append(ap.fibid)
            centres.append(numpy.asarray(ap.aper_center()(cols), dtype=float) * numpy.ones(ncols))
    if not fibids:
        return None
    fibids = numpy.array(fibids, dtype=float)
    centres = numpy.array(centres)
    rows = numpy.arange(nrows)
    result = numpy.empty(shape)
    for col in cols:
        yc = centres[:, col]
        order = numpy.argsort(yc)
        result[:, col] = numpy.interp(rows, yc[order], fibids[order])
    return result


def width_image(model, apertures, shape, chunk=512):
    """Image of the FWHM of the model in the pixels of the detector, float32; NaN without model or traces"""
    image = numpy.full(shape, numpy.nan, dtype="float32")
    if model is None:
        return image
    fibers = fiber_coordinate(apertures, shape)
    if fibers is None:
        return image
    nrows, ncols = shape
    # as evaluate_width_model: the polynomial in the fiber, with coefficients
    # that depend on the column
    columns = numpy.clip(numpy.arange(ncols), *model["columns"])
    u, _ = _normalize(columns, 0, model["ncols"], model["nfibers"])
    coeff_col = legendre.legvander(u, model["degree"][0]) @ model["coeff"]
    for start in range(0, nrows, chunk):
        fiber = numpy.clip(fibers[start : start + chunk], *model["fibers"])
        _, v = _normalize(0, fiber, model["ncols"], model["nfibers"])
        image[start : start + chunk] = numpy.clip(legendre.legval(v, coeff_col.T, tensor=False), *model["fwhm"])
    return image


def width_hdulist(image, lines, model):
    """The product fwhm_image: the image of the model, with the lines measured and the model

    The primary HDU has the image of the FWHM, in pixels, and the model in
    its header: degrees FWDEG1 (column) and FWDEG2 (fiber), coefficients
    FWCi_j of the Legendre polynomials in u = (column - (FWNCOL - 1) / 2) /
    ((FWNCOL - 1) / 2) and v = (fiber - (FWNFIB + 1) / 2) / ((FWNFIB - 1) /
    2), evaluated with the column in [FWCOL1, FWCOL2], the fiber in
    [FWFIB1, FWFIB2] and the result limited to [FWMIN, FWMAX]. The
    extension LINES has the lines measured, with the column `used` true for
    the lines used in the model.
    """
    hdu = fits.PrimaryHDU(image)
    hdr = hdu.header
    hdr["BUNIT"] = ("pixel", "FWHM of the lines along the spectral direction")
    hdr["FWNLINES"] = (len(lines), "Isolated unsaturated lines measured")
    if model is not None:
        coeff = model["coeff"]
        hdr["FWNUSED"] = (int(model["used"].sum()), "Lines used in the model")
        hdr["FWMEDIAN"] = (
            round(float(numpy.median(lines["fwhm"][model["used"]])), 4),
            "Median FWHM of the lines [pix]",
        )
        hdr["FWRMS"] = (round(model["rms"], 4), "Robust rms of the model residuals [pix]")
        hdr["FWMODEL"] = ("legendre2d", "FWHM(column, fiber) model")
        hdr["FWDEG1"] = (model["degree"][0], "Degree of the model in the column")
        hdr["FWDEG2"] = (model["degree"][1], "Degree of the model in the fiber")
        hdr["FWNCOL"] = (model["ncols"], "Columns of the domain of the model")
        hdr["FWNFIB"] = (model["nfibers"], "Fibers of the domain of the model")
        hdr["FWCOL1"] = (round(model["columns"][0], 2), "First column of the lines used")
        hdr["FWCOL2"] = (round(model["columns"][1], 2), "Last column of the lines used")
        hdr["FWFIB1"] = (int(model["fibers"][0]), "First fiber of the lines used")
        hdr["FWFIB2"] = (int(model["fibers"][1]), "Last fiber of the lines used")
        hdr["FWMIN"] = (round(model["fwhm"][0], 4), "Minimum FWHM of the lines used [pix]")
        hdr["FWMAX"] = (round(model["fwhm"][1], 4), "Maximum FWHM of the lines used [pix]")
        for (i, j), value in numpy.ndenumerate(coeff):
            hdr[f"FWC{i}_{j}"] = float(value)
    table = Table(lines, copy=True)
    table["used"] = model["used"] if model is not None else numpy.zeros(len(lines), dtype=bool)
    return fits.HDUList([hdu, fits.BinTableHDU(table, name="LINES")])


def width_model_to_dict(model):
    """The model, without the lines used, in a form that can be stored as JSON"""
    return {
        "degree": [int(d) for d in model["degree"]],
        "coeff": numpy.asarray(model["coeff"]).tolist(),
        "ncols": int(model["ncols"]),
        "nfibers": int(model["nfibers"]),
        "columns": [float(c) for c in model["columns"]],
        "fibers": [float(f) for f in model["fibers"]],
        "fwhm": [float(w) for w in model["fwhm"]],
        "rms": float(model["rms"]),
    }


def width_model_from_dict(data):
    """The model from its form in JSON, see :func:`width_model_to_dict`"""
    model = dict(data)
    model["degree"] = tuple(data["degree"])
    model["coeff"] = numpy.array(data["coeff"], dtype=float)
    for key in ("columns", "fibers", "fwhm"):
        model[key] = tuple(data[key])
    return model


@functools.cache
def _width_references():
    return json.loads(pkgutil.get_data("megaradrp.instrument", WIDTH_REFERENCE))


def width_reference(insmode, vph, lamp):
    """Reference model of the FWHM of the lines for the instrument mode, VPH and lamp, or None

    The references are models of the FWHM over the detector, see
    :func:`fit_width_model`, fitted to the lines of good arcs of the archive.
    """
    data = _width_references()["references"].get(insmode, {}).get(vph, {}).get(lamp)
    if data is None:
        return None
    return width_model_from_dict(data)


def width_index(lines, reference, min_lines=MIN_INDEX_LINES):
    """Width of the lines relative to the reference

    The index is the median of the ratio of the FWHM of the lines to the
    FWHM of the `reference` model at their column and fiber, in all the
    detector ("total"), in the centre (the middle third of the columns and of
    the fibers) and in the corners (outside the middle third of the columns
    and of the fibers). A defocus makes the lines wider in the centre or in
    the corners, depending on its sign.

    Returns
    -------
    dict
        The index in the zones "total", "centre" and "corners" (None with
        fewer than `min_lines` lines in the zone), and the number of lines
        in each zone, "nlines", "ncentre" and "ncorners".
    """
    column = numpy.asarray(lines["column"], dtype=float)
    fiber = numpy.asarray(lines["fiber"], dtype=float)
    ratio = numpy.asarray(lines["fwhm"], dtype=float) / evaluate_width_model(reference, column, fiber)
    ncols, nfibers = reference["ncols"], reference["nfibers"]
    mid_col = (column >= ncols / 3) & (column <= 2 * ncols / 3)
    mid_fib = (fiber >= nfibers / 3) & (fiber <= 2 * nfibers / 3)
    zones = {"total": numpy.ones(len(ratio), dtype=bool), "centre": mid_col & mid_fib, "corners": ~mid_col & ~mid_fib}
    index = {}
    for zone, count in zip(WIDTH_ZONES, ("nlines", "ncentre", "ncorners")):
        mask = zones[zone]
        index[zone] = round(float(numpy.median(ratio[mask])), 4) if mask.sum() >= min_lines else None
        index[count] = int(mask.sum())
    return index


def width_index_header(header, index, reference_name):
    """Store the index of the width (see :func:`width_index`) in the header of fwhm_image"""
    header["FWREF"] = (reference_name, "Reference of the FWHM: mode, VPH and lamp")
    comments = {"total": "all the detector", "centre": "the centre", "corners": "the corners"}
    for zone, key in zip(WIDTH_ZONES, ("FWINDEX", "FWINDCEN", "FWINDCOR")):
        if index[zone] is not None:
            header[key] = (index[zone], f"FWHM / reference in {comments[zone]}")
    return header
