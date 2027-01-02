#
# Copyright 2016-2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Corrector for wavelength calibration"""

import copy
import datetime
import logging
import sys
import warnings
import uuid

if sys.version_info[:2] <= (3, 10):
    datetime.UTC = datetime.timezone.utc

import numpy
from numpy.polynomial.polynomial import Polynomial, polyval
import astropy.wcs
import astropy.io.fits as fits

import numina.datamodel as dm
import numina.array.utils as utils
from numina.processing import Corrector
from numina.array.interpolation import SteffenInterpolator

from megaradrp.instrument import WLCALIB_PARAMS
from megaradrp.processing.pixmask import PIXMASK_EXTNAME, resample_pixmask

_logger = logging.getLogger(__name__)


class SimpleWcs1D:
    """Store parameters of a simple 1D WCS"""

    def __init__(self, crval=0, crpix=0, cdelt=1, ctype="", cunit="", **kwargs):
        self.crval = crval
        self.crpix = crpix
        self.cdelt = cdelt
        self.ctype = ctype
        self.cunit = cunit

    def create_internal_wcs_(self):
        # Not using units, only when writing in the header
        w = astropy.wcs.WCS(naxis=2, fix=False)
        w.wcs.crpix = [self.crpix, 0.0]
        w.wcs.cdelt = [self.cdelt, 1.0]
        w.wcs.crval = [self.crval, 0.0]
        w.wcs.ctype = ["AWAV", " "]
        return w


def shift_wavelengths(solutionwl, offset):
    """The calibration with an additional `offset`, which is subtracted from the wavelengths

    `offset` is a list with the coefficients of a polynomial in the number of the
    fiber, in Angstrom. The calibration is not modified.
    """
    if not numpy.any(offset):
        return solutionwl
    solutionwl = copy.copy(solutionwl)
    solutionwl.global_offset = solutionwl.global_offset + Polynomial(offset)
    return solutionwl


class WavelengthCalibrator(Corrector):
    """A Node that applies wavelength calibration."""

    def __init__(self, solutionwl, datamodel=None, dtype="float32"):

        super(WavelengthCalibrator, self).__init__(datamodel=datamodel, calibid=solutionwl.calibid, dtype=dtype)

        self.solutionwl = solutionwl

    def run(self, rss):

        newrss = calibrate_wl_rss_megara(rss, self.solutionwl, dtype=self.dtype, span=2, inplace=True)
        return newrss


def calibrate_wl_rss_megara(rss, solutionwl, dtype="float32", span=0, inplace=False):
    """Apply wavelength calibration to a RSS

    Parameters
    ----------

    rss: astropy.io.fits.HDUList
        A Row stacked Spectra MEGARA image, not WL calibrated
    solutionwl: megaradrp.products.wavecalibration.WavelengthCalibration
        A wavelength calibration solution
    dtype: str
        Convertible to numpy.dtype
    span: int
        Remove `span` pixels at both sides of the resampled image
    inplace: bool
        The input RSS is modified inplace, if False, a copy is made

    Returns
    -------
    rss: astropy.io.fits.HDUList
        A Row stacked Spectra MEGARA image, WL calibrated
    """

    imgid = dm.get_imgid(rss)
    _logger.debug("wavelength calibration in image %s", imgid)
    _logger.debug("with wavecalib %s", solutionwl.calibid)
    _logger.debug("offsets are %s", solutionwl.global_offset.coef)

    current_vph = rss[0].header["VPH"]
    current_insmode = rss[0].header["INSMODE"]

    _logger.debug("Current INSMODE is %s, VPH is %s", current_insmode, current_vph)
    if current_insmode in WLCALIB_PARAMS and current_vph in WLCALIB_PARAMS[current_insmode]:
        wvpar_dict = WLCALIB_PARAMS[current_insmode][current_vph]
        _logger.info("precomputed wl parameters are %s", wvpar_dict)
    else:
        msg = "insmode {} grism {} is not defined in megaradrp.instrument.WLCALIB_PARAMS".format(
            current_insmode, current_vph
        )
        raise ValueError(msg)

    targetwcs = SimpleWcs1D(**wvpar_dict)
    npix = wvpar_dict["npix"]

    result = calibrate_wl_rss(rss, solutionwl, npix, targetwcs, dtype=dtype, span=span, inplace=inplace)
    return result


def calibrate_wl_rss(rss, solutionwl, npix, targetwcs, dtype="float32", span=0, inplace=False):
    """Apply wavelength calibration to a RSS

    Parameters
    ----------

    rss: astropy.io.fits.HDUList
        A Row stacked Spectra MEGARA image, not WL calibrated
    solutionwl: megaradrp.products.wavecalibration.WavelengthCalibration
        A wavelength calibration solution
    npix: int
        Number of channels of the calibrated RSS
    targetwcs: SimpleWcs1D
        Common WCS solution
    dtype: str
        Convertible to numpy.dtype
    span: int
        Remove `span` pixels at both sides of the resampled image
    inplace: bool
        The input RSS is modified inplace, if False, a copy is made

    Returns
    -------
    rss: astropy.io.fits.HDUList
        A Row stacked Spectra MEGARA image, WL calibrated
    """

    if not inplace:
        # This is a new HDUList
        rss = copy.deepcopy(rss)

    imgid = dm.get_imgid(rss)
    _logger.debug("wavelength calibration in image %s", imgid)
    _logger.debug("with wavecalib %s", solutionwl.calibid)
    _logger.debug("offsets are %s", solutionwl.global_offset.coef)

    # Target WCS
    re_wcs = targetwcs.create_internal_wcs_()

    _logger.debug("Resample RSS")
    final, limits = resample_rss_flux(rss[0].data, solutionwl, npix, re_wcs, span=span, fill=0)

    rss[0].data = final.astype(dtype)

    hdr = rss[0].header
    _logger.debug("Add WCS headers")
    rss_add_wcs(hdr, targetwcs.crval, targetwcs.cdelt, targetwcs.crpix)
    try:
        header_add_barycentric_correction(hdr, key="B")
    except KeyError as error:
        _logger.warning("Missing key %s, cannot add barycentric correction", error)
    _logger.debug("Add calibration headers")
    hdr["NUM-WAV"] = solutionwl.calibid
    hdr["history"] = f"Wavelength calibration with {solutionwl.calibid}"
    hdr["history"] = "Wavelength offsets are {}".format(solutionwl.global_offset.coef.tolist())
    hdr["history"] = f"Wavelength calibration time {datetime.datetime.now(datetime.UTC).isoformat()}"
    hdr["history"] = f"Resample span={span}"
    # Update UUID
    hdr["UUID"] = str(uuid.uuid4())

    # Update other HDUs if needed
    # dtype here can be int16 or uint8
    map_data = numpy.zeros_like(final, dtype="int16")

    # keywords of the FIBERS extension: FIB%03dW1 and FIB%03dW2, the
    # spectral coverage of the fibers, and FIB%03d_V, False for the fibers
    # without a valid solution
    fiber_keys = {}
    for fibid, (lower, upper) in limits:
        idx = fibid - 1
        map_data[idx, lower : upper + 1] = 1
        fiber_keys[f"FIB{fibid:03d}W1"] = (lower + 1, "Start of spectral coverage")
        fiber_keys[f"FIB{fibid:03d}W2"] = (upper + 1, "End of spectral coverage")

    calibrated = {fibid for fibid, _ in limits}
    # fibers without solution, missing, whose solution did not pass the
    # quality checks, or that could not be resampled
    not_calibrated = (
        solutionwl.error_fitting
        + solutionwl.missing_fibers
        + solutionwl.invalid_fibers()
        + [fibsol.fibid for fibsol in solutionwl.contents if fibsol.fibid not in calibrated]
    )
    for fibid in not_calibrated:
        fiber_keys[f"FIB{fibid:03d}_V"] = (False, None)

    fibers_ext = rss["FIBERS"]
    fibers_ext.header = updated_header(fibers_ext.header, fiber_keys)

    rss_map = fits.ImageHDU(data=map_data, name="WLMAP")

    rss.append(rss_map)

    if PIXMASK_EXTNAME in rss:
        pixmask = rss[PIXMASK_EXTNAME]
        flags = resample_pixmask(
            pixmask.data, npix, lambda arr: resample_rss_flux(arr, solutionwl, npix, re_wcs, span=span, fill=0)[0]
        )
        # only in the coverage of the fibers
        flags[map_data == 0] = 0
        pixmask.data = flags
    return rss


def updated_header(header, values):
    """A copy of `header` with the keywords in `values` updated or added at the end

    `values` maps each keyword to its value and comment; with comment
    None, an existing keyword keeps its comment. The header is built at
    once: adding each new keyword to a large header (as the FIBERS extension
    of a RSS, with several keywords per fiber) is slow, astropy reindexes
    the header after each insertion.
    """
    values = dict(values)
    cards = []
    for card in header.cards:
        if card.keyword in values:
            value, comment = values.pop(card.keyword)
            cards.append(fits.Card(card.keyword, value, card.comment if comment is None else comment))
        else:
            cards.append(card)
    cards.extend(fits.Card(key, value, comment or "") for key, (value, comment) in values.items())
    return fits.Header(cards)


def interpolate_bad_pixels(arr):
    """Replace the pixels not finite of each row by linear interpolation along the row

    Returns the array (a copy if any pixel is replaced) and the number of
    pixels and rows replaced. A row without finite pixels is set to 0.
    """
    bad = ~numpy.isfinite(arr)
    if not bad.any():
        return arr, 0, 0
    arr = numpy.array(arr, dtype=float)
    x = numpy.arange(arr.shape[1])
    rows = numpy.flatnonzero(bad.any(axis=1))
    for idx in rows:
        good = ~bad[idx]
        if good.any():
            arr[idx, ~good] = numpy.interp(x[~good], x[good], arr[idx, good])
        else:
            arr[idx] = 0.0
    return arr, int(bad.sum()), len(rows)


def rss_add_wcs(hdr, crval, cdelt, crpix):
    """Add MEGARA 2D wavelength calibration headers"""
    c_crpix = "Pixel coordinate of reference point"
    c_cunit = "Units of coordinate increment and value"
    unit = "Angstrom"
    c_crval = "Coordinate value at reference point"
    c_cdelt = "Coordinate increment at reference point"
    hdr["CRPIX1"] = crpix, c_crpix
    hdr["CRVAL1"] = crval, c_crval
    hdr["CDELT1"] = cdelt, c_cdelt
    hdr["CUNIT1"] = unit, c_cunit
    hdr["CTYPE1"] = "AWAV", "Air wavelength (linear)"

    hdr["CRPIX2"] = 0.0, c_crpix
    hdr["CRVAL2"] = 0.0, c_crval
    hdr["CDELT2"] = 1.0, c_cdelt
    hdr["CTYPE2"] = ""

    hdr["SPECSYS"] = "TOPOCENT"
    hdr["SSYSOBS"] = "TOPOCENT"
    return hdr


def create_internal_wcs_(wlr0, delt, crpix):
    # Not using units, only when writing in the header
    w = astropy.wcs.WCS(naxis=2, fix=False)
    w.wcs.crpix = [crpix, 0.0]
    w.wcs.cdelt = [delt, 1.0]
    w.wcs.crval = [wlr0, 0.0]
    w.wcs.ctype = ["AWAV", " "]

    return w


def header_add_barycentric_correction(hdr, key="B", out=None):
    """Add WCS keywords with barycentric correction

    Raises
    ------
    KeyError
        If a required keyword is missing
    TypeError
        If the header does not contain a spectral axis
    """
    from astropy.coordinates import SkyCoord, EarthLocation
    import astropy.time
    import astropy.constants as cons

    # Header must have DATE-OBS
    for kreq in ["DATE-OBS", "RADEG", "DECDEG"]:
        if kreq not in hdr:
            raise KeyError(f"Keyword '{kreq}' not found.")

    if "OBSGEO-X" not in hdr and "OBSGEO-B" not in hdr:
        warnings.warn("OBSGEO- keywords not defined, using default values for GTC", RuntimeWarning)
        # Geocentric coordinates of GTC, see issue #333
        # Only one set of coordinates is written, wcslib finds the
        # geodetic coordinates computed by astropy inconsistent by 3 m
        hdr["OBSGEO-X"] = (5327285.0921, "[m] Observation X-position")
        hdr["OBSGEO-Y"] = (-1718777.1125, "[m] Observation Y-position")
        hdr["OBSGEO-Z"] = (3051786.7327, "[m] Observation Z-position")

    # Get main WCS
    wcs0 = astropy.wcs.WCS(hdr, fix=False)
    if wcs0.wcs.spec == -1:
        # We don't have a spec axis
        raise TypeError("Header does not contain spectral axis")
    obsgeo_xyz = wcs0.wcs.obsgeo[:3]
    if numpy.all(numpy.isfinite(obsgeo_xyz)):
        gtc = EarthLocation.from_geocentric(*obsgeo_xyz, unit="m")
    else:
        # Only OBSGEO-B/L/H, with fix=False the geocentric
        # coordinates are not computed from them
        gtc = EarthLocation.from_geodetic(lon=hdr["OBSGEO-L"], lat=hdr["OBSGEO-B"], height=hdr["OBSGEO-H"])
    date_obs = astropy.time.Time(wcs0.wcs.dateobs, format="fits")
    # if frame='fk5', we need to pass the epoch and equinox
    sc = SkyCoord(ra=hdr["RADEG"], dec=hdr["DECDEG"], unit="deg")
    rv = sc.radial_velocity_correction(obstime=date_obs, location=gtc)
    factor = (1 + rv / cons.c).to("").value

    if out is None:
        out = hdr

    out[f"WCSNAME{key}"] = "Barycentric correction"
    # out['CNAME1{}'.format(key)] = 'AxisV'
    out[f"CTYPE1{key}"] = hdr["CTYPE1"]
    out[f"CRPIX1{key}"] = hdr["CRPIX1"]
    out[f"CRVAL1{key}"] = hdr["CRVAL1"] * factor
    out[f"CDELT1{key}"] = hdr["CDELT1"] * factor
    out[f"CUNIT1{key}"] = hdr["CUNIT1"]

    for keyword in ["CRPIX2", "CRVAL2", "CDELT2", "CTYPE2"]:
        try:
            out[f"{keyword}{key}"] = hdr[f"{keyword}"]
        except KeyError:
            # Ignore non-existing key
            pass

    out[f"VELOSYS{key}"] = rv.to("m / s").value
    out[f"SPECSYS{key}"] = "BARYCENT"
    out[f"SSYSOBS{key}"] = "TOPOCENT"
    return out


def resample_rss_flux(arr, solutionwl, npix, finalwcs, span=0, fill=0):
    """Resample array according to a wavelength calibration solution

    Parameters
    ----------

    arr: numpy.ndarray
        A Row stacked Spectra MEGARA image, not WL calibrated
    solutionwl: megaradrp.products.wavecalibration.WavelengthCalibration
        A wavelength calibration solution
    npix: int
        Number of channels of the calibrated RSS
    finalwcs: astropy.wcs.WCS
        WCS solution of the final array
    span: int
        Remove `span` pixels at both sides of the resampled image
    fill: int
        Value used to fill the values removed by `span`

    Returns
    -------
    rss_resampled:  numpy.ndarray
        A resample array
    limits: a list of tuples
        Contains the fiberid and a pair with the first and last valid pixel (0-based)

    The fibers with an invalid solution, or with a solution whose
    wavelength does not increase along the detector, are not resampled:
    their rows are 0 and they are not in `limits`. The pixels not finite
    are interpolated from their neighbours in the fiber before resampling;
    the flux is accumulated along the fiber, a NaN would spread to the
    rest of the spectrum.
    """

    nfibers = arr.shape[0]
    nsamples = arr.shape[1]

    # Use only the spectral axis
    subwcs = finalwcs.sub(["spectral"])

    # wl_max,  = subwcs.all_pix2world([npix], 1)

    # 0-based index
    new_x = numpy.arange(npix)
    (new_wl,) = subwcs.all_pix2world(new_x, 0)

    # 0-based left borders
    old_x_borders_0 = numpy.arange(-0.5, nsamples)
    # 1-based left borders
    old_x_borders_1 = old_x_borders_0 + 1.0  # following FITS criterium

    # In AA
    new_wl_borders = pixel_borders(new_wl)

    arr, nbad, nrows = interpolate_bad_pixels(arr)
    if nbad:
        _logger.warning(
            "%d pixels not finite in %d fibers, interpolated from their neighbours before resampling", nbad, nrows
        )

    accum_flux = numpy.empty((nfibers, nsamples + 1))
    accum_flux[:, 1:] = numpy.cumsum(arr, axis=1)
    accum_flux[:, 0] = 0.0
    rss_resampled = numpy.zeros((nfibers, npix))
    limits = []

    for fibsol in solutionwl.contents:

        if not fibsol.valid:
            # a solution that did not pass the quality checks: the fiber
            # is left empty, as a fiber without solution
            continue

        fibid = fibsol.fibid
        idx = fibid - 1

        # small correction defined in master_wlcalib_XXX_XX-X.json
        # applied to a copy, the solution is not modified
        coeff = numpy.array(fibsol.solution.coeff, dtype=float)
        offset_wavelength = solutionwl.global_offset(fibid)
        coeff[0] -= offset_wavelength

        # Polynomial returns AA
        old_wl_borders = polyval(old_x_borders_1, coeff)
        if numpy.any(numpy.diff(old_wl_borders) <= 0):
            _logger.warning(
                "the wavelength of the solution of fiber %d does not increase along the detector, "
                "the fiber is not resampled",
                fibid,
            )
            continue
        # 0-based, AA
        (ss_vals,) = subwcs.all_world2pix(old_wl_borders[[0, -1]], 0)
        # s1 is the 0-based pixel that contains the lower limit
        # s2 is the 0-based pixel that contains the upper limit
        s1, s2 = ss_vals
        s1 = utils.coor_to_pix_1d(s1)
        s2 = utils.coor_to_pix_1d(s2)
        lower = max(0, min(s1, npix - 1))
        upper = max(0, min(s2, npix - 1))

        if lower > upper:
            warnings.warn("lower limit is > upper limit", RuntimeWarning)

        # We need a monotonic interpolator
        # linear would work, we use a cubic interpolator
        interpolator = SteffenInterpolator(old_wl_borders, accum_flux[idx], extrapolate="border")

        if lower + span > upper - span:
            warnings.warn("lower limit + span is > upper limit - span", RuntimeWarning)

        fl_borders = interpolator(new_wl_borders)
        rss_resampled[idx] = fl_borders[1:] - fl_borders[:-1]
        # Expand the border to remove `span` pixels
        # in both sides, to avoid high variance
        rss_resampled[idx, lower : lower + span] = fill
        rss_resampled[idx, upper + 1 - span : upper + 1] = fill
        limits.append((fibid, (lower + span, upper - span)))

    return rss_resampled, limits


def pixel_borders(arr):
    import numina.array.wavecalib.resample as W

    return W.map_borders(arr)
