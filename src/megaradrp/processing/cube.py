#
# Copyright 2017-2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Construction of data cubes from the RSS of the LCB

The fibers of the LCB sample the sky in a hexagonal grid. The cube is
obtained resampling, at each wavelength, the values of the fibers in a
rectangular grid of square pixels. The resampling uses hex-splines,
the splines of the hexagonal grid:

    D. Van De Ville et al., 'Hex-Splines: A Novel Spline Family for
    Hexagonal Lattices', IEEE Transactions on Image Processing 13, 6 (2004)

The hex-spline of order `p` that interpolates the values of the fibers
is integrated over each pixel of the rectangular grid. The order 1 (the
indicator function of the hexagon) gives a nearest neighbor
interpolation; the order 2 gives a linear interpolation. With these
orders the coefficients of the hex-spline are the values of the fibers.
The order 3 gives a quadratic interpolation, its coefficients are the
solution of a linear system (:func:`hexspline3_coefficients`).

The extensions of the RSS with a value per fiber and wavelength, the
spectral coverage (WLMAP), the mask of the fiber flat (FLATMASK) and the
mask of the pixels (PIXMASK), are converted to the geometry of the cube
(:func:`flagged_cube`).

The command line tool ``megaradrp-cube`` (:func:`main`) converts a RSS
file in a cube file.
"""

import argparse
import copy
import re
import warnings

from astropy.io import fits
import astropy.units as u
import astropy.wcs
import numpy as np
from scipy import ndimage, signal, sparse
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

from megaradrp.instrument.focalplane import FocalPlaneConf

# from megaradrp.datamodel import MegaraDataModel
from megaradrp.core.utils import atleast_2d_last
from megaradrp.processing.fiberflat import FLAT_MASK_EXTNAME, ZERO_ORDER_MASK_EXTNAME
from megaradrp.processing.pixmask import PIXMASK_EXTNAME, bits_set
import megaradrp.processing.fixrss as fixrss
import megaradrp.processing.hexgrid as hg
import megaradrp.processing.hexspline as hspline
import megaradrp.instrument.constants as cons

# Helper function for equivalence conversion
GTC_PLATESCALE = u.plate_scale(cons.GTC_FC_A_PLATESCALE)
# Size scale of the spaxel grid in arcseconds
HEX_SCALE = cons.SPAXEL_SCALE.to(u.arcsec, GTC_PLATESCALE).value

# extension with the spectral coverage of each fiber, > 0 where the fiber has data
WLMAP_EXTNAME = "WLMAP"
# extensions with the bit mask of the fiber flat (ZOMASK in the fiber flats made before FLATMASK) and
# with the quality of the pixels, and the type of the mask of the cube
MASK_EXTNAMES = {FLAT_MASK_EXTNAME: "uint8", ZERO_ORDER_MASK_EXTNAME: "uint8", PIXMASK_EXTNAME: "int16"}
# a pixel of the cube is flagged if the fibers flagged contribute more than this fraction of its value
MASK_THRESHOLD = 0.01
# keywords of the WCS of the cube, copied to the extensions converted to the geometry of the cube
_WCS_KEYWORD = re.compile(
    r"(WCSAXES|WCSNAME|CTYPE\d|CUNIT\d|CRPIX\d|CRVAL\d|CDELT\d|PC\d_\d|LONPOLE|LATPOLE|RADESYS|EQUINOX"
    r"|SPECSYS|SSYSOBS|VELOSYS)[A-Z]?$"
)


def calc_matrix_from_fiberconf(fpconf, refid=614):
    """
    Compute the positions of the fibers in the hexagonal grid

    The positions are in units of the distance between fibers
    (the size of a spaxel), relative to the reference fiber.

    Parameters
    ----------
    fpconf : megaradrp.instrument.focalplane.FocalPlaneConf
        Focal plane configuration, with the positions of the fibers
        in mm or in arcsec
    refid : int, optional
        Fiber ID of the reference fiber, the origin of the grid
        coordinates. Fiber 614 is in the lower left corner of the LCB

    Returns
    -------
    r0l : numpy.ndarray
        Positions (x, y) of the connected fibers, an array of shape
        (2, number of connected fibers), in the order of
        `fpconf.connected_fibers()`
    ref : tuple of float
        Position (x, y) of the reference fiber relative to the center
        of the focal plane, in grid units

    """

    # TODO: This should be in FIBERCONFS...
    spos1_x = []
    spos1_y = []
    for fiber in fpconf.connected_fibers():
        spos1_x.append(fiber.x)
        spos1_y.append(fiber.y)
    spos1_x = np.asarray(spos1_x)
    spos1_y = np.asarray(spos1_y)

    # FIBER in LOW LEFT corner is 614
    ref_fiber = fpconf.fibers[refid]
    minx, miny = ref_fiber.x, ref_fiber.y
    if fpconf.funit == "arcsec":
        # arcsec
        ascale = HEX_SCALE
    else:
        # mm
        # fpconf.funit == 'mm'
        ascale = cons.SPAXEL_SCALE.to(u.mm).value
    ref = minx / ascale, miny / ascale
    rpos1_x = (spos1_x - minx) / ascale
    rpos1_y = (spos1_y - miny) / ascale
    r0l_1 = np.array([rpos1_x, rpos1_y])
    return r0l_1, ref


def hexspline3_coefficients(r0l, zval):
    """
    Coefficients of the hex-spline of order 3 that interpolates values

    The hex-spline of order 3 is not interpolating: its value in a point
    of the grid is a weighted mean of the coefficients of the point and of
    its 6 neighbors (:data:`megaradrp.processing.hexspline.HEXSPLINE3_LATTICE`).
    The coefficients are the solution of this linear system.

    The system includes the points of the grid next to the points in
    `r0l` (:func:`megaradrp.processing.hexgrid.hexgrid_outer_points`),
    with the mean of the values of their neighbors. Their coefficients
    are discarded. Without them, the values outside `r0l` would be
    zero, and the coefficients of the points of the border would be
    too large.

    Parameters
    ----------
    r0l : numpy.ndarray
        Positions (x, y) of the points of the hexagonal grid, an array
        of shape (2, npoints), in units of the distance between points
    zval : numpy.ndarray
        Values in the points, an array of shape (npoints,) or
        (npoints, nwl)

    Returns
    -------
    numpy.ndarray
        Coefficients of the points of `r0l`, with the shape of `zval`

    """
    zval = np.asarray(zval, dtype=float)
    outer, neighbors = hg.hexgrid_outer_points(r0l)
    zouter = np.array([zval[nb].mean(axis=0) for nb in neighbors]).reshape((-1,) + zval.shape[1:])
    pos = np.concatenate([r0l, outer], axis=1)
    npos = pos.shape[1]
    # the second neighbors are at sqrt(3), where the hex-spline is zero
    pairs = cKDTree(pos.T).query_pairs(1.5, output_type="ndarray")
    eta0, eta1 = hspline.HEXSPLINE3_LATTICE
    rows = np.concatenate([np.arange(npos), pairs[:, 0], pairs[:, 1]])
    cols = np.concatenate([np.arange(npos), pairs[:, 1], pairs[:, 0]])
    vals = np.concatenate([np.full(npos, eta0), np.full(2 * len(pairs), eta1)])
    matrix = sparse.csc_array((vals, (rows, cols)), shape=(npos, npos))
    coeffs = splu(matrix).solve(np.concatenate([zval, zouter]))
    return coeffs[: r0l.shape[1]]


def create_cube(r0l, zval, p=1, target_scale=1.0):
    """
    Resample values in a hexagonal grid to a rectangular grid

    The result is the least-squares approximation, with B-splines of
    degree `p` - 1 in the rectangular grid, of the hex-spline of order `p`
    that interpolates the values in the hexagonal grid. The integral over
    each pixel of the hex-spline is postfiltered with the inverse of the
    B-spline of degree 2 `p` - 1, and the result is sampled with the
    B-spline of degree `p` - 1. For `p` = 1 and `p` = 2 the samples
    equal the coefficients of the B-spline.

    Parameters
    ----------
    r0l : numpy.ndarray
        Positions (x, y) of the points of the hexagonal grid, an array
        of shape (2, npoints), in units of the distance between points
    zval : numpy.ndarray
        Values in the points, an array of shape (npoints,) or
        (npoints, nwl), with the wavelength in the last axis
    p : {1, 2, 3}
        Order of the hex-spline, 1 for nearest neighbor interpolation,
        2 for linear interpolation, 3 for quadratic interpolation
    target_scale : float, optional
        Size of the pixels of the rectangular grid, in units of the
        distance between points

    Returns
    -------
    numpy.ndarray
        Array of shape (ny, nx, nwl). The pixel (0, 0) is the lower
        left corner of the rectangle that covers the hexagons of
        all the points (see :func:`megaradrp.processing.hexgrid.hexgrid_extremes`).
        The values are not scaled by the area of the pixels

    Raises
    ------
    ValueError
        If `p` > 3

    """
    # geometry
    # Interpolation method. Allowed values are:
    # P = 1 NN
    # P = 2 Linear
    # P = 3 Quadratic
    if p > 3:
        raise ValueError("p > 3 not implemented")

    rr1 = target_scale * np.array([[1.0, 0], [0, 1]])  # Unit scale

    # compute extremes of hexgrid to rectangular grid
    # with pixel size 'scale'

    (i1min, i1max), (j1min, j1max) = hg.hexgrid_extremes(r0l, target_scale)

    # Rectangular grid
    mk1 = np.arange(i1min, i1max + 1)
    mk2 = np.arange(j1min, j1max + 1)
    crow = len(mk1)
    ccol = len(mk2)
    # Result image
    # Add third last axis
    zval2 = atleast_2d_last(zval)
    # disp axis is last axis...
    dk = np.zeros((crow, ccol, zval2.shape[-1]))
    # print('result shape is ', dk.shape)
    # r1k = rr1 @ sk
    sk = np.flipud(np.transpose([np.tile(mk1, len(mk2)), np.repeat(mk2, len(mk1))]).T)  # x y
    r1k = np.dot(rr1, sk)

    # Prefiltering
    # For p = 1, prefilter coefficients with p = 1, coeff = 1
    # For p = 2, prefilter coefficients with p = 2, coeff = 1
    # No prefiltering in zval2 is required if p <= 2
    if p == 3:
        zval2 = hexspline3_coefficients(r0l, zval2)

    rbs = hspline.rescaling_kernel(p, scale=target_scale)

    # Loop to compute integrals...
    for s, r in zip(sk.T, r1k.T):
        allpos = -(r0l - r[:, np.newaxis])
        we = np.abs((rbs.ev(allpos[1], allpos[0])))
        dk[s[1] - i1min, s[0] - j1min] = np.sum(we[:, np.newaxis] * zval2, axis=0)

    # Postfiltering
    # For p = 1, final image in NN, postfilter coefficients with n = 1
    # For p = 2, final image is linear, postfilter coefficients with n = 3
    #
    if p == 1:
        # Coefficients post filtering to n = 2 * p - 1 == 1
        cpk = dk
        # Nearest-neighbor samples equal to coefficients
        img = cpk
    elif p == 2:
        # Coefficients post filtering to n = 2 * p - 1 == 3
        cpk = np.zeros_like(dk)
        # last axis
        for k in range(dk.shape[-1]):
            cpk[..., k] = signal.cspline2d(dk[..., k])
        # Linear samples equal to coefficients
        img = cpk
    elif p == 3:
        # Coefficients post filtering to n = 2 * p - 1 == 5
        cpk = dk
        for axis in (0, 1):
            cpk = ndimage.spline_filter1d(cpk, order=5, axis=axis, mode="reflect")
        # Samples of the quadratic B-spline
        img = cpk
        for axis in (0, 1):
            img = ndimage.convolve1d(img, [1 / 8, 6 / 8, 1 / 8], axis=axis, mode="reflect")
    else:
        raise ValueError("p > 3 not implemented")

    return img


def create_cube_from_array(rss_data, fiberconf, p=1, target_scale_arcsec=1.0, conserve_flux=True):
    """
    Create a cube array from a 2D or 1D array and focal plane configuration

    Only the connected fibers are used, the row of the fiber with
    ID `fibid` is `fibid - 1`.

    Parameters
    ----------
    rss_data : numpy.ndarray
        RSS data, an array of shape (nfibers, nwl), or (nfibers,) for
        a single wavelength
    fiberconf : megaradrp.instrument.focalplane.FocalPlaneConf
        Focal plane configuration, with the positions of the fibers
    p : {1, 2, 3}, optional
        Order of the interpolation, 1 for nearest neighbor, 2 for linear,
        3 for quadratic
    target_scale_arcsec : float, optional
        Size of the pixels of the cube, in arcsec
    conserve_flux : bool, optional
        If True, the values are multiplied by the area of a pixel
        divided by the area of a fiber, so that the cube has the same
        flux as the fibers. If False, the values are a surface
        brightness, the flux in the area of a fiber

    Returns
    -------
    numpy.ndarray
        Cube of float32, of shape (nwl, ny, nx), the wavelength is the
        first axis (the last in FITS)

    """

    target_scale = target_scale_arcsec / HEX_SCALE
    conected = fiberconf.connected_fibers()
    rows = [conf.fibid - 1 for conf in conected]

    rss_data = atleast_2d_last(rss_data)

    region = rss_data[rows, :]

    r0l, _ = calc_matrix_from_fiberconf(fiberconf)
    cube_data = create_cube(r0l, region[:, :], p, target_scale)

    if conserve_flux:
        # scale with areas
        cube_data *= target_scale**2 / hg.HA_HEX
    # Move axis to put WL first
    # so that is last in FITS
    result = np.moveaxis(cube_data, 2, 0)
    return result.astype("float32")


def flagged_cube(flags, fiberconf, p=1, target_scale_arcsec=1.0, threshold=MASK_THRESHOLD):
    """Pixels of the cube with a contribution of flagged fibers

    The flags of the fibers are resampled as the values of the fibers in
    :func:`create_cube_from_array`, without flux conservation: the result
    in each pixel is the fraction of its value that comes from the fibers
    flagged. With `p` = 1 the fraction is 0 or 1; with `p` = 2 and `p` = 3
    the flags spread to the neighbouring pixels.

    Each different set of flagged fibers is resampled only once.

    Parameters
    ----------
    flags : numpy.ndarray
        Boolean array of shape (nfibers, nwl)
    fiberconf : megaradrp.instrument.focalplane.FocalPlaneConf
        Focal plane configuration, with the positions of the fibers
    p : {1, 2, 3}, optional
        Order of the interpolation
    target_scale_arcsec : float, optional
        Size of the pixels of the cube, in arcsec
    threshold : float, optional
        A pixel is flagged if the fraction is larger than `threshold`

    Returns
    -------
    numpy.ndarray
        Boolean array of shape (nwl, ny, nx), the shape of the cube
    """
    flags = atleast_2d_last(np.asarray(flags) != 0)
    rows = [conf.fibid - 1 for conf in fiberconf.connected_fibers()]
    patterns, inverse = np.unique(flags[rows], axis=1, return_inverse=True)
    inverse = np.ravel(inverse)
    # the flags of the unconnected fibers are not used
    expanded = np.zeros((flags.shape[0], patterns.shape[1]))
    expanded[rows] = patterns
    fraction = create_cube_from_array(
        expanded, fiberconf, p=p, target_scale_arcsec=target_scale_arcsec, conserve_flux=False
    )
    return (fraction > threshold)[inverse]


def _cube_extension(data, header, cube_header, name):
    """Extension with `data` in the geometry of the cube, with the WCS of the cube"""
    hdu = fits.ImageHDU(data, header=header, name=name)
    for card in cube_header.cards:
        if _WCS_KEYWORD.match(card.keyword):
            hdu.header[card.keyword] = (card.value, card.comment)
    return hdu


def create_cube_from_rss(rss, p=1, target_scale_arcsec=1.0, conserve_flux=True, mask_threshold=MASK_THRESHOLD):
    """
    Create a cube HDUList from a RSS HDUList

    The positions of the fibers are read from the extension FIBERS. The
    cube has the header and the extensions of the RSS, with a WCS of
    three axes: the two sky axes of the WCS of FIBERS, with the size of
    the pixels of the cube, and the spectral axis of the primary header
    of the RSS. Each WCS of the primary header (the main and the
    alternatives) gives a WCS of the cube.

    The extensions with a value per fiber and wavelength are converted
    to the geometry of the cube (see :func:`flagged_cube`), with the WCS
    of the cube:

    - WLMAP, the spectral coverage, is 1 in the pixels of the cube where
      the fibers without data contribute at most `mask_threshold` of the
      value, inside the field of view, and 0 elsewhere.
    - FLATMASK (or ZOMASK), the mask of the fiber flat, and PIXMASK, the
      mask of the pixels, have in each pixel of the cube the bits of the
      fibers that contribute more than `mask_threshold` of its value.

    Parameters
    ----------
    rss : astropy.io.fits.HDUList
        RSS of the LCB, with the extension FIBERS
    p : {1, 2, 3}, optional
        Order of the interpolation, 1 for nearest neighbor, 2 for linear,
        3 for quadratic
    target_scale_arcsec : float, optional
        Size of the pixels of the cube, in arcsec
    conserve_flux : bool, optional
        If True, the cube has the same flux as the fibers,
        see :func:`create_cube_from_array`
    mask_threshold : float, optional
        Fraction of the value of a pixel of the cube above which the
        flags of the fibers (no coverage, bits of the mask) are
        set in the pixel

    Returns
    -------
    astropy.io.fits.HDUList
        Cube, with the wavelength in the third axis of FITS
    """

    fiberconf = FocalPlaneConf.from_img(rss)
    result_arr = create_cube_from_array(
        rss[0].data, fiberconf, p=p, target_scale_arcsec=target_scale_arcsec, conserve_flux=conserve_flux
    )

    cube = copy.deepcopy(rss)
    cube[0].data = result_arr

    sky_header = rss["FIBERS"].header.copy()
    spec_header = rss[0].header
    # Update values of sky WCS
    # CRPIX1, CRPIX2
    # CDELT1, CDELT2
    # minx, miny
    # After shifting the array
    # refpixel is -i1min, -j1min
    target_scale = target_scale_arcsec / HEX_SCALE
    r0l, (refx, refy) = calc_matrix_from_fiberconf(fiberconf)
    (i1min, i1max), (j1min, j1max) = hg.hexgrid_extremes(r0l, target_scale)
    # 0-based position of the center of the field in the cube
    crpix_x = -refx / target_scale - j1min
    crpix_y = -refy / target_scale - i1min
    # Map the center of original field, CRPIX is 1-based
    sky_header["CRPIX1"] = crpix_x + 1
    sky_header["CRPIX2"] = crpix_y + 1
    sky_header["CDELT1"] = -target_scale_arcsec / 3600.0
    sky_header["CDELT2"] = target_scale_arcsec / 3600.0

    # Merge headers
    # 2D from FIBERS
    # WL from PRIMARY
    merge_wcs(sky_header, spec_header, out=cube[0].header)

    # Extensions with a value per fiber and wavelength
    kwds = dict(p=p, target_scale_arcsec=target_scale_arcsec, threshold=mask_threshold)
    if WLMAP_EXTNAME in rss:
        wlmap = rss[WLMAP_EXTNAME]
        # the field of view: pixels with at least half of their value from the fibers
        inside = flagged_cube(np.ones((wlmap.data.shape[0], 1)), fiberconf, p, target_scale_arcsec, threshold=0.5)
        covered = inside & ~flagged_cube(wlmap.data <= 0, fiberconf, **kwds)
        hdu = _cube_extension(covered.astype("uint8"), wlmap.header, cube[0].header, WLMAP_EXTNAME)
        hdu.header["COMMENT"] = "1 in the pixels of the cube with data from all their fibers"
        cube[WLMAP_EXTNAME] = hdu
    for extname, dtype in MASK_EXTNAMES.items():
        if extname not in rss:
            continue
        mask = rss[extname].data
        result = np.zeros(result_arr.shape, dtype=dtype)
        for bit in bits_set(mask):
            result[flagged_cube(mask & bit, fiberconf, **kwds)] |= bit
        cube[extname] = _cube_extension(result, rss[extname].header, cube[0].header, extname)

    # done
    return cube


def merge_wcs(hdr_sky, hdr_spec, out=None):
    """Merge sky WCS with spectral WCS

    The result has a WCS of three axes for each WCS of `hdr_spec`
    (the main and the alternatives, as B): the axes 1 and 2 are the axes
    of the main WCS of `hdr_sky`, the axis 3 is the axis 1 of the
    WCS of `hdr_spec`.

    Parameters
    ----------
    hdr_sky : astropy.io.fits.Header
        Header with the sky WCS, of two axes
    hdr_spec : astropy.io.fits.Header
        Header with the spectral WCS in the axis 1, as the header
        of a RSS
    out : astropy.io.fits.Header, optional
        Header updated with the merged WCS. If None, a copy
        of `hdr_spec` is updated

    Returns
    -------
    astropy.io.fits.Header
        The header with the merged WCS

    """
    if out is None:
        hdr = hdr_spec.copy()
    else:
        hdr = out

    # ignore a spurious warning in astropy
    # https://github.com/astropy/astropy/issues/15814
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            category=astropy.wcs.FITSFixedWarning,
            message=r".*END keyrecord.*",
        )
        all_wcs = astropy.wcs.find_all_wcs(hdr_spec)

    wcsnames = [w.wcs.alt for w in all_wcs]
    for ss in wcsnames:
        merge_wcs_alt(hdr_sky, hdr_spec, hdr, spec_suffix=ss)
    return hdr


def merge_wcs_alt(hdr_sky, hdr_spec, out, spec_suffix=" "):
    """Merge sky WCS with spectral WCS, for one WCS of `hdr_spec`

    Parameters
    ----------
    hdr_sky : astropy.io.fits.Header
        Header with the sky WCS, of two axes
    hdr_spec : astropy.io.fits.Header
        Header with the spectral WCS in the axis 1
    out : astropy.io.fits.Header
        Header updated with the merged WCS
    spec_suffix : str, optional
        Key of the WCS of `hdr_spec`, " " for the main WCS

    Returns
    -------
    astropy.io.fits.Header
        `out`, with the merged WCS

    """

    hdr = out
    if spec_suffix == " ":
        sf = ""
    else:
        sf = spec_suffix
    # Extend header for third axis
    c_crpix = "Pixel coordinate of reference point"
    c_cunit = "Units of coordinate increment and value"
    wcsname_s = f"WCSNAME{sf}"
    if wcsname_s in hdr:
        prev = wcsname_s
    else:
        prev = f"CTYPE1{sf}"

    hdr.set(f"WCSAXES{sf}", value=3, before=prev)
    if sf != "":
        hdr.set(f"WCSNAME{sf}", value="", after="PC3_3")
        hdr.set(f"CTYPE1{sf}", value="", after=f"WCSNAME{sf}")
        hdr.set(f"CRPIX1{sf}", value=1.0, after=f"CTYPE1{sf}")
        hdr.set(f"CRVAL1{sf}", value=0.0, after=f"CRPIX1{sf}")
        hdr.set(f"CDELT1{sf}", value=1.0, after=f"CRVAL1{sf}")
    hdr.set(f"CUNIT1{sf}", value="deg", comment=c_cunit, after=f"CDELT1{sf}")
    hdr.set(f"CTYPE2{sf}", after=f"CUNIT1{sf}")
    if sf != "":
        hdr.set(f"CRPIX2{sf}", value=1.0, after=f"CTYPE2{sf}")
        hdr.set(f"CRVAL2{sf}", value=0.0, after=f"CRPIX2{sf}")
        hdr.set(f"CDELT2{sf}", value=1.0, after=f"CRVAL2{sf}")
    hdr.set(f"CUNIT2{sf}", value="deg", comment=c_cunit, after=f"CDELT2{sf}")
    hdr.set(f"CRPIX2{sf}", value=1, comment=c_crpix, after=f"CTYPE2{sf}")
    hdr.set(f"CTYPE3{sf}", after=f"CUNIT2{sf}")
    hdr.set(f"CRPIX3{sf}", value=1, comment=c_crpix, after=f"CTYPE3{sf}")
    hdr.set(f"CRVAL3{sf}", after=f"CRPIX3{sf}")
    hdr.set(f"CDELT3{sf}", after=f"CRVAL3{sf}")
    hdr.set(f"CUNIT3{sf}", comment=c_cunit, after=f"CDELT3{sf}")
    c_pc = "Coordinate transformation matrix element"
    hdr.set(f"PC1_1{sf}", value=1.0, comment=c_pc, after=f"CUNIT3{sf}")
    hdr.set(f"PC1_2{sf}", value=0.0, comment=c_pc, after=f"PC1_1{sf}")
    hdr.set(f"PC2_1{sf}", value=0.0, comment=c_pc, after=f"PC1_2{sf}")
    hdr.set(f"PC2_2{sf}", value=1.0, comment=c_pc, after=f"PC2_1{sf}")
    hdr.set(f"PC3_3{sf}", value=1.0, comment=c_pc, after=f"PC2_2{sf}")

    # Mapping, which keyword comes from each header
    mappings = [
        ("CRPIX3", "CRPIX1", sf, 0),
        ("CDELT3", "CDELT1", sf, 0),
        ("CRVAL3", "CRVAL1", sf, 0),
        ("CTYPE3", "CTYPE1", sf, 0),
        ("CRPIX1", "CRPIX1", "", 1),
        ("CDELT1", "CDELT1", "", 1),
        ("CRVAL1", "CRVAL1", "", 1),
        ("CTYPE1", "CTYPE1", "", 1),
        ("CUNIT3", "CUNIT1", sf, 0),
        ("PC1_1", "PC1_1", "", 1),
        ("PC1_2", "PC1_2", "", 1),
        ("CRPIX2", "CRPIX2", "", 1),
        ("CDELT2", "CDELT2", "", 1),
        ("CRVAL2", "CRVAL2", "", 1),
        ("CTYPE2", "CTYPE2", "", 1),
        ("CUNIT2", "CUNIT2", "", 1),
        ("PC2_1", "PC2_1", "", 1),
        ("PC2_2", "PC2_2", "", 1),
        ("LONPOLE", "LONPOLE", "", 1),
        ("LATPOLE", "LATPOLE", "", 1),
        ("RADESYS", "RADESYS", "", 1),
        ("EQUINOX", "EQUINOX", "", 1),
        ("WCSNAME", "WCSNAME", sf, 0),
        ("specsys", "SPECSYS", sf, 0),
        ("ssysobs", "SSYSOBS", sf, 0),
        ("velosys", "VELOSYS", sf, 0),
    ]

    hdr_in = dict()
    hdr_in[0] = hdr_spec
    hdr_in[1] = hdr_sky

    for dest, orig, key, idx in mappings:
        hdr_orig = hdr_in[idx]
        korig = orig + key
        kdest = dest + sf
        try:
            hdr[kdest] = hdr_orig[korig], hdr_orig.comments[korig]
        except KeyError:
            # Ignoring errors. Copy only if keyword exists
            pass

    return hdr


def main(args=None):
    """Convert a RSS file in a cube file, the command line tool ``megaradrp-cube``

    By default, the rotation of the sky WCS is recomputed from the
    instrument position angle (keyword IPA of the primary header),
    the pixels have 0.3 arcsec, the interpolation is nearest neighbor
    and the flux is conserved. With ``--fix-missing``, the values of
    fiber 623 are interpolated from the fibers around it
    (:func:`megaradrp.processing.fixrss.fix_missing_fiber`).

    Parameters
    ----------
    args : list of str, optional
        Command line arguments, `sys.argv` if None
    """

    # parse command-line options
    parser = argparse.ArgumentParser(prog="convert_rss_cube")
    # positional parameters

    methods = {"nn": 1, "linear": 2, "quadratic": 3}

    parser.add_argument("rss", help="RSS file with fiber traces", type=str)
    parser.add_argument(
        "-p", "--pixel-size", type=float, default=0.3, metavar="PIXEL_SIZE", help="Pixel size in arc seconds"
    )
    parser.add_argument("-o", "--outfile", default="cube.fits", help="Name of the output cube file")
    parser.add_argument("-d", "--disable-scaling", action="store_true", help="Disable flux conservation")
    parser.add_argument(
        "-m", "--method", action="store", choices=list(methods), default="nn", help="Method of interpolation"
    )
    parser.add_argument(
        "--wcs-pa-from-header", action="store_true", help="Use PA angle from header", dest="pa_from_header"
    )
    parser.add_argument("--fix-missing", action="store_true", help="Interpolate missing fibers")

    args = parser.parse_args(args=args)

    target_scale = args.pixel_size  # Arcsec
    p = methods[args.method]
    print(f'interpolation method is "{args.method}"')
    print("target scale is", target_scale, "arcsec")
    conserve_flux = not args.disable_scaling

    with fits.open(args.rss) as rss:
        if not args.pa_from_header:
            # Doing it here so the change is propagated to
            # all alternative coordinates
            print("recompute WCS from IPA")
            ipa = rss["PRIMARY"].header["IPA"]
            rss["FIBERS"].header = fixrss.recompute_wcs(rss["FIBERS"].header, ipa=ipa)
        if args.fix_missing:
            fibid = 623
            print(f"interpolate fiber {fibid}")
            rss = fixrss.fix_missing_fiber(rss, fibid)

        cube = create_cube_from_rss(rss, p, target_scale, conserve_flux=conserve_flux)

    cube.writeto(args.outfile, overwrite=True)


if __name__ == "__main__":

    main()
