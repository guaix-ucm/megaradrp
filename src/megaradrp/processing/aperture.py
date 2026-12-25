#
# Copyright 2011-2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

import copy
import datetime
import logging
import sys

if sys.version_info[:2] <= (3, 10):
    datetime.UTC = datetime.timezone.utc

import numpy
import numpy.polynomial.polynomial as nppol
import astropy.io.fits as fits
import numina.array.trace.extract as extract
import numina.processing

from megaradrp.processing.pixmask import PIXMASK_EXTNAME, extract_pixmask, pixmask_hdu

_logger = logging.getLogger(__name__)

# temperature difference (K) between an image and a model map with a tail above which the tail may differ
TAIL_MAX_DTEMP = 3.0
# focus difference (FOCUS units, um) above which the tail may differ: at the lower end of the slit
# the tail grows ~10 % per 100 units
TAIL_MAX_DFOCUS = 150.0


def _night(date_obs):
    """The night of an observation: the date at the start of the night (dates from noon to noon)"""
    try:
        when = datetime.datetime.fromisoformat(str(date_obs))
    except ValueError:
        return None
    return (when - datetime.timedelta(hours=12)).date()


def check_model_conditions(trace_repr, header, max_dtemp=TAIL_MAX_DTEMP, max_dfocus=TAIL_MAX_DFOCUS):
    """Differences between the conditions of the image and those of a model map with a tail

    The tail of the profiles (model gaussboxtail) changes with the temperature of the instrument:
    within a night the focus follows the temperature and keeps it, but the model map should be of
    the same night and of a temperature within `max_dtemp` K of the image (SENTEMP4, the sensor of
    the pseudo-slit, which the focus law uses). The tail at the lower end of the slit also grows with
    the focus, so the focus of the image should be within `max_dfocus` units of the model map (a
    focus set by hand, for example). Model maps without the focus in their origin are not checked
    for it. Returns the differences found, as messages; none for other models or trace maps.
    """
    models = [m for m in getattr(trace_repr, "contents", []) if m.valid and isinstance(getattr(m, "model", None), dict)]
    if not any(m.model.get("model_name") == "gaussboxtail" for m in models):
        return []
    problems = []
    origin = getattr(trace_repr, "meta_info", {}).get("origin", {})
    night_model, night_image = _night(origin.get("date_obs")), _night(header.get("DATE-OBS"))
    if night_model and night_image and night_model != night_image:
        problems.append(f"the model map is of the night {night_model}, the image of {night_image}")
    temp_model, temp_image = getattr(trace_repr, "tags", {}).get("temp"), header.get("SENTEMP4")
    # a temperature of 0 K is the default of a missing keyword
    if temp_model is not None and temp_image and temp_model > -273:
        dtemp = temp_image - 273.15 - temp_model
        if abs(dtemp) > max_dtemp:
            problems.append(f"the temperature of the image differs by {dtemp:+.1f} K from the model map (SENTEMP4)")
    focus_model, focus_image = origin.get("focus"), header.get("FOCUS")
    if isinstance(focus_model, (int, float)) and isinstance(focus_image, (int, float)):
        dfocus = focus_image - focus_model
        if abs(dfocus) > max_dfocus:
            problems.append(f"the focus of the image differs by {dfocus:+.0f} from the model map (FOCUS)")
    return problems


def apextract(data, trace):
    """Extract apertures."""
    rss = numpy.empty((trace.shape[0], data.shape[1]), dtype="float32")
    for idx, r in enumerate(trace):
        ll = r[0]
        r = r[2] + 1
        sl = (slice(ll, r),)
        m = data[sl].sum(axis=0)
        rss[idx] = m
    return rss


def apextract_tracemap(data, tracemap):
    """Extract apertures using a tracemap.

    Consider that the nearest fiber could be far away if there
    are missing fibers.

    Parameters
    ----------

    data: ndarray
    tracemap: TraceMap

    """

    existing = [None]
    for t in tracemap.contents:
        if t.valid:
            existing.append(t)

    existing.append(None)
    # Compute borders
    borders = []
    far_dist = 100

    # Handle the first and last using centinels
    for t1, t2, t3 in zip(existing, existing[1:], existing[2:]):
        # Distance to contfibers # in box
        if t1 is None:
            d21 = far_dist
        else:
            d21 = (t2.fibid - t1.fibid) + (t2.boxid - t1.boxid)
        if t3 is None:
            d32 = far_dist
        else:
            d32 = (t3.fibid - t2.fibid) + (t3.boxid - t2.boxid)

        y2_off = t2.polynomial(tracemap.ref_column)
        t2_off = tracemap.global_offset(y2_off)
        t2_pol_off = t2.polynomial + t2_off

        # Right border
        pix_32 = None
        if d32 <= 2:
            y3_off = t3.polynomial(tracemap.ref_column)
            t3_off = tracemap.global_offset(y3_off)
            pix_32 = 0.5 * (t2_pol_off + t3.polynomial + t3_off)
            if d32 == 2:
                pix_32 = 0.5 * (pix_32 + t2_pol_off)
        elif d32 > 2:
            pix_32 = None

        pix_21 = None
        if d21 <= 2:
            y1_off = t1.polynomial(tracemap.ref_column)
            t1_off = tracemap.global_offset(y1_off)
            pix_21 = 0.5 * (t2_pol_off + t1.polynomial + t1_off)
            if d21 == 2:
                pix_21 = 0.5 * (pix_21 + t2_pol_off)
        elif d21 > 2:
            pix_21 = None

        if pix_32 is None and pix_21 is None:
            continue

        if pix_32 is None:
            # Recompute pix32 using pix_21
            pix_32 = t2_pol_off + (t2_pol_off - pix_21)

        if pix_21 is None:
            # Recompute pix21 using pix_32
            pix_21 = t2_pol_off - (pix_32 - t2_pol_off)

        borders.append((t2.fibid, pix_21, pix_32))

    nfibers = tracemap.total_fibers
    out = numpy.zeros((nfibers, data.shape[1]), dtype="float")
    rss = extract_simple_rss2(data, borders, out=out)

    return rss


def _extract_simple_rss(arr, borders, axis=0, out=None):

    # FIXME, this function is duplicated with extract.extract_simple_rss
    # FIXME: remove this function
    # If arr is not in native byte order, the C-extension won't work
    if arr.dtype.byteorder != "=":
        arr2 = arr.byteswap().view(arr.dtype.newbyteorder())
    else:
        arr2 = arr

    if axis == 0:
        arr3 = arr2
    elif axis == 1:
        arr3 = arr2.T
    else:
        raise ValueError("'axis' must be 0 or 1")

    if out is None:
        out = numpy.zeros((borders[-1][0], arr3.shape[1]), dtype="float")

    xx = numpy.arange(arr3.shape[1])

    # Borders contains a list of function objects
    for idx, b1, b2 in borders:
        bb1 = b1(xx)
        bb1[bb1 < -0.5] = -0.5
        bb2 = b2(xx)
        bb2[bb2 > arr3.shape[0] - 0.5] = arr3.shape[0] - 0.5
        extract.extract_simple_intl(arr3, xx, bb1, bb2, out[idx - 1])
    return out


# apextract_tracemap_2 = apextract_tracemap
extract_simple_rss2 = extract.extract_simple_rss


def shift_traces(trace_repr, offset):
    """The traces with an additional `offset`, a list of coefficients. The calibration is not modified"""
    if not offset:
        return trace_repr
    trace_repr = copy.copy(trace_repr)
    trace_repr.global_offset = trace_repr.global_offset + nppol.Polynomial(offset)
    # the extraction matrices of a ModelMap depend on the offset
    if hasattr(trace_repr, "_wcols"):
        trace_repr._wcols = None
    return trace_repr


class ApertureExtractor(numina.processing.Corrector):
    """A Node that extracts apertures.

    If the image has the extension ``PIXMASK``, the result has the mask of the
    fibers, see :mod:`megaradrp.processing.pixmask`. The other extensions,
    except ``FIBERS``, are dropped.
    """

    def __init__(self, trace_repr, datamodel=None, dtype="float32", processes=0, offset=None):

        trace_repr = shift_traces(trace_repr, offset)
        self.trace_repr = trace_repr
        self.processes = processes
        super(ApertureExtractor, self).__init__(datamodel=datamodel, calibid=trace_repr.uuid, dtype=dtype)

    def run(self, img):
        # workaround
        imgid = self.get_imgid(img)

        method_name = "simple"
        simple = True
        if hasattr(self.trace_repr, "aper_extract"):
            simple = False
            method_name = "advanced"
            for problem in check_model_conditions(self.trace_repr, img[0].header):
                _logger.warning("the tail of the profiles may differ in image %s: %s", imgid, problem)

        if simple:
            _logger.debug("simple aperture extraction")
            _logger.debug("extracting (apextract_tracemap) in image %s", imgid)
            _logger.debug("with trace map %s", self.calibid)
        else:
            _logger.debug("advanced aperture extraction")
            _logger.debug("extracting (apextract_model) in image %s", imgid)
            _logger.debug("with model map %s", self.calibid)

        _logger.debug("offsets are %s", self.trace_repr.global_offset.coef)
        if simple:
            rssdata = apextract_tracemap(img[0].data, self.trace_repr)
        else:
            rssdata = self.trace_repr.aper_extract(img[0].data, processes=self.processes)

        img[0].data = rssdata

        hdr = img[0].header

        hdr["NUM-APE"] = self.calibid
        hdr["history"] = f"Aperture extraction method {method_name}"
        hdr["history"] = f"Aperture extraction with {self.calibid}"
        hdr["history"] = f"Aperture extraction offsets are {self.trace_repr.global_offset.coef.tolist()}"
        tnow = datetime.datetime.now(datetime.UTC)
        hdr["history"] = f"Aperture extraction time {tnow.isoformat()}"

        # Update Fibers
        fibers_ext = img["FIBERS"]
        fibers_ext_headers = fibers_ext.header
        for aper in self.trace_repr.contents:
            # set the value only if invalid
            if not aper.valid:
                key = f"FIB{aper.fibid:03d}_V"
                fibers_ext_headers[key] = (aper.valid, "Fiber is invalid")
            key = f"FIB{aper.fibid:03d}S1"
            fibers_ext_headers[key] = (aper.start, "[pix] Start of trace")
            key = f"FIB{aper.fibid:03d}S2"
            fibers_ext_headers[key] = (aper.stop, "[pix] End of trace")

        newimg = fits.HDUList([img[0], fibers_ext])
        if PIXMASK_EXTNAME in img:
            newimg.append(pixmask_hdu(extract_pixmask(img[PIXMASK_EXTNAME].data, self.trace_repr)))
        return newimg
