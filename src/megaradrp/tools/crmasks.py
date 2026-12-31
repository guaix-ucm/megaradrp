#
# Copyright 2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Find the cosmic rays of several raw images of the same target

The images are compared between them, see :mod:`megaradrp.processing.cosmicrays`.
The calibrations are optional: the structure of the bias, the bad pixels and the
response of the pixels are the same in all the images. The bad pixel mask, the
master bias and the slit flat are applied as in the recipes, and their identifiers
are written in the header of the masks. So the masks of an image can be computed
only once.

The output is a FITS file with the layout of the masks of the recipe
``MegaraCrDetection``: the extension ``CRMASK1`` is the mask of the first image,
``CRMASK2`` of the second... with 1 in the pixels with cosmic rays. They have the
shape of the trimmed image. The keyword ``IMGUUID`` of each extension is the UUID of
its raw image. The recipes use the file with ``method: meancr`` and its path in
``crmasks``; it does not have the masks of the methods ``mediancr``, ``meancrt`` and
``meancr2``.

The number of cosmic rays only depends on the exposure time. There is a warning if
an image has many more pixels than expected: probably the images are not equivalent,
because the target is not in one of them, or its flux or position changes. The rows
with a negative level in some image, at the borders of the detector, are not counted;
their number is in the keyword ``CRNROWS``, and there is a warning if there are many. A mask
without the warning can have errors too: see :mod:`megaradrp.tools.review_crmasks` to
review and correct the masks.
"""

import argparse
import datetime
import logging
import pathlib
import sys
import uuid

from astropy.io import fits
import numpy
from numina.array.defects import DefectTable
from numina.core import DataFrame, ObservationResult
from numina.exceptions import RecipeError
from numina.instrument.assembly import configure_obresult
from numina.processing import BadPixelCorrector

import megaradrp.processing.cosmicrays as cosmicrays
from megaradrp import __version__
from megaradrp.core.correctors import BPM_CORRECT_FLAGS
from megaradrp.datamodel import MegaraDataModel
from megaradrp.loader import load_drp
from megaradrp.processing.bias import BiasCorrector
from megaradrp.processing.slitflat import SlitFlatCorrector
from megaradrp.processing.trimover import OverscanCorrector, TrimImage, image_gains

_logger = logging.getLogger(__name__)

#: Keywords with the same value in all the images that are compared
SAME_KEYS = ("INSTRUME", "INSCONF", "INSMODE", "VPH", "RSPEED")
#: Keywords copied to the extension of each image
IMAGE_KEYS = ("DATE-OBS", "EXPTIME", "OBJECT", "BLCKUUID")
#: Keywords with the identifiers of the calibrations applied: bad pixel mask, bias and slit flat
CALIBRATION_KEYS = ("NUM-BPM", "NUM-BS", "NUM-SLTF")
# the masks are compressed in blocks of rows: 4 times smaller than row by row
TILE_ROWS = 257


def check_headers(headers, names):
    """Raise a ValueError if the images are not equivalent, warn if their exposure times differ"""
    if len(headers) < 2:
        raise ValueError("at least two images are needed to find their cosmic rays")
    for key in SAME_KEYS:
        values = [header.get(key) for header in headers]
        for name, value in zip(names, values):
            if value != values[0]:
                raise ValueError(
                    f"the images are not equivalent: {key} is {values[0]} in {names[0]}, {value} in {name}"
                )
    ids = [header.get("UUID") for header in headers]
    if len(set(ids)) < len(ids):
        raise ValueError("there are repeated images, or images without UUID")
    times = [header.get("EXPTIME", 0) for header in headers]
    if max(times) > 1.05 * min(times):
        _logger.warning("the exposure times are different, from %s to %s s", min(times), max(times))


def calibration_correctors(vph, master_bpm=None, master_bias=None, master_slitflat=None):
    """The correctors of the calibrations given, in the order of the recipes"""
    datamodel = MegaraDataModel()
    correctors = []
    if master_bpm is not None:
        if pathlib.Path(master_bpm).suffix == ".ecsv":
            bpm = DefectTable.from_ecsv(master_bpm)
            calibid = bpm.uuid
        else:
            bpm, header = fits.getdata(master_bpm, header=True)
            calibid = calibration_id(header, master_bpm)
        correctors.append(
            BadPixelCorrector(bpm, datamodel=datamodel, calibid=calibid, hwin=0, wwin=3, flags=BPM_CORRECT_FLAGS)
        )
    if master_bias is not None:
        data, header = fits.getdata(master_bias, header=True)
        calibid = calibration_id(header, master_bias)
        correctors.append(BiasCorrector(data, rspeed=header.get("RSPEED"), datamodel=datamodel, calibid=calibid))
    if master_slitflat is not None:
        data, header = fits.getdata(master_slitflat, header=True)
        if header.get("VPH", vph) != vph:
            raise ValueError(f"the slit flat is of {header['VPH']}, the images are of {vph}")
        correctors.append(SlitFlatCorrector(data, datamodel=datamodel, calibid=calibration_id(header, master_slitflat)))
    return correctors


def calibration_id(header, path):
    """UUID of a calibration, or its file name if it does not have it"""
    return header.get("UUID", pathlib.Path(path).name)


def load_images(paths, **calibrations):
    """Process raw images: zero level, trimming and the calibrations given

    Returns
    -------
    headers : list of astropy.io.fits.Header
        The headers of the raw images.
    arrays : list of numpy.ndarray
        The processed images, in ADU.
    gains : tuple of float
        The gains of the amplifiers.
    used : dict
        The keywords with the identifiers of the calibrations.
    """
    obresult = ObservationResult(instrument="MEGARA")
    obresult.frames = [DataFrame(filename=str(path)) for path in paths]
    configure_obresult(obresult, load_drp())
    detconf = obresult.configuration.get_property("detector.scan")
    headers = [fits.getheader(path) for path in paths]
    correctors = [OverscanCorrector(detconf), TrimImage(detconf)]
    correctors.extend(calibration_correctors(headers[0].get("VPH"), **calibrations))

    arrays = []
    for path, header in zip(paths, headers):
        img = fits.HDUList([fits.PrimaryHDU(fits.getdata(path).astype("float32"), header=header.copy())])
        for corrector in correctors:
            img = corrector.run(img)
        arrays.append(img[0].data)
    _, gain1, gain2 = image_gains(img, detconf)
    used = {key: img[0].header[key] for key in CALIBRATION_KEYS if key in img[0].header}
    return headers, arrays, (gain1, gain2), used


def masks_to_hdul(masks, headers, names, calibrations=None, negative=None):
    """FITS file with the mask of each image, and the keywords in `calibrations`

    The rows in `negative`, a boolean array, do not count in the warning of too many
    cosmic rays: see :func:`megaradrp.processing.cosmicrays.negative_rows`.
    """
    if negative is None:
        negative = numpy.zeros(masks.shape[1], dtype=bool)
    hdul = fits.HDUList([fits.PrimaryHDU()])
    hdr = hdul[0].header
    hdr["INSTRUME"] = "MEGARA"
    for key in SAME_KEYS[1:] + ("DATE-OBS", "OBJECT"):
        if key in headers[0]:
            hdr[key] = (headers[0][key], headers[0].comments[key])
    hdr["UUID"] = str(uuid.uuid4())
    hdr["NUMDRPV"] = (__version__, "MEGARA DRP version")
    hdr["CRMETHOD"] = (cosmicrays.METHOD_NAME, "Method used to find the cosmic rays")
    hdr["CRNSIGMA"] = (cosmicrays.NSIGMA, "Minimum excess over the others, in sigmas")
    hdr["CRMINFR"] = (cosmicrays.MIN_FRACTION, "Minimum excess, fraction of the signal")
    hdr["CRNIMG"] = (len(masks), "Number of images")
    hdr["CRNROWS"] = (int(numpy.count_nonzero(negative)), "Rows with a negative level in some image")
    if cosmicrays.too_many_negative_rows(negative):
        _logger.warning("%d rows have a negative level in some image: it may be damaged", hdr["CRNROWS"])
    for key, value in (calibrations or {}).items():
        hdr[key] = (value, "Calibration applied")
    for idx in range(1, len(masks) + 1):
        # read by numina.array.crmasks, the images are not scaled
        hdr[f"FLUXF{idx}"] = 1.0
    now = datetime.datetime.now(datetime.UTC).isoformat()
    hdr["HISTORY"] = f"Cosmic rays found by megaradrp-crmasks at {now}"
    for idx, (mask, header, name) in enumerate(zip(masks, headers, names), 1):
        hdu = fits.CompImageHDU(
            mask.astype("uint8"),
            name=f"CRMASK{idx}",
            compression_type="GZIP_1",
            tile_shape=(TILE_ROWS, mask.shape[1]),
        )
        hdu.header["IMGUUID"] = (header["UUID"], "UUID of the raw image")
        hdu.header["IMGFILE"] = name
        for key in IMAGE_KEYS:
            if key in header:
                hdu.header[key] = (header[key], header.comments[key])
        exptime = header.get("EXPTIME", 0)
        number, typical = int(numpy.count_nonzero(mask)), cosmicrays.typical_number(exptime)
        hdu.header["CRNPIX"] = (number, "Pixels with cosmic rays")
        hdu.header["CRNTYP"] = (round(typical), "Typical number for the exposure time")
        counted = int(numpy.count_nonzero(mask[~negative]))
        if counted > cosmicrays.maximum_number(exptime):
            _logger.warning(
                "%s has %d pixels with cosmic rays, the typical number is %d: check that the images are equivalent",
                name,
                counted,
                typical,
            )
        hdul.append(hdu)
        hdr["HISTORY"] = f"Image {header['UUID']}"
    return hdul


def compute_crmasks(paths, master_bpm=None, master_bias=None, master_slitflat=None):
    """Find the cosmic rays of the raw images in `paths`

    Parameters
    ----------
    paths : list of str or pathlib.Path
        At least two raw images of the same target and with the same configuration.
    master_bpm : str or pathlib.Path, optional
        Bad pixel mask, a table of defects with dates (ECSV) or a FITS image. Its
        pixels are corrected as in the recipes.
    master_bias, master_slitflat : str or pathlib.Path, optional

    Returns
    -------
    astropy.io.fits.HDUList

    Raises
    ------
    ValueError
        If the images are not equivalent, or the slit flat is of other VPH.
    """
    names = [pathlib.Path(path).name for path in paths]
    # before the images are processed
    check_headers([fits.getheader(path) for path in paths], names)
    headers, arrays, gains, used = load_images(
        paths, master_bpm=master_bpm, master_bias=master_bias, master_slitflat=master_slitflat
    )
    masks = cosmicrays.cosmic_ray_masks(arrays, *gains)
    return masks_to_hdul(masks, headers, names, used, cosmicrays.negative_rows(arrays, *gains))


def add_calibration_arguments(parser):
    """Options with the calibrations of :func:`load_images`"""
    parser.add_argument("--bpm", help="bad pixel mask, a table of defects (ECSV) or a FITS image")
    parser.add_argument("--bias", help="master bias")
    parser.add_argument("--slitflat", help="master slit flat, of the VPH of the images")


def main(args=None):
    parser = argparse.ArgumentParser(
        description="Find the cosmic rays of several raw images of the same target, comparing them. "
        "The masks can be used in the recipes with 'method: meancr' and 'crmasks'"
    )
    parser.add_argument("images", nargs="+", help="raw FITS images, two or more")
    parser.add_argument("-o", "--output", default="crmasks.fits", help="file with the masks (default: %(default)s)")
    add_calibration_arguments(parser)
    parser.add_argument("--overwrite", action="store_true", help="overwrite the output if it exists")
    args = parser.parse_args(args)

    logging.basicConfig(level=logging.WARNING, format="%(levelname)s: %(message)s")
    if pathlib.Path(args.output).exists() and not args.overwrite:
        parser.error(f"{args.output} exists, use --overwrite to replace it")
    try:
        hdul = compute_crmasks(args.images, master_bpm=args.bpm, master_bias=args.bias, master_slitflat=args.slitflat)
    except (OSError, ValueError, RecipeError) as error:
        print(f"{parser.prog}: error: {error}", file=sys.stderr)
        return 1
    hdul.writeto(args.output, overwrite=args.overwrite)
    for hdu in hdul[1:]:
        print(f"{hdu.name}: {hdu.header['CRNPIX']} pixels with cosmic rays in {hdu.header['IMGFILE']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
