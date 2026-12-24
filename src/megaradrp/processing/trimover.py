#
# Copyright 2011-2025 Universidad Complutense de Madrid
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

import numpy as np
import numpy
from scipy.interpolate import LSQUnivariateSpline
from scipy.ndimage import median_filter, uniform_filter1d
from astropy.io import fits


from numina.datamodel import get_imgid
from numina.exceptions import RecipeError
from numina.processing import Corrector

_logger = logging.getLogger(__name__)

#: Readout mode of the images without the keyword RSPEED
DEFAULT_MODE = "SLOW"


_direc = ["normal", "mirror"]

#: Columns of the prescan used for the zero level, counted from the first
#: column read (unbinned): the first ones carry a transient of the start of
#: the row, fixed, that the master bias would remove anyway.
PRESCAN_SKIP = 15
PRESCAN_WIDTH = 30
#: Rows of the running mean of the zero level. Out of the first ~15 rows read,
#: the zero level only changes slowly (~2 ADU along the frame), and the mean of
#: one row of the prescan has a noise of ~0.35 ADU: a short window adds bands of
#: that noise along the rows (0.1 ADU with 11 rows), that matter in faint
#: sources. In bright images the zero level follows the signal of the previous
#: rows (~1 ADU), that the window does not follow: 1e-4 of the signal.
ROW_WINDOW = 101
#: Methods of OverscanCorrector, the value of the keyword OVSCMETH.
OVERSCAN_METHODS = ("prescan", "spline")


def trimOut(img, detconf, direction="normal", out="trimmed.fits"):
    """
    :param img: original data to be trimmed. Can be either a string <path>, an ImageHDU or a numpy array
    :param direction: Can be either 'normal' or 'mirror'
    :param out: When the original data is a path, the returned value is a file too
    :return:
    """

    if issubclass(str, type(img)):
        with fits.open(img) as hdul:
            hdu = trim_and_o_array(hdul[0].data, detconf, direction=direction)
            fits.writeto(out, hdu, overwrite=True)

    elif isinstance(img, fits.PrimaryHDU):
        finaldata = trim_and_o_array(img.data, detconf, direction=direction)
        img.data = finaldata
        return img

    elif isinstance(img, numpy.ndarray):
        return trim_and_o_array(img, detconf, direction=direction)


def trim_and_o_array(array, detconf, direction="normal"):
    """Trim a MEGARA array with overscan."""

    if direction not in _direc:
        raise ValueError(f"{direction} must be either 'normal' or 'mirror'")

    if direction == "normal":

        def direcfun(x):
            return x

    else:
        direcfun = numpy.fliplr

    trim1 = get_conf_value(detconf, "trim1")
    trim2 = get_conf_value(detconf, "trim2")
    bng = get_conf_value(detconf, "bng")

    if bng not in [[1, 1], [1, 2], [2, 1], [2, 2]]:
        raise ValueError(f"{bng} must be one if '11', '12', '21, '22'")

    nr2 = ((trim1[0][1] - trim1[0][0]) + (trim2[0][1] - trim2[0][0])) // bng[0]
    nc2 = (trim1[1][1] - trim1[1][0]) // bng[1]
    nr = (trim1[0][1] - trim1[0][0]) // bng[0]

    trim1[0][0] //= bng[0]
    trim1[0][1] //= bng[0]
    trim2[0][0] //= bng[0]
    trim2[0][1] //= bng[0]

    trim1[1][0] //= bng[1]
    trim1[1][1] //= bng[1]
    trim2[1][0] //= bng[1]
    trim2[1][1] //= bng[1]

    finaldata = numpy.empty((nr2, nc2), dtype="float32")

    finY = trim1[0][1] + trim2[0][0]
    finaldata[:nr, :] = direcfun(array[: trim1[0][1], trim1[1][0] : trim1[1][1]])
    finaldata[nr:, :] = direcfun(array[trim2[0][0] : finY, trim2[1][0] : trim2[1][1]])

    return finaldata


def get_conf_value(conf_file, key):
    return conf_file[key]


def apextract_weights(data, weights, size=4096):
    """Extract apertures using a map of weights."""

    import multiprocessing as mp

    def decompress(tar_file):
        """
        :param tar_file: <str> name of the tar file
        :return: None
        """

        name = tar_file.fileobj.name.split(".tar")[0]
        # aux = tar_file.extractall(name+'/')
        return name

    processes = mp.cpu_count() - 2

    path = decompress(weights)

    pool = mp.Pool(processes=processes)
    results = [pool.apply_async(load_files_paralell, args=(ite, path)) for ite in range(size)]
    results = [p.get() for p in results]

    pool2 = mp.Pool(processes=processes)
    extracted_w = [pool2.apply_async(extract_w_paralell, args=(data[:, ite], results[ite])) for ite in range(size)]
    extracted_w = [p.get() for p in extracted_w]

    return numpy.array(extracted_w)


def load_files_paralell(col, path):
    """ "
    :param col: <str,int> name of the fits file. It is a counter
    :param path: <str> path where *.npz are
    :return: csr_matrix
    """
    from scipy.sparse import csr_matrix

    filename = f"{path}/{col}.npz"
    loader = numpy.load(filename)
    return csr_matrix((loader["data"], loader["indices"], loader["indptr"]), shape=loader["shape"])


def extract_w_paralell(img, mlist):
    """
    :param img: <fits>
    :param mlist: <list> one element of the csr_matrix
    :return: <ndarray> result of lsqr
    """

    from scipy.sparse.linalg import lsqr

    x = lsqr(mlist, img)
    return x[0]


class OverscanCorrector(Corrector):
    """A Corrector Node that subtracts the zero level of each row of a MEGARA image.

    With ``method="prescan"`` (the default), the zero level of a row is the
    mean of the columns 15-44 of its prescan, counted from the first column
    read, smoothed with a running mean of 101 rows. The prescan is read before
    the image pixels of its row, so it has no charge of the row. The serial
    overscan has: its first column gets ~1.4 % of the signal of the row, and
    columns 20-49 still 0.4-0.6 ADU per 10^4 ADU, so with bright images it
    gives a zero level a few ADU too high.

    With ``method="spline"``, the zero level is the method used up to
    megaradrp 0.30: a spline with one knot fitted to the mean of the 50
    columns of the serial overscan.

    The method is written in the keyword OVSCMETH. A master bias must be made
    with the same method as the images it corrects: the difference is
    ~0.7-0.8 ADU.
    """

    def __init__(self, detconf, datamodel=None, calibid="calibid-unknown", dtype="float32", method="prescan"):
        if method not in OVERSCAN_METHODS:
            raise ValueError(f"method must be one of {OVERSCAN_METHODS}, not {method!r}")
        self.method = method

        trim1 = get_conf_value(detconf, "trim1")
        trim2 = get_conf_value(detconf, "trim2")
        bng = get_conf_value(detconf, "bng")
        overscan1 = get_conf_value(detconf, "overscan1")
        overscan2 = get_conf_value(detconf, "overscan2")
        prescan1 = get_conf_value(detconf, "prescan1")
        prescan2 = get_conf_value(detconf, "prescan2")
        middle1 = get_conf_value(detconf, "middle1")
        middle2 = get_conf_value(detconf, "middle2")

        auxX, auxY, auxZ, auxT = self.data_binning(trim1, bng)
        middleX, middleY, middleZ, middleT = self.data_binning(middle1, bng)
        prescanX, prescanY, prescanZ, prescanT = self.data_binning(prescan1, bng)
        overscanX, overscanY, overscanZ, overscanT = self.data_binning(overscan1, bng)
        self.trim1 = (slice(auxX, auxY), slice(auxZ, auxT))
        self.orow1 = (slice(middleX, middleY), slice(middleZ, middleT))
        self.pcol1 = (slice(prescanX, prescanY), slice(prescanZ, prescanT))
        self.ocol1 = (slice(overscanX, overscanY), slice(overscanZ, overscanT))

        auxX, auxY, auxZ, auxT = self.data_binning(trim2, bng)
        middleX, middleY, middleZ, middleT = self.data_binning(middle2, bng)
        prescanX, prescanY, prescanZ, prescanT = self.data_binning(prescan2, bng)
        overscanX, overscanY, overscanZ, overscanT = self.data_binning(overscan2, bng)
        self.trim2 = (slice(auxX, auxY), slice(auxZ, auxT))
        self.orow2 = (slice(middleX, middleY), slice(middleZ, middleT))
        self.pcol2 = (slice(prescanX, prescanY), slice(prescanZ, prescanT))
        self.ocol2 = (slice(overscanX, overscanY), slice(overscanZ, overscanT))

        # Amplifier 1 reads towards column 0, amplifier 2 towards the last column
        skip = PRESCAN_SKIP // bng[1]
        end = (PRESCAN_SKIP + PRESCAN_WIDTH) // bng[1]
        pcols1, pcols2 = self.pcol1[1], self.pcol2[1]
        self.pwin1 = (self.pcol1[0], slice(pcols1.start + skip, pcols1.start + end))
        self.pwin2 = (self.pcol2[0], slice(pcols2.stop - end, pcols2.stop - skip))

        # self.test_image()
        super(OverscanCorrector, self).__init__(datamodel=datamodel, calibid=calibid, dtype=dtype)

    def data_binning(self, data, binning):
        """
        Axis:x --> factorX
        Axis:y --> factorY
        """
        factorX = 1.0 / binning[1]
        factorY = 1.0 / binning[0]
        x = int(factorY * data[0][0])
        y = int(factorY * data[0][1])
        z = int(factorX * data[1][0])
        t = int(factorX * data[1][1])

        return x, y, z, t

    def test_image(self):
        data = np.empty((4212, 4196), dtype="float32")
        data[self.pcol1] += 1
        data[self.orow1] += 10
        data[self.ocol1] += 100
        data[self.trim1] += 1000

        data[self.pcol2] += 5
        data[self.orow2] += 50
        data[self.ocol2] += 500
        data[self.trim2] += 5000

        fits.writeto("eq_estimado.fits", data, overwrite=True)

    def run(self, img):
        # imgid = self.get_imgid(img)
        data = img[0].data

        # p1 = data[self.pcol1].mean()
        # _logger.debug('prescan1 is %f', p1)
        # or1 = data[self.orow1].mean()
        # _logger.debug('row overscan1 is %f', or1)
        oc1 = np.median(data[self.ocol1])
        _logger.debug("median col overscan1 is %f", oc1)
        # avg = (p1 + or1 + oc1) / 3.0

        oc2 = np.median(data[self.ocol2])
        _logger.debug("median col overscan2 is %f", oc2)

        hdr = img["primary"].header
        hdr["NUM-OVPE"] = self.calibid
        hdr["OVSCMETH"] = (self.method, "Zero level of the rows: prescan or spline")
        hdr["history"] = f"Overscan correction with {self.calibid}"
        tnow = datetime.datetime.now(datetime.UTC)
        hdr["history"] = f"Overscan correction time {tnow.isoformat()}"
        hdr["history"] = f"Median of col overscan1 is {oc1}"
        hdr["history"] = f"Median of col overscan2 is {oc2}"

        if self.method == "prescan":
            for label, region, trim in (("prescan1", self.pwin1, self.trim1), ("prescan2", self.pwin2, self.trim2)):
                level, nbad = self.prescan_level(data, region)
                data[trim] -= level[:, numpy.newaxis]
                cols = region[1]
                _logger.debug(
                    "zero level from %s, columns %d-%d, median %f", label, cols.start, cols.stop - 1, np.median(level)
                )
                hdr["history"] = (
                    f"Zero level from {label} columns {cols.start}-{cols.stop - 1}, "
                    f"running mean of {ROW_WINDOW} rows, median {np.median(level):.3f}"
                )
                if nbad:
                    hdr["history"] = f"{label}: {nbad} deviant rows replaced by the running median"
            return img

        _logger.debug("compute spline for overscan1")
        fit1, spl1 = self.eval_spline_amp1(data)
        data[self.trim1] -= fit1[:, numpy.newaxis]

        _logger.debug("compute spline for overscan2")
        fit2, spl2 = self.eval_spline_amp2(data)
        data[self.trim2] -= fit2[:, numpy.newaxis]

        hdr["history"] = "Overscan1 correction is spline3"
        hdr["history"] = "Overscan2 correction is spline3"

        for spl, label in zip([spl1, spl2], ["overscan1", "overscan2"]):
            k, c, deg = spl._eval_args
            hdr["history"] = f"{label} deg {deg}"
            hdr["history"] = f"{label} knots {k.tolist()}"
            hdr["history"] = f"{label} coeffs {c.tolist()}"

        return img

    @staticmethod
    def prescan_level(data, region, window=ROW_WINDOW, nsig=5.0):
        """Zero level of each row from the prescan columns in `region`.

        The mean of the columns of each row, with the rows that deviate more
        than `nsig` sigma from a running median replaced by it, smoothed with a
        running mean of `window` rows.

        Returns
        -------
        level : numpy.ndarray
            Zero level of each row.
        nbad : int
            Number of rows replaced.
        """
        value = data[region].mean(axis=1, dtype="float64")
        ref = median_filter(value, size=window, mode="nearest")
        resid = value - ref
        sigma = max(1.4826 * np.median(np.abs(resid)), 0.05)
        bad = np.abs(resid) > nsig * sigma
        value[bad] = ref[bad]
        return uniform_filter1d(value, window, mode="nearest"), int(bad.sum())

    def fit_spline_amp1(self, data):

        region = self.ocol1
        u = numpy.arange(region[0].start, region[0].stop)
        v = data[region].mean(axis=1)
        knots1 = [1200]
        spl1 = LSQUnivariateSpline(u, v, knots1, k=3)
        return spl1

    def eval_spline_amp1(self, data):
        spl1 = self.fit_spline_amp1(data)
        region = self.ocol1
        u = numpy.arange(region[0].start, region[0].stop)
        fit1 = spl1(u)
        return fit1, spl1

    def fit_spline_amp2(self, data):
        region = self.ocol2
        u = numpy.arange(region[0].start, region[0].stop)
        v = data[region].mean(axis=1)
        knots2 = [3100]
        spl2 = LSQUnivariateSpline(u, v, knots2, k=3)
        return spl2

    def eval_spline_amp2(self, data):
        spl2 = self.fit_spline_amp2(data)
        region = self.ocol2
        u = numpy.arange(region[0].start, region[0].stop)
        fit2 = spl2(u)
        return fit2, spl2


class TrimImage(Corrector):
    """A Corrector Node that trims MEGARA images."""

    def __init__(self, detconf, datamodel=None, calibid="calibid-unknown", dtype="float32"):
        self.detconf = detconf
        super(TrimImage, self).__init__(datamodel=datamodel, calibid=calibid, dtype=dtype)

    def run(self, img):
        imgid = self.get_imgid(img)
        _logger.debug("trimming image %s", imgid)

        img[0] = trimOut(img[0], self.detconf)
        hdr = img["primary"].header
        hdr["NUM-TRIM"] = self.calibid
        hdr["history"] = f"Trimming correction with {self.calibid}"
        tnow = datetime.datetime.now(datetime.UTC)
        hdr["history"] = f"Trimming correction time {tnow.isoformat()}"

        return img


def image_gains(img, detconf):
    """The readout mode of an image and the gains of its two amplifiers

    Parameters
    ----------
    img : HDUList
        The readout mode is its keyword ``RSPEED``, an image without it is
        taken as :data:`DEFAULT_MODE`.
    detconf : dict
        Configuration of the detector. Its key ``gain`` has, for each readout
        mode, the gains in electrons per ADU of the amplifiers 1 (lower half
        of the trimmed image) and 2 (upper half).

    Returns
    -------
    mode : str
    gain1, gain2 : float

    Raises
    ------
    RecipeError
        If the gain of the readout mode of the image is not known.
    """
    gains = detconf["gain"]
    mode = img["primary"].header.get("RSPEED")
    if mode is None:
        mode = DEFAULT_MODE
        _logger.warning("image %s has no RSPEED, its gain is the one of %s", get_imgid(img), mode)
    try:
        gain1, gain2 = gains[mode]
    except KeyError:
        known = ", ".join(gains)
        raise RecipeError(
            f"the gain of the readout mode RSPEED={mode!r} of image {get_imgid(img)} "
            f"is not known, the modes are {known}"
        ) from None
    return mode, gain1, gain2


class GainCorrector(Corrector):
    """A Corrector Node that converts MEGARA images from ADU to electrons.

    The gain is the one of the readout mode of each image, its keyword
    ``RSPEED``. An image without the keyword is taken as ``SLOW``.

    Parameters
    ----------
    detconf : dict
        Configuration of the detector, with the gains of each readout mode,
        see :func:`image_gains`.
    datamodel : DataModel, optional
    calibid : str
        Identifier of the configuration, recorded in the header.
    dtype : str
        Type of the corrected data.
    """

    def __init__(self, detconf, datamodel=None, calibid="calibid-unknown", dtype="float32"):
        self.detconf = detconf
        super(GainCorrector, self).__init__(datamodel=datamodel, calibid=calibid, dtype=dtype)

    def run(self, img):
        imgid = self.get_imgid(img)
        mode, gain1, gain2 = image_gains(img, self.detconf)
        _logger.debug("gain correction in image %s, readout mode %s", imgid, mode)

        # img[0] = trimOut(img[0], self.detconf)
        hdr = img["primary"].header
        hdr["NUM-GAIN"] = self.calibid
        hdr["BUNIT"] = "ELECTRON"

        part = img[0].data.shape[0] // 2

        img[0].data[:part] *= gain1
        img[0].data[part:] *= gain2

        hdr["history"] = f"Gain correction with {self.calibid}"
        tnow = datetime.datetime.now(datetime.UTC)
        hdr["history"] = f"Gain correction time {tnow.isoformat()}"
        hdr["history"] = f"Gain correction readout mode {mode}"
        hdr["history"] = f"Gain1 correction value {gain1}"
        hdr["history"] = f"Gain2 correction value {gain2}"
        return img
