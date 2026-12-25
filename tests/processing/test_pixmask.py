import astropy.io.fits as fits
import numpy
from numina.array.dqflags import DQFlag

from megaradrp.processing.aperture import ApertureExtractor
from megaradrp.processing.fiberflat import FlipLR
from megaradrp.processing.pixmask import PIXMASK_EXTNAME, bits_set, extract_pixmask, pixmask_hdu, resample_pixmask
from megaradrp.products.tracemap import GeometricTrace, TraceMap

SATURATED = int(DQFlag.SATURATED)
COSMIC = int(DQFlag.COSMIC)


def make_tracemap(offset=0.0):
    """Three fibers separated 6 pixels, the third one without a valid trace"""
    tracemap = TraceMap(instrument="MEGARA")
    tracemap.total_fibers = 4
    tracemap.ref_column = 20
    tracemap.global_offset = numpy.polynomial.Polynomial([offset])
    for fibid, center, valid in [(1, 10.0, True), (2, 16.0, True), (3, 22.0, False), (4, 28.0, True)]:
        fitparms = [center, 0.05] if valid else []
        tracemap.contents.append(GeometricTrace(fibid, 1, 0, 39, fitparms))
    return tracemap


def test_pixmask_hdu():
    """The bits are described in the header, the type has space for all of them"""
    hdu = pixmask_hdu(numpy.full((2, 3), COSMIC | SATURATED, dtype="int64"))
    assert hdu.name == PIXMASK_EXTNAME
    assert hdu.data.dtype == numpy.int16
    assert numpy.all(hdu.data == COSMIC | SATURATED)
    assert hdu.header["BIT8"] == "SATURATED"
    assert hdu.header.comments["BIT8"] == "Value 128"


def test_bits_set():
    assert bits_set(numpy.array([[0, 129], [256, 0]])) == [1, 128, 256]
    assert bits_set(numpy.zeros((2, 2), dtype="int16")) == []


def test_extract_pixmask():
    """A pixel flags the fibers whose trace is within three rows"""
    mask = numpy.zeros((40, 40), dtype="int16")
    # the trace of fiber 2 is in the row 17 in the column 20, the one of fiber 1 in the row 11
    mask[18, 20] = SATURATED
    # between two fibers, flags both
    mask[14, 21] = COSMIC
    # the fiber 3 is not valid
    mask[23, 22] = SATURATED
    result = extract_pixmask(mask, make_tracemap())
    assert result.shape == (4, 40)
    assert result[1, 20] == SATURATED
    assert result[0, 21] == result[1, 21] == COSMIC
    assert numpy.count_nonzero(result) == 3


def test_extract_pixmask_offset():
    """The offset of the traces is applied"""
    mask = numpy.zeros((40, 40), dtype="int16")
    mask[21, 20] = SATURATED
    assert not extract_pixmask(mask, make_tracemap()).any()
    result = extract_pixmask(mask, make_tracemap(offset=2.0))
    assert numpy.argwhere(result).tolist() == [[1, 20]]


def test_extract_pixmask_border():
    """The rows outside the image are not used"""
    mask = numpy.full((12, 40), SATURATED, dtype="int16")
    result = extract_pixmask(mask, make_tracemap())
    assert numpy.all(result[0] == SATURATED)
    assert not result[3].any()


def test_extract_and_flip():
    """The mask is extracted and flipped with the image"""
    mask = numpy.zeros((40, 40), dtype="int16")
    mask[16, 5] = SATURATED
    hdu = fits.PrimaryHDU(numpy.ones((40, 40)), header=fits.Header({"UUID": "image"}))
    img = fits.HDUList([hdu, fits.ImageHDU(name="FIBERS"), pixmask_hdu(mask)])
    rss = FlipLR()(ApertureExtractor(make_tracemap())(img))
    assert numpy.argwhere(rss[PIXMASK_EXTNAME].data).tolist() == [[1, 34]]


def test_extract_without_mask():
    hdu = fits.PrimaryHDU(numpy.ones((40, 40)), header=fits.Header({"UUID": "image"}))
    img = fits.HDUList([hdu, fits.ImageHDU(name="FIBERS")])
    rss = FlipLR()(ApertureExtractor(make_tracemap())(img))
    assert PIXMASK_EXTNAME not in rss


def test_resample_pixmask():
    """Each flag is resampled alone, the pixels hardly covered are not flagged"""
    mask = numpy.array([[0, SATURATED, SATURATED | COSMIC, 0]], dtype="int16")

    def resample(arr):
        # two pixels in one, the second pixel has 0.001 of the following one
        return numpy.array([[arr[0, 0] + arr[0, 1], arr[0, 2] + arr[0, 3], 0.001 * arr[0, 2]]])

    result = resample_pixmask(mask, 3, resample)
    assert result.tolist() == [[SATURATED, SATURATED | COSMIC, 0]]
    assert not resample_pixmask(numpy.zeros_like(mask), 3, resample).any()
