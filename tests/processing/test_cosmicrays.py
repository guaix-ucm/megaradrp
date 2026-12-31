import logging

import astropy.io.fits as fits
import numpy
import pytest
from numina.exceptions import RecipeError

from megaradrp.processing.cosmicrays import (
    CosmicRayMean,
    check_masks_images,
    cosmic_ray_masks,
    find_cosmic_rays,
    masks_images,
    maximum_number,
    negative_rows,
    row_scales,
)

GAINS = (1.76, 1.63)
SHAPE = (60, 400)
CENTERS = (15, 21, 45)


def make_images(nimages=3, levels=(1000.0, 50.0, 20000.0), factors=None, shifts=None, line=0.0, line_factors=None):
    """Images in electrons of three fibers with a continuum and a line, with noise"""
    rng = numpy.random.default_rng(1234)
    rows, cols = numpy.mgrid[: SHAPE[0], : SHAPE[1]]
    images = []
    for idx in range(nimages):
        factor = factors[idx] if factors is not None else numpy.ones(3)
        shift = shifts[idx] if shifts is not None else 0.0
        line_level = line * (line_factors[idx] if line_factors is not None else 1.0)
        image = numpy.zeros(SHAPE)
        for center, level, scale in zip(CENTERS, levels, factor):
            spectrum = level * scale + line_level * numpy.exp(-0.5 * ((cols - 200 - shift) / 1.53) ** 2)
            image += numpy.exp(-0.5 * ((rows - center) / 1.2) ** 2) * spectrum
        images.append(rng.poisson(image) + rng.normal(0, 3.4, SHAPE))
    return numpy.stack(images).astype("float32")


def adu(images):
    gain = numpy.repeat(GAINS, SHAPE[0] // 2)[:, numpy.newaxis]
    return [image / gain for image in images]


def masks_of(images):
    scales, level, _ = row_scales(images)
    return find_cosmic_rays(images / scales, scales, level)


def test_no_cosmic_rays():
    images = make_images()
    assert masks_of(images).sum() <= 1
    combine = CosmicRayMean(*GAINS)
    result = combine(adu(images))
    assert result[0] == pytest.approx(numpy.mean(adu(images), axis=0), rel=1e-3, abs=0.5)
    assert sum(combine.counts) <= 1


@pytest.mark.parametrize("nimages", [2, 3, 4, 6])
def test_cosmic_rays(nimages):
    """They are removed in the background and in the fibers, also in the same pixel of two of three images"""
    images = make_images(nimages)
    expected = numpy.mean(adu(images), axis=0)
    images[0, 5:8, 50:53] += 3000
    images[1, 14:17, 100:102] += 5000
    images[0, 44:46, 300:304] += 40000
    if nimages > 2:
        images[1, 5:8, 51:54] += 2000
    combine = CosmicRayMean(*GAINS)
    mean, _, number = combine(adu(images))
    noise = numpy.sqrt(numpy.clip(expected, 0, None) + 3.4**2)
    assert numpy.all(numpy.abs(mean - expected) < 6 * noise)
    assert number[6, 50] == nimages - 1
    assert number[15, 100] == nimages - 1
    assert number[44, 301] == nimages - 1
    if nimages > 2:
        assert number[6, 51] == nimages - 2
        # the value comes from only one image
        assert combine.repaired[6, 51] == (nimages == 3)
        assert not combine.repaired[15, 100]


def test_changes_of_flux():
    """The changes of the flux of each fiber between the images are not cosmic rays"""
    factors = [(1.0, 1.0, 1.0), (0.5, 1.5, 0.6), (1.6, 0.8, 1.7)]
    images = make_images(factors=factors)
    assert masks_of(images).sum() <= 1
    # a cosmic ray over the changes. The pixel of the mean has the level of the three images
    expected = numpy.mean(images, axis=0)
    images[0, 45, 100] += 30000
    combine = CosmicRayMean(*GAINS)
    mean = combine(adu(images))[0]
    assert combine.counts[0] >= 1
    assert mean[45, 100] * GAINS[1] == pytest.approx(expected[45, 100], rel=0.05)


@pytest.mark.parametrize("nimages", [3, 5])
def test_noise_of_faint_images(nimages):
    """The noise of a fiber with little light in one of the images is not taken as cosmic rays of the others"""
    factors = [(0.02, 0.1, 0.004)] + [(1.0, 1.0, 1.0)] * (nimages - 1)
    images = make_images(nimages, factors=factors)
    assert masks_of(images).sum() <= 2
    images[1, 45, 100] += 30000
    assert masks_of(images)[1, 45, 100]


def test_changes_of_a_line():
    """A line that changes more than the continuum, or that moves"""
    images = make_images(levels=(100, 50, 200), line=3000.0, line_factors=[1.0, 1.1, 1.6])
    assert masks_of(images).sum() <= 1
    images = make_images(levels=(100, 50, 200), line=30000.0, shifts=[0.0, 0.1, 0.25])
    assert masks_of(images).sum() <= 1
    # but a cosmic ray in the line is found
    images[1, 45, 200:202] += 40000
    assert masks_of(images)[1, 45, 200:202].all()


def test_bright_line():
    """The cosmic rays under 25 % of the signal are found in a bright line that changes its flux, position and width"""
    images = make_images(levels=(100, 50, 200), line=30000.0, line_factors=[1.0, 0.8, 1.3], shifts=[0.0, -0.1, 0.1])
    # the image of the fiber is wider in the second image
    kernel = numpy.array([0.02, 0.96, 0.02])
    images[1] = numpy.apply_along_axis(numpy.convolve, 0, images[1], kernel, mode="same")
    images[1] = numpy.apply_along_axis(numpy.convolve, 1, images[1], kernel, mode="same")
    assert masks_of(images).sum() <= 1
    images[0, 45, 200] += 6000
    images[2, 15, 201:203] += 5000
    masks = masks_of(images)
    assert masks[0, 45, 200]
    assert masks[2, 15, 201:203].all()
    assert masks.sum() <= 5


def test_bright_star():
    """The cosmic rays under 25 % of the signal are found in the spectrum of a bright star"""
    images = make_images(factors=[(1.0, 1.0, 1.0), (0.5, 1.5, 0.6), (1.6, 0.8, 1.7)])
    images[1, 45, 100] += 2500
    masks = masks_of(images)
    assert masks[1, 45, 100]
    assert masks.sum() <= 3


def test_saturated():
    """The pixels saturated by a cosmic ray are not used, those of a source are saturated"""
    images = make_images()
    images[0, 5, 50] = 60000 * GAINS[0]
    images[:, 45, 300] = 60000 * GAINS[1]
    combine = CosmicRayMean(*GAINS)
    combine(adu(images))
    assert numpy.argwhere(combine.saturated).tolist() == [[45, 300]]


def test_noise():
    """The noise is the one of the mean"""
    images = make_images(levels=(0, 0, 0))
    mean = CosmicRayMean(1.0, 1.0)(list(images))[0]
    assert mean.std() == pytest.approx(3.4 / numpy.sqrt(3), rel=0.03)
    assert numpy.median(images, axis=0).std() > 1.1 * mean.std()


def test_one_image():
    (image,) = make_images(1)
    image[5, 50] = 5000
    combine = CosmicRayMean(*GAINS)
    result = combine(adu([image]))
    assert result[0] == pytest.approx(adu([image])[0], rel=1e-5)
    assert combine.counts == [0]
    assert not combine.repaired.any()


def test_maximum_number():
    assert maximum_number(0) == 2500
    assert maximum_number(1200) == 116500


@pytest.mark.parametrize("limits, reliable", [(None, True), ([9, 0, 0], True), ([8, 9, 9], False)])
def test_limits(limits, reliable):
    """With too many pixels in an image, the result is the median"""
    images = numpy.full((3,) + SHAPE, 100, dtype="float32")
    images[0, 5:8, 50:53] += 3000
    images[1] += 3
    combine = CosmicRayMean(*GAINS, limits=limits)
    result = combine(adu(images))
    assert combine.counts == [9, 0, 0]
    assert combine.reliable == reliable
    assert numpy.allclose(result[0], numpy.median(adu(images), axis=0)) != reliable
    assert combine.__name__ == ("meancr_auto" if reliable else "median")
    assert (combine.repaired is None) != reliable


def test_negative_rows():
    """The rows with a negative level in an image are masked in the others, but they do not count"""
    images = make_images()
    images[0, :2] -= 15
    images[1, 30:33, 100:103] += 3000
    assert numpy.flatnonzero(negative_rows(adu(images), *GAINS)).tolist() == [0, 1]
    assert masks_of(images)[1:, :2].sum() > 100
    combine = CosmicRayMean(*GAINS, limits=[50, 50, 50])
    combine(adu(images))
    assert combine.negative == 2
    assert combine.counts[1] == pytest.approx(9, abs=5)
    assert combine.reliable and not combine.damaged


def test_too_many_negative_rows():
    """An image with many rows with a negative level is damaged, the result is the median"""
    images = make_images()
    images[0, 30:36] -= 15
    combine = CosmicRayMean(*GAINS, limits=[1e6] * 3)
    result = combine(adu(images))
    assert combine.negative == 6
    assert combine.damaged and not combine.reliable
    assert numpy.allclose(result[0], numpy.median(adu(images), axis=0))
    # the limits are not used
    combine = CosmicRayMean(*GAINS)
    combine(adu(images))
    assert combine.damaged and combine.reliable


def test_star_saturated_in_an_image():
    """The saturated pixels take the signal of the other images, with the light of the fiber in that image"""
    factors = numpy.array([[1.0, 1.0, 1.0], [0.8, 1.0, 1.0], [1.5, 1.0, 1.0]])
    # the line saturates in the third image only, and with the continuum around it
    images = make_images(levels=(65000.0, 50.0, 20000.0), factors=factors, line=20000.0, line_factors=[1, 0.8, 1.5])
    cols = numpy.arange(SHAPE[1])
    images *= numpy.where((cols > 100) & (cols < 260), 1.2, 1.0)
    expected = images.mean(axis=0)
    level = 58000 * GAINS[0]
    saturated = images >= level
    assert saturated[2, 15, 101:260].all() and not saturated[:, 15, :101].any()
    # a cosmic ray in other image, where the star is saturated in the third one
    images[0, 15, 120] += 60000
    clipped = numpy.minimum(images, 1.05 * level)
    combine = CosmicRayMean(*GAINS)
    result = combine(adu(clipped))[0] * GAINS[0]
    assert not combine.saturated.any()
    assert combine.replaced == saturated[2].sum() + (clipped[0, 15, 120] >= level) - combine.counts[0]
    assert result[15, 101:260] == pytest.approx(expected[15, 101:260], rel=0.02)
    assert result[15, 101:260].mean() == pytest.approx(expected[15, 101:260].mean(), rel=2e-3)


def test_broad_line():
    """The median of the row is in the wing of a line that fills half of its columns, a cosmic ray does not change it"""
    images = make_images(levels=(100.0, 100.0, 100.0))
    cols = numpy.arange(SHAPE[1])
    rng = numpy.random.default_rng(5)
    line = 6000 * numpy.exp(-0.5 * ((cols - 200) / 13) ** 2)
    images[:, 14:17] += rng.poisson(line, size=(3, 3, SHAPE[1]))
    expected = images.mean(axis=0)
    # a cosmic ray along the row, at one side of the line
    images[2, 15, 150:166] += 3000
    scales, _, _ = row_scales(images)
    assert scales[:, 15] == pytest.approx(1, abs=0.1)
    masks = masks_of(images)
    assert masks[2, 15, 150:166].all()
    assert masks[:2, 14:17].sum() == 0
    combine = CosmicRayMean(*GAINS)
    result = combine(adu(images))[0] * GAINS[0]
    assert result[15, 170:230].sum() == pytest.approx(expected[15, 170:230].sum(), rel=0.01)


def test_scales_with_saturated_segments():
    """The scale is measured with the columns that are not saturated, if they are at least half of them"""
    limit = 100000.0
    cols = numpy.arange(1200)
    continuum = 75000 + 25000 * numpy.sin(cols * 2 * numpy.pi / 50)
    factors = numpy.array([1.0, 0.8, 1.2])
    images = numpy.random.default_rng(3).poisson(continuum * factors[:, None, None], size=(3, 4, 1200))
    images = numpy.minimum(images, 1.02 * limit).astype("float32")
    assert 0.2 < (images >= limit).any(axis=0).mean() < 0.5
    scales, _, measured = row_scales(images, limit)
    assert measured.all()
    assert scales == pytest.approx(numpy.broadcast_to(factors[:, None, None], images.shape), rel=0.01)


def test_star_saturated_everywhere():
    """The saturated pixels are used and flagged if there is nothing to replace them"""
    images = numpy.full((3,) + SHAPE, 90000, dtype="float32")
    # in all the images, and in all the columns of one: its scale can not be measured
    images[:, 5, 50:90] = 104000
    images[0, 45] = 104000
    combine = CosmicRayMean(*GAINS)
    combine(adu(images))
    expected = numpy.zeros(SHAPE, dtype=bool)
    expected[5, 50:90] = expected[45] = True
    assert combine.counts == [0, 0, 0]
    assert numpy.array_equal(combine.saturated, expected)
    assert combine.replaced == 0


@pytest.mark.parametrize("size", [30, 45, 46])
def test_blocks(monkeypatch, size):
    """The result does not depend on the size of the blocks"""
    images = make_images()
    images[0, 28:32, 50:53] += 3000
    images[1, 43:47, 100:102] += 6000
    expected = CosmicRayMean(*GAINS)(adu(images))
    monkeypatch.setattr("megaradrp.processing.cosmicrays.BLOCK_ROWS", size)
    assert numpy.array_equal(CosmicRayMean(*GAINS)(adu(images)), expected)


@pytest.mark.parametrize("nimages", [2, 3, 5])
def test_cosmic_ray_masks(nimages):
    """The masks without the combination are those of the combination"""
    images = make_images(nimages)
    images[0, 14:17, 100:102] += 5000
    images[-1, 5:8, 50:53] += 3000
    combine = CosmicRayMean(*GAINS)
    _, _, number = combine(adu(images))
    masks = cosmic_ray_masks(adu(images), *GAINS)
    assert masks.sum(axis=(1, 2)).tolist() == combine.counts
    assert numpy.array_equal(nimages - masks.sum(axis=0), number)


def test_cosmic_ray_masks_one_image():
    with pytest.raises(ValueError, match="at least two images"):
        cosmic_ray_masks(adu(make_images(1)), *GAINS)


def make_masks_file(images, origin):
    """File of masks as those of the recipe, of the script, or without the UUIDs of the images"""
    primary = fits.PrimaryHDU()
    primary.header["UUID"] = "masks"
    hdul = fits.HDUList([primary])
    for idx, image in enumerate(images, 1):
        hdu = fits.ImageHDU(numpy.zeros((2, 2), dtype="uint8"), name=f"CRMASK{idx}")
        if origin == "script":
            hdu.header["IMGUUID"] = image
        elif origin == "recipe":
            primary.header["HISTORY"] = "---"
            primary.header["HISTORY"] = f"Image {image}"
            # the history of each image, it could be a combination
            primary.header["HISTORY"] = "Image other"
        hdul.append(hdu)
    return hdul


@pytest.mark.parametrize("origin", ["recipe", "script"])
def test_check_masks_images(caplog, origin):
    logger = logging.getLogger("test")
    hdul = make_masks_file(["a", "b", "c"], origin)
    assert masks_images(hdul) == ["a", "b", "c"]
    check_masks_images(hdul, ["a", "b", "c"], logger)
    assert not caplog.records
    with pytest.raises(RecipeError, match="crmasks masks are of the same images in other order"):
        check_masks_images(hdul, ["b", "a", "c"], logger)
    for images in (["a", "b", "d"], ["a", "b"], ["a", "b", "c", "d"], ["a", "b", None]):
        with pytest.raises(RecipeError, match="are of other images: the masks are of a, b, c, the images"):
            check_masks_images(hdul, images, logger)


def test_check_masks_images_unknown(caplog):
    """Without the UUIDs there is a warning, and the number of images is checked"""
    logger = logging.getLogger("test")
    hdul = make_masks_file(["a", "b", "c"], "other")
    assert masks_images(hdul) == []
    check_masks_images(hdul, ["a", "b", "c"], logger)
    assert "the crmasks masks do not have the UUID of their images" in caplog.text
    with pytest.raises(RecipeError, match="are of 3 images, but 2 are combined"):
        check_masks_images(hdul, ["a", "b"], logger)
