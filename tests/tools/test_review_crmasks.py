import pathlib
import uuid

from astropy.io import fits
from astropy.table import Table
import numpy
import pytest

import megaradrp.tools.crmasks as crmasks
import megaradrp.tools.review_crmasks as review
from megaradrp.testing.common import DSHAPE, OSCAN, PSCAN, raw_header

NROWS = DSHAPE[0] // 2
RAW_SHAPE = (DSHAPE[0] + 2 * OSCAN, DSHAPE[1] + PSCAN + OSCAN)
BIAS = 2000
# columns of a line of the target, and its row that changes, in the upper amplifier
COLUMNS = slice(1000, 1012)
LINE = (3001, COLUMNS)
# position in the trimmed image of the cosmic rays of each image, one over the trace
HITS = [(100, 200), (3001, 1015), (2057, 4000)]


@pytest.fixture(scope="module")
def raw_images(tmp_path_factory):
    """Three raw images, with a line that is brighter in one row of the first one, and a cosmic ray in each one"""
    path = tmp_path_factory.mktemp("raw")
    rng = numpy.random.default_rng(12)
    names = []
    for idx, (row, col) in enumerate(HITS):
        data = rng.normal(0, 2, DSHAPE)
        # the trace of the target
        data[3000:3003] += 300
        data[3000:3003, COLUMNS] += 700
        if idx == 0:
            data[LINE] += 420
        data[row, col : col + 3] += 3000
        raw = numpy.zeros(RAW_SHAPE)
        raw[:NROWS, PSCAN:-OSCAN] = data[:NROWS]
        raw[NROWS + 2 * OSCAN :, PSCAN:-OSCAN] = data[NROWS:]
        header = raw_header(vph="LR-R", insmode="LCB")
        header["UUID"] = str(uuid.UUID(int=idx + 1))
        header["EXPTIME"] = 1200.0
        header["RSPEED"] = "SLOW"
        names.append(str(path / f"image{idx}.fits"))
        fits.writeto(names[-1], numpy.rint(BIAS + raw).astype("uint16"), header)
    return names


@pytest.fixture(scope="module")
def masks(raw_images, tmp_path_factory):
    output = tmp_path_factory.mktemp("masks") / "crmasks.fits"
    assert crmasks.main(raw_images + ["-o", str(output)]) == 0
    return str(output)


@pytest.fixture(scope="module")
def result(raw_images, masks, tmp_path_factory):
    """Output of 'report', the images are in other order"""
    prefix = tmp_path_factory.mktemp("review") / "review"
    assert review.main(["report", masks] + raw_images[::-1] + ["--prefix", str(prefix)]) == 0
    return prefix


def table_of(result):
    return str(result) + "_zones.ecsv"


def regions_of(result, image):
    return str(result) + f"_{image}.reg"


def load(path):
    with fits.open(path) as hdul:
        return numpy.stack([hdu.data > 0 for hdu in hdul[1:]])


def test_report(result, masks):
    """The line that changes is doubtful, the cosmic rays are not"""
    assert load(masks)[0][LINE].any()
    table = Table.read(table_of(result), format="ascii.ecsv")
    assert len(table) >= 1
    assert set(table["image"]) == {1}
    assert set(table["reasons"]) == {"weak"}
    assert numpy.all((table["x"] > 1000 + PSCAN) & (table["x"] <= 1012 + PSCAN))
    assert numpy.all(table["y"] == 3002 + 2 * OSCAN)
    assert (result.parent / "review.pdf").stat().st_size > 1000
    assert "tag={zone 1}" in pathlib.Path(regions_of(result, 1)).read_text()
    assert "zone" not in pathlib.Path(regions_of(result, 2)).read_text()


def test_report_exists(result, masks, raw_images, capsys):
    """The regions can be edited"""
    args = ["report", masks] + raw_images + ["--prefix", str(result)]
    assert review.main(args) == 1
    assert "--overwrite" in capsys.readouterr().err


def test_repeated():
    images = numpy.full((3, 40, 40), 500.0)
    masks = numpy.zeros(images.shape, dtype=bool)
    # the same pixels in two images, and other ones only in one
    masks[:2, 10, 10:14] = True
    masks[2, 20, 20:24] = True
    images[masks] = 5000
    zones = review.doubtful_zones(images, masks)
    assert [(zone.image, zone.reasons, zone.npix) for zone in zones] == [
        (1, ("repeated",), 4),
        (2, ("repeated",), 4),
    ]


def test_one_image():
    """The signal under the marks is interpolated"""
    image = numpy.full((1, 20, 60), 500.0)
    masks = numpy.zeros(image.shape, dtype=bool)
    masks[0, 5, 10:15] = masks[0, 12, 30:33] = True
    image[0, 5, 10:15] += 200
    image[0, 12, 30:33] += 5000
    (zone,) = review.doubtful_zones(image, masks)
    assert (zone.rows, zone.cols) == (slice(5, 6), slice(10, 15))
    assert zone.signal == pytest.approx(500)
    assert zone.excess == pytest.approx(0.4)


def test_edit_nothing(result, masks, tmp_path, capsys):
    """The regions that are not edited do not change the masks"""
    output = tmp_path / "new.fits"
    args = ["edit", masks, table_of(result), "-o", str(output)]
    for image in (1, 2, 3):
        args += ["--regions", str(image), regions_of(result, image)]
    assert review.main(args) == 0
    assert "image 1: 0 marks removed, 0 new regions" in capsys.readouterr().out
    assert numpy.array_equal(load(output), load(masks))


def test_edit_remove(result, masks, tmp_path):
    output = tmp_path / "new.fits"
    numbers = [str(value) for value in Table.read(table_of(result), format="ascii.ecsv")["zone"]]
    assert review.main(["edit", masks, table_of(result), "-o", str(output), "--remove"] + numbers) == 0
    old, new = load(masks), load(output)
    assert not new[0][LINE].any()
    assert numpy.array_equal(old[1:], new[1:])
    row, col = HITS[0]
    assert new[0, row, col : col + 3].all()
    with fits.open(masks) as hdul, fits.open(output) as other:
        assert [hdu.name for hdu in hdul] == [hdu.name for hdu in other]
        assert other[0].header["CRPARENT"] == hdul[0].header["UUID"] != other[0].header["UUID"]
        assert other[1].header["IMGUUID"] == hdul[1].header["IMGUUID"]
        assert other[1].header["CRNPIX"] == new[0].sum() < hdul[1].header["CRNPIX"]


def test_edit_regions(result, masks, tmp_path, caplog):
    """A file without the regions of the marks and with new ones, as ds9 writes it"""
    output, regions = tmp_path / "new.fits", tmp_path / "ds9.reg"
    row, col = HITS[0]
    x, y = review.to_raw(row, col + 1, DSHAPE[0])
    # the circle is in the first row of the upper amplifier: the rows of the overscan are not in the masks
    regions.write_text(
        "# Region file format: DS9 version 4.1\n"
        'global color=green font="helvetica 10 normal roman" include=1 source=1\n'
        f"physical\n-box({x},{y},5,5,0)\ncircle({PSCAN + 501},{NROWS + 2 * OSCAN + 1},2) # color=red text={{new}}\n"
    )
    args = ["edit", masks, table_of(result), "-o", str(output), "--regions", "1", str(regions)]
    assert review.main(args) == 0
    assert "does not have any zone" in caplog.text
    new = load(output)[0]
    assert not new[LINE].any()
    assert not new[row, col : col + 3].any()
    # 13 pixels, without the 4 of the overscan
    assert new[NROWS - 5 : NROWS + 5, 490:510].sum() == new[NROWS : NROWS + 3, 498:503].sum() == 9


@pytest.mark.parametrize(
    "shape, values, number",
    [
        ("box", [100, 100, 5, 3, 0], 15),
        ("box", [100, 100, 5, 3, 90], 15),
        ("circle", [100, 100, 1], 5),
        ("circle", [100.4, 100.4, 0.1], 1),
        ("ellipse", [100, 100, 3, 1], 9),
        ("polygon", [99.5, 99.5, 103.5, 99.5, 103.5, 101.5, 99.5, 101.5], 8),
        ("point", [100, 100], 1),
        ("box", [10, 100, 5, 3, 0], 0),
    ],
)
def test_region_pixels(shape, values, number):
    rows, cols = review.region_pixels(shape, values, DSHAPE)
    assert len(rows) == number
    if number:
        assert (99, 99 - PSCAN) in zip(rows, cols)


@pytest.mark.parametrize("line", ["fk5\nbox(100,100,5,5,0)", "box(1:00:00,+1:00:00,5,5,0)", "line(1,2,3,4)"])
def test_regions_not_supported(tmp_path, line):
    path = tmp_path / "ds9.reg"
    path.write_text(line + "\n")
    with pytest.raises(ValueError, match="image coordinates|not supported"):
        review.read_regions(path)


def test_errors(result, masks, raw_images, tmp_path, capsys):
    prefix = ["--prefix", str(tmp_path / "other")]
    assert review.main(["report", masks] + raw_images[:2] + prefix) == 1
    assert "3 masks and 2 images" in capsys.readouterr().err
    assert review.main(["report", masks] + raw_images[:2] + raw_images[:1] + prefix) == 1
    assert "is not in the images" in capsys.readouterr().err
    output = ["-o", str(tmp_path / "new.fits")]
    assert review.main(["edit", masks, table_of(result), "--remove", "999"] + output) == 1
    assert "[999]" in capsys.readouterr().err
    assert review.main(["edit", masks, table_of(result), "--regions", "2", regions_of(result, 1)] + output) == 1
    assert "not of the image 2" in capsys.readouterr().err
    assert review.main(["edit", masks, table_of(result), "--regions", "4", regions_of(result, 1)] + output) == 1
    assert "not an image 4" in capsys.readouterr().err
    with fits.open(masks) as hdul:
        hdul[0].header["UUID"] = "other"
        hdul.writeto(tmp_path / "masks.fits")
    assert review.main(["edit", str(tmp_path / "masks.fits"), table_of(result)] + output) == 1
    assert "is not the table of" in capsys.readouterr().err
