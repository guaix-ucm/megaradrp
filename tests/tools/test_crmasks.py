import uuid

from astropy.io import fits
import numpy
import pytest
from numina.array.crmasks.apply_crmasks import apply_crmasks

import megaradrp.tools.crmasks as crmasks
from megaradrp.testing.common import DSHAPE, OSCAN, PSCAN, raw_header

NROWS = DSHAPE[0] // 2
RAW_SHAPE = (DSHAPE[0] + 2 * OSCAN, DSHAPE[1] + PSCAN + OSCAN)
BIAS = 2000
# position in the trimmed image of the cosmic rays of each image
HITS = [(100, 200), (3000, 1000), (2057, 4000)]


def raw_row(row):
    """Row of the raw image of a row of the trimmed image: the row overscan is in the middle"""
    return row if row < NROWS else row + 2 * OSCAN


@pytest.fixture(scope="module")
def raw_images(tmp_path_factory):
    """Three raw images, each one with a cosmic ray"""
    path = tmp_path_factory.mktemp("raw")
    rng = numpy.random.default_rng(12)
    names = []
    for idx, (row, col) in enumerate(HITS):
        data = BIAS + rng.normal(0, 2, RAW_SHAPE)
        # the structure of the bias and a hot pixel, in all the images
        data[:, 600:] += 5
        data[raw_row(500), 700] += 20000
        data[raw_row(row), PSCAN + col : PSCAN + col + 3] += 3000
        header = raw_header(vph="LR-R", insmode="LCB")
        header["UUID"] = str(uuid.UUID(int=idx + 1))
        header["EXPTIME"] = 1200.0
        header["RSPEED"] = "SLOW"
        names.append(path / f"image{idx}.fits")
        fits.writeto(names[-1], data.astype("uint16"), header)
    return names


@pytest.fixture(scope="module")
def masks(raw_images, tmp_path_factory):
    output = tmp_path_factory.mktemp("masks") / "crmasks.fits"
    assert crmasks.main([str(name) for name in raw_images] + ["-o", str(output)]) == 0
    return output


def test_masks(masks, raw_images):
    with fits.open(masks) as hdul:
        assert [hdu.name for hdu in hdul] == ["PRIMARY", "CRMASK1", "CRMASK2", "CRMASK3"]
        assert hdul[0].header["CRNIMG"] == 3
        for idx, (row, col) in enumerate(HITS):
            hdu = hdul[idx + 1]
            assert hdu.data.shape == DSHAPE
            assert hdu.data[row, col : col + 3].tolist() == [1, 1, 1]
            assert hdu.data[500, 700 - PSCAN] == 0
            assert hdu.header["IMGUUID"] == str(uuid.UUID(int=idx + 1))
            assert hdu.header["IMGFILE"] == raw_images[idx].name
            assert hdu.header["CRNPIX"] == hdu.data.sum() < 20


def test_masks_in_meancr(masks, raw_images):
    """The method meancr of the recipes reads the file"""
    _, arrays, _, _ = crmasks.load_images(raw_images)
    with fits.open(masks) as hdul:
        combined, _, number = apply_crmasks(
            arrays, hdul_masks=hdul, combination="meancr", use_auxmedian=False, apply_flux_factor=False
        )
    for row, col in HITS:
        assert number[row, col] == 2
        assert abs(combined[row, col]) < 20


def change(path, name, **keys):
    with fits.open(name) as hdul:
        for key, value in keys.items():
            hdul[0].header[key] = value
        hdul.writeto(path / "other.fits")
    return path / "other.fits"


@pytest.mark.parametrize(
    "keys, message",
    [({"VPH": "LR-V", "UUID": "a"}, "VPH is LR-R in image0.fits, LR-V in other.fits"), ({}, "repeated images")],
)
def test_not_equivalent(raw_images, tmp_path, capsys, keys, message):
    other = change(tmp_path, raw_images[0], **keys)
    output = tmp_path / "crmasks.fits"
    assert crmasks.main([str(raw_images[0]), str(other), "-o", str(output)]) == 1
    assert message in capsys.readouterr().err
    assert not output.exists()


def test_exposure_times(caplog):
    headers = [{"UUID": "a", "EXPTIME": 10.0}, {"UUID": "b", "EXPTIME": 100.0}]
    crmasks.check_headers(headers, ["a.fits", "b.fits"])
    assert "exposure times are different" in caplog.text


def test_one_image(raw_images, tmp_path, capsys):
    assert crmasks.main([str(raw_images[0]), "-o", str(tmp_path / "crmasks.fits")]) == 1
    assert "at least two images" in capsys.readouterr().err


def test_output_exists(masks, raw_images, capsys):
    with pytest.raises(SystemExit):
        crmasks.main([str(name) for name in raw_images] + ["-o", str(masks)])
    assert "--overwrite" in capsys.readouterr().err


def test_calibrations(raw_images, tmp_path):
    """The cosmic ray of the first image is in a bad pixel"""
    row, col = HITS[0]
    bpm = numpy.zeros(DSHAPE, dtype="uint8")
    bpm[row, col : col + 3] = 1
    fits.writeto(tmp_path / "bpm.fits", bpm, fits.Header({"UUID": "bpm-uuid"}))
    fits.writeto(tmp_path / "bias.fits", numpy.zeros(DSHAPE, dtype="float32"), fits.Header({"RSPEED": "SLOW"}))
    flat = fits.Header({"UUID": "flat-uuid", "VPH": "LR-R"})
    fits.writeto(tmp_path / "flat.fits", numpy.ones(DSHAPE, dtype="float32"), flat)
    options = ["--bpm", "bpm.fits", "--bias", "bias.fits", "--slitflat", "flat.fits"]
    options = [name if name.startswith("--") else str(tmp_path / name) for name in options]
    output = tmp_path / "crmasks.fits"
    assert crmasks.main([str(name) for name in raw_images] + options + ["-o", str(output)]) == 0
    with fits.open(output) as hdul:
        header = hdul[0].header
        assert [header[key] for key in crmasks.CALIBRATION_KEYS] == ["bpm-uuid", "bias.fits", "flat-uuid"]
        assert hdul["CRMASK1"].data[row, col : col + 3].sum() == 0
        row, col = HITS[1]
        assert hdul["CRMASK2"].data[row, col] == 1


def test_bpm_table(raw_images, tmp_path):
    row, col = HITS[0]
    table = tmp_path / "bpm.ecsv"
    header = f"""# %ECSV 1.0
# ---
# datatype:
# - {{name: row_start, datatype: int64}}
# - {{name: row_end, datatype: int64}}
# - {{name: col_start, datatype: int64}}
# - {{name: col_end, datatype: int64}}
# - {{name: flags, datatype: int64}}
# - {{name: valid_from, datatype: string}}
# - {{name: valid_to, datatype: string}}
# - {{name: comment, datatype: string}}
# meta: !!omap
# - {{envelope: 1}}
# - {{instrument: MEGARA}}
# - {{type: MasterBPMTable}}
# - {{format: 2}}
# - {{uuid: 67cf4d75-3f57-4b08-9cda-b3eac0af6f35}}
# - shape: [{DSHAPE[0]}, {DSHAPE[1]}]
# schema: astropy-2.0
row_start row_end col_start col_end flags valid_from valid_to comment
{row} {row} {col} {col + 2} 1 "" "" dead
"""
    table.write_text(header)
    hdul = crmasks.compute_crmasks(raw_images, master_bpm=table)
    assert hdul[0].header["NUM-BPM"] == "67cf4d75-3f57-4b08-9cda-b3eac0af6f35"
    assert hdul["CRMASK1"].data[row, col : col + 3].sum() == 0


def test_slitflat_other_vph(raw_images, tmp_path, capsys):
    flat = tmp_path / "flat.fits"
    fits.writeto(flat, numpy.ones((2, 2)), fits.Header({"VPH": "LR-V"}))
    args = [str(name) for name in raw_images] + ["--slitflat", str(flat), "-o", str(tmp_path / "crmasks.fits")]
    assert crmasks.main(args) == 1
    assert "slit flat is of LR-V" in capsys.readouterr().err


def test_too_many_cosmic_rays(caplog):
    header = fits.Header({"UUID": "a", "EXPTIME": 10.0})
    masks = numpy.zeros((2, 100, 100), dtype=bool)
    masks[1, :50] = True
    hdul = crmasks.masks_to_hdul(masks, [header, header], ["a.fits", "b.fits"])
    assert [hdu.header["CRNPIX"] for hdu in hdul[1:]] == [0, 5000]
    assert hdul[1].header["CRNTYP"] == 1380
    assert "b.fits has 5000 pixels" in caplog.text
    assert "a.fits" not in caplog.text


def test_negative_rows(caplog):
    """They do not count in the warning of too many cosmic rays, but they have their own if there are many"""
    header = fits.Header({"UUID": "a", "EXPTIME": 10.0})
    masks = numpy.zeros((2, 100, 100), dtype=bool)
    masks[1, :50] = True
    negative = numpy.arange(100) < 50
    hdul = crmasks.masks_to_hdul(masks, [header, header], ["a.fits", "b.fits"], negative=negative)
    assert hdul[0].header["CRNROWS"] == 50
    assert hdul[2].header["CRNPIX"] == 5000
    assert "b.fits" not in caplog.text
    assert "50 rows have a negative level" in caplog.text
