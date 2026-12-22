"""The masks of bad pixels: FITS images (MasterBPM) and tables of defects (MasterBPMTable)"""

import logging
import types

import astropy.io.fits as fits
import numpy
import pytest
from astropy.table import Table
from numina.array.defects import DefectTable, Region
from numina.array.dqflags import DQFlag
from numina.core import DataFrame
from numina.dal.calibindex import index_calibrations
import numina.store
import numina.store.envelope as envelope

import megaradrp.core.correctors as cor
from megaradrp.datamodel import MegaraDataModel
from megaradrp.ntypes import MasterBPMTable
from megaradrp.requirements import MasterBPMRequirement

UUID = "f86f7405-c6dc-4bb9-89b3-8da121b7c11f"
PROFILE = "ca3558e3-e50d-4bbc-86bd-da50a0998a48"
SHAPE = (8, 12)


def write_table(path, rows, envelope=True, shape=SHAPE):
    """Write a table of defects, rows are (row_start, row_end, col_start, col_end, flags, valid_from, valid_to)"""
    names = ["row_start", "row_end", "col_start", "col_end", "flags", "valid_from", "valid_to"]
    table = Table([[row[idx] for row in rows] for idx in range(len(names))], names=names, dtype=[int] * 5 + [str, str])
    table["comment"] = [f"region {idx}" for idx in range(len(rows))]
    if envelope:
        table.meta.update(
            {
                "envelope": 1,
                "instrument": "MEGARA",
                "type": "MasterBPMTable",
                "format": 2,
                "uuid": UUID,
                "profile": PROFILE,
                "tags": {},
            }
        )
    table.meta["shape"] = list(shape)
    table.write(path, format="ascii.ecsv")
    return path


def write_fits(path, mask, envelope=False):
    hdu = fits.PrimaryHDU(mask)
    hdu.header["INSTRUME"] = "MEGARA"
    hdu.header["UUID"] = UUID
    if envelope:
        hdu.header["NUMENV"] = 1
        hdu.header["NUMTYPE"] = "MasterBPM"
        hdu.header["NUMFMT"] = 1
        hdu.header["INSCONF"] = PROFILE
    hdu.writeto(path)
    return path


def frame(date="2021-05-01T22:00:00"):
    data = (numpy.arange(SHAPE[0] * SHAPE[1], dtype="float32").reshape(SHAPE)) ** 2
    hdu = fits.PrimaryHDU(data)
    hdu.header["UUID"] = "0b8e2c1a-0000-0000-0000-000000000000"
    hdu.header["DATE-OBS"] = date
    return fits.HDUList([hdu])


def corrected(mask_value, date="2021-05-01T22:00:00"):
    """The pixels changed by the corrector of megaradrp with the mask `mask_value`"""
    rinput = types.SimpleNamespace(master_bpm=mask_value)
    corrector = cor.get_corrector_bpm(rinput, {}, None, MegaraDataModel())
    img = frame(date)
    data = img[0].data.copy()
    result = corrector(img)
    return {tuple(int(v) for v in idx) for idx in numpy.argwhere(result[0].data != data)}


def bpm_type():
    """The type of the requirement master_bpm"""
    return MasterBPMRequirement().type


def test_load_ecsv_format2(tmp_path):
    path = write_table(tmp_path / "bpm.ecsv", [(2, 4, 3, 3, 1, "", "")])
    env = envelope.read_envelope(path)
    assert envelope.check_envelope(MasterBPMTable(), path, env) == 2
    value = numina.store.load(bpm_type(), str(path))
    assert isinstance(value, DefectTable)
    assert value.uuid == UUID
    assert value.profile == PROFILE


def test_load_ecsv_without_envelope(tmp_path):
    """A table given by its path in the requirements, without envelope"""
    path = write_table(tmp_path / "bpm.ecsv", [(2, 4, 3, 3, 1, "", "")], envelope=False)
    assert isinstance(numina.store.load(bpm_type(), str(path)), DefectTable)


@pytest.mark.parametrize("with_envelope", [False, True])
def test_load_fits(tmp_path, with_envelope):
    """A FITS image is a MasterBPM, with or without envelope, read as a frame"""
    path = write_fits(tmp_path / "bpm.fits", numpy.zeros(SHAPE, dtype="int16"), envelope=with_envelope)
    value = numina.store.load(bpm_type(), str(path))
    assert isinstance(value, DataFrame)


def test_validate_table():
    assert MasterBPMTable().validate(DefectTable([], SHAPE))
    assert MasterBPMTable().validate(None)


def test_index_ecsv(tmp_path):
    """The calibrations index has the tables, with their format and profile"""
    write_table(tmp_path / "master_bpm.ecsv", [(0, 0, 0, 0, 1, "", "")])
    (prod,) = index_calibrations(str(tmp_path)).products()
    assert (prod["type"], prod["format"], prod["profile"], prod["uuid"]) == ("MasterBPMTable", 2, PROFILE, UUID)


def flags_fits(tmp_path):
    """A FITS mask with a pixel of each value in row 1: 1, 4, 8, 16, 24 and 1024"""
    mask = numpy.zeros(SHAPE, dtype="int16")
    mask[1, 1:7] = [1, 4, 8, 16, 24, 1024]
    return DataFrame(filename=str(write_fits(tmp_path / "bpm.fits", mask)))


def test_policy_fits(tmp_path, caplog):
    """The pixels of a FITS mask have the flags of DQFlag: DEAD and HOT are corrected, REDUCED and WARM not"""
    with caplog.at_level(logging.WARNING, logger="numina.processing"):
        pixels = corrected(flags_fits(tmp_path))
    assert pixels == {(1, 1), (1, 2)}
    assert "1 pixels with bits that are not flags of DQFlag" in caplog.text


def test_policy_table():
    """The same policy for a table"""
    table = DefectTable(
        [
            Region(row, row, col, col, flags)
            for row, col, flags in [(1, 1, 1), (1, 2, 4), (1, 3, 8), (1, 4, 16), (1, 5, 24)]
        ],
        SHAPE,
    )
    assert corrected(table) == {(1, 1), (1, 2)}


def test_policy_lowresp():
    table = DefectTable([Region(2, 2, 5, 5, DQFlag.LOWRESP)], SHAPE)
    assert corrected(table) == {(2, 5)}


def test_fits_same_as_table(tmp_path):
    """A FITS mask and the equivalent table correct the same pixels, with the same values"""
    table = DefectTable([Region(2, 4, 3, 3, DQFlag.DEAD), Region(6, 6, 0, 11, DQFlag.WARM)], SHAPE)
    path = write_fits(tmp_path / "bpm.fits", table.mask().astype("int16"))
    results = []
    for value in [table, DataFrame(filename=str(path))]:
        rinput = types.SimpleNamespace(master_bpm=value)
        corrector = cor.get_corrector_bpm(rinput, {}, None, MegaraDataModel())
        results.append(corrector(frame())[0].data)
    numpy.testing.assert_array_equal(results[0], results[1])


def test_old_masks(tmp_path):
    """The masks of the datasets, with 1 in the bad pixels, are corrected as before"""
    mask = numpy.zeros(SHAPE, dtype=">i2")
    mask[3:6, 7] = 1
    path = write_fits(tmp_path / "bpm.fits", mask)
    assert corrected(DataFrame(filename=str(path))) == {(3, 7), (4, 7), (5, 7)}


@pytest.mark.parametrize("date, expected", [("2020-02-29T23:00:00", set()), ("2020-03-01T00:30:00", {(1, 1)})])
def test_dated_table(tmp_path, date, expected):
    """A region that starts on a date is corrected only in the images taken after it"""
    path = write_table(tmp_path / "bpm.ecsv", [(1, 1, 1, 1, 4, "2020-03-01", "")])
    table = numina.store.load(bpm_type(), str(path))
    assert corrected(table, date=date) == expected
