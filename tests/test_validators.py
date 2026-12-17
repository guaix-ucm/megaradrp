import functools
from types import SimpleNamespace

import astropy.io.fits as fits
import jsonschema
import pytest
from numina.exceptions import ValidationError

from megaradrp.datatype import MegaraDataType
from megaradrp.datamodel import create_default_fiber_header
from megaradrp.validators import ExtChecker, check_as_datatype, definition_validator


def create_hdulist(*cards_list):
    # The checkers only read the headers of the HDUs
    return [SimpleNamespace(header=fits.Header(list(cards.items()))) for cards in cards_list]


def primary_cards(**kwargs):
    cards = {
        "NAXIS": 2,
        "NAXIS1": 4196,
        "NAXIS2": 4212,
        "INSTRUME": "MEGARA",
        "OBSMODE": "MegaraSuccess",
        "DATE-OBS": "2017-08-31T12:00:00.00",
        "INSCONF": "ca3558e3-e50d-4bbc-86bd-da50a0998a48",
        "UUID": "410f6ea0-c3df-481c-9820-5cf9e0ed3d91",
        "INSMODE": "LCB",
        "VPH": "HR-R",
        "EXPTIME": 10.0,
    }
    cards.update(kwargs)
    # None removes the keyword
    return {key: value for key, value in cards.items() if value is not None}


def bias_cards(**kwargs):
    cards = {"OBSMODE": "MegaraBiasImage", "EXPTIME": 0.0, "DARKTIME": 0.0}
    cards.update(kwargs)
    return primary_cards(**cards)


@functools.cache
def _default_fibers_cards():
    return dict(create_default_fiber_header("LCB"))


def fibers_cards():
    return dict(_default_fibers_cards())


def test_all_datatypes_have_checker():
    for datatype in MegaraDataType:
        assert callable(check_as_datatype(datatype))


def test_definitions_exist():
    definitions = check_as_datatype.validator_image.schema["definitions"]
    for checker in check_as_datatype._megara_checkers.values():
        if isinstance(checker, ExtChecker):
            for name in checker.definitions:
                assert name in definitions


def test_check_bias():
    checker = check_as_datatype(MegaraDataType.IMAGE_BIAS)
    assert checker(create_hdulist(bias_cards()))


@pytest.mark.parametrize(
    "cards",
    [
        {"EXPTIME": 10.0},
        {"OBSMODE": "MegaraDarkImage"},
        {"IMAGETYP": "IMAGE_DARK"},
        {"NAXIS1": 4096},
    ],
)
def test_check_bias_invalid(cards):
    checker = check_as_datatype(MegaraDataType.IMAGE_BIAS)
    key = next(iter(cards))
    with pytest.raises(ValidationError, match=f"HDU 0, keyword {key}: "):
        checker(create_hdulist(bias_cards(**cards)))


def test_check_bias_number_of_hdus():
    checker = check_as_datatype(MegaraDataType.IMAGE_BIAS)
    with pytest.raises(ValidationError, match="image has 2 HDUs, not the expected number of HDUs"):
        checker(create_hdulist(bias_cards(), fibers_cards()))


def test_definition_validator_resolves_references():
    # rss_hdu_values refers to rss_naxis2
    validator = definition_validator(check_as_datatype.validator_image, "rss_hdu_values")
    validator.validate({"NAXIS": 2, "NAXIS1": 4300, "NAXIS2": 623, "INSMODE": "LCB"})
    with pytest.raises(jsonschema.exceptions.ValidationError):
        validator.validate({"NAXIS": 2, "NAXIS1": 4300, "NAXIS2": 644, "INSMODE": "LCB"})


def lamp_hdulist(lamps_i=(), lamps_s=()):
    cards = primary_cards()
    cards.update({f"LAMPI{idx}S": int(idx in lamps_i) for idx in range(1, 3)})
    cards.update({f"LAMPS{idx}S": int(idx in lamps_s) for idx in range(1, 6)})
    return create_hdulist(cards, fibers_cards())


@pytest.mark.parametrize(
    "datatype, lamps_i, lamps_s",
    [
        (MegaraDataType.IMAGE_FLAT, [1], []),
        (MegaraDataType.IMAGE_FLAT, [2], []),
        (MegaraDataType.IMAGE_COMP, [], [3, 5]),
        (MegaraDataType.IMAGE_TARGET, [], []),
    ],
)
def test_check_lamps(datatype, lamps_i, lamps_s):
    checker = check_as_datatype(datatype)
    assert checker(lamp_hdulist(lamps_i, lamps_s))


@pytest.mark.parametrize(
    "datatype, lamps_i, lamps_s, msg",
    [
        (MegaraDataType.IMAGE_FLAT, [], [], "all incandescent lamps are OFF"),
        (MegaraDataType.IMAGE_FLAT, [1], [2], "some comparison lamps are ON"),
        (MegaraDataType.IMAGE_COMP, [2], [1], "some incandescent lamps are ON"),
        (MegaraDataType.IMAGE_COMP, [], [], "all comparison lamps are OFF"),
        (MegaraDataType.IMAGE_TARGET, [1], [], "some incandescent lamps are ON"),
        (MegaraDataType.IMAGE_TARGET, [], [4], "some comparison lamps are ON"),
    ],
)
def test_check_lamps_invalid(datatype, lamps_i, lamps_s, msg):
    checker = check_as_datatype(datatype)
    with pytest.raises(ValidationError, match=msg):
        checker(lamp_hdulist(lamps_i, lamps_s))


def test_check_lamps_missing_keyword():
    hdulist = lamp_hdulist([1], [])
    del hdulist[0].header["LAMPS3S"]
    checker = check_as_datatype(MegaraDataType.IMAGE_FLAT)
    with pytest.raises(ValidationError, match="LAMPS3S"):
        checker(hdulist)


@pytest.mark.parametrize(
    "cards, msg",
    [
        ({"INSTRUME": None}, "HDU 0: 'INSTRUME' is a required property"),
        ({"COVER": "CLOSED"}, "HDU 0, keyword COVER: "),
        ({"COVER": 3}, "HDU 0, keyword COVER: 3 is not of type 'string'"),
        ({"VPH": 3}, "HDU 0, keyword VPH: 3 is not of type 'string'"),
        ({"UUID": None}, "HDU 0: 'UUID' is a required property"),
        ({"UUID": "1"}, "HDU 0, keyword UUID: "),
    ],
)
def test_check_full_schema(cards, msg):
    """The images are also validated with the full schema"""
    checker = ExtChecker(check_as_datatype.validator_image, [])
    with pytest.raises(ValidationError, match=msg):
        checker(create_hdulist(primary_cards(**cards), fibers_cards()))


@pytest.mark.parametrize("cover", ["STOPPED", "BOTH_OPEN"])
def test_check_cover(cover):
    checker = ExtChecker(check_as_datatype.validator_image, [])
    assert checker(create_hdulist(primary_cards(COVER=cover), fibers_cards()))


@pytest.mark.parametrize(
    "cards, warning",
    [
        ({"COVER": "RIGHT_OPEN"}, "COVER is RIGHT_OPEN, half of the cover is closed"),
        ({"COVER": "LEFT_OPEN"}, "COVER is LEFT_OPEN, half of the cover is closed"),
        ({"VPHWHPOS": ""}, "VPHWHPOS is empty"),
        ({"VPHWHPOS": "VHP9"}, None),
    ],
)
def test_check_header_warnings(cards, warning, caplog):
    """Valid images, with a warning about the header"""
    checker = ExtChecker(check_as_datatype.validator_image, [])
    with caplog.at_level("WARNING", logger="megaradrp.validators"):
        assert checker(create_hdulist(primary_cards(**cards), fibers_cards()))
    if warning is None:
        assert not caplog.records
    else:
        assert warning in caplog.text


def test_check_insconf_placeholder():
    """INSCONF with zeros: the headers are incomplete"""
    checker = ExtChecker(check_as_datatype.validator_image, [])
    hdulist = create_hdulist(primary_cards(INSCONF="00000000-0000-0000-0000-000000000000"), fibers_cards())
    with pytest.raises(ValidationError, match="INSCONF is the placeholder .* the headers of the image are incomplete"):
        checker(hdulist)


def test_check_fibers_insmode():
    checker = ExtChecker(check_as_datatype.validator_image, [])
    with pytest.raises(ValidationError, match="INSMODE in HDU 0 is not equal to INSMODE in FIBERS"):
        checker(create_hdulist(primary_cards(INSMODE="MOS"), fibers_cards()))


@pytest.mark.parametrize("keyword", ["BUN093_P", "FIB100_X"])
def test_check_fibers_missing_keyword(keyword):
    fibers = fibers_cards()
    del fibers[keyword]
    checker = ExtChecker(check_as_datatype.validator_image, [])
    with pytest.raises(ValidationError, match=f"HDU 1: keyword {keyword} is missing"):
        checker(create_hdulist(primary_cards(), fibers))


def wavecalib_state(**fields):
    """State of a wavelength calibration as read from master_wlcalib.json"""
    state = {
        "instrument": "MEGARA",
        "uuid": "410f6ea0-c3df-481c-9820-5cf9e0ed3d91",
        "type": "WavelengthCalibration",
        "type_fqn": "megaradrp.products.wavecalibration.WavelengthCalibration",
        "contents": [],
        "quality_control": "GOOD",
        "tags": {"insmode": "LCB", "vph": "LR-R"},
        "meta_info": {},
        "global_offset": [0.0],
    }
    state.update(fields)
    return state


HALO = {"amplitude": 0.066, "nlines": 2, "rows": [257.5, 574.0], "profile": [0.08, 0.079]}
LINE_WIDTH = {"reference": "LCB HR-I ThAr", "total": 1.05, "nlines": 2505, "centre": None, "ncentre": 4}
PEAK_CENTROID = {
    "definition": "centroid - peak of unresolved lines, km/s, + redward",
    "window": 12,
    "background": [21, 26],
    "wavelengths": [6143.06, 6266.5, 6402.25],
    "fibers": [[1, 312], [313, 623]],
    "dc_kms": [[14.2, None], [15.6, 8.7], [11.5, 3.0]],
    "nlines": 1200,
}


@pytest.mark.parametrize(
    "fields",
    [
        {},
        {"halo": {}, "line_width": {}, "peak_centroid": {}},
        {"halo": HALO, "line_width": LINE_WIDTH},
        {"peak_centroid": PEAK_CENTROID},
    ],
)
def test_check_wavecalib(fields):
    """Calibrations with and without the optional fields (old calibrations have none)"""
    checker = check_as_datatype(MegaraDataType.WAVE_CALIB)
    assert checker(wavecalib_state(**fields))


@pytest.mark.parametrize(
    "field, value",
    [
        ("peak_centroid", {**PEAK_CENTROID, "wavelengths": ["6143.06", 6266.5, 6402.25]}),
        ("peak_centroid", {**PEAK_CENTROID, "fibers": [[1, 312, 400], [313, 623]]}),
        ("peak_centroid", {key: value for key, value in PEAK_CENTROID.items() if key != "dc_kms"}),
        ("halo", {"amplitude": -0.1, "nlines": 2}),
        ("halo", {"amplitude": 0.1, "nlines": 2, "rows": [257.5]}),
        ("halo", {"nlines": 2}),
        ("peak_centroid", {"nlines": 1200}),
        ("line_width", {"nlines": 2505}),
        ("line_width", {**LINE_WIDTH, "total": 0.0}),
    ],
)
def test_check_wavecalib_schema(field, value):
    checker = check_as_datatype(MegaraDataType.WAVE_CALIB)
    with pytest.raises(ValidationError):
        checker(wavecalib_state(**{field: value}))


@pytest.mark.parametrize(
    "field, value, message",
    [
        ("peak_centroid", {**PEAK_CENTROID, "dc_kms": [[14.2, None], [15.6, 8.7]]}, "dc_kms must have 3 rows"),
        ("peak_centroid", {**PEAK_CENTROID, "dc_kms": [[14.2], [15.6, 8.7], [11.5, 3.0]]}, "of 2 values"),
        ("peak_centroid", {**PEAK_CENTROID, "wavelengths": [6143.06, 6402.25, 6266.5]}, "must increase"),
        ("halo", {**HALO, "profile": [0.08]}, "rows and profile"),
    ],
)
def test_check_wavecalib_sizes(field, value, message):
    """The sizes that the schema cannot describe"""
    checker = check_as_datatype(MegaraDataType.WAVE_CALIB)
    with pytest.raises(ValidationError, match=message):
        checker(wavecalib_state(**{field: value}))
