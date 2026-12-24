import pytest
from numina.core import ObservationResult
from numina.instrument.assembly import configure_obresult
from numina.instrument.generic import InstrumentGeneric
from megaradrp.loader import load_drp
from megaradrp.testing.create_image import create_simple_frame


@pytest.mark.parametrize(
    "conf, uuix",
    [
        ["default", "9f3fecbf-376c-47ae-a188-313b7d829104"],
        [
            "9f3fecbf-376c-47ae-a188-313b7d829104",
            "9f3fecbf-376c-47ae-a188-313b7d829104",
        ],
        [
            "ca3558e3-e50d-4bbc-86bd-da50a0998a48",
            "ca3558e3-e50d-4bbc-86bd-da50a0998a48",
        ],
        [
            "9a86b2b2-3f7d-48ec-8f4f-3780ec967c90",
            "9a86b2b2-3f7d-48ec-8f4f-3780ec967c90",
        ],
        [
            "66f2283e-3049-4d4b-8ef1-14d62fcb611d",
            "66f2283e-3049-4d4b-8ef1-14d62fcb611d",
        ],
        [
            "4fd05b24-2ed9-457b-b563-a3c618bb1d4c",
            "4fd05b24-2ed9-457b-b563-a3c618bb1d4c",
        ],
    ],
)
def test_loader1(conf, uuix):
    obs = ObservationResult(instrument="MEGARA")
    obs.frames.append(create_simple_frame(insconf=uuix))
    obs.profile = conf

    ins = configure_obresult(obs, load_drp())
    assert isinstance(ins, InstrumentGeneric)
    assert str(ins.origin.uuid) == uuix
    assert obs.profile == uuix
    # the gain of the two amplifiers in each readout mode
    gain = ins.get_property("detector.scan")["gain"]
    assert gain == {"SLOW": [1.76, 1.63], "FAST": [3.70, 3.43]}
