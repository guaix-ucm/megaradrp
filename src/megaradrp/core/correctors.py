#
# Copyright 2011-2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Load image correctors according to present calibrations"""

import logging
import warnings

from numina.array.dqflags import DQFlag
import numina.processing as proc
from numina.processing.getters import get_corrector_for, load_corrector

from megaradrp.processing.bias import BiasCorrector
from megaradrp.processing.trimover import OverscanCorrector, TrimImage, OVERSCAN_METHODS
from megaradrp.processing.trimover import GainCorrector
from megaradrp.processing.slitflat import SlitFlatCorrector
from megaradrp.processing.diffuselight import DiffuseLightCorrector

#: Flags of the bad pixel mask whose pixels are corrected, interpolated
#: along the row. The pixels with other flags (reduced response, warm...)
#: are only marked, the slit flat corrects the reduced response.
BPM_CORRECT_FLAGS = DQFlag.DEAD | DQFlag.LOWRESP | DQFlag.HOT

get_corrector_bpm = get_corrector_for("master_bpm", proc.BadPixelCorrector, hwin=0, wwin=3, flags=BPM_CORRECT_FLAGS)
_logger = logging.getLogger(__name__)
get_corrector_dark = get_corrector_for("master_dark", proc.DarkCorrector)
get_corrector_slit_flat = get_corrector_for("master_slitflat", SlitFlatCorrector)
get_corrector_diffuse_light = get_corrector_for("diffuse_light_image", DiffuseLightCorrector)


def get_corrector_super(rinput, meta, key, correctorclass, datamodel):
    """The corrector of the calibration rinput.<key>

    .. deprecated:: 0.23
        Use numina.processing.getters.load_corrector.
    """
    warnings.warn(
        "get_corrector_super is deprecated, it will be removed in 0.24, "
        "use numina.processing.getters.load_corrector",
        DeprecationWarning,
        stacklevel=2,
    )
    return load_corrector(rinput, key, correctorclass, datamodel)


def get_corrector_bias(rinput, meta, ins, datamodel):
    """Corrector of the calibration master_bias, with BiasCorrector

    Warn if the master bias was made with another zero level method than
    the default of OverscanCorrector (keyword OVSCMETH; without it, the
    master bias was made with the spline of megaradrp 0.30 and earlier).
    The corrector warns if the readout mode of an image is not the one
    of the master bias.
    """
    rspeed = None
    value = getattr(rinput, "master_bias", None)
    if value is not None:
        with value.open() as hdul:
            method = hdul[0].header.get("OVSCMETH", "spline")
            rspeed = hdul[0].header.get("RSPEED")
        default = OVERSCAN_METHODS[0]
        if method != default:
            _logger.warning(
                "master_bias was made with the zero level method %r, the images are corrected with %r: "
                "they differ by ~0.7-0.8 ADU, make the master bias again with this version",
                method,
                default,
            )
    return load_corrector(rinput, "master_bias", BiasCorrector, datamodel, rspeed=rspeed)


def get_corrector_overscan(rinput, meta, ins, datamodel):
    detconf = ins.get_property("detector.scan")
    return OverscanCorrector(detconf, datamodel=datamodel, calibid=str(ins.get_device("detector").origin.uuid))


def get_corrector_trimming(rinput, meta, ins, datamodel):
    detconf = ins.get_property("detector.scan")
    return TrimImage(detconf, datamodel=datamodel, calibid=str(ins.get_device("detector").origin.uuid))


def get_corrector_gain(rinput, meta, ins, datamodel):
    """Convert to electrons with the gain of the readout mode of each image"""
    return GainCorrector(
        detconf=ins.get_property("detector.scan"),
        datamodel=datamodel,
        calibid=str(ins.get_device("detector").origin.uuid),
    )
