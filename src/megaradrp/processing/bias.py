#
# Copyright 2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Correction of the bias"""

import logging

import numina.processing as proc

_logger = logging.getLogger(__name__)


class BiasCorrector(proc.BiasCorrector):
    """A Corrector Node that subtracts the master bias.

    Warn if the readout mode of an image is not the one of the master bias:
    the structure of the bias depends on the mode.

    Parameters
    ----------
    biasmap : numpy.ndarray
        Bias image subtracted from the data.
    rspeed : str, optional
        Readout mode of the master bias, its keyword ``RSPEED``. If not
        given, the mode of the images is not checked.
    **kwargs
        Other arguments of :class:`numina.processing.BiasCorrector`.
    """

    def __init__(self, biasmap, rspeed=None, **kwargs):
        super().__init__(biasmap, **kwargs)
        self.rspeed = rspeed

    def run(self, img):
        mode = img["primary"].header.get("RSPEED")
        if self.rspeed is not None and mode is not None and mode != self.rspeed:
            _logger.warning(
                "image %s was read in the mode %s and the master bias in %s, "
                "use a master bias of the same readout mode",
                self.get_imgid(img),
                mode,
                self.rspeed,
            )
        return super().run(img)
