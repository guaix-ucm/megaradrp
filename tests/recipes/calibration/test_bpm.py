#
# Copyright 2015-2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Tests for the bpm mode recipe module."""

import astropy.io.fits as fits
import numpy as np
from numina.array.dqflags import DQFlag


def test_bpm(simulated_flats, master_bpm):
    """The mask of the simulated flats, computed by the fixture master_bpm"""
    bpm = fits.getdata(master_bpm)
    ncols = simulated_flats.dead_cols

    # the dead pixels are marked, in one row, and no other pixel
    rows, cols = np.nonzero(bpm)
    assert len(set(rows)) == 1
    assert cols.min() >= 0 and cols.max() < ncols
    assert ncols - 10 <= len(cols) <= ncols


def test_bpm_flags(master_bpm):
    """The pixels have the flags DEAD or HOT, in a mask of 16 bit integers (megaradrp#335)

    The dead pixels of the simulation have no signal, the ratio of the flats is
    noise there, and ccdmask marks as HOT those with a high ratio.
    """
    bpm = fits.getdata(master_bpm)
    assert bpm.dtype.kind == "i" and bpm.dtype.itemsize == 2
    assert set(np.unique(bpm)) <= {0, int(DQFlag.DEAD), int(DQFlag.HOT)}
    assert np.count_nonzero(bpm == DQFlag.DEAD) > np.count_nonzero(bpm == DQFlag.HOT)
