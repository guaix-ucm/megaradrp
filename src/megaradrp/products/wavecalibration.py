#
# Copyright 2011-2025 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Products of the Megara Pipeline: Wavelength  Calibration"""

from numina.array.wavecalib.arccalibration import SolutionArcCalibration
import numpy.polynomial.polynomial as nppol

from .structured import BaseStructuredCalibration

# Flags of a wavelength solution that make it invalid
INVALID_SOLUTION_FLAGS = frozenset(["high_residual", "deviant"])
# the first-pass solution was rejected by the model of the coefficients vs fiber,
# the refinement started from the coefficients interpolated from the other fibers
INTERPOLATED_FLAG = "interpolated"


class FiberSolutionArcCalibration:
    """Wavelength solution of a fiber

    `flags` are the results of the quality checks of the solution:

    - "high_residual": the residual of the fit is large compared with the pixel
    - "deviant": the wavelengths differ from those of the neighbouring fibers
    - "edge_deviation": they differ only near the borders of the detector
    - "not_refined": the solution was not refined with all the lines
    - "interpolated": the solution of the first pass departed from the model of
      the coefficients vs fiber, and the refinement started from the
      coefficients of the model, interpolated from the other fibers (the
      solution is valid)

    A solution with a flag in INVALID_SOLUTION_FLAGS is not valid.
    """

    def __init__(self, fibid, solution, flags=None):
        self.fibid = fibid
        self.solution = solution
        self.flags = list(flags) if flags is not None else []

    @property
    def valid(self):
        return INVALID_SOLUTION_FLAGS.isdisjoint(self.flags)

    def add_flag(self, flag):
        """Add a quality flag to the solution, once"""
        if flag not in self.flags:
            self.flags.append(flag)

    def __getstate__(self):
        return {"fibid": self.fibid, "solution": self.solution.__getstate__(), "flags": self.flags}

    def __setstate__(self, state):
        self.fibid = state["fibid"]
        new = SolutionArcCalibration.__new__(SolutionArcCalibration)
        new.__setstate__(state["solution"])
        self.solution = new
        # solutions saved before the quality flags
        self.flags = list(state.get("flags", []))


class WavelengthCalibration(BaseStructuredCalibration):
    """Wavelength Calibration Product

    `halo` holds the halo of the bright lines measured in the arc
    (:mod:`megaradrp.processing.halo`): "amplitude", the fraction of the flux
    in the halo at the centre of the slit, "nlines", the number of lines
    measured, and, if measured, "rows" and "profile", the amplitude along the
    slit at those rows of the image. It is empty in calibrations made before it
    was measured, and in the VPHs where it is not measured.

    `line_width` holds the width of the lines of the arc relative to a
    reference (:func:`megaradrp.processing.linewidth.width_index`):
    "reference", the instrument mode, VPH and lamp of the reference, "total",
    "centre" and "corners", the median ratio of the FWHM of the lines to the
    reference in all the detector, in its centre and in its corners, and
    "nlines", "ncentre" and "ncorners", the number of lines. It is empty in
    calibrations made before it was measured, and without a reference for
    the VPH and lamp.

    `peak_centroid` holds the offset between the centroid and the peak of the
    isolated lines of the arc (:mod:`megaradrp.processing.peakcentroid`), in
    km/s, positive redward: the shift of a line much broader than the line
    spread function relative to this calibration, which refers the
    wavelengths to the peak of unresolved lines. "wavelengths" are those of
    the lines, "fibers" the first and last fiber of each band, and "dc_kms"
    the median offset per line and band (None without measurements); see
    :func:`megaradrp.processing.peakcentroid.broad_line_shift`. It is empty
    in calibrations made before it was measured.
    """

    __tags__ = ["insmode", "vph"]

    def __init__(self, instrument="unknown"):
        super(WavelengthCalibration, self).__init__(instrument)
        self.contents = []
        self.global_offset = nppol.Polynomial([0.0])
        self.halo = {}
        self.line_width = {}
        self.peak_centroid = {}

    def tag_names(self):
        return ["insmode", "vph"]

    def invalid_fibers(self):
        """Fibers with an invalid wavelength solution"""
        return [val.fibid for val in self.contents if not val.valid]

    def __getstate__(self):
        st = super(WavelengthCalibration, self).__getstate__()

        st["contents"] = [val.__getstate__() for val in self.contents]
        st["global_offset"] = self.global_offset.coef
        if self.halo:
            st["halo"] = dict(self.halo)
        if self.line_width:
            st["line_width"] = dict(self.line_width)
        if self.peak_centroid:
            st["peak_centroid"] = dict(self.peak_centroid)
        return st

    def __setstate__(self, state):
        super(WavelengthCalibration, self).__setstate__(state)

        self.global_offset = nppol.Polynomial(state.get("global_offset", [0.0]))
        self.halo = dict(state.get("halo", {}))
        self.line_width = dict(state.get("line_width", {}))
        self.peak_centroid = dict(state.get("peak_centroid", {}))

        self.contents = []
        # Handle dictionary
        if isinstance(state["contents"], dict):
            values = state["contents"].values()
        else:
            values = state["contents"]

        for val in values:
            new = FiberSolutionArcCalibration.__new__(FiberSolutionArcCalibration)
            new.__setstate__(val)
            self.contents.append(new)
