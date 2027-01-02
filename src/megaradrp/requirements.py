#
# Copyright 2015-2023 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Typical requirements of recipes"""

from numina.core import Parameter, Requirement
import numina.types.datatype as dt
from numina.types.multitype import MultiType

import megaradrp.ntypes
import megaradrp.products
import megaradrp.products.modelmap


class MasterBiasRequirement(Requirement):
    """Requirement for Master Bias images"""

    def __init__(self, optional=False):
        super(MasterBiasRequirement, self).__init__(
            megaradrp.ntypes.MasterBias, "Master BIAS image", optional=optional, validation=True
        )


class MasterBPMRequirement(Requirement):
    """The mask of bad pixels: a table of defects with dates, or a FITS image"""

    def __init__(self, optional=True):
        super(MasterBPMRequirement, self).__init__(
            MultiType(megaradrp.ntypes.MasterBPMTable, megaradrp.ntypes.MasterBPM),
            "Master Bad Pixel Mask",
            optional=optional,
            validation=False,
        )


class MasterDarkRequirement(Requirement):
    def __init__(self, optional=True):
        super(MasterDarkRequirement, self).__init__(
            megaradrp.ntypes.MasterDark, "Master DARK image", optional=optional, validation=True
        )


class MasterFiberFlatRequirement(Requirement):
    def __init__(self):
        super(MasterFiberFlatRequirement, self).__init__(
            megaradrp.ntypes.MasterFiberFlat, "Master fiber flat calibration", validation=True
        )


class MasterSlitFlatRequirement(Requirement):
    def __init__(self, optional=True):
        super(MasterSlitFlatRequirement, self).__init__(
            megaradrp.ntypes.MasterSlitFlat, "Master slit flat calibration", optional=optional
        )


class MasterTwilightRequirement(Requirement):
    def __init__(self, optional=True):
        super(MasterTwilightRequirement, self).__init__(
            megaradrp.ntypes.MasterTwilightFlat, "Master twlight flat calibration", optional=optional
        )


class MasterTraceMapRequirement(Requirement):
    def __init__(self):
        super(MasterTraceMapRequirement, self).__init__(
            megaradrp.products.TraceMap, "Trace information of the Apertures", validation=True
        )


class MasterAperturesRequirement(Requirement):
    def __init__(self, alias=None):
        super(MasterAperturesRequirement, self).__init__(
            MultiType(megaradrp.products.modelmap.ModelMap, megaradrp.products.TraceMap),
            "Apertures information for extraction",
            validation=True,
            alias=alias,
        )


class WavelengthCalibrationRequirement(Requirement):
    def __init__(self):
        super(WavelengthCalibrationRequirement, self).__init__(
            megaradrp.products.WavelengthCalibration, "Wavelength calibration table", validation=True
        )


class LinesCatalogRequirement(Requirement):
    def __init__(self):
        super(LinesCatalogRequirement, self).__init__(megaradrp.ntypes.MegaraLinesCatalog, "Catalog of lines")


class SkyRSSRequirement(Requirement):
    def __init__(self, optional=True):
        super(SkyRSSRequirement, self).__init__(
            megaradrp.ntypes.SkyRSS, "Row Stacked Spectra of the sky", optional=optional
        )


class SensitivityRequirement(Requirement):
    def __init__(self, optional=True):
        super(SensitivityRequirement, self).__init__(
            megaradrp.ntypes.MasterSensitivity, "Master sensitivity for flux calibration", optional=optional
        )


class ReferenceExtinction(Requirement):
    def __init__(self, optional=True):
        super(ReferenceExtinction, self).__init__(
            megaradrp.ntypes.ReferenceExtinctionTable, "Reference extinction", optional=optional
        )


class DiffuseLightRequirement(Requirement):
    def __init__(self, optional=True):
        super(DiffuseLightRequirement, self).__init__(
            megaradrp.ntypes.DiffuseLightCorrection, "Diffuse light correction image", optional=optional
        )


class CRMasksRequirement(Requirement):
    def __init__(self, optional=True):
        super(CRMasksRequirement, self).__init__(
            megaradrp.ntypes.CRMasks, "CR Pixel Masks", optional=optional, validation=False
        )


# value of extraction_offset that asks to measure the offset in each image
EXTRACTION_OFFSET_AUTO = "auto"
# value of wavelength_offset that asks to measure the offset with the sky lines
WAVELENGTH_OFFSET_AUTO = EXTRACTION_OFFSET_AUTO


class ExtractionOffsetType(dt.ListOfType):
    """A list of numbers, the coefficients of the offset, or the word "auto" """

    def __init__(self):
        super().__init__(dt.PlainPythonType(ref=0.0), accept_scalar=True)

    def convert(self, obj):
        if isinstance(obj, str):
            if obj.strip().lower() == EXTRACTION_OFFSET_AUTO:
                return EXTRACTION_OFFSET_AUTO
            raise ValueError(f"expected a list of numbers or '{EXTRACTION_OFFSET_AUTO}', got {obj!r}")
        return super().convert(obj)

    def validate(self, obj):
        if obj == EXTRACTION_OFFSET_AUTO:
            return True
        return super().validate(obj)

    def _datatype_load(self, objs):
        # the values of the observation result and of the DAL are loaded with this method
        if isinstance(objs, str):
            return self.convert(objs)
        return super()._datatype_load(objs)


class HaloCorrectionParameter(Parameter):
    """Subtract the halo of the bright lines before the extraction

    The amplitude is the one measured in the arc and stored in the wavelength
    calibration (see megaradrp.processing.halo).
    """

    def __init__(self):
        super().__init__(
            False,
            "Subtract the halo of the bright lines before the extraction, with the amplitude measured in the arc",
        )


class ExtractionOffsetParameter(Parameter):
    """Offset of the traces for the extraction

    The coefficients of a polynomial in the position of the traces in the
    reference column, added to the global offset of the traces, or "auto"
    to measure it in each image (see megaradrp.processing.traceoffset).
    """

    def __init__(self):
        super().__init__(
            [0.0],
            "Offset of the traces for the extraction: coefficients of a polynomial in y, or 'auto' to measure it",
            accept_scalar=True,
        )
        self.type = ExtractionOffsetType()


class WavelengthOffsetParameter(Parameter):
    """Offset of the wavelength calibration

    The coefficients of a polynomial in the number of the fiber, in Angstrom, that is
    subtracted from the wavelengths, in addition to the global offset of the
    calibration, or "auto" to measure it with the sky lines (see
    megaradrp.processing.skylines).
    """

    def __init__(self):
        super().__init__(
            [0.0],
            "Offset subtracted from the wavelengths: coefficients of a polynomial in the fiber number, in Angstrom, "
            "or 'auto' to measure it with the sky lines",
            accept_scalar=True,
        )
        # the same values: a list of numbers or "auto"
        self.type = ExtractionOffsetType()
