#
# Copyright 2011-2025 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Products of the Megara Pipeline"""

import logging

from numina.array.defects import DefectTable
from numina.core import DataFrameType
import numina.store.envelope as envelope
from numina.types.product import DataProductMixin
from numina.types.datatype import DataType
from numina.types.array import ArrayType, ArrayNType
from numina.types.linescatalog import LinesCatalog

import megaradrp.validators as valid
from megaradrp.datatype import MegaraDataType
from megaradrp.datamodel import MegaraDataModel, QueryAttribute

_logger = logging.getLogger(__name__)


def validate_fiber_ext(header_f):
    _logger.debug("validate fiber extension")


class Point2D(ArrayNType):
    """A type of 2D cartesian coordinates"""

    def __init__(self, *args, **kwds):
        super(ArrayNType, self).__init__(2)


class MegaraFrame(DataFrameType):
    """A processed frame"""

    DATATYPE = MegaraDataType.IMAGE_RAW
    tags_headers = {}

    def __init__(self, *args, **kwds):
        super(MegaraFrame, self).__init__(datamodel=MegaraDataModel)

    def validate_hdulist(self, hdulist):
        """Validate the frame with the checker of its DATATYPE"""
        _logger.debug(f"validate {self.DATATYPE.name}")
        checker = valid.check_as_datatype(self.DATATYPE)
        return checker(hdulist)

    def extract_tags(self, obj):
        """Extract tags from serialized file"""

        objl = self.convert(obj)
        ext = self.datamodel.extractor_map["fits"]
        tags = {}

        if objl:
            with objl.open() as hdulist:
                for field in self.names_t:
                    tags[field] = ext.extract(field, hdulist)
                return tags
        else:
            return {}


class ProcessedFrame(MegaraFrame):
    """A processed frame"""

    DATATYPE = MegaraDataType.IMAGE_PROCESSED
    tags_headers = {}


class ProcessedImage(ProcessedFrame):
    """A processed image"""

    DATATYPE = MegaraDataType.IMAGE_PROCESSED


class ProcessedRSS(ProcessedFrame):
    """A processed RSS image"""

    DATATYPE = MegaraDataType.RSS_PROCESSED


class ProcessedMultiRSS(ProcessedFrame):
    """A processed RSS image not to be stored"""

    pass


class ProcessedSpectrum(ProcessedFrame):
    """A 1d spectrum"""

    DATATYPE = MegaraDataType.SPEC_PROCESSED
    pass


class ProcessedImageProduct(DataProductMixin, ProcessedImage):
    pass


class ProcessedRSSProduct(DataProductMixin, ProcessedRSS):
    pass


class ProcessedSpectrumProduct(DataProductMixin, ProcessedSpectrum):
    pass


class MegaraLinesCatalog(LinesCatalog):
    __tags__ = {"speclamp": QueryAttribute("speclamp", str), "vph": QueryAttribute("vph", str)}
    # We are not passing the table of query_attrs in datamodel

    def name(self):
        return "LinesCatalog"


class MasterBias(ProcessedImageProduct):
    """A Master Bias image"""

    DATATYPE = MegaraDataType.MASTER_BIAS


class MasterTwilightFlat(ProcessedRSSProduct):
    __tags__ = ["insmode", "vph", "confid"]
    DATATYPE = MegaraDataType.MASTER_TWILIGHT


class MasterDark(ProcessedImageProduct):
    """A Master Dark image"""

    DATATYPE = MegaraDataType.MASTER_DARK


class MasterFiberFlat(ProcessedRSSProduct):
    __tags__ = ["insmode", "vph", "confid"]
    DATATYPE = MegaraDataType.MASTER_FLAT


class MasterSlitFlat(ProcessedImageProduct):
    __tags__ = ["insmode", "vph"]
    DATATYPE = MegaraDataType.MASTER_SLITFLAT


class MasterBPM(ProcessedImageProduct):
    """Bad Pixel Mask product, a FITS image

    The value of each pixel of the mask is the OR of the flags of
    :class:`numina.array.dqflags.DQFlag` of its defects, 0 for a good
    pixel (1 dead, 2 low response, 4 hot, 8 reduced response, 16 warm...).
    The recipes correct the pixels with the flags of
    :data:`megaradrp.core.correctors.BPM_CORRECT_FLAGS`, the others are
    only marked. The mask applies to the images of any date.

    See Also
    --------
    MasterBPMTable: the mask as a table of defects with dates
    """

    DATATYPE = MegaraDataType.MASTER_BPM


class MasterBPMTable(DataProductMixin, DataType):
    """Bad pixel mask as a table of the defects of the detector, with their dates

    The table is read from an ECSV file (format 2) as a
    :class:`numina.array.defects.DefectTable`: rectangular regions of
    pixels, the flags of :class:`numina.array.dqflags.DQFlag` of their
    defects, and the dates between which they apply. The mask of each
    image is the OR of the regions valid on its date of observation,
    with the same flags as in :class:`MasterBPM`.
    """

    __numina_formats__ = {1: "_datatype_load", 2: "_load_ecsv_defects"}

    def __init__(self):
        super().__init__(ptype=DefectTable)

    def _load_ecsv_defects(self, path):
        """Read a table of defects, format 2"""
        return DefectTable.from_ecsv(path)

    def _datatype_load(self, obj):
        """Read a table of defects from an ECSV file without envelope

        Raises
        ------
        numina.store.envelope.FormatError
            If `obj` is not an ECSV file (a FITS mask, read by :class:`MasterBPM`).
        """
        if obj is None:
            return None
        if envelope.container(obj) != "ecsv":
            raise envelope.FormatError(f"{obj}: not a table of defects in ECSV")
        return DefectTable.from_ecsv(obj)

    def validate(self, obj):
        if obj is None:
            return True
        return super().validate(obj)


class CRMasks(ProcessedImageProduct):
    """Cosmic Ray Masks product"""

    DATATYPE = MegaraDataType.CR_MASKS


class DiffuseLightCorrection(ProcessedImageProduct):
    """Image to correct from diffuse light"""

    pass


class MasterSensitivity(ProcessedSpectrumProduct):
    """Sensitivity correction."""

    __tags__ = ["insmode", "vph"]


class SkyRSS(ProcessedRSS):
    """A processed RSS image"""

    pass


class ReferenceExtinctionTable(DataProductMixin, ArrayType):
    """Atmospheric Extinction.

    The array has two columns, wavelength and extinction. In the ECSV
    files with envelope (format 2) they are read by name.
    """

    #: Columns of the array read from a file in format 2
    ecsv_columns = ("wavelength", "extinction")

    def validate(self, obj):
        if obj is None:
            # None is valid
            pass
        else:
            super(ReferenceExtinctionTable, self).validate(obj)

    def convert(self, obj):
        # Support None value
        if obj is None:
            return None
        else:
            return super(ReferenceExtinctionTable, self).convert(obj)


class ReferenceSpectrumTable(DataProductMixin, ArrayType):
    """The spectrum of a reference star"""

    pass


class JSONstorage(DataType):
    def __init__(self, default=None):
        super(JSONstorage, self).__init__(ptype=dict, default=default)

    def _datatype_dump(self, obj, where):
        import json

        filename = where + ".json"

        with open(filename, "w") as fd:
            fd.write(json.dumps(obj, sort_keys=True, indent=2, separators=(",", ": ")))

        return filename

    def _datatype_load(self, obj):
        import json

        try:
            with open(obj, "r") as fd:
                data = json.load(fd)
        except IOError as e:
            raise e
        return data


class FocusWavelength(JSONstorage):
    """Rich table with focus and wavelength"""

    pass
