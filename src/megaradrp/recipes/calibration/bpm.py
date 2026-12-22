#
# Copyright 2011-2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Bad Pixel Mask (BPM) recipe"""

import datetime
import sys
import uuid

if sys.version_info <= (3, 10):
    datetime.UTC = datetime.timezone.utc

import numina.exceptions
import astropy.io.fits as fits
from numina.array.cosmetics import ccdmask
from numina.core import Result
from numina.array import combine
from numina.processing.combine import basic_processing_with_combination_frames

from megaradrp.core.recipe import MegaraBaseRecipe
from megaradrp.ntypes import MasterBPM
import megaradrp.requirements as reqs


class BadPixelsMaskRecipe(MegaraBaseRecipe):
    """Process defocussed FIBER_FLAT images and create MASTER_BPM product.

    This recipe process a set of defocused continuum flat images obtained in
    **Bad-pixels mask** mode and returns the master bad-pixels mask product.

    See Also
    --------
    numina.array.cosmetics.ccdmask: algorithm to select bad-pixels
    megaradrp.types.MasterBPM: description of MasterBPM product

    Notes
    -----
    Images provided in `obresult` are trimmed and corrected from overscan,
    bias and dark current (if `master_dark` is not None). The first
    half of the images are the stacked using the median and saved as
    intermediate result 'reduced_image_1.fits'. The second half is also
    combined and saved as intermediate result 'reduced_image_2.fits'

    These two images are passed to the `ccdmask` function, that selects
    bad-pixels by finding outliers in the ratio of the two images.

    The mask is returned in the field `master_bpm` of the recipe result.
    It is an image of 16 bit integers with the flags of
    :class:`numina.array.dqflags.DQFlag`: 0 for the good pixels, 1 (DEAD)
    for the pixels with low ratio and 4 (HOT) for those with high ratio.
    """

    master_bias = reqs.MasterBiasRequirement()
    master_dark = reqs.MasterDarkRequirement()

    master_bpm = Result(MasterBPM)

    def run(self, rinput):
        self.logger.info("start BPM recipe")
        nframes = len(rinput.obresult.frames)

        self.logger.debug("we have %d images", nframes)
        half = nframes // 2
        flow = self.init_filters(rinput, rinput.obresult.configuration)
        self.logger.debug("we have %d images", nframes)
        reduced1 = basic_processing_with_combination_frames(rinput.obresult.frames[:half], flow, method=combine.median)

        self.save_intermediate_img(reduced1, "reduced_image_1.fits")

        reduced2 = basic_processing_with_combination_frames(rinput.obresult.frames[half:], flow, method=combine.median)

        self.save_intermediate_img(reduced2, "reduced_image_2.fits")

        ratio, mask, sigma = ccdmask(reduced1[0].data, reduced2[0].data, mode="full")

        # flags of numina.array.dqflags.DQFlag, DEAD and HOT
        hdu = fits.PrimaryHDU(mask.astype("int16"), header=reduced1[0].header)
        hdu.header["UUID"] = str(uuid.uuid4())

        self.set_product_headers(hdu.header)

        tnow = datetime.datetime.now(datetime.UTC)
        hdu.header["history"] = "BPM creation time {}".format(tnow.isoformat())

        for frame in rinput.obresult.frames:
            with frame.open() as img:
                hdu.header["history"] = "With image {}".format(self.datamodel.get_imgid(img))

        reduced = fits.HDUList([hdu])
        self.logger.info("end BPM recipe")
        return self.create_result(master_bpm=reduced)

    def validate_input(self, recipe_input):
        """Validate input of the recipe.

        The number of frames in `recipe_input.obresult` must be even.

        Raises
        ------
        numina.exceptions.ValidationError
            If the number of frames in `obresult` is odd

        """

        obresult = recipe_input.obresult
        # Check that the number of frames is even
        nimages = len(obresult.frames)
        if nimages % 2 != 0:
            msg = f"expected even number of frames, received {nimages} instead"
            raise numina.exceptions.ValidationError(msg)
        # Continue with additional checks
        return super(BadPixelsMaskRecipe, self).validate_input(recipe_input)

    def set_product_headers(self, hdr):
        """Set metadata in the FITS headers of the main product."""
        hdr = self.set_base_headers(hdr)
        hdr["NUMTYPE"] = ("MasterBPM", "Product type")
        return hdr
