#
# Copyright 2011-2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Base scientific recipe for MEGARA"""

import copy

from numina.core import Parameter
from numina.core.requirements import ObservationResultRequirement
from numina.util.flow import SerialFlow
from numina.array import combine
from numina.array.dqflags import DQFlag
from numina.processing.combine import CRMASK_METHODS, basic_processing_with_combination

from megaradrp.core.recipe import MegaraBaseRecipe
import megaradrp.requirements as reqs

from megaradrp.processing.aperture import ApertureExtractor, shift_traces
from megaradrp.processing.cosmicrays import METHOD_NAME, CosmicRayMean, check_masks_images, maximum_number
from megaradrp.processing.wavecalibration import WavelengthCalibrator, shift_wavelengths
from megaradrp.processing.fiberflat import FlipLR, FiberFlatCorrector
from megaradrp.processing.trimover import image_gains
from megaradrp.processing.twilight import TwilightCorrector
from megaradrp.processing.extractobj import compute_centroid, compute_dar
from megaradrp.processing.halo import apply_halo_correction
from megaradrp.processing.nonlinearity import report_loss
from megaradrp.processing.objectlight import ObjectLight, report_light
from megaradrp.processing.pixmask import pixmask_hdu
from megaradrp.processing.saturation import SaturationCounter, report_saturation
from megaradrp.processing.sky import subtract_sky, subtract_sky_rss
from megaradrp.processing.skylines import SkyLinesCheck

#: Combination methods of the scientific and standard star recipes
COMBINATION_METHODS = ["mean", "median", "sigmaclip", "mediancr", "meancrt", "meancr", "meancr2", METHOD_NAME]
METHOD_DESCRIPTION = (
    "Combination method. 'meancr_auto' is the mean without the cosmic rays of each image; "
    "the other methods with 'cr' need 'crmasks'"
)


class ImageRecipe(MegaraBaseRecipe):
    """Base Image.

    The saturated pixels of each image are flagged in the extension ``PIXMASK``
    of the RSS, and summarized in keywords and in the log, see
    :mod:`megaradrp.processing.saturation`. Their flux is not corrected.
    The flux lost by the non-linearity of the detector is only estimated, see
    :mod:`megaradrp.processing.nonlinearity`.

    The zero point of the wavelength calibration is checked with the sky lines, with a
    warning if it is off by more than half a pixel, see
    :mod:`megaradrp.processing.skylines`. By default the wavelengths are not corrected.
    With ``wavelength_offset: auto`` the offset measured is subtracted from them; if it can not
    be measured, there is a warning and they are not corrected. The offset can also be
    given, for example the one measured in other observing block of the same night, which
    is in the log. An image in ``sky_rss`` has to be reduced with the same correction.

    By default the images are combined with the median. With ``method: meancr_auto``,
    the default in the standard star recipes, they are combined with the mean, which
    has less noise, without the cosmic rays of each image, see
    :mod:`megaradrp.processing.cosmicrays`. If too many pixels of an image look like
    cosmic rays, there is a warning and the median is used.

    The methods that use the masks in ``crmasks`` need the masks of the images of the
    observing block, in the same order. With the masks of other images, the recipe stops.
    """

    #: Warn if the light changes between the images, see :mod:`megaradrp.processing.objectlight`
    compare_light = False

    # Requirements
    obresult = ObservationResultRequirement()
    method = Parameter("median", description=METHOD_DESCRIPTION, choices=COMBINATION_METHODS)
    method_kwargs = Parameter(dict(), description="Arguments for combination method", optional=True)
    master_bias = reqs.MasterBiasRequirement()
    master_dark = reqs.MasterDarkRequirement()
    master_bpm = reqs.MasterBPMRequirement()
    master_slitflat = reqs.MasterSlitFlatRequirement()
    master_wlcalib = reqs.WavelengthCalibrationRequirement()
    master_fiberflat = reqs.MasterFiberFlatRequirement()
    master_twilight = reqs.MasterTwilightRequirement()
    master_apertures = reqs.MasterAperturesRequirement(alias="master_traces")
    sky_rss = reqs.SkyRSSRequirement(optional=True)
    extraction_offset = reqs.ExtractionOffsetParameter()
    wavelength_offset = reqs.WavelengthOffsetParameter()
    halo_correction = reqs.HaloCorrectionParameter()
    ignored_sky_bundles = Parameter([], "Ignore these sky bundles")
    master_sensitivity = reqs.SensitivityRequirement()
    reference_extinction = reqs.ReferenceExtinction()
    relative_threshold = Parameter(0.3, "Threshold for peak detection")
    diffuse_light_image = reqs.DiffuseLightRequirement()
    crmasks = reqs.CRMasksRequirement(optional=True)

    def base_run(self, rinput):

        if rinput.method in CRMASK_METHODS and rinput.crmasks is not None:
            self.check_crmasks(rinput.crmasks, rinput.obresult.frames)

        # 2D reduction
        flow1 = self.init_filters(rinput, rinput.obresult.configuration)
        detconf = rinput.obresult.configuration.get_property("detector.scan")
        if rinput.method == METHOD_NAME:
            limits = []
            for frame in rinput.obresult.frames:
                with frame.open() as hdul:
                    _, gain1, gain2 = image_gains(hdul, detconf)
                    limits.append(maximum_number(hdul[0].header["EXPTIME"]))
            fmethod = CosmicRayMean(gain1, gain2, limits=limits)
        else:
            fmethod = getattr(combine, rinput.method)

        # the saturated pixels are counted in each image, after the overscan and the trimming
        counter = SaturationCounter(detconf, datamodel=self.datamodel)
        nodes = [flow1[0], counter]
        if self.compare_light:
            light = ObjectLight(detconf, datamodel=self.datamodel)
            nodes.append(light)
        flows = [SerialFlow(nodes)] + list(flow1[1:])

        img = basic_processing_with_combination(rinput, flows, method=fmethod, method_kwargs=rinput.method_kwargs)
        hdr = img[0].header
        self.set_base_headers(hdr)
        if self.compare_light:
            report_light(hdr, light.relative_light(), logger=self.logger)
        if isinstance(fmethod, CosmicRayMean):
            self.report_cosmic_rays(hdr, fmethod)
        if isinstance(fmethod, CosmicRayMean) and fmethod.reliable:
            saturated, cosmic = fmethod.saturated, fmethod.repaired
        else:
            # the name of the method that was used
            saturated, cosmic = counter.combined_mask(fmethod.__name__), False
        counter.write_keywords(hdr, saturated)
        if rinput.halo_correction:
            apply_halo_correction(img, rinput.master_wlcalib, logger=self.logger)

        self.save_intermediate_img(img, "reduced_image.fits")

        reduced2d = copy.deepcopy(img)
        # converted to the fibers in the 1D reduction
        img.append(pixmask_hdu(saturated * int(DQFlag.SATURATED) + cosmic * int(DQFlag.COSMIC)))

        offset, history = self.resolve_extraction_offset(rinput, rinput.master_apertures, flow=flow1)

        report_loss(img, detconf, shift_traces(rinput.master_apertures, offset), logger=self.logger)

        # 1D, extraction, Wl calibration, Flat fielding
        reduced_rss = self.run_reduction_1d(
            img,
            rinput.master_apertures,
            rinput.master_wlcalib,
            rinput.master_fiberflat,
            rinput.master_twilight,
            offset=offset,
            wavelength_offset=rinput.wavelength_offset,
        )
        for line in history:
            reduced_rss[0].header.add_history(line)
        report_saturation(reduced_rss, len(rinput.obresult.frames), logger=self.logger)
        self.save_intermediate_img(reduced_rss, "reduced_rss.fits")

        return reduced2d, reduced_rss

    def check_crmasks(self, crmasks, frames):
        """Raise a RecipeError if the masks of cosmic rays are not of the raw images in `frames`"""
        images = []
        for frame in frames:
            with frame.open() as hdul:
                images.append(hdul[0].header.get("UUID"))
        with crmasks.open() as hdul:
            check_masks_images(hdul, images, logger=self.logger)

    def report_cosmic_rays(self, hdr, crmean):
        """Record in the log and in the header the pixels with cosmic rays of each image"""
        if len(crmean.counts) == 1:
            self.logger.warning("the cosmic rays can not be found with only one image")
            return
        text = ", ".join(str(count) for count in crmean.counts)
        if crmean.negative:
            self.logger.info("%d rows with a negative level, their cosmic rays are not counted", crmean.negative)
        if not crmean.reliable:
            if crmean.damaged:
                self.logger.warning(
                    "%d rows have a negative level in some image: it may be damaged, the images are combined with "
                    "the median instead of '%s'",
                    crmean.negative,
                    METHOD_NAME,
                )
                hdr.add_history(f"Method {METHOD_NAME} not used, rows with a negative level: {crmean.negative}")
            else:
                limits = ", ".join(f"{limit:.0f}" for limit in crmean.limits)
                self.logger.warning(
                    "too many pixels look like cosmic rays (%s in each image, the maximum is %s): the images are not "
                    "equivalent, they are combined with the median instead of '%s'",
                    text,
                    limits,
                    METHOD_NAME,
                )
                hdr.add_history(f"Method {METHOD_NAME} not used, too many pixels in each image: {text}")
            if len(crmean.counts) == 2:
                self.logger.warning("the median of two images does not remove their cosmic rays")
            return
        self.logger.info("pixels with cosmic rays in each image, not used in the mean: %s", text)
        hdr.add_history(f"Pixels with cosmic rays in each image: {text}")
        if crmean.replaced:
            self.logger.info(
                "%d saturated pixels of the images not used in the mean, replaced with the other images",
                crmean.replaced,
            )
            hdr.add_history(f"Saturated pixels of the images not used in the mean: {crmean.replaced}")

    def run_reduction_1d(self, img, tracemap, wlcalib, fiberflat, twflat=None, offset=None, wavelength_offset=(0.0,)):
        # 1D, extraction, Wl calibration, Flat fielding
        auto = wavelength_offset == reqs.WAVELENGTH_OFFSET_AUTO
        if not auto:
            # the sky lines are compared with the calibration that is applied
            wlcalib = shift_wavelengths(wlcalib, wavelength_offset)
        check = SkyLinesCheck(wlcalib, self.datamodel, logger=self.logger, corrected=auto)
        flow1 = SerialFlow([ApertureExtractor(tracemap, self.datamodel, offset=offset), FlipLR(), check])
        img = flow1(img)

        if auto:
            if check.result is None:
                self.logger.warning("the offset of the wavelengths can not be measured, they are not corrected")
                wavelength_offset = [0.0]
            else:
                wavelength_offset = check.result["wavelength_offset"]
                wlcalib = shift_wavelengths(wlcalib, wavelength_offset)
        if any(wavelength_offset):
            text = ", ".join(f"{coeff:.6g}" for coeff in wavelength_offset)
            origin = "measured with the sky lines" if auto else "given"
            self.logger.info("wavelengths corrected with the offset %s: [%s] Angstrom", origin, text)
            img[0].header.add_history(f"Wavelength offset {origin}: [{text}]")

        correctors = []
        correctors.append(WavelengthCalibrator(wlcalib, self.datamodel))
        correctors.append(FiberFlatCorrector(fiberflat.open(), self.datamodel))

        if twflat:
            correctors.append(TwilightCorrector(twflat.open(), self.datamodel))

        flow2 = SerialFlow(correctors)

        reduced_rss = flow2(img)
        return reduced_rss

    def compute_dar(self, img):
        import numpy.polynomial.polynomial as pol

        wl, xdar, ydar = compute_dar(img, logger=self.logger)
        print("DAR, x:", pol.polyfit(wl, xdar, deg=3))
        print("DAR: y:", pol.polyfit(wl, ydar, deg=3))

    def centroid(self, rssdata, fiberconf, c1, c2, point):
        return compute_centroid(rssdata, fiberconf, c1, c2, point, logger=self.logger)

    def run_sky_subtraction(self, img, sky_rss=None, ignored_sky_bundles=None):

        if sky_rss is None:
            self.logger.info("compute sky from SKY bundles")
            if ignored_sky_bundles:
                self.logger.info("sky bundles ignored: %s", ignored_sky_bundles)
            return subtract_sky(img, ignored_sky_bundles=ignored_sky_bundles, logger=self.logger)
        else:
            self.logger.info("use sky RSS image")
            return subtract_sky_rss(img, sky_img=sky_rss, logger=self.logger)
