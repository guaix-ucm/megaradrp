#
# Copyright 2015-2025 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Arc Calibration Recipe for Megara"""

from copy import deepcopy
import errno
import os

import numpy

from numina.core import Result, Parameter, DataFrameType
from numina.core.requirements import ObservationResultRequirement
from numina.array.display.polfit_residuals import polfit_residuals
from numina.array.display.polfit_residuals import polfit_residuals_with_sigma_rejection
from numina.array.display.ximplotxy import ximplotxy
from numina.array.wavecalib.arccalibration import arccalibration_direct
from numina.array.wavecalib.arccalibration import fit_list_of_wvfeatures
from numina.array.wavecalib.arccalibration import gen_triplets_master
from numina.array.wavecalib.arccalibration import refine_arccalibration
from numina.array.wavecalib.core import find_fxpeaks
from numina.array.wavecalib.solutionarc import CrLinear
from numina.array.wavecalib.solutionarc import SolutionArcCalibration
from numina.core.validator import range_validator
from numina.util.flow import SerialFlow
from numina.array import combine
from numina.processing.combine import basic_processing_with_combination

from megaradrp.ntypes import ProcessedFrame, ProcessedRSS
from megaradrp.processing.aperture import ApertureExtractor
from megaradrp.processing.arcqc import check_qc_wlcalib, flag_solutions
from megaradrp.processing.fiberflat import Splitter, FlipLR
from megaradrp.processing.halo import WINGS_VPH, measure_halo, measure_halo_profile, wavelengths_of_columns
from megaradrp.processing.linewidth import (
    WIDTH_HIGH,
    WIDTH_LOW,
    WIDTH_ZONES,
    fit_width_model,
    measure_line_widths,
    width_hdulist,
    width_image,
    width_index,
    width_index_header,
    width_reference,
)
from megaradrp.processing.peakcentroid import measure_peak_centroid, peak_centroid_ends, peak_centroid_table
from megaradrp.processing.saturation import saturated_pixels
from megaradrp.processing.trimover import image_gains
from megaradrp.core.recipe import MegaraBaseRecipe
from megaradrp.products import WavelengthCalibration
from megaradrp.products.wavecalibration import INTERPOLATED_FLAG, FiberSolutionArcCalibration
import megaradrp.requirements as reqs

LABEL_REJECTED = "rejected by the model of the coefficients, interpolated in the second pass"
LABEL_INTERPOLATED = "refined from the coefficients interpolated from the other fibers"


def plot_vs_fiber(fibids, values, ylabel, marked=(), label=""):
    """Figure of `values` vs fiber number, with the fibers in `marked` highlighted"""
    from matplotlib.figure import Figure

    fig = Figure()
    _, ax = ximplotxy(
        fibids,
        values,
        xlabel="fiber number",
        ylabel=ylabel,
        linestyle="",
        marker=".",
        color="C0",
        show=False,
        tight_layout=True,
        fig=fig,
    )
    marked = set(marked)
    sel = [i for i, fibid in enumerate(fibids) if fibid in marked]
    if sel:
        ax.plot(
            [fibids[i] for i in sel],
            [values[i] for i in sel],
            linestyle="",
            marker="o",
            markersize=7,
            markerfacecolor="none",
            color="C3",
            label=f"{label} ({len(sel)})",
        )
        ax.legend(fontsize="small")
    return fig


def add_untraced_fibers(tracemap, wlcalib):
    """List as missing in `wlcalib` the fibers without an entry in the contents of `tracemap`

    A ModelMap has no entry for its missing fibers, a TraceMap has one,
    marked invalid. Returns the number of fibers added.
    """
    traced = {trace.fibid for trace in tracemap.contents}
    untraced = [
        fibid
        for fibid in range(1, tracemap.total_fibers + 1)
        if fibid not in traced and fibid not in wlcalib.missing_fibers
    ]
    wlcalib.missing_fibers.extend(untraced)
    return len(untraced)


class ArcCalibrationRecipe(MegaraBaseRecipe):
    """Provides wavelength calibration information from arc images.

    This recipes process a set of arc images obtained in
    *Arc Calibration* mode and returns the information required
    to perform wavelength calibration and resampling in other recipes,
    in the form of a WavelengthCalibration object. The recipe also returns
    an image of the FWHM of the arc lines over the detector, the result
    images up to dark correction, and the result of the processing
    up to aperture extraction.


    See Also
    --------
    megaradrp.products.WavelengthCalibration: description of WavelengthCalibration product
    megaradrp.products.LinesCatalog: description of the catalog of lines
    megaradrp.processing.aperture: aperture extraction
    numina.array.wavecalib.arccalibration: wavelength calibration algorithm
    megaradrp.instrument.configs: instrument configuration

    Notes
    -----
    Images provided in `obresult` are trimmed and corrected from overscan,
    bad pixel mask (if `master_bpm` is not None), bias and dark current
    (if `master_dark` is not None).
    Images thus corrected are the stacked using the median.

    The result of the combination is saved as an intermediate result, named
    'reduced_image.fits'. This combined image is also returned in the field
    `reduced_image` of the recipe result.

    The apertures in the 2D image are extracted, using the information in
    `master_traces`. the result of the extraction is saved as an intermediate
    result named 'reduced_rss.fits'. This RSS is also returned in the field
    `reduced_rss` of the recipe result. With `extraction_offset` "auto", the
    offset of the traces is measured in each arc image (the lines illuminate
    all the fibers), which allows using the traces of another night.

    For each fiber in the reduced RSS, the peaks are detected and sorted
    by peak flux. `nlines` is used to select the brightest peaks. If it is a
    list, then the peaks are divided, by their position, in as many groups as
    elements in the list and `nlines[0]` peaks are selected in the first
    group, `nlines[1]` peaks in the second, etc.

    The selected peaks are matched against the catalog of lines in `lines_catalog`.
    The matched lines, the quality of the match and other relevant information is
    stored in the product WavelengthCalibration object. The wavelength of the matched
    features is fitted to a polynomial
    of degree `polynomial_degree`. The coefficients of the polynomial are
    stored in the final `master_wlcalib` object for each fiber.

    The FWHM of the bright, isolated and not saturated lines is measured
    with a Gaussian fit in one of every three fibers, and a smooth model
    of the FWHM over the detector is fitted to them. `fwhm_image` has the
    model evaluated in each pixel of the detector, with the model in its
    header and the lines measured in its extension LINES; see
    :mod:`megaradrp.processing.linewidth`. The width of the lines relative
    to a reference for the VPH and lamp is stored in the field `line_width`
    of `master_wlcalib`, with a warning if the lines are wider (check the
    focus of the spectrograph); the QC does not depend on it.

    The wavelengths of the solution refer to the peak of the arc lines. As
    the line spread function is asymmetric, a line much broader than it
    appears shifted by the offset between the centroid and the peak of the
    lines, which is measured in the isolated bright lines of the arc and
    stored in the field `peak_centroid` of `master_wlcalib` (km/s per line
    and band of fibers); see :mod:`megaradrp.processing.peakcentroid`. The
    solution does not change.

    """

    # Requirements
    method = Parameter("median", description="Combination method", choices=["mean", "median", "mediancr", "sigmaclip"])
    method_kwargs = Parameter(dict(), description="Arguments for combination method", optional=True)

    obresult = ObservationResultRequirement()
    master_bias = reqs.MasterBiasRequirement()
    master_dark = reqs.MasterDarkRequirement()
    master_bpm = reqs.MasterBPMRequirement()
    master_apertures = reqs.MasterAperturesRequirement()
    extraction_offset = reqs.ExtractionOffsetParameter()
    lines_catalog = reqs.LinesCatalogRequirement()
    polynomial_degree = Parameter(
        5, "Polynomial degree of arc calibration", as_list=True, nelem="+", validator=range_validator(minval=1)
    )
    nlines = Parameter(
        20,
        "Use the 'nlines' brightest lines of the spectrum",
        as_list=True,
        nelem="+",
        validator=range_validator(minval=0),
    )
    debug_plot = Parameter(0, "Save intermediate tracing plots")
    store_pdf_with_refined_fits = Parameter(
        0,
        description="Store PDF plot with refined fits for each fiber",
    )

    # Results
    reduced_image = Result(ProcessedFrame)
    reduced_rss = Result(ProcessedRSS)
    master_wlcalib = Result(WavelengthCalibration)
    fwhm_image = Result(DataFrameType)

    def run_qc(self, recipe_input, recipe_result):
        """Quality of the wavelength calibration, from the flags of the solutions"""
        self.logger.info("start arc recipe QC")
        wlcalib = recipe_result.master_wlcalib
        insmode = wlcalib.tags.get("insmode", "LCB")
        nfibers, ignored_ids = (623, [623]) if insmode == "LCB" else (644, [635])
        recipe_result.qc = check_qc_wlcalib(wlcalib, nfibers, ignored_ids, logger=self.logger)
        self.logger.info("Result QC is %s", recipe_result.qc)
        self.logger.info("end arc recipe QC")
        return recipe_result

    def run(self, rinput):
        """Execute the recipe.

        Parameters
        ----------
        rinput : ArcCalibrationRecipe.RecipeInput

        Returns
        -------
        ArcCalibrationRecipe.RecipeResult

        """

        self.logger.info("starting arc calibration recipe")

        debugplot = rinput.debug_plot if self.intermediate_results else 0

        obresult = rinput.obresult
        obresult_meta = obresult.metadata_with(self.datamodel)

        flow1 = self.init_filters(rinput, rinput.obresult.configuration)
        fmethod = getattr(combine, rinput.method)
        img = basic_processing_with_combination(rinput, flow1, method=fmethod, method_kwargs=rinput.method_kwargs)
        hdr = img[0].header
        self.set_base_headers(hdr)

        self.save_intermediate_img(img, "reduced_image.fits")

        offset, history = self.resolve_extraction_offset(rinput, rinput.master_apertures, flow=flow1)
        splitter1 = Splitter()
        calibrator_aper = ApertureExtractor(rinput.master_apertures, self.datamodel, offset=offset)
        flipcor = FlipLR()

        flow2 = SerialFlow([splitter1, calibrator_aper, flipcor])

        reduced_rss = flow2(img)
        for line in history:
            reduced_rss[0].header.add_history(line)
        self.save_intermediate_img(reduced_rss, "reduced_rss.fits")

        reduced2d = splitter1.out

        self.logger.info("extract fibers, %i", len(rinput.master_apertures.contents))

        # WL calibration goes here
        initial_data_wlcalib, data_wlcalib = self.calibrate_wl(
            reduced_rss[0].data,
            rinput.lines_catalog,
            rinput.polynomial_degree,
            rinput.master_apertures,
            rinput.nlines,
            debugplot=debugplot,
            store_pdf_with_refined_fits=rinput.store_pdf_with_refined_fits,
        )

        initial_data_wlcalib.tags = rinput.obresult.tags
        final = initial_data_wlcalib
        final.update_metadata(self)
        final.update_metadata_origin(obresult_meta)

        self.save_structured_as_json(initial_data_wlcalib, "initial_master_wlcalib.json")

        self.logger.info("end arc calibration recipe")

        naxis1 = reduced_rss[0].shape[1]
        detconf = rinput.obresult.configuration.get_property("detector.scan")
        _, gain1, gain2 = image_gains(reduced2d, detconf)
        saturated = saturated_pixels(reduced2d[0].data, gain1, gain2)
        if data_wlcalib is None:
            flag_solutions(initial_data_wlcalib, naxis1, refined=False)
            self.store_halo(reduced_rss[0].data, initial_data_wlcalib, rinput.master_apertures)
            self.store_peak_centroid(reduced_rss[0].data, saturated, rinput.master_apertures, initial_data_wlcalib)
            fwhm_image = self.line_width_image(
                reduced_rss[0].data, saturated, rinput.master_apertures, initial_data_wlcalib
            )
            return self.create_result(
                reduced_image=reduced2d,
                reduced_rss=reduced_rss,
                master_wlcalib=initial_data_wlcalib,
                fwhm_image=fwhm_image,
            )
        else:
            # copy metadata from initial_master_wlcalib to master_wlcalib
            data_wlcalib.tags = deepcopy(initial_data_wlcalib.tags)
            data_wlcalib.meta_info = deepcopy(initial_data_wlcalib.meta_info)
            flag_solutions(data_wlcalib, naxis1, refined=True)
            self.store_halo(reduced_rss[0].data, data_wlcalib, rinput.master_apertures)
            self.store_peak_centroid(reduced_rss[0].data, saturated, rinput.master_apertures, data_wlcalib)
            fwhm_image = self.line_width_image(reduced_rss[0].data, saturated, rinput.master_apertures, data_wlcalib)
            return self.create_result(
                reduced_image=reduced2d, reduced_rss=reduced_rss, master_wlcalib=data_wlcalib, fwhm_image=fwhm_image
            )

    def store_halo(self, rss_data, wlcalib, apertures=None):
        """Measure the halo of the bright lines and store it in `wlcalib`.

        The amplitude at the centre of the slit is measured in the trimmed mean
        of the 40 central fibers of the extracted RSS (a narrow band, because
        the lines are curved and the RSS is not resampled in wavelength); see
        :func:`megaradrp.processing.halo.measure_halo`. With the `apertures`
        (TraceMap or ModelMap), the profile along the slit is measured as well,
        with the rows of the fibers at the centre of the detector; see
        :func:`megaradrp.processing.halo.measure_halo_profile`.
        """
        from scipy.stats import trim_mean

        vph = wlcalib.tags.get("vph")
        if vph not in WINGS_VPH:
            self.logger.info("the halo of the bright lines is not measured for %s", vph)
            return
        centre = rss_data.shape[0] // 2
        spectrum = trim_mean(rss_data[max(0, centre - 20) : centre + 20], 0.1, axis=0)
        wavelengths = wavelengths_of_columns(wlcalib, rss_data.shape[1], flipped=False)
        if wavelengths is None:
            self.logger.warning("no valid wavelength solution, the halo of the bright lines is not measured")
            return
        amplitude, nlines = measure_halo(spectrum, wavelengths, wings=WINGS_VPH[vph])
        if amplitude is None:
            self.logger.info("no isolated bright lines, the halo of the bright lines is not measured")
            return
        wlcalib.halo = {"amplitude": round(float(amplitude), 5), "nlines": nlines}
        self.logger.info("halo of the bright lines: amplitude %.4f (%d lines)", amplitude, nlines)
        if apertures is None:
            return
        xc = 0.5 * (rss_data.shape[1] - 1)
        fiber_rows = {ap.fibid: float(ap.aper_center()(xc)) for ap in apertures.contents if ap.valid}
        rows, profile = measure_halo_profile(rss_data, wlcalib, fiber_rows, wings=WINGS_VPH[vph])
        if rows:
            wlcalib.halo["rows"] = [round(r, 1) for r in rows]
            wlcalib.halo["profile"] = [round(a, 5) for a in profile]
            self.logger.info(
                "halo of the bright lines along the slit: amplitude %.4f-%.4f in %d bands",
                min(profile),
                max(profile),
                len(rows),
            )

    def store_peak_centroid(self, rss, saturated, apertures, wlcalib):
        """Measure the offset between the centroid and the peak of the lines and store it in `wlcalib`

        The offset is measured in the isolated bright lines of `rss`
        (flipped, not resampled), rejecting those with pixels of the mask
        `saturated` (of the shape of the detector), and summarized per line
        and band of fibers in the field `peak_centroid`; see
        :mod:`megaradrp.processing.peakcentroid`. It is the shift of a
        line much broader than the line spread function relative to the
        wavelength calibration, which refers to the peak of the lines.
        """
        nfibers = wlcalib.total_fibers or apertures.total_fibers
        lines = measure_peak_centroid(rss, wlcalib, apertures=apertures, saturated=saturated)
        table = peak_centroid_table(lines, nfibers)
        if table is None:
            self.logger.info("no isolated lines to measure the offset between their centroid and their peak")
            return
        wlcalib.peak_centroid = table
        blue, red = peak_centroid_ends(table)
        self.logger.info(
            "offset between the centroid and the peak of %d isolated lines at %d wavelengths: "
            "%+.1f km/s at %.1f, %+.1f km/s at %.1f (shift of broad lines)",
            table["nlines"],
            len(table["wavelengths"]),
            blue,
            table["wavelengths"][0],
            red,
            table["wavelengths"][-1],
        )

    def line_width_image(self, rss, saturated, apertures, wlcalib):
        """Image of the FWHM of the lines over the detector (the result `fwhm_image`)

        The FWHM of the bright isolated lines is measured in `rss` (flipped,
        not resampled), rejecting those with pixels of the mask `saturated`;
        a smooth model is fitted and evaluated in the pixels of the detector,
        with the shape of `saturated`. See :mod:`megaradrp.processing.linewidth`.
        """
        lines = measure_line_widths(rss, apertures, wlcalib, saturated=saturated)
        model = fit_width_model(lines, rss.shape[1], wlcalib.total_fibers or apertures.total_fibers)
        if model is None:
            self.logger.warning("no isolated unsaturated lines to measure their FWHM, fwhm_image is NaN")
        else:
            self.logger.info(
                "FWHM of %d isolated unsaturated lines: median %.3f px, model of degree %s with rms %.3f px",
                len(lines),
                numpy.median(lines["fwhm"][model["used"]]),
                model["degree"],
                model["rms"],
            )
        hdulist = width_hdulist(width_image(model, apertures, saturated.shape), lines, model)
        self.store_line_width(lines, wlcalib, hdulist[0].header)
        return hdulist

    def store_line_width(self, lines, wlcalib, header):
        """Compare the width of the lines with the reference, store the index in `wlcalib` and `header`

        The reference is that of the instrument mode, VPH and lamp of the
        tags of `wlcalib`, see
        :func:`megaradrp.processing.linewidth.width_index`. Lines wider than
        the reference suggest a defocused spectrograph. Only warnings are
        given, the QC of the calibration does not change.
        """
        tags = wlcalib.tags
        name = f"{tags.get('insmode')} {tags.get('vph')} {tags.get('speclamp')}"
        reference = width_reference(tags.get("insmode"), tags.get("vph"), tags.get("speclamp"))
        if reference is None:
            self.logger.info("no reference of the width of the lines for %s", name)
            return
        index = width_index(lines, reference)
        if index["total"] is None:
            self.logger.info("too few lines (%d) to compare their width with the reference", index["nlines"])
            return
        wlcalib.line_width = {"reference": name, **index}
        width_index_header(header, index, name)
        self.logger.info(
            "width of the lines relative to the reference %s: %.3f, centre %s, corners %s",
            name,
            index["total"],
            index["centre"],
            index["corners"],
        )
        wide = [f"{zone} {index[zone]:.3f}" for zone in WIDTH_ZONES if (index[zone] or 0.0) > WIDTH_HIGH]
        if wide:
            self.logger.warning(
                "the lines are wider than the reference %s (%s, limit %.2f), check the focus of the spectrograph",
                name,
                ", ".join(wide),
                WIDTH_HIGH,
            )
        if index["total"] < WIDTH_LOW:
            self.logger.warning(
                "the lines are narrower than the reference %s (%.3f, limit %.2f), the reference may not apply",
                name,
                index["total"],
                WIDTH_LOW,
            )

    def calc_fwhm_of_line(self, row, peak_int, lwidth=20):
        """Peak and FWHM of the line in the pixel `peak_int` of the spectrum `row`

        The FWHM is measured in a window of `lwidth` pixels at each side of
        the line, cut at the borders of the spectrum.
        """
        import numina.array.fwhm as fmod

        start = max(peak_int - lwidth, 0)
        qslit = row[start : peak_int + lwidth]
        return fmod.compute_fwhm_1d_simple(qslit, peak_int - start)

    def calibrate_wl(
        self,
        rss,
        lines_catalog,
        poldeg,
        tracemap,
        nlines,
        debugplot=0,
        store_pdf_with_refined_fits=0,
    ):
        """Wavelength calibration of the fibers of the RSS of an arc

        Returns the initial calibration and the refined calibration (None
        if the catalog has no lines with flag 0).
        """
        if len(poldeg) == 1:
            poldeg_initial = poldeg[0]
            poldeg_refined = poldeg[0]
        elif len(poldeg) == 2:
            poldeg_initial = poldeg[0]
            poldeg_refined = poldeg[1]
        else:
            raise ValueError("Unexpected list length for polynomial_degree")

        if poldeg_initial > poldeg_refined:
            raise ValueError(
                "Unexpected poldeg_initial (" + str(poldeg_initial) + ") > poldeg_refined (" + str(poldeg_refined) + ")"
            )

        wv_master_all = lines_catalog[:, 0]
        if lines_catalog.shape[1] == 2:  # assume old format
            wv_master = numpy.copy(wv_master_all)
            refine_wv_calibration = False
            if abs(debugplot) >= 10:
                print("wv_master:\n", wv_master)
        elif lines_catalog.shape[1] == 3:  # assume new format
            wv_flag = lines_catalog[:, 1]
            wv_master = wv_master_all[numpy.where(wv_flag == 1)]
            if numpy.any(wv_flag == 0):
                refine_wv_calibration = True
            else:
                refine_wv_calibration = False
            if abs(debugplot) >= 10:
                print("wv_master:\n", wv_master)
        else:
            raise ValueError("lines_catalog file does not have the expected " "number of columns")

        # minimum and maximum wavelength
        wv_range_catalog = wv_master_all[-1] - wv_master_all[0]
        delta_wv = 0.20 * wv_range_catalog
        wv_ini_search = int(wv_master_all[0] - delta_wv)
        wv_end_search = int(wv_master_all[-1] + delta_wv)
        self.logger.info("wv_ini_search %s", wv_ini_search)
        self.logger.info("wv_end_search %s", wv_end_search)

        ntriplets_master, ratios_master_sorted, triplets_master_sorted_list = gen_triplets_master(wv_master)

        error_contador = 0
        missing_fib = 0
        crpix1 = 1.0
        naxis1 = rss.shape[1]

        plot_tracenumber = []
        plot_npeaksfound = []
        plot_crval1 = []
        plot_cdelt1 = []
        plot_coeff = []

        initial_data_wlcalib = WavelengthCalibration(instrument="MEGARA")
        initial_data_wlcalib.total_fibers = tracemap.total_fibers
        fwhm_errors = 0
        self.logger.info("first pass: calibrating the fibers with the %s brightest lines", nlines)
        for trace in tracemap.contents:
            fibid = trace.fibid
            idx = trace.fibid - 1

            if trace.valid:
                row = rss[idx]

                try:
                    # find_fxpeaks raises ValueError if there are no peaks
                    fxpeaks, sxpeaks = find_fxpeaks(
                        sp=row,
                        times_sigma_threshold=0.0,
                        minimum_threshold=0,
                        nwinwidth_initial=7,
                        nwinwidth_refined=5,
                        npix_avoid_border=6,
                        nbrightlines=nlines,
                        sigma_gaussian_filtering=0,
                        minimum_gaussian_filtering=0,
                    )

                    # use channels (pixels from 1 to naxis1)
                    xchannel = fxpeaks + 1.0

                    list_of_wvfeatures = arccalibration_direct(
                        wv_master=wv_master,
                        ntriplets_master=ntriplets_master,
                        ratios_master_sorted=ratios_master_sorted,
                        triplets_master_sorted_list=triplets_master_sorted_list,
                        xpos_arc=xchannel,
                        naxis1_arc=naxis1,
                        crpix1=crpix1,
                        wv_ini_search=wv_ini_search,
                        wv_end_search=wv_end_search,
                        error_xpos_arc=3.0,  # initially: 2.0
                        times_sigma_r=3.0,
                        frac_triplets_for_sum=0.50,
                        times_sigma_theil_sen=10.0,
                        poly_degree_wfit=poldeg_initial,
                        times_sigma_polfilt=10.0,
                        times_sigma_cook=10.0,
                        times_sigma_inclusion=10.0,
                        debugplot=debugplot,
                    )

                    solution_wv = fit_list_of_wvfeatures(
                        list_of_wvfeatures,
                        naxis1_arc=naxis1,
                        crpix1=crpix1,
                        poly_degree_wfit=poldeg_initial,
                        weighted=False,
                        debugplot=0,
                        plot_title=None,
                    )

                    self.logger.debug(
                        "fibid %d: %d peaks, linear crval1 %f, cdelt1 %f, coefficients %s",
                        fibid,
                        len(fxpeaks),
                        solution_wv.cr_linear.crval,
                        solution_wv.cr_linear.cdelt,
                        solution_wv.coeff,
                    )

                    # store results for plotting
                    plot_tracenumber.append(fibid)
                    plot_npeaksfound.append(len(fxpeaks))
                    plot_crval1.append(solution_wv.cr_linear.crval)
                    plot_cdelt1.append(solution_wv.cr_linear.cdelt)
                    plot_coeff.append(solution_wv.coeff)

                    trace_pol = trace.polynomial
                    for feature in solution_wv.features:
                        # xpos is the channel of the line, 1-based, in the
                        # RSS, that is flipped: the column of the detector,
                        # 0-based, is naxis1 - xpos. Y in the detector, with
                        # the trace
                        feature.ypos = trace_pol(naxis1 - feature.xpos)
                        # Peak and FWHM in the pixel of the RSS nearest to the line
                        peak_int = int(round(feature.xpos - 1))
                        try:
                            peak, fwhm = self.calc_fwhm_of_line(row, peak_int, lwidth=20)
                        except Exception as error:
                            self.logger.debug(
                                "FWHM of the line at %s in fibid %d not measured: %s", feature.xpos, fibid, error
                            )
                            fwhm_errors += 1
                            peak = row[min(max(peak_int, 0), naxis1 - 1)]
                            fwhm = 0.0
                        # I would call this peak instead...
                        feature.peak = peak
                        feature.fwhm = fwhm

                    new = FiberSolutionArcCalibration(fibid, solution_wv)
                    initial_data_wlcalib.contents.append(new)

                except (ValueError, TypeError, IndexError) as error:
                    self.logger.warning("no solution for fibid %d in the first pass: %s", fibid, error)
                    initial_data_wlcalib.error_fitting.append(fibid)
                    error_contador += 1

            else:
                self.logger.debug("skipping fibid %d, not extracted", fibid)
                missing_fib += 1
                initial_data_wlcalib.missing_fibers.append(fibid)

        missing_fib += add_untraced_fibers(tracemap, initial_data_wlcalib)
        if fwhm_errors:
            self.logger.warning("FWHM not measured in %d lines, set to 0", fwhm_errors)
        self.logger.info("Errors in fitting: %s", error_contador)
        self.logger.info("Missing fibers: %s", missing_fib)

        # model of the coefficients vs fiber for the refinement; the fibers
        # rejected start the refinement from the coefficients of the model
        interpolated = []
        if refine_wv_calibration:
            self.logger.info("Improving wavelength calibration...")
            list_poly_vs_fiber, interpolated = self.model_coeff_vs_fiber(
                initial_data_wlcalib, poldeg_initial, times_sigma_reject=5, return_rejected=True
            )
            self.logger.info("fibers with coefficients interpolated from the model: %s", interpolated)

        # save PDF file with plots in working directory
        if self.intermediate_results:
            from matplotlib.backends.backend_pdf import PdfPages

            pdf = PdfPages("wavecal_iter1.pdf")
            for dumplot in zip(
                [plot_npeaksfound, plot_crval1, plot_cdelt1],
                ["number of peaks found", "linear CRVAL1 " + r"($\AA$)", "linear_CDELT1 " + r"($\AA$/pixel)"],
            ):
                pdf.savefig(plot_vs_fiber(plot_tracenumber, dumplot[0], dumplot[1], interpolated, LABEL_REJECTED))
            for ideg in range(poldeg_initial + 1):
                dumplot = [coef[ideg] for coef in plot_coeff]
                pdf.savefig(plot_vs_fiber(plot_tracenumber, dumplot, f"coef[{ideg}]", interpolated, LABEL_REJECTED))
            pdf.close()

        if refine_wv_calibration:
            # recompute data_wlcalib from scratch
            missing_fib = 0
            error_contador = 0
            data_wlcalib = WavelengthCalibration(instrument="MEGARA")
            data_wlcalib.total_fibers = tracemap.total_fibers
            plot_tracenumber = []
            plot_npointseff = []
            plot_residualstd = []
            plot_crval1 = []
            plot_cdelt1 = []
            plot_coeff = []

            # output PDF with refined fits
            if store_pdf_with_refined_fits == 1:
                if self.intermediate_results:
                    if not os.path.exists("refined_wavecal"):
                        try:
                            os.makedirs("refined_wavecal")
                        except OSError as exc:  # Guard against race condition
                            if exc.errno != errno.EEXIST:
                                raise
            # refine wavelength calibration polynomial for each valid fiber
            self.logger.info("second pass: refining the fibers")
            for trace in tracemap.contents:
                fibid = trace.fibid
                idx = trace.fibid - 1
                if trace.valid:
                    # select spectrum for current fiber
                    row = rss[idx]
                    naxis1 = row.shape[0]
                    # estimate polynomial coefficients for current fiber
                    coeff = numpy.zeros(poldeg_initial + 1)
                    for k in range(poldeg_initial + 1):
                        dumpol = list_poly_vs_fiber[k]
                        coeff[k] = dumpol(fibid)
                    wlpol = numpy.polynomial.Polynomial(coeff)
                    # refine polynomial fit using the full set of arc lines
                    # in master list (and save output PDF file when requested)
                    if store_pdf_with_refined_fits == 1:
                        if self.intermediate_results:
                            from matplotlib.backends.backend_pdf import PdfPages

                            plottitle = f"fiber #{fibid:03d}"
                            pdf = PdfPages(f"refined_wavecal/{fibid:03d}.pdf")
                        else:
                            plottitle = None
                            pdf = None
                    else:
                        plottitle = None
                        pdf = None
                    poly_refined, yres_summary = refine_arccalibration(
                        sp=row,
                        poly_initial=wlpol,
                        wv_master=wv_master_all,
                        poldeg=poldeg_refined,
                        plottitle=plottitle,
                        ylogscale=True,
                        pdf=pdf,
                    )
                    if pdf is not None:
                        pdf.close()
                    # a polynomial fitted with more lines than coefficients,
                    # otherwise the residuals do not measure the fit
                    if (
                        poly_refined != numpy.polynomial.Polynomial([0.0])
                        and yres_summary["npoints"] > poldeg_refined + 1
                    ):
                        npoints_eff = yres_summary["npoints"]
                        residual_std = yres_summary["robust_std"]
                        # compute approximate linear values
                        crmin1_linear = poly_refined(1)
                        crmax1_linear = poly_refined(naxis1)
                        cdelt1_linear = (crmax1_linear - crmin1_linear) / (naxis1 - 1)
                        self.logger.debug(
                            "fibid %d: linear crval1 %f, cdelt1 %f, coefficients %s, npoints_eff %d, residual_std %f",
                            fibid,
                            crmin1_linear,
                            cdelt1_linear,
                            poly_refined.coef,
                            npoints_eff,
                            residual_std,
                        )
                        cr_linear = CrLinear(
                            crpix=1.0,
                            crval=crmin1_linear,
                            crmin=crmin1_linear,
                            crmax=crmax1_linear,
                            cdelt=cdelt1_linear,
                        )
                        solution_wv = SolutionArcCalibration(
                            features=[],  # empty list!
                            coeff=poly_refined.coef,
                            residual_std=residual_std,
                            cr_linear=cr_linear,
                        )
                        solution_wv.npoints_eff = npoints_eff  # add also this
                        new = FiberSolutionArcCalibration(fibid, solution_wv)
                        if fibid in interpolated:
                            new.add_flag(INTERPOLATED_FLAG)
                        data_wlcalib.contents.append(new)
                        # store results for plotting
                        plot_tracenumber.append(fibid)
                        plot_npointseff.append(npoints_eff)
                        plot_residualstd.append(residual_std)
                        plot_crval1.append(crmin1_linear)
                        plot_cdelt1.append(cdelt1_linear)
                        plot_coeff.append(poly_refined.coef)
                    else:
                        self.logger.warning("no refined solution for fibid %d", fibid)
                        data_wlcalib.error_fitting.append(fibid)
                        error_contador += 1
                else:
                    self.logger.debug("skipping fibid %d, not extracted", fibid)
                    missing_fib += 1
                    data_wlcalib.missing_fibers.append(fibid)

            missing_fib += add_untraced_fibers(tracemap, data_wlcalib)
            self.logger.info("Errors in fitting: %s", error_contador)
            self.logger.info("Missing fibers: %s", missing_fib)

            # save PDF file with plots in working directory
            if self.intermediate_results:
                from matplotlib.backends.backend_pdf import PdfPages

                pdf = PdfPages("wavecal_iter2.pdf")
                for dumplot in zip(
                    [plot_npointseff, plot_residualstd, plot_crval1, plot_cdelt1],
                    [
                        "effective number of lines found",
                        "residual std " + r"($\AA$)",
                        "linear CRVAL1 " + r"($\AA$)",
                        "linear_CDELT1 " + r"($\AA$/pixel)",
                    ],
                ):
                    pdf.savefig(
                        plot_vs_fiber(plot_tracenumber, dumplot[0], dumplot[1], interpolated, LABEL_INTERPOLATED)
                    )
                for ideg in range(poldeg_refined + 1):
                    dumplot = [coef[ideg] for coef in plot_coeff]
                    pdf.savefig(
                        plot_vs_fiber(plot_tracenumber, dumplot, f"coef[{ideg}]", interpolated, LABEL_INTERPOLATED)
                    )
                pdf.close()
        else:
            data_wlcalib = None

        self.logger.info("End arc calibration")

        return initial_data_wlcalib, data_wlcalib

    def model_coeff_vs_fiber(self, data_wlcalib, poldeg, times_sigma_reject=5, return_rejected=False):
        """Model polynomial coefficients vs. fiber number.

        For each polynomial coefficient, a smooth polynomial dependence
        with fiber number is also computed, rejecting information from
        fibers which coefficients depart from that smooth variation.

        With `return_rejected`, it also returns the list of the fibers
        rejected.
        """

        if self.intermediate_results:
            from matplotlib.backends.backend_pdf import PdfPages
            from matplotlib.figure import Figure

            pdf = PdfPages("wavecal_refine_iter1.pdf")
            local_debugplot = 11
        else:
            pdf = None
            local_debugplot = 0

        list_fibid = []
        list_coeffs = []
        for item in data_wlcalib.contents:
            list_fibid.append(item.fibid)
            if len(item.solution.coeff) != poldeg + 1:
                raise ValueError("Unexpected number of polynomial " "coefficients")
            list_coeffs.append(item.solution.coeff)

        # determine bad fits from each independent polynomial coefficient
        # (bad fits correspond to unexpected coefficient values for any of
        # the coefficients; i.e., the number of bad fits increases as we
        # examine different coefficients)
        poldeg_coeff_vs_fiber = 5
        reject_all = None  # avoid PyCharm warning
        fibid = numpy.array(list_fibid)
        for i in range(poldeg + 1):
            coeff = numpy.array([coeff[i] for coeff in list_coeffs])
            poly, yres, reject = polfit_residuals_with_sigma_rejection(
                x=fibid,
                y=coeff,
                deg=poldeg_coeff_vs_fiber,
                times_sigma_reject=times_sigma_reject,
            )
            if pdf is not None:
                fig = Figure()
                polfit_residuals(
                    x=fibid,
                    y=coeff,
                    deg=poldeg_coeff_vs_fiber,
                    reject=reject,
                    xlabel="fibid",
                    ylabel="coeff a_" + str(i),
                    title="Identifying bad fits",
                    show=False,
                    debugplot=local_debugplot,
                    fig=fig,
                )
                pdf.savefig(fig)

            if i == 0:
                # initialize bad fits
                reject_all = numpy.copy(reject)
            else:
                # add new bad fits
                reject_all = numpy.logical_or(reject_all, reject)
            dumlabel = "coeff a_" + str(i) + ": nreject=" + str(sum(reject_all))
            self.logger.info(dumlabel)
            self.logger.info(fibid[reject_all])

        # determine new fits excluding all fibers with bad fits
        list_poly_vs_fiber = []
        for i in range(poldeg + 1):
            coeff = numpy.array([coeff[i] for coeff in list_coeffs])
            fig = None if pdf is None else Figure()
            poly, yres = polfit_residuals(
                x=fibid,
                y=coeff,
                deg=poldeg_coeff_vs_fiber,
                reject=reject_all,
                xlabel="fibid",
                ylabel="coeff a_" + str(i),
                title="Computing filtered fits",
                show=False,
                debugplot=local_debugplot,
                fig=fig,
            )
            if pdf is not None:
                pdf.savefig(fig)
            list_poly_vs_fiber.append(poly)

        self.logger.info("list_poly_vs_fiber:")
        for i in range(poldeg + 1):
            self.logger.info(list_poly_vs_fiber[i])

        if pdf is not None:
            pdf.close()

        if return_rejected:
            return list_poly_vs_fiber, [int(f) for f in fibid[reject_all]]
        return list_poly_vs_fiber
