#
# Copyright 2011-2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Fiber tracing Recipe."""

import copy
import logging

import numpy
import numpy.polynomial.polynomial as nppol
from numina.array import combine
from numina.array.peaks.peakdet import refine_peaks
from numina.array.trace.traces import trace as trace_func, tracing_limits
from numina.array.wavecalib.crosscorrelation import cosinebell
from numina.array.wavecalib.crosscorrelation import convolve_comb_lines
from numina.core import Result, Parameter
from numina.exceptions import RecipeError
import numina.types.qc as qc
from numina.processing.combine import basic_processing_with_combination
from scipy.ndimage import maximum_filter1d, minimum_filter, minimum_filter1d
import scipy.signal
from skimage.feature import peak_local_max
from skimage.filters import threshold_otsu

from megaradrp.processing.aperture import ApertureExtractor
from megaradrp.products import TraceMap
from megaradrp.products.tracemap import GeometricTrace
from megaradrp.ntypes import ProcessedImage, ProcessedRSS
from megaradrp.core.recipe import MegaraBaseRecipe
import megaradrp.requirements as reqs
import megaradrp.products
import megaradrp.processing.fibermatch as fibermatch
from megaradrp.processing.traceshape import complete_traces
from megaradrp.instrument import vph_thr
from megaradrp.instrument.focalplane import FocalPlaneConf


class TraceMapRecipe(MegaraBaseRecipe):
    """Provides tracing information from continuum flat images.

    This recipe process a set of continuum flat images obtained in
    *Trace Map* mode and returns the tracing information required
    to perform fiber extraction in other recipes. The recipe also
    returns the result of processing the input images upto dark correction.

    See Also
    --------
    megaradrp.products.tracemap.TraceMap: description of TraceMap product
    megaradrp.recipes.calibration.modelmap.ModelMapRecipe: description of ModelMap recipe
    numina.array.trace.traces: tracing algorithm
    megaradrp.instrument.configs: instrument configuration

    Notes
    -----
    Images provided in `obresult` are trimmed and corrected from overscan,
    bad pixel mask (if `master_bpm` is not None), bias and dark current
    (if `master_dark` is not None).
    Images thus corrected are the stacked using the median.

    The result of the combination is saved as an intermediate result, named
    'reduced_image.fits'. This combined image is also returned in the field
    `reduced_image` of the recipe result and will be used for
    tracing the position of the fibers.

    The fibers are grouped in packs of different numbers of fibers. To match
    the traces in the image with the corresponding fibers is neccessary
    to know how fibers are packed and where the different groups of fibers
    appear in the detector. This information is provided by the fields
    'pseudoslit.boxes' and 'pseudoslit.boxes_positions' of the instrument
    configuration.

    Using the column reference provided by 'pseudoslit.boxes_positions', peaks
    are detected (using an average of 7 columns) and matched to the layout
    of fibers provided by 'pseudoslit.boxes_positions'. Fibers without a matching peak
    are counted and their ids stored in the final `master_traces` object.

    Once the peaks in the reference column are found, each one is traced
    until the border of the image is reached. The trace may be lost before
    reaching the border. In all cases, the beginning and the end of the trace
    are stored.

    The Y position of the trace is fitted to a polynomial
    of degree `polynomial_degree`. The coefficients of the polynomial are
    stored in the final `master_traces` object.

    """

    method = Parameter("median", description="Combination method", choices=["mean", "median", "mediancr", "sigmaclip"])
    method_kwargs = Parameter(dict(), description="Arguments for combination method", optional=True)

    master_bias = reqs.MasterBiasRequirement()
    master_dark = reqs.MasterDarkRequirement()
    master_bpm = reqs.MasterBPMRequirement()
    polynomial_degree = Parameter(5, "Polynomial degree of trace fitting")
    xmin_fit = Parameter(1, "Minimum column to fit traces (from 1 to NAXIS1)")
    xmax_fit = Parameter(4096, "Maximum column to fit traces (from 1 to NAXIS1)")
    extrapolate_traces = Parameter(False, "Extrapolate traces to the borders of the image")
    complete_traces = Parameter(
        True, "Correct and complete the traces with the shape of the traces of the neighbouring fibers"
    )
    relative_threshold = Parameter(0.3, "Threshold for peak detection")
    reference_column = Parameter(2000, "Column used to search for peaks")
    auto_reference_column = Parameter(
        True, "Search for peaks in the column where the weakest pseudoslit box has the most contrast"
    )
    reference_column_hw = Parameter(5, "Half-width (w = 2 * hw + 1) of the region used to search for peaks ")
    debug_plot = Parameter(0, "Save intermediate tracing plots")

    reduced_image = Result(ProcessedImage)
    reduced_rss = Result(ProcessedRSS)
    master_traces = Result(TraceMap)

    def run_qc(self, recipe_input, recipe_result):
        """Run quality control checks"""
        self.logger.info("start trace recipe QC")

        self.check_qc_tracemap(recipe_result.master_traces)

        recipe_result.qc = recipe_result.master_traces.quality_control
        self.logger.info("Result QC is %s", recipe_result.qc)
        self.logger.info("end trace recipe QC")
        return recipe_result

    def check_qc_tracemap(self, tracemap):
        """Global quality of the traces, from the fibers not found and the flags of the traces

        GOOD if every expected fiber is traced and valid, PARTIAL if some are not,
        BAD if more than 5 % of the fibers are not.
        """
        if tracemap.tags["insmode"] == "LCB":
            nfibers = 623
            ignored_ids = [623]
        else:
            nfibers = 644
            ignored_ids = [635]

        lost = sorted(set(tracemap.error_fitting) - set(ignored_ids))
        invalid = sorted(
            t.fibid for t in tracemap.contents if t.fitparms and not t.valid and t.fibid not in ignored_ids
        )
        counts = {}
        for trace in tracemap.contents:
            for flag in trace.flags:
                counts.setdefault(flag, []).append(trace.fibid)

        if lost:
            self.logger.warning("fibers not found: %s", lost)
        if invalid:
            self.logger.warning("invalid traces: %s", invalid)
        for flag, fibids in sorted(counts.items()):
            self.logger.info("traces with flag %r: %d %s", flag, len(fibids), fibids)

        nbad = len(lost) + len(invalid)
        if nbad > 0.05 * nfibers:
            tracemap.quality_control = qc.QC.BAD
        elif nbad > 0:
            tracemap.quality_control = qc.QC.PARTIAL
        else:
            tracemap.quality_control = qc.QC.GOOD

    # @numina.core.validator.validate
    def run(self, rinput):
        """Execute the recipe.

        Parameters
        ----------
        rinput : TraceMapRecipe.RecipeInput

        Returns
        -------
        TraceMapRecipe.RecipeResult

        Raises
        ------
        ValidationError
              if the recipe input is invalid

        """
        self.logger.info("start trace spectra recipe")

        obresult = rinput.obresult

        obresult_meta = obresult.metadata_with(self.datamodel)

        debug_plot = rinput.debug_plot if self.intermediate_results else 0

        self.logger.info("start basic reduction")
        flow = self.init_filters(rinput, obresult.configuration)
        fmethod = getattr(combine, rinput.method)
        reduced = basic_processing_with_combination(rinput, flow, method=fmethod, method_kwargs=rinput.method_kwargs)
        self.logger.info("end basic reduction")

        self.save_intermediate_img(reduced, "reduced_image.fits")

        insconf = obresult.configuration

        cstart = rinput.reference_column
        boxes = insconf.get_property("pseudoslit.boxes")

        values = insconf.get_property("pseudoslit.boxes_positions")
        cstart0 = values["ref_column"]
        box_borders0 = values["positions"]

        self.logger.info("START refining boxes")
        self.logger.debug(f"initial boxes measured in column {cstart0}")
        self.logger.debug("original boxes: %s", box_borders0)
        try:
            levels = check_box_illumination(reduced[0].data, box_borders0, cstart, names=[box["name"] for box in boxes])
        except RecipeError as error:
            cover = reduced[0].header.get("COVER")
            if cover in ("LEFT_OPEN", "RIGHT_OPEN"):
                raise RecipeError(f"{error}; COVER is {cover}, half of the cover is closed") from None
            raise
        self.logger.debug("signal of the boxes in column %d: %s", cstart, numpy.round(levels).tolist())

        box_borders, _ = refine_boxes_from_image(
            reduced, box_borders0, cstart, intermediate_results=self.intermediate_results
        )
        if rinput.auto_reference_column:
            hw = rinput.reference_column_hw
            ncols = reduced[0].shape[1]
            candidates = range(400, ncols - 400 + 1, 100)
            cstart, scores = select_reference_column(reduced[0].data, box_borders, candidates, hw=hw)
            self.logger.info("reference column with the most contrast is %d", cstart)
            self.logger.debug(
                "contrast of the weakest box in columns %s: %s", list(candidates), numpy.round(scores, 2).tolist()
            )
            box_borders, _ = refine_boxes_from_image(
                reduced, box_borders0, cstart, intermediate_results=self.intermediate_results
            )
        self.logger.debug(f"refined boxes computed in column {cstart}")
        self.logger.debug("refined boxes: %s", numpy.asarray(box_borders).tolist())

        self.logger.info("END refining boxes")

        current_vph = reduced[0].header["vph"]
        current_insmode = reduced[0].header["insmode"]

        if current_insmode in vph_thr and current_vph in vph_thr[current_insmode]:
            threshold = vph_thr[current_insmode][current_vph]
            self.logger.info("rel threshold for %s is %4.2f", current_vph, threshold)
        else:
            threshold = rinput.relative_threshold
            self.logger.info("rel threshold not defined for %s, using %4.2f", current_vph, threshold)

        final = megaradrp.products.TraceMap(instrument=obresult.instrument)
        fp_conf = FocalPlaneConf.from_img(reduced)
        # As of 2019-10-15, headers do not contain information
        # about inactive fibers, i.e. all have active=True
        # inactive_fibers = fp_conf.inactive_fibers()
        # We do it manually
        if fp_conf.name == "LCB":
            inactive_fibers = [623]
        else:
            inactive_fibers = [635]

        final.total_fibers = fp_conf.nfibers
        final.tags = self.extract_tags_from_ref(reduced, final.tag_names(), base=obresult.labels)
        final.boxes_positions = box_borders
        final.ref_column = cstart

        # Searching for peaks
        # step of
        step = 2
        # number of the columns to add
        hs = rinput.reference_column_hw
        # Expected range of computed traces
        xx_start, xx_end = tracing_limits(reduced[0].shape[1], cstart, step, hs)
        final.expected_range = [xx_start, xx_end]

        final.update_metadata(self)
        final.update_metadata_origin(obresult_meta)
        # Temperature in Celsius with 2 decimals
        final.tags["temp"] = round(obresult_meta["info"][0]["temp"] - 273.15, 2)

        self.logger.info("START search traces")
        contents, error_fitting, missing_fibers = self.search_traces(
            reduced,
            boxes,
            box_borders,
            inactive_fibers=inactive_fibers,
            cstart=cstart,
            step=step,
            hs=hs,
            threshold=threshold,
            poldeg=rinput.polynomial_degree,
            xmin_fit=rinput.xmin_fit,
            xmax_fit=rinput.xmax_fit,
            extrapolate_traces=rinput.extrapolate_traces,
            complete=rinput.complete_traces,
            debug_plot=debug_plot,
        )
        self.logger.info("END search traces")

        final.contents = contents
        final.error_fitting = error_fitting
        final.missing_fibers = missing_fibers
        nvalid = sum(1 for trace in contents if trace.valid)
        if nvalid == 0:
            raise RecipeError(f"no valid traces were found, from {len(contents)} fibers")
        # Perform extraction with own traces
        calibrator_aper = ApertureExtractor(final, self.datamodel)
        reduced_copy = copy.deepcopy(reduced)
        reduced_rss = calibrator_aper(reduced_copy)

        if self.intermediate_results:
            with open("ds9.reg", "w") as ds9reg:
                final.to_ds9_reg(ds9reg, rawimage=False, numpix=100, fibid_at=2048)

            with open("ds9_raw.reg", "w") as ds9reg:
                final.to_ds9_reg(ds9reg, rawimage=True, numpix=100, fibid_at=2048)

        self.logger.info("end trace spectra recipe")
        return self.create_result(reduced_image=reduced, reduced_rss=reduced_rss, master_traces=final)

    def search_traces(
        self,
        reduced,
        boxes,
        box_borders,
        inactive_fibers=None,
        cstart=2000,
        threshold=0.3,
        poldeg=5,
        xmin_fit=1,
        xmax_fit=4096,
        extrapolate_traces=False,
        complete=True,
        step=2,
        hs=3,
        tol=1.5,
        debug_plot=0,
    ):

        from matplotlib.figure import Figure

        data = reduced[0].data
        if xmin_fit < 1 or xmax_fit > data.shape[1] or xmin_fit >= xmax_fit:
            raise ValueError(f"Invalid values for xmin_fit and xmax_fit: {xmin_fit}, {xmax_fit}")

        if inactive_fibers is None:
            inactive_fibers = []

        self.logger.info("search for traces")

        self.logger.info("estimate background in ref column %i", cstart)
        background = estimate_background(data, center=cstart, hs=hs, boxref=box_borders)
        self.logger.info("background level is %f", background)

        self.logger.info("find peaks in reference column %i", cstart)
        central_peaks = init_traces(
            data,
            center=cstart,
            hs=hs,
            boxes=boxes,
            box_borders=box_borders,
            tol=tol,
            threshold=threshold,
            debug_plot=debug_plot,
        )
        self.logger.info("finding peaks complete")

        # The byteswapping is required by the cython module
        if data.dtype.byteorder != "=":
            self.logger.debug("byteswapping image")
            image2 = data.byteswap().view(data.dtype.newbyteorder())
        else:
            image2 = data

        maxdis = 2.0

        contents = []
        error_fitting = []
        missing_fibers = []
        # traced points of each fiber, used to complete the traces
        points = {}
        self.logger.info("trace peaks from references")
        for dtrace in central_peaks:
            # FIXME, for traces, the background must be local
            # the background in the center is not always good
            local_trace_background = 300  # background

            self.logger.debug("trace fiber %d", dtrace.fibid)
            conf_ok = dtrace.fibid not in inactive_fibers
            peak_ok = dtrace.start is not None

            pfit = numpy.array([])
            start = cstart
            stop = cstart

            if peak_ok:
                if not conf_ok:
                    error_fitting.append(dtrace.fibid)
                    self.logger.warning("found fibid %d, expected to be missing", dtrace.fibid)
                else:
                    self.logger.debug(f"start tracing from col={cstart} with {step=}")
                    mm = trace_func(
                        image2,
                        x=cstart,
                        y=dtrace.start[1],
                        step=step,
                        hs=hs,
                        background=local_trace_background,
                        maxdis=maxdis,
                    )
                    xfit_all = mm[:, 0]
                    yfit_all = mm[:, 1]
                    zfit_all = mm[:, 2]
                    # the tracer of numina < 0.42 can return points with NaN position
                    iok = numpy.argwhere(
                        (xfit_all >= (xmin_fit - 1)) & (xfit_all <= (xmax_fit - 1)) & numpy.isfinite(yfit_all)
                    )
                    iok = iok.flatten()
                    xfit = xfit_all[iok]
                    yfit = yfit_all[iok]
                    zfit = zfit_all[iok]
                    if len(xfit) < poldeg + 1:
                        self.logger.warning(
                            "in fibid %d, only %d points to fit pol of degree %d", dtrace.fibid, len(xfit), poldeg
                        )
                        pfit = numpy.array([])
                    else:
                        self.logger.debug(f"fit polynomial with degree {poldeg=}")
                        pfit = nppol.polyfit(xfit, yfit, deg=poldeg)
                        points[dtrace.fibid] = (xfit, yfit)
                        self.logger.debug(f"polynomial is {pfit=}")

                    if debug_plot:
                        self.logger.debug("plotting x-y and x-z trace")
                        fig = Figure()
                        ax = fig.subplots()
                        ax.plot(xfit_all, yfit_all, ".", color="lightgray", label="all trace points")
                        ax.plot(xfit, yfit, "C1.", label="fitted trace points")
                        ax.plot(xfit, nppol.polyval(xfit, pfit), "C2-", label="fitted polynomial")
                        ax.set_xlabel("detector column (from 0 to NAXIS1-1)")
                        ax.set_ylabel("detector row (from 0 to NAXIS2-1)")
                        ax.set_xlim(0, data.shape[1] - 1)
                        ax.legend()
                        fig.savefig(f"trace-xy-{dtrace.fibid:03d}.png")
                        fig = Figure()
                        ax = fig.subplots()
                        ax.plot(xfit_all, zfit_all, ".", color="lightgray", label="all trace points")
                        ax.plot(xfit, zfit, ".", color="C1", label="fitted trace points")
                        ax.set_xlim(0, data.shape[1] - 1)
                        ax.set_xlabel("detector column (from 0 to NAXIS1-1)")
                        ax.set_ylabel("signal")
                        ax.legend()
                        fig.savefig(f"trace-xz-{dtrace.fibid:03d}.png")

                    if extrapolate_traces:
                        start = 6
                        stop = 4090
                    else:
                        start = xfit[0]
                        stop = xfit[-1]
                    self.logger.debug(f"trace limits start={start} stop={stop}")
            else:
                if conf_ok:
                    self.logger.warning("error tracing fibid %d", dtrace.fibid)
                    error_fitting.append(dtrace.fibid)
                else:
                    self.logger.debug("expected missing fibid %d", dtrace.fibid)
                    missing_fibers.append(dtrace.fibid)
            self.logger.debug("=====================================")

            this_trace = GeometricTrace(
                fibid=dtrace.fibid, boxid=dtrace.boxid, start=int(start), stop=int(stop), fitparms=pfit.tolist()
            )
            contents.append(this_trace)

        xx_start, xx_end = tracing_limits(data.shape[1], cstart, step, hs)
        xlimits = (max(xx_start, xmin_fit - 1), min(xx_end, xmax_fit - 1))
        completed = False
        if complete:
            changed = complete_traces(contents, points, xlimits, cstart, poldeg)
            # None: there is no model of the shape to complete them
            completed = changed is not None
            if changed:
                self.logger.info("traces completed with the shape of the neighbouring traces: %s", changed)

        peak_values = {dtrace.fibid: dtrace.start[2] for dtrace in central_peaks if dtrace.start is not None}
        flag_traces(contents, peak_values, xlimits, completed=completed)

        return contents, error_fitting, missing_fibers


def flag_traces(traces, peak_values, xlimits, completed=True, weak_ratio=0.3, nneigh=5, tol=20):
    """Add the quality flags to the traces

    - "weak": the peak in the reference column is below `weak_ratio` times the
      median of the peaks of the `nneigh` fibers at each side
    - "truncated": the trace starts or stops more than `tol` pixels inside `xlimits`
    - "not_completed": truncated, after trying to complete the traces (`completed`)
    - "crossing": in the range covered by both, the trace comes closer to the trace
      of the next fiber than half the usual distance between consecutive fibers;
      only valid traces are compared

    Parameters
    ----------
    traces : list of GeometricTrace
    peak_values : dict
        Value of the peak of each fiber in the reference column, fibid: value
    xlimits : tuple of int
        First and last columns of a complete trace
    completed : bool
        The traces have been completed with the shape of the neighbouring traces
    """
    ids = sorted(peak_values)
    values = numpy.array([peak_values[f] for f in ids])
    by_id = {t.fibid: t for t in traces}
    for k, fibid in enumerate(ids):
        lo, hi = max(0, k - nneigh), min(len(ids), k + nneigh + 1)
        neighbours = numpy.delete(values[lo:hi], k - lo)
        if fibid in by_id and neighbours.size and values[k] < weak_ratio * numpy.median(neighbours):
            by_id[fibid].add_flag("weak")

    xstart, xend = xlimits
    for trace in traces:
        if not trace.fitparms:
            continue
        if trace.start > xstart + tol or trace.stop < xend - tol:
            trace.add_flag("truncated")
            if completed:
                trace.add_flag("not_completed")

    valid = sorted(((t.fibid, t) for t in traces if t.valid), key=lambda item: item[0])
    pairs = []
    for (fa, ta), (fb, tb) in zip(valid[:-1], valid[1:]):
        if fb != fa + 1:
            continue
        x1, x2 = max(ta.start, tb.start), min(ta.stop, tb.stop)
        if x2 <= x1:
            continue
        xx = numpy.linspace(x1, x2, 100)
        pairs.append((ta, tb, tb.polynomial(xx) - ta.polynomial(xx)))
    if pairs:
        # the usual distance between consecutive fibers
        spacing = numpy.median([numpy.median(sep) for _, _, sep in pairs])
        for ta, tb, sep in pairs:
            if sep.min() < 0.5 * spacing:
                ta.add_flag("crossing")
                tb.add_flag("crossing")


def box_contrast(column, box_borders, margin=9, window=7):
    """Contrast of the fibers in each pseudoslit box of a column of the image

    The contrast is the median over the box of (max - min) / max in windows of
    `window` pixels, about the distance between fibers, leaving `margin`
    pixels at the borders of the box.
    """
    peaks = maximum_filter1d(column, window)
    valleys = minimum_filter1d(column, window)
    with numpy.errstate(invalid="ignore", divide="ignore"):
        depth = (peaks - valleys) / peaks
    result = []
    for b1, b2 in zip(box_borders[:-1], box_borders[1:]):
        region = depth[int(b1) + margin : int(b2) - margin]
        region = region[numpy.isfinite(region)]
        result.append(numpy.median(region) if region.size else 0.0)
    return numpy.array(result)


def select_reference_column(image, box_borders, candidates, hw=5):
    """The column where the pseudoslit box with the least contrast has the most

    The column cuts are averaged over 2 * hw + 1 columns. Returns the selected
    column and the contrast of the weakest box in each candidate column.
    """
    scores = []
    for col in candidates:
        column = image[:, col - hw : col + hw + 1].mean(axis=1)
        scores.append(float(numpy.min(box_contrast(column, box_borders))))
    best = list(candidates)[int(numpy.argmax(scores))]
    return best, scores


def estimate_background(image, center, hs, boxref):
    """Estimate background from values in boxes between fibers"""

    cut_region = slice(center - hs, center + hs)
    cut = image[boxref, cut_region]

    colcut = cut.mean(axis=1)

    return threshold_otsu(colcut)


class FiberTraceInfo:
    def __init__(self, fibid, boxid):
        self.boxid = boxid
        self.fibid = fibid
        self.start = None


def init_traces(image, center, hs, boxes, box_borders, tol=1.5, threshold=0.37, debug_plot=0):

    from matplotlib.figure import Figure

    _logger = logging.getLogger(__name__)

    cut_region = slice(center - hs, center + hs + 1)
    cut = image[:, cut_region]
    colcut = cut.mean(axis=1)
    # trace local background with a min filter
    mincol = minimum_filter(colcut, size=7)

    _logger.debug("initial pairing fibers in column %d", center)

    fiber_traces = []
    total_peaks = 0
    lastid = 0
    counted_space = 0
    expected_fibers = 0
    matched_fibers = 0
    boxes_with_missing_fibers = []

    ioffset = 0  # correction to be applied to each successive fiber block

    for boxid, box in enumerate(boxes):
        nfibers = box["nfibers"]
        mfibers = box.get("missing", [])
        nfibers_max = nfibers - len(mfibers)
        sfibers = box.get("skipcount", [])
        _logger.debug("pseudoslit box: %s, id: %d", box["name"], boxid)
        _logger.debug("nfibers: %d", nfibers)
        _logger.debug("missing ids in box: %s", mfibers)

        counted_space += nfibers
        expected_fibers += nfibers_max
        b1 = int(box_borders[boxid])
        b2 = int(box_borders[boxid + 1])
        _logger.debug("initial box borders: %s %s", b1, b2)
        _logger.debug("offset for borders: %s", ioffset)
        b1 += ioffset
        b2 += ioffset
        _logger.debug("updated box borders: %s %s", b1, b2)
        borders = [b1, b2]

        region = colcut[borders[0] : borders[1] + 1]
        # Region for background computation
        # Remove the space of 1.5 fibers
        bb1 = b1 + 9
        bb2 = b2 - 9
        # a conservative background
        lowt = numpy.min(mincol[bb1 : bb2 + 1])
        _logger.debug("conservative background in box is %f", lowt)

        startid = lastid + 1
        fiber_model = fibermatch.generate_box_model(nfibers, start=startid, missing_relids=mfibers, skip_fibids=sfibers)

        lastid = fiber_model[-1].fibid
        _logger.debug("fibids %s - %s", startid, lastid)

        # Find exactly the number of peaks expected
        _logger.debug("find %d peaks (max)", nfibers_max)
        ipeaks_int = peak_local_max(
            region, min_distance=3, threshold_abs=lowt, threshold_rel=threshold, num_peaks=nfibers_max
        )[:, 0]

        npeaks = len(ipeaks_int)
        total_peaks += npeaks

        if npeaks == 0:
            # no fiber found in this box, go to next box
            boxes_with_missing_fibers.append((box["name"], nfibers))
            _logger.debug("no peaks detected, go to next box")
            fiber_traces.extend(FiberTraceInfo(el.fibid, boxid) for el in fiber_model)
            continue

        # We always want the result sorted. The order changes in different versions
        # of scikit-image
        ipeaks_int.sort()
        ipeaks_float = refine_peaks(region, ipeaks_int, 3)[0]
        peaks_dist = numpy.diff(ipeaks_float)
        measured_scale = numpy.median(peaks_dist)
        _logger.debug("median distance between peaks is %s", measured_scale)

        peaks_y = numpy.ones((ipeaks_int.shape[0], 3))
        peaks_y[:, 0] = ipeaks_int + b1
        peaks_y[:, 1] = ipeaks_float + b1
        peaks_y[:, 2] = region[ipeaks_int]

        matched_peaks = fibermatch.count_peaks(peaks_y[:, 1], tol=tol, distance=measured_scale)
        pos_solutions = fibermatch.complete_solutions(fiber_model, matched_peaks, borders, scale=measured_scale)
        if not pos_solutions:
            # Do not recenter the next box from this one
            _logger.warning(
                "box %s: %d peaks and gaps in column %d do not match its %d fibers, its fibers are not identified",
                box["name"],
                len(matched_peaks),
                center,
                nfibers,
            )
            boxes_with_missing_fibers.append((box["name"], nfibers))
            fiber_traces.extend(FiberTraceInfo(el.fibid, boxid) for el in fiber_model)
            continue
        # Count FOUND_PEAK elements
        nmatched = sum([1 for el in matched_peaks if el.mode == fibermatch.PeakFound.FOUND_PEAK])
        matched_fibers += nmatched
        missing = nfibers - nmatched

        if missing != 0:
            boxes_with_missing_fibers.append((box["name"], missing))

        if nmatched == nfibers_max:
            # Recenter the next fiber block only from a box with all its fibers:
            # in a box with missing fibers at one end, the distances to the borders
            # are not symmetric
            border1 = peaks_y[0, 0] - b1  # distance from left border to first peak
            border2 = b2 - peaks_y[-1, 0]  # distance from last peak to right border
            delta_ioffset = int((border1 - border2) / 2)
            ioffset += delta_ioffset  # new offset to recenter next fiber block
        else:
            _logger.debug("box with missing fibers, offset for borders not updated")

        if debug_plot:
            fig = Figure()
            ax = fig.subplots()
            ax.plot(numpy.arange(len(region)) + b1, region)
            ax.plot(peaks_y[:, 1], region[ipeaks_int], "r.")

            for el in matched_peaks:
                if el.mode == fibermatch.PeakFound.FOUND_PEAK:
                    ax.axvline(el.pos, c="k", ls="--", lw=0.5)
                if el.mode == fibermatch.PeakFound.FOUND_VALLEY:
                    ax.axvline(el.pos, c="r", ls="-.", lw=0.5)

            ax.set_xlabel("pixel number - 1")
            ax.set_ylabel("number of counts")
            ax.set_title(f'pseudoslit box: {box["name"]}, id: {boxid}')
            fig.savefig(f'cut_col{center}_{boxid:02d}_{box["name"]}.png')

        for fibid, match in fibermatch.iter_best_solution(fiber_model, matched_peaks, pos_solutions):
            fti = FiberTraceInfo(fibid, boxid)
            if match is not None:
                fti.start = (center, peaks_y[match, 1], peaks_y[match, 2])
            fiber_traces.append(fti)

        _logger.debug("matched %s, missing: %s", nmatched, missing)
        _logger.debug("=============================================")

    _logger.debug("total expected fibers: %d", expected_fibers)
    _logger.debug("total found peaks: %d", total_peaks)
    _logger.debug("total matched peaks: %d", matched_fibers)
    for m1, n2 in boxes_with_missing_fibers:
        _logger.debug("missing %d fibers in box %s", n2, m1)

    return fiber_traces


def check_box_illumination(arr, borders, col, names=None, hwidth=3, margin=0.25, nsigma=10.0, frac=0.1, gap=40):
    """Check that every box of the pseudo-slit is illuminated in a column of the image

    The signal of a box is the median of the column profile in the box, leaving `margin` times
    its width at each side, minus the background. The background and its noise come from the
    rows farther than `gap` pixels from the pseudo-slit. A box is illuminated if its signal is
    above `nsigma` times the noise and above `frac` times the signal of the brightest boxes
    (75th percentile).

    Parameters
    ----------
    arr : numpy.ndarray
        The image
    borders : list of int
        The expected borders of the boxes, one more than boxes
    col : int
        The column
    names : list of str, optional
        The names of the boxes, for the messages

    Returns
    -------
    numpy.ndarray
        The signal of each box

    Raises
    ------
    numina.exceptions.RecipeError
        If there is no light, or some boxes are not illuminated
    """
    prof = numpy.median(arr[:, col - hwidth : col + hwidth + 1], axis=1).astype(float)
    nrows = prof.size
    first, last = int(borders[0]), int(borders[-1])
    outside = numpy.concatenate([prof[5 : max(5, first - gap)], prof[min(nrows - 5, last + gap) : nrows - 5]])
    if outside.size >= 20:
        background = numpy.median(outside)
        noise = 1.4826 * numpy.median(numpy.abs(outside - background))
    else:
        background = numpy.min(prof)
        noise = 0.0
    levels = []
    for b1, b2 in zip(borders[:-1], borders[1:]):
        width = b2 - b1
        lo = int(max(0, b1 + margin * width))
        hi = int(min(nrows, b2 - margin * width))
        levels.append(numpy.median(prof[lo:hi]) - background)
    levels = numpy.array(levels)
    if names is None:
        names = [str(idx) for idx in range(1, len(levels) + 1)]

    reference = numpy.percentile(levels, 75)
    if reference <= nsigma * noise or reference <= 0:
        msg = (
            f"there is no light from the pseudo-slit in column {col}: the brightest boxes have "
            f"{reference:.0f} counts over the background, with a noise of {noise:.1f} counts "
            "(are the lamps off?)"
        )
        raise RecipeError(msg)
    dark = [name for name, level in zip(names, levels) if level <= max(nsigma * noise, frac * reference)]
    if dark:
        msg = (
            f"{len(dark)} of the {len(levels)} boxes of the pseudo-slit have no light in column {col} "
            f"(boxes {', '.join(dark)}), the image is partially illuminated"
        )
        raise RecipeError(msg)
    return levels


def refine_boxes_from_image(reduced, expected, col, hwidth=3, nsearch=20, intermediate_results=False):
    """Refine the positions of the boxes using a filtered Fourier image

    The function computes the position of the pseudo-slit boxes in the array by comparing
    with a reference value

    """
    return refine_boxes_from_array(
        reduced[0].data, expected, col, hwidth=hwidth, nsearch=nsearch, intermediate_results=intermediate_results
    )


def refine_boxes_from_array(arr, expected, col, hwidth=3, nsearch=20, intermediate_results=False, ioffset_max=150):
    """Refine the positions of the boxes using a filtered Fourier image

    The function computes the position of the pseudo-slit boxes in the array by comparing
    with a reference value. The global offset is searched within `ioffset_max` pixels (the
    offsets of HR-R reach about 110 pixels), and then each border within `nsearch` pixels.

    """
    from matplotlib.figure import Figure

    # Cut freq in Fourier space
    cut_frec = 0.10
    # Cosine bell
    cos_cut = 0.10

    # Collapse around a column
    rr = arr[:, col - hwidth : col + hwidth + 1].mean(axis=1)

    # standardize and Y flip
    rr -= numpy.median(rr)
    rr /= rr.max()
    rr *= -1

    cb = cosinebell(len(rr), cos_cut)
    cbr = cb * rr

    xv = numpy.fft.fftfreq(len(cbr))
    yv = numpy.fft.fft(cbr)

    # Filter frequencies in Fourier space
    yv[abs(xv) > cut_frec] = 0

    res = numpy.fft.ifft(yv)
    smoothed = res.real

    # initial determination of global offset (integer number) by
    # cross-correlating an artificial spectrum (with lines placed at
    # the expected locations of the frontiers)
    expected_arr = numpy.array(expected)
    comb_lines_flux = numpy.ones_like(expected_arr)
    naxis1 = len(smoothed)

    xwave0, sp_comb_lines0 = convolve_comb_lines(
        lines_wave=expected_arr, lines_flux=comb_lines_flux, sigma=3, crpix1=0, crval1=0, cdelt1=1, naxis1=naxis1
    )
    ycorr0 = scipy.signal.correlate(smoothed, sp_comb_lines0, mode="same")
    lags = scipy.signal.correlation_lags(len(sp_comb_lines0), naxis1, mode="same")

    # initial offset, within the maximum allowed
    allowed = numpy.abs(lags) <= ioffset_max
    ioffset = lags[allowed][ycorr0[allowed].argmax()]

    # auxiliary plot showing the cross-correlation work
    if intermediate_results:
        fig = Figure()
        ax = fig.subplots()
        ax.plot(lags, ycorr0, "o-")
        ax.set_xlim(-ioffset_max, ioffset_max)
        ax.set_xlabel("ioffset")
        ax.set_ylabel("peak of correlation function")
        ax.axvline(ioffset, linestyle=":", color="C1")
        ax.set_title(f"optimal initial offset: {ioffset}")
        fig.savefig("offset_borders_cross.png")

    # using the initial offset, refine the peak search around the new
    # expected location, looking for a maximum in +/- nsearch pixels
    refined = expected[:]  # initialize list with the same length
    for ibox, box in enumerate(expected):
        box_ini = max(0, box - nsearch + ioffset)
        box_end = min(naxis1, box + nsearch + 1 + ioffset)
        iargmax = smoothed[box_ini:box_end].argmax()
        refined[ibox] = int(iargmax + box_ini)

    # auxiliary plot showing the initial and final frontier locations
    if intermediate_results:
        fig = Figure()
        ax = fig.subplots()
        ax.plot(smoothed, label=f"cross section at x={col}")
        ax.plot(xwave0, sp_comb_lines0, label="expected location of frontiers")
        for idum, item in enumerate(expected):
            if idum == 0:
                label = "refined frontier location"
            else:
                label = None
            ax.plot(refined, smoothed[refined], "ro", label=label)
        ax.legend()
        ax.set_title(f"optimal initial offset: {ioffset}")
        ax.set_xlabel("pixel number - 1")
        ax.set_ylabel("inverted normalized signal")
        fig.savefig("frontiers_between_pseudoslits.png")

    return refined, col


def obtain_boxes_from_image(reduced, expected, npeaks, col):
    import matplotlib.pyplot as plt

    from numina.array.peaks.peakdet import find_peaks_indexes

    data = reduced[0].data
    rr = data[:, col - 1 : col + 2].mean(axis=1)
    # standardize
    rr -= numpy.median(rr)
    rr /= rr.max()
    rr *= -1

    cb = cosinebell(len(rr), 0.10)
    cbr = cb * rr
    plt.plot(cbr)
    plt.show()
    xv = numpy.fft.fftfreq(len(cbr))
    yv = numpy.fft.fft(cbr)
    plt.xlim([0.0, 0.5])
    plt.semilogy(xv, numpy.abs(yv.real))
    plt.show()

    cut = abs(xv) > 0.1
    yv[cut] = 0
    res = numpy.fft.ifft(yv)
    final = res.real
    plt.plot(final)
    # trend = detrend(final)
    # plt.plot(final - trend)
    plt.show()

    idx = find_peaks_indexes(final, window_width=3, threshold=0.3, fpeak=1)

    # We expect a different number of peaks in LCB/MOS
    # order by intensity
    peak_flux = final[idx]
    # Number of peaks must be >=18
    npeaks = npeaks + 1
    fidx = numpy.argsort(peak_flux)[: -(npeaks + 1) : -1]
    nidx = idx[fidx]
    nidxs = numpy.sort(nidx)

    plt.plot(final)
    # plt.scatter(idx, [0.9 for m in idx])
    plt.scatter(nidx, [0.95 for _ in nidx], c="r")
    plt.scatter(expected, [1.0 for _ in expected])
    plt.show()

    plt.scatter(expected, nidxs - expected)
    plt.show()
    return nidxs, col
