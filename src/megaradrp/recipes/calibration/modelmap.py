#
# Copyright 2015-2025 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Trace model recipe for Megara"""

import copy
import json
import logging
import os
import multiprocessing as mp

import numpy as np
from scipy.interpolate import UnivariateSpline
from numina.core import Result, Parameter
from numina.array import combine
from numina.util.objimport import import_object
from numina.processing.combine import basic_processing_with_combination
from numina.util.parallel import logging_pool

from megaradrp.instrument.focalplane import FocalPlaneConf
from megaradrp.products.modelmap import ModelMap
from megaradrp.products.modelmap import GeometricModel
from megaradrp.processing.aperture import ApertureExtractor
from megaradrp.processing.modelmap import calc1d_model, check_model_map
from megaradrp.processing.modeldesc import config
from megaradrp.ntypes import ProcessedImage, ProcessedRSS
from megaradrp.core.recipe import MegaraBaseRecipe
import megaradrp.requirements as reqs

_logger = logging.getLogger(__name__)


class ModelMapRecipe(MegaraBaseRecipe):
    """Provides fiber profile information from continuum flat images.

    This recipe process a set of continuum flat images obtained in
    *Trace Map* mode and returns the fiber profile information required
    to perform advanced fiber extraction in other recipes. The recipe also
    returns the result of processing the input images upto dark correction.

    See Also
    --------
    megaradrp.products.modelmap.ModelMap: description of ModelMap product
    megaradrp.recipes.calibration.tracemap.TraceMapRecipe: description of TraceMap recipe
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
    fiting the profiles of the fibers.

    The approximate central position of the fibers is obtained from
    `master_traces`. Then, for each 100 columns of the reduced image, a vertical
    cut in the image is fitted to a sum of fiber profiles. The profile is
    chosen with `model`, from those of megaradrp.processing.modeldesc.config:

    - gaussbox (default): a gaussian convolved with a square (the pixel).
    - gaussbox2: two gaussians convolved with a square, a core and a second
      component with a fraction `frac2` of the flux, shifted `shift2` and of
      width `stddev2` (a skewed core, or a wider image to one side).
    - gaussboxtail: gaussbox with a tail on one side, a linear ramp of
      signed length `tail_len` with a fraction `tail_frac` of the flux,
      convolved with the same gaussian. Towards the ends of the pseudo-slit
      the profiles have such a tail, pointing to the centre of the slit,
      that reaches the next fiber with a few per cent of the peak in some
      gratings. With all the fibers lit, the fit cannot tell that tail from
      the light of the next fiber, so the tail is fixed: with
      `model_kwargs` {"tail": "auto"} it is measured first at the edges of
      the gaps between boxes of the reduced image, where one side of the
      profile is dark, in bands of columns (megaradrp.processing.tailgaps;
      the table is saved as model_prepare.json); or it can be given, as
      rows [[fibid, tail_frac, tail_len, shift], ...] or as a table of
      fibers and columns (see GaussBoxTailModelDescription). The tail
      changes with the temperature of the instrument: within a night the
      change of focus with the temperature compensates most of it, but the
      model map should be of the same night as the images it extracts (the
      extraction warns otherwise, or if their temperatures differ by more
      than 3 K, megaradrp.processing.aperture.check_model_conditions).
    - moffat: a Moffat profile.
    - skewnormal: a skew-normal profile (a skewed core, with gaussian tails)
      integrated over the pixel, of maximum `mean`, scale `stddev` and shape
      `alpha`.

    The arguments in `model_kwargs` are passed to the description of the
    model (for example `sigma`, the initial width).

    The fits are made in parallel, being the number of processes controlled
    by the parameter `processes`, with the default value of 0 meaning to use
    the number of cores minus 2 if the number of cores is greater or equal to 4,
    one process otherwise.

    Each fiber is fitted with its neighbours. By default (`fit_background`)
    a constant background is fitted in each local fit, the width of the
    profiles is kept within `width_limits`, and before a last fit the width
    of each fiber (and the tail, with gaussboxtail) is replaced by the running
    median of `smooth_widths` fibers at each side: where the profiles overlap,
    neighbouring fibers otherwise trade light and their widths alternate.
    Setting `fit_background` to false, `width_limits` to [] and
    `smooth_widths` to 0 gives the previous fit.

    After the columns are fitted, the parameters of the profiles saved by
    the model (central position and sigma for gaussbox; also the tail for
    gaussboxtail) are interpolated to all columns using splines. The
    coefficientes of the splines are stored in the final `master_traces`
    object.

    The quality control (`run_qc`) checks the geometry of the model of each
    fiber against its neighbours of the same block: the traces do not cross,
    each trace is approximately parallel to its neighbours, the width varies
    smoothly, and the amplitude varies smoothly along the fiber (in the RSS of
    the flat, relative to its neighbours). The fibers that fail get flags in
    the model map, which is not changed otherwise; its quality is GOOD,
    PARTIAL, or BAD with more than 5 % of the fibers flagged.

    The recipe returns also the RSS obtained by applying advanced extraction
    to `reduced_image`. As an intermediate result, the recipe proceduces DS9
    reg files with the position of the center of the profiles, that can be
    used with raw and reduced images. With `debug_plot`, it also saves plots
    of the parameters of the profile of each fiber and their interpolation,
    fib_NNN_mean.png and fib_NNN_stddev.png.

    """

    # Requirements
    master_bpm = reqs.MasterBPMRequirement()
    master_bias = reqs.MasterBiasRequirement()
    master_dark = reqs.MasterDarkRequirement()
    master_slitflat = reqs.MasterSlitFlatRequirement()
    # FIXME: this is not really necessary, it can be computed
    # from the data
    master_traces = reqs.MasterTraceMapRequirement()
    processes = Parameter(0, "Number of processes used for fitting")
    debug_plot = Parameter(0, "Save intermediate tracing plots")
    fit_background = Parameter(True, "Fit a constant background in each local fit of the profiles")
    width_limits = Parameter(
        [0.8, 3.5], "Absolute limits of the width (stddev) of the profiles; [] to bound it around its current value"
    )
    smooth_widths = Parameter(
        2, "Half size, in fibers, of the running median of the widths before the last fit; 0 not to smooth"
    )
    model = Parameter("gaussbox", "Profile model of the fibers", choices=sorted(config))
    model_kwargs = Parameter(dict(), description="Arguments of the profile model", optional=True)
    # Results
    reduced_image = Result(ProcessedImage)
    reduced_rss = Result(ProcessedRSS)
    master_model = Result(ModelMap)

    def run_qc(self, recipe_input, recipe_result):
        """Quality control of the geometry of the model map, see check_model_map"""
        self.logger.info("start model map recipe QC")
        model_map = recipe_result.master_model
        rss = recipe_result.reduced_rss.open()[0].data
        check_model_map(model_map, rss, logger=self.logger)
        recipe_result.qc = model_map.quality_control
        self.logger.info("Result QC is %s", recipe_result.qc)
        self.logger.info("end model map recipe QC")
        return recipe_result

    def run(self, rinput):

        self.logger.info("starting model map recipe")

        obresult = rinput.obresult
        obresult_meta = obresult.metadata_with(self.datamodel)
        if rinput.processes == 0:
            have = mp.cpu_count()
            if have >= 4:
                processes = mp.cpu_count() - 2
            else:
                processes = 1
        else:
            processes = rinput.processes
        self.logger.debug("using %d processes", processes)

        self.logger.info("start basic reduction")
        flow1 = self.init_filters(rinput, rinput.obresult.configuration)
        reduced = basic_processing_with_combination(rinput, flow1, method=combine.median)
        self.set_base_headers(reduced[0].header)
        self.logger.info("end basic reduction")

        self.save_intermediate_img(reduced, "reduced_image.fits")

        self.logger.debug("create result model")

        # insconf = obresult.configuration

        # boxes = insconf.get_property('pseudoslit.boxes')
        # values = insconf.get_property('pseudoslit.boxes_positions')
        # cstart0 = values['ref_column']
        # box_borders0 = values['positions']

        # box_borders, cstart = self.refine_boxes_from_image(reduced, box_borders0, cstart0)

        # self.logger.debug("original boxes: %s", box_borders0)
        # self.logger.debug("refined boxes: %s", box_borders)

        # profile model for fitting
        model_name = rinput.model

        model_map = ModelMap(instrument=obresult.instrument)

        self.logger.debug("update metadata in model")
        model_map.update_metadata(self)
        fp_conf = FocalPlaneConf.from_img(reduced)
        model_map.total_fibers = fp_conf.nfibers
        model_map.missing_fibers = rinput.master_traces.missing_fibers
        model_map.tags = self.extract_tags_from_ref(reduced, model_map.tag_names(), base=obresult.labels)
        # model_map.boxes_positions = box_borders
        # model_map.ref_column = cstart
        model_map.update_metadata(self)
        model_map.update_metadata_origin(obresult_meta)
        # Temperature in Celsius with 2 decimals
        model_map.tags["temp"] = round(obresult_meta["info"][0]["temp"] - 273.15, 2)

        self.logger.info("perform model fitting")

        tracemap = rinput.master_traces
        data = reduced[0].data

        cols = range(100, 4100, 100)
        # cols = range(100, 200, 100)
        valid_fibers = [(f.fibid, f.boxid) for f in tracemap.contents if f.valid]
        # ncol = tracemap.total_fibers

        nfit = data.shape[1]

        # initial width of the profiles, for the models that take it
        model_kwargs = {"sigma": 1.53} if model_name in ("gaussbox", "gaussbox2", "gaussboxtail", "skewnormal") else {}
        model_kwargs.update(rinput.model_kwargs or {})
        self.logger.info("profile model: %s %s", model_name, model_kwargs)

        objpath = config[model_name]
        model_class = import_object(objpath)
        model_obj = model_class(**model_kwargs)

        # what the model measures on the image before the fit (the tail of gaussboxtail with tail="auto")
        if processes > 1 and model_obj.needs_prepare:
            with logging_pool(processes) as pool:
                prepared = model_obj.prepare(data, tracemap, pool=pool, logger=self.logger)
        else:
            prepared = model_obj.prepare(data, tracemap, logger=self.logger)
        if prepared is not None and self.intermediate_results:
            with open("model_prepare.json", "w") as fh:
                json.dump(prepared, fh, indent=1)

        # Perform fitting with multiprocessing
        fit_kwargs = {
            "fit_background": rinput.fit_background,
            "width_limits": tuple(rinput.width_limits) if rinput.width_limits else None,
            "smooth_widths": rinput.smooth_widths,
            # the amplitudes of the fit are not saved: no last loop for them
            "refit_amplitudes": False,
        }
        self.logger.info("fit options: %s", fit_kwargs)
        results_get = fit_model(model_obj, data, tracemap, cols, processes=processes, fit_kwargs=fit_kwargs)

        self.logger.info("perform model fitting end")

        self.logger.info("interpolate parameters")

        # summarize values
        params_save = model_obj.params_save
        params = model_obj.params_fit
        spline_degrees = model_obj.deg_save

        # vector of columns where we have performed the fit
        g_col = np.asarray(cols)

        save_plots = self.intermediate_results and rinput.debug_plot
        # the values to plot, (name of the file, title, values, interpolated values)
        plots = []
        for fibid, boxid in valid_fibers:
            # interpolator of the parameters of a given fiber
            interpolators = {name: None for name in params_save}
            # Values of the parameters of a given fiber
            g_vals = {name: [] for name in params}

            # log only 1 in 100 fibers
            dolog = fibid % 100 == 0

            if dolog:
                self.logger.debug("compute fibid %d", fibid)

            for calc_col, vals in results_get:
                # Parameters in a given column and fiber fibid
                param_col_fib = vals[fibid]
                for name in params:
                    g_vals[name].append(param_col_fib[name])

            # Fit a UnivariateSpline to each storable parameter
            for name, deg in zip(params_save, spline_degrees):
                interpolators[name] = UnivariateSpline(g_col, g_vals[name], k=deg)

            if save_plots:
                # plot each storable parameter
                for name in params_save:
                    plots.append(
                        (
                            f"fib_{fibid:03d}_{name}.png",
                            f"{name} fib{fibid:03d}",
                            g_vals[name],
                            interpolators[name](g_col),
                        )
                    )

            # summary of model for this fiber
            model_fib = {"model_name": model_obj.name, "params": interpolators}
            # if invalid. missing, model = {}
            gm = GeometricModel(fibid, boxid, start=1, stop=nfit, model=model_fib)

            model_map.contents.append(gm)

        self.logger.info("interpolate parameters end")

        if save_plots:
            self.logger.info("save %d plots of the parameters", len(plots))
            save_parameter_plots(g_col, plots, processes=processes)

        # perform extraction with our own calibration
        self.logger.info("perform extraction with computed calibration")
        calibrator_aper = ApertureExtractor(model_map, self.datamodel)
        reduced_copy = copy.deepcopy(reduced)
        reduced_rss = calibrator_aper(reduced_copy)

        if self.intermediate_results:
            with open("ds9.reg", "w") as ds9reg:
                model_map.to_ds9_reg(ds9reg, rawimage=False, numpix=100, fibid_at=2048)

            with open("ds9_raw.reg", "w") as ds9reg:
                model_map.to_ds9_reg(ds9reg, rawimage=True, numpix=100, fibid_at=2048)

        self.logger.info("ending model map recipe")
        result = self.create_result(reduced_image=reduced, reduced_rss=reduced_rss, master_model=model_map)

        return result


def plot_parameters(g_col, plots):
    """Save the plots of the parameters, reusing one figure

    Each plot is (name of the file, title, values, interpolated values)
    of the parameter in the columns g_col.
    """
    # a figure without pyplot, independent of the backend and of
    # the figures of other processes
    from matplotlib.figure import Figure

    fig = Figure()
    ax = fig.subplots()
    (points,) = ax.plot(g_col, g_col, "b*")
    (line,) = ax.plot(g_col, g_col, "r")
    for filename, title, values, interpolated in plots:
        ax.set_title(title)
        points.set_ydata(values)
        line.set_ydata(interpolated)
        ax.relim()
        ax.autoscale_view()
        fig.savefig(filename)


def save_parameter_plots(g_col, plots, processes=1):
    """Save the plots of the parameters, in a pool of processes"""
    # the processes of the pool can have other working directory
    plots = [(os.path.abspath(filename), *rest) for filename, *rest in plots]
    if processes < 2:
        plot_parameters(g_col, plots)
        return
    chunks = [plots[idx::processes] for idx in range(processes)]
    with logging_pool(processes) as pool:
        pool.starmap(plot_parameters, [(g_col, chunk) for chunk in chunks if chunk])


def column_to_fit(data, calc_col, average=0):
    """The column of data fitted in calc_col"""
    if average > 0:
        return data[:, calc_col - average : calc_col + average + 1].mean(axis=1)
    else:
        return data[:, calc_col]


def calc_parallel(model_desc, column, calc_col, tracemap, nloop=10, fit_kwargs=None):
    """Fit the profiles of the fibers in column, the column calc_col of the image"""
    valid_fibers = [f.fibid for f in tracemap.contents if f.valid]
    centers = np.array([f.polynomial(calc_col) for f in tracemap.contents if f.valid])
    _logger.debug("computing in column %d", calc_col)

    # Scale image value
    scale = column.max()
    column_norm = column / scale

    # the order of the fibers is random, seeded with the column: the same result in every run
    final = calc1d_model(
        model_desc,
        column_norm,
        centers,
        valid_fibers,
        calc_col,
        lateral=2,
        nloop=nloop,
        seed=calc_col,
        **(fit_kwargs or {}),
    )

    # TODO: we may need a function to perform scaling in general
    for idx, params in final.items():
        final[idx]["amplitude"] *= scale

    return calc_col, final


def fit_model(model_desc, data, tracemap, cols, processes=20, nloop=3, average=2, fit_kwargs=None):
    """Fit the profiles of the fibers in the columns cols of data, in a pool of processes

    The processes log through the loggers of this process.
    """
    with logging_pool(processes) as pool:
        # each process receives only its column, not the whole image
        results = [
            pool.apply_async(
                calc_parallel, args=(model_desc, column_to_fit(data, col, average), col, tracemap, nloop, fit_kwargs)
            )
            for col in cols
        ]
        results_get = [p.get() for p in results]
    return results_get
