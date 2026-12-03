#
# Copyright 2015-2025 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

import abc
from collections.abc import Sequence  # for typing

import numpy as np


class ModelDescription(metaclass=abc.ABCMeta):
    """How a profile model of the fibers is fitted and used in the model map

    Class attributes that the fit and the extraction read:

    width_param
        Name of the parameter of the width of the profile, which the absolute
        width limits of the fit apply to; None if the model has none.
    smooth_params
        Parameters that are smoothed along the slit before the last fit of
        the amplitudes (see megaradrp.processing.modelmap.calc1d_model).
    support
        Half size, in pixels, of the window around the centre of a fiber
        where its profile is evaluated for the extraction.
    scale_maxiter
        If true, the limit of evaluations of each local fit grows with the
        number of free parameters, as in scipy.optimize.leastsq; if false,
        the default limit of the astropy fitter (100).
    needs_prepare
        If true, `prepare` measures something on the image before the fit,
        and the recipe gives it a pool of processes.
    """

    width_param = None
    smooth_params = ()
    support = 10
    scale_maxiter = False
    needs_prepare = False

    def __init__(self, name, model_cls, fixed_center=True, params_fit=None, params_save=None, deg_save=None):
        self.model_cls = model_cls
        self.nfib = 1
        self.name = name
        self.fixed_center = fixed_center

        if params_fit is None:
            self.params_fit = self.model_cls.param_names
        else:
            self._check_params(params_fit)
            self.params_fit = params_fit

        if params_save is None:
            self.params_save = self.params_fit
        else:
            self._check_params(params_save)
            self.params_save = params_save
        if deg_save is None:
            # default, cubic spline for everything
            self.deg_save = [3 for _ in self.params_save]
        else:
            self.deg_save = deg_save

        if len(self.deg_save) != len(self.params_save):
            raise ValueError("deg_save and params_save must have the same length")

    def _check_params(self, param_collection):
        """Check that names in param_c are valid param names"""
        for p in param_collection:
            if p not in self.model_cls.param_names:
                raise ValueError(f"parameter {p} not in model parameters")

    @abc.abstractmethod
    def init_values(self, column: np.array, centers: Sequence[float]) -> dict:
        """Compute initial values for the parameters of the model"""
        raise NotImplementedError

    def prepare(self, data, tracemap, pool=None, logger=None):
        """Measure on the image what the model needs before the fit of the columns

        Called by the model map recipe with the reduced image and the trace map; `pool`
        (optional) has a map method. Returns what was measured, or None (nothing by default).
        """
        return None

    def init_values_per_profile(
        self, column: np.array, centers: Sequence[float], fibers: Sequence[int], col: int | None = None
    ) -> dict:
        """Rearrange the parameters of the profiles.

        Convert a dictionary with Np key parameters, with Nf values each
        into a dictionary with Nf keys and Np parameters each. `col` is
        the column of the image, for models whose initial or fixed values
        depend on it.
        """
        vals1 = self.init_values(column, centers)

        current = {}
        for idx, fibid in enumerate(fibers):
            cf = {}
            for param_name in self.model_cls.param_names:
                cf[param_name] = vals1[param_name][idx]
            current[fibid] = cf

        return current

    @abc.abstractmethod
    def params_fixed(self, values, fibid, col):
        raise NotImplementedError

    @abc.abstractmethod
    def params_bounds(self, values, fibid, col):
        raise NotImplementedError

    @abc.abstractmethod
    def fiber_center(self, values: dict) -> float:
        raise NotImplementedError
