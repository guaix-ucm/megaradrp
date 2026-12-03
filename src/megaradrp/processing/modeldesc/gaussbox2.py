#
# Copyright 2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Profile of a fiber as two Gaussians, a core and a second component, integrated over the pixel

    P(x) = amplitude * [(1 - f) G(x; mean, stddev) + f G(x; mean + shift2, stddev2)]

G is the Gaussian integrated over a pixel of width 2 hpix (as numina GaussBox), so `amplitude` is the
flux of the fiber and f (`frac2`) the fraction of it in the second component, shifted by `shift2` pixels
from the core and of width `stddev2`. The second component describes either a skewed core (shift and
width close to those of the core) or a wider image shifted to one side, as the tail of the profiles that
points to the centre of the slit towards its ends. The fraction is kept below 0.5, so that the core
dominates and its centre, `mean`, is at the maximum of the profile, where the traces are.
"""

from collections.abc import Sequence  # for typing

from astropy.modeling import Fittable1DModel, Parameter
import numpy as np
from scipy.special import ndtr

from .base import ModelDescription

_SQ2PI = np.sqrt(2 * np.pi)


def _phi(u):
    return np.exp(-0.5 * u * u) / _SQ2PI


def _gauss_box(x, mean, stddev, hpix):
    """Gaussian integrated over the pixel, and its derivatives with respect to mean, stddev and hpix"""
    a = (x + hpix - mean) / stddev
    b = (x - hpix - mean) / stddev
    pa, pb = _phi(a), _phi(b)
    value = ndtr(a) - ndtr(b)
    d_mean = -(pa - pb) / stddev
    d_stddev = -(a * pa - b * pb) / stddev
    d_hpix = (pa + pb) / stddev
    return value, d_mean, d_stddev, d_hpix


def gaussbox2_model(x, amplitude, mean, stddev, frac2, shift2, stddev2, hpix):
    g1 = _gauss_box(x, mean, stddev, hpix)[0]
    g2 = _gauss_box(x, mean + shift2, stddev2, hpix)[0]
    return amplitude * ((1 - frac2) * g1 + frac2 * g2)


class GaussBox2(Fittable1DModel):
    """Two Gaussians, a core and a second component, integrated over the pixel"""

    amplitude = Parameter(default=1.0)
    mean = Parameter(default=0.0)
    stddev = Parameter(default=1.0)
    frac2 = Parameter(default=0.0)
    shift2 = Parameter(default=0.0)
    stddev2 = Parameter(default=2.0)
    hpix = Parameter(default=0.5, fixed=True)

    @staticmethod
    def evaluate(x, amplitude, mean, stddev, frac2, shift2, stddev2, hpix):
        return gaussbox2_model(x, amplitude, mean, stddev, frac2, shift2, stddev2, hpix)

    @staticmethod
    def fit_deriv(x, amplitude, mean, stddev, frac2, shift2, stddev2, hpix):
        g1, m1, s1, h1 = _gauss_box(x, mean, stddev, hpix)
        g2, m2, s2, h2 = _gauss_box(x, mean + shift2, stddev2, hpix)
        w1, w2 = 1 - frac2, frac2
        return [
            w1 * g1 + w2 * g2,
            amplitude * (w1 * m1 + w2 * m2),
            amplitude * w1 * s1,
            amplitude * (g2 - g1),
            amplitude * w2 * m2,
            amplitude * w2 * s2,
            amplitude * (w1 * h1 + w2 * h2),
        ]


class GaussBox2ModelDescription(ModelDescription):
    """Description of the GaussBox2 profile for the model map

    The width of the core and the three parameters of the second component are smoothed along the
    slit before the last fit (`smooth_params`).
    """

    width_param = "stddev"
    smooth_params = ("stddev", "frac2", "shift2", "stddev2")
    support = 16
    scale_maxiter = True
    # initial shift of the second component (pixels, towards the centre of the column), and its width
    # relative to the core: with the same centre and width the profile does not change with the
    # fraction, and the fit would not move it
    init_shift2 = 1.5
    init_width2 = 1.5

    def __init__(self, fixed_center=True, sigma=3.0, frac2=0.1, max_frac2=0.5, max_shift2=8.0, max_stddev2=6.0):
        super().__init__(
            "gaussbox2",
            GaussBox2,
            fixed_center=fixed_center,
            params_fit=["amplitude", "mean", "stddev", "frac2", "shift2", "stddev2"],
            params_save=["mean", "stddev", "frac2", "shift2", "stddev2"],
            deg_save=[3, 5, 5, 5, 5],
        )
        self.sigma = sigma
        self.frac2 = frac2
        self.max_frac2 = max_frac2
        self.max_shift2 = max_shift2
        self.max_stddev2 = max_stddev2

    def init_values(self, column: np.array, centers: Sequence[float]) -> dict:
        centers = np.asarray(centers, dtype=float)
        ecenters = np.ceil(centers - 0.5).astype("int")
        towards_centre = np.where(centers < 0.5 * len(column), 1.0, -1.0)
        n = len(centers)
        return {
            "mean": centers,
            "stddev": self.sigma * np.ones(n),
            "amplitude": column[ecenters] / 0.25,
            "frac2": self.frac2 * np.ones(n),
            "shift2": self.init_shift2 * towards_centre,
            "stddev2": self.init_width2 * self.sigma * np.ones(n),
            "hpix": 0.5 * np.ones(n),
        }

    def params_fixed(self, values, fibid, col):
        result = {"hpix": True}
        if self.fixed_center:
            result["mean"] = True
        return result

    def params_bounds(self, values, fibid, col):
        isigma = values["stddev"]
        imean = values["mean"]
        p_bounds = {
            "stddev": (isigma - 0.5, isigma + 0.5),
            "amplitude": (0, None),
            "frac2": (0.0, self.max_frac2),
            "shift2": (-self.max_shift2, self.max_shift2),
            "stddev2": (0.5, self.max_stddev2),
        }
        if not self.fixed_center:
            p_bounds["mean"] = (imean - 0.5, imean + 0.5)
        return p_bounds

    def fiber_center(self, values: dict) -> float:
        return values["mean"]
