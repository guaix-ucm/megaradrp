#
# Copyright 2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Skew-normal profile of a fiber, integrated over the pixel

The skew-normal distribution of location xi, scale omega and shape alpha has the density
2 / omega phi(z) Phi(alpha z), z = (x - xi) / omega, and the CDF Phi(z) - 2 T(z, alpha), with T the
Owen's T function; integrated over a pixel of width 2 hpix it is a difference of CDFs, as GaussBox.
It describes a profile whose core is skewed (alpha = 0 is the Gaussian), but its tails fall as a
Gaussian on both sides: it cannot have a narrow core and a long shoulder at the same time (for that,
see gaussboxtail).

So that the centre of the profile is its maximum, as the traces measure it, the parameter `mean` is
the mode, not the location: xi = mean - omega m0(alpha), with m0 the mode of the standard skew-normal
(Azzalini's approximation, error ~1e-3). `stddev` is the scale omega.
"""

import math
from collections.abc import Sequence  # for typing

from astropy.modeling import Fittable1DModel, Parameter
import numpy as np
from scipy.special import ndtr, owens_t

from .base import ModelDescription


def skewnormal_mode(alpha):
    """Mode of the standard skew-normal distribution of shape alpha (Azzalini's approximation)"""
    alpha = np.asarray(alpha, dtype=float)
    delta = alpha / np.sqrt(1 + alpha**2)
    muz = math.sqrt(2 / math.pi) * delta
    sigz = np.sqrt(1 - muz**2)
    gamma1 = 0.5 * (4 - math.pi) * muz**3 / (1 - muz**2) ** 1.5
    with np.errstate(divide="ignore", over="ignore"):
        corr = np.where(alpha == 0, 0.0, 0.5 * np.sign(alpha) * np.exp(-2 * math.pi / np.abs(alpha)))
    return muz - 0.5 * gamma1 * sigz - corr


def skewnormal_cdf(x, xi, omega, alpha):
    z = (x - xi) / omega
    return ndtr(z) - 2 * owens_t(z, alpha)


def skew_normal_box_model(x, amplitude, mean, stddev, alpha, hpix):
    """The skew-normal of mode `mean`, scale `stddev` and shape `alpha`, integrated over the pixel"""
    xi = mean - stddev * skewnormal_mode(alpha)
    return amplitude * (skewnormal_cdf(x + hpix, xi, stddev, alpha) - skewnormal_cdf(x - hpix, xi, stddev, alpha))


def skew_normal_box_deriv(x, amplitude, mean, stddev, alpha, hpix):
    """Derivatives of skew_normal_box_model with respect to its parameters

    With S(y) = Phi(z) - 2 T(z, alpha), z = (y - mean) / stddev + m0(alpha): dS/dz = 2 phi(z) Phi(alpha z),
    the density, and at fixed z dS/dalpha = -exp(-z^2 (1 + alpha^2) / 2) / (pi (1 + alpha^2)). The
    derivative of the mode m0 is numerical (one value per profile).
    """
    alpha = np.asarray(alpha, dtype=float)
    step = 1e-6
    dmode = (skewnormal_mode(alpha + step) - skewnormal_mode(alpha - step)) / (2 * step)
    xi = mean - stddev * skewnormal_mode(alpha)
    za = (x + hpix - xi) / stddev
    zb = (x - hpix - xi) / stddev
    one_a2 = 1 + alpha**2
    dens_a = 2 * np.exp(-0.5 * za * za) / math.sqrt(2 * math.pi) * ndtr(alpha * za)
    dens_b = 2 * np.exp(-0.5 * zb * zb) / math.sqrt(2 * math.pi) * ndtr(alpha * zb)
    sa = skewnormal_cdf(x + hpix, xi, stddev, alpha)
    sb = skewnormal_cdf(x - hpix, xi, stddev, alpha)
    # at fixed z
    tz_a = -np.exp(-0.5 * za * za * one_a2) / (math.pi * one_a2)
    tz_b = -np.exp(-0.5 * zb * zb * one_a2) / (math.pi * one_a2)
    # z = (y - mean) / stddev + m0(alpha)
    ya, yb = x + hpix - mean, x - hpix - mean
    return [
        sa - sb,
        amplitude * -(dens_a - dens_b) / stddev,
        amplitude * -(dens_a * ya - dens_b * yb) / stddev**2,
        amplitude * ((dens_a - dens_b) * dmode + tz_a - tz_b),
        amplitude * (dens_a + dens_b) / stddev,
    ]


class SkewNormalBox(Fittable1DModel):
    """Skew-normal profile integrated over the pixel; `mean` is its mode"""

    amplitude = Parameter(default=1.0)
    mean = Parameter(default=0.0)
    stddev = Parameter(default=1.0)
    alpha = Parameter(default=0.0)
    hpix = Parameter(default=0.5, fixed=True)

    @staticmethod
    def evaluate(x, amplitude, mean, stddev, alpha, hpix):
        return skew_normal_box_model(x, amplitude, mean, stddev, alpha, hpix)

    @staticmethod
    def fit_deriv(x, amplitude, mean, stddev, alpha, hpix):
        return skew_normal_box_deriv(x, amplitude, mean, stddev, alpha, hpix)


class SkewNormalModelDescription(ModelDescription):
    """Description of the SkewNormalBox profile for the model map

    The scale and the shape are smoothed along the slit before the last fit (`smooth_params`).
    """

    width_param = "stddev"
    smooth_params = ("stddev", "alpha")
    support = 14
    scale_maxiter = True

    def __init__(self, fixed_center=True, sigma=3.0, max_alpha=10.0):
        super().__init__(
            "skewnormal",
            SkewNormalBox,
            fixed_center=fixed_center,
            params_fit=["amplitude", "mean", "stddev", "alpha"],
            params_save=["mean", "stddev", "alpha"],
            deg_save=[3, 5, 5],
        )
        self.sigma = sigma
        self.max_alpha = max_alpha

    def init_values(self, column: np.array, centers: Sequence[float]) -> dict:
        centers = np.asarray(centers, dtype=float)
        ecenters = np.ceil(centers - 0.5).astype("int")
        return {
            "mean": centers,
            "stddev": self.sigma * np.ones(len(centers)),
            "amplitude": column[ecenters] / 0.25,
            # the profile changes with alpha at alpha = 0: the fit chooses the side
            "alpha": np.zeros(len(centers)),
            "hpix": 0.5 * np.ones(len(centers)),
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
            "alpha": (-self.max_alpha, self.max_alpha),
        }
        if not self.fixed_center:
            p_bounds["mean"] = (imean - 0.5, imean + 0.5)
        return p_bounds

    def fiber_center(self, values: dict) -> float:
        return values["mean"]
