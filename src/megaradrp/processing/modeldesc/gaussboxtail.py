#
# Copyright 2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Profile of a fiber with a tail on one side: a Gaussian and a linear ramp, integrated over the pixel

Towards the ends of the pseudo-slit the profiles of the fibers have a tail on one side, pointing
to the centre of the slit, that reaches the next fiber with a few per cent of the peak in some
gratings. A Gaussian has no such tail. The profile is

    P(x) = amplitude * [(1 - f) G(x) + f R(x)]

G is the Gaussian N(mean, stddev) integrated over the pixel (as numina GaussBox) and R a ramp that
decreases linearly from `mean` to `mean + L` (towards +x if L > 0, towards -x if L < 0), convolved
with the same Gaussian and integrated over the pixel. Both have unit integral: `amplitude` is the
flux of the fiber, f (`tail_frac`) the fraction of it in the tail and L (`tail_len`) the signed
length of the tail in pixels. With f = 0 or L = 0 the profile is the one of GaussBox.

The ramp convolved with the Gaussian has a closed form with the antiderivatives of the normal CDF:

    I1(u) = int Phi = u Phi(u) + phi(u)
    I2(u) = int I1  = ((u^2 + 1) Phi(u) + u phi(u)) / 2
"""

from collections.abc import Sequence  # for typing
import logging

from astropy.modeling import Fittable1DModel, Parameter
import numpy as np
from scipy.special import ndtr

from .base import ModelDescription

_logger = logging.getLogger(__name__)
_SQ2PI = np.sqrt(2 * np.pi)
# below this tail length (pixels) the ramp is a point, the profile is the Gaussian
_MIN_LEN = 1e-3


def _phi(u):
    return np.exp(-0.5 * u * u) / _SQ2PI


def _i1(u):
    return u * ndtr(u) + _phi(u)


def _i2(u):
    return 0.5 * ((u * u + 1) * ndtr(u) + u * _phi(u))


def _ramp_cdf(x, mean, stddev, length):
    """CDF of mean + T + N(0, stddev), T with density 2 (1 - t/L) / L in [0, L], L > 0

    CDF(x) = int_0^L g(t) Phi((x - mean - t) / stddev) dt. With u = (x - mean - t) / stddev:
    (2 stddev / L) int_{u1}^{u0} [(1 - (x - mean) / L) + (stddev / L) u] Phi(u) du,
    u0 = (x - mean) / stddev, u1 = (x - mean - L) / stddev, and int u Phi = u I1 - I2.
    """
    u0 = (x - mean) / stddev
    u1 = (x - mean - length) / stddev
    a = 1 - (x - mean) / length
    b = stddev / length

    def prim(u):
        i1 = _i1(u)
        return a * i1 + b * (u * i1 - _i2(u))

    return (2.0 * stddev / length) * (prim(u0) - prim(u1))


def _ramp_cdf_deriv(w, stddev, length):
    """The ramp CDF at mean + w (L > 0) and its derivatives with respect to w, stddev and L

    With Q = P(u0) - P(u1), P(u) = a I1(u) + b (u I1(u) - I2(u)), dI1/du = Phi, dI2/du = I1, and
    a + b u1 = 0, a + b u0 = 1:
        dF/dw = (2 / L) [Phi(u0) - (stddev / L) (I1(u0) - I1(u1))]
        dF/dstddev = -(2 / L) [a (phi(u1) - phi(u0)) + b (Phi(u0) - Phi(u1) - u0 phi(u0) + u1 phi(u1))]
        dF/dL = -F / L + (2 stddev / L^3) [w (I1(u0) - I1(u1)) - stddev (u0 I1(u0) - I2(u0) - u1 I1(u1) + I2(u1))]
    """
    u0 = w / stddev
    u1 = (w - length) / stddev
    a = 1 - w / length
    b = stddev / length
    c0, c1 = ndtr(u0), ndtr(u1)
    p0, p1 = _phi(u0), _phi(u1)
    i10, i11 = u0 * c0 + p0, u1 * c1 + p1
    i20, i21 = 0.5 * ((u0 * u0 + 1) * c0 + u0 * p0), 0.5 * ((u1 * u1 + 1) * c1 + u1 * p1)
    m0 = u0 * i10 - i20
    m1 = u1 * i11 - i21
    cdf = (2.0 * stddev / length) * (a * (i10 - i11) + b * (m0 - m1))
    dw = (2.0 / length) * (c0 - b * (i10 - i11))
    ds = -(2.0 / length) * (a * (p1 - p0) + b * (c0 - c1 - u0 * p0 + u1 * p1))
    dl = -cdf / length + (2.0 * stddev / length**3) * (w * (i10 - i11) - stddev * (m0 - m1))
    return cdf, dw, ds, dl


def gauss_box(x, mean, stddev, hpix=0.5):
    """The Gaussian integrated over a pixel of width 2 hpix"""
    return ndtr((x + hpix - mean) / stddev) - ndtr((x - hpix - mean) / stddev)


def ramp_box(x, mean, stddev, tail_len, hpix=0.5):
    """The ramp of signed length `tail_len` convolved with the Gaussian, integrated over the pixel"""
    x, mean, stddev, tail_len = np.broadcast_arrays(*(np.asarray(v, dtype=float) for v in (x, mean, stddev, tail_len)))
    length = np.abs(tail_len)
    point = length < _MIN_LEN
    safe = np.where(point, 1.0, length)
    # a tail towards -x is the mirror of one towards +x about the mean
    xr = np.where(tail_len < 0, 2 * mean - x, x)
    ramp = _ramp_cdf(xr + hpix, mean, stddev, safe) - _ramp_cdf(xr - hpix, mean, stddev, safe)
    return np.where(point, gauss_box(x, mean, stddev, hpix), ramp)


def gauss_box_tail_model(x, amplitude, mean, stddev, tail_frac, tail_len, hpix):
    """Profile with a one-sided tail, see the module docstring"""
    gb = gauss_box(x, mean, stddev, hpix)
    rb = ramp_box(x, mean, stddev, tail_len, hpix)
    return amplitude * ((1 - tail_frac) * gb + tail_frac * rb)


def gauss_box_tail_deriv(x, amplitude, mean, stddev, tail_frac, tail_len, hpix):
    """Derivatives of gauss_box_tail_model with respect to its parameters"""
    x, mean, stddev, tail_len, hpix = np.broadcast_arrays(
        *(np.asarray(v, dtype=float) for v in (x, mean, stddev, tail_len, hpix))
    )
    # the Gaussian integrated over the pixel
    za = (x + hpix - mean) / stddev
    zb = (x - hpix - mean) / stddev
    pa, pb = _phi(za), _phi(zb)
    gb = ndtr(za) - ndtr(zb)
    g_mean = -(pa - pb) / stddev
    g_std = -(za * pa - zb * pb) / stddev
    g_hpix = (pa + pb) / stddev
    # the ramp; a tail towards -x is the mirror about the mean: w = mean - x
    length = np.abs(tail_len)
    point = length < _MIN_LEN
    safe = np.where(point, 1.0, length)
    neg = tail_len < 0
    w = np.where(neg, mean - x, x - mean)
    fp, dwp, dsp, dlp = _ramp_cdf_deriv(w + hpix, stddev, safe)
    fm, dwm, dsm, dlm = _ramp_cdf_deriv(w - hpix, stddev, safe)
    sign = np.where(neg, -1.0, 1.0)
    rb = np.where(point, gb, fp - fm)
    r_mean = np.where(point, g_mean, -sign * (dwp - dwm))
    r_std = np.where(point, g_std, dsp - dsm)
    r_len = np.where(point, 0.0, sign * (dlp - dlm))
    r_hpix = np.where(point, g_hpix, dwp + dwm)
    w1, w2 = 1 - tail_frac, tail_frac
    return [
        w1 * gb + w2 * rb,
        amplitude * (w1 * g_mean + w2 * r_mean),
        amplitude * (w1 * g_std + w2 * r_std),
        amplitude * (rb - gb),
        amplitude * w2 * r_len,
        amplitude * (w1 * g_hpix + w2 * r_hpix),
    ]


class GaussBoxTail(Fittable1DModel):
    """GaussBox with a tail on one side: a linear ramp convolved with the same Gaussian"""

    amplitude = Parameter(default=1.0)
    mean = Parameter(default=0.0)
    stddev = Parameter(default=1.0)
    tail_frac = Parameter(default=0.0)
    tail_len = Parameter(default=0.0)
    hpix = Parameter(default=0.5, fixed=True)

    @staticmethod
    def evaluate(x, amplitude, mean, stddev, tail_frac, tail_len, hpix):
        return gauss_box_tail_model(x, amplitude, mean, stddev, tail_frac, tail_len, hpix)

    @staticmethod
    def fit_deriv(x, amplitude, mean, stddev, tail_frac, tail_len, hpix):
        return gauss_box_tail_deriv(x, amplitude, mean, stddev, tail_frac, tail_len, hpix)


class GaussBoxTailModelDescription(ModelDescription):
    """Description of the GaussBoxTail profile for the model map

    The width and the two parameters of the tail are smoothed along the slit before the last fit
    (`smooth_params`): fitted freely in each column, the fraction and the length of the tail trade
    off against each other and against the light of the neighbouring fibers.

    With all the fibers lit, the tail of a fiber over the next one is the same as more light of the
    next one, and the fit does not find it. The shape of the tail can then be given with `tail`, and
    it is fixed: only the amplitude and the width are fitted. `tail` is one of

    - rows (fibid, tail_frac, tail_len) or (fibid, tail_frac, tail_len, shift), knots along the slit
      sorted by fiber, the same in all the columns;
    - a table of knots in fibers and columns: {"fibers": [...], "columns": [...], "tail_frac": ...,
      "tail_len": ..., "shift": ...}, each of the last three with a row per fiber and a value per
      column ("shift" optional), as written by megaradrp.processing.tailgaps.tail_table;
    - "auto": the table is measured at the edges of the gaps between boxes of the image itself, where
      one side of the profile is dark (`prepare`, megaradrp.processing.tailgaps), in `tail_bands`
      columns.

    The knots are interpolated linearly, constant beyond the first and the last. `shift` moves the
    centre `mean` from the trace.
    """

    width_param = "stddev"
    smooth_params = ("stddev", "tail_frac", "tail_len")
    # half size, in pixels, of the window where the profile is evaluated for the extraction
    support = 16
    scale_maxiter = True

    # absolute initial length of the tail, pixels
    init_tail_len = 1.0

    def __init__(
        self,
        fixed_center=True,
        sigma=3.0,
        tail_frac=0.2,
        max_tail_len=10.0,
        max_tail_frac=0.9,
        tail=None,
        tail_bands=None,
        tail_shift=False,
    ):
        super().__init__(
            "gaussboxtail",
            GaussBoxTail,
            fixed_center=fixed_center,
            params_fit=["amplitude", "mean", "stddev", "tail_frac", "tail_len"],
            params_save=["mean", "stddev", "tail_frac", "tail_len"],
            deg_save=[3, 5, 5, 5],
        )
        self.sigma = sigma
        self.tail_frac = tail_frac
        self.max_tail_len = max_tail_len
        self.max_tail_frac = max_tail_frac
        self.tail_bands = tail_bands
        self.tail_shift = tail_shift
        self.tail_auto = False
        self.tail = None
        if isinstance(tail, str):
            if tail != "auto":
                raise ValueError(f"tail must be a table or 'auto', not {tail!r}")
            self.tail_auto = True
        elif tail is not None:
            self.set_tail(tail)
        if self.tail_auto:
            self.smooth_params = ("stddev",)
            self.needs_prepare = True

    def set_tail(self, tail):
        """Fix the tail: rows (fibid, tail_frac, tail_len[, shift]) or a table of fibers x columns"""
        if isinstance(tail, dict):
            fibers = np.asarray(tail["fibers"], dtype=float)
            columns = np.asarray(tail["columns"], dtype=float)
            shape = (len(fibers), len(columns))
            planes = []
            for name in ("tail_frac", "tail_len", "shift"):
                plane = np.asarray(tail.get(name, np.zeros(shape)), dtype=float)
                if plane.shape != shape:
                    raise ValueError(f"tail {name} must have a row per fiber and a value per column {shape}")
                planes.append(plane)
            values = np.stack(planes, axis=-1)
        else:
            table = np.atleast_2d(np.asarray(tail, dtype=float))
            if table.shape[1] not in (3, 4) or len(table) == 0:
                raise ValueError("tail must have rows (fibid, tail_frac, tail_len[, shift])")
            if table.shape[1] == 3:
                table = np.column_stack([table, np.zeros(len(table))])
            fibers = table[:, 0]
            columns = np.array([0.0])
            values = table[:, None, 1:]
        if len(fibers) == 0 or np.any(np.diff(fibers) <= 0):
            raise ValueError("the fibers of tail must be increasing")
        if np.any(np.diff(columns) <= 0):
            raise ValueError("the columns of tail must be increasing")
        # knots in fibers, in columns, and (tail_frac, tail_len, shift) at each
        self.tail = (fibers, columns, values)
        # the tail is fixed: only the width is smoothed
        self.smooth_params = ("stddev",)

    def tail_of(self, fibid, col=None):
        """The fixed (tail_frac, tail_len, shift) of a fiber in a column, interpolated in `tail`"""
        fibers, columns, values = self.tail
        at_fiber = np.array(
            [[np.interp(fibid, fibers, values[:, j, k]) for k in range(3)] for j in range(len(columns))]
        )
        if len(columns) == 1:
            return tuple(float(v) for v in at_fiber[0])
        if col is None:
            raise ValueError("the tail depends on the column: col is needed")
        return tuple(float(np.interp(col, columns, at_fiber[:, k])) for k in range(3))

    def prepare(self, data, tracemap, pool=None, logger=None):
        """With tail="auto", measure the table of the tail at the gaps between boxes of the image

        Returns the table, or None if the tail is not measured.
        """
        if not self.tail_auto:
            return None
        from megaradrp.processing.tailgaps import BAND_COLUMNS, MAX_BACKGROUND, gap_background, measure_tail_table

        logger = logger or _logger
        bands = self.tail_bands or BAND_COLUMNS
        table, measures = measure_tail_table(data, tracemap, band_columns=bands, use_shift=self.tail_shift, pool=pool)
        measured = [f for f, row in zip(table["fibers"], table["tail_frac"]) if any(v > 0 for v in row)]
        background = gap_background(measures)
        if background > MAX_BACKGROUND:
            logger.warning(
                "the background between boxes is %.2f of the peak of the fibers (more than %.2f): "
                "the tail is not measured, it is zero",
                background,
                MAX_BACKGROUND,
            )
        elif not measured:
            logger.warning("no tail measured at the gaps between boxes (%d fits): the tail is zero", len(measures))
        else:
            logger.info(
                "tail measured at the gaps between boxes (%d fits), knots at fibers %s", len(measures), measured
            )
        self.set_tail(table)
        return table

    def init_values_per_profile(
        self, column: np.array, centers: Sequence[float], fibers: Sequence[int], col: int | None = None
    ) -> dict:
        current = super().init_values_per_profile(column, centers, fibers, col=col)
        if self.tail_auto and self.tail is None:
            raise ValueError("tail='auto' is measured with prepare() before the fit")
        if self.tail is not None:
            for fibid, values in current.items():
                frac, length, shift = self.tail_of(fibid, col)
                values["tail_frac"] = frac
                values["tail_len"] = length
                values["mean"] = values["mean"] + shift
        return current

    def init_values(self, column: np.array, centers: Sequence[float]) -> dict:
        """Initial values; the tail starts short, pointing to the centre of the column

        At zero length the profile does not change with the length to first order and the fit
        would not move it; the tails measured in MEGARA point to the centre of the slit. The fit
        can still turn the tail the other way.
        """
        centers = np.asarray(centers, dtype=float)
        ecenters = np.ceil(centers - 0.5).astype("int")
        towards_centre = np.where(centers < 0.5 * len(column), 1.0, -1.0)
        return {
            "mean": centers,
            "stddev": self.sigma * np.ones(len(centers)),
            "amplitude": column[ecenters] / 0.25,
            "tail_frac": self.tail_frac * np.ones(len(centers)),
            "tail_len": self.init_tail_len * towards_centre,
            "hpix": 0.5 * np.ones(len(centers)),
        }

    def params_fixed(self, values, fibid, col):
        result = {"hpix": True}
        if self.fixed_center:
            result["mean"] = True
        if self.tail is not None or self.tail_auto:
            result["tail_frac"] = True
            result["tail_len"] = True
        return result

    def params_bounds(self, values, fibid, col):
        isigma = values["stddev"]
        imean = values["mean"]
        p_bounds = {
            "stddev": (isigma - 0.5, isigma + 0.5),
            "amplitude": (0, None),
            "tail_frac": (0.0, self.max_tail_frac),
            "tail_len": (-self.max_tail_len, self.max_tail_len),
        }
        if not self.fixed_center:
            p_bounds["mean"] = (imean - 0.5, imean + 0.5)
        return p_bounds

    def fiber_center(self, values: dict) -> float:
        return values["mean"]
