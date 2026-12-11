#
# Copyright 2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Tail of the fiber profiles measured at the gaps between the boxes of the pseudo-slit

Towards the ends of the pseudo-slit the profiles have a tail on one side, pointing to the centre
of the slit (see megaradrp.processing.modeldesc.gaussboxtail). With all the fibers lit, a fit of
the profiles cannot tell the tail of a fiber from the light of the next one. At a gap between two
boxes, the side of the profile of the fiber next to the gap is dark: there the tail is measured.

In a block of a few columns around each gap, the rows are averaged over the columns (the traces
move much less than a pixel across the block) and the four fibers at each side of the gap are
fitted with GaussBoxTail profiles, with free amplitudes and centres (+-0.5 pixels from the trace),
a width and a tail fraction common to the four fibers of each side, and a constant background. The
length of the tail is fixed (TAIL_LEN), pointing to the centre of the slit on both sides of the gap.
The tail measured is the one on the side of the gap: that of the fiber below the gap in the lower
part of the slit, that of the fiber above the gap in the upper part.

The length is fixed because the gap does not tell it from the fraction: fitted freely, a long weak
tail and a short strong one give about the same chi2, and the fit goes from one to the other with
small changes of the image. Free fits prefer long tails, that take the diffuse light at the gap as
tail and remove too much light from the sky fibers next to bright objects.

The table of the tail has knots at those fibers, in bands of columns, and knots with no tail at
the ends of the central third of the slit, where the profiles are about symmetric (the ramp
describes there the core, not a tail).
"""

import logging

import numpy as np
from scipy.optimize import least_squares

from megaradrp.processing.modeldesc.gaussboxtail import gauss_box_tail_deriv, gauss_box_tail_model

_logger = logging.getLogger(__name__)

# columns at the centre of the bands, blocks of NCOL columns at these offsets from them
BAND_COLUMNS = (300, 800, 1300, 1800, 2300, 2800, 3300, 3800)
BLOCK_OFFSETS = (-25, 0, 25)
NCOL = 5
# fibers at each side of the gap in each fit
NSIDE = 4
# length of the tail (pixels). In the archive (sky fibers of the LCB next to bright objects, 21
# blocks of 12 VPHs, and the lab images with the cover) 7 pixels at both ends of the slit leaves the
# least light of the neighbour in the sky fiber: longer tails remove too much, 6 pixels too little at
# the lower end; the length that fits the gaps best does not change with temperature or focus.
TAIL_LEN = 7.0
# limits of the measures that are used. In a degenerate fit the core moves from the trace (the fit
# allows 0.5 pixels); the good fits stay within 0.1 pixels. A fraction of MAX_FRAC or more is a
# degenerate fit too: in the archive the fraction is 0.05-0.4.
MAX_SHIFT = 0.15
MAX_FRAC = 0.6
# median background of the fits relative to the peak of the fibers next to the gap above which the
# tail is not measured: the fit takes part of a high background as tail. In 120 archive flats the
# median background is 0.07 (p99 0.22), and 0.89 in a flat where the tail was wrong.
MAX_BACKGROUND = 0.3
# approximate noise of the reduced image (ADU): gain and readout variance, for the weights
GAIN, RON2 = 1.5, 4.0


def gap_fibers(tracemap):
    """Fibers f such that f and f + 1 are in different boxes, with NSIDE valid fibers of the same
    box at each side of the gap"""
    fibers = {f.fibid: f for f in tracemap.contents if f.valid}
    out = []
    for fibid in sorted(fibers):
        side = range(fibid - NSIDE + 1, fibid + NSIDE + 1)
        if not all(g in fibers for g in side):
            continue
        low = {fibers[g].boxid for g in range(fibid - NSIDE + 1, fibid + 1)}
        high = {fibers[g].boxid for g in range(fibid + 1, fibid + NSIDE + 1)}
        if len(low) == 1 and len(high) == 1 and low != high:
            out.append(fibid)
    return out


def gap_side(fibid, nfibers):
    """Side of the gap after fibid where the tail points to the gap, and the fiber of the knot

    In the lower third of the slit the fiber below the gap (its tail towards +y), in the upper third
    the fiber above the gap (towards -y); None in the central third, where there is no tail.
    """
    if fibid < nfibers / 3.0:
        return "below", fibid
    if fibid + 1 > 2 * nfibers / 3.0:
        return "above", fibid + 1
    return None


def _cut(data, fibers, fibid, x0):
    """Rows around the gap after fibid, averaged over NCOL columns from x0: distances of the rows to
    the trace of fibid, values, and the distances of the traces of the 2 NSIDE fibers"""
    xc = x0 + 0.5 * (NCOL - 1)
    yf = fibers[fibid].polynomial(xc)
    cen = {g: float(fibers[g].polynomial(xc) - yf) for g in range(fibid - NSIDE + 1, fibid + NSIDE + 1)}
    lo, hi = cen[fibid - NSIDE + 2] - 2, cen[fibid + NSIDE - 1] + 2
    rows = np.arange(int(np.floor(yf + lo)), int(np.ceil(yf + hi)) + 1)
    rows = rows[(rows >= 0) & (rows < data.shape[0])]
    return rows - yf, data[rows, x0 : x0 + NCOL].mean(axis=1), cen


def fit_gap(d, v, cen, tail_len):
    """Fit the fibers of both sides of a gap with the signed tail length `tail_len`; returns the width,
    tail fraction and tail length of the fibers below and above the gap, the shifts of the centres of
    the two fibers next to the gap, the reduced chi2 and the background relative to their peaks"""
    order = sorted(cen)
    nf = len(order)
    below = np.array([g in order[: nf // 2] for g in order])
    var = (RON2 + np.maximum(v, 0) / GAIN) / NCOL
    w = 1 / np.sqrt(var)
    xx = d[:, None]
    centres = np.array([cen[g] for g in order])
    length = np.full(nf, float(tail_len))

    def shapes(p):
        sb, fb, sa, fa = p[2 * nf : 2 * nf + 4]
        return np.where(below, sb, sa), np.where(below, fb, fa)

    def res(p):
        s, fr = shapes(p)
        m = gauss_box_tail_model(xx, p[:nf], centres + p[nf : 2 * nf], s, fr, length, 0.5).sum(axis=1)
        return (m + p[-1] - v) * w

    def jac(p):
        s, fr = shapes(p)
        da, dm, ds, dfr, _, _ = gauss_box_tail_deriv(xx, p[:nf], centres + p[nf : 2 * nf], s, fr, length, 0.5)
        J = np.zeros((d.size, p.size))
        J[:, :nf] = da
        J[:, nf : 2 * nf] = dm
        for k, sel in ((0, below), (2, ~below)):
            J[:, 2 * nf + k] = ds[:, sel].sum(axis=1)
            J[:, 2 * nf + k + 1] = dfr[:, sel].sum(axis=1)
        J[:, -1] = 1.0
        return J * w[:, None]

    a0 = [max(np.interp(c, d, v), 1.0) * 2.5 for c in centres]
    lob = np.r_[np.zeros(nf), -0.5 * np.ones(nf), 0.6, 0.0, 0.6, 0.0, -np.inf]
    hib = np.r_[np.full(nf, np.inf), 0.5 * np.ones(nf), 3.5, 0.95, 3.5, 0.95, np.inf]
    p0 = np.r_[a0, np.zeros(nf), 1.2, 0.2, 1.2, 0.2, max(v.min(), 0)]
    best = least_squares(res, p0, jac=jac, bounds=(lob, hib), x_scale="jac", max_nfev=500)
    p = best.x
    chi2 = float(2 * best.cost / max(d.size - p.size, 1))
    # the background relative to the peaks of the two fibers next to the gap
    peaks = [v[np.abs(d - centres[k] - p[nf + k]) < 1].max(initial=0.0) for k in (nf // 2 - 1, nf // 2)]
    peak = float(np.mean(peaks))
    return {
        "below": (float(p[2 * nf]), float(p[2 * nf + 1]), float(tail_len)),
        "above": (float(p[2 * nf + 2]), float(p[2 * nf + 3]), float(tail_len)),
        "shift_below": float(p[nf + nf // 2 - 1]),
        "shift_above": float(p[nf + nf // 2]),
        "chi2": chi2,
        "background": float(p[-1] / peak) if peak > 0 else float("inf"),
    }


def _fit_task(args):
    d, v, cen, tail_len, meta = args
    out = fit_gap(d, v, cen, tail_len)
    out.update(meta)
    return out


def measure_gaps(data, tracemap, band_columns=BAND_COLUMNS, tail_len=TAIL_LEN, pool=None):
    """Fit the gaps between boxes of the image in blocks around band_columns; list of dicts

    The gaps in the central third of the slit, with no tail, are not fitted. The tail has the length
    `tail_len` and points to the centre of the slit.
    """
    fibers = {f.fibid: f for f in tracemap.contents if f.valid}
    tasks = []
    for fibid in gap_fibers(tracemap):
        side = gap_side(fibid, tracemap.total_fibers)
        if side is None:
            continue
        signed_len = tail_len if side[0] == "below" else -tail_len
        group = range(fibid - NSIDE + 1, fibid + NSIDE + 1)
        for band in band_columns:
            for off in BLOCK_OFFSETS:
                x0 = band + off
                if x0 < 0 or x0 + NCOL > data.shape[1]:
                    continue
                if any(fibers[g].start > x0 or fibers[g].stop < x0 + NCOL for g in group):
                    continue
                # the cuts here: only the short vectors go to the processes
                d, v, cen = _cut(data, fibers, fibid, x0)
                tasks.append((d, v, cen, signed_len, {"fibid": fibid, "x0": x0, "band": band}))
    _logger.debug("fitting %d blocks at the gaps", len(tasks))
    if pool is None:
        return [_fit_task(t) for t in tasks]
    return pool.map(_fit_task, tasks)


def gap_background(measures):
    """Median background of the gap fits relative to the peak of the fibers next to the gap"""
    values = [m["background"] for m in measures if "background" in m]
    return float(np.median(values)) if values else 0.0


def tail_table(measures, nfibers, use_shift=False):
    """Table of the tail (fibers x columns) for GaussBoxTailModelDescription from measure_gaps

    The knots are the fibers next to the gaps on the side of the tail (gap_side); the central third
    has knots with no tail at its ends. In each band, the median of the blocks with a fraction below
    MAX_FRAC and whose centre stays near the trace (MAX_SHIFT). A knot without measures in a band
    takes the value interpolated in that band from the other knots of its third of the slit
    (constant beyond them); if none has it, from the other bands of the knot. Knots without measures
    are left out. If the background of the gaps is high (gap_background above MAX_BACKGROUND) no
    measure is used: the tail is zero.
    """
    split_low, split_high = nfibers / 3.0, 2 * nfibers / 3.0
    bands = sorted({m["band"] for m in measures})
    if gap_background(measures) > MAX_BACKGROUND:
        measures = []
    per_knot = {}
    for m in measures:
        side = gap_side(m["fibid"], nfibers)
        if side is None:
            continue
        name, knot = side
        per_knot.setdefault(knot, {"side": name, "bands": {}})
        _, frac, length = m[name]
        shift = m["shift_" + name]
        if frac >= MAX_FRAC or abs(shift) >= MAX_SHIFT:
            continue
        per_knot[knot]["bands"].setdefault(m["band"], []).append((frac, length, shift if use_shift else 0.0))
    # medians per knot and band, NaN where there are no measures
    knots = sorted(k for k, v in per_knot.items() if v["bands"])
    grid = np.full((len(knots), len(bands), 3), np.nan)
    for i, knot in enumerate(knots):
        for j, band in enumerate(bands):
            if band in per_knot[knot]["bands"]:
                grid[i, j] = np.median(np.array(per_knot[knot]["bands"][band]), axis=0)
    filled = grid.copy()
    sides = np.array([per_knot[k]["side"] for k in knots])
    # the missing bands, from the other knots of the same third in that band
    for side in ("below", "above"):
        rows = np.flatnonzero(sides == side)
        for j in range(len(bands)):
            have = rows[~np.isnan(grid[rows, j, 0])]
            if have.size == 0:
                continue
            for i in rows:
                if np.isnan(grid[i, j, 0]):
                    for k in range(3):
                        filled[i, j, k] = np.interp(knots[i], [knots[h] for h in have], grid[have, j, k])
    # and the bands that no knot of the third has, from the other bands of the knot
    for i in range(len(knots)):
        have = np.flatnonzero(~np.isnan(filled[i, :, 0]))
        for k in range(3):
            filled[i, :, k] = np.interp(bands, [bands[h] for h in have], filled[i, have, k])
    knots = list(knots)
    values = list(filled)
    for c in (int(np.floor(split_low)), int(np.ceil(split_high))):
        if c not in knots:
            knots.append(c)
            values.append(np.zeros((len(bands), 3)))
    order = np.argsort(knots)
    knots = [int(knots[i]) for i in order]
    grid = np.array([values[i] for i in order])
    return {
        "fibers": knots,
        "columns": [int(b) for b in bands],
        "tail_frac": np.round(grid[:, :, 0], 5).tolist(),
        "tail_len": np.round(grid[:, :, 1], 4).tolist(),
        "shift": np.round(grid[:, :, 2], 4).tolist(),
    }


def measure_tail_table(data, tracemap, band_columns=BAND_COLUMNS, use_shift=False, tail_len=TAIL_LEN, pool=None):
    """Measure the tail at the gaps of the image and build its table (see tail_table)"""
    measures = measure_gaps(data, tracemap, band_columns=band_columns, tail_len=tail_len, pool=pool)
    return tail_table(measures, tracemap.total_fibers, use_shift=use_shift), measures
