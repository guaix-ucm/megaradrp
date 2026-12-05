"""The tail measured at the gaps between boxes (tailgaps) and the auto tail of gaussboxtail"""

import numpy as np
import pytest

from megaradrp.processing.modeldesc.base import ModelDescription
from megaradrp.processing.modeldesc.gaussboxtail import GaussBoxTail, GaussBoxTailModelDescription
from megaradrp.processing.tailgaps import MAX_BACKGROUND, gap_background, gap_fibers, measure_tail_table, tail_table
from megaradrp.products.tracemap import GeometricTrace, TraceMap

NBOX, PER_BOX = 6, 8
NFIB = NBOX * PER_BOX
PITCH, GAP = 5.83, 6.0
NX = 600
BANDS = (150, 450)
SLOPE = 0.002
# tail in the lower and upper thirds of the slit, none in the centre
LOW_TAIL, HIGH_TAIL = (0.25, 5.0), (0.2, -4.0)


def _tail(fibid):
    if fibid <= NFIB // 3:
        return LOW_TAIL
    if fibid > 2 * NFIB // 3:
        return HIGH_TAIL
    return 0.0, 0.0


def _slit(seed=5):
    """Image of NBOX boxes of PER_BOX fibers with the tail, and its trace map"""
    rng = np.random.default_rng(seed)
    y0 = 20 + PITCH * np.arange(NFIB) + GAP * (np.arange(NFIB) // PER_BOX)
    ny = int(y0[-1]) + 25
    rows = np.arange(ny, dtype=float)[:, None]
    xs = np.arange(NX)
    data = np.full((ny, NX), 10.0)
    tracemap = TraceMap()
    tracemap.total_fibers = NFIB
    for k, y in enumerate(y0):
        fibid = k + 1
        coef = [y - SLOPE * NX / 2, SLOPE]
        frac, length = _tail(fibid)
        mean = coef[0] + coef[1] * xs[None, :]
        win = slice(max(int(y) - 30, 0), int(y) + 30)
        data[win] += GaussBoxTail.evaluate(rows[win], rng.uniform(2500, 3500), mean, 1.2, frac, length, 0.5)
        tracemap.contents.append(GeometricTrace(fibid, k // PER_BOX + 1, 0, NX - 1, fitparms=coef))
    data += rng.normal(0, np.sqrt(4.0 + data / 1.5))
    return data, tracemap


@pytest.fixture(scope="module")
def slit():
    return _slit()


def test_gap_fibers(slit):
    _, tracemap = slit
    assert gap_fibers(tracemap) == [8, 16, 24, 32, 40]
    # a gap needs NSIDE valid fibers of the same box at each side
    tracemap.contents[10].fitparms = []
    try:
        assert gap_fibers(tracemap) == [16, 24, 32, 40]
    finally:
        tracemap.contents[10].fitparms = [1.0]


def test_measure_tail_table(slit):
    data, tracemap = slit
    table, measures = measure_tail_table(data, tracemap, band_columns=BANDS)
    # the gaps of the centre, 16 and 24, are not fitted
    assert len(measures) == 3 * len(BANDS) * 3
    # knots at the fiber next to the gap on the side of the tail, and no tail at the ends of the centre
    assert table["fibers"] == [8, 16, 32, 33, 41]
    assert table["columns"] == list(BANDS)
    frac, length = np.array(table["tail_frac"]), np.array(table["tail_len"])
    assert np.allclose(frac[[1, 2]], 0) and np.allclose(length[[1, 2]], 0)
    assert np.allclose(frac[0], LOW_TAIL[0], atol=0.05)
    assert np.allclose(length[0], LOW_TAIL[1], atol=1.0)
    assert np.allclose(frac[3:], HIGH_TAIL[0], atol=0.05)
    assert np.allclose(length[3:], HIGH_TAIL[1], atol=1.0)
    assert np.all(np.array(table["shift"]) == 0)
    # the background of the image (10 ADU) relative to the peaks of the fibers
    assert all(0 < m["background"] < 0.02 for m in measures)
    assert gap_background(measures) < MAX_BACKGROUND


def _measure(fibid, band, below, above, shift=0.0):
    return {"fibid": fibid, "band": band, "below": below, "above": above, "shift_below": shift, "shift_above": shift}


def test_tail_table_selection():
    measures = [
        # lower third: the tail of the fiber below the gap, towards it
        _measure(10, 100, (1.2, 0.3, 4.0), (1.2, 0.0, 0.0)),
        _measure(10, 300, (1.2, 0.1, 3.5), (1.2, 0.0, 0.0)),
        _measure(30, 100, (1.2, 0.2, 5.0), (1.2, 0.0, 0.0)),
        # not used: a tail away from the gap, a centre far from the trace, a fraction at the bound and a
        # short tail; the knot is left out
        _measure(20, 100, (1.2, 0.3, -4.0), (1.2, 0.0, 0.0)),
        _measure(20, 300, (1.2, 0.3, 4.0), (1.2, 0.0, 0.0), shift=0.2),
        _measure(20, 300, (1.2, 0.65, 4.0), (1.2, 0.0, 0.0)),
        _measure(20, 300, (1.2, 0.3, 2.0), (1.2, 0.0, 0.0)),
        # the centre is not measured
        _measure(50, 100, (1.2, 0.3, 4.0), (1.2, 0.3, -4.0)),
        # upper third: the knot is the fiber above the gap
        _measure(80, 100, (1.2, 0.0, 0.0), (1.2, 0.25, -3.5), shift=0.1),
        _measure(80, 500, (1.2, 0.0, 0.0), (1.2, 0.3, -5.0), shift=0.1),
        _measure(90, 300, (1.2, 0.0, 0.0), (1.2, 0.2, -4.0), shift=0.12),
        _measure(90, 100, (1.2, 0.0, 0.0), (1.2, 0.1, -1.0), shift=0.1),
    ]
    table = tail_table(measures, 100, use_shift=True)
    assert table["fibers"] == [10, 30, 33, 67, 81, 91]
    assert table["columns"] == [100, 300, 500]
    # a band without measures takes the value of the other knots of the third in that band, or if
    # none has it, of the other bands of the knot
    assert table["tail_frac"] == [
        [0.3, 0.1, 0.1],
        [0.2, 0.1, 0.1],
        [0, 0, 0],
        [0, 0, 0],
        [0.25, 0.2, 0.3],
        [0.25, 0.2, 0.3],
    ]
    assert table["tail_len"] == [[4, 3.5, 3.5], [5, 3.5, 3.5], [0, 0, 0], [0, 0, 0], [-3.5, -4, -5], [-3.5, -4, -5]]
    assert table["shift"][4] == [0.1, 0.12, 0.1]
    assert tail_table(measures, 100)["shift"][4] == [0, 0, 0]


def test_tail_table_high_background():
    measures = [
        _measure(10, 100, (1.2, 0.3, 4.0), (1.2, 0.0, 0.0)),
        _measure(80, 100, (1.2, 0.0, 0.0), (1.2, 0.2, -4.0)),
    ]
    assert gap_background(measures) == 0.0
    assert tail_table(measures, 100)["fibers"] == [10, 33, 67, 81]
    # with a high background between the boxes no measure is used: only the knots with no tail
    for m in measures:
        m["background"] = 0.5
    assert gap_background(measures) == 0.5
    table = tail_table(measures, 100)
    assert table["fibers"] == [33, 67]
    assert np.all(np.array(table["tail_frac"]) == 0)


def test_tail_grid():
    table = {
        "fibers": [1, 101],
        "columns": [100, 300],
        "tail_frac": [[0.2, 0.4], [0.0, 0.0]],
        "tail_len": [[4.0, 6.0], [0.0, 0.0]],
    }
    desc = GaussBoxTailModelDescription(tail=table)
    assert desc.tail_of(51, 200) == pytest.approx((0.15, 2.5, 0.0))
    # constant beyond the knots
    assert desc.tail_of(1, 0) == pytest.approx((0.2, 4.0, 0.0))
    assert desc.tail_of(1, 500) == pytest.approx((0.4, 6.0, 0.0))
    with pytest.raises(ValueError, match="col is needed"):
        desc.tail_of(51)
    current = desc.init_values_per_profile(np.ones(4112), [100.0], [1], col=300)
    assert current[1]["tail_frac"] == pytest.approx(0.4)
    bad = dict(table, tail_len=[[4.0], [0.0]])
    with pytest.raises(ValueError, match="a row per fiber"):
        GaussBoxTailModelDescription(tail=bad)
    with pytest.raises(ValueError, match="columns"):
        GaussBoxTailModelDescription(tail=dict(table, columns=[300, 100]))


def test_auto_tail(slit):
    data, tracemap = slit
    with pytest.raises(ValueError):
        GaussBoxTailModelDescription(tail="other")
    desc = GaussBoxTailModelDescription(tail="auto", tail_bands=BANDS)
    assert desc.smooth_params == ("stddev",)
    assert desc.params_fixed({}, 1, 0)["tail_len"]
    with pytest.raises(ValueError, match="prepare"):
        desc.init_values_per_profile(np.ones(400), [100.0], [1], col=150)
    table = desc.prepare(data, tracemap)
    assert table["fibers"] == [8, 16, 32, 33, 41]
    frac, length, shift = desc.tail_of(4, 150)
    assert frac == pytest.approx(LOW_TAIL[0], abs=0.05)
    assert length == pytest.approx(LOW_TAIL[1], abs=1.0)
    assert desc.tail_of(24, 450) == (0.0, 0.0, 0.0)


def test_auto_tail_high_background(slit, caplog):
    data, tracemap = slit
    desc = GaussBoxTailModelDescription(tail="auto", tail_bands=BANDS)
    # a pedestal of about the peak of the fibers
    with caplog.at_level("WARNING"):
        table = desc.prepare(data + 3000.0, tracemap)
    assert "the tail is not measured" in caplog.text
    assert np.all(np.array(table["tail_frac"]) == 0)
    assert desc.tail_of(4, 150) == (0.0, 0.0, 0.0)


def test_prepare_does_nothing_by_default(slit):
    data, tracemap = slit
    assert GaussBoxTailModelDescription().prepare(data, tracemap) is None
    assert ModelDescription.prepare(None, data, tracemap) is None
