#
# Copyright 2026 Universidad Complutense de Madrid
#
# This file is part of Megara DRP
#
# SPDX-License-Identifier: GPL-3.0-or-later
# License-Filename: LICENSE.txt
#

"""Review and correct the masks of the cosmic rays

No method finds all the cosmic rays and nothing else. The number of masked pixels
shows if a mask is wrong as a whole, but not if there is a line of the target in it.
The script ``megaradrp-review_crmasks`` finds the marks that need a look, and changes
the masks after the review. It uses the masks of ``megaradrp-crmasks`` or of the recipe
``MegaraCrDetection`` (the extensions ``CRMASK1``, ``CRMASK2``...).

``megaradrp-review_crmasks report MASKS IMAGES`` writes:

``review_zones.ecsv``
    A table with the doubtful marks. The first ones are those over more light of the
    target, where a wrong mark matters more.
``review.pdf``
    The image, the others, their difference and the mask around each mark.
``review_1.reg``, ``review_2.reg``...
    The marks of each image as regions of ds9, in the coordinates of the raw image.

A mark is doubtful, where the target has signal, if:

``weak``
    Its excess is lower than the signal of the target in all its pixels. A cosmic ray is
    almost always over it in some of them. It can be the target, if its light is not the same
    in the exposures.
``repeated``
    The same pixels are marked in other image. The cosmic rays do not repeat their
    position.

A doubtful mark can be a cosmic ray, and the marks that are not in the table can be wrong.

``megaradrp-review_crmasks edit MASKS review_zones.ecsv`` writes the corrected masks. The marks
to be removed are given by their number in the table, with ``--remove``, or with the
region files, after they are edited and saved in ds9. In a region file:

- the mark of a region that is deleted is removed from the mask;
- the pixels of a new region (box, circle, ellipse, polygon or point) are masked;
- the pixels of a new region with the property *exclude* are removed from the mask.

A file that is not edited does not change the mask. To move or to resize the region of a
mark has no effect. The recipes use the corrected masks with ``method: meancr`` and
``crmasks``.
"""

import argparse
import dataclasses
import datetime
import logging
import pathlib
import re
import sys
import uuid

from astropy.io import fits
from astropy.table import Table
import numpy
from numina.exceptions import RecipeError
from scipy.ndimage import find_objects, label

import megaradrp.processing.cosmicrays as cosmicrays
from megaradrp.tools.crmasks import TILE_ROWS, add_calibration_arguments, load_images

_logger = logging.getLogger(__name__)

#: Minimum signal of the target in a doubtful mark, in electrons
MIN_SIGNAL = 100.0
#: Maximum excess of a weak mark, relative to the signal of the target
WEAK_EXCESS = 1.0
#: Pixels of a mark that are marked in other image, to be a repeated mark: this number, or half of them
REPEATED_PIXELS = 3
#: Columns of the prescan, and rows of the overscans that are between the two amplifiers in the raw images
PRESCAN_COLUMNS, OVERSCAN_ROWS = 50, 100
#: Pixels around a mark in the figures
FIGURE_MARGIN = 20
FIGURES_PER_PAGE = 4

_EIGHT = numpy.ones((3, 3), dtype=bool)
_TAG = re.compile(r"tag=\{zone (\d+)\}")
_REGION = re.compile(r"\s*([+-]?)\s*([a-z]+)\s*[\s(]([^)#]*)\)?")
# number of parameters of each shape, the angle is optional
_SHAPES = {"box": (4, 5), "circle": (3,), "ellipse": (4, 5), "point": (2,)}


@dataclasses.dataclass
class Zone:
    """A doubtful mark of a mask"""

    image: int  #: number of the image, from 1
    rows: slice  #: position in the trimmed image
    cols: slice
    row: int  #: pixel with the largest excess
    col: int
    npix: int
    signal: float  #: median signal of the target in its pixels, in electrons
    excess: float  #: maximum excess, relative to the signal of the target
    light: float  #: signal of the target in all its pixels, in electrons
    reasons: tuple


def to_raw(row, col, nrows):
    """Coordinates (x, y) in the raw image, with the FITS convention, of a pixel of the trimmed image"""
    return col + PRESCAN_COLUMNS + 1, row + 1 + (OVERSCAN_ROWS if row >= nrows // 2 else 0)


def from_raw(x, y, nrows):
    """Pixels of the trimmed image of some coordinates of the raw image, and which ones are in the trimmed image"""
    cols, rows = numpy.asarray(x) - PRESCAN_COLUMNS - 1, numpy.asarray(y) - 1
    half = nrows // 2
    good = (rows < half) | (rows >= half + OVERSCAN_ROWS)
    return numpy.where(rows < half, rows, rows - OVERSCAN_ROWS), cols, good


def scaled_images(arrays, gain1, gain2):
    """The images in electrons, scaled to the same level as in the detection of the cosmic rays"""
    nrows = arrays[0].shape[0]
    images = numpy.stack(arrays).astype("float32") * cosmicrays.row_gains(nrows, gain1, gain2)
    if len(images) == 1:
        return images
    limit = cosmicrays.row_values(nrows, cosmicrays.saturation_level(gain1), cosmicrays.saturation_level(gain2))
    for start in range(0, nrows, cosmicrays.BLOCK_ROWS):
        rows = slice(start, start + cosmicrays.BLOCK_ROWS)
        images[:, rows] /= cosmicrays.row_scales(images[:, rows], limit[rows])[0]
    return images


def target_signal(images, masks, idx):
    """Signal without cosmic rays of the image `idx`

    It is the mean of the other images without their masked pixels, or the minimum if all are
    masked. If there is only one image, its masked pixels are interpolated along the rows.
    """
    if len(images) == 1:
        signal, mask = images[0].copy(), masks[0]
        columns = numpy.arange(signal.shape[1])
        for row in numpy.flatnonzero(mask.any(axis=1) & ~mask.all(axis=1)):
            bad = mask[row]
            signal[row, bad] = numpy.interp(columns[bad], columns[~bad], signal[row, ~bad])
        return signal
    total = numpy.zeros_like(images[0])
    number = numpy.zeros(total.shape, dtype="int16")
    lowest = numpy.full_like(total, numpy.inf)
    for other in range(len(images)):
        if other != idx:
            total += numpy.where(masks[other], 0, images[other])
            number += ~masks[other]
            numpy.minimum(lowest, images[other], out=lowest)
    return numpy.where(number > 0, total / numpy.maximum(number, 1), lowest)


def doubtful_zones(images, masks):
    """Find the marks of the masks that need a review

    Parameters
    ----------
    images : numpy.ndarray
        The images in electrons, scaled to the same level, with shape (nimages, nrows, ncols).
    masks : numpy.ndarray of bool
        The masks of the images.

    Returns
    -------
    list of Zone
        In decreasing order of the light of the target in them.
    """
    zones = []
    number = numpy.count_nonzero(masks, axis=0)
    for idx, (image, mask) in enumerate(zip(images, masks)):
        signal = target_signal(images, masks, idx)
        labels, _ = label(mask, structure=_EIGHT)
        for mark, box in enumerate(find_objects(labels), 1):
            pixels = labels[box] == mark
            values = signal[box][pixels]
            median = numpy.median(values)
            if median < MIN_SIGNAL:
                continue
            excess = (image[box][pixels] - values) / numpy.maximum(values, MIN_SIGNAL)
            repeated = numpy.count_nonzero(number[box][pixels] > 1)
            reasons = []
            if excess.max() < WEAK_EXCESS:
                reasons.append("weak")
            if repeated >= REPEATED_PIXELS or (len(values) > 1 and 2 * repeated >= len(values)):
                reasons.append("repeated")
            if reasons:
                rows, cols = numpy.nonzero(pixels)
                top = excess.argmax()
                zones.append(
                    Zone(
                        image=idx + 1,
                        rows=box[0],
                        cols=box[1],
                        row=int(box[0].start + rows[top]),
                        col=int(box[1].start + cols[top]),
                        npix=len(values),
                        signal=float(median),
                        excess=float(excess[top]),
                        light=float(numpy.clip(values, 0, None).sum()),
                        reasons=tuple(reasons),
                    )
                )
    return sorted(zones, key=lambda zone: -zone.light)


def zones_to_table(zones, nrows, masks_id):
    """Table of the zones, their number is the position in the list, from 1"""
    rows = []
    for number, zone in enumerate(zones, 1):
        x, y = to_raw(zone.row, zone.col, nrows)
        reasons = ",".join(zone.reasons)
        rows.append((number, zone.image, x, y, zone.npix, round(zone.signal), round(zone.excess, 2), reasons))
    names = ("zone", "image", "x", "y", "npix", "signal", "excess", "reasons")
    table = Table(rows=rows or None, names=names, dtype=(int, int, int, int, int, int, float, str))
    table["x"].description = table["y"].description = "pixel with the largest excess, in the raw image (FITS)"
    table["signal"].unit = "electron"
    table["signal"].description = "median signal of the target"
    table["excess"].description = "largest excess, relative to the signal of the target"
    table.meta["masks"] = masks_id
    return table


def write_regions(path, zones, image, nrows):
    """Regions of ds9 of the zones of an image, in the coordinates of the raw image"""
    with open(path, "w") as fd:
        fd.write("# Region file format: DS9 version 4.1\n")
        fd.write("global color=red width=1 select=1 edit=1 move=1 delete=1 include=1\nimage\n")
        for number, zone in enumerate(zones, 1):
            if zone.image != image:
                continue
            x1, y1 = to_raw(zone.rows.start, zone.cols.start, nrows)
            x2, y2 = to_raw(zone.rows.stop - 1, zone.cols.stop - 1, nrows)
            # one pixel around the mark
            shape = f"box({(x1 + x2) / 2},{(y1 + y2) / 2},{x2 - x1 + 3},{y2 - y1 + 3},0)"
            color = "magenta" if "repeated" in zone.reasons else "red"
            fd.write(f"{shape} # color={color} text={{{number}}} tag={{zone {number}}}\n")


def _inside(shape, values, x, y):
    """Pixels inside a region"""
    if shape == "polygon":
        inside = numpy.zeros(x.shape, dtype=bool)
        xs, ys = values[::2], values[1::2]
        for x1, y1, x2, y2 in zip(xs, ys, numpy.roll(xs, -1), numpy.roll(ys, -1)):
            if y1 != y2:
                inside ^= ((y1 > y) != (y2 > y)) & (x < (x2 - x1) * (y - y1) / (y2 - y1) + x1)
        return inside
    dx, dy = x - values[0], y - values[1]
    if shape == "circle":
        return numpy.hypot(dx, dy) <= values[2]
    angle = numpy.deg2rad(values[4]) if len(values) > 4 else 0.0
    along = dx * numpy.cos(angle) + dy * numpy.sin(angle)
    across = dy * numpy.cos(angle) - dx * numpy.sin(angle)
    if shape == "box":
        return (abs(along) <= values[2] / 2) & (abs(across) <= values[3] / 2)
    return numpy.hypot(along / max(values[2], 1e-3), across / max(values[3], 1e-3)) <= 1


def region_pixels(shape, values, dshape):
    """Rows and columns of the trimmed image of the pixels of a region of the raw image

    A pixel is in the region if its centre is inside. A region without any centre has the
    pixel where its first point is.
    """
    points = numpy.reshape(values, (-1, 2)) if shape == "polygon" else numpy.array([values[:2]])
    size = (
        0 if shape in ("polygon", "point") else numpy.hypot(values[2], values[-1] if shape == "circle" else values[3])
    )
    ranges = []
    for axis, limit in ((0, dshape[1] + 2 * PRESCAN_COLUMNS), (1, dshape[0] + OVERSCAN_ROWS)):
        first = max(int(numpy.floor(points[:, axis].min() - size)), 1)
        last = min(int(numpy.ceil(points[:, axis].max() + size)), limit)
        ranges.append(numpy.arange(first, last + 1))
    x, y = (array.ravel() for array in numpy.meshgrid(*ranges))
    inside = numpy.zeros(0, dtype=bool) if shape == "point" else _inside(shape, values, x, y)
    if inside.any():
        x, y = x[inside], y[inside]
    else:
        x, y = (numpy.array([int(numpy.floor(value + 0.5))]) for value in points[0])
    rows, cols, good = from_raw(x, y, dshape[0])
    good &= (rows >= 0) & (rows < dshape[0]) & (cols >= 0) & (cols < dshape[1])
    return rows[good], cols[good]


def read_regions(path):
    """Read a region file saved by ds9

    Returns
    -------
    zones : set of int
        Numbers of the zones that are in the file.
    added : list of tuple
        The new regions: if their pixels are masked or not, their shape and their parameters.

    Raises
    ------
    ValueError
        If the coordinates are not of the image, or a shape is not supported.
    """
    zones, added = set(), []
    for line in pathlib.Path(path).read_text().splitlines():
        if line.strip().startswith(("#", "global")):
            continue
        definition, _, properties = line.partition("#")
        tag = _TAG.search(properties)
        if tag:
            zones.add(int(tag.group(1)))
            continue
        for item in definition.split(";"):
            item = item.strip().lower()
            if item in ("", "image", "physical"):
                continue
            match = _REGION.fullmatch(item)
            if match is None:
                raise ValueError(f"{path}: the regions must be in image coordinates, found '{item}'")
            sign, shape, text = match.groups()
            try:
                values = [float(value) for value in re.split(r"[\s,]+", text.strip())]
            except ValueError:
                raise ValueError(f"{path}: the regions must be in image coordinates, found '{item}'") from None
            polygon = shape == "polygon" and len(values) >= 6 and len(values) % 2 == 0
            if not polygon and len(values) not in _SHAPES.get(shape, ()):
                raise ValueError(f"{path}: region not supported, '{item}'")
            added.append((sign != "-", shape, values))
    return zones, added


def mask_extensions(hdul, path):
    """Extensions of the masks of each image"""
    masks = []
    while f"CRMASK{len(masks) + 1}" in hdul:
        masks.append(hdul[f"CRMASK{len(masks) + 1}"])
    if not masks:
        raise ValueError(f"{path} does not have the masks of each image, CRMASK1, CRMASK2...")
    return masks


def sort_images(paths, extensions):
    """The images in the order of their masks, by their UUID"""
    if len(paths) != len(extensions):
        raise ValueError(f"there are {len(extensions)} masks and {len(paths)} images")
    expected = [hdu.header.get("IMGUUID") for hdu in extensions]
    if None in expected:
        _logger.warning("the masks do not have the UUID of their images, the order of the images is used")
        return list(paths)
    found = {fits.getheader(path).get("UUID"): path for path in paths}
    for name, value in zip([hdu.name for hdu in extensions], expected):
        if value not in found:
            raise ValueError(f"the image of {name}, with UUID {value}, is not in the images")
    return [found[value] for value in expected]


def plot_zones(path, zones, images, masks, maximum):
    """PDF file with the first `maximum` zones"""
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.colors import ListedColormap
    from matplotlib.figure import Figure

    nrows, ncols = images[0].shape
    titles = ["image", "others" if len(images) > 1 else "without the marks", "difference", "mask"]
    colors = ListedColormap(["white", "tab:blue", "tab:orange", "tab:red"])
    shown = list(enumerate(zones[:maximum], 1))
    with PdfPages(path) as pdf:
        for start in range(0, len(shown), FIGURES_PER_PAGE):
            fig = Figure(figsize=(11, 2.9 * FIGURES_PER_PAGE), dpi=100)
            axes = fig.subplots(FIGURES_PER_PAGE, 4)
            fig.subplots_adjust(left=0.05, right=0.98, bottom=0.03, top=0.94, wspace=0.18, hspace=0.18)
            for line in axes[len(shown) - start :]:
                for ax in line:
                    ax.set_axis_off()
            for line, (number, zone) in zip(axes, shown[start : start + FIGURES_PER_PAGE]):
                idx = zone.image - 1
                half = FIGURE_MARGIN + max(zone.rows.stop - zone.rows.start, zone.cols.stop - zone.cols.start) // 2
                row, col = (zone.rows.start + zone.rows.stop) // 2, (zone.cols.start + zone.cols.stop) // 2
                rows = slice(max(row - half, 0), min(row + half + 1, nrows))
                cols = slice(max(col - half, 0), min(col + half + 1, ncols))
                image = images[idx][rows, cols]
                signal = target_signal(images[:, rows, cols], masks[:, rows, cols], idx)
                top = max(numpy.percentile(signal, 99.5), MIN_SIGNAL)
                # the marks of this image, the ones of others, and both
                own = masks[idx][rows, cols]
                other = numpy.delete(masks[:, rows, cols], idx, axis=0).any(axis=0)
                x, y = to_raw(rows.start, cols.start, nrows)
                extent = (x - 0.5, x + image.shape[1] - 0.5, y - 0.5, y + image.shape[0] - 0.5)
                panels = [
                    (image, "gray_r", -0.02 * top, top),
                    (signal, "gray_r", -0.02 * top, top),
                    (image - signal, "RdBu_r", -0.2 * top, 0.2 * top),
                    (own + 2 * other, colors, 0, 3),
                ]
                for ax, title, (data, cmap, vmin, vmax) in zip(line, titles, panels):
                    ax.imshow(
                        data, cmap=cmap, vmin=vmin, vmax=vmax, origin="lower", extent=extent, interpolation="nearest"
                    )
                    ax.set_title(title, fontsize=8)
                    ax.tick_params(labelsize=6)
                    ax.locator_params(nbins=4)
                line[0].set_title(f"zone {number}, image {zone.image}", fontsize=8)
                line[2].set_title(f"difference, ±{0.2 * top:.0f} e-", fontsize=8)
                line[3].set_title(f"{' and '.join(zone.reasons)}, {zone.npix} pixels", fontsize=8)
            fig.suptitle(
                "Mask: blue, this image; orange, other image; red, both. Coordinates of the raw image", fontsize=8
            )
            pdf.savefig(fig)


def report(masks_path, images_paths, prefix="review", maximum=40, overwrite=False, **calibrations):
    """Write the table, the figures and the regions of the doubtful marks

    There are not figures if there are not doubtful marks.

    Returns
    -------
    zones : list of Zone
    numbers : list of int
        Masked pixels of each image.

    Raises
    ------
    ValueError
        If the images are not the ones of the masks, or the output exists and `overwrite` is False.
    """
    with fits.open(masks_path) as hdul:
        extensions = mask_extensions(hdul, masks_path)
        outputs = [f"{prefix}_zones.ecsv", f"{prefix}.pdf"]
        outputs += [f"{prefix}_{image}.reg" for image in range(1, len(extensions) + 1)]
        for output in map(pathlib.Path, outputs):
            # the regions can be edited
            if output.exists() and not overwrite:
                raise ValueError(f"{output} exists, use --overwrite to replace it")
        paths = sort_images(images_paths, extensions)
        masks = numpy.stack([hdu.data > 0 for hdu in extensions])
        masks_id = hdul[0].header.get("UUID", pathlib.Path(masks_path).name)
    _, arrays, gains, _ = load_images(paths, **calibrations)
    if arrays[0].shape != masks.shape[1:]:
        raise ValueError(f"the shape of the masks is {masks.shape[1:]}, the one of the images {arrays[0].shape}")
    images = scaled_images(arrays, *gains)
    zones = doubtful_zones(images, masks)
    nrows = masks.shape[1]
    for output in outputs:
        pathlib.Path(output).unlink(missing_ok=True)
    zones_to_table(zones, nrows, masks_id).write(f"{prefix}_zones.ecsv", format="ascii.ecsv", overwrite=True)
    for image in range(1, len(masks) + 1):
        write_regions(f"{prefix}_{image}.reg", zones, image, nrows)
    if zones:
        plot_zones(f"{prefix}.pdf", zones, images, masks, maximum)
    return zones, numpy.count_nonzero(masks, axis=(1, 2)).tolist()


def edit(masks_path, table_path, remove=(), regions=None):
    """Correct the masks after their review

    Parameters
    ----------
    masks_path, table_path : str or pathlib.Path
        The masks and the table of their doubtful marks.
    remove : list of int, optional
        Numbers of the zones whose marks are removed.
    regions : dict, optional
        Region file of each image, by the number of the image. The images that are not here only
        change by `remove`.

    Returns
    -------
    hdul : astropy.io.fits.HDUList
        The corrected masks.
    changes : list of str
        A summary of the changes of each image.

    Raises
    ------
    ValueError
        If the table is of other masks, or a zone or an image does not exist.
    """
    table = Table.read(table_path, format="ascii.ecsv")
    zones = {int(row["zone"]): row for row in table}
    unknown = sorted(set(remove) - set(zones))
    if unknown:
        raise ValueError(f"these zones are not in {table_path}: {unknown}")
    regions = dict(regions or {})
    changes = []
    with fits.open(masks_path) as original:
        masks_id = original[0].header.get("UUID", pathlib.Path(masks_path).name)
        if table.meta.get("masks") != masks_id:
            raise ValueError(f"{table_path} is not the table of {masks_path}")
        extensions = mask_extensions(original, masks_path)
        unknown = sorted(set(regions) - set(range(1, len(extensions) + 1)))
        if unknown:
            raise ValueError(f"there are {len(extensions)} masks, there is not an image {unknown[0]}")
        hdul = fits.HDUList([fits.PrimaryHDU(header=original[0].header)])
        hdul.extend(hdu.copy() for hdu in original[1:] if hdu not in extensions)
        for image, old in enumerate(extensions, 1):
            mask = old.data > 0
            dshape = mask.shape
            own = {number for number, row in zones.items() if row["image"] == image}
            deleted, added = own & set(remove), []
            if image in regions:
                kept, added = read_regions(regions[image])
                if kept - own:
                    raise ValueError(f"{regions[image]} has zones that are not of the image {image}")
                if own and not kept:
                    _logger.warning(
                        "%s does not have any zone: all the doubtful marks of the image %d are removed",
                        regions[image],
                        image,
                    )
                deleted |= own - kept
            labels, _ = label(mask, structure=_EIGHT)
            for number in deleted:
                row, col, _ = from_raw(zones[number]["x"], zones[number]["y"], dshape[0])
                mask[labels == labels[row, col]] = False
            for include, shape, values in added:
                mask[region_pixels(shape, values, dshape)] = include
            text = f"image {image}: {len(deleted)} marks removed, {len(added)} new regions"
            new = fits.CompImageHDU(
                mask.astype("uint8"),
                header=old.header,
                compression_type="GZIP_1",
                tile_shape=(TILE_ROWS, dshape[1]),
            )
            if deleted or added:
                before, after = int(numpy.count_nonzero(old.data)), int(numpy.count_nonzero(mask))
                new.header["CRNPIX"] = (after, "Pixels with cosmic rays")
                text += f", {before} -> {after} pixels"
            hdul.insert(image, new)
            changes.append(text)
    header = hdul[0].header
    header["CRPARENT"] = (masks_id, "Masks before their review")
    header["UUID"] = str(uuid.uuid4())
    now = datetime.datetime.now(datetime.UTC).isoformat()
    header["HISTORY"] = f"Masks reviewed with megaradrp-review_crmasks at {now}"
    for text in changes:
        header["HISTORY"] = f"Review of the {text}"
    return hdul, changes


def _run_report(args):
    zones, numbers = report(
        args.masks,
        args.images,
        prefix=args.prefix,
        maximum=args.max_figures,
        overwrite=args.overwrite,
        master_bpm=args.bpm,
        master_bias=args.bias,
        master_slitflat=args.slitflat,
    )
    for image, number in enumerate(numbers, 1):
        own = [zone for zone in zones if zone.image == image]
        counts = ", ".join(f"{sum(name in zone.reasons for zone in own)} {name}" for name in ("weak", "repeated"))
        print(f"image {image}: {number} masked pixels, {len(own)} doubtful marks ({counts})")
    if len(zones) > args.max_figures:
        print(f"{args.prefix}.pdf only has the first {args.max_figures} of {len(zones)} marks, see --max-figures")


def _run_edit(args, parser):
    if pathlib.Path(args.output).exists() and not args.overwrite:
        parser.error(f"{args.output} exists, use --overwrite to replace it")
    regions = {}
    for image, path in args.regions:
        if not image.isdigit():
            parser.error(f"--regions needs the number of the image and its file, got '{image}'")
        regions[int(image)] = path
    hdul, changes = edit(args.masks, args.table, remove=args.remove, regions=regions)
    hdul.writeto(args.output, overwrite=args.overwrite)
    print("\n".join(changes))


def main(args=None):
    parser = argparse.ArgumentParser(description="Review and correct the masks of the cosmic rays")
    commands = parser.add_subparsers(dest="command", required=True)

    sub = commands.add_parser("report", help="find the doubtful marks: a table, a PDF and regions of ds9")
    sub.add_argument("masks", help="FITS file with the masks, of megaradrp-crmasks or MegaraCrDetection")
    sub.add_argument("images", nargs="+", help="raw FITS images of the masks")
    sub.add_argument("--prefix", default="review", help="start of the names of the output files (default: %(default)s)")
    sub.add_argument("--max-figures", type=int, default=40, help="marks in the PDF (default: %(default)s)")
    sub.add_argument("--overwrite", action="store_true", help="overwrite the output files, also the edited regions")
    add_calibration_arguments(sub)

    sub = commands.add_parser("edit", help="correct the masks with the result of the review")
    sub.add_argument("masks", help="FITS file with the masks")
    sub.add_argument("table", help="table of the doubtful marks, written by 'report'")
    sub.add_argument("--remove", type=int, nargs="+", default=[], metavar="ZONE", help="marks that are removed")
    sub.add_argument(
        "--regions",
        nargs=2,
        action="append",
        default=[],
        metavar=("IMAGE", "FILE"),
        help="number of an image and its region file, saved by ds9; it can be repeated",
    )
    sub.add_argument("-o", "--output", default="crmasks_reviewed.fits", help="corrected masks (default: %(default)s)")
    sub.add_argument("--overwrite", action="store_true", help="overwrite the output if it exists")
    args = parser.parse_args(args)

    logging.basicConfig(level=logging.WARNING, format="%(levelname)s: %(message)s")
    try:
        if args.command == "report":
            _run_report(args)
        else:
            _run_edit(args, parser)
    except (OSError, ValueError, RecipeError) as error:
        print(f"{parser.prog}: error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
