"""
Global fitting of 2D peaks through the planes of a pseudo-3D spectrum
(relaxation series or CPMG relaxation dispersion).

The position and linewidths of each peak are the same in every plane and are
fitted globally, only the intensity of each peak changes from plane to plane.
"""

import os
import re
import datetime
import warnings
import copy

import sys
import json
import glob
import shutil
import subprocess
import threading
import importlib

import numpy as np
import wx
import wx.grid as gridlib
import matplotlib

matplotlib.use("wxAgg")
from matplotlib.backends.backend_wxagg import FigureCanvasWxAgg as FigCanvas
from matplotlib.backends.backend_wxagg import (
    NavigationToolbar2WxAgg as NavigationToolbar,
)
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
import matplotlib.patches as patches
from scipy.optimize import least_squares, curve_fit

from SpinExplorer.SpinView.UI_objects.UI_tools import FloatSlider
from SpinExplorer.SpinView.Peaks.peaks import (
    pick_peaks,
    find_pick_thresholds,
    find_axis_column_label,
)


# Full width at half maximum of a Gaussian in units of its standard deviation
FWHM_FACTOR = 2 * np.sqrt(2 * np.log(2))

# Peaks closer than this (in units of their linewidth sigma) are fitted together
CLUSTER_DISTANCE = 5.0

# Each cluster is fitted over its peaks +/- this many sigma
REGION_MARGIN = 2.0

RELAXATION = "Relaxation (exponential decay)"
CPMG = "CPMG relaxation dispersion"
HETNOE = "Heteronuclear NOE"
ANALYSIS_MODES = [RELAXATION, CPMG, HETNOE]

# Units which may follow a value in a delay list (e.g. a Bruker vdlist)
VALUE_UNITS = {"": 1.0, "s": 1.0, "m": 1e-3, "ms": 1e-3, "u": 1e-6, "us": 1e-6}

# How the delays of a relaxation series are given
DELAY_INPUT = "Delay list"
COUNTER_INPUT = "Counter list \u00d7 loop duration"

# Units the loop duration can be given in, with their size in seconds
LOOP_UNITS = [("s", 1.0), ("ms", 1e-3), ("\u00b5s", 1e-6)]

# How many changes to the peaks can be undone
MAX_UNDO = 50


class FitCancelled(Exception):
    """Raised when the user stops a fit from the progress dialog."""


# --------------------------------------------------------------------------- #
# Small helpers
# --------------------------------------------------------------------------- #


def parse_value_list(text):
    """
    The numbers in a list of delays or CPMG frequencies. They can be separated
    by commas, semicolons, spaces or new lines, and may carry a unit (s, ms, m,
    us, u) as in a Bruker vdlist. Anything after a # on a line is ignored.
    """
    lines = [line.split("#")[0] for line in str(text).splitlines()]
    values = []
    for token in re.split(r"[\s,;]+", " ".join(lines).strip()):
        if token == "":
            continue
        match = re.fullmatch(
            r"([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)([a-zA-Z]*)", token
        )
        if match is None:
            raise ValueError("'{}' is not a number".format(token))
        unit = match.group(2).lower()
        if unit not in VALUE_UNITS:
            raise ValueError("'{}' has a unit which is not understood".format(token))
        values.append(float(match.group(1)) * VALUE_UNITS[unit])

    return np.array(values, dtype=float)

def parse_counter_list(text):
    """
    The whole numbers of a counter list (e.g. a Bruker vclist), separated by
    commas, semicolons, spaces or new lines. Anything after a # on a line is
    ignored. Each counter is the number of times the relaxation loop is run.
    """
    lines = [line.split("#")[0] for line in str(text).splitlines()]
    counters = []
    for token in re.split(r"[\s,;]+", " ".join(lines).strip()):
        if token == "":
            continue
        try:
            value = float(token)
        except ValueError:
            raise ValueError("'{}' is not a whole number".format(token))
        if not np.isfinite(value) or value < 0 or not value.is_integer():
            raise ValueError("'{}' is not a whole number of loops".format(token))
        counters.append(int(value))

    return np.array(counters, dtype=int)


def format_number(value, digits=4):
    try:
        value = float(value)
    except (TypeError, ValueError):
        return "nan"
    if not np.isfinite(value):
        return "nan"
    return "{:.{}g}".format(value, digits)


def format_with_error(value, error):
    return "{} \u00b1 {}".format(format_number(value), format_number(error, 2))


def safe_file_name(name):
    return re.sub(r"[^\w.\-]+", "_", str(name)) or "peak"


def navigation_active(toolbar):
    """Whether the pan or zoom tool of a matplotlib toolbar is on."""
    return str(getattr(toolbar, "mode", "")).lower() not in ["", "none"]

# Formats the plots are saved in, each into a folder of its own
PLOT_FORMATS = ["png", "pdf", "svg"]


def turn_off_navigation(toolbar):
    """Turn off the pan or zoom tool of a matplotlib toolbar, if one is on."""
    mode = str(getattr(toolbar, "mode", "")).lower()
    try:
        if "pan" in mode:
            toolbar.pan()
        elif "zoom" in mode:
            toolbar.zoom()
    except Exception:
        pass


def walk_to_local_maximum(plane, i, j):
    """
    Walk uphill (in absolute intensity, so negative peaks work too) from point
    (i, j) of a 2D plane to the nearest local maximum, including diagonals.
    """
    values = np.abs(np.asarray(plane))
    rows, columns = values.shape
    while True:
        best, best_value = (i, j), values[i, j]
        for a in range(max(i - 1, 0), min(i + 2, rows)):
            for b in range(max(j - 1, 0), min(j + 2, columns)):
                if values[a, b] > best_value:
                    best, best_value = (a, b), values[a, b]
        if best == (i, j):
            return i, j
        i, j = best


def save_figure(figure, folder, name):
    """Save a figure as png, pdf and svg, each into a subfolder of the folder given."""
    for extension in PLOT_FORMATS:
        subfolder = os.path.join(folder, extension)
        os.makedirs(subfolder, exist_ok=True)
        figure.savefig(os.path.join(subfolder, name + "." + extension), dpi=150)


def find_peaklist_labels(axis_labels, linewidths):
    """
    The column names of a saved 2D peaklist, the same as those written by the
    2D Peak List window so that the file can be read there as well.
    """
    labels = [
        "Peak name",
        find_axis_column_label(axis_labels[0], 1),
        find_axis_column_label(axis_labels[1], 2),
        "Intensity",
    ]
    if linewidths:
        labels += ["Linewidth 1 (Hz)", "Linewidth 1 (ppm)",
                   "Linewidth 2 (Hz)", "Linewidth 2 (ppm)"]
    return labels


def write_2d_peaklist(path, names, shift1, shift2, intensities, axis_labels,
                      linewidths=None):
    """
    Write a 2D peaklist in the format of the 2D Peak List window: a tab
    separated header naming the columns, then one peak per line. Each entry of
    linewidths is [Hz 1, ppm 1, Hz 2, ppm 2] or None for a peak which has not
    been fitted; the linewidth columns are only written when a peak has them.
    """
    with_linewidths = linewidths is not None and any(lw is not None for lw in linewidths)

    def text(value, style):
        try:
            value = float(value)
        except (TypeError, ValueError):
            return "nan"
        return style.format(value) if np.isfinite(value) else "nan"

    with open(path, "w") as file:
        file.write(" \t ".join(find_peaklist_labels(axis_labels, with_linewidths)) + "\n")
        for i, name in enumerate(names):
            # Names are split on white space when they are read back in
            parts = [re.sub(r"\s+", "_", str(name)),
                     text(shift1[i], "{:.6f}"),
                     text(shift2[i], "{:.6f}"),
                     text(intensities[i], "{:.6e}")]
            if with_linewidths:
                lw = linewidths[i] if linewidths[i] is not None else [np.nan] * 4
                parts += [text(lw[0], "{:.4f}"), text(lw[1], "{:.6f}"),
                          text(lw[2], "{:.4f}"), text(lw[3], "{:.6f}")]
            file.write(" \t ".join(parts) + "\n")

    return len(names)


def peaks_match(a, b):
    """
    Whether two sets of peaks are the same (names, positions and linewidths).
    nan linewidths count as equal, which a plain == would not do.
    """
    if a is None or b is None:
        return False
    if list(a.get("peak_name", [])) != list(b.get("peak_name", [])):
        return False
    for key in ["shift1", "shift2"]:
        if not np.array_equal(np.asarray(a.get(key, []), float),
                              np.asarray(b.get(key, []), float), equal_nan=True):
            return False
    lw_a = list(a.get("linewidths", [None] * len(a["peak_name"])))
    lw_b = list(b.get("linewidths", [None] * len(b["peak_name"])))
    if len(lw_a) != len(lw_b):
        return False
    for x, y in zip(lw_a, lw_b):
        if (x is None) != (y is None):
            return False
        if x is not None and not np.array_equal(np.asarray(x, float), np.asarray(y, float),
                                                equal_nan=True):
            return False

    def flags(peaks):
        n = len(peaks["peak_name"])
        values = [bool(v) for v in peaks.get("excluded", [])][:n]
        return values + [False] * (n - len(values))

    if flags(a) != flags(b):
        return False
    return True


def pad_peaks(peaks):
    """
    Make sure every peak has a linewidth entry (None if not fitted) and an
    exclusion flag (False unless it has been excluded from the fit).
    """
    n = len(peaks.get("peak_name", []))
    for key, default in [("linewidths", None), ("excluded", False)]:
        values = list(peaks.get(key, []))[:n]
        values += [default] * (n - len(values))
        peaks[key] = values
    return peaks


def clean_peak_name(text):
    """Peak names are split on white space when they are read, so it is replaced."""
    return re.sub(r"\s+", "_", str(text).strip())


def next_peak_name(names):
    """
    A name for a new peak: the next number when the peaks are numbered (e.g.
    after peak picking), otherwise new_1, new_2, ... which are treated as
    unassigned until they are renamed. Never a name which is already used.
    """
    names = [str(n) for n in names]
    if all(n.isdigit() for n in names):
        number = max([int(n) for n in names], default=0) + 1
        while str(number) in names:
            number += 1
        return str(number)
    number = 1
    while "new_{}".format(number) in names:
        number += 1
    return "new_{}".format(number)


def excluded_peaks_file(path):
    """The file next to a peaklist which lists the peaks left out of the fit."""
    return path + ".excluded"


def write_excluded_peaks(path, names, excluded):
    """Write the excluded peaks of a peaklist, or remove the file if there are none."""
    chosen = [clean_peak_name(n) for n, e in zip(names, excluded) if e]
    side = excluded_peaks_file(path)
    if not chosen:
        if os.path.exists(side):
            os.remove(side)
        return 0
    with open(side, "w") as file:
        file.write("# Peaks of {} which are left out of pseudo-3D fits\n".format(
            os.path.basename(path)))
        file.write("\n".join(chosen) + "\n")
    return len(chosen)


def read_excluded_peaks(path):
    """The names of the peaks excluded from the fit, if a list was saved."""
    side = excluded_peaks_file(path)
    if not os.path.isfile(side):
        return set()
    try:
        with open(side) as file:
            return {line.strip() for line in file
                    if line.strip() and not line.startswith("#")}
    except OSError:
        return set()


def index_range(values, low, high):
    """
    The slice of an axis (which may run either way) covering low to high,
    including both ends.
    """
    values = np.asarray(values)
    i1 = int(np.argmin(np.abs(values - low)))
    i2 = int(np.argmin(np.abs(values - high)))
    a, b = sorted([i1, i2])
    return a, b + 1


def estimate_sigma_1d(profile, centre, coords, fraction=np.exp(-0.5)):
    """
    Estimate the Gaussian sigma of a 1D profile by walking out from the centre
    to where the profile falls to exp(-1/2) of its value (1 sigma). Negative
    peaks are handled by turning the profile over. None if no crossing is found.
    """
    profile = np.asarray(profile, dtype=float)
    coords = np.asarray(coords, dtype=float)
    if len(profile) < 3 or profile[centre] == 0:
        return None

    profile = profile * np.sign(profile[centre])
    target = fraction * profile[centre]

    widths = []
    for step in (-1, 1):
        i = centre
        while 0 <= i + step < len(profile):
            a, b = profile[i], profile[i + step]
            if a >= target >= b:
                t = 0.0 if a == b else (a - target) / (a - b)
                crossing = coords[i] + t * (coords[i + step] - coords[i])
                widths.append(abs(crossing - coords[centre]))
                break
            i += step

    if len(widths) == 0:
        return None
    return float(np.median(widths))


def cluster_peaks(x, y, sigma_x, sigma_y, distance):
    """
    Group peaks which are closer than the distance given (in units of the
    median linewidth in each dimension), with single linkage.
    """
    n = len(x)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    sx = np.median(sigma_x)
    sy = np.median(sigma_y)
    for i in range(n):
        for j in range(i + 1, n):
            d = np.hypot((x[i] - x[j]) / sx, (y[i] - y[j]) / sy)
            if d < distance:
                parent[find(i)] = find(j)

    groups = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)

    return list(groups.values())


# --------------------------------------------------------------------------- #
# The global fit
# --------------------------------------------------------------------------- #


class GlobalFitResult:
    """Everything which comes out of a global pseudo-3D fit."""

    def __init__(self, **values):
        self.__dict__.update(values)


class GlobalPseudo3DFit:
    """
    Fit 2D Gaussians to a set of peaks in every plane of a pseudo-3D at once.

    data has the shape (planes, x, y), with data[z][i, j] at x_values[i],
    y_values[j], the same layout the 3D viewer uses. Each peak has a position
    and two linewidths which are shared by all planes, and an amplitude for
    each plane. For any trial position and linewidths the best amplitudes in
    every plane follow from a linear least squares solve (variable projection),
    so only four parameters per peak are optimised.
    """

    def __init__(self, data, x_values, y_values, peaks, region=None):
        self.data = data
        self.x_values = np.asarray(x_values, dtype=float)
        self.y_values = np.asarray(y_values, dtype=float)
        self.peaks = peaks
        self.region = region
        self.dx = abs(self.x_values[1] - self.x_values[0])
        self.dy = abs(self.y_values[1] - self.y_values[0])

    def find_plane_noise(self):
        """
        A robust estimate of the RMS noise of each plane from the median
        absolute deviation. Most points of a 2D plane are noise, so the peaks
        hardly affect it.
        """
        noise = []
        for plane in self.data:
            plane = np.real(plane)
            noise.append(1.4826 * np.median(np.abs(plane - np.median(plane))))
        return np.array(noise, dtype=float)

    def find_reference_plane(self):
        """The plane with the most signal, used for the starting linewidths."""
        totals = [np.sum(np.abs(np.real(plane))) for plane in self.data]
        return int(np.argmax(totals))

    def find_initial_widths(self, x0, y0):
        plane = np.real(self.data[self.find_reference_plane()])
        sx, sy = [], []
        for x, y in zip(x0, y0):
            i = int(np.argmin(np.abs(self.x_values - x)))
            j = int(np.argmin(np.abs(self.y_values - y)))
            sx.append(estimate_sigma_1d(plane[:, j], i, self.x_values))
            sy.append(estimate_sigma_1d(plane[i, :], j, self.y_values))

        def tidy(widths, spacing):
            valid = [w for w in widths if w is not None and np.isfinite(w) and w > 0]
            median = np.median(valid) if len(valid) > 0 else 2 * spacing
            median = max(median, 0.5 * spacing)
            tidied = []
            for w in widths:
                if w is None or not np.isfinite(w) or w <= 0:
                    w = median
                tidied.append(float(np.clip(w, 0.5 * spacing, 4 * median)))
            return np.array(tidied)

        return tidy(sx, self.dx), tidy(sy, self.dy)

    def fit_cluster(self, members, x0, y0, sx0, sy0):
        nx, ny = len(self.x_values), len(self.y_values)

        xmin = np.min(x0[members] - REGION_MARGIN * sx0[members])
        xmax = np.max(x0[members] + REGION_MARGIN * sx0[members])
        ymin = np.min(y0[members] - REGION_MARGIN * sy0[members])
        ymax = np.max(y0[members] + REGION_MARGIN * sy0[members])
        x1, x2 = index_range(self.x_values, xmin, xmax)
        y1, y2 = index_range(self.y_values, ymin, ymax)
        while x2 - x1 < 3 and (x1 > 0 or x2 < nx):
            x1, x2 = max(0, x1 - 1), min(nx, x2 + 1)
        while y2 - y1 < 3 and (y1 > 0 or y2 < ny):
            y1, y2 = max(0, y1 - 1), min(ny, y2 + 1)

        sub = np.asarray(np.real(self.data[:, x1:x2, y1:y2]), dtype=float)
        nz = sub.shape[0]
        Z = sub.reshape(nz, -1).T  # (points, planes)

        xg, yg = np.meshgrid(self.x_values[x1:x2], self.y_values[y1:y2], indexing="ij")
        xf, yf = xg.ravel(), yg.ravel()
        k = len(members)

        p0, lower, upper = [], [], []
        for m in members:
            mx = max(0.75 * sx0[m], 2 * self.dx)
            my = max(0.75 * sy0[m], 2 * self.dy)
            p0 += [x0[m], y0[m], sx0[m], sy0[m]]
            lower += [
                x0[m] - mx,
                y0[m] - my,
                max(0.25 * sx0[m], 0.3 * self.dx),
                max(0.25 * sy0[m], 0.3 * self.dy),
            ]
            upper += [
                x0[m] + mx,
                y0[m] + my,
                max(4 * sx0[m], 3 * self.dx),
                max(4 * sy0[m], 3 * self.dy),
            ]
        p0, lower, upper = np.array(p0), np.array(lower), np.array(upper)
        margin = 1e-9 * (upper - lower)
        p0 = np.minimum(np.maximum(p0, lower + margin), upper - margin)

        def basis(params):
            G = np.empty((xf.size, k))
            for n in range(k):
                a, b, c, d = params[4 * n : 4 * n + 4]
                G[:, n] = np.exp(-0.5 * (((xf - a) / c) ** 2 + ((yf - b) / d) ** 2))
            return G

        def residual(params):
            G = basis(params)
            A, *_ = np.linalg.lstsq(G, Z, rcond=None)
            return (Z - G @ A).ravel()

        solution = least_squares(residual, p0, bounds=(lower, upper), x_scale="jac")

        G = basis(solution.x)
        A, *_ = np.linalg.lstsq(G, Z, rcond=None)  # (peaks, planes)

        # Uncertainty of each amplitude from the residual of its plane. This is
        # only used when the list has no repeated values to estimate errors from
        res = Z - G @ A
        s2 = np.sum(res ** 2, axis=0) / max(Z.shape[0] - k, 1)
        cov = np.linalg.pinv(G.T @ G)
        amp_err = np.sqrt(np.outer(np.clip(np.diag(cov), 0, None), s2))

        return solution.x, A, amp_err, (x1, x2, y1, y2)

    def find_display_box(self, boxes, x0, y0, sx0, sy0):
        candidates = list(boxes)
        if self.region is not None:
            xmin, xmax, ymin, ymax = self.region
            candidates.append(
                index_range(self.x_values, xmin, xmax)
                + index_range(self.y_values, ymin, ymax)
            )
        if len(candidates) == 0:
            candidates.append(
                index_range(self.x_values, np.min(x0 - 3 * sx0), np.max(x0 + 3 * sx0))
                + index_range(self.y_values, np.min(y0 - 3 * sy0), np.max(y0 + 3 * sy0))
            )
        candidates = np.array(candidates)
        return (
            int(candidates[:, 0].min()),
            int(candidates[:, 1].max()),
            int(candidates[:, 2].min()),
            int(candidates[:, 3].max()),
        )

    def build_model(self, box, shift1, shift2, sigma1, sigma2, intensities):
        x1, x2, y1, y2 = box
        xs, ys = self.x_values[x1:x2], self.y_values[y1:y2]
        model = np.zeros((self.data.shape[0], len(xs), len(ys)))
        for p in range(len(shift1)):
            values = [shift1[p], shift2[p], sigma1[p], sigma2[p]]
            if not np.all(np.isfinite(values)):
                continue
            a, b = index_range(xs, shift1[p] - 5 * sigma1[p], shift1[p] + 5 * sigma1[p])
            c, d = index_range(ys, shift2[p] - 5 * sigma2[p], shift2[p] + 5 * sigma2[p])
            gx = np.exp(-0.5 * ((xs[a:b] - shift1[p]) / sigma1[p]) ** 2)
            gy = np.exp(-0.5 * ((ys[c:d] - shift2[p]) / sigma2[p]) ** 2)
            model[:, a:b, c:d] += intensities[p][:, None, None] * np.outer(gx, gy)[None]
        return model

    def run(self, progress=None):
        nz = self.data.shape[0]
        npk = len(self.peaks)
        x0 = np.array([peak["shift1"] for peak in self.peaks], dtype=float)
        y0 = np.array([peak["shift2"] for peak in self.peaks], dtype=float)
        sx0, sy0 = self.find_initial_widths(x0, y0)

        clusters = cluster_peaks(x0, y0, sx0, sy0, CLUSTER_DISTANCE)

        shift1, shift2 = np.full(npk, np.nan), np.full(npk, np.nan)
        sigma1, sigma2 = np.full(npk, np.nan), np.full(npk, np.nan)
        intensities = np.full((npk, nz), np.nan)
        fit_errors = np.full((npk, nz), np.nan)
        boxes, failed = [], []

        for c, members in enumerate(clusters):
            if progress is not None:
                text = "Fitting group {} of {} ({} peak{})".format(
                    c + 1, len(clusters), len(members), "" if len(members) == 1 else "s"
                )
                if progress(c, len(clusters), text) == False:
                    raise FitCancelled()
            try:
                params, amps, amp_err, box = self.fit_cluster(members, x0, y0, sx0, sy0)
            except Exception as error:
                failed.append(([self.peaks[m]["name"] for m in members], str(error)))
                continue

            for n, m in enumerate(members):
                shift1[m], shift2[m], sigma1[m], sigma2[m] = params[4 * n : 4 * n + 4]
                intensities[m] = amps[n]
                fit_errors[m] = amp_err[n]
            boxes.append(box)

        if progress is not None:
            progress(len(clusters), len(clusters), "Building the fitted spectrum")

        box = self.find_display_box(boxes, x0, y0, sx0, sy0)
        x1, x2, y1, y2 = box
        model = self.build_model(box, shift1, shift2, sigma1, sigma2, intensities)

        return GlobalFitResult(
            names=[peak["name"] for peak in self.peaks],
            peak_indexes=[peak["index"] for peak in self.peaks],
            initial_shift1=x0,
            initial_shift2=y0,
            shift1=shift1,
            shift2=shift2,
            sigma1=np.abs(sigma1),
            sigma2=np.abs(sigma2),
            intensities=intensities,
            fit_errors=fit_errors,
            clusters=clusters,
            failed=failed,
            region=self.region,
            x_values=self.x_values[x1:x2],
            y_values=self.y_values[y1:y2],
            data=np.real(self.data[:, x1:x2, y1:y2]),
            model=model,
            plane_noise=self.find_plane_noise(),
        )


# --------------------------------------------------------------------------- #
# Analysis of the intensities along the pseudo dimension
# --------------------------------------------------------------------------- #


def find_duplicate_groups(values):
    """Groups of plane indexes which share the same delay / CPMG frequency."""
    groups, used = [], set()
    for i, value in enumerate(values):
        if i in used:
            continue
        group = [
            j for j in range(i, len(values))
            if np.isclose(values[j], value, rtol=1e-9, atol=1e-12)
        ]
        used.update(group)
        if len(group) > 1:
            groups.append(group)
    return groups


def find_duplicate_error(intensities, groups):
    """
    The error of an intensity, taken as the difference between the intensities
    of two planes recorded with the same delay / CPMG frequency. With more than
    one repeated value (or a value repeated more than twice) the mean of the
    absolute differences is used. None when there are no repeats.
    """
    differences = []
    for group in groups:
        for a in range(len(group)):
            for b in range(a + 1, len(group)):
                difference = abs(intensities[group[a]] - intensities[group[b]])
                if np.isfinite(difference):
                    differences.append(difference)
    if len(differences) == 0:
        return None
    return float(np.mean(differences))

# --------------------------------------------------------------------------- #
# Bootstrap errors
# --------------------------------------------------------------------------- #

AUTOMATIC = "Automatic"
MONTE_CARLO = "Monte Carlo (from intensity errors)"
RESIDUAL = "Residual resampling"
BOOTSTRAP_METHODS = [AUTOMATIC, MONTE_CARLO, RESIDUAL]

# Width of the percentile confidence intervals which are reported (%)
CONFIDENCE = 95.0


def percentile_interval(values):
    tail = (100.0 - CONFIDENCE) / 2
    low, high = np.percentile(values, [tail, 100.0 - tail])
    return float(low), float(high)


def empty_exponential_fit():
    """Everything an exponential fit reports, before anything is known."""
    return {
        "I0": np.nan, "I0_err": np.nan, "R": np.nan, "R_err": np.nan,
        "T": np.nan, "T_err": np.nan, "chi2_reduced": np.nan, "success": False,
        "I0_err_cov": np.nan, "R_err_cov": np.nan, "T_err_cov": np.nan,
        "I0_ci": (np.nan, np.nan), "R_ci": (np.nan, np.nan), "T_ci": (np.nan, np.nan),
        "error_method": "covariance", "bootstrap_used": 0, "bootstrap_requested": 0,
        "I0_samples": None, "R_samples": None,
    }


def fit_exponential(t, intensities, errors, absolute=True):
    """
    Fit I(t) = I0 exp(-R t), weighted by the errors when they are usable.
    absolute=False treats the errors as relative, so the parameter errors are
    scaled by the scatter of the points about the fit. The errors reported here
    come from the covariance matrix; bootstrap_exponential can replace them.
    """
    fit = empty_exponential_fit()
    t = np.asarray(t, dtype=float)
    I = np.asarray(intensities, dtype=float)
    errors = np.asarray(errors, dtype=float)
    good = np.isfinite(t) & np.isfinite(I)
    if good.sum() < 3:
        return fit

    sign = np.sign(I[good][np.argmax(np.abs(I[good]))]) or 1.0
    positive = good & (I * sign > 0)
    if positive.sum() >= 2 and np.ptp(t[positive]) > 0:
        slope, intercept = np.polyfit(t[positive], np.log(I[positive] * sign), 1)
        R0 = max(-slope, 1e-6 / max(np.ptp(t[good]), 1e-12))
        I00 = sign * np.exp(intercept)
    else:
        R0 = 1.0 / max(np.ptp(t[good]), 1e-12)
        I00 = I[good][np.argmax(np.abs(I[good]))]

    weighted = bool(np.all(np.isfinite(errors[good])) and np.all(errors[good] > 0))

    def model(t, I0, R):
        return I0 * np.exp(-R * t)

    try:
        popt, pcov = curve_fit(
            model, t[good], I[good], p0=[I00, R0],
            sigma=errors[good] if weighted else None,
            absolute_sigma=weighted and absolute, maxfev=20000,
        )
    except Exception:
        return fit

    perr = np.sqrt(np.clip(np.diag(pcov), 0, None))
    dof = max(good.sum() - 2, 1)
    residual = I[good] - model(t[good], *popt)
    chi2 = np.sum((residual / errors[good]) ** 2) / dof if weighted else np.nan
    R, R_err = popt[1], perr[1]
    T = 1 / R if R != 0 else np.nan
    T_err = R_err / R ** 2 if R != 0 else np.nan

    fit.update({
        "I0": popt[0], "I0_err": perr[0], "R": R, "R_err": R_err, "T": T, "T_err": T_err,
        "chi2_reduced": chi2, "success": True,
        "I0_err_cov": perr[0], "R_err_cov": R_err, "T_err_cov": T_err,
    })
    return fit


def fit_exponential_batch(t, data, weights, I0_start, R_start, iterations=200):
    """
    Fit I = I0 exp(-R t) to many data sets at once (one per row of data) by
    Levenberg-Marquardt, with each set starting from the best fit of the
    measured data. Returns I0, R and whether each fit converged.
    """
    t = np.asarray(t, dtype=float)
    w = np.asarray(weights, dtype=float)
    B = data.shape[0]
    I0 = np.full(B, float(I0_start))
    R = np.full(B, float(R_start))
    lam = np.full(B, 1e-3)
    converged = np.zeros(B, dtype=bool)

    def chi2(I0, R):
        e = np.exp(-np.outer(R, t))
        return np.sum(w * (data - I0[:, None] * e) ** 2, axis=1)

    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        current = chi2(I0, R)
        for _ in range(iterations):
            e = np.exp(-np.outer(R, t))
            r = data - I0[:, None] * e
            we = w * e
            # Normal equations J^T W J (2x2) and J^T W r for each data set
            a = np.sum(we * e, axis=1)
            b = -I0 * np.sum(we * e * t, axis=1)
            c = I0 ** 2 * np.sum(we * e * t * t, axis=1)
            g1 = np.sum(we * r, axis=1)
            g2 = -I0 * np.sum(we * t * r, axis=1)

            a2, c2 = a * (1 + lam), c * (1 + lam)
            det = a2 * c2 - b * b
            usable = np.isfinite(det) & (np.abs(det) > 1e-300)
            det = np.where(usable, det, 1.0)
            d1 = np.where(usable, (g1 * c2 - b * g2) / det, 0.0)
            d2 = np.where(usable, (a2 * g2 - b * g1) / det, 0.0)

            new = chi2(I0 + d1, R + d2)
            better = np.isfinite(new) & (new <= current)
            improvement = np.where(better, current - new, 0.0)

            I0 = np.where(better, I0 + d1, I0)
            R = np.where(better, R + d2, R)
            converged |= better & (improvement <= 1e-10 * np.maximum(current, 1e-300))
            current = np.where(better, new, current)
            lam = np.clip(np.where(better, lam * 0.3, lam * 10.0), 1e-12, 1e12)
            # A step which cannot improve however much it is damped is at a minimum
            converged |= lam >= 1e11
            if np.all(converged):
                break

    ok = converged & np.isfinite(I0) & np.isfinite(R)
    return I0, R, ok


def bootstrap_exponential(fit, t, intensities, errors, samples, method, rng):
    """
    Replace the covariance errors of an exponential fit with bootstrap errors
    (the standard deviation of the bootstrap distribution) and percentile
    confidence intervals.

    Monte Carlo: synthetic data = best fit + Gaussian noise with the intensity
    errors. Residual resampling: synthetic data = best fit + the weighted
    residuals of the fit, resampled with replacement.
    """
    if not fit["success"]:
        return fit

    t = np.asarray(t, dtype=float)
    I = np.asarray(intensities, dtype=float)
    errors = np.asarray(errors, dtype=float)
    good = np.isfinite(t) & np.isfinite(I)
    t, I, errors = t[good], I[good], errors[good]
    n = len(t)

    weighted = bool(np.all(np.isfinite(errors)) and np.all(errors > 0))
    sigma = errors if weighted else np.ones(n)
    model = fit["I0"] * np.exp(-fit["R"] * t)

    if method == MONTE_CARLO and not weighted:
        method = RESIDUAL
    if method == RESIDUAL and n < 4:
        if not weighted:
            return fit
        method = MONTE_CARLO

    if method == MONTE_CARLO:
        simulated = model + rng.standard_normal((samples, n)) * sigma
        label = "bootstrap (Monte Carlo)"
    else:
        scaled = (I - model) / sigma
        # Centre the residuals and correct for the two fitted parameters
        scaled = (scaled - scaled.mean()) * np.sqrt(n / (n - 2))
        picks = rng.integers(0, n, size=(samples, n))
        simulated = model + scaled[picks] * sigma
        label = "bootstrap (residual resampling)"

    I0s, Rs, ok = fit_exponential_batch(t, simulated, 1 / sigma ** 2, fit["I0"], fit["R"])
    I0s, Rs = I0s[ok], Rs[ok]
    if len(Rs) < max(20, samples // 10):
        # Too few synthetic fits worked, keep the covariance errors
        return fit

    R_ci = percentile_interval(Rs)
    # T = 1/R is monotonic, so its interval follows from that of R. An interval
    # of R which reaches zero means T has no upper bound
    T_ci = (1 / R_ci[1] if R_ci[1] > 0 else np.nan,
            1 / R_ci[0] if R_ci[0] > 0 else np.inf)
    Ts = 1 / Rs[Rs > 0]

    fit.update({
        "I0_err": float(np.std(I0s, ddof=1)),
        "R_err": float(np.std(Rs, ddof=1)),
        "T_err": float(np.std(Ts, ddof=1)) if R_ci[0] > 0 and len(Ts) > 1 else np.nan,
        "I0_ci": percentile_interval(I0s),
        "R_ci": R_ci,
        "T_ci": T_ci,
        "error_method": label,
        "bootstrap_used": int(len(Rs)),
        "bootstrap_requested": int(samples),
        "I0_samples": I0s,
        "R_samples": Rs,
    })
    return fit


def bootstrap_r2eff(r2, intensities, errors, t_relax, samples, rng):
    """
    Monte Carlo errors of R2,eff. Every plane is drawn from a Gaussian with its
    intensity error. Within a draw, the same I0 is used for every CPMG
    frequency, so the correlation which the shared reference brings is kept.
    Draws where I/I0 <= 0 (no logarithm) are left out.
    """
    I = np.asarray(intensities, dtype=float)
    errors = np.asarray(errors, dtype=float)
    if not (np.all(np.isfinite(errors)) and np.all(errors > 0)) or len(r2["indexes"]) == 0:
        return r2

    draws = I[None, :] + rng.standard_normal((samples, len(I))) * errors[None, :]
    I0s = draws[:, r2["reference"]].mean(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = draws[:, r2["indexes"]] / I0s[:, None]
        r2s = np.where(ratio > 0, -np.log(ratio) / t_relax, np.nan)

    valid = np.isfinite(r2s)
    tail = (100.0 - CONFIDENCE) / 2
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r2["r2_err"] = np.nanstd(r2s, axis=0, ddof=1)
        r2["r2_low"] = np.nanpercentile(r2s, tail, axis=0)
        r2["r2_high"] = np.nanpercentile(r2s, 100.0 - tail, axis=0)
        r2["I0_err"] = float(np.std(I0s, ddof=1))
    r2["invalid_fraction"] = 1.0 - valid.mean(axis=0)
    r2["error_method"] = "bootstrap (Monte Carlo)"
    return r2


def find_r2eff(values, intensities, errors, t_relax):
    """
    R2,eff = -(1/T_relax) ln(I_cpmg / I0) for each CPMG frequency. The first
    plane is the reference (I0, no relaxation delay), along with any other plane
    with the same value in the list, which are averaged.
    """
    values = np.asarray(values, dtype=float)
    I = np.asarray(intensities, dtype=float)
    errors = np.asarray(errors, dtype=float)

    reference = [i for i in range(len(values)) if np.isclose(values[i], values[0])]
    others = [i for i in range(len(values)) if i not in reference]

    I0 = float(np.mean(I[reference]))
    I0_err = float(np.mean(errors[reference]) / np.sqrt(len(reference)))

    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = I[others] / I0
        r2 = np.where(ratio > 0, -np.log(ratio) / t_relax, np.nan)
        r2_err = (1 / t_relax) * np.sqrt(
            (errors[others] / I[others]) ** 2 + (I0_err / I0) ** 2
        )

    return {
        "reference": reference, "indexes": others, "nu": values[others],
        "r2": r2, "r2_err": np.abs(r2_err), "I0": I0, "I0_err": I0_err,
        "r2_low": np.full(len(others), np.nan),
        "r2_high": np.full(len(others), np.nan),
        "invalid_fraction": np.zeros(len(others)),
        "error_method": "error propagation",
    }

def find_hetnoe(intensities, errors, ref, sat):
    """
    Heteronuclear NOE = I_sat / I_ref and fractional enhancement
    (I_sat - I_ref) / I_ref of one peak, with propagated errors. The error is
    written as sqrt(s_sat^2 + NOE^2 s_ref^2) / |I_ref| so that it stays finite
    when I_sat is close to zero.
    """
    I = np.asarray(intensities, dtype=float)
    e = np.asarray(errors, dtype=float)
    I_ref, I_sat = float(I[ref]), float(I[sat])
    e_ref, e_sat = float(e[ref]), float(e[sat])

    if np.isfinite(I_ref) and I_ref != 0 and np.isfinite(I_sat):
        noe = I_sat / I_ref
        noe_err = np.sqrt(e_sat ** 2 + (noe * e_ref) ** 2) / abs(I_ref)
    else:
        noe, noe_err = np.nan, np.nan

    return {
        "I_ref": I_ref, "I_ref_err": e_ref, "I_sat": I_sat, "I_sat_err": e_sat,
        "noe": noe, "noe_err": noe_err, "noe_ci": (np.nan, np.nan),
        "enhancement": noe - 1.0, "enhancement_err": noe_err,
        "enhancement_ci": (np.nan, np.nan),
        "error_method": "error propagation", "bootstrap_used": 0, "noe_samples": None,
    }


def bootstrap_hetnoe(h, samples, rng):
    """
    Monte Carlo errors of the NOE: the reference and saturated intensities are
    drawn from Gaussians with their errors. Draws where the reference changes
    sign are left out. The enhancement is NOE - 1, so it has the same spread.
    """
    usable = (np.isfinite(h["noe"]) and np.isfinite(h["I_ref_err"])
              and np.isfinite(h["I_sat_err"]) and h["I_ref_err"] > 0 and h["I_sat_err"] > 0)
    if not usable:
        return h

    ref = h["I_ref"] + rng.standard_normal(samples) * h["I_ref_err"]
    sat = h["I_sat"] + rng.standard_normal(samples) * h["I_sat_err"]
    keep = ref * h["I_ref"] > 0
    noes = sat[keep] / ref[keep]
    noes = noes[np.isfinite(noes)]
    if len(noes) < max(20, samples // 10):
        return h

    sd = float(np.std(noes, ddof=1))
    ci = percentile_interval(noes)
    h.update({
        "noe_err": sd, "noe_ci": ci,
        "enhancement_err": sd, "enhancement_ci": (ci[0] - 1.0, ci[1] - 1.0),
        "error_method": "bootstrap (Monte Carlo)", "bootstrap_used": int(len(noes)),
        "noe_samples": noes,
    })
    return h




# --------------------------------------------------------------------------- #
# ChemEx (CPMG relaxation dispersion)
# --------------------------------------------------------------------------- #

# ChemEx CPMG modules, with the spin name template which usually suits them
CHEMEX_EXPERIMENTS = [
    ("cpmg_15n_tr", "15N TROSY CPMG", "{type}{residue}N-HN"),
    ("cpmg_15n_ip", "15N in-phase CPMG", "{type}{residue}N-HN"),
    ("cpmg_15n_ip_0013", "15N in-phase CPMG (0013)", "{type}{residue}N-HN"),
    ("cpmg_1hn_ap", "1HN anti-phase CPMG", "{type}{residue}HN-N"),
    ("cpmg_13c_ip", "13C in-phase CPMG", "{type}{residue}C"),
    ("cpmg_13co_ap", "13CO anti-phase CPMG", "{type}{residue}C"),
]
CHEMEX_MODELS = ["2st", "3st"]

CHEMEX_METHOD_DEFAULT = """# ChemEx fitting method (only used when 'Use method file' is ticked)
[STEP1]
FIT = ["PB", "KEX_AB", "DW_AB", "R2_A"]
"""

# Larmor frequency of each nucleus relative to 1H
GAMMA_RATIOS = {"n_carrier": 0.10133, "c_carrier": 0.25145, "h_carrier": 1.0}


def chemex_version():
    """The installed ChemEx version, or None."""
    try:
        from importlib.metadata import version
        return version("chemex")
    except Exception:
        return None


def chemex_command():
    """
    The command which runs ChemEx with the Python of this application, so that
    the ChemEx installed alongside SpinExplorer is the one used. None if ChemEx
    cannot be found.
    """
    try:
        from importlib.metadata import entry_points
        found = entry_points()
        scripts = (found.select(group="console_scripts") if hasattr(found, "select")
                   else found.get("console_scripts", []))
        for script in scripts:
            if script.name != "chemex":
                continue
            module, _, attribute = script.value.partition(":")
            code = ("import sys, importlib; f = importlib.import_module({!r})\n"
                    "for part in {!r}.split('.'): f = getattr(f, part)\n"
                    "sys.argv[0] = 'chemex'; sys.exit(f())").format(
                        module.strip(), (attribute.strip() or "main"))
            return [sys.executable, "-c", code]
    except Exception:
        pass
    executable = shutil.which("chemex")
    return [executable] if executable else None


def find_spectrometer_info(dic):
    """
    The 1H Larmor frequency (MHz) and the carriers (ppm) of the 1H, 15N and 13C
    dimensions from an NMRPipe header, where they can be found.
    """
    info = {"h_larmor": None, "n_carrier": None, "c_carrier": None, "h_carrier": None}
    if not isinstance(dic, dict):
        return info
    dims = []
    for k in range(1, 5):
        try:
            obs = float(dic.get("FDF{}OBS".format(k), 0) or 0)
        except (TypeError, ValueError):
            continue
        if obs > 1:
            dims.append((obs, dic.get("FDF{}CAR".format(k))))
    if not dims:
        return info
    h = max(obs for obs, car in dims)
    info["h_larmor"] = h
    for obs, car in dims:
        try:
            car = float(car)
        except (TypeError, ValueError):
            continue
        for key, ratio in GAMMA_RATIOS.items():
            if abs(obs / h - ratio) < 0.005 and info[key] is None:
                info[key] = car
    return info


def chemex_spin_name(name, template):
    """
    The ChemEx name of a peak (e.g. 2QH-N or Q2H-N -> Q2N-HN), or None for
    peaks which are unassigned or minor states.
    """
    parsed = parse_peak_name(name)
    if parsed is None:
        return None
    residue, residue_type, suffix = parsed
    if is_minor_state(suffix):
        return None
    return template.format(residue=residue, type=residue_type, suffix=suffix)


def toml_value(value):
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    if isinstance(value, (float, np.floating)):
        return repr(float(value))
    return json.dumps(str(value))


def read_header_number(lines, pattern):
    for line in lines:
        match = re.search(pattern, line)
        if match:
            try:
                return float(match.group(1))
            except ValueError:
                return None
    return None


class CPMGDataset:
    """The intensities of the peaks of one CPMG experiment (one field)."""

    def __init__(self, label, nu, t_relax, names, intensities, errors, source="",
                 info=None):
        self.label = label
        self.nu = np.asarray(nu, dtype=float)
        self.t_relax = t_relax
        self.names = list(names)
        self.intensities = np.asarray(intensities, dtype=float)
        self.errors = np.asarray(errors, dtype=float)
        self.source = source
        info = info or {}
        self.h_larmor = info.get("h_larmor")
        self.carrier = info.get("n_carrier")
        self.pw90 = None
        self.experiment = CHEMEX_EXPERIMENTS[0][0]
        self.extra = ""

    @classmethod
    def from_analysis(cls, label, analysis, result, indexes, info, source="this fit"):
        if analysis.mode != CPMG:
            raise ValueError("this is not a CPMG fit")
        return cls(label, analysis.values, analysis.t_relax,
                   [result.names[p] for p in indexes],
                   analysis.intensities[indexes], analysis.errors[indexes],
                   source=source, info=info)

    @classmethod
    def from_folder(cls, folder, label):
        path = find_summary_file(folder)
        if path is None:
            raise ValueError("no summary.txt was found in {} or {}".format(
                folder, os.path.join(folder, "fits")))
        fit_folder = os.path.dirname(path)
        with open(path) as file:
            header = [line for line in file if line.startswith("#")]
        if not any("CPMG" in line for line in header if "Analysis:" in line):
            raise ValueError("{} does not hold CPMG fits".format(path))

        intensities_path = os.path.join(fit_folder, "intensities.txt")
        with open(intensities_path) as file:
            lines = file.readlines()
        header += [line for line in lines if line.startswith("#")]
        table = [line.rstrip("\n").split("\t") for line in lines
                 if line.strip() and not line.startswith("#")]
        if len(table) < 2:
            raise ValueError("{} holds no intensities".format(intensities_path))
        columns = [c.strip() for c in table[0]]
        if "nu_CPMG (Hz)" not in columns:
            raise ValueError("{} has no 'nu_CPMG (Hz)' column".format(intensities_path))
        nu_column = columns.index("nu_CPMG (Hz)")

        rows = table[1:]
        nu = [to_float(row[nu_column]) for row in rows]
        names, intensities, errors = [], [], []
        for i in range(nu_column + 1, len(columns) - 1, 2):
            names.append(columns[i])
            intensities.append([to_float(row[i]) if i < len(row) else np.nan for row in rows])
            errors.append([to_float(row[i + 1]) if i + 1 < len(row) else np.nan for row in rows])

        info = {
            "h_larmor": read_header_number(header, r"1H Larmor frequency \(MHz\):\s*([-\d.eE+]+)"),
            "n_carrier": read_header_number(header, r"15N carrier \(ppm\):\s*([-\d.eE+]+)"),
        }
        t_relax = read_header_number(header, r"T relax \(s\):\s*([-\d.eE+]+[\d])")
        return cls(label, nu, t_relax, names, intensities, errors, source=path, info=info)

    def find_ncyc(self):
        """
        The number of CPMG cycles of each plane (nu_CPMG = ncyc / T_relax). The
        reference plane(s) are written as ncyc = 0.
        """
        if not self.t_relax or self.t_relax <= 0:
            raise ValueError("{}: T relax is not known".format(self.label))
        reference = np.isclose(self.nu, self.nu[0])
        raw = self.nu * self.t_relax
        ncyc = np.rint(raw).astype(int)
        ncyc[reference] = 0
        bad = ["plane {} ({:g} Hz gives {:.3f} cycles)".format(z + 1, self.nu[z], raw[z])
               for z in range(len(self.nu))
               if not reference[z] and (abs(raw[z] - ncyc[z]) > 0.02 or ncyc[z] <= 0)]
        if bad:
            raise ValueError("{}: nu_CPMG x T relax is not a whole number of cycles for {}. "
                             "Please check T relax and the CPMG frequencies.".format(
                                 self.label, ", ".join(bad)))
        return ncyc


def write_chemex_profile(path, ncyc, intensities, errors):
    """A ChemEx CPMG profile: ncyc, intensity and error of each plane."""
    written = 0
    with open(path, "w") as file:
        file.write("# {:>8s} {:>18s} {:>18s}\n".format("ncyc", "intensity", "error"))
        for n, i, e in zip(ncyc, intensities, errors):
            if not (np.isfinite(i) and np.isfinite(e) and e > 0):
                continue
            file.write("  {:8d} {:18.6e} {:18.6e}\n".format(int(n), i, e))
            written += 1
    return written


def write_chemex_experiment(path, dataset, data_folder, profiles, error_mode, conditions):
    lines = [
        "# Written by SpinExplorer from {}".format(dataset.source),
        "",
        "[experiment]",
        "name = " + toml_value(dataset.experiment),
        "time_t2 = " + toml_value(float(dataset.t_relax)),
        "carrier = " + toml_value(float(dataset.carrier)),
        "pw90 = " + toml_value(float(dataset.pw90)),
    ]
    for item in re.split(r"[;\n]+", dataset.extra or ""):
        if item.strip():
            lines.append(item.strip())
    lines += ["", "[conditions]", "h_larmor_frq = " + toml_value(float(dataset.h_larmor))]
    lines += conditions
    lines += ["", "[data]",
              "path = " + toml_value(data_folder.replace("\\", "/") + "/"),
              "error = " + toml_value(error_mode),
              "", "  [data.profiles]"]
    for spin, file_name in profiles:
        lines.append("  {} = {}".format(json.dumps(spin), json.dumps(file_name)))
    with open(path, "w") as file:
        file.write("\n".join(lines) + "\n")


def write_chemex_parameters(path, spins, kex, pb, dw):
    """Starting values: global kex and pB, and dw for every spin."""
    lines = ["# Initial values written by SpinExplorer", "", "[GLOBAL]",
             "KEX_AB = " + toml_value(float(kex)), "PB = " + toml_value(float(pb)),
             "", "[DW_AB]"]
    for spin in spins:
        lines.append("{} = {}".format(json.dumps(spin.split("-")[0]), toml_value(float(dw))))
    with open(path, "w") as file:
        file.write("\n".join(lines) + "\n")


def read_chemex_results(output):
    """
    The fitted parameters ChemEx wrote: (file, text, {section: {name: (value,
    error)}}). The last step's fitted parameter file is used.
    """
    candidates = [p for p in glob.glob(os.path.join(output, "**", "*.toml"), recursive=True)
                  if "Parameters" in p.split(os.sep)]
    if not candidates:
        return None
    fitted = [p for p in candidates if os.path.basename(p).startswith("fitted")]
    path = sorted(fitted or candidates)[-1]
    with open(path) as file:
        text = file.read()

    sections, current = {}, "GLOBAL"
    for line in text.splitlines():
        stripped = line.strip()
        header = re.fullmatch(r"\[\s*([^\]]+?)\s*\]", stripped)
        if header:
            current = header.group(1).strip('"')
            continue
        match = re.match(
            r'^"?([^"=\s]+)"?\s*=\s*([-+]?[\d.]+(?:[eE][-+]?\d+)?)'
            r'(?:\s*#\s*\u00b1?\s*([-+]?[\d.]+(?:[eE][-+]?\d+)?))?', stripped)
        if match:
            error = float(match.group(3)) if match.group(3) else np.nan
            sections.setdefault(current, {})[match.group(1)] = (float(match.group(2)), error)
    return path, text, sections


def open_in_file_browser(path):
    try:
        if hasattr(wx, "LaunchDefaultApplication") and wx.LaunchDefaultApplication(path):
            return
    except Exception:
        pass
    try:
        if sys.platform.startswith("win"):
            os.startfile(path)
        elif sys.platform == "darwin":
            subprocess.Popen(["open", path])
        else:
            subprocess.Popen(["xdg-open", path])
    except Exception:
        pass


class PseudoDimensionAnalysis:
    """Errors and exponential fits, R2,eff values or hetNOEs for each fitted peak."""

    def __init__(self, mode, values, intensities, fit_errors, t_relax=None,
                 plane_noise=None, bootstrap=None, counters=None, loop_duration=None,
                 ref_plane=None, sat_plane=None):
        """
        bootstrap is None (covariance / propagated errors) or a dictionary
        {"samples": int, "method": one of BOOTSTRAP_METHODS, "seed": int or None}.
        ref_plane and sat_plane are the reference and saturated planes (hetNOE).
        """
        self.mode = mode
        self.values = np.asarray(values, dtype=float)
        self.intensities = np.asarray(intensities, dtype=float)
        self.t_relax = t_relax
        self.bootstrap = bootstrap
        self.counters = None if counters is None else np.asarray(counters, dtype=int)
        self.loop_duration = loop_duration
        self.ref_plane = ref_plane
        self.sat_plane = sat_plane
        self.groups = find_duplicate_groups(self.values)

        noise_usable = (
            plane_noise is not None
            and np.all(np.isfinite(plane_noise))
            and np.all(np.asarray(plane_noise) > 0)
        )

        npk = self.intensities.shape[0]
        self.errors = np.zeros_like(self.intensities)
        self.error_source = []
        for p in range(npk):
            error = find_duplicate_error(self.intensities[p], self.groups)
            if error is not None and error > 0:
                self.errors[p, :] = error
                self.error_source.append("duplicates")
            elif noise_usable:
                self.errors[p, :] = plane_noise
                self.error_source.append("spectral noise")
            else:
                self.errors[p, :] = fit_errors[p]
                self.error_source.append("fit residual")

        rng = None
        if bootstrap is not None:
            rng = np.random.default_rng(bootstrap.get("seed"))

        self.exp_fits, self.r2eff, self.hetnoe = [], [], []
        for p in range(npk):
            absolute = self.error_source[p] == "duplicates"
            if mode == HETNOE:
                h = find_hetnoe(self.intensities[p], self.errors[p], ref_plane, sat_plane)
                if bootstrap is not None:
                    h = bootstrap_hetnoe(h, bootstrap["samples"], rng)
                self.hetnoe.append(h)
            elif mode == RELAXATION:
                fit = fit_exponential(self.values, self.intensities[p], self.errors[p],
                                      absolute=absolute)
                if bootstrap is not None:
                    method = bootstrap["method"]
                    if method == AUTOMATIC:
                        method = MONTE_CARLO if absolute else RESIDUAL
                    fit = bootstrap_exponential(fit, self.values, self.intensities[p],
                                                self.errors[p], bootstrap["samples"],
                                                method, rng)
                self.exp_fits.append(fit)
            else:
                r2 = find_r2eff(self.values, self.intensities[p], self.errors[p], t_relax)
                if bootstrap is not None:
                    r2 = bootstrap_r2eff(r2, self.intensities[p], self.errors[p], t_relax,
                                         bootstrap["samples"], rng)
                self.r2eff.append(r2)


def value_axis_label(mode):
    if mode == RELAXATION:
        return "Relaxation delay (s)"
    if mode == CPMG:
        return r"$\nu_{CPMG}$ (Hz)"
    return "Plane"

def draw_hetnoe(analysis, p, ax, current=None, name="", pickable=False):
    """The reference and saturated intensities of one peak, with its NOE."""
    h = analysis.hetnoe[p]
    ref, sat = analysis.ref_plane, analysis.sat_plane
    x = np.array([0, 1])
    y = np.array([h["I_ref"], h["I_sat"]])
    e = np.array([h["I_ref_err"], h["I_sat_err"]])
    e = np.where(np.isfinite(e), e, 0.0)

    ax.bar(x, y, width=0.55, color=["tab:orange", "tab:blue"], alpha=0.4,
           edgecolor="k", lw=0.8)
    container = ax.errorbar(x, y, yerr=e, fmt="o", color="k", ms=5, capsize=4)
    if pickable:
        container.lines[0].set_picker(8)
        container.lines[0].plane_indexes = [ref, sat]
    if current in (ref, sat):
        k = 0 if current == ref else 1
        ax.plot(x[k], y[k], "o", mfc="none", mec="red", ms=13, mew=1.5)

    text = ("NOE = " + format_with_error(h["noe"], h["noe_err"]) + "\n"
            + r"$\varepsilon$ = " + format_with_error(h["enhancement"], h["enhancement_err"]))
    if h["error_method"] != "error propagation":
        text += "\nNOE {:g}% CI: [{}, {}]".format(
            CONFIDENCE, format_number(h["noe_ci"][0]), format_number(h["noe_ci"][1]))
        text += "\n{}, {} samples".format(h["error_method"], h["bootstrap_used"])
    else:
        text += "\nErrors: error propagation"
    text += "\nIntensity errors: " + analysis.error_source[p]
    ax.text(0.97, 0.97, text, transform=ax.transAxes, ha="right", va="top", fontsize=8,
            bbox=dict(boxstyle="round", fc="w", alpha=0.85))

    # Room above the bars for the text
    low = min(0.0, np.nanmin(y - e))
    high = max(0.0, np.nanmax(y + e))
    span = (high - low) or 1.0
    ax.set_ylim(low - 0.05 * span, high + 0.65 * span)

    ax.axhline(0, color="grey", lw=0.5)
    ax.set_xticks(x)
    ax.set_xticklabels(["Reference\n(plane {})".format(ref + 1),
                        "Saturation\n(plane {})".format(sat + 1)])
    ax.set_xlim(-0.7, 1.7)
    ax.set_ylabel("Intensity")
    ax.set_title("Heteronuclear NOE - " + str(name), fontsize=10)


def draw_peak_curves(analysis, p, ax_int, ax_r2=None, current=None, name="", pickable=False):
    """
    Plot the fitted intensities of one peak through the pseudo dimension (with
    the exponential fit and rate for relaxation data), and R2,eff against the
    CPMG frequency for dispersion data. Used both on screen and when saving.
    """
    values = analysis.values
    I = analysis.intensities[p]
    err = analysis.errors[p]
    box = dict(boxstyle="round", fc="w", alpha=0.85)

    if analysis.mode == HETNOE:
        draw_hetnoe(analysis, p, ax_int, current, name, pickable)
        return

    if analysis.mode == RELAXATION:
        container = ax_int.errorbar(
            values, I, yerr=err, fmt="o", ms=4, color="tab:blue", capsize=2,
            label="Fitted intensities",
        )
        if pickable:
            container.lines[0].set_picker(5)
            container.lines[0].plane_indexes = list(range(len(values)))

        fit = analysis.exp_fits[p]
        if fit["success"]:
            tt = np.linspace(min(0.0, np.nanmin(values)), np.nanmax(values) * 1.05, 300)

            # The spread of the bootstrap curves
            if fit.get("R_samples") is not None and len(fit["R_samples"]) > 0:
                use = slice(0, 2000)
                with np.errstate(over="ignore", invalid="ignore"):
                    curves = fit["I0_samples"][use, None] * np.exp(
                        -np.outer(fit["R_samples"][use], tt))
                tail = (100.0 - CONFIDENCE) / 2
                low, high = np.nanpercentile(curves, [tail, 100.0 - tail], axis=0)
                ax_int.fill_between(tt, low, high, color="grey", alpha=0.25, lw=0,
                                    label="{:g}% bootstrap band".format(CONFIDENCE))

            ax_int.plot(
                tt, fit["I0"] * np.exp(-fit["R"] * tt), "k-", lw=1,
                label=r"$I_0 e^{-Rt}$, R = " + format_with_error(fit["R"], fit["R_err"]) + r" s$^{-1}$",
            )
            text = (
                "R = " + format_with_error(fit["R"], fit["R_err"]) + r" s$^{-1}$" + "\n"
                + "T = " + format_with_error(fit["T"], fit["T_err"]) + " s\n"
                + r"$I_0$ = " + format_with_error(fit["I0"], fit["I0_err"])
            )
            if fit["error_method"] != "covariance":
                text += "\nR {:g}% CI: [{}, {}]".format(
                    CONFIDENCE, format_number(fit["R_ci"][0]), format_number(fit["R_ci"][1]))
                text += "\nT {:g}% CI: [{}, {}]".format(
                    CONFIDENCE, format_number(fit["T_ci"][0]), format_number(fit["T_ci"][1]))
                text += "\n{}, {} samples".format(fit["error_method"], fit["bootstrap_used"])
            else:
                text += "\nErrors: covariance matrix"
            if np.isfinite(fit["chi2_reduced"]):
                text += "\n" + r"$\chi^2_{red}$ = " + format_number(fit["chi2_reduced"], 3)
        else:
            text = "The exponential fit failed"
        ax_int.text(0.97, 0.97, text, transform=ax_int.transAxes, ha="right",
                    va="top", fontsize=8, bbox=box)

        if current is not None and 0 <= current < len(values):
            ax_int.plot(values[current], I[current], "o", mfc="none", mec="red",
                        ms=11, mew=1.5, label="Shown plane")
        ax_int.legend(fontsize=7, loc="lower left")
    else:
        r2 = analysis.r2eff[p]
        reference, others = r2["reference"], r2["indexes"]

        c_ref = ax_int.errorbar(values[reference], I[reference], yerr=err[reference],
                                fmt="s", ms=5, color="tab:orange", capsize=2,
                                label=r"$I_0$ (reference)")
        c_oth = ax_int.errorbar(values[others], I[others], yerr=err[others], fmt="o",
                                ms=4, color="tab:blue", capsize=2, label=r"$I_{CPMG}$")
        if pickable:
            for container, indexes in [(c_ref, reference), (c_oth, others)]:
                container.lines[0].set_picker(5)
                container.lines[0].plane_indexes = list(indexes)
        ax_int.text(0.97, 0.97, r"$I_0$ = " + format_with_error(r2["I0"], r2["I0_err"]),
                    transform=ax_int.transAxes, ha="right", va="top", fontsize=8, bbox=box)
        if current is not None and 0 <= current < len(values):
            ax_int.plot(values[current], I[current], "o", mfc="none", mec="red",
                        ms=11, mew=1.5)
        ax_int.legend(fontsize=7, loc="lower right")

        if ax_r2 is not None:
            finite = np.isfinite(r2["r2"])
            indexes = list(np.array(others)[finite]) if len(others) > 0 else []
            container = ax_r2.errorbar(r2["nu"][finite], r2["r2"][finite],
                                       yerr=r2["r2_err"][finite], fmt="o", ms=4,
                                       color="tab:green", capsize=2)
            if pickable:
                container.lines[0].set_picker(5)
                container.lines[0].plane_indexes = indexes
            if current in indexes:
                k = indexes.index(current)
                ax_r2.plot(r2["nu"][finite][k], r2["r2"][finite][k], "o", mfc="none",
                           mec="red", ms=11, mew=1.5)
            mean = np.nanmean(r2["r2"]) if np.any(finite) else np.nan
            ax_r2.text(0.97, 0.97,
                       r"$T_{relax}$ = " + format_number(analysis.t_relax) + " s\n"
                       + r"mean $R_{2,eff}$ = " + format_number(mean) + r" s$^{-1}$",
                       transform=ax_r2.transAxes, ha="right", va="top", fontsize=8, bbox=box)
            ax_r2.set_xlabel(r"$\nu_{CPMG}$ (Hz)")
            ax_r2.set_ylabel(r"$R_{2,eff}$ (s$^{-1}$)")
            ax_r2.set_title(r"$R_{2,eff}$ - " + str(name), fontsize=10)

    ax_int.axhline(0, color="grey", lw=0.5)
    ax_int.set_xlabel(value_axis_label(analysis.mode))
    ax_int.set_ylabel("Intensity")
    ax_int.set_title("Intensity - " + str(name), fontsize=10)


def build_summary_table(result, analysis, hz_per_ppm, axis_labels, indexes):
    """Headers and rows (as text) describing the fitted peaks given."""
    low = "{:g}%".format((100 - CONFIDENCE) / 2)
    high = "{:g}%".format(100 - (100 - CONFIDENCE) / 2)
    headers = [
        "Peak",
        find_axis_column_label(axis_labels[0], 1),
        find_axis_column_label(axis_labels[1], 2),
        "LW1 (ppm)", "LW2 (ppm)", "LW1 (Hz)", "LW2 (Hz)",
    ]
    if analysis.mode == RELAXATION:
        headers += ["I0", "I0 error", "I0 " + low, "I0 " + high,
                    "R (1/s)", "R error (1/s)", "R " + low + " (1/s)", "R " + high + " (1/s)",
                    "T (s)", "T error (s)", "T " + low + " (s)", "T " + high + " (s)",
                    "R error covariance (1/s)", "Reduced chi2", "Rate errors from",
                    "Bootstrap samples used"]
    elif analysis.mode == HETNOE:
        headers += ["I ref", "I ref error", "I sat", "I sat error",
                    "NOE", "NOE error", "NOE " + low, "NOE " + high,
                    "Enhancement", "Enhancement error",
                    "Enhancement " + low, "Enhancement " + high,
                    "NOE errors from", "Bootstrap samples used"]
    else:
        headers += ["I0", "I0 error", "Mean R2eff (1/s)", "Min R2eff (1/s)",
                    "Max R2eff (1/s)", "R2eff errors from"]
    headers += ["Intensity error", "Intensity error from"]

    rows = []
    for p in indexes:
        lw1 = FWHM_FACTOR * result.sigma1[p]
        lw2 = FWHM_FACTOR * result.sigma2[p]
        hz1 = lw1 * hz_per_ppm[0] if hz_per_ppm[0] is not None else np.nan
        hz2 = lw2 * hz_per_ppm[1] if hz_per_ppm[1] is not None else np.nan
        row = [
            str(result.names[p]),
            format_number(result.shift1[p], 7),
            format_number(result.shift2[p], 7),
            format_number(lw1, 5), format_number(lw2, 5),
            format_number(hz1, 5), format_number(hz2, 5),
        ]
        if analysis.mode == RELAXATION:
            fit = analysis.exp_fits[p]
            row += [
                format_number(fit["I0"], 6), format_number(fit["I0_err"], 6),
                format_number(fit["I0_ci"][0], 6), format_number(fit["I0_ci"][1], 6),
                format_number(fit["R"], 6), format_number(fit["R_err"], 6),
                format_number(fit["R_ci"][0], 6), format_number(fit["R_ci"][1], 6),
                format_number(fit["T"], 6), format_number(fit["T_err"], 6),
                format_number(fit["T_ci"][0], 6), format_number(fit["T_ci"][1], 6),
                format_number(fit["R_err_cov"], 6), format_number(fit["chi2_reduced"], 6),
                fit["error_method"], str(fit["bootstrap_used"]),
            ]
        elif analysis.mode == HETNOE:
            h = analysis.hetnoe[p]
            row += [
                format_number(h["I_ref"], 6), format_number(h["I_ref_err"], 6),
                format_number(h["I_sat"], 6), format_number(h["I_sat_err"], 6),
                format_number(h["noe"], 6), format_number(h["noe_err"], 6),
                format_number(h["noe_ci"][0], 6), format_number(h["noe_ci"][1], 6),
                format_number(h["enhancement"], 6), format_number(h["enhancement_err"], 6),
                format_number(h["enhancement_ci"][0], 6), format_number(h["enhancement_ci"][1], 6),
                h["error_method"], str(h["bootstrap_used"]),
            ]
        else:
            r2 = analysis.r2eff[p]
            finite = r2["r2"][np.isfinite(r2["r2"])]
            row += [
                format_number(r2["I0"], 6), format_number(r2["I0_err"], 6),
                format_number(np.mean(finite) if len(finite) else np.nan, 6),
                format_number(np.min(finite) if len(finite) else np.nan, 6),
                format_number(np.max(finite) if len(finite) else np.nan, 6),
                r2.get("error_method", "error propagation"),
            ]
        row += [format_number(np.nanmean(analysis.errors[p]), 6), analysis.error_source[p]]
        rows.append(row)

    return headers, rows


class RegionDragger:
    """Drag out a rectangle on an axes and report [xmin, xmax, ymin, ymax]."""

    def __init__(self, get_axes, canvas, on_done):
        self.get_axes = get_axes
        self.canvas = canvas
        self.on_done = on_done
        self.start = None
        self.patch = None

    def press(self, event):
        axes = self.get_axes()
        if event.inaxes is not axes or event.xdata is None:
            return False
        self.start = (event.xdata, event.ydata)
        self.patch = patches.Rectangle(self.start, 0, 0, lw=1, edgecolor="red",
                                       facecolor="none", ls="--")
        axes.add_patch(self.patch)
        self.canvas.draw_idle()
        return True

    def motion(self, event):
        if self.start is None:
            return False
        if event.inaxes is self.get_axes() and event.xdata is not None:
            self.patch.set_width(event.xdata - self.start[0])
            self.patch.set_height(event.ydata - self.start[1])
            self.canvas.draw_idle()
        return True

    def release(self, event):
        if self.start is None:
            return False
        if event.inaxes is self.get_axes() and event.xdata is not None:
            end = (event.xdata, event.ydata)
        else:
            end = (self.start[0] + self.patch.get_width(),
                   self.start[1] + self.patch.get_height())
        x0, y0 = self.start
        self.start = None
        try:
            self.patch.remove()
        except (ValueError, AttributeError, NotImplementedError):
            pass
        self.patch = None

        xmin, xmax = sorted([x0, end[0]])
        ymin, ymax = sorted([y0, end[1]])
        if xmax > xmin and ymax > ymin:
            self.on_done([xmin, xmax, ymin, ymax])
        return True


def message(parent, text, title="Pseudo-3D fit", style=wx.OK):
    dlg = wx.MessageDialog(parent, text, title, style)
    result = dlg.ShowModal()
    dlg.Destroy()
    return result


# --------------------------------------------------------------------------- #
# The bore-style window for loading peaks and starting a fit
# --------------------------------------------------------------------------- #

# --------------------------------------------------------------------------- #
# The bore-style window for loading peaks and starting a fit
# --------------------------------------------------------------------------- #


class Pseudo3DFitBore(wx.Frame):
    """
    Shows a plane (or the sum of the planes) of a pseudo-3D with the intensity
    through the pseudo dimension at the clicked position. 2D peaks can be read
    in or picked, selected, moved, snapped to their local maxima and fitted
    globally through all planes.

    The pseudo dimension is the Z dimension of the 3D window, so the data
    orientation there should have the pseudo dimension as Z.
    """

    def __init__(self, title, parent):
        self.main_frame = parent

        displays = (wx.Display(i) for i in range(wx.Display.GetCount()))
        sizes = [display.GetGeometry().GetSize() for display in displays]
        self.display_index = max(wx.Display.GetFromWindow(parent), 0)
        self.display_index_current = self.display_index
        self.width = int(1.0 * sizes[self.display_index][0])
        self.height = int(0.875 * sizes[self.display_index][1])
        wx.Frame.__init__(self, parent=parent, title=title, size=(self.width, self.height))

        self.panel_bore = wx.Panel(self, -1)
        self.main_sizer = wx.BoxSizer(wx.VERTICAL)
        self.panel_bore.SetSizer(self.main_sizer)

        self.fig_bore = Figure()
        self.canvas_bore = FigCanvas(self.panel_bore, -1, self.fig_bore)
        self.toolbar_bore = NavigationToolbar(self.canvas_bore)
        self.main_sizer.Add(self.canvas_bore, 10, wx.EXPAND)
        self.main_sizer.Add(self.toolbar_bore, 0, wx.EXPAND)

        self.peaks = {"peak_name": [], "shift1": [], "shift2": []}
        self.peaklist_file = ""
        self.selected_region = None
        self.selected_indexes = []
        self.cross_position = None
        self.x_val = 10.0
        self.sum_cache = (None, None)
        self.points = None
        self.result_windows = []
        # Windows showing saved fits against residue number
        self.residue_windows = []

        # The file the peaklist was loaded from or last saved as, and whether
        # it has been changed since
        self.peaklist_path = ""
        self.unsaved_changes = False

        # The peaks as they were last loaded or saved (None if never), and the
        # earlier states of the peaks which can be gone back to
        self.saved_peaks = None
        self.undo_stack = []
        self.move_original = {}

        # The peak mode which is on: None, "group" (select a group) or "move"
        self.mode = None
        self.move_start = None
        self.move_initial = {}
        self.release_key = None

        self.make_controls()
        self.make_shortcuts()

        self.ax, self.ax_trace = self.fig_bore.subplots(
            1, 2, gridspec_kw={"width_ratios": [3, 1.4]}
        )
        self.dragger = RegionDragger(lambda: self.ax, self.canvas_bore, self.on_region_selected)
        self.canvas_bore.mpl_connect("button_press_event", self.on_press)
        self.canvas_bore.mpl_connect("motion_notify_event", self.on_motion)
        self.canvas_bore.mpl_connect("button_release_event", self.on_release)
        self.canvas_bore.mpl_connect("key_press_event", self.on_key)

        self.draw_plane(reset_limits=True)
        self.draw_trace()

        self.Show()
        self.Centre()
        # Resize to ensure that the canvas gets the correct DPI of the current display
        w, h = self.GetSize()
        self.SetSize(w + 1, h)
        self.SetSize(w, h)
        # Bind method to check/resize the window when the frame is moved
        self.Bind(wx.EVT_MOVE, self.OnMoveFrame)

        # Bind method to resize the window when the frame is resized
        self.Bind(wx.EVT_SIZE, self.OnSizeFrame)

        # Offer to save a peaklist with unsaved changes when the window is closed
        self.Bind(wx.EVT_CLOSE, self.OnClose)

    # ---------------------------------------------------- frame handling ----

    def OnMoveFrame(self, event):
        # Get the new default display if the frame is moved
        displays = (wx.Display(i) for i in range(wx.Display.GetCount()))
        sizes = [display.GetGeometry().GetSize() for display in displays]
        display_index = wx.Display.GetFromWindow(self)
        if display_index != wx.NOT_FOUND and display_index != self.display_index_current:
            self.display_index_current = display_index
            self.width = int(1.0 * sizes[display_index][0])
            self.height = int(0.875 * sizes[display_index][1])
            self.SetSize((self.width, self.height))
            self.canvas_bore.SetSize(
                (
                    int(self.width * 0.0104),
                    int((self.height - self.bore_sizer.GetMinSize()[1] - 100) * 0.0104),
                )
            )
            self.fig_bore.set_size_inches(
                self.width * 0.0104,
                (self.height - self.bore_sizer.GetMinSize()[1] - 100) * 0.0104,
            )
        # Resize to ensure that the canvas gets the correct DPI of the current display
        w, h = self.GetSize()
        self.SetSize(w + 1, h)
        self.SetSize(w, h)
        self.UpdateBoreFrame()

        event.Skip()

    def OnSizeFrame(self, event):
        # Get the new frame size
        self.width, self.height = self.GetSize()
        self.SetSize((self.width, self.height))
        self.canvas_bore.SetSize(
            (
                int(self.width * 0.0104),
                int((self.height - self.bore_sizer.GetMinSize()[1] - 100) * 0.0104),
            )
        )
        self.fig_bore.set_size_inches(
            self.width * 0.0104,
            (self.height - self.bore_sizer.GetMinSize()[1] - 100) * 0.0104,
        )
        self.UpdateBoreFrame()
        event.Skip()

    def UpdateBoreFrame(self):
        self.canvas_bore.draw()
        self.canvas_bore.Refresh()
        self.canvas_bore.Update()
        self.panel_bore.Refresh()
        self.panel_bore.Update()

    # ------------------------------------------------------------ controls --

    def make_controls(self):
        p = self.panel_bore
        self.bore_sizer = wx.BoxSizer(wx.VERTICAL)

        # Display
        box = wx.StaticBox(p, -1, "Display")
        display = wx.StaticBoxSizer(box, wx.HORIZONTAL)
        self.dimension_text = wx.StaticText(box, -1, "")
        self.view_choice = wx.Choice(box, choices=[])
        self.view_choice.Bind(wx.EVT_CHOICE, lambda e: self.draw_plane())
        self.contour_slider = FloatSlider(box, id=-1, value=1, minval=0, maxval=3,
                                          res=0.05, size=(200, 25))
        self.contour_slider.Bind(wx.EVT_SLIDER, self.OnContour)
        refresh = wx.Button(box, label="Refresh from 3D window")
        refresh.Bind(wx.EVT_BUTTON, lambda e: self.refresh())
        for item in [wx.StaticText(box, -1, "Show:"), self.view_choice,
                     wx.StaticText(box, -1, "Contour start = max/x:"),
                     self.contour_slider, refresh, self.dimension_text]:
            display.Add(item, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)

        # Peaks
        box = wx.StaticBox(p, -1, "2D peaks (shortcuts: Cmd/Ctrl + key in brackets)")
        peaks = wx.StaticBoxSizer(box, wx.VERTICAL)
        row1 = wx.BoxSizer(wx.HORIZONTAL)
        row2 = wx.BoxSizer(wx.HORIZONTAL)

        load = wx.Button(box, label="Load 2D peaklist")
        load.Bind(wx.EVT_BUTTON, self.OnLoadPeaklist)
        self.peaklist_text = wx.StaticText(box, -1, "No peaks")
        self.threshold_box = wx.TextCtrl(box, value="10.0", size=(50, -1))
        pick = wx.Button(box, label="Pick peaks on shown plane")
        pick.Bind(wx.EVT_BUTTON, self.OnPickPeaks)
        self.save_peaks_button = wx.Button(box, label="Save Peaklist As... (s)")
        self.save_peaks_button.Bind(wx.EVT_BUTTON, lambda e: self.save_peaklist_as())
        self.save_peaks_button.SetToolTip(
            "Save the peaks as they are now (after moving, snapping or using the "
            "fitted positions) into a new 2D peaklist file, in the same format as "
            "the 2D Peak List window so that it can be loaded there or here again."
        )
        for item in [load, self.peaklist_text, wx.StaticText(box, -1, "Threshold (%):"),
                     self.threshold_box, pick, self.save_peaks_button]:
            row1.Add(item, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)

        self.group_toggle = wx.ToggleButton(box, label="Select Peak Group (g)")
        self.group_toggle.Bind(
            wx.EVT_TOGGLEBUTTON,
            lambda e: self.set_mode("group" if self.group_toggle.GetValue() else None),
        )
        self.group_toggle.SetToolTip(
            "Drag a box over the spectrum to select the peaks inside it. Hold shift "
            "to add to the selection. A single peak can also be selected by "
            "clicking it (shift-click adds or removes it)."
        )
        self.add_toggle = wx.ToggleButton(box, label="Add Peaks (a)")
        self.add_toggle.Bind(
            wx.EVT_TOGGLEBUTTON,
            lambda e: self.set_mode("add" if self.add_toggle.GetValue() else None),
        )
        self.add_toggle.SetToolTip(
            "While this is on, clicking the spectrum adds a peak there. The new peak "
            "is selected so that it can be moved, snapped or renamed straight away."
        )
        rename = wx.Button(box, label="Rename Peak (n)")
        rename.Bind(wx.EVT_BUTTON, self.OnRenamePeak)
        rename.SetToolTip("Rename the selected peak (double-clicking a peak does the same).")
        exclude = wx.Button(box, label="Exclude/Include (e)")
        exclude.Bind(wx.EVT_BUTTON, self.OnToggleExclude)
        exclude.SetToolTip(
            "Leave the selected peaks out of the fit, or put them back. Excluded peaks "
            "are drawn as hollow grey circles and are saved with the peaklist."
        )
        self.add_at_max_box = wx.CheckBox(box, -1, "Add at local max")
        self.add_at_max_box.SetToolTip("Put new peaks on the nearest maximum of the "
                                       "plane which is shown.")
        self.name_new_box = wx.CheckBox(box, -1, "Ask for names")
        self.name_new_box.SetToolTip("Ask for a name for each peak which is added "
                                     "(e.g. 2QH-N), rather than naming it automatically.")
        self.move_toggle = wx.ToggleButton(box, label="Move Peaks (m)")
        self.move_toggle.Bind(
            wx.EVT_TOGGLEBUTTON,
            lambda e: self.set_mode("move" if self.move_toggle.GetValue() else None),
        )
        self.move_toggle.SetToolTip(
            "Move the selected peaks. A single selected peak goes to where the "
            "spectrum is clicked and follows a drag. Several selected peaks are "
            "dragged together."
        )
        snap = wx.Button(box, label="Move to local max (k)")
        snap.Bind(wx.EVT_BUTTON, self.OnSnapToMaximum)
        snap.SetToolTip(
            "Move each selected peak to its nearest local maximum on the plane "
            "which is shown (the sum of all planes if that is shown)."
        )
        remove = wx.Button(box, label="Remove Peaks (r)")
        remove.Bind(wx.EVT_BUTTON, self.OnRemovePeaks)
        remove.SetToolTip(
            "Remove the selected peaks from the peaklist. Delete or backspace does "
            "the same when the cursor is over the spectrum. This can be undone."
        )
        self.undo_button = wx.Button(box, label="Undo (u)")
        self.undo_button.Bind(wx.EVT_BUTTON, self.OnUndo)
        self.undo_button.Enable(False)
        clear = wx.Button(box, label="Clear selection")
        clear.Bind(wx.EVT_BUTTON, self.OnClearSelection)
        self.selection_text = wx.StaticText(box, -1, "0 selected", size=(80, -1))
        fit_selected = wx.Button(box, label="Fit selected peaks")
        fit_selected.Bind(wx.EVT_BUTTON, lambda e: self.run_fit(selected_only=True))
        fit_all = wx.Button(box, label="Fit all peaks")
        fit_all.Bind(wx.EVT_BUTTON, lambda e: self.run_fit(selected_only=False))
        for item in [self.add_toggle, self.group_toggle, self.move_toggle, snap, rename,
                     exclude, remove, self.undo_button]:
            row2.Add(item, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)

        row3 = wx.BoxSizer(wx.HORIZONTAL)
        for item in [self.add_at_max_box, self.name_new_box, clear, self.selection_text,
                     fit_selected, fit_all]:
            row3.Add(item, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)

        peaks.Add(row1, 0, wx.ALIGN_CENTER_HORIZONTAL)
        peaks.Add(row2, 0, wx.ALIGN_CENTER_HORIZONTAL)
        peaks.Add(row3, 0, wx.ALIGN_CENTER_HORIZONTAL)


        # Pseudo dimension
        box = wx.StaticBox(p, -1, "Pseudo dimension (one value per plane, in the order of the data)")
        pseudo = wx.StaticBoxSizer(box, wx.VERTICAL)
        pseudo_row1 = wx.BoxSizer(wx.HORIZONTAL)
        pseudo_row2 = wx.BoxSizer(wx.HORIZONTAL)

        self.mode_choice = wx.Choice(box, choices=ANALYSIS_MODES)
        self.mode_choice.SetSelection(0)
        self.mode_choice.Bind(wx.EVT_CHOICE, self.OnModeChoice)

        self.input_choice = wx.Choice(box, choices=[DELAY_INPUT, COUNTER_INPUT])
        self.input_choice.SetSelection(0)
        self.input_choice.Bind(wx.EVT_CHOICE, self.OnModeChoice)
        self.input_choice.SetToolTip(
            "Delay list: the relaxation delay of each plane.\n"
            "Counter list \u00d7 loop duration: the number of times the relaxation "
            "loop is run in each plane (e.g. a Bruker vclist), with the delay of "
            "each plane being its counter multiplied by the loop duration."
        )

        self.values_label = wx.StaticText(box, -1, "Delays (s):", size=(150, -1))
        self.values_box = wx.TextCtrl(box, value="", size=(380, -1))
        self.values_box.Bind(wx.EVT_TEXT, self.OnValuesChanged)
        self.load_values_button = wx.Button(box, label="Load list...")
        self.load_values_button.Bind(wx.EVT_BUTTON, self.OnLoadValues)

        self.loop_label = wx.StaticText(box, -1, "Loop duration:")
        self.loop_box = wx.TextCtrl(box, value="", size=(70, -1))
        self.loop_box.Bind(wx.EVT_TEXT, self.OnValuesChanged)
        self.loop_box.SetToolTip(
            "The duration of one pass of the relaxation loop, e.g. for a CPMG-based "
            "T2 loop the total length of one loop of echoes and pulses."
        )
        self.loop_units = wx.Choice(box, choices=[name for name, size in LOOP_UNITS])
        self.loop_units.SetSelection(1)  # ms
        self.loop_units.Bind(wx.EVT_CHOICE, self.OnValuesChanged)

        self.t_relax_label = wx.StaticText(box, -1, "T relax (s):")
        self.t_relax_box = wx.TextCtrl(box, value="0.04", size=(60, -1))

        # Heteronuclear NOE: which plane is the reference and which is saturated
        self.noe_ref_label = wx.StaticText(box, -1, "Reference plane:")
        self.noe_ref_choice = wx.Choice(box, choices=[])
        self.noe_ref_choice.SetToolTip("The plane recorded without saturation (I_ref).")
        self.noe_sat_label = wx.StaticText(box, -1, "Saturation plane:")
        self.noe_sat_choice = wx.Choice(box, choices=[])
        self.noe_sat_choice.SetToolTip("The plane recorded with saturation (I_sat).")
        self.noe_swap_button = wx.Button(box, label="Swap")
        self.noe_swap_button.Bind(wx.EVT_BUTTON, self.OnSwapNoePlanes)
        for choice in [self.noe_ref_choice, self.noe_sat_choice]:
            choice.Bind(wx.EVT_CHOICE, self.OnValuesChanged)

        self.values_info = wx.StaticText(box, -1, "")

        for item in [self.mode_choice, self.input_choice, self.values_label,
                     self.values_box, self.load_values_button]:
            pseudo_row1.Add(item, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)
        for item in [self.loop_label, self.loop_box, self.loop_units,
                     self.t_relax_label, self.t_relax_box,
                     self.noe_ref_label, self.noe_ref_choice,
                     self.noe_sat_label, self.noe_sat_choice, self.noe_swap_button,
                     self.values_info]:
            pseudo_row2.Add(item, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)
        pseudo.Add(pseudo_row1, 0, wx.ALIGN_CENTER_HORIZONTAL)
        pseudo.Add(pseudo_row2, 0, wx.ALIGN_CENTER_HORIZONTAL)


        # Errors of the rates
        box = wx.StaticBox(p, -1, "Errors of the relaxation rates / R2,eff")
        errors = wx.StaticBoxSizer(box, wx.HORIZONTAL)
        self.bootstrap_box = wx.CheckBox(box, -1, "Bootstrap errors")
        self.bootstrap_box.SetValue(True)
        self.bootstrap_box.SetToolTip(
            "Estimate the errors of R, T and I0 (and R2,eff) by bootstrapping rather "
            "than from the covariance matrix of the fit. The errors are the standard "
            "deviations of the bootstrap distributions and {:g}% percentile confidence "
            "intervals are given as well.".format(CONFIDENCE)
        )
        self.bootstrap_samples_box = wx.TextCtrl(box, value="1000", size=(60, -1))
        self.bootstrap_method_choice = wx.Choice(box, choices=BOOTSTRAP_METHODS)
        self.bootstrap_method_choice.SetSelection(0)
        self.bootstrap_method_choice.SetToolTip(
            "Automatic: Monte Carlo when the intensity errors come from repeated "
            "planes, otherwise residual resampling.\n"
            "Monte Carlo: best fit + Gaussian noise with the intensity errors.\n"
            "Residual resampling: best fit + the residuals of the fit, resampled "
            "with replacement.\nCPMG R2,eff always uses Monte Carlo."
        )
        self.bootstrap_seed_box = wx.TextCtrl(box, value="", size=(60, -1))
        self.bootstrap_seed_box.SetToolTip(
            "An integer makes the bootstrap reproducible. Leave blank for a random seed."
        )
        
        self.residue_folders_button = wx.Button(box, label="Plot fit folders vs residue...")
        self.residue_folders_button.Bind(wx.EVT_BUTTON, self.OnResidueFromFolders)
        self.residue_folders_button.SetToolTip(
            "Plot saved fits (relaxation rates or hetNOEs) against residue number without "
            "fitting again. Choose one or more fits folders, e.g. two conditions of the "
            "same protein, and give each one a name."
        )

        self.chemex_folders_button = wx.Button(box, label="ChemEx on CPMG fit folders...")
        self.chemex_folders_button.Bind(
            wx.EVT_BUTTON, lambda e: self.residue_windows.append(ChemExWindow(self, [])))
        self.chemex_folders_button.SetToolTip(
            "Fit saved CPMG fits folders (one per field) with ChemEx without fitting again.")

        for item in [self.bootstrap_box, wx.StaticText(box, -1, "Samples:"),
                     self.bootstrap_samples_box, wx.StaticText(box, -1, "Method:"),
                     self.bootstrap_method_choice, wx.StaticText(box, -1, "Seed:"),
                     self.bootstrap_seed_box]:
            errors.Add(item, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)
        errors.AddSpacer(20)
        errors.Add(self.residue_folders_button, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)
        errors.AddSpacer(20)
        errors.Add(self.chemex_folders_button, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)


        for sizer in [display, peaks, pseudo, errors]:
            self.bore_sizer.Add(sizer, 0, wx.ALIGN_CENTER_HORIZONTAL | wx.ALL, 3)
        self.main_sizer.Add(self.bore_sizer, 0, wx.ALIGN_CENTER_HORIZONTAL)

        self.OnModeChoice(None)

    def make_shortcuts(self):
        """Cmd+key on a Mac, Ctrl+key elsewhere (wx.ACCEL_CTRL is Cmd on a Mac)."""
        ids = {key: wx.NewIdRef() for key in "GMKSRUANE"}
        self.SetAcceleratorTable(wx.AcceleratorTable(
            [(wx.ACCEL_CTRL, ord(key), ids[key]) for key in ids]
        ))
        self.Bind(wx.EVT_MENU, lambda e: self.toggle_mode("group"), id=ids["G"])
        self.Bind(wx.EVT_MENU, lambda e: self.toggle_mode("move"), id=ids["M"])
        self.Bind(wx.EVT_MENU, lambda e: self.toggle_mode("add"), id=ids["A"])
        self.Bind(wx.EVT_MENU, self.OnSnapToMaximum, id=ids["K"])
        self.Bind(wx.EVT_MENU, lambda e: self.save_peaklist_as(), id=ids["S"])
        self.Bind(wx.EVT_MENU, self.OnRemovePeaks, id=ids["R"])
        self.Bind(wx.EVT_MENU, self.OnUndo, id=ids["U"])
        self.Bind(wx.EVT_MENU, self.OnRenamePeak, id=ids["N"])
        self.Bind(wx.EVT_MENU, self.OnToggleExclude, id=ids["E"])

    # ------------------------------------------------------- peak modes ----

    def toggle_mode(self, mode):
        self.set_mode(None if self.mode == mode else mode)

    def set_mode(self, mode):
        """
        Only one of adding peaks, selecting a group and moving peaks can be on
        at a time, and none of them works while pan or zoom is on.
        """
        if mode == "move" and len(self.selected_indexes) == 0:
            message(self, "There are no peaks selected. Please select a peak (click it) "
                    "or a group of peaks (Select Peak Group) and try again.")
            mode = None

        self.mode = mode
        self.move_start = None
        self.add_toggle.SetValue(mode == "add")
        self.group_toggle.SetValue(mode == "group")
        self.move_toggle.SetValue(mode == "move")
        if mode is not None:
            turn_off_navigation(self.toolbar_bore)

    def OnClearSelection(self, event):
        self.selected_indexes = []
        self.selected_region = None
        if self.mode == "move":
            self.set_mode(None)
        self.draw_plane()

    def OnSnapToMaximum(self, event):
        if len(self.selected_indexes) == 0:
            message(self, "There are no peaks selected. Please select a peak or a group "
                    "of peaks and try again.")
            return
        self.push_undo()
        plane = self.find_shown_plane()
        x, y = self.find_axes()
        for index in self.selected_indexes:
            i = int(np.argmin(np.abs(x - self.peaks["shift1"][index])))
            j = int(np.argmin(np.abs(y - self.peaks["shift2"][index])))
            i, j = walk_to_local_maximum(plane, i, j)
            self.peaks["shift1"][index] = float(x[i])
            self.peaks["shift2"][index] = float(y[j])
        if len(self.selected_indexes) == 1:
            index = self.selected_indexes[0]
            self.cross_position = (self.peaks["shift1"][index], self.peaks["shift2"][index])
        self.mark_changed()
        self.draw_plane()
        self.draw_trace()

    def start_move(self, event):
        if len(self.selected_indexes) == 0:
            return
        self.push_undo()
        self.move_start = (event.xdata, event.ydata)
        self.move_original = {
            i: (self.peaks["shift1"][i], self.peaks["shift2"][i])
            for i in self.selected_indexes
        }
        self.move_initial = dict(self.move_original)
        if len(self.selected_indexes) == 1:
            # A single peak goes to where the spectrum was clicked
            self.move_initial[self.selected_indexes[0]] = self.move_start
            self.update_moved_peaks(*self.move_start)

    def update_moved_peaks(self, x, y):
        dx, dy = x - self.move_start[0], y - self.move_start[1]
        for i, (a, b) in self.move_initial.items():
            self.peaks["shift1"][i] = a + dx
            self.peaks["shift2"][i] = b + dy
        if self.points is not None:
            self.points.set_offsets(np.c_[self.peaks["shift1"], self.peaks["shift2"]])
        self.canvas_bore.draw_idle()

    def continue_move(self, event):
        if self.move_start is None:
            return False
        if event.inaxes is self.ax and event.xdata is not None:
            self.update_moved_peaks(event.xdata, event.ydata)
        return True

    def finish_move(self, event):
        if self.move_start is None:
            return False
        self.continue_move(event)
        self.move_start = None
        if len(self.selected_indexes) == 1:
            index = self.selected_indexes[0]
            self.cross_position = (self.peaks["shift1"][index], self.peaks["shift2"][index])
        moved = any(
            (self.peaks["shift1"][i], self.peaks["shift2"][i]) != start
            for i, start in self.move_original.items()
        )
        if moved:
            self.mark_changed()
        elif len(self.undo_stack) > 0:
            # Nothing moved, so there is nothing to undo
            self.undo_stack.pop()
            self.update_undo_button()
        self.draw_plane()
        self.draw_trace()
        return True

    # -------------------------------------------------------------- data ----

    def find_data(self):
        return self.main_frame.nmrdata.data

    def find_axes(self):
        data = self.find_data()
        x = np.asarray(getattr(self.main_frame, "new_x_ppms", self.main_frame.ppms_0), float)
        y = np.asarray(getattr(self.main_frame, "new_y_ppms", self.main_frame.ppms_1), float)
        if len(x) != data.shape[1] or len(y) != data.shape[2]:
            x = np.asarray(self.main_frame.ppms_0, float)
            y = np.asarray(self.main_frame.ppms_1, float)
        return x, y

    def find_axis_labels(self):
        try:
            return [self.main_frame.ax.get_xlabel(), self.main_frame.ax.get_ylabel()]
        except (AttributeError, RuntimeError):
            return ["", ""]

    def find_plane_count(self):
        return self.find_data().shape[0]

    def find_shown_plane(self):
        """The 2D data which is drawn: the sum of all planes or one plane."""
        data = self.find_data()
        selection = self.view_choice.GetSelection()
        if selection <= 0:
            key = (id(data), data.shape)
            if self.sum_cache[0] != key:
                self.sum_cache = (key, np.real(data).sum(axis=0))
            return self.sum_cache[1]
        return np.real(data[selection - 1])

    def find_mode(self):
        return self.mode_choice.GetStringSelection()


    def find_input_type(self):
        """How the values are given. CPMG frequencies are always given directly."""
        if self.find_mode() != RELAXATION:
            return DELAY_INPUT
        return self.input_choice.GetStringSelection()

    def read_loop_duration(self, quiet=True):
        """The loop duration in seconds, or None if it has not been given properly."""
        try:
            value = float(self.loop_box.GetValue())
        except ValueError:
            value = np.nan
        if not np.isfinite(value) or value <= 0:
            if not quiet:
                message(self, "Please give the duration of one relaxation loop as a "
                        "number greater than zero.")
            return None
        return value * LOOP_UNITS[self.loop_units.GetSelection()][1]

    def parse_list(self, text):
        """The entries of the list box, as counters or as values."""
        if self.find_input_type() == COUNTER_INPUT:
            return parse_counter_list(text)
        return parse_value_list(text)

    def read_pseudo_values(self, quiet=True):
        """
        The value of each plane (delays in s, CPMG frequencies in Hz, or plane
        numbers for hetNOE), with the counters and loop duration when the delays
        were given that way, and the reference/saturation planes for hetNOE.
        None if anything is wrong.
        """
        nz = self.find_plane_count()

        if self.find_mode() == HETNOE:
            planes = self.read_noe_planes(quiet)
            if planes is None:
                return None
            return {"values": np.arange(1, nz + 1, dtype=float), "counters": None,
                    "loop_duration": None, "ref_plane": planes[0], "sat_plane": planes[1]}

        counter_mode = self.find_input_type() == COUNTER_INPUT
        try:
            entries = self.parse_list(self.values_box.GetValue())
        except ValueError as error:
            if not quiet:
                message(self, "The list could not be read: {}.".format(error))
            return None
        if len(entries) != nz:
            if not quiet:
                message(self, "{} {} have been given but the data has {} planes. Please "
                        "give one per plane, in the order of the data.".format(
                            len(entries), "counters" if counter_mode else "values", nz))
            return None

        if not counter_mode:
            return {"values": np.asarray(entries, dtype=float), "counters": None,
                    "loop_duration": None}

        loop = self.read_loop_duration(quiet)
        if loop is None:
            return None
        return {"values": entries.astype(float) * loop, "counters": entries,
                "loop_duration": loop}

    def read_values(self, quiet=True):
        pseudo = self.read_pseudo_values(quiet)
        return None if pseudo is None else pseudo["values"]

    def read_noe_planes(self, quiet=True):
        """(reference plane, saturation plane) for hetNOE data, or None."""
        nz = self.find_plane_count()
        ref = self.noe_ref_choice.GetSelection()
        sat = self.noe_sat_choice.GetSelection()
        if nz < 2 or ref < 0 or sat < 0 or ref == sat:
            if not quiet:
                message(self, "A heteronuclear NOE needs a reference and a saturation "
                        "plane, which must be different planes (the data has {} "
                        "plane{}).".format(nz, "" if nz == 1 else "s"))
            return None
        return ref, sat

    def OnSwapNoePlanes(self, event):
        ref = self.noe_ref_choice.GetSelection()
        sat = self.noe_sat_choice.GetSelection()
        self.noe_ref_choice.SetSelection(sat)
        self.noe_sat_choice.SetSelection(ref)
        self.OnValuesChanged(None)

    def read_t_relax(self):
        try:
            t = float(self.t_relax_box.GetValue())
            if t > 0:
                return t
        except ValueError:
            pass
        message(self, "The relaxation time T relax must be a number greater than zero (in s).")
        return None

    def read_bootstrap(self):
        """(True, settings or None when it is off), or (False, None) if a box is wrong."""
        if not self.bootstrap_box.GetValue():
            return True, None
        try:
            samples = int(float(self.bootstrap_samples_box.GetValue()))
            if samples < 100:
                raise ValueError
        except ValueError:
            message(self, "The number of bootstrap samples must be a whole number of at "
                    "least 100 (1000 or more is recommended for {:g}% intervals)."
                    .format(CONFIDENCE))
            return False, None
        seed_text = self.bootstrap_seed_box.GetValue().strip()
        try:
            seed = int(seed_text) if seed_text != "" else None
        except ValueError:
            message(self, "The bootstrap seed must be a whole number, or left blank.")
            return False, None
        return True, {"samples": samples,
                      "method": self.bootstrap_method_choice.GetStringSelection(),
                      "seed": seed}

    def find_hz_per_ppm(self):
        out = []
        for name, flag in [("uc0", "ppm_axis_0"), ("uc1", "ppm_axis_1")]:
            uc = getattr(self.main_frame, name, None)
            if uc is None or getattr(self.main_frame, flag, True) == False:
                out.append(None)
                continue
            try:
                ppm = uc.ppm(1) - uc.ppm(0)
                hz = uc.hz(1) - uc.hz(0)
                out.append(abs(hz / ppm) if ppm != 0 else None)
            except Exception:
                out.append(None)
        return out

    # ----------------------------------------------------------- drawing ----

    def refresh(self):
        self.sum_cache = (None, None)
        self.draw_plane(reset_limits=True)
        self.draw_trace()

    def update_view_choice(self):
        nz = self.find_plane_count()
        if self.view_choice.GetCount() != nz + 1:
            self.view_choice.SetItems(["Sum of all planes"] +
                                      ["Plane {}".format(i + 1) for i in range(nz)])
            self.view_choice.SetSelection(1)
        if self.noe_ref_choice.GetCount() != nz:
            items = ["Plane {}".format(i + 1) for i in range(nz)]
            self.noe_ref_choice.SetItems(items)
            self.noe_sat_choice.SetItems(items)
            self.noe_ref_choice.SetSelection(0)
            self.noe_sat_choice.SetSelection(1 if nz > 1 else 0)
        try:
            z_name = self.main_frame.z_label.GetLabel()
        except (AttributeError, RuntimeError):
            z_name = "Z"
        self.dimension_text.SetLabel("Pseudo dimension: {} ({} planes)".format(z_name, nz))
        self.OnValuesChanged(None)

    def draw_plane(self, reset_limits=False):
        self.update_view_choice()
        x, y = self.find_axes()
        if not reset_limits:
            xlim, ylim = self.ax.get_xlim(), self.ax.get_ylim()
        self.ax.clear()

        plane = self.find_shown_plane()
        start = np.max(np.abs(plane)) / self.x_val
        levels = start * 1.2 ** np.arange(20)
        X, Y = np.meshgrid(y, x)
        linewidth = getattr(self.main_frame, "contour_linewidth", 0.5)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            self.ax.contour(Y, X, plane, levels, colors=getattr(self.main_frame, "cmap", "#e41a1c"),
                            linewidths=linewidth)
            self.ax.contour(Y, X, plane, -levels[::-1],
                            colors=getattr(self.main_frame, "cmap_neg", "#377eb8"),
                            linewidths=linewidth)

        self.points = None
        if len(self.peaks["peak_name"]) > 0:
            pad_peaks(self.peaks)
            faces, edges = [], []
            for i, excluded in enumerate(self.peaks["excluded"]):
                colour = "darkviolet" if i in self.selected_indexes else "k"
                if excluded:
                    # Hollow: left out of the fit
                    faces.append("none")
                    edges.append(colour if i in self.selected_indexes else "grey")
                else:
                    faces.append(colour)
                    edges.append(colour)
            self.points = self.ax.scatter(self.peaks["shift1"], self.peaks["shift2"],
                                          s=14, facecolors=faces, edgecolors=edges,
                                          linewidths=1, zorder=3, picker=5)
        self.annotation = self.ax.annotate("", xy=(0, 0), xytext=(15, 15),
                                           textcoords="offset points",
                                           bbox=dict(boxstyle="round", fc="w"),
                                           arrowprops=dict(arrowstyle="->"))
        self.annotation.set_visible(False)

        if self.selected_region is not None:
            xmin, xmax, ymin, ymax = self.selected_region
            self.ax.add_patch(patches.Rectangle((xmin, ymin), xmax - xmin, ymax - ymin,
                                                lw=1, edgecolor="darkviolet",
                                                facecolor="none", ls="--"))
        if self.cross_position is not None:
            self.ax.plot(*self.cross_position, marker="X", color="k", zorder=4)

        labels = self.find_axis_labels()
        self.ax.set_xlabel(labels[0])
        self.ax.set_ylabel(labels[1])

        if reset_limits:
            try:
                self.ax.set_xlim(*self.main_frame.x_limits(x))
                self.ax.set_ylim(*self.main_frame.y_limits(y))
            except (AttributeError, TypeError):
                self.ax.set_xlim(max(x), min(x))
                self.ax.set_ylim(max(y), min(y))
        else:
            self.ax.set_xlim(xlim)
            self.ax.set_ylim(ylim)

        title = self.view_choice.GetStringSelection()
        if self.peaklist_file:
            title += " - " + os.path.basename(self.peaklist_file)
        self.ax.set_title(title, fontsize=10)

        self.selection_text.SetLabel("{} selected".format(len(self.selected_indexes)))
        self.canvas_bore.draw_idle()

    def draw_trace(self):
        self.ax_trace.clear()
        if self.cross_position is None:
            self.ax_trace.text(0.5, 0.5, "Click the spectrum to see\nthe intensity through\n"
                               "the pseudo dimension", ha="center", va="center",
                               transform=self.ax_trace.transAxes)
            self.canvas_bore.draw_idle()
            return

        data = self.find_data()
        x, y = self.find_axes()
        i = int(np.argmin(np.abs(x - self.cross_position[0])))
        j = int(np.argmin(np.abs(y - self.cross_position[1])))
        trace = np.real(data[:, i, j])

        values = self.read_values(quiet=True)
        if values is None:
            values, label = np.arange(1, len(trace) + 1), "Plane"
        else:
            label = value_axis_label(self.find_mode())

        self.ax_trace.plot(values, trace, "o-", ms=3, lw=0.8, color="tab:red")
        shown = self.view_choice.GetSelection() - 1
        if 0 <= shown < len(trace):
            self.ax_trace.plot(values[shown], trace[shown], "o", mfc="none", mec="k", ms=9)
        self.ax_trace.axhline(0, color="grey", lw=0.5)
        self.ax_trace.set_xlabel(label)
        self.ax_trace.set_ylabel("Intensity")
        self.ax_trace.set_title("At ({:.3f}, {:.3f})".format(x[i], y[j]), fontsize=10)
        self.canvas_bore.draw_idle()

    # ------------------------------------------------------------ events ----

    def OnContour(self, event):
        self.x_val = 10 ** float(self.contour_slider.GetValue())
        self.draw_plane()


    def OnModeChoice(self, event):
        mode = self.find_mode()
        relaxation = mode == RELAXATION
        hetnoe = mode == HETNOE
        counter_mode = self.find_input_type() == COUNTER_INPUT

        self.input_choice.Enable(relaxation)
        for item in [self.values_label, self.values_box, self.load_values_button]:
            item.Enable(not hetnoe)
        for item in [self.loop_label, self.loop_box, self.loop_units]:
            item.Enable(relaxation and counter_mode)
        self.t_relax_label.Enable(mode == CPMG)
        self.t_relax_box.Enable(mode == CPMG)
        for item in [self.noe_ref_label, self.noe_ref_choice, self.noe_sat_label,
                     self.noe_sat_choice, self.noe_swap_button]:
            item.Enable(hetnoe)

        if hetnoe:
            self.values_label.SetLabel("Values:")
            self.values_box.SetToolTip("Not used for heteronuclear NOE data, choose the "
                                       "reference and saturation planes instead.")
        elif mode == CPMG:
            self.values_label.SetLabel("CPMG frequencies (Hz):")
            self.values_box.SetToolTip(
                "The CPMG frequency (Hz) of each plane, the first plane being the "
                "reference without the relaxation delay. Repeated values are used to "
                "estimate the intensity errors.")
        elif counter_mode:
            self.values_label.SetLabel("Counters:")
            self.values_box.SetToolTip(
                "The number of relaxation loops in each plane (e.g. a Bruker vclist). "
                "The delay of each plane is its counter multiplied by the loop "
                "duration. Repeated counters are used to estimate the intensity errors.")
        else:
            self.values_label.SetLabel("Delays (s):")
            self.values_box.SetToolTip(
                "The delay of each plane (units s, ms or us may be added, as in a "
                "Bruker vdlist). Repeated values are used to estimate the intensity "
                "errors.")

        self.OnValuesChanged(None)
        self.panel_bore.Layout()
        if event is not None:
            self.draw_trace()

    def OnValuesChanged(self, event):
        if self.find_mode() == HETNOE:
            planes = self.read_noe_planes(quiet=True)
            if planes is None:
                ok = False
                text = ("Choose two different planes" if self.find_plane_count() >= 2
                        else "A hetNOE needs at least 2 planes")
            else:
                ok = True
                text = "NOE = I(plane {}) / I(plane {})".format(planes[1] + 1, planes[0] + 1)
            self.values_info.SetLabel(text)
            self.values_info.SetToolTip("")
            self.values_info.SetForegroundColour(
                wx.Colour(0, 120, 0) if ok else wx.Colour(180, 0, 0))
            self.panel_bore.Layout()
            if event is not None and hasattr(self, "ax_trace"):
                self.draw_trace()
            return
        nz = self.find_plane_count()
        counter_mode = self.find_input_type() == COUNTER_INPUT
        tooltip = ""
        ok = False
        try:
            entries = self.parse_list(self.values_box.GetValue())
        except ValueError as error:
            text = "The list cannot be read ({})".format(error)
        else:
            count = len(entries)
            text = "{} of {} {}".format(count, nz, "counters" if counter_mode else "values")
            ok = count == nz
            values = np.asarray(entries, dtype=float)
            if ok and counter_mode:
                loop = self.read_loop_duration(quiet=True)
                if loop is None:
                    text += ", give the loop duration"
                    ok = False
                else:
                    values = values * loop
                    text += ", delays {:g} to {:g} s".format(values.min(), values.max())
                    tooltip = "Delays (s): " + ", ".join("{:g}".format(v) for v in values)
            if ok:
                repeats = len(find_duplicate_groups(values))
                text += ", {} repeated value{}".format(repeats, "" if repeats == 1 else "s")

        self.values_info.SetLabel(text)
        self.values_info.SetToolTip(tooltip)
        self.values_info.SetForegroundColour(wx.Colour(0, 120, 0) if ok else wx.Colour(180, 0, 0))
        self.panel_bore.Layout()
        if event is not None and hasattr(self, "ax_trace"):
            self.draw_trace()

    def OnLoadValues(self, event):
        counter_mode = self.find_input_type() == COUNTER_INPUT
        title = ("Select the counter list (e.g. vclist)" if counter_mode
                 else "Select the list of delays / CPMG frequencies")
        dlg = wx.FileDialog(self, title, style=wx.FD_OPEN)
        dlg.SetDirectory(os.getcwd())
        if dlg.ShowModal() != wx.ID_OK:
            dlg.Destroy()
            return
        path = dlg.GetPath()
        dlg.Destroy()
        try:
            with open(path) as file:
                entries = self.parse_list(file.read())
        except (OSError, ValueError) as error:
            message(self, "The list could not be read ({}).".format(error))
            return
        if counter_mode:
            self.values_box.SetValue(", ".join(str(int(v)) for v in entries))
        else:
            self.values_box.SetValue(", ".join("{:g}".format(v) for v in entries))

    def find_clicked_peak(self, event):
        """The peak under the cursor (the closest on screen), or None."""
        if self.points is None:
            return None
        contains, details = self.points.contains(event)
        if not contains:
            return None

        def distance(i):
            px, py = self.ax.transData.transform((self.peaks["shift1"][i], self.peaks["shift2"][i]))
            return np.hypot(px - event.x, py - event.y)

        return int(min(details["ind"], key=distance))

    def on_press(self, event):
        if navigation_active(self.toolbar_bore) or event.inaxes is not self.ax:
            return
        if event.xdata is None:
            return
        if self.mode == "add":
            if event.button == 1:
                self.add_peak_at(event.xdata, event.ydata)
            return
        if self.mode == "group":
            self.dragger.press(event)
            return
        if self.mode == "move":
            self.start_move(event)
            return

        index = self.find_clicked_peak(event)

        # Double-clicking a peak renames it
        if event.dblclick and index is not None:
            self.selected_indexes = [index]
            self.selected_region = None
            self.draw_plane()
            self.rename_peak(index)
            return

        # Show the trace at the clicked position and select a clicked peak
        self.cross_position = (event.xdata, event.ydata)
        if index is not None:
            self.cross_position = (self.peaks["shift1"][index], self.peaks["shift2"][index])
            if event.key is not None and "shift" in str(event.key).lower():
                if index in self.selected_indexes:
                    self.selected_indexes.remove(index)
                else:
                    self.selected_indexes.append(index)
            else:
                self.selected_indexes = [index]
                self.selected_region = None
        self.draw_plane()
        self.draw_trace()

    def on_motion(self, event):
        if self.dragger.motion(event):
            return
        if self.continue_move(event):
            return
        if self.points is None or event.inaxes is not self.ax:
            return
        index = self.find_clicked_peak(event)
        if index is not None:
            self.annotation.xy = (self.peaks["shift1"][index], self.peaks["shift2"][index])
            text = self.peaks["peak_name"][index]
            if self.peaks.get("excluded") and self.peaks["excluded"][index]:
                text += " (excluded)"
            self.annotation.set_text(text)
            self.annotation.set_visible(True)
            self.canvas_bore.draw_idle()
        elif self.annotation.get_visible():
            self.annotation.set_visible(False)
            self.canvas_bore.draw_idle()

    def on_release(self, event):
        self.release_key = event.key
        if self.dragger.release(event):
            return
        self.finish_move(event)

    def on_region_selected(self, region):
        xmin, xmax, ymin, ymax = region
        inside = [
            i for i in range(len(self.peaks["peak_name"]))
            if xmin < self.peaks["shift1"][i] < xmax and ymin < self.peaks["shift2"][i] < ymax
        ]
        adding = self.release_key is not None and "shift" in str(self.release_key).lower()
        if adding:
            self.selected_indexes = sorted(set(self.selected_indexes) | set(inside))
            if self.selected_region is not None:
                old = self.selected_region
                region = [min(old[0], xmin), max(old[1], xmax),
                          min(old[2], ymin), max(old[3], ymax)]
        else:
            self.selected_indexes = inside
        self.selected_region = region
        self.draw_plane()

    # ------------------------------------------------------------- peaks ----

    def set_peaks(self, names, shift1, shift2, source, linewidths=None, path="", saved=False,
                  excluded=None):
        x, y = self.find_axes()

        def fraction_inside(values, axis):
            values = np.asarray(values, float)
            return np.mean((values > np.min(axis)) & (values < np.max(axis))) if len(values) else 0

        straight = fraction_inside(shift1, x) + fraction_inside(shift2, y)
        swapped = fraction_inside(shift2, x) + fraction_inside(shift1, y)
        if linewidths is None:
            linewidths = [None] * len(names)
        if swapped > straight:
            shift1, shift2 = shift2, shift1
            # The linewidths swap dimension along with the shifts
            linewidths = [None if lw is None else [lw[2], lw[3], lw[0], lw[1]]
                          for lw in linewidths]
        if max(straight, swapped) == 0:
            message(self, "None of the peaks lie within the spectrum. They have been "
                    "loaded anyway, please check the peaklist and data orientation.")

        if len(self.peaks["peak_name"]) > 0:
            # The peaks which are being replaced can be brought back with undo
            self.push_undo()

        self.peaks = {"peak_name": list(names), "shift1": [float(v) for v in shift1],
                      "shift2": [float(v) for v in shift2], "linewidths": list(linewidths),
                      "excluded": [bool(e) for e in excluded] if excluded
                      else [False] * len(names)}
        self.peaklist_file = source
        self.peaklist_path = os.path.abspath(path) if path else ""
        self.saved_peaks = copy.deepcopy(self.peaks) if saved else None
        self.selected_region = None
        self.selected_indexes = []
        self.set_mode(None)
        self.refresh_saved_state()
        self.draw_plane()

    def OnLoadPeaklist(self, event):
        if self.unsaved_changes and len(self.peaks["peak_name"]) > 0:
            if message(self, "The current peaks have unsaved changes which will be lost. "
                       "Load another peaklist anyway?", style=wx.YES_NO) != wx.ID_YES:
                return

        dlg = wx.FileDialog(self, "Select the 2D peaklist", style=wx.FD_OPEN)
        dlg.SetDirectory(os.getcwd())
        if dlg.ShowModal() != wx.ID_OK:
            dlg.Destroy()
            return
        path = dlg.GetPath()
        dlg.Destroy()

        names, shift1, shift2, linewidths = [], [], [], []
        try:
            with open(path) as file:
                for line in file:
                    parts = line.split()
                    if len(parts) < 3:
                        continue
                    try:
                        a, b = float(parts[1]), float(parts[2])
                    except ValueError:
                        continue  # the header
                    names.append(parts[0])
                    shift1.append(a)
                    shift2.append(b)

                    # Linewidths (Hz 1, ppm 1, Hz 2, ppm 2) after the intensity,
                    # as written by the 2D Peak List window and by this window
                    lw = None
                    if len(parts) >= 8:
                        try:
                            values = [float(v) for v in parts[4:8]]
                            if any(np.isfinite(values)):
                                lw = values
                        except ValueError:
                            lw = None
                    linewidths.append(lw)
        except OSError as error:
            message(self, "The peaklist could not be read ({}).".format(error))
            return
        if len(names) == 0:
            message(self, "No peaks could be read from {}.".format(path))
            return
        excluded_names = read_excluded_peaks(path)
        self.set_peaks(names, shift1, shift2, path, linewidths=linewidths,
                       path=path, saved=True,
                       excluded=[clean_peak_name(n) in excluded_names for n in names])

    def OnPickPeaks(self, event):
        if len(self.peaks["peak_name"]) > 0:
            if message(self, "Replace the current peaks with newly picked peaks?",
                       style=wx.YES_NO) != wx.ID_YES:
                return
        plane = self.find_shown_plane()
        try:
            pthres, nthres = find_pick_thresholds(plane, float(self.threshold_box.GetValue()),
                                                  "Positive Peaks")
        except ValueError:
            message(self, "The threshold must be a number between 0 and 100.")
            return
        picked = pick_peaks(plane, pthres, nthres, "thres", msep=[1, 1])
        if picked is None or len(picked) == 0:
            message(self, "No peaks were found, try a lower threshold.")
            return
        x, y = self.find_axes()
        shift1 = [x[int(round(v))] for v in picked["Y_AXIS"]]
        shift2 = [y[int(round(v))] for v in picked["X_AXIS"]]
        names = [str(i + 1) for i in range(len(shift1))]
        self.set_peaks(names, shift1, shift2,
                       "picked on " + self.view_choice.GetStringSelection(), saved=False)

    def apply_fitted_positions(self, result):
        """
        Move the peaks to their fitted positions and keep their fitted
        linewidths (Hz and ppm), so that both are saved with the peaklist.
        Peaks are found by name if the peaklist has changed since the fit.
        """
        hz_per_ppm = self.find_hz_per_ppm()
        names = self.peaks["peak_name"]
        self.peaks.setdefault("linewidths", [None] * len(names))

        changes = []
        for n, index in enumerate(result.peak_indexes):
            if not (np.isfinite(result.shift1[n]) and np.isfinite(result.shift2[n])):
                continue
            if not (index < len(names) and names[index] == result.names[n]):
                if result.names[n] not in names:
                    continue  # removed since the fit
                index = names.index(result.names[n])
            changes.append((index, n))

        if len(changes) == 0:
            return 0

        self.push_undo()
        for index, n in changes:
            self.peaks["shift1"][index] = float(result.shift1[n])
            self.peaks["shift2"][index] = float(result.shift2[n])
            ppm1 = FWHM_FACTOR * float(result.sigma1[n])
            ppm2 = FWHM_FACTOR * float(result.sigma2[n])
            hz1 = ppm1 * hz_per_ppm[0] if hz_per_ppm[0] is not None else np.nan
            hz2 = ppm2 * hz_per_ppm[1] if hz_per_ppm[1] is not None else np.nan
            self.peaks["linewidths"][index] = [hz1, ppm1, hz2, ppm2]

        self.mark_changed()
        self.draw_plane()
        return len(changes)

    # ------------------------------------------------- undo and removal ----

    def snapshot(self):
        """Everything which an undo puts back."""
        return {
            "peaks": copy.deepcopy(self.peaks),
            "peaklist_file": self.peaklist_file,
            "peaklist_path": self.peaklist_path,
            "saved_peaks": copy.deepcopy(self.saved_peaks),
            "selected_indexes": list(self.selected_indexes),
            "selected_region": copy.deepcopy(self.selected_region),
        }

    def push_undo(self):
        """Remember the peaks as they are, before they are changed."""
        self.undo_stack.append(self.snapshot())
        if len(self.undo_stack) > MAX_UNDO:
            self.undo_stack.pop(0)
        self.update_undo_button()

    def update_undo_button(self):
        try:
            self.undo_button.Enable(len(self.undo_stack) > 0)
            self.undo_button.SetToolTip(
                "Undo the last change to the peaks ({} change{} can be undone)".format(
                    len(self.undo_stack), "" if len(self.undo_stack) == 1 else "s"))
        except (RuntimeError, AttributeError):
            pass

    def refresh_saved_state(self):
        """The peaks have unsaved changes when they differ from the last saved state."""
        self.unsaved_changes = (len(self.peaks["peak_name"]) > 0
                                and not peaks_match(self.peaks, self.saved_peaks))
        self.update_peaklist_text()

    def mark_changed(self):
        self.refresh_saved_state()

    def OnUndo(self, event):
        if self.move_start is not None:
            # A drag is still going on
            return
        if len(self.undo_stack) == 0:
            wx.Bell()
            return
        state = self.undo_stack.pop()
        self.peaks = state["peaks"]
        self.peaklist_file = state["peaklist_file"]
        self.peaklist_path = state["peaklist_path"]
        self.saved_peaks = state["saved_peaks"]
        number = len(self.peaks["peak_name"])
        self.selected_indexes = [i for i in state["selected_indexes"] if i < number]
        self.selected_region = state["selected_region"]
        if self.mode == "move" and len(self.selected_indexes) == 0:
            self.set_mode(None)
        self.update_undo_button()
        self.refresh_saved_state()
        self.draw_plane()
        self.draw_trace()

    def OnRemovePeaks(self, event):
        if self.move_start is not None:
            return
        if len(self.selected_indexes) == 0:
            message(self, "There are no peaks selected. Please select a peak (click it) or "
                    "a group of peaks (Select Peak Group) and try again.")
            return

        self.push_undo()
        remove = set(self.selected_indexes)
        keep = [i for i in range(len(self.peaks["peak_name"])) if i not in remove]
        pad_peaks(self.peaks)
        for key in ["peak_name", "shift1", "shift2", "linewidths", "excluded"]:
            self.peaks[key] = [self.peaks[key][i] for i in keep]

        self.selected_indexes = []
        self.selected_region = None
        if self.mode == "move":
            self.set_mode(None)
        self.refresh_saved_state()
        self.draw_plane()
        self.draw_trace()

    # ------------------------------------------ adding, renaming, excluding ----

    def find_peak_at(self, x, y):
        """The name of a peak which falls on the same point of the spectrum, or None."""
        xs, ys = self.find_axes()
        i = int(np.argmin(np.abs(xs - x)))
        j = int(np.argmin(np.abs(ys - y)))
        for name, a, b in zip(self.peaks["peak_name"], self.peaks["shift1"],
                              self.peaks["shift2"]):
            if (int(np.argmin(np.abs(xs - a))), int(np.argmin(np.abs(ys - b)))) == (i, j):
                return name
        return None

    def ask_peak_name(self, default, title, exclude_index=None):
        """Ask for a peak name which is not empty and not used by another peak."""
        while True:
            dlg = wx.TextEntryDialog(
                self, "Peak name (e.g. 2QH-N or Q2H-N, so that it can be plotted "
                "against residue number):", title, default)
            ok = dlg.ShowModal() == wx.ID_OK
            text = dlg.GetValue()
            dlg.Destroy()
            if not ok:
                return None
            name = clean_peak_name(text)
            others = [n for i, n in enumerate(self.peaks["peak_name"]) if i != exclude_index]
            if name == "":
                message(self, "The peak needs a name.")
            elif name in others:
                message(self, "Another peak is already called {}.".format(name))
            else:
                return name
            default = name or default

    def add_peak_at(self, x, y):
        if self.add_at_max_box.GetValue():
            xs, ys = self.find_axes()
            i = int(np.argmin(np.abs(xs - x)))
            j = int(np.argmin(np.abs(ys - y)))
            i, j = walk_to_local_maximum(self.find_shown_plane(), i, j)
            x, y = float(xs[i]), float(ys[j])

        duplicate = self.find_peak_at(x, y)
        if duplicate is not None:
            if message(self, "The peak {} is already at this position. Add another peak "
                       "on top of it?".format(duplicate), "Adding peaks",
                       wx.YES_NO | wx.NO_DEFAULT | wx.ICON_QUESTION) != wx.ID_YES:
                return

        name = next_peak_name(self.peaks["peak_name"])
        if self.name_new_box.GetValue():
            name = self.ask_peak_name(name, "Name of the new peak")
            if name is None:
                return

        self.push_undo()
        pad_peaks(self.peaks)
        self.peaks["peak_name"].append(name)
        self.peaks["shift1"].append(float(x))
        self.peaks["shift2"].append(float(y))
        self.peaks["linewidths"].append(None)
        self.peaks["excluded"].append(False)

        self.selected_indexes = [len(self.peaks["peak_name"]) - 1]
        self.selected_region = None
        self.cross_position = (float(x), float(y))
        self.mark_changed()
        self.draw_plane()
        self.draw_trace()

    def rename_peak(self, index):
        old = self.peaks["peak_name"][index]
        new = self.ask_peak_name(old, "Rename peak {}".format(old), exclude_index=index)
        if new is None or new == old:
            return
        self.push_undo()
        self.peaks["peak_name"][index] = new
        self.mark_changed()
        self.draw_plane()

    def OnRenamePeak(self, event):
        if self.move_start is not None:
            return
        if len(self.selected_indexes) != 1:
            message(self, "Please select a single peak (click it) to rename. "
                    "Double-clicking a peak also renames it.")
            return
        self.rename_peak(self.selected_indexes[0])

    def OnToggleExclude(self, event):
        if self.move_start is not None:
            return
        if len(self.selected_indexes) == 0:
            message(self, "There are no peaks selected. Please select the peaks to "
                    "exclude from (or include in) the fit and try again.")
            return
        pad_peaks(self.peaks)
        flags = [self.peaks["excluded"][i] for i in self.selected_indexes]
        # Exclude them unless they are all excluded already, in which case include them
        exclude = not all(flags)
        self.push_undo()
        for i in self.selected_indexes:
            self.peaks["excluded"][i] = exclude
        self.mark_changed()
        self.draw_plane()

    def on_key(self, event):
        """Delete or backspace over the spectrum removes the selected peaks."""
        if event.key in ["delete", "backspace"] and len(self.selected_indexes) > 0:
            self.OnRemovePeaks(None)

    # ------------------------------------------------------ saving peaks ----

    def update_peaklist_text(self):
        number = len(self.peaks["peak_name"])
        if number == 0:
            text = "No peaks"
        else:
            source = os.path.basename(self.peaklist_file) if self.peaklist_file else "unsaved"
            excluded = sum(bool(e) for e in self.peaks.get("excluded", []))
            text = "{} peaks{} ({}){}".format(
                number, ", {} excluded".format(excluded) if excluded else "", source,
                " *" if self.unsaved_changes else "")
        self.peaklist_text.SetLabel(text)
        self.peaklist_text.SetToolTip(
            "Unsaved changes, use Save Peaklist As to keep them" if self.unsaved_changes
            else (self.peaklist_path or ""))
        self.panel_bore.Layout()


    def find_peak_intensities(self, plane):
        """The intensity of the data at each peak position in one plane."""
        data = self.find_data()
        x, y = self.find_axes()
        intensities = []
        for a, b in zip(self.peaks["shift1"], self.peaks["shift2"]):
            i = int(np.argmin(np.abs(x - a)))
            j = int(np.argmin(np.abs(y - b)))
            intensities.append(float(np.real(data[plane][i, j])))
        return intensities

    def choose_intensity_plane(self):
        """Ask which plane the intensities are read from (None if cancelled)."""
        nz = self.find_plane_count()
        if nz == 1:
            return 0
        mode = self.find_mode()
        values = self.read_values(quiet=True)
        planes = self.read_noe_planes(quiet=True) if mode == HETNOE else None
        choices = []
        for z in range(nz):
            text = "Plane {}".format(z + 1)
            if planes is not None:
                if z == planes[0]:
                    text += " (reference)"
                elif z == planes[1]:
                    text += " (saturation)"
            elif values is not None and mode != HETNOE:
                text += " ({:g} {})".format(values[z], "s" if mode == RELAXATION else "Hz")
            choices.append(text)

        dlg = wx.SingleChoiceDialog(
            self, "Which plane should the intensities in the peaklist be read from?",
            "Peaklist intensities", choices)
        default = planes[0] if planes is not None else max(self.view_choice.GetSelection() - 1, 0)
        dlg.SetSelection(default)
        plane = dlg.GetSelection() if dlg.ShowModal() == wx.ID_OK else None
        dlg.Destroy()
        return plane

    def find_default_save_name(self):
        """A folder and a file name which do not overwrite the original peaklist."""
        if self.peaklist_path:
            folder = os.path.dirname(self.peaklist_path)
            stem, extension = os.path.splitext(os.path.basename(self.peaklist_path))
            if not stem.endswith("_pseudo3d"):
                stem += "_pseudo3d"
            return folder, stem + (extension or ".list")
        return os.getcwd(), "pseudo3d_peaks.list"

    def save_peaklist_as(self):
        """
        Save the peaks as they are now into a new peaklist file, returning
        whether they were saved.
        """
        if len(self.peaks["peak_name"]) == 0:
            message(self, "There are no peaks to save. Please load or pick peaks first.")
            return False

        # A peak being dragged is finished before it is saved
        if self.move_start is not None:
            self.move_start = None

        plane = self.choose_intensity_plane()
        if plane is None:
            return False

        folder, name = self.find_default_save_name()
        dlg = wx.FileDialog(
            self, "Save the peaklist as",
            wildcard="Peaklists (*.list;*.tab;*.txt)|*.list;*.tab;*.txt|All files (*.*)|*.*",
            style=wx.FD_SAVE | wx.FD_OVERWRITE_PROMPT)
        dlg.SetDirectory(folder)
        dlg.SetFilename(name)
        if dlg.ShowModal() != wx.ID_OK:
            dlg.Destroy()
            return False
        path = dlg.GetPath()
        dlg.Destroy()

        if path == "" or os.path.isdir(path):
            message(self, "No name was given for the peaklist, so it has not been saved.")
            return False

        try:
            number = write_2d_peaklist(
                path, self.peaks["peak_name"], self.peaks["shift1"], self.peaks["shift2"],
                self.find_peak_intensities(plane), self.find_axis_labels(),
                self.peaks.get("linewidths"))
            pad_peaks(self.peaks)
            excluded_count = write_excluded_peaks(path, self.peaks["peak_name"],
                                                  self.peaks["excluded"])
        except OSError as error:
            message(self, "The peaklist could not be saved as {} ({}).".format(path, error))
            return False

        self.peaklist_path = os.path.abspath(path)
        self.peaklist_file = self.peaklist_path
        self.saved_peaks = copy.deepcopy(self.peaks)
        self.refresh_saved_state()
        self.draw_plane()

        fitted = sum(lw is not None for lw in self.peaks.get("linewidths", []))
        text = "{} peaks have been saved as {} with the intensities of plane {}.".format(
            number, path, plane + 1)
        if fitted > 0:
            text += " {} of them have fitted linewidths.".format(fitted)
        if excluded_count > 0:
            text += (" {} peaks are excluded from the fit; they are listed in {} and are "
                     "excluded again when the peaklist is loaded here.".format(
                         excluded_count, os.path.basename(excluded_peaks_file(path))))
        message(self, text)
        return True

    def OnClose(self, event):
        if self.unsaved_changes and len(self.peaks["peak_name"]) > 0:
            result = message(
                self, "The peaks have changes which have not been saved. Would you like "
                "to save them as a peaklist before closing?",
                style=wx.YES_NO | wx.CANCEL | wx.ICON_QUESTION)
            if result == wx.ID_CANCEL or (result == wx.ID_YES and not self.save_peaklist_as()):
                if event.CanVeto():
                    event.Veto()
                    return
        event.Skip()

    # --------------------------------------------------------------- fit ----

    def run_fit(self, selected_only):
        if len(self.peaks["peak_name"]) == 0:
            message(self, "Please load or pick some 2D peaks first.")
            return
        pad_peaks(self.peaks)
        excluded = {i for i, e in enumerate(self.peaks["excluded"]) if e}
        if selected_only:
            if len(self.selected_indexes) == 0:
                message(self, "Please select peaks first, either with Select Peak Group "
                        "(Cmd/Ctrl+G) or by clicking a peak.")
                return
            indexes = sorted(i for i in self.selected_indexes if i not in excluded)
            region = self.selected_region
            if len(indexes) == 0:
                message(self, "All of the selected peaks are excluded from the fit. Use "
                        "Exclude/Include (Cmd/Ctrl+E) to include them again.")
                return
        else:
            indexes = [i for i in range(len(self.peaks["peak_name"])) if i not in excluded]
            region = None
            if len(indexes) == 0:
                message(self, "All of the peaks are excluded from the fit.")
                return

        mode = self.find_mode()
        pseudo = self.read_pseudo_values(quiet=False)
        if pseudo is None:
            return
        values = pseudo["values"]
        t_relax = None
        if mode == CPMG:
            t_relax = self.read_t_relax()
            if t_relax is None:
                return

        ok, bootstrap = self.read_bootstrap()
        if not ok:
            return

        peaks = [{"name": self.peaks["peak_name"][i], "shift1": self.peaks["shift1"][i],
                  "shift2": self.peaks["shift2"][i], "index": i} for i in indexes]
        x, y = self.find_axes()
        fitter = GlobalPseudo3DFit(self.find_data(), x, y, peaks, region)

        dialog = wx.ProgressDialog("Fitting peaks", "Preparing the fit...", maximum=100,
                                   parent=self,
                                   style=wx.PD_APP_MODAL | wx.PD_CAN_ABORT | wx.PD_ELAPSED_TIME)

        def progress(done, total, text):
            keep_going, skip = dialog.Update(int(99 * done / max(total, 1)), text)
            return keep_going

        try:
            result = fitter.run(progress)
        except FitCancelled:
            return
        except Exception as error:
            message(self, "The fit failed ({}). Please check that the peaks sit close "
                    "to their maxima and try again.".format(error))
            return
        finally:
            dialog.Destroy()

        if len(result.failed) > 0:
            names = ", ".join(", ".join(group) for group, error in result.failed)
            message(self, "The fit failed for the following peaks, which are left out: "
                    + names)

        with wx.BusyCursor():
            analysis = PseudoDimensionAnalysis(mode, values, result.intensities,
                                               result.fit_errors, t_relax,
                                               result.plane_noise, bootstrap,
                                               counters=pseudo["counters"],
                                               loop_duration=pseudo["loop_duration"],
                                               ref_plane=pseudo.get("ref_plane"),
                                               sat_plane=pseudo.get("sat_plane"))

        window = Pseudo3DFitWindow(
            self, result, analysis, self.find_hz_per_ppm(), self.find_axis_labels(),
            (getattr(self.main_frame, "ppm_axis_0", True), getattr(self.main_frame, "ppm_axis_1", True)),
        )
        self.result_windows.append(window)

    def OnResidueFromFolders(self, event):
        """Plot saved fit folders against residue number, without fitting."""
        dlg = FitFolderDialog(self)
        if dlg.ShowModal() != wx.ID_OK:
            dlg.Destroy()
            return
        datasets = list(dlg.datasets)
        dlg.Destroy()
        self.residue_windows.append(ResiduePlotWindow(self, datasets))


# --------------------------------------------------------------------------- #
# Result window
# --------------------------------------------------------------------------- #


class Pseudo3DFitWindow(wx.Frame):
    """
    The result of a global pseudo-3D fit: the data and fit for each plane,
    intensities through the pseudo dimension (and R2,eff for CPMG), a table of
    the fitted values, and saving of everything to a folder called fits.
    """

    # Fractions of the width taken by the contour plot and the curves
    MAP_FRACTION = 0.6
    CURVES_FRACTION = 0.4

    def __init__(self, parent, result, analysis, hz_per_ppm, axis_labels, ppm_axes):
        displays = (wx.Display(i) for i in range(wx.Display.GetCount()))
        sizes = [display.GetGeometry().GetSize() for display in displays]
        self.display_index = max(wx.Display.GetFromWindow(parent), 0)
        self.display_index_current = self.display_index
        self.width = int(1.0 * sizes[self.display_index][0])
        self.height = int(0.875 * sizes[self.display_index][1])
        wx.Frame.__init__(self, parent=parent, title="Pseudo-3D fit result",
                          size=(self.width, self.height))

        self.bore = parent
        self.result = result
        self.analysis = analysis
        self.hz_per_ppm = hz_per_ppm
        self.axis_labels = axis_labels
        self.ppm_axes = ppm_axes
        self.nz = result.intensities.shape[1]
        self.npk = len(result.names)
        self.plane = 0
        self.selected_peak = 0
        self.save_region = None
        self.x_val = 10.0
        self.map_drawn = False
        self.Xg, self.Yg = np.meshgrid(result.y_values, result.x_values)
        self.contour_max = np.max(np.abs(result.data)) if result.data.size else 1.0
        # Windows showing the results against residue number
        self.residue_windows = []
        self.chemex_windows = []

        self.panel_fit = wx.Panel(self, -1)
        self.main_fit_sizer = wx.BoxSizer(wx.VERTICAL)
        self.panel_fit.SetSizer(self.main_fit_sizer)

        plots = wx.BoxSizer(wx.HORIZONTAL)
        left, right = wx.BoxSizer(wx.VERTICAL), wx.BoxSizer(wx.VERTICAL)
        self.fig_map = Figure()
        self.canvas_map = FigCanvas(self.panel_fit, -1, self.fig_map)
        self.toolbar_map = NavigationToolbar(self.canvas_map)
        left.Add(self.canvas_map, 1, wx.EXPAND)
        left.Add(self.toolbar_map, 0, wx.EXPAND)
        # Constrained layout keeps the labels readable whatever the window size
        self.fig_curves = Figure(layout="constrained")
        self.canvas_curves = FigCanvas(self.panel_fit, -1, self.fig_curves)
        self.toolbar_curves = NavigationToolbar(self.canvas_curves)
        right.Add(self.canvas_curves, 1, wx.EXPAND)
        right.Add(self.toolbar_curves, 0, wx.EXPAND)
        plots.Add(left, 3, wx.EXPAND)
        plots.Add(right, 2, wx.EXPAND)
        self.main_fit_sizer.Add(plots, 1, wx.EXPAND)

        # The controls and the table, which always keep their full height
        self.fit_sizer = wx.BoxSizer(wx.VERTICAL)
        self.fit_sizer.Add(self.make_controls(), 0, wx.ALIGN_CENTER_HORIZONTAL | wx.ALL, 2)
        self.grid = gridlib.Grid(self.panel_fit)
        self.grid.Bind(gridlib.EVT_GRID_SELECT_CELL, self.OnGridSelect)
        self.fit_sizer.Add(self.grid, 1, wx.EXPAND | wx.ALL, 4)
        self.main_fit_sizer.Add(self.fit_sizer, 0, wx.EXPAND)

        self.ax_map = self.fig_map.add_subplot(111)
        self.dragger = RegionDragger(lambda: self.ax_map, self.canvas_map, self.on_region_selected)
        self.canvas_map.mpl_connect("button_press_event", self.on_map_press)
        self.canvas_map.mpl_connect("motion_notify_event", self.on_map_motion)
        self.canvas_map.mpl_connect("button_release_event", self.on_map_release)
        self.canvas_map.mpl_connect("key_press_event", self.on_key)
        self.canvas_curves.mpl_connect("pick_event", self.on_curve_pick)
        self.canvas_curves.mpl_connect("key_press_event", self.on_key)

        self.fill_grid()
        self.panel_fit.Layout()
        self.set_plane(0)

        self.Show()
        self.Centre()
        # Resize to ensure that the canvas gets the correct DPI of the current display
        w, h = self.GetSize()
        self.SetSize(w + 1, h)
        self.SetSize(w, h)
        # Bind method to check/resize the window when the frame is moved
        self.Bind(wx.EVT_MOVE, self.OnMoveFrame)

        # Bind method to resize the window when the frame is resized
        self.Bind(wx.EVT_SIZE, self.OnSizeFrame)

    # ---------------------------------------------------- frame handling ----

    def OnMoveFrame(self, event):
        # Get the new default display if the frame is moved
        displays = (wx.Display(i) for i in range(wx.Display.GetCount()))
        sizes = [display.GetGeometry().GetSize() for display in displays]
        display_index = wx.Display.GetFromWindow(self)
        if display_index != wx.NOT_FOUND and display_index != self.display_index_current:
            self.display_index_current = display_index
            self.width = int(1.0 * sizes[display_index][0])
            self.height = int(0.875 * sizes[display_index][1])
            self.SetSize((self.width, self.height))
            self.canvas_map.SetSize(
                (
                    int(self.width * self.MAP_FRACTION * 0.0104),
                    int((self.height - self.fit_sizer.GetMinSize()[1] - 100) * 0.0104),
                )
            )
            self.fig_map.set_size_inches(
                self.width * self.MAP_FRACTION * 0.0104,
                (self.height - self.fit_sizer.GetMinSize()[1] - 100) * 0.0104,
            )
            self.canvas_curves.SetSize(
                (
                    int(self.width * self.CURVES_FRACTION * 0.0104),
                    int((self.height - self.fit_sizer.GetMinSize()[1] - 100) * 0.0104),
                )
            )
            self.fig_curves.set_size_inches(
                self.width * self.CURVES_FRACTION * 0.0104,
                (self.height - self.fit_sizer.GetMinSize()[1] - 100) * 0.0104,
            )
        # Resize to ensure that the canvas gets the correct DPI of the current display
        w, h = self.GetSize()
        self.SetSize(w + 1, h)
        self.SetSize(w, h)
        self.UpdateFitFrame()

        event.Skip()

    def OnSizeFrame(self, event):
        # Get the new frame size
        self.width, self.height = self.GetSize()
        self.SetSize((self.width, self.height))
        self.canvas_map.SetSize(
            (
                int(self.width * self.MAP_FRACTION * 0.0104),
                int((self.height - self.fit_sizer.GetMinSize()[1] - 100) * 0.0104),
            )
        )
        self.fig_map.set_size_inches(
            self.width * self.MAP_FRACTION * 0.0104,
            (self.height - self.fit_sizer.GetMinSize()[1] - 100) * 0.0104,
        )
        self.canvas_curves.SetSize(
            (
                int(self.width * self.CURVES_FRACTION * 0.0104),
                int((self.height - self.fit_sizer.GetMinSize()[1] - 100) * 0.0104),
            )
        )
        self.fig_curves.set_size_inches(
            self.width * self.CURVES_FRACTION * 0.0104,
            (self.height - self.fit_sizer.GetMinSize()[1] - 100) * 0.0104,
        )
        self.UpdateFitFrame()
        event.Skip()

    def UpdateFitFrame(self):
        self.canvas_map.draw()
        self.canvas_map.Refresh()
        self.canvas_map.Update()
        self.canvas_curves.draw()
        self.canvas_curves.Refresh()
        self.canvas_curves.Update()
        self.panel_fit.Refresh()
        self.panel_fit.Update()

    # ------------------------------------------------------------ controls --

    def make_controls(self):
        p = self.panel_fit
        controls = wx.BoxSizer(wx.VERTICAL)
        row1, row2 = wx.BoxSizer(wx.HORIZONTAL), wx.BoxSizer(wx.HORIZONTAL)

        previous = wx.Button(p, label="\u25c0 Previous")
        previous.Bind(wx.EVT_BUTTON, lambda e: self.set_plane(self.plane - 1))
        self.plane_slider = wx.Slider(p, value=0, minValue=0, maxValue=max(self.nz - 1, 1),
                                      size=(220, -1))
        self.plane_slider.Bind(wx.EVT_SLIDER, lambda e: self.set_plane(self.plane_slider.GetValue()))
        following = wx.Button(p, label="Next \u25b6")
        following.Bind(wx.EVT_BUTTON, lambda e: self.set_plane(self.plane + 1))
        self.plane_text = wx.StaticText(p, -1, "", size=(340, -1))
        self.contour_slider = FloatSlider(p, id=-1, value=1, minval=0, maxval=3, res=0.05,
                                          size=(150, 25))
        self.contour_slider.Bind(wx.EVT_SLIDER, self.OnContour)
        for item in [previous, self.plane_slider, following, self.plane_text,
                     wx.StaticText(p, -1, "Contours x:"), self.contour_slider]:
            row1.Add(item, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)

        self.peak_choice = wx.Choice(p, choices=[str(name) for name in self.result.names])
        self.peak_choice.SetSelection(0)
        self.peak_choice.Bind(wx.EVT_CHOICE,
                              lambda e: self.select_peak(self.peak_choice.GetSelection()))
        self.region_toggle = wx.ToggleButton(p, label="Select region to save")
        self.region_toggle.Bind(wx.EVT_TOGGLEBUTTON, self.OnRegionToggle)
        clear = wx.Button(p, label="Clear region")
        clear.Bind(wx.EVT_BUTTON, lambda e: self.on_region_selected(None))
        update = wx.Button(p, label="Use fitted positions in peaklist")
        update.Bind(wx.EVT_BUTTON, self.OnUpdatePeaklist)
        save = wx.Button(p, label="Save fits (png, pdf, svg)")
        save.Bind(wx.EVT_BUTTON, self.OnSave)
        self.residue_button = wx.Button(p, label="Plot vs residue")
        self.residue_button.Bind(wx.EVT_BUTTON, self.OnResiduePlot)
        self.residue_button.Enable(self.analysis.mode in (RELAXATION, HETNOE))
        self.residue_button.SetToolTip(
            "Show the relaxation rates (or hetNOEs) against residue number, hide "
            "residues, show minor states and overlay fit folders from other conditions."
        )
        self.chemex_button = wx.Button(p, label="Run ChemEx...")
        self.chemex_button.Bind(wx.EVT_BUTTON, self.OnChemEx)
        self.chemex_button.Enable(self.analysis.mode == CPMG)
        self.chemex_button.SetToolTip(
            "Fit the CPMG profiles with ChemEx (exchange models such as 2st), optionally "
            "together with saved CPMG fits recorded at other fields."
        )
        for item in [wx.StaticText(p, -1, "Peak:"), self.peak_choice,
                     self.region_toggle, clear, update, save, self.residue_button,
                     self.chemex_button]:
            row2.Add(item, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)

        controls.Add(row1, 0, wx.ALIGN_CENTER_HORIZONTAL)
        controls.Add(row2, 0, wx.ALIGN_CENTER_HORIZONTAL)
        return controls

    # ----------------------------------------------------------- drawing ----

    def find_plane_text(self, plane):
        analysis = self.analysis
        value = analysis.values[plane]
        if analysis.mode == RELAXATION:
            if analysis.counters is not None:
                text = "counter {} \u00d7 {:g} ms = {:g} s".format(
                    int(analysis.counters[plane]), analysis.loop_duration * 1e3, value)
            else:
                text = "delay = {:g} s".format(value)
        elif analysis.mode == HETNOE:
            if plane == analysis.ref_plane:
                text = "reference (no saturation)"
            elif plane == analysis.sat_plane:
                text = "saturation"
            else:
                text = "not used in the NOE"
        else:
            text = "\u03bd CPMG = {:g} Hz".format(value)
            if analysis.r2eff and plane in analysis.r2eff[0]["reference"]:
                text += " (reference I0)"
        return "Plane {}/{}: {}".format(plane + 1, self.nz, text)

    def find_peaks_in_region(self, region):
        if region is None:
            return list(range(self.npk))
        xmin, xmax, ymin, ymax = region
        return [p for p in range(self.npk)
                if xmin < self.result.shift1[p] < xmax and ymin < self.result.shift2[p] < ymax]

    def draw_contours(self, ax, plane, show_names=False, subset=None):
        """Data and fitted contours of one plane, with the fitted peak positions."""
        result = self.result
        start = self.contour_max / self.x_val
        levels = start * 1.2 ** np.arange(20)
        linewidth = getattr(self.bore.main_frame, "contour_linewidth", 0.5)
        data_colour = getattr(self.bore.main_frame, "cmap", "#e41a1c")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ax.contour(self.Yg, self.Xg, result.data[plane], levels, colors=data_colour,
                       linewidths=linewidth)
            ax.contour(self.Yg, self.Xg, result.data[plane], -levels[::-1],
                       colors=getattr(self.bore.main_frame, "cmap_neg", "#377eb8"),
                       linewidths=linewidth)
            ax.contour(self.Yg, self.Xg, result.model[plane], levels, colors="grey",
                       linewidths=linewidth)
            ax.contour(self.Yg, self.Xg, result.model[plane], -levels[::-1], colors="grey",
                       linewidths=linewidth, linestyles="dashed")

        ax.scatter(result.initial_shift1, result.initial_shift2, s=12, marker="x",
                   c="grey", zorder=2)
        inside = set(self.find_peaks_in_region(self.save_region))
        colours = ["k" if (self.save_region is None or p in inside) else "darkgrey"
                   for p in range(self.npk)]
        points = ax.scatter(result.shift1, result.shift2, s=10, c=colours, zorder=3)

        if show_names:
            for p in (subset if subset is not None else range(self.npk)):
                if np.isfinite(result.shift1[p]):
                    ax.annotate(str(result.names[p]), (result.shift1[p], result.shift2[p]),
                                xytext=(4, 4), textcoords="offset points", fontsize=6)

        ax.legend([Line2D([0], [0], color=data_colour, lw=1.5),
                   Line2D([0], [0], color="grey", lw=1.5),
                   Line2D([0], [0], marker="x", color="grey", lw=0),
                   Line2D([0], [0], marker="o", color="k", lw=0)],
                  ["Data", "Global fit", "Initial position", "Fitted position"],
                  fontsize=7, loc="upper right")
        ax.set_xlabel(self.axis_labels[0])
        ax.set_ylabel(self.axis_labels[1])
        return points

    def draw_map(self):
        if self.map_drawn:
            xlim, ylim = self.ax_map.get_xlim(), self.ax_map.get_ylim()
        self.ax_map.clear()
        self.points = self.draw_contours(self.ax_map, self.plane)

        p = self.selected_peak
        self.ax_map.plot(self.result.shift1[p], self.result.shift2[p], "o", mfc="none",
                         mec="darkviolet", ms=12, mew=1.5, zorder=4)
        if self.save_region is not None:
            xmin, xmax, ymin, ymax = self.save_region
            self.ax_map.add_patch(patches.Rectangle((xmin, ymin), xmax - xmin, ymax - ymin,
                                                    lw=1, edgecolor="green", facecolor="none",
                                                    ls="--"))
        self.annotation = self.ax_map.annotate("", xy=(0, 0), xytext=(15, 15),
                                               textcoords="offset points",
                                               bbox=dict(boxstyle="round", fc="w"),
                                               arrowprops=dict(arrowstyle="->"))
        self.annotation.set_visible(False)
        self.ax_map.set_title(self.find_plane_text(self.plane), fontsize=10)

        if self.map_drawn:
            self.ax_map.set_xlim(xlim)
            self.ax_map.set_ylim(ylim)
        else:
            x, y = self.result.x_values, self.result.y_values
            self.ax_map.set_xlim((max(x), min(x)) if self.ppm_axes[0] else (min(x), max(x)))
            self.ax_map.set_ylim((max(y), min(y)) if self.ppm_axes[1] else (min(y), max(y)))
            self.map_drawn = True
        self.canvas_map.draw_idle()

    def draw_curves(self):
        self.fig_curves.clear()
        if self.analysis.mode == CPMG:
            ax_int = self.fig_curves.add_subplot(211)
            ax_r2 = self.fig_curves.add_subplot(212)
        else:
            ax_int, ax_r2 = self.fig_curves.add_subplot(111), None
        draw_peak_curves(self.analysis, self.selected_peak, ax_int, ax_r2,
                         current=self.plane, name=self.result.names[self.selected_peak],
                         pickable=True)
        self.canvas_curves.draw_idle()

    def fill_grid(self):
        headers, rows = build_summary_table(self.result, self.analysis, self.hz_per_ppm,
                                            self.axis_labels, range(self.npk))
        self.grid.CreateGrid(len(rows), len(headers))
        self.grid.SetDefaultCellAlignment(wx.ALIGN_RIGHT, wx.ALIGN_CENTRE)
        for column, header in enumerate(headers):
            self.grid.SetColLabelValue(column, header)
        for row, values in enumerate(rows):
            for column, value in enumerate(values):
                self.grid.SetCellValue(row, column, value)
                self.grid.SetReadOnly(row, column, True)
            self.grid.SetCellAlignment(row, 0, wx.ALIGN_LEFT, wx.ALIGN_CENTRE)
        self.size_grid(headers, len(rows))

    def size_grid(self, headers, number_of_rows):
        """
        Make every column wide enough for both its numbers and its header, and
        give the table enough height to show several rows whatever the size of
        the plots above it.
        """
        self.grid.AutoSizeColumns(setAsMin=False)

        dc = wx.ClientDC(self.grid)
        dc.SetFont(self.grid.GetLabelFont())
        label_height = 0
        for column, header in enumerate(headers):
            text_width, text_height = dc.GetTextExtent(header)
            label_height = max(label_height, text_height)
            width = max(self.grid.GetColSize(column), text_width + 24)
            self.grid.SetColSize(column, width)

        self.grid.SetColLabelSize(label_height + 12)
        row_label_width = dc.GetTextExtent(str(max(number_of_rows, 1)))[0] + 20
        self.grid.SetRowLabelSize(max(row_label_width, 40))

        visible_rows = min(max(number_of_rows, 1), 8)
        height = (self.grid.GetColLabelSize()
                  + visible_rows * self.grid.GetDefaultRowSize()
                  + wx.SystemSettings.GetMetric(wx.SYS_HSCROLL_Y) + 6)
        self.grid.SetMinSize((-1, height))
        self.grid.SetScrollRate(10, 10)

    # ------------------------------------------------------------ events ----

    def set_plane(self, plane):
        self.plane = int(np.clip(plane, 0, self.nz - 1))
        self.plane_slider.SetValue(self.plane)
        self.plane_text.SetLabel(self.find_plane_text(self.plane))
        self.draw_map()
        self.draw_curves()

    def select_peak(self, p, from_grid=False):
        if p is None or p < 0 or p >= self.npk:
            return
        self.selected_peak = int(p)
        self.peak_choice.SetSelection(self.selected_peak)
        if not from_grid:
            self.grid.SelectRow(self.selected_peak)
            self.grid.MakeCellVisible(self.selected_peak, 0)
        self.draw_map()
        self.draw_curves()

    def OnContour(self, event):
        self.x_val = 10 ** float(self.contour_slider.GetValue())
        self.draw_map()

    def OnGridSelect(self, event):
        self.select_peak(event.GetRow(), from_grid=True)
        event.Skip()

    def OnRegionToggle(self, event):
        if self.region_toggle.GetValue():
            turn_off_navigation(self.toolbar_map)

    def on_key(self, event):
        if event.key == "right":
            self.set_plane(self.plane + 1)
        elif event.key == "left":
            self.set_plane(self.plane - 1)

    def on_curve_pick(self, event):
        indexes = getattr(event.artist, "plane_indexes", None)
        if indexes is None or len(event.ind) == 0 or len(indexes) == 0:
            return
        self.set_plane(indexes[int(event.ind[0])])

    def on_map_press(self, event):
        if navigation_active(self.toolbar_map) or event.inaxes is not self.ax_map:
            return
        if self.region_toggle.GetValue():
            self.dragger.press(event)
            return
        contains, details = self.points.contains(event)
        if contains:
            self.select_peak(int(details["ind"][0]))

    def on_map_motion(self, event):
        if self.dragger.motion(event) or event.inaxes is not self.ax_map:
            return
        contains, details = self.points.contains(event)
        if contains:
            p = int(details["ind"][0])
            self.annotation.xy = (self.result.shift1[p], self.result.shift2[p])
            self.annotation.set_text(str(self.result.names[p]))
            self.annotation.set_visible(True)
            self.canvas_map.draw_idle()
        elif self.annotation.get_visible():
            self.annotation.set_visible(False)
            self.canvas_map.draw_idle()

    def on_map_release(self, event):
        self.dragger.release(event)

    def on_region_selected(self, region):
        self.save_region = region
        self.draw_map()

    def OnUpdatePeaklist(self, event):
        try:
            updated = self.bore.apply_fitted_positions(self.result)
        except RuntimeError:
            message(self, "The pseudo-3D window has been closed.")
            return
        message(self, "The positions and linewidths of {} peaks in the pseudo-3D window "
                "have been updated to the fitted values. Use Save Peaklist As (Cmd/Ctrl+S) "
                "in that window to keep them in a peaklist file.".format(updated))

    def OnResiduePlot(self, event):
        indexes = [p for p in range(self.npk) if np.isfinite(self.result.shift1[p])]
        headers, rows = build_summary_table(self.result, self.analysis, self.hz_per_ppm,
                                            self.axis_labels, indexes)
        samples = {str(self.result.names[p]): find_analysis_samples(self.analysis, p)
                   for p in indexes}
        dataset = ResidueDataset("Current fit", headers, rows, samples,
                                 source="this fit (not saved)")
        if len(dataset.entries) == 0:
            message(self, "None of the fitted peaks have names starting with a residue "
                    "number and type (e.g. 2QH-N or Q2H-N), so they cannot be plotted "
                    "against residue number.")
            return
        self.residue_windows.append(ResiduePlotWindow(self, dataset))

    def OnChemEx(self, event):
        indexes = [p for p in self.find_peaks_in_region(self.save_region)
                   if np.isfinite(self.result.shift1[p])]
        if len(indexes) == 0:
            message(self, "There are no fitted peaks in the selected region.")
            return
        dic = getattr(getattr(self.bore.main_frame, "nmrdata", None), "dic", None)
        info = find_spectrometer_info(dic)
        label = "{:.0f}MHz".format(info["h_larmor"]) if info["h_larmor"] else "current"
        try:
            dataset = CPMGDataset.from_analysis(label, self.analysis, self.result,
                                                indexes, info)
        except ValueError as error:
            message(self, str(error))
            return
        self.chemex_windows.append(ChemExWindow(self, [dataset]))

    # -------------------------------------------------------------- save ----

    def OnSave(self, event):
        if self.save_region is None:
            if message(self, "No region has been selected. Save the fits of all {} "
                       "fitted peaks?".format(self.npk), style=wx.YES_NO) != wx.ID_YES:
                return
        indexes = [p for p in self.find_peaks_in_region(self.save_region)
                   if np.isfinite(self.result.shift1[p])]
        if len(indexes) == 0:
            message(self, "There are no fitted peaks in the selected region.")
            return

        folder = os.path.join(os.getcwd(), "fits")
        if os.path.exists(os.path.join(folder, "summary.txt")):
            if message(self, "{} already holds saved fits. Overwrite them?".format(folder),
                       style=wx.YES_NO) != wx.ID_YES:
                return

        try:
            with wx.BusyCursor():
                self.save_fits(folder, indexes)
        except OSError as error:
            message(self, "The fits could not be saved ({}).".format(error))
            return
        message(self, "The fits of {} peaks have been saved in {}. The plots are in "
                "plots/png, plots/pdf and plots/svg.".format(len(indexes), folder))

    def save_fits(self, folder, indexes):
        plots = os.path.join(folder, "plots")
        os.makedirs(plots, exist_ok=True)
        analysis, result = self.analysis, self.result

        header = [
            "# Pseudo-3D global fit, saved {}".format(datetime.datetime.now().isoformat(timespec="seconds")),
            "# Analysis: {}".format(analysis.mode),
            "# Values (one per plane): {}".format(", ".join("{:g}".format(v) for v in analysis.values)),
        ]
        if analysis.counters is not None:
            header.append("# Delays (s) = counter x loop duration, with a loop duration of "
                          "{:g} s".format(analysis.loop_duration))
            header.append("# Counters (one per plane): {}".format(
                ", ".join(str(int(c)) for c in analysis.counters)))
        if analysis.mode == CPMG:
            header.append("# T relax (s): {:g}. The first plane is the reference (I0).".format(analysis.t_relax))
            dic = getattr(getattr(self.bore.main_frame, "nmrdata", None), "dic", None)
            info = find_spectrometer_info(dic)
            if info["h_larmor"]:
                header.append("# 1H Larmor frequency (MHz): {:.4f}".format(info["h_larmor"]))
            for key, nucleus in [("n_carrier", "15N"), ("c_carrier", "13C"), ("h_carrier", "1H")]:
                if info[key] is not None:
                    header.append("# {} carrier (ppm): {:.4f}".format(nucleus, info[key]))
        if analysis.mode == HETNOE:
            header.append("# Reference plane: {}, saturation plane: {}. NOE = I_sat/I_ref, "
                          "enhancement = (I_sat - I_ref)/I_ref.".format(
                              analysis.ref_plane + 1, analysis.sat_plane + 1))
        if self.save_region is not None:
            header.append("# Region: {} {:.4f}-{:.4f}, {} {:.4f}-{:.4f}".format(
                self.axis_labels[0], self.save_region[0], self.save_region[1],
                self.axis_labels[1], self.save_region[2], self.save_region[3]))
        header.append("# Linewidths are full widths at half maximum of the fitted Gaussians.")
        header.append("# Intensity errors come from the differences between planes with repeated "
                      "values ('duplicates'), or without repeats from the RMS noise of each plane "
                      "('spectral noise').")

        if analysis.mode == HETNOE:
            if analysis.bootstrap is not None:
                header.append("# NOE errors: Monte Carlo with {} samples, seed {}; intervals are "
                              "{:g}% percentile intervals.".format(
                                  analysis.bootstrap["samples"], analysis.bootstrap["seed"],
                                  CONFIDENCE))
            else:
                header.append("# NOE errors: error propagation.")
        elif analysis.bootstrap is not None:
            header.append(
                "# Rate errors: bootstrap with {} samples, method '{}', seed {}. Errors are "
                "standard deviations of the bootstrap distributions; intervals are {:g}% "
                "percentile intervals.".format(
                    analysis.bootstrap["samples"], analysis.bootstrap["method"],
                    analysis.bootstrap["seed"], CONFIDENCE))
        else:
            header.append("# Rate errors: covariance matrix of the exponential fit "
                          "(CPMG: error propagation).")

        headers, rows = build_summary_table(result, analysis, self.hz_per_ppm,
                                            self.axis_labels, indexes)
        with open(os.path.join(folder, "summary.txt"), "w") as file:
            file.write("\n".join(header) + "\n")
            file.write("\t".join(headers) + "\n")
            for row in rows:
                file.write("\t".join(row) + "\n")

        with open(os.path.join(folder, "intensities.txt"), "w") as file:
            file.write("\n".join(header) + "\n")
            columns = ["Plane"]
            if analysis.counters is not None:
                columns.append("Counter")
            columns.append({RELAXATION: "Delay (s)", CPMG: "nu_CPMG (Hz)",
                            HETNOE: "Role"}[analysis.mode])
            for p in indexes:
                columns += [str(result.names[p]), str(result.names[p]) + "_error"]
            file.write("\t".join(columns) + "\n")
            for z in range(self.nz):
                line = [str(z + 1)]
                if analysis.counters is not None:
                    line.append(str(int(analysis.counters[z])))
                if analysis.mode == HETNOE:
                    line.append("reference" if z == analysis.ref_plane else
                                "saturation" if z == analysis.sat_plane else "unused")
                else:
                    line.append("{:g}".format(analysis.values[z]))
                for p in indexes:
                    line += [format_number(analysis.intensities[p, z], 8),
                             format_number(analysis.errors[p, z], 6)]
                file.write("\t".join(line) + "\n")

        if analysis.mode == CPMG:
            with open(os.path.join(folder, "r2eff.txt"), "w") as file:
                file.write("\n".join(header) + "\n")
                columns = ["Plane", "nu_CPMG (Hz)"]
                for p in indexes:
                    name = str(result.names[p])
                    columns += [name + "_R2eff", name + "_error", name + "_low", name + "_high"]
                file.write("\t".join(columns) + "\n")
                others = analysis.r2eff[indexes[0]]["indexes"]
                for k, z in enumerate(others):
                    line = [str(z + 1), "{:g}".format(analysis.values[z])]
                    for p in indexes:
                        r2 = analysis.r2eff[p]
                        line += [format_number(r2["r2"][k], 6), format_number(r2["r2_err"][k], 6),
                                 format_number(r2["r2_low"][k], 6), format_number(r2["r2_high"][k], 6)]
                    file.write("\t".join(line) + "\n")

        # Bootstrap samples, so that comparisons can use them later
        if analysis.bootstrap is not None and analysis.mode in (RELAXATION, HETNOE):
            samples_folder = os.path.join(folder, "bootstrap")
            os.makedirs(samples_folder, exist_ok=True)
            for p in indexes:
                path = os.path.join(samples_folder, safe_file_name(result.names[p]) + ".txt")
                if analysis.mode == RELAXATION:
                    fit = analysis.exp_fits[p]
                    if fit.get("R_samples") is None:
                        continue
                    np.savetxt(path, np.column_stack([fit["I0_samples"], fit["R_samples"]]),
                               header="Bootstrap samples ({})\nI0\tR (1/s)".format(fit["error_method"]),
                               delimiter="\t")
                else:
                    h = analysis.hetnoe[p]
                    if h.get("noe_samples") is None:
                        continue
                    np.savetxt(path, np.column_stack([h["noe_samples"], h["noe_samples"] - 1.0]),
                               header="Bootstrap samples ({})\nNOE\tEnhancement".format(h["error_method"]),
                               delimiter="\t")

        # One plot per peak, in each format
        for p in indexes:
            if analysis.mode == CPMG:
                figure = Figure(figsize=(10, 4))
                FigureCanvasAgg(figure)
                ax_int, ax_r2 = figure.subplots(1, 2)
            else:
                figure = Figure(figsize=(6, 4.5))
                FigureCanvasAgg(figure)
                ax_int, ax_r2 = figure.add_subplot(111), None
            draw_peak_curves(analysis, p, ax_int, ax_r2, name=result.names[p])
            figure.tight_layout()
            save_figure(figure, plots, safe_file_name(result.names[p]))

        # An overview of the data and fit, in each format
        figure = Figure(figsize=(8, 7))
        FigureCanvasAgg(figure)
        ax = figure.add_subplot(111)
        overview_plane = analysis.ref_plane if analysis.mode == HETNOE else 0
        self.draw_contours(ax, overview_plane, show_names=True, subset=indexes)
        if self.save_region is not None:
            xmin, xmax, ymin, ymax = self.save_region
            ax.set_xlim((xmax, xmin) if self.ppm_axes[0] else (xmin, xmax))
            ax.set_ylim((ymax, ymin) if self.ppm_axes[1] else (ymin, ymax))
        else:
            ax.set_xlim(self.ax_map.get_xlim())
            ax.set_ylim(self.ax_map.get_ylim())
        ax.set_title("Plane {}: data and global fit".format(overview_plane + 1))
        figure.tight_layout()
        for extension in PLOT_FORMATS:
            figure.savefig(os.path.join(folder, "overview_plane{}.".format(overview_plane + 1)
                                        + extension), dpi=150)





# --------------------------------------------------------------------------- #
# Relaxation rates / hetNOEs against residue number (the framework of
# compare_relaxation.py, inside the application)
# --------------------------------------------------------------------------- #

# The quantities which can be plotted, with the summary.txt columns they come from
RESIDUE_QUANTITIES = {
    "R": {"title": "Relaxation rate", "axis": r"R (s$^{-1}$)", "column": "R (1/s)",
          "error": "R error (1/s)", "interval": r"R ([\d.]+)% \(1/s\)"},
    "T": {"title": "Relaxation time", "axis": "T (s)", "column": "T (s)",
          "error": "T error (s)", "interval": r"T ([\d.]+)% \(s\)"},
    "NOE": {"title": "Heteronuclear NOE", "axis": r"NOE ($I_{sat}/I_{ref}$)",
            "column": "NOE", "error": "NOE error", "interval": r"NOE ([\d.]+)%"},
    "Enhancement": {"title": "Fractional enhancement",
                    "axis": r"$(I_{sat}-I_{ref})/I_{ref}$", "column": "Enhancement",
                    "error": "Enhancement error", "interval": r"Enhancement ([\d.]+)%"},
}

# Colours for the minor states, different from the default matplotlib cycle
MINOR_COLOURS = ["#e7298a", "#66a61e", "#e6ab02", "#7570b3", "#a6761d", "#1b9e77"]


def residue_colour(k):
    cycle = matplotlib.rcParams["axes.prop_cycle"].by_key()["color"]
    return cycle[k % len(cycle)]


def to_float(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return np.nan


def parse_peak_name(name):
    """
    (residue number, residue type, suffix) of a peak name, or None. Both orders
    are read: 2QH-N -> (2, "Q", "H-N") and Q2H-N -> (2, "Q", "H-N").
    """
    name = str(name).strip()
    match = re.match(r"^(\d+)([A-Za-z])(.*)$", name)
    if match:
        return int(match.group(1)), match.group(2).upper(), match.group(3)
    match = re.match(r"^([A-Za-z])(\d+)(.*)$", name)
    if match:
        return int(match.group(2)), match.group(1).upper(), match.group(3)
    return None


def is_minor_state(suffix):
    """Minor states have a suffix ending in a number, e.g. the H-N2 of 2QH-N2."""
    return bool(re.search(r"\d$", suffix))


def parse_residue_list(text):
    """The residue numbers of text such as '12, 30-35 41'."""
    residues = set()
    for token in re.split(r"[\s,;]+", str(text).strip()):
        if token == "":
            continue
        match = re.fullmatch(r"(\d+)\s*-\s*(\d+)", token)
        if match:
            a, b = sorted([int(match.group(1)), int(match.group(2))])
            residues.update(range(a, b + 1))
        elif token.isdigit():
            residues.add(int(token))
        else:
            raise ValueError("'{}' is not a residue number or range".format(token))
    return residues


def residue_ranges(residues):
    """12, 30-35, 41 from a set of residue numbers."""
    residues = sorted(residues)
    parts, start = [], None
    for i, r in enumerate(residues):
        if start is None:
            start = r
        if i == len(residues) - 1 or residues[i + 1] != r + 1:
            parts.append(str(start) if start == r else "{}-{}".format(start, r))
            start = None
    return ", ".join(parts)


def find_summary_file(folder):
    """The summary.txt of a fit folder, which may be given as its parent."""
    for candidate in [os.path.join(folder, "summary.txt"),
                      os.path.join(folder, "fits", "summary.txt")]:
        if os.path.isfile(candidate):
            return candidate
    return None


def read_summary_file(path):
    """The column names and the rows of a summary.txt."""
    headers, rows = None, []
    with open(path) as file:
        for line in file:
            line = line.rstrip("\n")
            if line.strip() == "" or line.startswith("#"):
                continue
            parts = [part.strip() for part in line.split("\t")]
            if headers is None:
                headers = parts
            else:
                rows.append(parts)
    if headers is None:
        raise ValueError("{} holds no table".format(path))
    return headers, rows


def read_bootstrap_samples(fit_folder, name):
    """The bootstrap samples saved for a peak, as {"R": ...} or {"NOE": ...}."""
    path = os.path.join(fit_folder, "bootstrap", safe_file_name(name) + ".txt")
    if not os.path.isfile(path):
        return None
    try:
        with open(path) as file:
            head = "".join(line for line in file if line.startswith("#"))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            values = np.loadtxt(path, ndmin=2, comments="#")
    except (OSError, ValueError):
        return None
    if values.size == 0:
        return None
    if "NOE" in head:
        return {"NOE": values[:, 0]}
    if values.shape[1] > 1:
        return {"R": values[:, 1]}
    return None


def find_analysis_samples(analysis, p):
    """The bootstrap samples of a peak of a fit which has not been saved."""
    if analysis.mode == RELAXATION:
        samples = analysis.exp_fits[p].get("R_samples")
        return None if samples is None else {"R": samples}
    if analysis.mode == HETNOE:
        samples = analysis.hetnoe[p].get("noe_samples")
        return None if samples is None else {"NOE": samples}
    return None


def derive_samples(samples, quantity):
    """The bootstrap samples of one quantity, worked out from those saved."""
    if not samples:
        return None
    if quantity == "R":
        s = samples.get("R")
    elif quantity == "T":
        r = samples.get("R")
        s = None if r is None else 1.0 / r[r > 0]
    elif quantity == "NOE":
        s = samples.get("NOE")
    else:
        n = samples.get("NOE")
        s = None if n is None else n - 1.0
    if s is None:
        return None
    s = np.asarray(s, dtype=float)
    s = s[np.isfinite(s)]
    return s if len(s) > 20 else None


def find_interval_columns(headers, pattern):
    """The lower and upper percentile columns of a quantity, if it has them."""
    found = []
    for name in headers:
        match = re.fullmatch(pattern, name)
        if match:
            found.append((float(match.group(1)), name))
    if len(found) < 2:
        return None, None
    found.sort()
    return found[0][1], found[-1][1]


def default_label(folder):
    """The name of the folder, or of the folder above it when it is called fits."""
    folder = os.path.abspath(str(folder).rstrip("/\\"))
    name = os.path.basename(folder)
    if name.lower() == "fits":
        name = os.path.basename(os.path.dirname(folder))
    return name or folder

def make_unique_label(label, existing):
    """label, or label_2, label_3, ... if it is already used."""
    label = str(label).strip() or "data"
    base, n = label, 1
    while label in existing:
        n += 1
        label = "{}_{}".format(base, n)
    return label


class ResidueDataset:
    """The fitted values of one experiment, by residue (major and minor states)."""

    def __init__(self, label, headers, rows, samples=None, source=""):
        self.label = label
        self.source = source
        self.headers = list(headers)
        self.entries = []
        self.skipped = []
        if "Peak" not in self.headers:
            raise ValueError("the table has no 'Peak' column")
        name_column = self.headers.index("Peak")
        samples = samples or {}

        for row in rows:
            if name_column >= len(row):
                continue
            name = row[name_column]
            parsed = parse_peak_name(name)
            if parsed is None:
                self.skipped.append(name)
                continue
            residue, residue_type, suffix = parsed
            self.entries.append({
                "name": name, "residue": residue, "type": residue_type,
                "suffix": suffix, "minor": is_minor_state(suffix),
                "row": {h: row[i] for i, h in enumerate(self.headers) if i < len(row)},
                "samples": samples.get(name),
            })

    @classmethod
    def from_folder(cls, folder, label):
        path = find_summary_file(folder)
        if path is None:
            raise ValueError("no summary.txt was found in {} or {}".format(
                folder, os.path.join(folder, "fits")))
        headers, rows = read_summary_file(path)
        fit_folder = os.path.dirname(path)
        name_column = headers.index("Peak") if "Peak" in headers else None
        samples = {}
        if name_column is not None:
            for row in rows:
                if name_column < len(row):
                    samples[row[name_column]] = read_bootstrap_samples(fit_folder, row[name_column])
        return cls(label, headers, rows, samples, source=path)

    def available(self):
        return [q for q, spec in RESIDUE_QUANTITIES.items() if spec["column"] in self.headers]

    def quantity_entries(self, quantity, minor):
        """{(residue, suffix): entry} for the major (or minor) states."""
        spec = RESIDUE_QUANTITIES[quantity]
        low_column, high_column = find_interval_columns(self.headers, spec["interval"])
        out = {}
        for e in self.entries:
            if e["minor"] != minor:
                continue
            value = to_float(e["row"].get(spec["column"]))
            if not np.isfinite(value):
                continue
            key = (e["residue"], e["suffix"])
            if key in out:
                continue
            out[key] = {
                "name": e["name"], "residue": e["residue"], "type": e["type"],
                "suffix": e["suffix"], "minor": minor, "value": value,
                "error": to_float(e["row"].get(spec["error"])),
                "low": to_float(e["row"].get(low_column)) if low_column else np.nan,
                "high": to_float(e["row"].get(high_column)) if high_column else np.nan,
                "samples": derive_samples(e["samples"], quantity),
            }
        return out


class HiddenResidues:
    """
    Residues hidden from the plots. Whole residues (all their states) can be
    hidden, or single peaks (residue, suffix). Either can apply to every data
    set (label None) or to one data set.
    """

    def __init__(self):
        self.residues = {None: set()}
        self.peaks = {None: set()}

    def hidden(self, label, key):
        for scope in (None, label):
            if key[0] in self.residues.get(scope, set()) or key in self.peaks.get(scope, set()):
                return True
        return False

    def rename(self, old, new):
        """Residues hidden in one data set follow it when it is renamed."""
        for store in (self.residues, self.peaks):
            if old in store:
                store.setdefault(new, set()).update(store.pop(old))

    def forget(self, label):
        """Drop what was hidden in a data set which has been removed."""
        self.residues.pop(label, None)
        self.peaks.pop(label, None)

    def toggle(self, key, scope=None, point_label=None):
        """Hide a peak, or bring it back if it is hidden. True if it is now hidden."""
        if self.hidden(point_label if scope is None else scope, key):
            scopes = list(set(self.residues) | set(self.peaks)) if scope is None else [scope]
            for s in scopes:
                self.residues.get(s, set()).discard(key[0])
                self.peaks.get(s, set()).discard(key)
            return False
        self.peaks.setdefault(scope, set()).add(key)
        return True

    def clear(self):
        self.residues = {None: set()}
        self.peaks = {None: set()}

    def read_file(self, path):
        """Read a file in the format of compare_relaxation.py (--exclude-file)."""
        with open(path) as file:
            for number, line in enumerate(file, 1):
                line = line.split("#")[0].strip()
                if line == "":
                    continue
                label = None
                if ":" in line:
                    label, line = [part.strip() for part in line.split(":", 1)]
                try:
                    self.residues.setdefault(label, set()).update(parse_residue_list(line))
                except ValueError as error:
                    raise ValueError("line {} of {}: {}".format(number, path, error))

    def write_file(self, path, names):
        """
        Write the hidden residues so that compare_relaxation.py can read them.
        Hidden minor states are written as comments, which it ignores.
        names maps (residue, suffix) to a peak name.
        """
        def major_residues(scope):
            residues = set(self.residues.get(scope, set()))
            for key in self.peaks.get(scope, set()):
                if not is_minor_state(key[1]):
                    residues.add(key[0])
            return residues

        with open(path, "w") as file:
            file.write("# Residues hidden in every data set\n")
            everywhere = major_residues(None)
            if everywhere:
                file.write(residue_ranges(everywhere) + "\n")
            file.write("# Residues hidden in one data set only (label: residues)\n")
            for scope in sorted(s for s in set(self.residues) | set(self.peaks) if s is not None):
                residues = major_residues(scope)
                if residues:
                    file.write("{}: {}\n".format(scope, residue_ranges(residues)))
            file.write("# Hidden minor states (not read by compare_relaxation.py)\n")
            for scope in set(self.peaks):
                for key in sorted(self.peaks[scope]):
                    if is_minor_state(key[1]):
                        file.write("# {}{}\n".format(
                            "" if scope is None else scope + ": ",
                            names.get(key, "{}{}".format(key[0], key[1]))))


def compare_entries(a, b, mode, rng, samples=5000):
    """
    The ratio b/a (or difference b - a) of two entries. The error comes from
    pairing their bootstrap samples when both have them, and from error
    propagation otherwise.
    """
    if mode == "Ratio":
        if a["value"] == 0:
            return None
        q = b["value"] / a["value"]
    else:
        q = b["value"] - a["value"]
    out = {"value": q, "error": np.nan, "low": np.nan, "high": np.nan,
           "method": "error propagation"}

    if a["samples"] is not None and b["samples"] is not None:
        da = rng.choice(a["samples"], samples)
        db = rng.choice(b["samples"], samples)
        if mode == "Ratio":
            keep = np.abs(da) > 0
            draws = db[keep] / da[keep]
        else:
            draws = db - da
        draws = draws[np.isfinite(draws)]
        if len(draws) > 20:
            out["error"] = float(np.std(draws, ddof=1))
            out["low"], out["high"] = percentile_interval(draws)
            out["method"] = "bootstrap"
    if out["method"] == "error propagation":
        with np.errstate(divide="ignore", invalid="ignore"):
            if mode == "Ratio":
                out["error"] = abs(q) * np.sqrt((a["error"] / a["value"]) ** 2
                                                + (b["error"] / b["value"]) ** 2)
            else:
                out["error"] = np.sqrt(a["error"] ** 2 + b["error"] ** 2)
    return out


def residue_error_bars(entries, mode):
    """Asymmetric error bars (2 x N), from the errors or the intervals."""
    lower, upper = [], []
    for e in entries:
        if mode == "ci" and np.isfinite(e["low"]) and np.isfinite(e["high"]):
            lower.append(max(e["value"] - e["low"], 0.0))
            upper.append(max(e["high"] - e["value"], 0.0))
        else:
            error = e["error"] if np.isfinite(e["error"]) else 0.0
            lower.append(error)
            upper.append(error)
    return np.array([lower, upper])


def residue_offsets(number):
    width = 0.6 / max(number, 1)
    return [(k - (number - 1) / 2) * width for k in range(number)]


class ResiduePlotWindow(wx.Frame):
    """
    Relaxation rates / times or hetNOEs against residue number, for the fit
    which has just been done and for fit folders from other conditions.
    Residues can be hidden by clicking, minor states can be shown on top, and
    each data set can be compared with a reference by ratio or difference.
    """

    def __init__(self, parent, datasets):
        displays = (wx.Display(i) for i in range(wx.Display.GetCount()))
        sizes = [display.GetGeometry().GetSize() for display in displays]
        self.display_index = max(wx.Display.GetFromWindow(parent), 0)
        self.display_index_current = self.display_index
        self.width = int(1.0 * sizes[self.display_index][0])
        self.height = int(0.875 * sizes[self.display_index][1])
        

        # One data set (the fit which has just been done) or several fit folders
        self.datasets = list(datasets) if isinstance(datasets, (list, tuple)) else [datasets]
        title = "Results against residue number - " + " / ".join(d.label for d in self.datasets)
        wx.Frame.__init__(self, parent=parent, title=title,
                                  size=(self.width, self.height))

        self.hidden = HiddenResidues()
        self.rng = np.random.default_rng(0)
        self.artists = []
        self.hover = None
        self.limits = None

        self.panel_residue = wx.Panel(self, -1)
        self.main_residue_sizer = wx.BoxSizer(wx.VERTICAL)
        self.panel_residue.SetSizer(self.main_residue_sizer)

        self.fig_residue = Figure(layout="constrained")
        self.canvas_residue = FigCanvas(self.panel_residue, -1, self.fig_residue)
        self.toolbar_residue = NavigationToolbar(self.canvas_residue)
        self.main_residue_sizer.Add(self.canvas_residue, 1, wx.EXPAND)
        self.main_residue_sizer.Add(self.toolbar_residue, 0, wx.EXPAND)

        self.residue_sizer = self.make_controls()
        self.main_residue_sizer.Add(self.residue_sizer, 0, wx.ALIGN_CENTER_HORIZONTAL | wx.ALL, 4)

        self.canvas_residue.mpl_connect("pick_event", self.on_pick)
        self.canvas_residue.mpl_connect("motion_notify_event", self.on_motion)

        self.update_dataset_controls()
        self.redraw(reset=True)

        self.Show()
        self.Centre()
        # Resize to ensure that the canvas gets the correct DPI of the current display
        w, h = self.GetSize()
        self.SetSize(w + 1, h)
        self.SetSize(w, h)
        # Bind method to check/resize the window when the frame is moved
        self.Bind(wx.EVT_MOVE, self.OnMoveFrame)

        # Bind method to resize the window when the frame is resized
        self.Bind(wx.EVT_SIZE, self.OnSizeFrame)

    # ---------------------------------------------------- frame handling ----

    def OnMoveFrame(self, event):
        # Get the new default display if the frame is moved
        displays = (wx.Display(i) for i in range(wx.Display.GetCount()))
        sizes = [display.GetGeometry().GetSize() for display in displays]
        display_index = wx.Display.GetFromWindow(self)
        if display_index != wx.NOT_FOUND and display_index != self.display_index_current:
            self.display_index_current = display_index
            self.width = int(1.0 * sizes[display_index][0])
            self.height = int(0.875 * sizes[display_index][1])
            self.SetSize((self.width, self.height))
            self.canvas_residue.SetSize(
                (
                    int(self.width * 0.0104),
                    int((self.height - self.residue_sizer.GetMinSize()[1] - 100) * 0.0104),
                )
            )
            self.fig_residue.set_size_inches(
                self.width * 0.0104,
                (self.height - self.residue_sizer.GetMinSize()[1] - 100) * 0.0104,
            )
        # Resize to ensure that the canvas gets the correct DPI of the current display
        w, h = self.GetSize()
        self.SetSize(w + 1, h)
        self.SetSize(w, h)
        self.UpdateResidueFrame()

        event.Skip()

    def OnSizeFrame(self, event):
        # Get the new frame size
        self.width, self.height = self.GetSize()
        self.SetSize((self.width, self.height))
        self.canvas_residue.SetSize(
            (
                int(self.width * 0.0104),
                int((self.height - self.residue_sizer.GetMinSize()[1] - 100) * 0.0104),
            )
        )
        self.fig_residue.set_size_inches(
            self.width * 0.0104,
            (self.height - self.residue_sizer.GetMinSize()[1] - 100) * 0.0104,
        )
        self.UpdateResidueFrame()
        event.Skip()

    def UpdateResidueFrame(self):
        self.canvas_residue.draw()
        self.canvas_residue.Refresh()
        self.canvas_residue.Update()
        self.panel_residue.Refresh()
        self.panel_residue.Update()

    # ------------------------------------------------------------ controls --

    def make_controls(self):
        p = self.panel_residue
        sizer = wx.BoxSizer(wx.VERTICAL)
        row1, row2, row3 = (wx.BoxSizer(wx.HORIZONTAL), wx.BoxSizer(wx.HORIZONTAL),
                            wx.BoxSizer(wx.HORIZONTAL))

        # Filled by update_quantity_choice with what any data set holds
        self.quantity_choice = wx.Choice(p, choices=[])
        self.quantity_keys = []
        self.quantity_choice.Bind(wx.EVT_CHOICE, lambda e: self.redraw(reset=True))

        self.error_choice = wx.Choice(p, choices=["Errors (SD)", "{:g}% intervals".format(CONFIDENCE)])
        self.error_choice.SetSelection(0)
        self.error_choice.Bind(wx.EVT_CHOICE, lambda e: self.redraw())

        self.minor_box = wx.CheckBox(p, -1, "Show minor states")
        self.minor_box.SetToolTip("Peaks whose name ends in a number (e.g. 2QH-N2), drawn on "
                                  "top as diamonds in a different colour.")
        self.minor_box.Bind(wx.EVT_CHECKBOX, lambda e: self.redraw())
        self.hidden_box = wx.CheckBox(p, -1, "Show hidden")
        self.hidden_box.SetValue(True)
        self.hidden_box.SetToolTip("Draw hidden residues as grey crosses so that they can "
                                   "be clicked back.")
        self.hidden_box.Bind(wx.EVT_CHECKBOX, lambda e: self.redraw())

        self.compare_box = wx.CheckBox(p, -1, "Compare:")
        self.compare_box.SetValue(True)
        self.compare_box.Bind(wx.EVT_CHECKBOX, lambda e: self.redraw(reset=True))
        self.compare_choice = wx.Choice(p, choices=["Ratio", "Difference"])
        self.compare_choice.SetSelection(0)
        self.compare_choice.Bind(wx.EVT_CHOICE, lambda e: self.redraw(reset=True))
        self.reference_choice = wx.Choice(p, choices=[])
        self.reference_choice.Bind(wx.EVT_CHOICE, lambda e: self.redraw(reset=True))

        self.outlier_box = wx.TextCtrl(p, value="0", size=(40, -1), style=wx.TE_PROCESS_ENTER)
        self.outlier_box.SetToolTip("Label residues whose ratio/difference is more than this "
                                    "many SD from the mean (0 = no labels). Press Enter.")
        self.outlier_box.Bind(wx.EVT_TEXT_ENTER, lambda e: self.redraw())

        for item in [wx.StaticText(p, -1, "Plot:"), self.quantity_choice, self.error_choice,
                     self.minor_box, self.hidden_box, self.compare_box, self.compare_choice,
                     wx.StaticText(p, -1, "to"), self.reference_choice,
                     wx.StaticText(p, -1, "Label outliers >"), self.outlier_box,
                     wx.StaticText(p, -1, "SD")]:
            row1.Add(item, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)

        add = wx.Button(p, label="Add fit folder...")
        add.Bind(wx.EVT_BUTTON, self.OnAddFolder)
        add.SetToolTip("Overlay the results of a fits folder (or the folder holding it) "
                       "for the same protein under different conditions.")
        self.dataset_choice = wx.Choice(p, choices=[])
        rename = wx.Button(p, label="Rename...")
        rename.Bind(wx.EVT_BUTTON, self.OnRenameDataset)
        remove = wx.Button(p, label="Remove data set")
        remove.Bind(wx.EVT_BUTTON, self.OnRemoveDataset)
        self.hide_text = wx.TextCtrl(p, value="", size=(160, -1), style=wx.TE_PROCESS_ENTER)
        self.hide_text.SetToolTip("Residues hidden in every data set, e.g. 1-3, 55")
        self.hide_text.Bind(wx.EVT_TEXT_ENTER, self.OnApplyHidden)
        apply_hidden = wx.Button(p, label="Apply")
        apply_hidden.Bind(wx.EVT_BUTTON, self.OnApplyHidden)
        load_hidden = wx.Button(p, label="Load hidden list...")
        load_hidden.Bind(wx.EVT_BUTTON, self.OnLoadHidden)
        clear_hidden = wx.Button(p, label="Show all")
        clear_hidden.Bind(wx.EVT_BUTTON, self.OnClearHidden)
        save = wx.Button(p, label="Save (png, pdf, svg + table)")
        save.Bind(wx.EVT_BUTTON, self.OnSave)
        for item in [add, wx.StaticText(p, -1, "Data set:"), self.dataset_choice, rename,
                     remove, wx.StaticText(p, -1, "Hide residues:"), self.hide_text,
                     apply_hidden, load_hidden, clear_hidden, save]:
            row2.Add(item, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)

        self.status_text = wx.StaticText(p, -1, "")
        row3.Add(wx.StaticText(p, -1, "Click a point to hide/show it in every data set, "
                               "shift-click (top plot) for one data set only."),
                 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)
        row3.Add(self.status_text, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)

        for row in [row1, row2, row3]:
            sizer.Add(row, 0, wx.ALIGN_CENTER_HORIZONTAL)
        return sizer

    def update_quantity_choice(self):
        """Offer every quantity which at least one data set holds."""
        selection = self.quantity_choice.GetSelection()
        current = (self.quantity_keys[selection]
                   if self.quantity_keys and 0 <= selection < len(self.quantity_keys) else None)
        keys = [q for q in RESIDUE_QUANTITIES
                if any(q in d.available() for d in self.datasets)]
        self.quantity_keys = keys
        self.quantity_choice.SetItems(
            [RESIDUE_QUANTITIES[q]["title"] + " (" + q + ")" for q in keys])
        if keys:
            self.quantity_choice.SetSelection(keys.index(current) if current in keys else 0)

    def update_dataset_controls(self, reference=None):
        labels = [d.label for d in self.datasets]
        if reference is None:
            reference = self.reference_choice.GetStringSelection()
        self.reference_choice.SetItems(labels)
        self.reference_choice.SetSelection(labels.index(reference) if reference in labels else 0)

        selected = self.dataset_choice.GetStringSelection()
        self.dataset_choice.SetItems(labels)
        if labels:
            self.dataset_choice.SetSelection(
                labels.index(selected) if selected in labels else len(labels) - 1)

        self.update_quantity_choice()
        self.SetTitle("Results against residue number - " + " / ".join(labels))
        self.panel_residue.Layout()

    def find_quantity(self):
        return self.quantity_keys[max(self.quantity_choice.GetSelection(), 0)]

    # ----------------------------------------------------------- drawing ----

    def find_datasets(self, quantity):
        return [d for d in self.datasets if quantity in d.available()]

    def find_reference(self, datasets):
        label = self.reference_choice.GetStringSelection()
        for d in datasets:
            if d.label == label:
                return d
        return datasets[0]

    def read_outlier_sd(self):
        try:
            return max(float(self.outlier_box.GetValue()), 0.0)
        except ValueError:
            return 0.0

    def draw_figure(self, figure, interactive):
        """Draw the plots into a figure, returning the clickable artists."""
        figure.clear()
        quantity = self.find_quantity()
        spec = RESIDUE_QUANTITIES[quantity]
        datasets = self.find_datasets(quantity)
        reference = self.find_reference(datasets)
        compare = len(datasets) > 1 and self.compare_box.GetValue()
        compare_mode = self.compare_choice.GetStringSelection()
        error_mode = "ci" if self.error_choice.GetSelection() == 1 else "sd"
        show_minor = self.minor_box.GetValue()
        show_hidden = interactive and self.hidden_box.GetValue()
        states = [False, True] if show_minor else [False]

        axes = figure.subplots(2 if compare else 1, 1, sharex=True, squeeze=False)[:, 0]
        artists, residues = [], []

        def register(artist, keys, label, entries, point_label=None):
            artist.set_picker(5)
            artist.keys = list(keys)
            artist.dataset = label
            artist.point_label = point_label or label
            artist.entries = entries
            artists.append(artist)

        # The values of each data set
        self.cache = {}
        for k, (d, shift) in enumerate(zip(datasets, residue_offsets(len(datasets)))):
            for minor in states:
                entries = d.quantity_entries(quantity, minor)
                self.cache[(d.label, minor)] = entries
                keys = sorted(entries)
                residues += [key[0] for key in keys]
                kept = [key for key in keys if not self.hidden.hidden(d.label, key)]
                removed = [key for key in keys if key not in kept]
                colour = MINOR_COLOURS[k % len(MINOR_COLOURS)] if minor else residue_colour(k)
                if kept:
                    shown = [entries[key] for key in kept]
                    container = axes[0].errorbar(
                        [key[0] + shift for key in kept], [e["value"] for e in shown],
                        yerr=residue_error_bars(shown, error_mode),
                        fmt="D" if minor else "o", ms=5 if minor else 4, capsize=2,
                        elinewidth=0.8, color=colour, zorder=4 if minor else 3,
                        label="{}{} ({})".format(d.label, " minor states" if minor else "",
                                                 len(kept)))
                    register(container.lines[0], kept, d.label, entries)
                if show_hidden and removed:
                    (line,) = axes[0].plot([key[0] + shift for key in removed],
                                           [entries[key]["value"] for key in removed],
                                           "x", color="grey", ms=6, zorder=2)
                    register(line, removed, d.label, entries)

        axes[0].set_ylabel(spec["axis"])
        axes[0].set_title(spec["title"])
        axes[0].legend(fontsize=8)
        axes[0].grid(alpha=0.3)

        # Each data set compared with the reference
        self.comparisons = {}
        if compare:
            baseline = 1.0 if compare_mode == "Ratio" else 0.0
            axes[1].axhline(baseline, color="k", lw=0.8)
            others = [d for d in datasets if d is not reference]
            for k, (d, shift) in enumerate(zip(others, residue_offsets(len(others)))):
                number = datasets.index(d)
                for minor in states:
                    ref_entries = self.cache[(reference.label, minor)]
                    entries = self.cache[(d.label, minor)]
                    values = {}
                    for key in sorted(set(ref_entries) & set(entries)):
                        q = compare_entries(ref_entries[key], entries[key], compare_mode, self.rng)
                        if q is not None:
                            q.update({"name": entries[key]["name"], "type": entries[key]["type"]})
                            values[key] = q
                    self.comparisons[(d.label, minor)] = values

                    def hidden(key):
                        return (self.hidden.hidden(d.label, key)
                                or self.hidden.hidden(reference.label, key))

                    kept = [key for key in sorted(values) if not hidden(key)]
                    removed = [key for key in sorted(values) if hidden(key)]
                    colour = (MINOR_COLOURS[number % len(MINOR_COLOURS)] if minor
                              else residue_colour(number))
                    if kept:
                        shown = [values[key] for key in kept]
                        y = np.array([e["value"] for e in shown])
                        container = axes[1].errorbar(
                            [key[0] + shift for key in kept], y,
                            yerr=residue_error_bars(shown, error_mode),
                            fmt="D" if minor else "o", ms=5 if minor else 4, capsize=2,
                            elinewidth=0.8, color=colour, zorder=4 if minor else 3,
                            label="{} vs {}{}".format(d.label, reference.label,
                                                      " (minor)" if minor else ""))
                        register(container.lines[0], kept, None, values, point_label=d.label)
                        if not minor and len(y) > 1:
                            mean, sd = float(np.mean(y)), float(np.std(y, ddof=1))
                            axes[1].axhline(mean, color=colour, ls="--", lw=0.8,
                                            label="mean = {:.3f} \u00b1 {:.3f} (SD)".format(mean, sd))
                            axes[1].axhspan(mean - sd, mean + sd, color=colour, alpha=0.08, lw=0)

                            # Label residues far from the mean, as --label-outliers does
                            n_sd = self.read_outlier_sd()
                            if n_sd > 0 and sd > 0:
                                for key, value in zip(kept, y):
                                    if abs(value - mean) > n_sd * sd:
                                        axes[1].annotate(
                                            values[key]["name"], (key[0] + shift, value),
                                            xytext=(3, 3), textcoords="offset points",
                                            fontsize=7, color=colour)
                    if show_hidden and removed:
                        (line,) = axes[1].plot([key[0] + shift for key in removed],
                                               [values[key]["value"] for key in removed],
                                               "x", color="grey", ms=6, zorder=2)
                        register(line, removed, None, values, point_label=d.label)

            axes[1].set_ylabel("{} {} {}".format(
                compare_mode, "to" if compare_mode == "Ratio" else "from", reference.label))
            axes[1].legend(fontsize=8)
            axes[1].grid(alpha=0.3)

        axes[-1].set_xlabel("Residue number")
        if residues:
            axes[0].set_xlim(min(residues) - 1, max(residues) + 1)
        self.axes = axes
        return artists

    def redraw(self, reset=False):
        keep = (not reset and self.limits is not None
                and len(self.limits) == len(getattr(self, "axes", [])))
        if keep:
            self.limits = [(ax.get_xlim(), ax.get_ylim()) for ax in self.axes]
        self.hover = None
        self.artists = self.draw_figure(self.fig_residue, interactive=True)
        if keep and len(self.limits) == len(self.axes):
            for ax, (xlim, ylim) in zip(self.axes, self.limits):
                ax.set_xlim(xlim)
                ax.set_ylim(ylim)
        self.limits = [(ax.get_xlim(), ax.get_ylim()) for ax in self.axes]
        self.hide_text.ChangeValue(residue_ranges(self.hidden.residues.get(None, set())))
        self.update_status()
        self.canvas_residue.draw_idle()

    def update_status(self):
        quantity = self.find_quantity()
        parts = []
        for d in self.datasets:
            if quantity not in d.available():
                parts.append("{}: no {}".format(d.label, quantity))
                continue
            major = len(d.quantity_entries(quantity, False))
            minor = len(d.quantity_entries(quantity, True))
            text = "{}: {} residues".format(d.label, major)
            if minor:
                text += ", {} minor".format(minor)
            if d.skipped:
                text += ", {} unassigned skipped".format(len(d.skipped))
            parts.append(text)
        self.status_text.SetLabel("   " + "; ".join(parts))
        self.panel_residue.Layout()

    # ------------------------------------------------------------ events ----

    def on_pick(self, event):
        if navigation_active(self.toolbar_residue):
            return
        artist = event.artist
        keys = getattr(artist, "keys", None)
        if not keys or len(event.ind) == 0:
            return
        key = keys[int(event.ind[0])]
        shift = event.mouseevent.key is not None and "shift" in str(event.mouseevent.key)
        scope = artist.dataset if (shift and artist.dataset is not None) else None
        self.hidden.toggle(key, scope, artist.point_label)
        self.redraw()

    def on_motion(self, event):
        if event.inaxes is None:
            return
        for artist in self.artists:
            if artist.axes is not event.inaxes:
                continue
            contains, details = artist.contains(event)
            if not contains:
                continue
            key = artist.keys[int(details["ind"][0])]
            entry = artist.entries[key]
            text = "{} ({}): {}".format(entry.get("name", key), artist.point_label,
                                        format_with_error(entry["value"], entry["error"]))
            if self.hover is not None:
                try:
                    self.hover.remove()
                except (ValueError, AttributeError, NotImplementedError):
                    pass
            self.hover = event.inaxes.annotate(
                text, (event.xdata, event.ydata), xytext=(10, 10),
                textcoords="offset points", fontsize=8,
                bbox=dict(boxstyle="round", fc="w", alpha=0.9))
            self.canvas_residue.draw_idle()
            return
        if self.hover is not None:
            try:
                self.hover.remove()
            except (ValueError, AttributeError, NotImplementedError):
                pass
            self.hover = None
            self.canvas_residue.draw_idle()

    def OnAddFolder(self, event):
        dlg = wx.DirDialog(self, "Select a fits folder (or the folder holding it)",
                           defaultPath=os.getcwd())
        if dlg.ShowModal() != wx.ID_OK:
            dlg.Destroy()
            return
        folder = dlg.GetPath()
        dlg.Destroy()

        labels = [d.label for d in self.datasets]
        dlg = wx.TextEntryDialog(self, "A name for this data set:", "Overlay",
                                 make_unique_label(default_label(folder), labels))
        if dlg.ShowModal() != wx.ID_OK:
            dlg.Destroy()
            return
        label = make_unique_label(dlg.GetValue().strip() or default_label(folder), labels)
        dlg.Destroy()

        try:
            dataset = ResidueDataset.from_folder(folder, label)
        except (OSError, ValueError) as error:
            message(self, "The fits could not be read ({}).".format(error))
            return
        if not dataset.available():
            message(self, "{} holds no relaxation rates or hetNOEs (CPMG fits cannot be "
                    "plotted against residue number).".format(dataset.source))
            return
        if self.find_quantity() not in dataset.available():
            message(self, "{} holds {} rather than {}. Choose one of those under Plot to "
                    "see it.".format(dataset.source, ", ".join(dataset.available()),
                                     self.find_quantity()))
        self.datasets.append(dataset)
        self.update_dataset_controls()
        self.redraw(reset=True)

    def OnRemoveDataset(self, event):
        label = self.dataset_choice.GetStringSelection()
        if not label:
            return
        if len(self.datasets) == 1:
            message(self, "This is the only data set, so it cannot be removed.")
            return
        self.datasets = [d for d in self.datasets if d.label != label]
        self.hidden.forget(label)
        self.update_dataset_controls()
        self.redraw(reset=True)

    def OnRenameDataset(self, event):
        old = self.dataset_choice.GetStringSelection()
        if not old:
            return
        dlg = wx.TextEntryDialog(self, "A new name for {}:".format(old), "Rename", old)
        if dlg.ShowModal() != wx.ID_OK:
            dlg.Destroy()
            return
        new = dlg.GetValue().strip()
        dlg.Destroy()
        if new == "" or new == old:
            return
        if new in [d.label for d in self.datasets]:
            message(self, "Another data set is already called {}.".format(new))
            return

        reference = self.reference_choice.GetStringSelection()
        for d in self.datasets:
            if d.label == old:
                d.label = new
        self.hidden.rename(old, new)
        self.dataset_choice.SetItems([d.label for d in self.datasets])
        self.dataset_choice.SetStringSelection(new)
        self.update_dataset_controls(reference=new if reference == old else reference)
        self.redraw()

    def OnApplyHidden(self, event):
        try:
            self.hidden.residues[None] = parse_residue_list(self.hide_text.GetValue())
        except ValueError as error:
            message(self, "The residues could not be read ({}).".format(error))
            return
        self.redraw()

    def OnLoadHidden(self, event):
        dlg = wx.FileDialog(self, "Select a list of hidden residues", style=wx.FD_OPEN)
        dlg.SetDirectory(os.getcwd())
        if dlg.ShowModal() != wx.ID_OK:
            dlg.Destroy()
            return
        path = dlg.GetPath()
        dlg.Destroy()
        try:
            self.hidden.read_file(path)
        except (OSError, ValueError) as error:
            message(self, "The list could not be read ({}).".format(error))
            return
        self.redraw()

    def OnClearHidden(self, event):
        self.hidden.clear()
        self.redraw()

    # -------------------------------------------------------------- save ----

    def OnSave(self, event):
        default = os.path.join(os.getcwd(), "fits")
        dlg = wx.DirDialog(self, "Select the folder to save the plots and table in",
                           defaultPath=default if os.path.isdir(default) else os.getcwd())
        if dlg.ShowModal() != wx.ID_OK:
            dlg.Destroy()
            return
        folder = dlg.GetPath()
        dlg.Destroy()

        quantity = self.find_quantity()
        stem = "{}_vs_residue".format(quantity)
        try:
            with wx.BusyCursor():
                datasets = self.find_datasets(quantity)
                residues = [e["residue"] for d in datasets for e in d.entries]
                span = (max(residues) - min(residues)) if residues else 50
                rows = 2 if (len(datasets) > 1 and self.compare_box.GetValue()) else 1
                figure = Figure(figsize=(float(np.clip(span * 0.08, 8, 20)), 4.5 * rows),
                                layout="constrained")
                FigureCanvasAgg(figure)
                self.draw_figure(figure, interactive=False)
                for extension in PLOT_FORMATS:
                    figure.savefig(os.path.join(folder, stem + "." + extension), dpi=150)
                self.write_table(os.path.join(folder, stem + ".txt"), quantity, datasets)
                names = {(e["residue"], e["suffix"]): e["name"]
                         for d in self.datasets for e in d.entries}
                self.hidden.write_file(os.path.join(folder, "hidden_residues.txt"), names)
        except OSError as error:
            message(self, "The results could not be saved ({}).".format(error))
            return
        # The interactive plot was redrawn into another figure, so it is drawn again
        self.redraw()
        message(self, "Saved {0}.png/.pdf/.svg, {0}.txt and hidden_residues.txt in {1}. "
                "hidden_residues.txt can be read by compare_relaxation.py with "
                "--exclude-file.".format(stem, folder))

    def write_table(self, path, quantity, datasets):
        reference = self.find_reference(datasets)
        others = [d for d in datasets if d is not reference]
        entries = {(d.label, minor): d.quantity_entries(quantity, minor)
                   for d in datasets for minor in (False, True)}
        keys = sorted({key for values in entries.values() for key in values})
        compare_mode = self.compare_choice.GetStringSelection()

        columns = ["Residue", "Type", "State"]
        for d in datasets:
            columns += ["{} {}".format(d.label, c) for c in
                        ["peak", quantity, "error", "low", "high", "hidden"]]
        for d in others:
            columns += ["{} vs {} {}".format(d.label, reference.label, c) for c in
                        [compare_mode.lower(), "error", "low", "high", "errors from"]]

        with open(path, "w") as file:
            file.write("# {} against residue number, saved {}\n".format(
                RESIDUE_QUANTITIES[quantity]["title"],
                datetime.datetime.now().isoformat(timespec="seconds")))
            for d in datasets:
                file.write("# {}: {}\n".format(d.label, d.source))
            file.write("# low/high are {:g}% intervals (nan when not bootstrapped)\n".format(CONFIDENCE))
            file.write("\t".join(columns) + "\n")
            for key in keys:
                minor = is_minor_state(key[1])
                types = {entries[(d.label, minor)][key]["type"] for d in datasets
                         if key in entries[(d.label, minor)]}
                line = [str(key[0]), "/".join(sorted(types)),
                        ("minor " if minor else "major ") + key[1]]
                for d in datasets:
                    e = entries[(d.label, minor)].get(key)
                    if e is None:
                        line += ["", "nan", "nan", "nan", "nan", ""]
                    else:
                        line += [e["name"], format_number(e["value"], 6),
                                 format_number(e["error"], 6), format_number(e["low"], 6),
                                 format_number(e["high"], 6),
                                 "yes" if self.hidden.hidden(d.label, key) else "no"]
                for d in others:
                    a = entries[(reference.label, minor)].get(key)
                    b = entries[(d.label, minor)].get(key)
                    q = None if (a is None or b is None) else compare_entries(
                        a, b, compare_mode, self.rng)
                    if q is None:
                        line += ["nan", "nan", "nan", "nan", ""]
                    else:
                        line += [format_number(q["value"], 6), format_number(q["error"], 6),
                                 format_number(q["low"], 6), format_number(q["high"], 6),
                                 q["method"]]
                file.write("\t".join(line) + "\n")



class FitFolderDialog(wx.Dialog):
    """
    Choose the fit folders to plot against residue number, and give each one a
    name. The first data set is the reference for the ratio plot.
    """

    def __init__(self, parent):
        wx.Dialog.__init__(self, parent, title="Fit folders to plot against residue number",
                           size=(860, 400),
                           style=wx.DEFAULT_DIALOG_STYLE | wx.RESIZE_BORDER)
        self.datasets = []

        sizer = wx.BoxSizer(wx.VERTICAL)
        sizer.Add(wx.StaticText(
            self, -1,
            "Add the fits folders (or the folders holding them) to compare, e.g. two "
            "conditions of the same protein. Double-click a name to change it.\n"
            "The first data set is the reference for the ratio plot (this can also be "
            "changed in the plot window)."), 0, wx.ALL, 8)

        self.grid = gridlib.Grid(self)
        self.grid.CreateGrid(0, 3)
        for column, (name, width) in enumerate([("Name", 200), ("Holds", 230),
                                                ("Folder", 380)]):
            self.grid.SetColLabelValue(column, name)
            self.grid.SetColSize(column, width)
        self.grid.SetRowLabelSize(30)
        self.grid.SetSelectionMode(gridlib.Grid.GridSelectRows)
        sizer.Add(self.grid, 1, wx.EXPAND | wx.LEFT | wx.RIGHT, 8)

        buttons = wx.BoxSizer(wx.HORIZONTAL)
        for label, handler in [("Add fit folder(s)...", self.on_add),
                               ("Remove selected", self.on_remove),
                               ("Move up", lambda e: self.on_move(-1)),
                               ("Move down", lambda e: self.on_move(1))]:
            button = wx.Button(self, label=label)
            button.Bind(wx.EVT_BUTTON, handler)
            buttons.Add(button, 0, wx.ALL, 3)
        buttons.AddStretchSpacer()
        ok = wx.Button(self, wx.ID_OK, "Plot")
        ok.Bind(wx.EVT_BUTTON, self.on_ok)
        buttons.Add(ok, 0, wx.ALL, 3)
        buttons.Add(wx.Button(self, wx.ID_CANCEL, "Cancel"), 0, wx.ALL, 3)
        sizer.Add(buttons, 0, wx.EXPAND | wx.ALL, 5)

        self.SetSizer(sizer)
        self.CentreOnParent()

    # ------------------------------------------------------------- rows ----

    def commit_edit(self):
        """Keep a name which is still being typed."""
        if self.grid.IsCellEditControlEnabled():
            self.grid.SaveEditControlValue()
            self.grid.HideCellEditControl()

    def read_names(self):
        self.commit_edit()
        for row, dataset in enumerate(self.datasets):
            dataset.label = self.grid.GetCellValue(row, 0).strip()

    def fill_grid(self, select=None):
        if self.grid.GetNumberRows() > 0:
            self.grid.DeleteRows(0, self.grid.GetNumberRows())
        self.grid.AppendRows(len(self.datasets))
        for row, d in enumerate(self.datasets):
            residues = len({e["residue"] for e in d.entries if not e["minor"]})
            minor = sum(e["minor"] for e in d.entries)
            holds = "{} ({} residues{})".format(
                ", ".join(d.available()), residues,
                ", {} minor".format(minor) if minor else "")
            for column, value in enumerate([d.label, holds, d.source]):
                self.grid.SetCellValue(row, column, value)
                if column > 0:
                    self.grid.SetReadOnly(row, column, True)
        if select is not None and 0 <= select < len(self.datasets):
            self.grid.SelectRow(select)
            self.grid.SetGridCursor(select, 0)

    def find_selected_row(self):
        rows = self.grid.GetSelectedRows()
        if rows:
            return rows[0]
        row = self.grid.GetGridCursorRow()
        return row if 0 <= row < len(self.datasets) else None

    # ----------------------------------------------------------- events ----

    def on_add(self, event):
        self.read_names()
        multiple = getattr(wx, "DD_MULTIPLE", 0)
        default = os.path.join(os.getcwd(), "fits")
        dlg = wx.DirDialog(self, "Select fits folder(s) (or the folders holding them)",
                           defaultPath=default if os.path.isdir(default) else os.getcwd(),
                           style=wx.DD_DEFAULT_STYLE | wx.DD_DIR_MUST_EXIST | multiple)
        if dlg.ShowModal() != wx.ID_OK:
            dlg.Destroy()
            return
        folders = dlg.GetPaths() if multiple and hasattr(dlg, "GetPaths") else [dlg.GetPath()]
        dlg.Destroy()

        problems = []
        sources = {d.source for d in self.datasets}
        for folder in folders:
            label = make_unique_label(default_label(folder),
                                      [d.label for d in self.datasets])
            try:
                dataset = ResidueDataset.from_folder(folder, label)
            except (OSError, ValueError) as error:
                problems.append("{}: {}".format(folder, error))
                continue
            if dataset.source in sources:
                problems.append("{}: already added".format(folder))
                continue
            if not dataset.available():
                problems.append("{}: holds no relaxation rates or hetNOEs (CPMG fits "
                                "cannot be plotted here)".format(folder))
                continue
            if len(dataset.entries) == 0:
                problems.append("{}: none of the peak names start with a residue number "
                                "and type (e.g. 2QH-N or Q2H-N)".format(folder))
                continue
            self.datasets.append(dataset)
            sources.add(dataset.source)

        self.fill_grid(select=len(self.datasets) - 1)
        if problems:
            message(self, "Some folders were not added:\n\n" + "\n".join(problems))

    def on_remove(self, event):
        self.read_names()
        row = self.find_selected_row()
        if row is None:
            return
        del self.datasets[row]
        self.fill_grid(select=min(row, len(self.datasets) - 1))

    def on_move(self, step):
        self.read_names()
        row = self.find_selected_row()
        if row is None or not 0 <= row + step < len(self.datasets):
            return
        d = self.datasets
        d[row], d[row + step] = d[row + step], d[row]
        self.fill_grid(select=row + step)

    def on_ok(self, event):
        self.read_names()
        if len(self.datasets) == 0:
            message(self, "Please add at least one fit folder (two or more to see the "
                    "ratio plot).")
            return
        labels = [d.label for d in self.datasets]
        if any(label == "" for label in labels):
            message(self, "Every data set needs a name.")
            return
        if len(set(labels)) != len(labels):
            message(self, "Every data set needs a different name.")
            return
        self.EndModal(wx.ID_OK)



class ChemExFileEditor(wx.Dialog):
    """Look at, and change, the ChemEx input files before they are run."""

    def __init__(self, parent, paths):
        wx.Dialog.__init__(self, parent, title="ChemEx input files", size=(900, 650),
                           style=wx.DEFAULT_DIALOG_STYLE | wx.RESIZE_BORDER)
        self.paths = paths
        self.texts = []
        sizer = wx.BoxSizer(wx.VERTICAL)
        notebook = wx.Notebook(self)
        font = wx.Font(10, wx.FONTFAMILY_TELETYPE, wx.FONTSTYLE_NORMAL, wx.FONTWEIGHT_NORMAL)
        for path in paths:
            with open(path) as file:
                content = file.read()
            text = wx.TextCtrl(notebook, value=content,
                               style=wx.TE_MULTILINE | wx.HSCROLL | wx.TE_RICH2)
            text.SetFont(font)
            notebook.AddPage(text, os.path.relpath(path, os.path.dirname(os.path.dirname(path))))
            self.texts.append(text)
        sizer.Add(notebook, 1, wx.EXPAND | wx.ALL, 5)
        buttons = wx.StdDialogButtonSizer()
        save = wx.Button(self, wx.ID_OK, "Save")
        save.Bind(wx.EVT_BUTTON, self.on_save)
        buttons.AddButton(save)
        buttons.AddButton(wx.Button(self, wx.ID_CANCEL, "Cancel"))
        buttons.Realize()
        sizer.Add(buttons, 0, wx.EXPAND | wx.ALL, 5)
        self.SetSizer(sizer)
        self.CentreOnParent()

    def on_save(self, event):
        try:
            for path, text in zip(self.paths, self.texts):
                with open(path, "w") as file:
                    file.write(text.GetValue())
        except OSError as error:
            message(self, "The files could not be saved ({}).".format(error))
            return
        self.EndModal(wx.ID_OK)


class ChemExWindow(wx.Frame):
    """
    Write ChemEx input files for CPMG data (one experiment per field), run
    ChemEx and show what it fitted.
    """

    COLUMNS = [("Name", 130), ("ChemEx experiment", 150), ("1H field (MHz)", 110),
               ("Carrier (ppm)", 100), ("pw90 (\u00b5s)", 80), ("T relax (s)", 90),
               ("Extra [experiment] settings", 220), ("Spins", 60), ("Planes", 60),
               ("Source", 360)]
    EDITABLE = 7

    def __init__(self, parent, datasets):
        displays = (wx.Display(i) for i in range(wx.Display.GetCount()))
        sizes = [display.GetGeometry().GetSize() for display in displays]
        self.display_index = max(wx.Display.GetFromWindow(parent), 0)
        self.display_index_current = self.display_index
        self.width = int(1.0 * sizes[self.display_index][0])
        self.height = int(0.875 * sizes[self.display_index][1])
        wx.Frame.__init__(self, parent=parent, title="ChemEx - CPMG relaxation dispersion",
                          size=(self.width, self.height))

        self.datasets = list(datasets)
        self.process = None
        self.files = None
        self.files_edited = False
        self.results = None

        self.panel_chemex = wx.Panel(self, -1)
        self.main_chemex_sizer = wx.BoxSizer(wx.VERTICAL)
        self.panel_chemex.SetSizer(self.main_chemex_sizer)

        self.chemex_sizer = self.make_controls()
        self.main_chemex_sizer.Add(self.chemex_sizer, 0, wx.EXPAND | wx.ALL, 4)

        lower = wx.BoxSizer(wx.HORIZONTAL)
        left = wx.BoxSizer(wx.VERTICAL)
        self.log = wx.TextCtrl(self.panel_chemex,
                               style=wx.TE_MULTILINE | wx.TE_READONLY | wx.HSCROLL)
        self.log.SetFont(wx.Font(9, wx.FONTFAMILY_TELETYPE, wx.FONTSTYLE_NORMAL,
                                 wx.FONTWEIGHT_NORMAL))
        left.Add(wx.StaticText(self.panel_chemex, -1, "ChemEx output:"), 0, wx.ALL, 2)
        left.Add(self.log, 1, wx.EXPAND)
        self.result_grid = gridlib.Grid(self.panel_chemex)
        self.result_grid.CreateGrid(0, 1)
        self.result_grid.SetRowLabelSize(80)
        left.Add(wx.StaticText(self.panel_chemex, -1, "Fitted parameters:"), 0, wx.ALL, 2)
        left.Add(self.result_grid, 1, wx.EXPAND)

        right = wx.BoxSizer(wx.VERTICAL)
        self.fig_chemex = Figure(layout="constrained")
        self.canvas_chemex = FigCanvas(self.panel_chemex, -1, self.fig_chemex)
        self.toolbar_chemex = NavigationToolbar(self.canvas_chemex)
        row = wx.BoxSizer(wx.HORIZONTAL)
        self.parameter_choice = wx.Choice(self.panel_chemex, choices=[])
        self.parameter_choice.Bind(wx.EVT_CHOICE, lambda e: self.draw_results())
        self.global_text = wx.StaticText(self.panel_chemex, -1, "")
        row.Add(wx.StaticText(self.panel_chemex, -1, "Plot:"), 0,
                wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)
        row.Add(self.parameter_choice, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)
        row.Add(self.global_text, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)
        right.Add(row, 0)
        right.Add(self.canvas_chemex, 1, wx.EXPAND)
        right.Add(self.toolbar_chemex, 0, wx.EXPAND)

        lower.Add(left, 1, wx.EXPAND | wx.ALL, 3)
        lower.Add(right, 1, wx.EXPAND | wx.ALL, 3)
        self.main_chemex_sizer.Add(lower, 1, wx.EXPAND)

        self.fill_grid()
        self.update_status()
        self.draw_results()

        self.Show()
        self.Centre()
        # Resize to ensure that the canvas gets the correct DPI of the current display
        w, h = self.GetSize()
        self.SetSize(w + 1, h)
        self.SetSize(w, h)
        # Bind method to check/resize the window when the frame is moved
        self.Bind(wx.EVT_MOVE, self.OnMoveFrame)

        # Bind method to resize the window when the frame is resized
        self.Bind(wx.EVT_SIZE, self.OnSizeFrame)

        self.Bind(wx.EVT_CLOSE, self.OnClose)

    # ---------------------------------------------------- frame handling ----

    def OnMoveFrame(self, event):
        # Get the new default display if the frame is moved
        displays = (wx.Display(i) for i in range(wx.Display.GetCount()))
        sizes = [display.GetGeometry().GetSize() for display in displays]
        display_index = wx.Display.GetFromWindow(self)
        if display_index != wx.NOT_FOUND and display_index != self.display_index_current:
            self.display_index_current = display_index
            self.width = int(1.0 * sizes[display_index][0])
            self.height = int(0.875 * sizes[display_index][1])
            self.SetSize((self.width, self.height))
            self.canvas_chemex.SetSize(
                (
                    int(self.width * 0.5 * 0.0104),
                    int((self.height - self.chemex_sizer.GetMinSize()[1] - 100) * 0.0104),
                )
            )
            self.fig_chemex.set_size_inches(
                self.width * 0.5 * 0.0104,
                (self.height - self.chemex_sizer.GetMinSize()[1] - 100) * 0.0104,
            )
        # Resize to ensure that the canvas gets the correct DPI of the current display
        w, h = self.GetSize()
        self.SetSize(w + 1, h)
        self.SetSize(w, h)
        self.UpdateChemExFrame()

        event.Skip()

    def OnSizeFrame(self, event):
        # Get the new frame size
        self.width, self.height = self.GetSize()
        self.SetSize((self.width, self.height))
        self.canvas_chemex.SetSize(
            (
                int(self.width * 0.5 * 0.0104),
                int((self.height - self.chemex_sizer.GetMinSize()[1] - 100) * 0.0104),
            )
        )
        self.fig_chemex.set_size_inches(
            self.width * 0.5 * 0.0104,
            (self.height - self.chemex_sizer.GetMinSize()[1] - 100) * 0.0104,
        )
        self.UpdateChemExFrame()
        event.Skip()

    def UpdateChemExFrame(self):
        self.canvas_chemex.draw()
        self.canvas_chemex.Refresh()
        self.canvas_chemex.Update()
        self.panel_chemex.Refresh()
        self.panel_chemex.Update()

    # ------------------------------------------------------------ controls --

    def make_controls(self):
        p = self.panel_chemex
        sizer = wx.BoxSizer(wx.VERTICAL)

        # Installation
        row = wx.BoxSizer(wx.HORIZONTAL)
        self.status_text = wx.StaticText(p, -1, "")
        self.install_button = wx.Button(p, label="Install ChemEx (pip)")
        self.install_button.Bind(wx.EVT_BUTTON, self.OnInstall)
        refresh = wx.Button(p, label="Check again")
        refresh.Bind(wx.EVT_BUTTON, lambda e: self.update_status())
        for item in [self.status_text, self.install_button, refresh]:
            row.Add(item, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)
        sizer.Add(row, 0)

        # Experiments (one per field)
        box = wx.StaticBox(p, -1, "Experiments - one per field. Peaks are matched between "
                           "fields by their ChemEx name (double-click a cell to edit it)")
        experiments = wx.StaticBoxSizer(box, wx.VERTICAL)
        self.grid = gridlib.Grid(box)
        self.grid.CreateGrid(0, len(self.COLUMNS))
        for column, (name, width) in enumerate(self.COLUMNS):
            self.grid.SetColLabelValue(column, name)
            self.grid.SetColSize(column, width)
        self.grid.SetRowLabelSize(30)
        self.grid.SetMinSize((-1, 150))
        self.grid.Bind(gridlib.EVT_GRID_CELL_CHANGED, lambda e: (self.invalidate(), e.Skip()))
        experiments.Add(self.grid, 1, wx.EXPAND | wx.ALL, 3)
        row = wx.BoxSizer(wx.HORIZONTAL)
        add = wx.Button(box, label="Add CPMG fit folder(s)...")
        add.Bind(wx.EVT_BUTTON, self.OnAddFolders)
        remove = wx.Button(box, label="Remove selected")
        remove.Bind(wx.EVT_BUTTON, self.OnRemove)
        row.Add(add, 0, wx.ALL, 3)
        row.Add(remove, 0, wx.ALL, 3)
        row.Add(wx.StaticText(box, -1, "Fits of other fields add to the global fit. The "
                              "field, carrier and pw90 must be right for every experiment."),
                0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)
        experiments.Add(row, 0)
        sizer.Add(experiments, 0, wx.EXPAND | wx.ALL, 3)

        # Fitting options
        box = wx.StaticBox(p, -1, "Fit")
        options = wx.StaticBoxSizer(box, wx.VERTICAL)
        row1, row2 = wx.BoxSizer(wx.HORIZONTAL), wx.BoxSizer(wx.HORIZONTAL)
        self.template_box = wx.TextCtrl(box, value=CHEMEX_EXPERIMENTS[0][2], size=(150, -1))
        self.template_box.SetToolTip(
            "How peak names become ChemEx spin names. {type} and {residue} are taken from "
            "the peak name (2QH-N or Q2H-N), e.g. {type}{residue}N-HN gives Q2N-HN.")
        self.model_choice = wx.ComboBox(box, value=CHEMEX_MODELS[0], choices=CHEMEX_MODELS,
                                        size=(80, -1))
        self.error_choice = wx.Choice(box, choices=["Intensity errors from this fit",
                                                    "ChemEx: from duplicates"])
        self.error_choice.SetSelection(0)
        self.kex_box = wx.TextCtrl(box, value="500", size=(60, -1))
        self.pb_box = wx.TextCtrl(box, value="0.05", size=(60, -1))
        self.dw_box = wx.TextCtrl(box, value="1.0", size=(60, -1))
        for item in [wx.StaticText(box, -1, "Spin names:"), self.template_box,
                     wx.StaticText(box, -1, "Model:"), self.model_choice,
                     wx.StaticText(box, -1, "Errors:"), self.error_choice,
                     wx.StaticText(box, -1, "Initial kex (1/s):"), self.kex_box,
                     wx.StaticText(box, -1, "pB:"), self.pb_box,
                     wx.StaticText(box, -1, "\u0394\u03d6 (ppm):"), self.dw_box]:
            row1.Add(item, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)

        self.temperature_box = wx.TextCtrl(box, value="", size=(50, -1))
        self.temperature_box.SetToolTip("Sample temperature in \u00b0C, only needed by some "
                                        "models (leave blank otherwise).")
        self.deuterated_box = wx.CheckBox(box, -1, "Deuterated (label = 2H)")
        self.method_box = wx.CheckBox(box, -1, "Use method file")
        self.method_text = CHEMEX_METHOD_DEFAULT
        method = wx.Button(box, label="Edit method...")
        method.Bind(wx.EVT_BUTTON, self.OnEditMethod)
        self.folder_box = wx.TextCtrl(box, value=os.path.join(os.getcwd(), "chemex"),
                                      size=(300, -1))
        browse = wx.Button(box, label="Browse...")
        browse.Bind(wx.EVT_BUTTON, self.OnBrowse)
        for control in [self.template_box, self.kex_box, self.pb_box, self.dw_box,
                        self.temperature_box, self.folder_box]:
            control.Bind(wx.EVT_TEXT, lambda e: self.invalidate())
        for item in [wx.StaticText(box, -1, "Temperature (\u00b0C):"), self.temperature_box,
                     self.deuterated_box, self.method_box, method,
                     wx.StaticText(box, -1, "Folder:"), self.folder_box, browse]:
            row2.Add(item, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 3)
        options.Add(row1, 0)
        options.Add(row2, 0)
        sizer.Add(options, 0, wx.EXPAND | wx.ALL, 3)

        # Running
        row = wx.BoxSizer(wx.HORIZONTAL)
        buttons = [("Write files", self.OnWrite), ("Edit files...", self.OnEditFiles),
                   ("Run ChemEx", self.OnRun), ("Stop", self.OnStop),
                   ("Open output folder", self.OnOpenOutput),
                   ("Open plots folder", self.OnOpenPlots)]
        self.run_buttons = {}
        for label, handler in buttons:
            button = wx.Button(p, label=label)
            button.Bind(wx.EVT_BUTTON, handler)
            row.Add(button, 0, wx.ALL, 3)
            self.run_buttons[label] = button
        self.run_buttons["Stop"].Enable(False)
        sizer.Add(row, 0, wx.ALIGN_CENTER_HORIZONTAL)
        return sizer

    def update_status(self):
        importlib.invalidate_caches()
        version = chemex_version()
        command = chemex_command()
        if command is not None:
            self.status_text.SetLabel("ChemEx {} found.".format(version or ""))
            self.status_text.SetForegroundColour(wx.Colour(0, 120, 0))
        else:
            self.status_text.SetLabel(
                "ChemEx is not installed for this Python ({}). Install it with "
                "'pip install chemex' or the button.".format(sys.executable))
            self.status_text.SetForegroundColour(wx.Colour(180, 0, 0))
        self.install_button.Enable(command is None and self.process is None)
        self.panel_chemex.Layout()

    # ------------------------------------------------------------ grid ----

    def fill_grid(self):
        if self.grid.GetNumberRows() > 0:
            self.grid.DeleteRows(0, self.grid.GetNumberRows())
        self.grid.AppendRows(len(self.datasets))
        template = self.template_box.GetValue()
        experiment_names = [name for name, text, t in CHEMEX_EXPERIMENTS]
        for row, d in enumerate(self.datasets):
            spins = sum(chemex_spin_name(n, template) is not None for n in d.names)
            values = [d.label, d.experiment, format_number(d.h_larmor, 8),
                      format_number(d.carrier, 7),
                      format_number(d.pw90 * 1e6 if d.pw90 else None, 5),
                      format_number(d.t_relax, 6), d.extra, str(spins), str(len(d.nu)),
                      d.source]
            for column, value in enumerate(values):
                self.grid.SetCellValue(row, column, "" if value == "nan" else value)
                self.grid.SetReadOnly(row, column, column >= self.EDITABLE)
            self.grid.SetCellEditor(row, 1, gridlib.GridCellChoiceEditor(
                experiment_names, allowOthers=True))

    def read_grid(self):
        """Take the edited cells back into the data sets."""
        if self.grid.IsCellEditControlEnabled():
            self.grid.SaveEditControlValue()
            self.grid.HideCellEditControl()
        for row, d in enumerate(self.datasets):
            cell = lambda c: self.grid.GetCellValue(row, c).strip()
            d.label = cell(0)
            d.experiment = cell(1)
            d.h_larmor = to_float(cell(2)) if cell(2) else None
            d.carrier = to_float(cell(3)) if cell(3) else None
            d.pw90 = to_float(cell(4)) * 1e-6 if cell(4) else None
            d.t_relax = to_float(cell(5)) if cell(5) else None
            d.extra = cell(6)

    def invalidate(self):
        """The settings have changed, so the files are written again before a run."""
        if not self.files_edited:
            self.files = None

    def OnAddFolders(self, event):
        self.read_grid()
        multiple = getattr(wx, "DD_MULTIPLE", 0)
        default = os.path.join(os.getcwd(), "fits")
        dlg = wx.DirDialog(self, "Select CPMG fits folder(s), one per field",
                           defaultPath=default if os.path.isdir(default) else os.getcwd(),
                           style=wx.DD_DEFAULT_STYLE | wx.DD_DIR_MUST_EXIST | multiple)
        if dlg.ShowModal() != wx.ID_OK:
            dlg.Destroy()
            return
        folders = dlg.GetPaths() if multiple and hasattr(dlg, "GetPaths") else [dlg.GetPath()]
        dlg.Destroy()

        problems = []
        for folder in folders:
            labels = [d.label for d in self.datasets]
            try:
                d = CPMGDataset.from_folder(folder, "")
            except (OSError, ValueError) as error:
                problems.append("{}: {}".format(folder, error))
                continue
            base = ("{:.0f}MHz".format(d.h_larmor) if d.h_larmor else default_label(folder))
            d.label = make_unique_label(base, labels)
            if self.datasets:
                d.experiment = self.datasets[0].experiment
                d.pw90 = self.datasets[0].pw90
            self.datasets.append(d)
        self.fill_grid()
        self.invalidate()
        if problems:
            message(self, "Some folders were not added:\n\n" + "\n".join(problems))

    def OnRemove(self, event):
        self.read_grid()
        rows = self.grid.GetSelectedRows() or [self.grid.GetGridCursorRow()]
        rows = [r for r in rows if 0 <= r < len(self.datasets)]
        for r in sorted(rows, reverse=True):
            del self.datasets[r]
        self.fill_grid()
        self.invalidate()

    def OnBrowse(self, event):
        dlg = wx.DirDialog(self, "Folder for the ChemEx files", defaultPath=os.getcwd())
        if dlg.ShowModal() == wx.ID_OK:
            self.folder_box.SetValue(os.path.join(dlg.GetPath(), "chemex")
                                     if not dlg.GetPath().endswith("chemex") else dlg.GetPath())
        dlg.Destroy()

    def OnEditMethod(self, event):
        dlg = wx.TextEntryDialog(self, "ChemEx method file (used when 'Use method file' is "
                                 "ticked):", "Method", self.method_text,
                                 style=wx.TE_MULTILINE | wx.OK | wx.CANCEL)
        dlg.SetSize((600, 400))
        if dlg.ShowModal() == wx.ID_OK:
            self.method_text = dlg.GetValue()
            self.invalidate()
        dlg.Destroy()

    # --------------------------------------------------------- writing ----

    def write_files(self):
        """Write the ChemEx input files, returning what they are (None on a problem)."""
        self.read_grid()
        if len(self.datasets) == 0:
            message(self, "Please add at least one CPMG data set.")
            return None
        labels = [d.label for d in self.datasets]
        if any(label == "" for label in labels) or len(set(labels)) != len(labels):
            message(self, "Every experiment needs a different name.")
            return None

        problems = []
        for d in self.datasets:
            if not d.experiment:
                problems.append("{}: no ChemEx experiment".format(d.label))
            for value, what in [(d.h_larmor, "1H field"), (d.carrier, "carrier"),
                                (d.pw90, "pw90"), (d.t_relax, "T relax")]:
                if value is None or not np.isfinite(value) or (what != "carrier" and value <= 0):
                    problems.append("{}: the {} is missing".format(d.label, what))
        try:
            kex, pb, dw = (float(self.kex_box.GetValue()), float(self.pb_box.GetValue()),
                           float(self.dw_box.GetValue()))
        except ValueError:
            problems.append("the initial kex, pB and \u0394\u03d6 must be numbers")
        if problems:
            message(self, "Please fix the following first:\n\n" + "\n".join(problems))
            return None

        template = self.template_box.GetValue().strip()
        try:
            template.format(residue=1, type="A", suffix="")
        except (KeyError, IndexError, ValueError):
            message(self, "The spin name template can only use {type}, {residue} and "
                    "{suffix}.")
            return None

        base = self.folder_box.GetValue().strip()
        folders = {k: os.path.join(base, k) for k in ["Experiments", "Data", "Parameters",
                                                      "Methods"]}
        error_mode = "file" if self.error_choice.GetSelection() == 0 else "duplicates"
        conditions = []
        if self.temperature_box.GetValue().strip():
            try:
                conditions.append("temperature = " + toml_value(
                    float(self.temperature_box.GetValue())))
            except ValueError:
                message(self, "The temperature must be a number.")
                return None
        if self.deuterated_box.GetValue():
            conditions.append('label = ["2H"]')

        try:
            for folder in folders.values():
                os.makedirs(folder, exist_ok=True)
            experiment_files, spins_per_set = [], []
            log = []
            for d in self.datasets:
                ncyc = d.find_ncyc()
                if error_mode == "duplicates" and len(find_duplicate_groups(ncyc)) == 0:
                    log.append("Warning: {} has no repeated CPMG frequencies, which ChemEx "
                               "needs for 'duplicates' errors.".format(d.label))
                data_folder = os.path.join(folders["Data"], safe_file_name(d.label))
                os.makedirs(data_folder, exist_ok=True)
                profiles, skipped, seen = [], [], set()
                for p, name in enumerate(d.names):
                    spin = chemex_spin_name(name, template)
                    if spin is None:
                        skipped.append(name)
                        continue
                    if spin in seen:
                        skipped.append(name + " (repeated)")
                        continue
                    file_name = safe_file_name(spin) + ".out"
                    if write_chemex_profile(os.path.join(data_folder, file_name), ncyc,
                                            d.intensities[p], d.errors[p]) < 3:
                        skipped.append(name + " (too few points)")
                        continue
                    seen.add(spin)
                    profiles.append((spin, file_name))
                path = os.path.join(folders["Experiments"], safe_file_name(d.label) + ".toml")
                write_chemex_experiment(path, d, os.path.abspath(data_folder), profiles,
                                        error_mode, conditions)
                experiment_files.append(path)
                spins_per_set.append(seen)
                log.append("{}: {} spins written ({:g} MHz, T relax {:g} s, ncyc {}).".format(
                    d.label, len(profiles), d.h_larmor, d.t_relax,
                    ", ".join(str(n) for n in ncyc)))
                if skipped:
                    log.append("  left out (unassigned, minor states, ...): " +
                               ", ".join(skipped))

            spins = sorted(set().union(*spins_per_set))
            common = set.intersection(*spins_per_set) if spins_per_set else set()
            if len(self.datasets) > 1:
                log.append("{} spins in total, {} present at every field.".format(
                    len(spins), len(common)))
            parameters = os.path.join(folders["Parameters"], "parameters.toml")
            write_chemex_parameters(parameters, spins, kex, pb, dw)
            method = None
            if self.method_box.GetValue():
                method = os.path.join(folders["Methods"], "method.toml")
                with open(method, "w") as file:
                    file.write(self.method_text)
        except ValueError as error:
            message(self, str(error))
            return None
        except OSError as error:
            message(self, "The ChemEx files could not be written ({}).".format(error))
            return None

        if not spins:
            message(self, "None of the peaks could be given a ChemEx name. Peak names "
                    "need a residue number and type, e.g. 2QH-N or Q2H-N.")
            return None

        self.append_log("\n".join(["Wrote the ChemEx files in " + base] + log) + "\n")
        self.files = {"base": base, "experiments": experiment_files,
                      "parameters": parameters, "method": method,
                      "output": os.path.join(base, "Output")}
        self.files_edited = False
        return self.files

    def OnWrite(self, event):
        self.write_files()

    def OnEditFiles(self, event):
        if self.files is None and self.write_files() is None:
            return
        paths = self.files["experiments"] + [self.files["parameters"]]
        if self.files["method"]:
            paths.append(self.files["method"])
        dlg = ChemExFileEditor(self, paths)
        if dlg.ShowModal() == wx.ID_OK:
            self.files_edited = True
            self.append_log("The edited ChemEx files have been saved; they are used as "
                            "they are for the next run.\n")
        dlg.Destroy()

    # --------------------------------------------------------- running ----

    def append_log(self, text):
        try:
            self.log.AppendText(text)
        except RuntimeError:
            pass

    def run_process(self, command, cwd, on_finish):
        environment = dict(os.environ, PYTHONUNBUFFERED="1", NO_COLOR="1", TERM="dumb")
        flags = getattr(subprocess, "CREATE_NO_WINDOW", 0) if os.name == "nt" else 0
        try:
            self.process = subprocess.Popen(
                command, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                text=True, bufsize=1, env=environment, creationflags=flags)
        except OSError as error:
            message(self, "The command could not be started ({}).".format(error))
            self.process = None
            return
        self.set_running(True)

        def reader(process):
            for line in process.stdout:
                wx.CallAfter(self.append_log, line)
            code = process.wait()
            wx.CallAfter(self.finish_process, code, on_finish)

        threading.Thread(target=reader, args=(self.process,), daemon=True).start()

    def finish_process(self, code, on_finish):
        self.process = None
        self.set_running(False)
        on_finish(code)

    def set_running(self, running):
        for label, button in self.run_buttons.items():
            button.Enable(running if label == "Stop" else not running)
        self.install_button.Enable(not running and chemex_command() is None)

    def OnInstall(self, event):
        if message(self, "Install ChemEx with pip into the Python environment of "
                   "SpinExplorer?\n\n{} -m pip install chemex".format(sys.executable),
                   style=wx.YES_NO) != wx.ID_YES:
            return
        self.append_log("Installing ChemEx...\n")
        self.run_process([sys.executable, "-m", "pip", "install", "chemex"], os.getcwd(),
                         lambda code: (self.append_log("pip finished with code {}\n".format(code)),
                                       self.update_status()))

    def OnRun(self, event):
        command = chemex_command()
        if command is None:
            message(self, "ChemEx is not installed. Install it with 'pip install chemex' "
                    "(or the Install button) and try again.")
            return
        if self.files is None or not self.files_edited:
            if self.write_files() is None:
                return
        files = self.files
        model = self.model_choice.GetValue().strip() or "2st"

        if os.path.isdir(files["output"]):
            if message(self, "{} already holds ChemEx results. Replace them?".format(
                    files["output"]), style=wx.YES_NO) != wx.ID_YES:
                return
            shutil.rmtree(files["output"], ignore_errors=True)

        arguments = ["fit", "-e"] + files["experiments"] + ["-p", files["parameters"]]
        if files["method"]:
            arguments += ["-m", files["method"]]
        arguments += ["-d", model, "-o", files["output"]]
        self.append_log("\n$ chemex " + " ".join(arguments) + "\n")
        self.run_process(command + arguments, files["base"], self.on_run_finished)

    def on_run_finished(self, code):
        if code != 0:
            self.append_log("\nChemEx stopped with code {}. See the messages above.\n".format(code))
            return
        self.append_log("\nChemEx finished.\n")
        self.results = read_chemex_results(self.files["output"])
        if self.results is None:
            message(self, "ChemEx finished, but no fitted parameter file was found in {}."
                    .format(self.files["output"]))
            return
        self.append_log("Fitted parameters read from {}\n".format(self.results[0]))
        self.show_results()

    def OnStop(self, event):
        if self.process is not None:
            self.process.terminate()
            self.append_log("\nStopping...\n")

    def OnOpenOutput(self, event):
        folder = self.files["base"] if self.files else self.folder_box.GetValue()
        if os.path.isdir(folder):
            open_in_file_browser(folder)

    def OnOpenPlots(self, event):
        output = (self.files or {}).get("output") or os.path.join(
            self.folder_box.GetValue(), "Output")
        plots = sorted(p for p in glob.glob(os.path.join(output, "**", "Plot*"), recursive=True)
                       if os.path.isdir(p))
        if not plots:
            message(self, "No ChemEx plots were found in {}.".format(output))
            return
        open_in_file_browser(plots[-1])

    # --------------------------------------------------------- results ----

    def show_results(self):
        path, text, sections = self.results
        global_values = sections.get("GLOBAL", {})
        self.global_text.SetLabel("   ".join(
            "{} = {}".format(name, format_with_error(*values))
            for name, values in global_values.items()))

        parameters = [s for s in sections if s != "GLOBAL"]
        spins = sorted({spin for s in parameters for spin in sections[s]},
                       key=lambda spin: (parse_peak_name(spin) or (10 ** 9, "", ""))[0])
        grid = self.result_grid
        if grid.GetNumberRows():
            grid.DeleteRows(0, grid.GetNumberRows())
        if grid.GetNumberCols():
            grid.DeleteCols(0, grid.GetNumberCols())
        grid.AppendCols(max(len(parameters), 1))
        grid.AppendRows(len(spins))
        for c, parameter in enumerate(parameters):
            grid.SetColLabelValue(c, parameter)
        for r, spin in enumerate(spins):
            grid.SetRowLabelValue(r, spin)
            for c, parameter in enumerate(parameters):
                values = sections[parameter].get(spin)
                grid.SetCellValue(r, c, format_with_error(*values) if values else "")
                grid.SetReadOnly(r, c, True)
        grid.AutoSizeColumns()

        self.parameter_choice.SetItems(parameters)
        if parameters:
            self.parameter_choice.SetSelection(
                parameters.index("DW_AB") if "DW_AB" in parameters else 0)
        self.panel_chemex.Layout()
        self.draw_results()

    def draw_results(self):
        self.fig_chemex.clear()
        ax = self.fig_chemex.add_subplot(111)
        parameter = self.parameter_choice.GetStringSelection()
        if self.results is None or not parameter:
            ax.text(0.5, 0.5, "The fitted parameters are plotted here\nonce ChemEx has run",
                    ha="center", va="center", transform=ax.transAxes)
            ax.set_axis_off()
        else:
            values = self.results[2].get(parameter, {})
            points = []
            for spin, (value, error) in values.items():
                parsed = parse_peak_name(spin)
                if parsed is not None:
                    points.append((parsed[0], value, error, spin))
            points.sort()
            if points:
                x, y, e = (np.array([p[i] for p in points]) for i in range(3))
                ax.errorbar(x, y, yerr=np.where(np.isfinite(e), e, 0), fmt="o", ms=4,
                            capsize=2, color="tab:blue")
                ax.axhline(0, color="grey", lw=0.5)
            ax.set_xlabel("Residue number")
            ax.set_ylabel(parameter)
            ax.set_title("ChemEx: {} ({} spins)".format(parameter, len(points)))
            ax.grid(alpha=0.3)
        self.canvas_chemex.draw_idle()

    def OnClose(self, event):
        if self.process is not None:
            if message(self, "ChemEx is still running. Stop it and close?",
                       style=wx.YES_NO) != wx.ID_YES:
                if event.CanVeto():
                    event.Veto()
                    return
            self.process.terminate()
        event.Skip()


