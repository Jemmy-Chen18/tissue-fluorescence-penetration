"""Analyze paired 2D tissue fluorescence using an explicit JSON manifest."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from skimage.morphology import remove_small_holes, remove_small_objects


def write_csv(path, rows, columns=None):
    columns = columns or list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, columns)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: "" if v is None or isinstance(v, float) and not np.isfinite(v)
                             else v for k, v in row.items()})


def load_plane(spec, directory):
    path = directory / spec["path"]
    channel = spec.get("channel", "scalar")
    with Image.open(path) as source:
        if getattr(source, "n_frames", 1) != 1:
            raise ValueError(f"{path}: export one explicit image plane")
        if source.mode == "P" and channel in ("red", "green", "blue"):
            source = source.convert("RGB")
        mode = source.mode
        array = np.array(source)
        if mode == "P":
            raise ValueError(f"{path}: palette indices are not scalar intensity values")
    if channel in ("red", "green", "blue") and mode in ("RGB", "RGBA"):
        array = array[..., ("red", "green", "blue").index(channel)]
    elif channel != "scalar" or array.ndim != 2:
        raise ValueError(f"{path}: select scalar, red, green or blue for the actual image mode")
    if not np.isfinite(array).all():
        raise ValueError(f"{path}: nonfinite pixels")
    return array


def rect_view(rect, shape):
    x0, y0, x1, y1 = rect
    h, w = shape
    if not all(isinstance(x, int) for x in rect) or not (0 <= x0 < x1 <= w and 0 <= y0 < y1 <= h):
        raise ValueError(f"invalid native x0,y0,x1,y1 rectangle {rect} for {w}×{h}")
    return np.s_[y0:y1, x0:x1]


def metrics(values, background, ceiling, thresholds):
    net = values.astype(float) - background
    positive = net.clip(min=0)
    top = max(1, int(np.ceil(len(net) * 0.05)))
    total = positive.sum()
    result = {
        "pixel_count": len(net),
        "raw_mean": float(values.mean()),
        "bg_sub_mean": float(net.mean()),
        "bg_sub_median": float(np.median(net)),
        "bg_sub_p95": float(np.percentile(net, 95)),
        "ceiling": ceiling,
        "ceiling_pct": float(100 * np.mean(values >= ceiling)) if ceiling is not None else None,
        "top5pct_share_pct": float(100 * np.partition(positive, -top)[-top:].sum() / total) if total else None,
    }
    result.update({f"area_ge_{threshold:g}_pct": float(100 * np.mean(net >= threshold))
                   for threshold in thresholds})
    return result


def orient(array, inward):
    if inward == "down":
        return array
    if inward == "up":
        return array[::-1, :]
    if inward == "right":
        return array.T
    if inward == "left":
        return array[:, ::-1].T
    raise ValueError("inward must be down, up, right or left")


def transform(x, y, shape, inward, inverse=False):
    h, w = shape
    if inward == "up":
        return x, h - 1 - y
    if inward == "right":
        return y, x
    if inward == "left":
        return (w - 1 - y, x) if inverse else (y, w - 1 - x)
    return x, y


def fit_surface(points, mask, options):
    # The oriented image points inward along +y; fit a single-valued y(x).
    if np.all(np.diff(points[:, 0]) < 0):
        points = points[::-1]
    if len(points) < 2 or np.any(np.diff(points[:, 0]) <= 0):
        raise ValueError("trace must be monotonic across the chosen inward orientation")
    x = np.arange(int(np.ceil(points[0, 0])), int(np.floor(points[-1, 0])) + 1)
    stride = int(options.get("stride_px", 4))
    if stride < 1 or len(x[::stride]) < 3:
        raise ValueError("contact trace is too short for the sampling stride")
    trace = np.interp(x, points[:, 0], points[:, 1])
    band = int(options.get("snap_band_px", 0))
    if band < 0:
        raise ValueError("snap_band_px cannot be negative")
    support = None
    if band:
        offsets = np.arange(-band, band + 1)
        candidates = np.rint(trace).astype(int) + offsets[:, None]
        safe = np.clip(candidates, 1, mask.shape[0] - 1)
        transitions = (safe == candidates) & ~mask[safe - 1, x] & mask[safe, x]
        best = np.argmin(np.where(transitions, np.abs(offsets[:, None]), np.inf), axis=0)
        supported = np.any(transitions, axis=0)
        support = float(supported.mean())
        if support < 0.5 or supported.sum() < 2:
            raise ValueError("fewer than half of traced columns have a DAPI-mask entrance in the search band")
        cols = np.flatnonzero(supported)
        trace = np.interp(x, x[supported], candidates[best[supported], cols])
    smooth = float(options.get("edge_smooth_px", 0))
    if smooth > 0:
        trace = ndi.gaussian_filter1d(trace, smooth)
    return x[::stride], trace[::stride], np.gradient(trace)[::stride], support


def make_profile(signal, mask, valid, contact, scale, depth, background, ceiling):
    shape = signal.shape
    points = np.asarray(contact["xy"], dtype=float)
    if points.ndim != 2 or points.shape[1] != 2 or len(points) < 2:
        raise ValueError("surface.xy must supply at least two [x,y] vertices")
    if not np.isfinite(points).all() or not np.all((points >= 0) & (points <= [shape[1]-1, shape[0]-1])):
        raise ValueError("surface vertices must be finite and lie within the source image")
    inward = contact["inward"]
    fit_mask = orient(mask, inward)
    oriented = np.column_stack(transform(points[:, 0], points[:, 1], shape, inward))
    x, y, slope, fit_support = fit_surface(oriented, fit_mask, depth)
    dx, dy = scale
    if inward in ("left", "right"):
        dx, dy = dy, dx
    physical_slope = slope * dy / dx
    norm = np.hypot(physical_slope, 1)
    distances = np.arange(int(np.floor(depth["max"] / depth["step"] + 1e-9)) + 1) * depth["step"]
    xx = x - distances[:, None] * physical_slope / (norm * dx)
    yy = y + distances[:, None] / (norm * dy)
    sampled = ndi.map_coordinates(orient(signal, inward).astype(float), [yy, xx], order=1,
                                  mode="constant", cval=np.nan)
    footprint = ndi.map_coordinates(orient(valid, inward).astype(float), [yy, xx], order=1,
                                    mode="constant", cval=0)
    covered = ndi.map_coordinates(fit_mask, [yy, xx], order=0, mode="constant", cval=0)
    active = np.ones(len(x), dtype=bool)
    outside_streak = np.zeros(len(x), dtype=int)
    rows = []
    for distance, values, inside, footprint_valid in zip(distances, sampled, covered, footprint >= 1-1e-9):
        usable = inside & footprint_valid & np.isfinite(values)
        if distance > 0:
            outside_streak = np.where(usable, 0, outside_streak + 1)
            active &= outside_streak < depth.get("stop_gap_bins", 4)
        raw = values[usable & active]
        fraction = len(raw) / len(x)
        quantiles = np.percentile(raw-background, [25, 50, 75]) if fraction >= depth["min_support"] else [None]*3
        rows.append({
            "distance": float(distance), "paths": len(x), "usable_paths": len(raw),
            "support_pct": 100 * fraction,
            "within_valid_frame_pct": float(100 * footprint_valid.mean()),
            "edge_snap_support_pct": None if fit_support is None else fit_support * 100,
            "ceiling_pct": float(100*np.mean(raw >= ceiling)) if len(raw) and ceiling is not None else None,
            "p25": quantiles[0], "median": quantiles[1], "p75": quantiles[2],
        })
    edge = transform(x, y, shape, inward, inverse=True)
    paths = transform(xx, yy, shape, inward, inverse=True)
    return rows, edge, paths


def threshold_extent(rows, thresholds):
    """Highest supported bin above threshold; separately mark terminal observations."""
    supported = [row for row in rows if row["median"] is not None]
    if not supported:
        return [{"threshold": t, "extent": None, "status": "no_supported_bins"} for t in thresholds]
    last = supported[-1]
    if last is rows[-1]:
        terminal = "analysis_window"
    else:
        terminal = "insufficient_support"
    if any(row["median"] is None for row in rows[rows.index(supported[0]):rows.index(last)+1]):
        terminal = "interrupted_support_" + terminal
    entries = []
    for threshold in thresholds:
        reaching = [row for row in supported if row["median"] >= threshold]
        if not reaching:
            entries.append({"threshold": threshold, "extent": None, "status": "never_reached"})
            continue
        furthest = reaching[-1]
        status = "lower_bound_" + terminal if furthest is last else "furthest_supported_bin"
        entries.append({"threshold": threshold, "extent": furthest["distance"], "status": status})
    return entries


def prepare_sample(sample, directory, settings, depth, warnings):
    ident = sample["id"]
    tracer = load_plane(sample["tracer"], directory)
    structure = load_plane(sample["structure"], directory)
    if tracer.shape != structure.shape or min(tracer.shape) < 3:
        raise ValueError(f"{ident}: expected registered matching 2D planes")
    valid = np.ones(tracer.shape, dtype=bool)
    for rect in sample.get("exclude", []):
        valid[rect_view(rect, tracer.shape)] = False
    background_roi = rect_view(sample["background_bbox"], tracer.shape)
    if not valid[background_roi].all() or not valid.any():
        raise ValueError(f"{ident}: background intersects excluded area")
    b_t = float(np.median(tracer[background_roi]))
    b_s = float(np.median(structure[background_roi]))
    max_value = sample.get("ceiling", 255 if tracer.dtype == np.uint8 else None)
    if max_value is not None and (not np.isfinite(max_value) or max_value <= b_t or tracer[valid].max() > max_value):
        raise ValueError(f"{ident}: configured ceiling conflicts with pixel values")
    if max_value is None:
        warnings.append(f"{ident}: no verified ceiling for this format; clipping fraction is blank.")
    if sample.get("tissue_mask"):
        foreground = load_plane({"path": sample["tissue_mask"]}, directory)
        if foreground.shape != tracer.shape:
            raise ValueError(f"{ident}: independent tissue mask must match image shape")
        masks = {settings["primary_delta"]: (foreground > 0) & valid}
        method = "independent_mask"
    else:
        smoothed = ndi.gaussian_filter(structure.astype(float), settings.get("sigma_px", 2))
        masks = {}
        for delta in settings["structure_deltas"]:
            mask = valid & (smoothed >= b_s + delta)
            mask = remove_small_objects(mask, min_size=settings.get("min_object_px", 256))
            mask = remove_small_holes(mask, area_threshold=settings.get("max_hole_px", 196))
            masks[delta] = mask & valid
        method = "structure_threshold"
    common = {"sample": ident, "source": sample["tracer"]["path"], "tracer_dtype": str(tracer.dtype),
              "tracer_background_median": b_t, "structure_background_median": b_s,
              "background_p95": float(np.percentile(tracer[background_roi], 95))}
    measures = [common | {"region": "whole_field", "mask_delta": None, "primary": False}
                | metrics(tracer[valid], b_t, max_value, settings["intensity_thresholds"])]
    profiles, endpoint_rows = [], []
    overlay = None
    for delta, mask in masks.items():
        primary = delta == settings["primary_delta"]
        if not mask.any():
            message = f"{ident}: tissue mask is empty at structural delta {delta}."
            if primary:
                raise ValueError(message)
            warnings.append(message)
            continue
        row_id = {"sample": ident, "mask_delta": delta if method != "independent_mask" else None, "primary": primary}
        measures.append(common | row_id | {"region": method}
                        | metrics(tracer[mask], b_t, max_value, settings["intensity_thresholds"]))
        if sample.get("surface") is None:
            continue
        pixel_size = sample.get("pixel_size_um")
        if depth["unit"] == "um" and pixel_size is None:
            if primary:
                warnings.append(f"{ident}: contact trace available, but physical calibration is missing.")
            continue
        scale = (pixel_size, pixel_size) if isinstance(pixel_size, (int, float)) else pixel_size
        if depth["unit"] == "px":
            scale = (1, 1)
        if len(scale) != 2 or not all(np.isfinite(scale)) or min(scale) <= 0:
            raise ValueError(f"{ident}: invalid pixel_size_um")
        try:
            rows, edge, paths = make_profile(tracer, mask, valid, sample["surface"], scale, depth, b_t, max_value)
        except ValueError as error:
            warnings.append(f"{ident}, mask delta {delta}: no profile ({error}).")
            continue
        profiles.extend(row_id | {"unit": depth["unit"]} | row for row in rows)
        endpoint_rows.extend(row_id | {"unit": depth["unit"]} | row
                             for row in threshold_extent(rows, depth["thresholds"]))
        if primary:
            overlay = edge, paths
    return {"tracer": tracer, "structure": structure, "valid": valid, "measures": measures,
            "profiles": profiles, "endpoints": endpoint_rows, "overlay": overlay,
            "mask": masks[settings["primary_delta"]], "background_bbox": sample["background_bbox"],
            "exclude": sample.get("exclude", []), "pixel_size_um": sample.get("pixel_size_um")}


def view_max(data, key, settings):
    value = settings.get("view_" + key + "_max")
    if value is None:
        value = (255 if all(x[key].dtype == np.uint8 for x in data.values())
                 else max(np.percentile(x[key][x["valid"]], 99.7) for x in data.values()))
    if not np.isfinite(value) or value <= 0:
        raise ValueError(f"{key}: set a positive view maximum")
    return value


def plot_scale(ax, shape, pixel_size):
    if pixel_size is None:
        return
    height, width = shape
    x_um = pixel_size if isinstance(pixel_size, (int, float)) else pixel_size[0]
    if not np.isfinite(x_um) or x_um <= 0:
        raise ValueError("invalid horizontal physical pixel size")
    target = width * x_um / 5
    magnitude = 10 ** np.floor(np.log10(target))
    bar = magnitude * max(part for part in (1, 2, 5) if part <= target / magnitude)
    x, y = 0.05 * width, 0.08 * height
    ax.plot([x, x + bar / x_um], [y, y], color="white", lw=2, solid_capstyle="butt")
    ax.text(x, y + 0.02 * height, f"{bar:g} µm", va="top", color="white", fontsize=8,
            bbox={"facecolor": "black", "edgecolor": "none", "alpha": 0.5, "pad": 1.5})


def overlay_figure(pair, data, settings, destination):
    ids = (pair["reference"], pair["comparison"])
    fig, axes = plt.subplots(2, 3, figsize=(10, 6.8), layout="constrained")
    for sample, (a, b, c) in zip(ids, axes):
        measured = data[sample]
        shape = measured["tracer"].shape
        channels = {}
        for color, key, ax in ((2, "structure", a), (1, "tracer", b)):
            field = measured[key]
            vmax = view_max(data, key, settings)
            rgb = np.zeros(shape + (3,), dtype=float)
            rgb[..., color] = np.clip(field.astype(float) / vmax, 0, 1)
            ax.imshow(rgb, interpolation="nearest")
            channels[key] = rgb
        c.imshow(channels["structure"] + channels["tracer"], interpolation="nearest")
        c.contour(measured["mask"], [0.5], colors=["#ffab73"], linewidths=0.4)
        for ax in (a, b, c):
            for x0, y0, x1, y1 in measured["exclude"]:
                ax.add_patch(Rectangle((x0-.5, y0-.5), x1-x0, y1-y0, fc="none", ec="silver", lw=.6, ls=":"))
            ax.set_xticks([])
            ax.set_yticks([])
        x0, y0, x1, y1 = measured["background_bbox"]
        b.add_patch(Rectangle((x0-.5, y0-.5), x1-x0, y1-y0, fc="none", ec="white", lw=1))
        a.set_ylabel(sample, weight="bold")
        if measured["overlay"] is not None:
            (x, y), (xx, yy) = measured["overlay"]
            c.plot(x, y, color="#ffe13d", lw=1.4)
            show = max(2, int(len(xx) / 4))
            for index in np.linspace(0, len(x)-1, min(9, len(x)), dtype=int):
                c.plot(xx[:show, index], yy[:show, index], color="white", lw=.55)
        plot_scale(c, shape, measured["pixel_size_um"])
        c.set_xlim(-.5, shape[1]-.5)
        c.set_ylim(shape[0]-.5, -.5)
    for ax, title in zip(axes[0], ("Structure", "Tracer", "Merge + ROI / surface")):
        ax.set_title(title)
    fig.suptitle(pair["id"])
    fig.savefig(destination, dpi=175)
    plt.close(fig)


def profile_figure(pair, data, depth, destination):
    fig, (signal, support) = plt.subplots(2, 1, sharex=True, figsize=(8.2, 5.7),
                                         height_ratios=(3, 1), layout="constrained")
    for sample, color in zip((pair["reference"], pair["comparison"]), ("#185fac", "#00846b")):
        rows = [row for row in data[sample]["profiles"] if row["primary"]]
        x = [row["distance"] for row in rows]
        signal.plot(x, [row["median"] for row in rows], color=color, label=sample)
        bands = [np.asarray([row[key] for row in rows], dtype=float) for key in ("p25", "p75")]
        signal.fill_between(x, *bands, color=color, alpha=.16)
        support.plot(x, [row["support_pct"] for row in rows], color=color)
    signal.set_title(pair["id"] + " · distance from selected contact surface")
    signal.set_ylabel("Background-subtracted signal")
    signal.legend()
    signal.grid(alpha=.2)
    support.axhline(depth["min_support"]*100, ls=":", color="gray")
    support.set_ylim(0, 105)
    support.set_ylabel("ROI support (%)")
    support.set_xlabel("Distance in section plane (" + ("µm" if depth["unit"] == "um" else "px") + ")")
    fig.savefig(destination, dpi=180)
    plt.close(fig)


def analyze(manifest, out):
    configuration = json.loads(manifest.read_text(encoding="utf-8"))
    directory = manifest.parent
    settings = configuration["settings"]
    depth = configuration["depth"]
    if (depth["unit"] not in ("um", "px") or depth["step"] <= 0 or depth["max"] < depth["step"]
        or not 0 < depth["min_support"] <= 1 or depth.get("stop_gap_bins", 4) < 1
        or not np.isfinite([depth["max"], depth["step"]]).all()
        or settings["primary_delta"] not in settings["structure_deltas"]):
        raise ValueError("inconsistent depth or mask settings")
    for thresholds in (settings["structure_deltas"], settings["intensity_thresholds"], depth["thresholds"]):
        if not thresholds or not all(np.isfinite(thresholds)) or min(thresholds) < 0 or len(set(thresholds)) != len(thresholds):
            raise ValueError("threshold lists must contain distinct finite nonnegative values")
    samples = configuration["samples"]
    pairs = configuration["pairs"]
    if not samples or not pairs or len({s["id"] for s in samples}) != len(samples):
        raise ValueError("provide uniquely named samples and at least one pair")
    if len({p["id"] for p in pairs}) != len(pairs):
        raise ValueError("pair IDs must be unique")
    sample_ids = {s["id"] for s in samples}
    for pair in pairs:
        ids = (pair["reference"], pair["comparison"])
        if ids[0] == ids[1] or not set(ids) <= sample_ids:
            raise ValueError(f'{pair["id"]}: expected two different declared samples')
        if type(pair.get("depth_comparable", False)) is not bool:
            raise ValueError("depth_comparable must be a JSON boolean")
        if pair.get("intensity_comparability", "unknown") not in ("confirmed", "unknown", "inconsistent"):
            raise ValueError("intensity_comparability must be confirmed, unknown or inconsistent")

    warnings = []
    data = {s["id"]: prepare_sample(s, directory, settings, depth, warnings) for s in samples}
    if settings.get("plot_font_path"):
        font = directory / settings["plot_font_path"]
        font_manager.fontManager.addfont(font)
        plt.rcParams["font.family"] = font_manager.FontProperties(fname=font).get_name()
    elif any(not label.isascii() for label in [*data, *(p["id"] for p in pairs)]):
        available = {font.name for font in font_manager.fontManager.ttflist}
        for family in ("PingFang SC", "Noto Sans CJK SC", "Arial Unicode MS", "Microsoft YaHei"):
            if family in available:
                plt.rcParams["font.family"] = family
                break
        else:
            warnings.append("Check plot labels; install a font covering the sample names or set plot_font_path.")
    out.mkdir(parents=True, exist_ok=True)
    measures = [row for dataset in data.values() for row in dataset["measures"]]
    profiles = [row for dataset in data.values() for row in dataset["profiles"]]
    endpoints = [row for dataset in data.values() for row in dataset["endpoints"]]
    rows, figures = [], []
    for number, pair in enumerate(pairs, 1):
        a, b = (data[pair[key]] for key in ("reference", "comparison"))
        p, q = (next(row for row in x["measures"] if row["primary"]) for x in (a,b))
        comparable = pair.get("intensity_comparability", "unknown")
        if comparable == "confirmed" and p["tracer_dtype"] != q["tracer_dtype"]:
            comparable = "unknown"
            warnings.append(f'{pair["id"]}: different tracer dtypes; recheck unit compatibility.')
        if comparable != "confirmed":
            warnings.append(f'{pair["id"]}: matched acquisition/export not confirmed; values are image descriptors.')
        distances = [{row["distance"] for row in x["profiles"] if row["primary"] and row["median"] is not None}
                     for x in (a, b)]
        common_distances = distances[0] & distances[1]
        paired_depth = pair.get("depth_comparable", False) and any(distance > 0 for distance in common_distances)
        rows.append({"pair": pair["id"], "reference": p["sample"], "comparison": q["sample"],
                     "intensity_comparability": comparable, "paired_depth_available": paired_depth,
                     "depth_unit": depth["unit"] if paired_depth else None,
                     "last_jointly_supported_distance": max(common_distances) if paired_depth else None,
                     "reference_bg_sub_mean": p["bg_sub_mean"], "comparison_bg_sub_mean": q["bg_sub_mean"],
                     "difference_image_units": q["bg_sub_mean"]-p["bg_sub_mean"],
                     "ratio_image_units": q["bg_sub_mean"]/p["bg_sub_mean"] if p["bg_sub_mean"]>0 and q["bg_sub_mean"]>=0 else None,
                     "reference_ceiling_pct": p["ceiling_pct"], "comparison_ceiling_pct": q["ceiling_pct"]})
        qc_file = f"pair_{number:02d}_qc.png"
        figure = {"pair": pair["id"], "qc": qc_file}
        overlay_figure(pair, data, settings, out / qc_file)
        if paired_depth:
            name = f"pair_{number:02d}_depth.png"
            profile_figure(pair, data, depth, out / name)
            figure["paired_profile"] = name
        else:
            warnings.append(f'{pair["id"]}: paired depth unavailable; verify matched exposure-side geometry and calibration.')
        figures.append(figure)
    write_csv(out / "intensity.csv", measures)
    write_csv(out / "paired_comparison.csv", rows)
    if profiles:
        write_csv(out / "profiles.csv", profiles)
        write_csv(out / "threshold_extent.csv", endpoints)
    audit = {"manifest": configuration, "figures": figures, "warnings": warnings,
             "depth_outputs": bool(profiles), "sample_shape_yx": {s: list(d["tracer"].shape) for s, d in data.items()}}
    (out / "audit.json").write_text(json.dumps(audit, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    for warning in warnings:
        print("QC:", warning)
    print(f"Wrote {len(rows)} pair comparisons to {out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("output", type=Path, help="Use a fresh output directory for each run.")
    args = parser.parse_args()
    if args.output.exists() and any(args.output.iterdir()):
        parser.error("output directory must be empty, so prior depth results cannot be mixed into the new run")
    analyze(args.manifest.resolve(), args.output)
