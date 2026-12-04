# Manifest and local run

Use isolated local dependencies. Reuse a Python environment that already imports NumPy, SciPy, Pillow, Matplotlib and scikit-image. Otherwise create a venv in the analysis work directory and install scripts/requirements.txt into it. Keep source images, the manifest and results local unless the user asks to share them.

Run from any directory with this form:

    python /path/to/skill/scripts/analyze.py /path/to/manifest.json /path/to/new-results

Image paths resolve relative to the manifest; absolute paths also work. Output must be an empty directory. Use one plane per channel and matched pixel coordinates; the script checks size, not registration. Select one C/Z/T plane or export from Fiji/Bio-Formats before running, and verify scale after conversion. FITC is only an example tracer. The script can use any single tracer and aligned structural image; its per-pair overlay synthesizes a blue/green merge for QC. Retain original channels and supplied merge in the deliverable when useful, with display ranges indicated.

## Example manifest

This illustrates an 8-bit export and a hypothetical pair. Replace all paths, geometry, thresholds and calibration with values supported by the current data. Coordinates use the **native image**, origin at upper left, x to the right and y down. Rectangles use [x0,y0,x1,y1], excluding x1/y1. Fit traces can use decimal pixel coordinates.

    {
      "settings": {
        "primary_delta": 16,
        "structure_deltas": [12, 16, 24],
        "sigma_px": 2,
        "min_object_px": 256,
        "max_hole_px": 196,
        "intensity_thresholds": [16, 32, 64, 128]
      },
      "depth": {
        "unit": "um",
        "step": 5,
        "max": 300,
        "min_support": 0.5,
        "thresholds": [32, 64, 96],
        "stride_px": 4,
        "snap_band_px": 12,
        "edge_smooth_px": 6,
        "stop_gap_bins": 4
      },
      "samples": [
        {
          "id": "Control",
          "tracer": {"path": "control_fitc.bmp", "channel": "green"},
          "structure": {"path": "control_dapi.bmp", "channel": "blue"},
          "background_bbox": [40, 20, 80, 55],
          "exclude": [[1080, 1140, 1190, 1190]],
          "pixel_size_um": 2.7,
          "surface": {"xy": [[150,260], [400,240], [650,250]], "inward": "down"}
        },
        {
          "id": "Treatment",
          "tracer": {"path": "treatment_fitc.bmp", "channel": "green"},
          "structure": {"path": "treatment_dapi.bmp", "channel": "blue"},
          "background_bbox": [30, 15, 77, 58],
          "exclude": [[1080, 1140, 1190, 1190]],
          "pixel_size_um": 2.7,
          "surface": {"xy": [[155,230], [400,230], [660,240]], "inward": "down"}
        }
      ],
      "pairs": [
        {
          "id": "One matched stratum",
          "reference": "Control",
          "comparison": "Treatment",
          "intensity_comparability": "unknown",
          "depth_comparable": true
        }
      ]
    }

## Decisions behind key fields

- Use channel scalar for monochrome, or red/green/blue for RGB exports. An 8-bit image defaults to a ceiling of 255. For other formats set sample.ceiling to the known raw or export ceiling (e.g. an instrument's 12-bit digitization saved in a 16-bit container) or omit it to leave the ceiling fraction blank. A pixel count at this limit cannot establish whether clipping occurred during acquisition or export. Never normalize each input by its own maximum before measuring. For a missing language font, set settings.plot_font_path to a compatible local font file. The plot uses the same window per channel across the batch (0 to 255 for 8-bit or a common upper percentile for other inputs); optional settings.view_tracer_max and settings.view_structure_max affect display only.
- Select a background box independently in a suitable low-signal region free of labels and obvious structure. It is shared between source channels for registration. Check its pixels and the structural mask overlay. The structural threshold is that channel's in-box median plus each chosen delta. Use sample.tissue_mask (single-plane binary image path) when the tissue is better defined independently of structural intensity; it replaces the threshold masks, so the script cannot do mask-threshold sensitivity for that sample. Add a margin around overlays when smoothing can affect adjacent pixels. Choose deltas and area cutoffs in the actual intensity and pixel units; the example values are not transferable to raw 16-bit data or other magnifications.
- Set pixel_size_um to a scalar or [x_size,y_size] for anisotropic data. When a known scale bar is the only calibration source, record its physical length, measured endpoints, resulting scale and the fact that it is approximate. Keep depth.unit="um" for physical measurements; the script skips an uncalibrated sample rather than silently falling back. Explicit "px" emits pixel units and requires equivalent image sampling before pairing.
- Omit surface until the contact side is established. Trace a graph over the cross-section axis: x must be monotonic with down/up, y with left/right. Split strongly folded or crossing boundaries into independently reviewed segments. The local normal points inside the face specified by inward. A zero snap band uses the input trace directly; a nonzero snap band relocates it to nearby outside-to-inside mask crossings and requires at least half of the traced columns to support that fit. Review both the curve and normal arrows; threshold sensitivity can shift the estimated edge. Exclude known folds, disconnected fragments, strong annotations and out-of-frame regions when setting the analysis window.
- Set depth_comparable to true only for matched, anatomically meaningful exposure-side ROIs with a common distance scale. For unmatched images, leave false even if individual candidate profiles exist. Set intensity_comparability to confirmed only when acquisition and export evidence supports image-intensity comparisons, or use unknown/inconsistent. Unknown/inconsistent values are retained as image descriptors; a computed ratio is not evidence of a fold change in tracer concentration.
- Choose common thresholds above credible background, including sensitivity values when useful. Each track stops contributing after stop_gap_bins consecutive missing/invalid bins and cannot re-enter after that point. Report median, interquartile spread, and coverage by distance; very sparse support or interrupted support limits interpretation. For endpoints distinguish never_reached from no_supported_bins. Lower_bound_analysis_window and lower_bound_insufficient_support report the last observable distance when it remains above threshold. The latter may be due to tissue ending, leaving the field, an exclusion, or the mask; use the overlay and within_valid_frame_pct to determine why. Furthest_supported_bin is the most distant qualifying bin, so inspect any discontinuity or isolated peaks rather than interpreting it as a continuous front.

## Capture coordinates in Fiji

Open the native registered structural plane. Trace the exposed tissue segment with the segmented-line tool. Read its vertices using this ImageJ macro, then copy them into surface.xy and set inward after checking the tissue side.

    getSelectionCoordinates(x, y);
    for (i = 0; i < x.length; i++)
        print("[" + x[i] + "," + y[i] + "]");

For a rectangular background or exclusion ROI, getSelectionBounds(x, y, w, h) gives the origin and dimensions. Convert it to [x, y, x+w, y+h]. If tracing on a resized preview, transform to native pixels before exporting the manifest.

## Result files

- intensity.csv includes full-field and tissue values with background, clipping, concentration of signal in the top 5% (using nonnegative background-corrected signal) and coverage at chosen thresholds. Primary tissue values drive the paired table.
- paired_comparison.csv records reference/treatment, comparability, corrected contrast and whether a paired profile was generated. Do not combine repeated fields into independent pairs for statistical inference.
- profiles.csv and threshold_extent.csv are emitted only when at least one valid trace exists. Per-sample values can appear even when the corresponding pair geometry is not comparable. Use primary rows first, then alternatives for sensitivity analysis.
- pair_*_qc.png shows structure, tracer and a synthetic merge with structure ROI (orange), background (white rectangle), excluded region (dotted gray), contact boundary (yellow) and example normals (white short lines). Pair depth figures show medians, quartiles and valid-track coverage. The quartiles describe spatial variation, not independent replicates or confidence intervals.
- audit.json preserves the manifest and names the figures and warnings. Review it and the plots on every run. Read report.md when creating the user-facing report.
