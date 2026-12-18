# Stacked sections · 单通道切片与个体配对

Use this path when one or more tissue strips share a scalar XY plane. The paired-field script has a different endpoint and manifest. Run from the repository root with its Python dependencies active.

## 1. Prepare native images

Accept one acquisition type per directory. The TIFF reader expects one unsigned 8/16-bit grayscale plane per file and the verified size of a square pixel in µm. For an instrument format, retain the original plane metadata when exporting. The optional VSI reader is limited to tested cellSens-style two-IFD files with an uncompressed uint16 second plane and matching SIS and IS calibration. External ETS, Z stacks, missing tags and other variants need separate conversion. Inspect channel identity, objective, illumination, focus, display processing and saturation in the local acquisition audit.

The command below illustrates an 8-bit TIFF batch. Substitute current calibration, verified display bounds, number of physical positions and justified threshold. For supported VSI omit `--pixel-um` and use the correct display range. Keep paths outside the checkout.

~~~sh
python scripts/sections.py prepare ../planes ../prep --slots 2 --pixel-um 1.5 --white 255
~~~

Inspect `acquisition.csv`. Use the same calibration and display arguments in both stages. A single asinh transform with `--black`, `--white` and `--soft` controls display. All measurements sample the linear original plane.

## 2. Annotate offline

1. Open `../prep/annotate.html`. Load `template.json` and all generated native-size `*_gray.png` previews. Draw on the original orientation. The tool works offline.
2. Enter positive integer group codes and thicknesses in µm. Keep a local key documenting treatments, molecular weights, concentrations and batches. Mark slots S1 through Sn from top to bottom **after** rotating the intended mean inward direction downward. For confirmed matching, enter a stable anonymous donor code in every slot, including missing segments. After a position swap follow the donor, not the slot. Use only ASCII letters, digits, dot, underscore and hyphen, starting with a letter, digit or underscore. A donor occurs once per image.
3. Draw each contact surface in order over at least 400 µm of homologous tissue. In image coordinates, a left-to-right trace with side +1 points down. Check all inward vectors. Prefer transferred structural landmarks when available. Skip folds, tears and cut ends. Set a continuous tissue window from 300 to 2000 µm in 10 µm steps. Mark untraceable slots with no points and give a reason. Exclude an unusable scan explicitly.
4. Draw clean background rectangles away from tissue and overlays. Their pooled median is subtracted. Export a reviewed JSON file to a private location. Keep a record of technical repeats and exclusions. Supply a common `--crop WIDTH HEIGHT` in original pixels. An optional per-image `crop_center_xy` is a pair of original pixel coordinates. The native QC view is retained.

## 3. Measure and inspect

Only pass `--confirm-comparable` after reviewing acquisition comparability, trace orientation and optical controls. Separate incomparable batches. Pass `--paired` only with verified matching. Otherwise obtain per-scan measurements and omit paired tests.

~~~sh
python scripts/sections.py run ../planes ../results --manifest ../reviewed.json --pixel-um 1.5 --white 255 --threshold 32 --sensitivity 24 40 --confirm-comparable --paired
~~~

- The main cutoff and alternatives are **background-corrected detector units**. Choose them independently of group outcomes. Use negative tissue controls when possible. A display value or fraction of a sample peak gives a different endpoint.
- Natural cubic splines follow the marked surface. Smoothed local tangents define inward paths spaced about 10 µm apart. Optional `--refine` shifts the origin to a nearby rising gradient within ±70 µm using a ±120 µm scout. Inspect the result against the manual trace, particularly when the tracer guides the adjustment.
- Sample each path every 10 µm by bilinear interpolation. Stop invalid or converging trajectories and truncate the profile when less than 60% remain. Geometric support does not establish tissue identity. Check the original plane for tissue continuity.
- Depth uses the three-bin moving average of the across-path median. Find a peak in the first 500 µm available, then use the last passing bin before the first run of three subthreshold bins. Ignore later isolated signal. Below-threshold peaks, unresolved tails and lower bounds remain separate from observed depths. Inspect `status` and `lower_um` before using means. Excluding unresolved depths can bias them.
- Mean and median intensity and the fraction passing threshold use all valid points from 0 to less than 300 µm. Depth and intensity missingness are handled separately. Compare the same physical band across donors.
- Open `report.html` with its neighboring images. Toggle gray/green and synchronized display brightness. Check each contact overlay, background boxes, curves and support. Print to PDF if useful and check page breaks. The report exposes local identifiers and is private. Follow [report guidance](report.md) for a narrative synthesis.

## Statistics

Average repeat scans within each group, thickness and donor for each metric. This assumes one level of equally weighted technical repeats. For nested repeats, aggregate at the intended sampling unit first. Do not mix independent cohorts under shared codes.

| Table | Interpretation |
|---|---|
| `scans.csv`, `profiles.csv`, `orientation.csv` | Endpoint states, raw-domain profiles, support, crop and rotation audit |
| `donors.csv`, `conditions.csv` | Valid counts, donor means, SD and CV across donors |
| `paired.csv`, `individual.csv` | Complete-pair means, individual differences and means after omitting one donor |
| `common_donors.csv` | Descriptive comparison across conditions complete for all donors and both metrics, when available |
| `omnibus.csv` | Exact Friedman ranks and Kendall W for three or more conditions with complete blocks |
| `interaction.csv` | Change in each group contrast from thicker to thinner sections |
| `altN_*.csv` | Secondary threshold analyses numbered in command order |

For `axis=group`, fixed is thickness in µm. For `axis=section_um`, fixed is group. Differences use comparison minus reference, higher group code minus lower group code or thinner minus thicker. The test statistic is the absolute paired mean difference. Enumerate all sign flips for independent, symmetric differences under the null. For an omnibus comparison, enumerate all within-donor label permutations under exchangeability. Apply Holm adjustment separately to all pairwise, omnibus and interaction tests per cutoff, counting unavailable tests conservatively. Do not pick the most favorable cutoff. For fewer than two matched donors or more than 100,000 assignments, report no P value. For larger designs use an appropriate prespecified method separately.

Report the paired donor set, replicate counts, direction and magnitude, variability and sensitivity to alternative cutoffs. With very few pairs the smallest two-sided P is limited by the number of sign patterns. A nonsignificant test cannot establish equivalence. If all donors share slides or always occupy the same slots, discuss slide and position confounding and plan balanced independent blocks. Separate technical validation from a new confirmatory cohort.

## Methods

- [Quantitative fluorescence microscopy](https://doi.org/10.1083/jcb.200903097)
- [Biological and technical replicates](https://pmc.ncbi.nlm.nih.gov/articles/PMC7265319/)
- [Paired permutation tests](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.permutation_test.html)
- [Within-block rank permutations](https://doi.org/10.1186/s12859-017-1486-2)
- [Holm adjustment](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html)
