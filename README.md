# Tissue Fluorescence Penetration

A Codex skill and local Python workflow for comparing fluorescence intensity, signal coverage, and apparent penetration depth in paired tissue-section microscopy images.

- [Skill instructions](SKILL.md)
- [Manifest and analysis commands](references/run.md)
- [Illustrated report guide](references/report.md)

Use the skill in Codex as `$tissue-fluorescence-penetration`, or install the dependencies from `scripts/requirements.txt` and run `python scripts/analyze.py manifest.json new-results`. The workflow compares background-corrected intensities and, where exposure-side geometry is comparable, generates calibrated distance profiles and quality-control overlays.

Threshold-based distances describe apparent signal extent in a section. Recording acquisition settings, clipping, calibration, tissue coverage and paired biological replicates is essential to interpreting the measurements.

## 中文简介

本技能用于配对比较组织切片的荧光强度、亮区覆盖率和表观渗透深度。支持质控拼图、强度表和深度剖面。缺少可对应的给药接触边界时，仍可比较强度。

