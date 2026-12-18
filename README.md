# Tissue Fluorescence Penetration · 组织荧光渗透分析

A local Codex skill for measuring **how bright** a tissue section is and **how far** a fluorescent signal extends from an annotated contact surface. Compare matched donors, multiple section thicknesses and repeated scans.

适用于荧光组织切面、FITC 示踪及配对实验。将切片厚度与切面内的表观渗透深度分别记录。图像、标注和分析结果留在本地。仓库仅包含方法、代码、离线标注工具与合成测试。

## 选择流程 · Workflows

| Input | Workflow | Output |
|---|---|---|
| Tracer + registered structure or tissue mask | [Paired fields](references/run.md) | Intensity, coverage, supported extent, QC overlays |
| Single-channel TIFF or supported standalone cellSens VSI | [Stacked sections](references/sections.md) | Shared gray/green display, fixed-threshold depth, profiles and local HTML |
| Matched donors across groups and thicknesses | [Paired inference](references/sections.md#statistics) | Donor differences, CV, exact tests, Holm adjustment and sensitivity checks |

```mermaid
flowchart LR
    A[原始单通道平面] --> B[核查成像参数与标尺]
    B --> C[标注接触面和背景]
    C --> D[沿局部法线取样]
    C --> E[统一亮度与方向]
    D --> F[固定阈值深度与带内强度]
    F --> G[合并重复切面并按个体配对]
    G --> H[本地报告与复核表]
    E --> H
```

## 安装 · Installation

Use Python 3.10+ and a fresh destination. Install in the Codex skills directory or clone elsewhere for CLI use.

```sh
git clone https://github.com/Jemmy-Chen18/tissue-fluorescence-penetration.git "$HOME/.codex/skills/tissue-fluorescence-penetration"
cd "$HOME/.codex/skills/tissue-fluorescence-penetration"
python3 -m venv .venv
.venv/bin/python -m pip install -r scripts/requirements.txt
.venv/bin/python -m unittest discover -s tests -v
```

If already installed using Git, review local changes before updating with `git pull --ff-only`. Open a new Codex session after installation. Keep your experimental files and output directories outside this checkout.

## 调用示例 · Example prompt

> 用 $tissue-fluorescence-penetration 分析本地组织荧光切片。先核对标尺、接触面、个体编号和采集参数。统一亮度、方向和比例，按同厚度不同组、同组不同厚度分别排图。用统一的扣背景阈值测量表观深度，报告荧光强度、配对差、个体差异和阈值敏感性，生成带图报告。

## Interpretation

Choose thresholds in the context of controls and detector units. A fluorescent front in a section measures apparent signal extent. Autofluorescence, focus, exposure and section geometry can affect it. Technical repeats add precision but do not increase biological sample size.

[Skill](SKILL.md) · [Report checklist](references/report.md) · [MIT license](LICENSE)
