"""Portable HTML index. All data and rendered images remain in the output folder."""
from html import escape
import numpy as np

def chart(part, xmax, ymax, threshold):
    def x(v): return 44+390*v/xmax
    def y(v): return 145-120*v/ymax
    svg = ['<svg viewBox="0 0 460 180" role="img" aria-label="Intensity profiles">',
           f'<path d="M44 20V145H435" fill="none" stroke="#647875"/>',
           f'<path d="M44 {y(threshold)}H435" stroke="#b74214" stroke-dasharray="4 3"/>',
           f'<text x="0" y="21">{ymax:.0f}</text><text x="2" y="39">DN</text>',
           f'<text x="31" y="164">0</text><text x="370" y="164">{xmax:.0f} µm</text>']
    for slot,z in part.groupby("slot"):
        points=" ".join(f"{x(a):.1f},{y(b):.1f}" for a,b in zip(z.distance_um,z.smooth_DN))
        color=f"hsl({(slot*137+80)%360},75%,35%)"
        svg.append(f'<polyline points="{points}" stroke="{color}" stroke-width="2" fill="none"/>')
        svg.append(f'<text x="{60+((slot-1)%8)*44}" y="15" fill="{color}">S{slot}</text>')
    return "".join(svg)+"</svg>"

def report(a,frames,scans,profiles,tables,inventory):
    css="""body{font:15px/1.5 system-ui;color:#19363c;max-width:1250px;margin:auto;padding:2rem}
    h1,h2,h3{color:#006959}section{display:flex;flex-wrap:wrap;gap:12px}
    article{width:min(270px,100%);break-inside:avoid}img,svg{width:100%;display:block}
    .qc{display:grid;grid-template-columns:1fr 1fr;gap:14px;align-items:center}
    table{border-collapse:collapse;font-size:13px;width:100%}td,th{padding:5px;text-align:right}
    tr:nth-child(even){background:#eff6f5}th{background:#145060;color:white}
    .scroll{overflow:auto}small{color:#566a74}button{padding:8px}article div{position:relative}
    b{position:absolute;height:3px;bottom:10px;right:5%;background:white}
    @media print{body{padding:0}button,input{display:none}article{width:23%}table{font-size:8px}
    th,td{color:black;background:white;padding:2px}.scroll{overflow:visible}.qc,h3{break-after:avoid}}"""
    out=['<!doctype html><html lang="zh"><meta charset="utf-8"><title>Fluorescence · 组织荧光</title>',
         f'<style>{css}</style><body><h1>组织荧光强度与表观渗透深度</h1>',
         f'<p>固定阈值 {a.threshold:g} DN，扣除背景后沿表面法线每 10 µm 取样。峰后首次连续三档低于阈值，取前一档。'
         '强度为 0 至不足 300 µm 内的平均值。单通道定位有不确定性，先核查方向与组织连续性。</p>',
         f'<p>统一显示 {a.black:g} 到 {a.white:g} DN，asinh 尺度 {a.soft:g}。'
         f'每像素 {frames[0]["pixel_um"]:.5g} µm。白标尺见图下说明。调节亮度仅影响显示。</p>',
         '<button onclick="for(let e of document.querySelectorAll(\'article img\'))e.src=e.src.replace(/_(green|gray)\\.png$/,(_,v)=>v===\'green\'?\'_gray.png\':\'_green.png\')">黑白 / 绿色</button> ',
         '<label>同步亮度<input type="range" min="0.5" max="3" step="0.1" value="1" oninput="for(let e of document.querySelectorAll(\'article img\'))e.style.filter=\'brightness(\'+this.value+\')\'"></label>']
    for field in ("section_um","group"):
        for level in sorted({m[field] for m in frames}, reverse=field=="section_um"):
            label=f'{level} µm 同厚度对比' if field=="section_um" else f'G{level} 不同厚度对比'
            out.append(f'<h2>{label}</h2><section>')
            for m in sorted(frames,key=lambda x:(x["group"],-x["section_um"])):
                if m[field]!=level: continue
                i=m["frame"]
                scale=a.crop[0]*m["pixel_um"]
                um=10**np.floor(np.log10(scale*.35))
                out.append(f'<article>G{m["group"]} · {m["section_um"]} µm · #{i}'
                           f'<div><img src="{i}_green.png" alt="frame {i}"><b style="width:{um/scale*100:.6f}%"></b></div>'
                           f'<small>标尺 {um:g} µm</small></article>')
            out.append('</section>')
    def table(frame):
        out.append('<div class="scroll">'+frame.to_html(index=False,na_rep="NA",escape=True,
                   float_format=lambda x:f"{x:.5g}",border=0)+'</div>')
    if tables:
        out.append('<h2>按个体配对</h2><p>delta = comparison − reference。每种条件先合并同一个体的重复切面。'
                   '总体检验采用完整个体的 Friedman 精确枚举，两两及交互比较采用双侧符号翻转。各类分别用 Holm 校正。'
                   'NA 表示缺失或未检验。请核实个体独立性、可交换性及层位混杂。</p>')
        for k,title in [("conditions","个体间变异"),("paired","组间与组内差值"),("omnibus","总体检验"),
                        ("interaction","组间差值随厚度的变化"),("common_donors","全部个体两指标均可测条件下的描述性均值"),("donors","各条件的个体读数"),("individual","个体配对差与逐一剔除后的均值")]:
            if k in tables:
                out.append(f'<h3>{title}</h3>')
                table(tables[k])
    out.append('<h2>原方向复核</h2><p>黄色为表面，青色为 300 µm，蓝框为背景。曲线为三点平滑后的中位数，虚线为主阈值。'
               '几何覆盖率详见 profiles.csv。记录中的 S 为层位，donor 为个体编号。</p>')
    ymax=max(a.threshold,profiles.smooth_DN.max())*1.1
    for m in frames:
        i=m["frame"]
        out.append(f'<h3>#{i} · {escape(inventory[i-1]["file"])}</h3><div class="qc"><img src="{i}_qc.png" alt="QC">')
        out.append(chart(profiles.loc[profiles.frame==i],profiles.distance_um.max(),ymax,a.threshold)+'</div>')
        table(scans.loc[scans.frame==i,["slot","donor","status","depth_um","lower_um","intensity_DN","median_DN","fraction_above","min_support"]])
    (a.out/"report.html").write_text("\n".join(out)+"</body></html>",encoding="utf-8")
