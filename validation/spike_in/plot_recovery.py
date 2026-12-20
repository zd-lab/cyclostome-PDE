"""Draw a two-panel figure at one full single-copy-equivalent input.
Usage: python plot_recovery.py FIGURE_DATA_DIR OUTPUT_PDF
"""
import csv
import json
import math
import sys
import os
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

data, output = map(Path,sys.argv[1:])
meta=json.loads((data/"full_depth_summary.json").read_text(encoding="utf-8"))
with (data/"full_depth_recovery.tsv").open(encoding="utf-8",newline="") as f:
    rows=list(csv.DictReader(f,delimiter="\t"))
values={}
for row in rows:
    assert float(row["added_single_copy_equivalents"])==1
    assert float(row["effective_depth_x"])==meta["effective_depth"][row["spiked_library"]]
    key=row["panel"],row["spiked_library"],int(row["tract_length_bp"])/1000
    assert key not in values
    values[key]=100*int(row["recovered"])/int(row["trials"])
    assert abs(values[key]-float(row["recovery_pct"]))<1e-10
assert len(values)==20
n_loci = {"A": meta["loci"], "B": len(meta["subset"])}
resamplings = meta["resamples_per_locus"]
assert n_loci == {"A": 48, "B": 5} and resamplings == 4
for row in rows:
    assert int(row["n_loci"]) == n_loci[row["panel"]]
    assert int(row["trials"]) == n_loci[row["panel"]] * resamplings

for font, filename, standard in [("Text","arial.ttf","Helvetica"), ("Strong","arialbd.ttf","Helvetica-Bold")]:
    path = Path(os.environ.get("FONT_DIR", "."))/filename
    pdfmetrics.registerFont(TTFont(font,str(path)) if path.exists() else pdfmetrics.Font(font,standard,"WinAnsiEncoding"))

W,H = 528,264
PLOT_TOP, PLOT_BOTTOM = 81,216
pdf = Canvas(str(output),pagesize=(W,H),pageCompression=1,invariant=1)
pdf.setTitle("Detecting a full single-copy-equivalent DNA difference")
INK, MUTED, GRID = "#172E3B", "#394B55", "#DDE4E5"
BLUE, ORANGE, TARGET = "#17628B", "#BB500B", "#636B6D"
lengths = (.5,2,5,10,20)

def text(x,y,s,size=9,color=INK,font="Text",align="left"):
    s=str(s)
    width=pdfmetrics.stringWidth(s,font,size)
    start=x if align=="left" else x-width if align=="right" else x-width/2
    assert start >= 0 and start+width <= W and 0 < y < H, s
    pdf.setFillColor(HexColor(color))
    pdf.setFont(font,size)
    pdf.drawString(start,H-y,s)

def stroke(points,color,width,dashes=()):
    pdf.saveState()
    pdf.setStrokeColor(HexColor(color))
    pdf.setLineWidth(width)
    pdf.setLineJoin(1)
    pdf.setLineCap(1)
    pdf.setDash(list(dashes))
    path=pdf.beginPath()
    path.moveTo(points[0][0],H-points[0][1])
    for x,y in points[1:]:
        path.lineTo(x,H-y)
    pdf.drawPath(path)
    pdf.restoreState()

def marker(x,y,tissue):
    pdf.saveState()
    if tissue=="muscle":
        pdf.setStrokeColor(HexColor(BLUE))
        pdf.setLineWidth(1.15)
        pdf.setFillColor(HexColor("#FFFFFF"))
        pdf.circle(x,H-y,2.95,stroke=1,fill=1)
    else:
        pdf.setFillColor(HexColor(ORANGE))
        radius=1.95
        shape=pdf.beginPath()
        shape.moveTo(x,H-y+radius)
        shape.lineTo(x+radius,H-y)
        shape.lineTo(x,H-y-radius)
        shape.lineTo(x-radius,H-y)
        shape.close()
        pdf.drawPath(shape,fill=1,stroke=0)
    pdf.restoreState()

# Use one key for both panels. Stroke and marker styles match the plotted series.
style = {
    "muscle": (BLUE, 1.7, ()),
    "liver": (ORANGE, 1.45, (4, 2.2)),
    "target": (TARGET, 0.85, (1, 2)),
}

def draw_legend():
    depth = meta["effective_depth"]
    entries = (
        ("muscle", f"Muscle spike-in ({depth['muscle']:.2f}×)"),
        ("liver", f"Liver spike-in ({depth['liver']:.2f}×)"),
        ("target", "95% recovery"),
    )
    swatch, padding, gap, size = 23, 6, 24, 9.6
    widths = [swatch + padding + pdfmetrics.stringWidth(label, "Text", size) for _,label in entries]
    left = (W - sum(widths) - gap * (len(entries) - 1)) / 2
    for (key, label), width in zip(entries, widths):
        y = 13.7
        stroke([(left,y),(left+swatch,y)],*style[key])
        if key != "target":
            marker(left+swatch/2,y,key)
        text(left+swatch+padding,y+3.3,label,size)
        left += width + gap

def draw_panel(letter,title,heading_x,left,right):
    top,bottom=PLOT_TOP,PLOT_BOTTOM
    def x(kb):
        return left+math.log(kb/lengths[0])/math.log(lengths[-1]/lengths[0])*(right-left)
    def y(p):
        return bottom-(bottom-top)*p/100
    text(heading_x,46,letter,13.3,INK,"Strong")
    text(heading_x+17,46,title,11.3,INK,"Strong")
    count = n_loci[letter]
    note = f"{count*resamplings} trials per point ({count} loci × {resamplings} resamplings)"
    text(heading_x+17,61,note,9.1,MUTED)
    for pct in (0,25,50,75,100):
        stroke([(left,y(pct)),(right,y(pct))],GRID if pct else "#819198",.52 if pct else .7)
        text(left-6,y(pct)+3,pct,8.7,MUTED,align="right")
    stroke([(left,top),(left,bottom)],"#819198",.65)
    stroke([(left,y(95)),(right,y(95))],*style["target"])
    for kb in lengths:
        xx=x(kb)
        stroke([(xx,bottom),(xx,bottom+2.7)],"#718287",.65)
        text(xx,bottom+14,f"{kb:g}",8.8,MUTED,align="center")
    series={}
    for tissue in ("muscle","liver"):
        coords=[(x(kb),y(values[letter,tissue,kb])) for kb in lengths]
        series[tissue]=coords
        stroke(coords,*style[tissue])
    for tissue,coords in series.items():
        for xx,yy in coords:
            marker(xx,yy,tissue)

draw_legend()
draw_panel("A","All 48 calibration loci",22,50,247)
draw_panel("B","Five well-mappable loci from A",279,311,509)
pdf.saveState()
pdf.translate(13,H-(PLOT_TOP+PLOT_BOTTOM)/2)
pdf.rotate(90)
pdf.setFillColor(HexColor(INK))
pdf.setFont("Text",10.4)
pdf.drawCentredString(0,0,"Locally supported recovery (%)")
pdf.restoreState()
text(W/2,253,"Spike-in tract length (kb, log scale)",10.6,INK,align="center")
pdf.showPage()
pdf.save()
