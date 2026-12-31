"""Render the four-enzyme TOC from the same PyMOL views as Figure 1.

With no arguments, write the two publication formats to the submission
directory. Use --out for an independent copy and --pdf for a vector proof.
The three colored bands are an illustration of weighting, not measured data.
"""
import argparse
import hashlib
import json
import os
import tempfile
from pathlib import Path

import numpy as np
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import ImageReader
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from PIL import Image

ROOT = Path(__file__).resolve().parent
NPZ_GB = ROOT / "results" / "phase2_audits" / "3u7q_group_b_per_frame.npz"

# Kept for earlier optional layout scripts. Rendering this TOC does not
# call this helper and requires no trajectory data.
def _load_toc_metrics() -> dict:
    npz = np.load(NPZ_GB)
    v_keys = ["V70A_data_md1", "V70A_data_md2", "V70A_data_md3"]
    d_keys = ["DM_data_md1", "DM_data_md2", "DM_data_md3"]

    def stats_for(keys: list[str]):
        all_e, run_means, run_bout_means, bout_means, bout_counts = [], [], [], [], []
        n_in, n_out = 0, 0
        r3_d = None
        r3_start_ns = 0.0
        for k in keys:
            dist = npz[f"{k}_dist_A"].astype(float)
            a1 = npz[f"{k}_theta_O_deg"].astype(float)
            a2 = npz[f"{k}_theta_O1_deg"].astype(float)
            ef = npz[f"{k}_E_prot_eps4"].astype(float)
            hit = (dist <= 4.50) & (a1 >= 60.0) & (a1 <= 120.0) & (a2 >= 60.0) & (a2 <= 120.0)
            n_in += int(np.sum(hit & (dist <= 4.15)))
            n_out += int(np.sum(hit & (dist > 4.15)))
            all_e.append(ef[hit])
            run_means.append(float(np.mean(ef[hit])))
            ix = np.flatnonzero(dist <= 4.50)
            bid = np.zeros(len(dist), dtype=int)
            bid[ix] = np.cumsum(np.r_[True, np.diff(ix) > 5])
            hb = np.unique(bid[hit])
            rb = [float(np.mean(ef[hit & (bid == b)])) for b in hb]
            bc = [int(np.sum(hit & (bid == b))) for b in hb]
            run_bout_means.append(float(np.mean(rb)))
            bout_means.extend(rb)
            bout_counts.extend(bc)
            if k == "V70A_data_md3":
                r3_d = dist
                r3_start_ns = float(np.flatnonzero(bid == hb[-1])[0]) * 0.1
        tot = n_in + n_out
        return {
            "tot_hits": tot,
            "in_pct": 100.0 * n_in / tot,
            "out_pct": 100.0 * n_out / tot,
            "fw": float(np.mean(np.concatenate(all_e))),
            "rw": float(np.mean(run_means)),
            "rb": float(np.mean(run_bout_means)),
            "bw": float(np.mean(bout_means)),
            "bout_counts": bout_counts,
            "r3_d": r3_d,
            "r3_start_ns": r3_start_ns,
        }

    sv, sd = stats_for(v_keys), stats_for(d_keys)
    return {
        "sv": sv,
        "v_in": sv["in_pct"],
        "v_out": sv["out_pct"],
        "d_in": sd["in_pct"],
        "d_out": sd["out_pct"],
        "d_fw": sv["fw"] - sd["fw"],
        "d_rw": sv["rw"] - sd["rw"],
        "d_rb": sv["rb"] - sd["rb"],
        "d_bw": sv["bw"] - sd["bw"],
        "t_ns": np.arange(len(sv["r3_d"])) * 0.1,
        "d3": sv["r3_d"],
        "start_ns": sv["r3_start_ns"],
    }


W,H=234.,126.
stem='TOC_Graphic_ACSCatalysis'
ink='#151B21'
faint='#B3BFC4'
blue='#2166ac'
teal='#168679'
orange='#C54F2C'
# The same three illustrative groups as Fig. 1a, with the largest in the middle.
# Widths encode relative weights, not a time axis or measured field values.
weights=(2,8,2)
palette=(blue,orange,teal)
# Each tuple gives the file name, label, and a camera window in the
# same coordinates used by the archived Figure 1 plotting script.
sites=[
    ('pla2g15','PLA2G15',(51,12,349)),
    ('aox1','AOX1',(121,59,203)),
    ('3u7q_v70a','Nitrogenase',(93,102,320)),
    ('ispetase','IsPETase',(52,7,350)),
]

def fonts():
    for path in [Path(os.environ.get('FIGURE_FONTS','C:/Windows/Fonts')),
                 Path('/System/Library/Fonts/Supplemental'),
                 Path('/usr/share/fonts/truetype/liberation2')]:
        for a,b in [('arial.ttf','arialbd.ttf'),('Arial.ttf','Arial Bold.ttf'),
                    ('LiberationSans-Regular.ttf','LiberationSans-Bold.ttf')]:
            if (path/a).exists() and (path/b).exists():
                return path/a,path/b
    from matplotlib import font_manager as fm
    return [Path(fm.findfont(fm.FontProperties(family=['Arial','Liberation Sans','DejaVu Sans'],weight=t))) for t in ['normal','bold']]

def plot(root,path):
    assets=root/'manuscript/figures/pymol_assets'
    manifest=json.loads((root/'provenance/inputs.json').read_text(encoding='utf8')) if (root/'provenance/inputs.json').exists() else {}
    for k,p in zip(['R','B'],fonts()):pdfmetrics.registerFont(TTFont(k,str(p)))
    pdf=canvas.Canvas(str(path),pagesize=(W,H),invariant=1,pageCompression=1)
    pdf.setTitle('Encounter-based enzyme screening')
    pdf.setAuthor('DynEnzyScreen')
    pdf.setCreator('DynEnzyScreen / ReportLab')
    pdf.setSubject('Four active sites and illustrative frame and encounter weights from Fig. 1a')
    def label(x,y,s,size,bold=0,align='c',color=ink):
        name='B' if bold else 'R'
        width=pdfmetrics.stringWidth(s,name,size)
        x-={'c':.5,'l':0,'r':1}[align]*width
        assert size>=6 and 0<x and x+width<W,(x,width,s)
        pdf.setFont(name,size);pdf.setFillColor(HexColor(color))
        pdf.drawString(x,H-y,s)
    def rect(x,y,w,h,c):
        pdf.setFillColor(HexColor(c));pdf.rect(x,H-y-h,w,h,fill=1,stroke=0)
    def line(x0,y0,x1,y1,col=faint,width=.48):
        pdf.setStrokeColor(HexColor(col));pdf.setLineWidth(width);pdf.line(x0,H-y0,x1,H-y1)
    def view(stub,x,y,w,h,reg):
        src=assets/('pymol_'+stub+'.png')
        if manifest: assert hashlib.sha256(src.read_bytes()).hexdigest()==manifest[src.relative_to(root).as_posix()]
        im=ImageReader(str(src));iw,ih=im.getSize()
        a,b,rw=reg;scale=w/rw;ww=448*scale;hh=ww*ih/iw
        pdf.saveState();p=pdf.beginPath();p.rect(x,H-y-h,w,h);pdf.clipPath(p,stroke=0)
        pdf.drawImage(im,x-a*scale,H-y+b*scale-hh,width=ww,height=hh,mask='auto')
        pdf.restoreState()
    def ribbon(x0,x1,Y,a,b,y,light):
        p=pdf.beginPath();m=(y-Y)/2
        p.moveTo(x0,H-Y);p.lineTo(x1,H-Y)
        p.curveTo(x1,H-Y-m,b,H-y+m,b,H-y)
        p.lineTo(a,H-y);p.curveTo(a,H-y+m,x0,H-Y-m,x0,H-Y)
        p.close();pdf.setFillColor(HexColor(light));pdf.drawPath(p,stroke=0,fill=1)
    def band(left,right,y,h,ns,shade=False):
        a=left;box=[];gap=2.0
        for num,c in zip(ns,palette):
            w=(right-left-2*gap)*num/sum(ns)
            rect(a,y,w,h,c)
            box.append((a,a+w))
            if shade:
                for j in range(1,num):
                    line(a+j*w/num,y,a+j*w/num,y+h,'#FFFFFF',.5)
            a+=w+gap
        return box
    rect(0,0,W,H,'#FFFFFF')
    label(W/2,11.5,'Encounter-based enzyme screening',9.25,1)
    for j,(key,title,reg) in enumerate(sites):
        x=31.5+57*j
        view(key,x-25.6,17.0,51.2,35.8,reg)
        label(x,61.2,title,6.8,1)
    tit='Electric-field averaging in MD'
    label(117,78.8,tit,7.85,1)
    limit=111-pdfmetrics.stringWidth(tit,'B',7.85)*.5
    line(6,76,limit,76);line(234-limit,76,228,76)
    left=58;right=228
    label(left-4.6,92.65,'By frame',7.25,0,'r')
    label(left-4.6,116.65,'By encounter',7.25,0,'r')
    top=band(left,right,85,10,weights,True)
    bot=band(left,right,109,10,(1,1,1))
    for upper,lower,col in zip(top,bot,('#C4DBEF','#F4CFBD','#BEE3DC')):
        ribbon(*upper,95,*lower,109,col)
    pdf.showPage();pdf.save()

def export(src, output):
    import pypdfium2 as pdfium

    # PDFium rounds the pixel count up. Guard against a one-pixel excess
    # when 234 pt * 300 / 72 is represented just above the integer.
    with pdfium.PdfDocument(str(src)) as doc:
        page = doc[0]
        bitmap = page.render(scale=300 / 72 - 1e-10)
        image = bitmap.to_pil().convert("RGB")
        bitmap.close()
        page.close()
    if image.size != (975, 525):
        raise ValueError(f"Unexpected TOC size {image.size}")
    image.save(output / (stem + ".png"), dpi=(300, 300))
    image.save(output / (stem + ".tif"), compression="tiff_lzw", dpi=(300, 300))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=ROOT, help="Repository with PyMOL assets")
    ap.add_argument("--out", type=Path, help="Destination for PNG and TIFF")
    ap.add_argument("--pdf", action="store_true", help="Also retain a vector PDF proof")
    args = ap.parse_args()
    output = args.out or args.root / "manuscript" / "acs_catalysis_submission"
    output.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory() as temp:
        src = Path(temp) / (stem + ".pdf")
        plot(args.root, src)
        export(src, output)
        if args.pdf:
            (output / src.name).write_bytes(src.read_bytes())
    print(f"[OK] Four-enzyme TOC, 975 x 525 px at 300 dpi, in {output}")


if __name__ == "__main__":
    main()
