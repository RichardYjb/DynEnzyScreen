"""Rebuild Figure 1 from the archived NPZ and JSON files.

The four unlabelled PyMOL views are rendered inputs. They are clipped by the
vector canvas, not reconstituted from the cropped manuscript panels.
The 300 dpi output uses Poppler at 600 dpi followed by Lanczos downsampling.
Set PDFTOPPM to the path to pdftoppm if it is not on PATH. A PDFium fallback
is available. The default fonts are Arial (or Liberation Sans / DejaVu Sans).
FIGURE_FONTS can point to a directory containing arial.ttf and arialbd.ttf.
The PDF, SVG and PNG are written beside each other in nature_edition.
"""
import json
from math import sin, cos, radians
from statistics import mean
import shutil
import subprocess
import tempfile

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from pathlib import Path
from xml.sax.saxutils import escape
import os, math, base64, re
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import ImageReader


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
FIGURES = ROOT / "manuscript" / "figures"
D = FIGURES / "pymol_assets"
dest = FIGURES / "nature_edition"
stem = "fig1_nature"
legend_count = "17 trajectories shown"
W, H = 180 / 25.4 * 72, 438
families = ["Nitrogenase", "PLA2G15", "AOX1", "IsPETase"]


def load_inputs():
    def rawdata(group):
        path = RESULTS / group / "benchmark_details.json"
        return json.loads(path.read_text(encoding="utf-8-sig"))["systems"]

    archive = RESULTS / "phase2_audits"
    base = rawdata("benchmark_v1_1")
    petase = rawdata("external_petase_v1")
    receipt = json.loads((archive / "audit_v23_blind_review.json").read_text(encoding="utf-8-sig"))
    screen = [{} for name in families]
    # Sample both mutants at 0.1 ns intervals. Five consecutive nonproximal
    # frames separate encounters. Only contacts with aligned frames contribute.
    fields = {}
    with np.load(archive / "3u7q_group_b_per_frame.npz", allow_pickle=False) as arr:
        for variant in ("V70A", "DM"):
            pair = []
            for i in range(1, 4):
                run = f"{variant}_data_md{i}_"
                d, a, b, e = (arr[run + s] for s in
                              ("dist_A", "theta_O_deg", "theta_O1_deg", "E_prot_eps4"))
                hit = (d <= 4.5) & (abs(a-90) <= 30) & (abs(b-90) <= 30)
                prox = np.flatnonzero(d <= 4.5)
                contacts = np.split(prox, np.flatnonzero(np.diff(prox) > 5) + 1)
                ef = [e[ix[hit[ix]]].mean() for ix in contacts if hit[ix].any()]
                pair.append([e[hit].mean(), mean(ef)])
                screen[0].setdefault(variant, []).append(100*int(hit.sum())/len(hit))
            fields[variant] = np.mean(pair, axis=0)
    nit = fields["V70A"] - fields["DM"]

    for j, systems, channel, entries in [
        (1, base, "ser165_ester_attack",
         [("DPG", "PLA2G15_DPG_md1"), ("R22", "PLA2G15_R22_md1"),
          ("B23", "PLA2G15_B23_md1"), ("B23", "PLA2G15_B23_md2")]),
        (2, base, "alkyne_inactivation",
         [(k, f"AOX1_{k}_tail_md1") for k in ("ERL", "ETH", "E2M")]),
        (3, petase, "ser160_ester_attack",
         [("WT", "IsPETase_WT"), ("Thermo", "IsPETase_ThermoPETase"),
          ("Dura", "IsPETase_DuraPETase"), ("FAST", "IsPETase_FAST_PETase")]),
    ]:
        for code, key in entries:
            s = systems[key]["evaluation"]["nac_channels"][channel]
            screen[j].setdefault(code, []).append(100*s["nac_count"]/s["n_frames"])

    # The three non-nitrogenase examples use the saved coordinate-analysis
    # receipts. Re-extracting these contributions needs the original trajectories.
    dp = receipt["bb_sc_pla2g15"]["PLA2G15_DPG_md1"]
    ash = dp["residues"]["ASH13"]
    pla = [ash["bb_mean"], ash["sc_mean"]]
    assert math.isclose(sum(pla), ash["whole_mean"], abs_tol=.00011)
    tail = receipt["aox1_tail_details"]
    aox = [tail["AOX1_ERL_tail_md1"][k] - tail["AOX1_ETH_tail_md1"][k]
           for k in ("mid_with_cof_med", "cet_with_cof_med")]
    stages = receipt["ispetase_stages"]["FAST_PETase"]
    pet = [stages[k]["ang_OG_C09_O10_deg"] for k in
           ("initial_solv_inpcrd", "min1_rst7", "min2_rst7", "prod_frame0")]
    return screen, nit, pla, aox, pet


def fonts():
    candidates = [Path(os.environ.get("FIGURE_FONTS", "C:/Windows/Fonts")),
                  Path("/System/Library/Fonts/Supplemental")]
    for folder in candidates:
        for regular, bold in [("arial.ttf", "arialbd.ttf"), ("Arial.ttf", "Arial Bold.ttf"),
                              ("LiberationSans-Regular.ttf", "LiberationSans-Bold.ttf"),
                              ("DejaVuSans.ttf", "DejaVuSans-Bold.ttf")]:
            if (folder / regular).is_file() and (folder / bold).is_file():
                return folder / regular, folder / bold
    from matplotlib import font_manager
    families = ["Arial", "Liberation Sans", "DejaVu Sans"]
    return tuple(Path(font_manager.findfont(font_manager.FontProperties(family=families, weight=w)))
                 for w in ("normal", "bold"))


def rasterize(path, regular_font):
    executable = os.environ.get("PDFTOPPM") or shutil.which("pdftoppm")
    if executable:
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder) / "figure"
            subprocess.run([executable, "-r", "600", "-png", "-singlefile", str(path),
                            str(base)], check=True)
            with Image.open(base.with_suffix(".png")) as im:
                rgb = im.convert("RGB")
    else:
        import pypdfium2 as pdfium
        with pdfium.PdfDocument(str(path)) as doc:
            page = doc[0]
            bitmap = page.render(scale=600/72)
            rgb = bitmap.to_pil().convert("RGB").copy()
            bitmap.close()
            page.close()
    # The final panel-c legend was typeset directly at 600 dpi, unlike
    # the other vector labels. Draw it once on the reserved blank line.
    label_font = ImageFont.truetype(str(regular_font), size=54)
    painter = ImageDraw.Draw(rgb)
    x = min(3705, rgb.width - 34 - round(painter.textlength(legend_count, font=label_font)))
    painter.text((x, 1875), legend_count, anchor="ls", fill="black", font=label_font)
    target = (round(W*300/72), round(H*300/72))
    rgb.resize(target, Image.Resampling.LANCZOS).save(dest/(stem+'.png'), dpi=(300, 300))


def main():
    dest.mkdir(exist_ok=True, parents=True)
    font_files = fonts()
    print("Figure 1 fonts:", *(p.name for p in font_files))
    for code, path in zip(("R", "B"), font_files):
        pdfmetrics.registerFont(TTFont(code, str(path)))
    inputs = load_inputs()
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "plate.pdf"
        draw_plate(inputs, path, vector=False)
        rasterize(path, font_files[0])
    draw_plate(inputs, dest / (stem + ".pdf"), vector=True)
    print("Wrote", dest / (stem + ".png"))


def draw_plate(inputs, path, vector):
    values, nit, pla, aox, pet = inputs
    screen = [[(code, mean(vals)) for code, vals in data.items()] for data in values]
    assert [round(y, 2) for data in screen for _, y in data] == [
        4.38, 4.22, 20.56, 6.69, 2.62, 22.10, 1.39, .11, 0, 0, 0, 0]
    if vector:
        print("Figure 1d:", list(map(float, nit)), pla, aox, pet)
    pdf=canvas.Canvas(str(path),pagesize=(W,H),pageCompression=1, invariant=1,initialFontName='R',initialFontSize=6)
    title='DynEnzyScreen | Screening enzyme–substrate encounters by molecular dynamics'
    pdf.setTitle(title)
    pdf.setAuthor('DynEnzyScreen')
    svg=[f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape" width="180mm" height="{H/72*25.4:.7f}mm" viewBox="0 0 {W} {H}">',
          '<title>'+title+'</title>']
    ink='#101B2E'; muted='#4D6075'; rule='#BBCAD5'; white='#FFFFFF'
    teal='#04726A'; pale='#D2E9E8'; fire='#C44313'; ember='#D95320'; light='#FFF0DE'; blue='#105887'
    def layer(name):
        if svg[-1]!='</g>' and any('groupmode' in s for s in svg):
            svg.append('</g>')
        svg.append(f'<g id="{name[:1]}" inkscape:label="{name}" inkscape:groupmode="layer">')
    def box(x,y,w,h,fill):
        pdf.setFillColor(HexColor(fill))
        pdf.rect(x,H-y-h,w,h,stroke=0,fill=1)
        svg.append(f'<rect x="{x:.4f}" y="{y:.4f}" width="{w:.4f}" height="{h:.4f}" fill="{fill}"/>')
    def shape(pts,fill):
        pdf.setFillColor(HexColor(fill))
        p=pdf.beginPath();p.moveTo(pts[0][0],H-pts[0][1])
        for x,y in pts[1:]:p.lineTo(x,H-y)
        p.close();pdf.drawPath(p,fill=1,stroke=0)
        coords=' '.join(f'{x:.3f},{y:.3f}' for x,y in pts)
        svg.append(f'<polygon points="{coords}" fill="{fill}"/>')
    def track(pts,col=ink,w=.45,dash=(),ends='round'):
        pdf.setStrokeColor(HexColor(col));pdf.setLineWidth(w);pdf.setLineJoin(1)
        pdf.setLineCap(1 if ends=='round' else 0);pdf.setDash(list(dash))
        p=pdf.beginPath();p.moveTo(pts[0][0],H-pts[0][1])
        for x,y in pts[1:]:p.lineTo(x,H-y)
        pdf.drawPath(p,fill=0,stroke=1)
        coords=' '.join(f'{x:.3f},{y:.3f}' for x,y in pts)
        d=' stroke-dasharray="'+' '.join(map(str,dash))+'"' if dash else ''
        svg.append(f'<polyline points="{coords}" stroke="{col}" stroke-width="{w}" stroke-linecap="{ends}" stroke-linejoin="round"{d} fill="none"/>')
    def line(x,y,u,v,col=ink,w=.45,dash=(),ends='round'):track([(x,y),(u,v)],col,w,dash,ends)
    def dot(x,y,r,col,stroke=None,lw=.6):
        pdf.setFillColor(HexColor(col));pdf.setDash([])
        if stroke:pdf.setStrokeColor(HexColor(stroke));pdf.setLineWidth(lw)
        pdf.circle(x,H-y,r,stroke=bool(stroke),fill=1)
        svg.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{col}" stroke="{stroke or "none"}" stroke-width="{lw}"/>')
    def text(x,y,s,size=7.2,font='R',col=ink,align='left',rot=0):
        # y is the alphabetic baseline. A subscript is set with _{...}.
        pieces=[]
        for token in re.split(r'(_\{[^}]*\})',s):
            if not token:continue
            sub=token.startswith('_{')
            t=token[2:-1] if sub else token
            fs=max(5,size*.76) if sub else size
            assert 5<=fs<=10.4, (t,fs)
            for char in t: assert ord(char) in pdfmetrics.getFont(font).face.charToGlyph, (t,char)
            pieces.append((t,fs,size*.22 if sub else 0,pdfmetrics.stringWidth(t,font,fs)))
        width=sum(p[-1] for p in pieces)
        x0=-width*dict(left=0,mid=.5,right=1)[align]
        if not rot:assert x+x0>=0 and x+x0+width<=W and y<size+H and y-size*.78>0,(x+x0,x+x0+width,s)
        pdf.saveState()
        pdf.translate(x,H-y);pdf.rotate(-rot)
        pdf.setFillColor(HexColor(col))
        css='font-weight="700"' if font=='B' else 'font-style="italic"' if font=='I' else ''
        group=f'<text transform="translate({x:.4f},{y:.4f}) rotate({rot})" font-family="Arial, Liberation Sans, DejaVu Sans, Helvetica, sans-serif" {css} font-size="{size}" fill="{col}">'
        for t,fs,dy,ww in pieces:
            pdf.setFont(font,fs);pdf.drawString(x0,-dy,t)
            tx=x0+pdfmetrics.stringWidth(t[:len(t)-len(t.lstrip())],font,fs)
            group+=f'<tspan x="{tx:.4f}" y="{dy:.4f}" font-size="{fs:.4f}">{escape(t.lstrip())}</tspan>'
            x0+=ww
        svg.append(group+'</text>')
        pdf.restoreState()
        return width
    def photo(stub,x,y,w,h,region):
        # Embed each original PyMOL render losslessly, with a rectangular viewport.
        path=D/('pymol_'+stub+'.png')
        im=ImageReader(str(path));width,height=im.getSize()
        a,b,rwidth=region
        sw=w/rwidth
        xx=x-a*sw;yy=y-b*sw
        ww=448*sw;hh=ww*height/width
        pdf.saveState();p=pdf.beginPath();p.rect(x,H-y-h,w,h);pdf.clipPath(p,stroke=0)
        pdf.drawImage(im,xx,H-yy-hh,width=ww,height=hh,mask='auto')
        pdf.restoreState()
        cid='crop_'+stub
        svg.append(f'<defs><clipPath id="{cid}"><rect x="{x}" y="{y}" width="{w}" height="{h}"/></clipPath></defs>')
        encoded=base64.b64encode(path.read_bytes()).decode('ascii')
        svg.append(f'<g clip-path="url(#{cid})"><image id="{stub}" x="{xx}" y="{yy}" width="{ww}" height="{hh}" xlink:href="data:image/png;base64,{encoded}"/></g>')
        return lambda X,Y:(xx+sw*X,yy+sw*Y)
    def finish():
        svg.extend(['</g>','</svg>'])
        if vector:
            (dest/(stem+'.svg')).write_text('\n'.join(svg),encoding='utf-8')
        pdf.showPage();pdf.save()


    K='#000000'; white='#ffffff';dark='#1a1a1a'
    navy='#2166ac'; sky='#92c5de'; sage='#4d9268'; brick='#c84b31'
    coral='#e39c85'; ochre='#c97b2b'; purple='#6a51a3'; slate='#6e7f8d'
    lightblue='#d1e5f0'; lightgreen='#cce3d4'; lightred='#f4d8cd'; gray='#e6e8eb'
    def txt(x,y,s,sz=6.75,a='left',f='R',c=K):return text(x,y,s,sz,f,c,a)
    def mid(x,y,s,sz=6.75,f='R'):return txt(x,y,s,sz,'mid',f)
    def bold(x,y,s,sz=7.35):return mid(x,y,s,sz,'B')
    def panel(y,letter,title):
        layer(letter+'  '+title)
        txt(3.6,y,letter,10,'left','B')
        txt(18.5,y,title,8.15,'left','B')
    def ln(x,y,u,v,c=K,w=.59,d=()):line(x,y,u,v,c,w,d,ends='butt')
    def polygon(points,color,lw=.46):
        shape(points,color)
        track(points+[points[0]],K,lw,ends='butt')
    def bar(x,y,w,h,c,lw=.44):
        polygon([(x,y),(x+w,y),(x+w,y+h),(x,y+h)],c,lw)
    def arrow(x,y,u,v,c=K,w=.83,head=3.6):
        angle=math.atan2(v-y,u-x)
        co=cos(angle);si=sin(angle)
        cx=u-head*co;cy=v-head*si
        ln(x,y,cx+co*.25,cy+si*.25,c,w)
        shape([(u,v),(cx-head*.41*si,cy+head*.41*co),(cx+head*.41*si,cy-head*.41*co)],c)
    def arc(x,y,r,a,b):
        return [(x+r*cos(radians(q)),y-r*sin(radians(q))) for q in range(a,b+1)]
    def mark(x,y,color=white,kind='o',r=2.15):
        if kind=='o':dot(x,y,r,color,K,.52)
        if kind=='s':bar(x-r*.88,y-r*.88,1.76*r,1.76*r,color,.5)
        if kind=='d':polygon([(x-r*1.18,y),(x,y-r*1.18),(x+r*1.18,y),(x,y+r*1.18)],color,.5)
    def fmt(v):return f'{v:+.2f}'.replace('-','−')
    box(0,0,W,H,white)
    centers=[65,191.7,318.4,445.1]
    # a. Schematic. Colored segments represent three example encounters.
    panel(11,'a','DynEnzyScreen')
    subtitle_x = max(87, 18.5 + pdfmetrics.stringWidth("DynEnzyScreen", "B", 8.15) + 5)
    txt(subtitle_x,11,'MD screening of enzyme variants and substrates',7.5)
    txt(W-4,11,'4 enzymes     32 trajectories     58,119 frames',6.8,'right')
    bold(73,29,'Geometric window')
    ax,ay=41,65;bx,by=99,65;xx,xy=110,39
    shape([(bx,by)]+arc(bx,by,17,67,180),lightblue)
    track(arc(bx,by,17,67,180),K,.58)
    ln(ax,ay,bx,by,K,.92,(2.7,1.7));ln(bx,by,xx,xy,K,1.5)
    for x,y,letter,color in [(ax,ay,'A',navy),(bx,by,'B','#4d4d4d'),(xx,xy,'X',brick)]:
        dot(x,y,6.0,color,K,.46);txt(x,y+2.22,letter,6.6,'mid','B',white)
    mid(61.3,59.6,'Distance',6.55);mid(81.1,43.2,'Angle',6.55)
    mid(41,83,'Enzyme');mid(100,83,'Substrate')
    arrow(136,60,156,60)
    bold(251,29,'Frame and encounter weights')
    # The bars encode 2, 2, and 8 illustrative aligned frames, then 1/3 each.
    left=221;right=333;span=right-left
    clrs=[sky,lightgreen,coral]
    episodes=[(0,17,[4,12]),(23,40,[27,35]),(46,112,[50,55,61,65,80,86,96,108])]
    txt(left-6,45.2,'Aligned frames',6.55,'right')
    for i,(x1,x2,ticks) in enumerate(episodes):
        bar(left+x1,39,x2-x1,7,clrs[i],.35)
        for q in ticks:ln(left+q,36.7,left+q,48.2,K,.83)
    arrow(left,52,right,52,K,.46,2.7)
    for y,label,weights in [(60,'By frame',[len(z[2]) for z in episodes]),(75,'By encounter',[1,1,1])]:
        txt(left-6,y+6.45,label,6.55,'right')
        xp=left
        for q,col in zip(weights,clrs):
            w=span*q/sum(weights)
            bar(xp,y,w,8.6,col,.44);xp+=w
        assert abs(xp-right)<1e-6
    arrow(346,60,366,60)
    bold(439,29,'Electric field projection')
    ln(384,66,494,66,K,.64);ln(450,39,450,66,K,.5,(2.1,1.65))
    arrow(395,66,450,39,navy,1.42,4.8)
    arrow(395,66,450,66,brick,1.55,4.8)
    dot(395,66,3.48,navy,K,.5);dot(487,66,3.48,'#737373',K,.5)
    txt(454,42,'Field');mid(423,81,'Projection');mid(477,61,'Axis')
    # b. Original molecular renders, embedded without changing pixels.
    panel(105,'b','Reaction-specific distances and angles')
    for j,(name,x) in enumerate(zip(families,centers)):
        bold(x,119.5,name,7.65)
        stub,x0,y0,dx=[('3u7q_v70a',24,100,421),('pla2g15',43,24,385),('aox1',77,67,232),('ispetase',25,30,395)][j]
        xy=photo(stub,x-59.5,125,119,67,(x0,y0,dx))
        def lab(xx,yy,name,sz=6.35):bold(*xy(xx,yy),name,sz)
        if j==0:
            lab(117,186,'CO_{2}',6.8);lab(108,255,'Fe2')
            ln(*xy(137,248),*xy(232,233),K,.51)
        elif j==1:
            lab(167,76,'Ser165');lab(177,193,'DPG')
        elif j==2:
            lab(252,90,'ERL');lab(190,172,'Moco')
        else:
            lab(133,70,'Ser160');lab(348,218,'HEMT')
        geom=['≤ 4.50 Å      60–120°','≤ 3.50 Å      90–120°','≤ 4.00 Å      90–145°','≤ 3.50 Å      90–120°'][j]
        mid(x,203,geom,6.95)
    # c. Reproduce per-run observations, including zeros, under the same axis.
    panel(225,'c','Geometric occupancy (%)')
    bar(274,219.3,11,5.5,gray)
    txt(289,225,'Mean across runs',6.5)
    mark(359,222.5,white,'o',1.85)
    txt(365,225,'Individual run',6.5)
    if vector:
        txt(W-4,225,legend_count,6.5,'right')
    COL=[[sage,navy],[navy,sky,coral],[brick,ochre,slate],[slate,navy,ochre,purple]]
    observations=0
    for j,(cx,data) in enumerate(zip(centers,screen)):
        left=cx-32.4;right=cx+36
        top,base=236,293
        def xv(v):return left+(right-left)*v/25
        for i,(k,f) in enumerate(data):
            y=(top+base)/2+(i-(len(data)-1)/2)*[22,17,13,13][j]
            col=COL[j][i];hh=[11.2,9.7,8.5,8][j]
            if f>0:bar(left,y-hh/2,xv(f)-left,hh,col,.45)
            ln(left-2.5,y,left,y)
            txt(left-4.8,y+2.2,k,6.75,'right')
            high=max(values[j][k])
            if j!=3:txt(xv(high)+5.0,y+2.2,f'{f:.2f}',6.6)
        ln(left,top,left,base);ln(left,base,right,base)
        for val in [0,10,20]:
            ln(xv(val),base,xv(val),base+2.5)
            mid(xv(val),base+10,str(val),6.25)
        for i,(k,f) in enumerate(data):
            y=(top+base)/2+(i-(len(data)-1)/2)*[22,17,13,13][j]
            for r in values[j][k]:
                mark(xv(r),y,white,'o',1.62)
                observations+=1
        if j==3:mid((left+right)/2+2,267,'0 of 4,000 frames',6.7)
    assert observations==17
    # d. Each diagnostic has its own scale. The last chart records preparation stages.
    panel(326,'d','Sensitivity checks')
    for x,heading,unit in zip(centers,['Encounter weighting','Residue contributions','Probe position','Pose relaxation'],['V70A − DM (MV/cm)','ASH13 field (MV/cm)','ERL − ETH (MV/cm)','HEMT attack angle (°)']):
        bold(x,340,heading,7.3);mid(x,351,unit,6.72)
    for j,(vals,labels,lo,hi,ticks) in enumerate([
        (nit,['Frame','Encounter'],-2,2,[-2,0,2]),
        (pla,['Backbone','Side chain'],-6.3,0,[-6,-4,-2,0]),
        (aox,['Midpoint','Endpoint'],-1.6,.5,[-1.5,-1,-.5,0,.5]),
        (pet,['Initial','Min 1','Min 2','MD start'],60,100,[60,70,80,90,100])]):
        x=centers[j];left=x-43.5;right=x+50.5;top=363;base=418
        def ypos(v):return base-(base-top)*(v-lo)/(hi-lo)
        if j==3:box(left,top,right-left,ypos(90)-top,'#eef4f0')
        if j in (0,2,3):ln(left,ypos(90 if j==3 else 0),right,ypos(90 if j==3 else 0),dark,.55,(2.4,1.55))
        if j==1:ln(left,top,right,top)
        ln(left,top,left,base);ln(left,base,right,base)
        for n in ticks:
            y=ypos(n);ln(left-2.5,y,left,y)
            val=(f'{n:.1f}' if j==2 else str(n)).replace('-','−')
            txt(left-4.8,y+2.15,val,6.18,'right')
        xpos=[left+21.6,right-21.6] if j<3 else [left+9,left+34,left+59,right-10]
        if j==1:
            for i,v in enumerate(vals):bar(xpos[i]-11.4,top,22.8,ypos(v)-top,[brick,lightred][i],.49)
        elif j==3:
            track([(xp,ypos(v)) for xp,v in zip(xpos,vals)],purple,1.08)
        else:
            ln(xpos[0],ypos(vals[0]),xpos[1],ypos(vals[1]),dark,.98)
        for i,(xp,v,key) in enumerate(zip(xpos,vals,labels)):
            y=ypos(v)
            if j==0:mark(xp,y,[white,brick][i],['d','s'][i],2.5)
            if j==2:mark(xp,y,[brick,navy][i],['o','s'][i],2.5)
            if j==3:mark(xp,y,purple,'d',2.35)
            ty=y+(-4.8 if v>0 else 9.5)
            if j==1:ty=y+7.4
            if j==3:ty=y+(-4.8 if i in (0,3) else 8.35)
            mid(xp-(4 if j==3 and i==1 else 0),ty,f'{v:.1f}' if j==3 else fmt(v),6.55)
            ln(xp,base,xp,base+2.4)
            mid(xp,base+11.8,key,6.35 if j<3 else 6.10)
    finish()




if __name__ == "__main__":
    main()
