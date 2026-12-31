#!/usr/bin/env python3
"""Offline DynEnzyScreen checks and rebuilds, using a disposable paper workspace."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parent
ARCHIVED = "provenance/905e425/reproduce_all_audits.py"
P2 = Path("results/phase2_audits")
FIG = Path("manuscript/figures/nature_edition")
SUB = Path("manuscript/acs_catalysis_submission")
SI = Path("manuscript/SI_Tables_and_Provenance.md")
TOC = "TOC_Graphic_ACSCatalysis"
PICTURES = [f"fig{i}_nature.png" for i in [1,2,3,4,5,6,"S1"]]
DOCS = ["DynEnzyScreen_ACSCatalysis_Manuscript.docx", "DynEnzyScreen_ACSCatalysis_SI.docx",
        "Cover_Letter_ACSCatalysis.docx"]


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def read(p):
    return p.read_text(encoding="utf-8-sig")


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def say(s):
    print(s, flush=True)


def call(work, script, *args):
    env = dict(os.environ, PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg",
               MPLCONFIGDIR=str(work / ".mpl"), PYTHONHASHSEED="0")
    result = subprocess.run([sys.executable, "-B", script, *map(str,args)], cwd=work,
                            env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, encoding="utf-8", errors="replace")
    if result.returncode:
        raise RuntimeError(f"{script} failed:\n{result.stdout[-4000:]}")
    return result.stdout


def stage(work, author):
    # Never copy a whole checkout: .git, unrelated data, and previous outputs must not enter the build.
    tracked=json.loads(read(ROOT/"provenance/inputs.json"))
    for name, sha in tracked.items():
        src=ROOT/name
        check(src.is_file() and digest(src)==sha, f"Missing or changed release input: {name}")
        target=work/("reproduce_all_audits.py" if name==ARCHIVED else name)
        target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(src,target)
    expected=json.loads(read(ROOT/"provenance/table_s6.json"))
    check(len(expected)==34,"Expected 34 local Table S6 entries")
    lines=read(work/SI).splitlines()
    for name, sha in expected.items():
        check(digest(work/name)==sha and any(f"`{name}`" in s and sha in s for s in lines),
              f"Table S6 mismatch: {name}")
    say("[PASS] 34/34 Table S6 source hashes. Six upstream digests have no local raw files.")
    if author:
        for key in ("build_acs_docx_package.py","manuscript/DynEnzyScreen_Manuscript_Draft_v2.md",
                    "manuscript/acs_catalysis_submission/Cover_Letter_ACSCatalysis.md"):
            target=work/key
            target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(author/key,target)


def verify_numbers(folder):
    def table(name):
        with (folder/(name+".csv")).open(encoding="utf8",newline="") as f:
            return list(csv.DictReader(f))
    def summary(rows,mode=""):
        vals=[(float(q[mode+"frame"]),float(q[mode+"bout"])) for q in rows]
        valid=[(a,b) for a,b in vals if math.isfinite(a) and math.isfinite(b)]
        return {"all":len(vals),"defined":len(valid),"lower":sum(b<a for a,b in valid),
                "negative_endpoint":sum(b<0 for a,b in valid),"reversed":sum(a*b<0 for a,b in valid)}
    rows=table("grid")
    def select(label,default=False):
        return [q for q in rows if q["sample"]==label and
                (not default or (float(q["gap_ns"])==0.5 and float(q["R_A"])==4.5))]
    def values(row):
        return [float(row[k]) for k in ("frame","bout","pooled_frame","pooled_bout")]
    def close(actual,expected,tag,tolerance=0.000001):
        check(len(actual)==len(expected) and all(abs(u-v)<tolerance for u,v in zip(actual,expected)),
              f"{tag}: {actual}, expected {expected}")
    stats={}
    for name,expected in [("selected",[1.215513622,-1.038754003,2.473468416,-2.468262163]),
                          ("additional",[-1.869615522,-0.774221409,1.546661452,1.128424577]),
                          ("expanded",[0.317532571,-1.048716087,2.352432419,-1.224515188])]:
        point=select(name,True)
        check(len(point)==1, name)
        stats[name]=values(point[0])
        close(stats[name],expected,name)
    subs=table("subsets")
    check(len({(r["V"],r["DM"]) for r in subs})==40,"Subset identifiers")
    check(len({(r["V"],r["DM"],r["R_A"],r["gap_ns"]) for r in rows})==816,"Grid identifiers")
    for key,group,prefix,expected in [
        ("selected_loo",select("omit_one_each",True),"",(9,9,9,5,1)),
        ("pooled_loo",select("omit_one_each",True),"pooled_",(9,9,8,6,3)),
        ("three_per_variant",subs,"",(40,40,40,29,9)),
        ("grid_selected",select("selected"),"",(68,68,68,48,44)),
        ("grid_expanded",select("expanded"),"",(68,60,59,52,40)),
        ("grid_loo",select("omit_one_each"),"",(612,612,600,318,50))]:
        stats[key]=summary(group,prefix)
        check(tuple(stats[key].values())==expected,f"Unexpected {key} statistics: {stats[key]}")
    check(summary(select("selected"),"pooled_")["reversed"]==59,"Pooled grid")
    close(values(next(b for b in table("boundary") if float(b["gap_ns"])==0.5)),
          [-1.021292,-2.430995,-1.276820,-3.008955],"Boundary exclusion")
    counts={q["run"]:int(q["hits"]) for q in table("pla_geometry") if float(q["high_closed_A"])==3.5}
    check(counts=={"PLA2G15_DPG_md1":404,"PLA2G15_R22_md1":131,"PLA2G15_B23_md1":103,
                   "PLA2G15_B23_md2":0},"PLA2G15 hits")
    stats["pla_hits"]=counts
    mid={q["variant"]:q for q in table("duration") if float(q["gap_ns"])==0.5}
    for k,n,m in [("V70A",263,17),("DM",253,117)]:
        check((int(mid[k]["hits"]),int(mid[k]["bouts"]))==(n,m),"Hit and encounter totals")
    check(len(table("shell_decomposition"))==12 and len(table("radial_splits"))==126,"Missing shells")
    stats["default_columns"]=["frame","bout","pooled_frame","pooled_bout"]
    say("[PASS] Table 1, 40 subsets, 68 settings, 612 omissions, boundaries, PLA2G15")
    return stats


def science(work, result):
    p=work/P2
    call(work,"scripts/export_group_b_per_frame_npz.py","--verify-local")
    call(work,"scripts/run_round3_audits.py","--data-dir",P2,"--out",result/"round3.json")
    derived=json.loads(read(result/"round3.json"))
    for name,total,full,pair in (("Group_A_n11",78732,34.11,80.56),("Group_B_n12",531441,33.40,86.56)):
        row=derived["exhaustive_resampling"][name]
        check((row["total_combinations"],row["full_4way_pct"],row["dm_gt_wt_pct"])==(total,full,pair),
              f"Unexpected resampling results in {name}")
    check(derived["group_b_per_frame_npz_recomputation"]["totals_bouts"]==
          {"DM":160,"WT":57,"V70A":38,"H195Q":22},"Total bout count mismatch")
    call(work,"scripts/orientation_audit.py","--out-dir",result/"orientation")
    for name in ["outer_shell.csv","radial_bins.csv"]:
        check(read(p/name)==read(result/"orientation"/name),f"Orientation table mismatch: {name}")
    call(work,"scripts/array_checks.py",".",result/"statistics")
    report=verify_numbers(result/"statistics")
    # Compare regenerated data with immutable receipts. Windows and Linux use different newlines.
    ref=work/"results/benchmark_v1_1/ablation_summary.json"
    other=json.loads(read(ref))
    old_bytes=ref.read_bytes()
    call(work,"analyze_ablation_metrics.py")
    recalc=json.loads(read(ref))
    def eq(x,y):
        if isinstance(x,dict):
            return x.keys()==y.keys() and all(eq(x[k],y[k]) for k in x)
        if isinstance(x,list):
            return len(x)==len(y) and all(eq(a,b) for a,b in zip(x,y))
        if isinstance(x,float):
            return math.isclose(x,y,rel_tol=1e-10,abs_tol=1e-10) or (math.isnan(x) and math.isnan(y))
        return x==y
    check(eq(other,recalc),"Rebuilt ablation summary disagrees with the archive")
    shutil.copyfile(ref,result/"ablation_summary.json")
    # Keep the archived bytes (including CRLF) for the S6 digests printed by the SI builder.
    ref.write_bytes(old_bytes)
    previous=read(work/SI)
    out=result/"diagnostics"
    call(work,"build_si_tables.py","--diagnostics",out)
    checks={}
    for name,n in [("pla_encounters",16),("shell_scan",28),("final_contact",2),
                   ("pet_angle",9),("budget_folds",30),("budget_summary",16)]:
        with (out/(name+".csv")).open(encoding="utf-8") as stream:
            checks[name]=list(csv.DictReader(stream))
        check(len(checks[name])==n, f"Unexpected number of rows in {name}")
    pla={r["run"]:[int(r[k]) for k in ("hits","bouts","largest")]
         for r in checks["pla_encounters"] if float(r["gap_ns"])==0.5}
    check(pla=={"DPG_md1":[404,2,403],"R22_md1":[131,6,94],"B23_md1":[103,1,103],
               "B23_md2":[0,0,0]}, "PLA2G15 contacts")
    report["pla_hits_contacts_largest"]=pla
    report["fixed_budget"]={}
    for r in checks["budget_summary"]:
        if r["scope"]!="equal_variants":
            continue
        key=r["cohort"]+"_"+r["budget"]
        vals=[float(r["w1_"+k]) for k in ("frames","runs","shells","bouts")]
        refvals={"selected_6":[6.480514,6.026142,5.811709,5.956265],
                 "selected_12":[6.392681,5.934047,5.732803,5.909124],
                 "expanded_6":[5.086316,5.039561,4.915288,4.908942],
                 "expanded_12":[4.952561,4.910386,4.811666,4.774612]}[key]
        check(all(abs(a-b)<=1.1e-6 for a,b in zip(vals,refvals)),key)
        check(int(r["lower_w1_than_shells"])==(2 if key.startswith("selected") else 4), key)
        check(float(r["mean_bouts_bouts"])>float(r["mean_bouts_shells"]),key)
        report["fixed_budget"][key]=vals
    check(len(report["fixed_budget"])==4,"Missing fixed-budget results")
    say("[PASS] Tables S7-S9 and Table 3, including all 30 held-out run / budget pairs")
    check(read(work/SI)==previous,"The regenerated SI table text differs from the reference.")
    shutil.copyfile(work/SI,result/SI.name)
    say("[PASS] Rebuilt orientation CSVs, ablation summary and SI tables match archived values")
    return report


def images(work,result,exact):
    from PIL import Image
    for script in ("scripts/rebuild_figure1.py","scripts/rebuild_fig25.py",
                   "scripts/build_nature_figures_suite.py","plot_acs_toc_graphic.py"):
        call(work,script)
    call(work,"scripts/plot_shell_scan.py",result/"diagnostics/shell_scan.csv",FIG/"figS2_nature.png")
    compare=json.loads(read(ROOT/"provenance/render_references.json"))
    check(len(compare)==10,"Incomplete rendering reference list")
    status={}
    for key,sha in compare.items():
        f=work/key
        with Image.open(f) as im:
            im.load()
            if key.startswith(str(SUB.as_posix())):
                check(im.size==(975,525) and all(abs(n-300)<0.1 for n in im.info["dpi"]),"TOC dimensions")
            else:
                check(min(im.size)>800, f"Figure dimensions: {f.name}")
        status[f.name]=digest(f)==sha
        target=result/"figures"/f.name
        target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(f,target)
    with Image.open(work/SUB/(TOC+".png")) as a, Image.open(work/SUB/(TOC+".tif")) as b:
        check(a.convert("RGB").tobytes()==b.convert("RGB").tobytes(),"TOC formats differ")
    say(f"[PASS] All figures rendered. {sum(status.values())}/{len(status)} exact reference files.")
    if not all(status.values()):
        say("Rendering differences: "+", ".join(k for k,v in status.items() if not v))
        check(not exact,"Exact mode requires the reference rendering environment.")
    return status


def documents(work,result,author,strict,exact):
    call(work,"build_acs_docx_package.py")
    opts=["--strict-no-placeholders"] if strict else []
    call(work,"reproduce_all_audits.py","--verify-only",*opts)
    reference=json.loads(read(author/"word_reference.json"))
    out=result/"author_only"
    out.mkdir()
    report={}
    for i,name in enumerate(DOCS):
        path=work/SUB/name
        expected=[work/FIG/f for f in PICTURES[:6]]+[work/SUB/(TOC+".png")] if i==0 else (
            [work/FIG/PICTURES[-1],work/FIG/"figS2_nature.png"] if i==1 else [])
        with zipfile.ZipFile(path) as z:
            check(z.testzip() is None, name+" ZIP integrity")
            media=[z.read(k) for k in sorted(z.namelist()) if k.startswith("word/media/")]
            check(media==[f.read_bytes() for f in expected], name+" figure sequence")
            blobs={k:hashlib.sha256(z.read(k)).hexdigest() for k in z.namelist()}
            report[name]=[k for k in sorted(set(reference[name])|set(blobs)) if blobs.get(k)!=reference[name].get(k)]
            check(not exact or not report[name],f"Word part differences: {report[name]}")
        shutil.copyfile(path,out/name)
    say(f"[PASS] Three Word packages, all embedded images, {sum(not v for v in report.values())}/3 exact by OOXML parts.")
    return report


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    mode=ap.add_mutually_exclusive_group()
    mode.add_argument("--rebuild",action="store_true",help="Write recomputed statistics, tables and illustrations")
    mode.add_argument("--verify-only",action="store_true",help="Recompute checks in a temporary folder (default)")
    mode.add_argument("--print-hpc-commands",action="store_true",help="Show archived upstream commands only")
    ap.add_argument("--strict-no-placeholders",action="store_true",help="Also check the three author documents, if supplied")
    ap.add_argument("--author-inputs",type=Path,help="Optional local-only source directory for the three Word documents")
    ap.add_argument("--output",type=Path,help="New output directory, default reproduced/ then reproduced-2/ etc.")
    ap.add_argument("--exact",action="store_true",help="Require matching rendering hashes and, if provided, all Word parts")
    args=ap.parse_args()
    if not __debug__:
        ap.error("Run without -O, since the original numerical routines use assertions")
    if args.print_hpc_commands:
        print(call(ROOT,ARCHIVED,"--print-hpc-commands"))
        return
    if args.output and not args.rebuild:
        ap.error("--output requires --rebuild")
    dest=args.output or Path("reproduced")
    if args.rebuild and not args.output:
        i=1
        while dest.exists():
            i+=1
            dest=Path(f"reproduced-{i}")
    if args.rebuild:
        check(not dest.exists(),f"Choose a new output directory: {dest}")
    with tempfile.TemporaryDirectory(prefix="dynenzy_") as folder:
        work=Path(folder)
        out=work/"output"
        out.mkdir()
        stage(work,args.author_inputs)
        report=science(work,out)
        if args.rebuild or args.exact or args.author_inputs:
            report["reference_images"]=images(work,out,args.exact)
        if args.author_inputs:
            report["different_word_parts"]=documents(work,out,args.author_inputs,args.strict_no_placeholders,args.exact)
        elif args.strict_no_placeholders:
            say("[SKIP] No private author sources supplied. No submission document checks were performed.")
        if args.rebuild:
            report["output_sha256"]={p.relative_to(out).as_posix():digest(p) for p in sorted(out.rglob("*")) if p.is_file()}
            (out/"verification.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
            shutil.copytree(out,dest)
            say(f"Outputs: {dest.resolve()}")
        say("[PASS] Offline replay from archived data. No raw molecular dynamics was run.")

if __name__=="__main__":
    main()
