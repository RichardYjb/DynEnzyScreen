#!/usr/bin/env python3
"""
Render Ray-Traced Publication-Grade PyMOL Active-Site Panels for DynEnzyScreen Figure 1
with 100% Unified Periodic-Table Element Coloring Across All Four Enzyme Systems
=======================================================================================
Run with: E:\software\PyMOL2.5\python.exe -B e:\Post\DynEnzyScreen\render_fig1_pymol.py

Unified Element Palette Across (a) 3U7Q, (b) PLA2G15, (c) AOX1, and (d) IsPETase:
  - C (all carbons — residues, cofactors, substrates): `el_c`       [0.38, 0.38, 0.38] (pure neutral CPK gray)
  - N (all nitrogens):                                 `el_n`       [0.12, 0.30, 0.84] (royal blue)
  - O (all oxygens):                                   `el_o`       [0.86, 0.15, 0.15] (crimson red)
  - S (all sulfurs — FeMo-co, FES1339, Cys, Met):      `el_s`       [0.96, 0.84, 0.12] (bright yellow)
  - Fe (all irons — FeMo-co & AOX1 FES1339):           `el_fe`      [0.95, 0.50, 0.08] (bright orange)
  - Mo (all molybdenums — FeMo-co & AOX1 Moco):        `el_mo`      [0.04, 0.53, 0.62] (deep Mo-cyan)
  - P (all phosphorus — DPG & Moco):                   `el_p`       [0.65, 0.28, 0.78] (CPK violet)
  - H (displayed polar hydrogens):                     `white`      [1.00, 1.00, 1.00]
"""
from __future__ import annotations

import pathlib
import sys
import numpy as np
import pymol
from pymol import cmd

ROOT = pathlib.Path(r"E:\Post\DynEnzyScreen")
ASSETS = ROOT / "manuscript" / "figures" / "pymol_assets"
ASSETS.mkdir(parents=True, exist_ok=True)


def init_pymol_pub_style() -> None:
    cmd.reinitialize()
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("orthoscopic", 1)
    cmd.set("antialias", 2)
    cmd.set("ray_trace_mode", 1)
    cmd.set("ray_trace_gain", 0.08)
    cmd.set("ray_trace_color", "gray20")
    cmd.set("ray_shadows", 1)
    cmd.set("ambient", 0.35)
    cmd.set("direct", 0.55)
    cmd.set("spec_reflect", 0.35)
    cmd.set("spec_power", 40)
    cmd.set("depth_cue", 0)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("cartoon_transparency", 0.72)
    cmd.set("stick_radius", 0.16)
    cmd.set("stick_ball", 1)
    cmd.set("stick_ball_ratio", 1.55)
    cmd.set("sphere_scale", 0.28)
    cmd.set("dash_radius", 0.088)
    cmd.set("dash_gap", 0.24)
    cmd.set("dash_length", 0.26)
    cmd.set("dash_round_ends", 1)
    cmd.set("label_size", 0)

    # Strict global CPK element palette (100% unified by chemical element: C = pure neutral CPK gray!)
    cmd.set_color("el_c",  [0.38, 0.38, 0.38])
    cmd.set_color("el_n",  [0.12, 0.30, 0.84])
    cmd.set_color("el_o",  [0.86, 0.15, 0.15])
    cmd.set_color("el_s",  [0.96, 0.84, 0.12])
    cmd.set_color("el_fe", [0.95, 0.50, 0.08])
    cmd.set_color("el_mo", [0.04, 0.53, 0.62])
    cmd.set_color("el_p",  [0.65, 0.28, 0.78])
    # Nature-style unified dashed-line colors: crisp jet-black primary reaction coordinate, subtle gray H-bond
    cmd.set_color("dash_rxn",   [0.08, 0.08, 0.10])
    cmd.set_color("dash_hbond", [0.52, 0.56, 0.62])


def apply_strict_element_colors(sel_res: str, sel_sub: str | None = None) -> None:
    """Apply 100% unified CPK element coloring (all C = el_c gray, N = blue, O = red, S = yellow, Fe = orange, Mo = cyan)."""
    full_sel = f"({sel_res}) or ({sel_sub})" if sel_sub else f"({sel_res})"
    cmd.color("el_c",  f"({full_sel}) and elem C")
    cmd.color("el_n",  f"({full_sel}) and elem N")
    cmd.color("el_o",  f"({full_sel}) and elem O")
    cmd.color("el_s",  f"({full_sel}) and elem S")
    cmd.color("el_fe", f"({full_sel}) and elem FE")
    cmd.color("el_mo", f"({full_sel}) and elem MO")
    cmd.color("el_p",  f"({full_sel}) and elem P")
    cmd.color("white", f"({full_sel}) and elem H")


def connect_metal_cluster(obj: str, sel: str, cutoff: float = 2.60) -> None:
    """Connect inorganic metal-S / metal-C / metal-O / metal-N coordination bonds without organic 1,3-bonds."""
    model = cmd.get_model(f"({obj}) and ({sel})")
    atoms = model.atom
    coords = np.array([a.coord for a in atoms])
    n = len(atoms)
    metals = {"FE", "MO"}
    for i in range(n):
        for j in range(i + 1, n):
            ei, ej = atoms[i].symbol.upper(), atoms[j].symbol.upper()
            if not (ei in metals or ej in metals):
                continue
            if ei in metals and ej in metals:
                continue
            d = float(np.linalg.norm(coords[i] - coords[j]))
            if 1.4 < d <= cutoff:
                cmd.bond(f"({obj}) and id {atoms[i].id}", f"({obj}) and id {atoms[j].id}")


def style_femoco(obj: str, dash_color: str) -> None:
    cmd.hide("everything", obj)
    cmd.show("cartoon", f"{obj} and polymer")
    cmd.color("gray85", f"{obj} and polymer")
    cmd.set("cartoon_color", "gray85", f"{obj} and polymer")

    femoco_core = f"{obj} and resi 1005-1014+1025-1032"
    hca = f"{obj} and resi 1000"
    ligs = f"{obj} and resi 272+439 and not (name N+C+O+H+HA)"
    pos67 = f"{obj} and resi 67 and not (name N+C+O+H+HA)"
    pos192 = f"{obj} and resi 192 and not (name N+C+O+H+HA)"
    co2 = f"{obj} and resi 1041"

    connect_metal_cluster(obj, "resi 1000+1005-1014+1025-1032+272+439", cutoff=2.60)
    cmd.bond(f"{obj} and resi 1041 and name C", f"{obj} and resi 1041 and name O")
    cmd.bond(f"{obj} and resi 1041 and name C", f"{obj} and resi 1041 and name O1")

    for s in (femoco_core, hca, ligs, pos67, pos192, co2):
        cmd.show("sticks", s)
    cmd.show("spheres", f"{obj} and resi 1025-1032")
    cmd.show("spheres", f"{obj} and resi 1005")
    cmd.set("sphere_scale", 0.36, f"{obj} and resi 1025-1032")
    cmd.set("sphere_scale", 0.30, f"{obj} and resi 1005")
    cmd.set("sphere_scale", 0.32, co2)
    cmd.show("spheres", co2)
    cmd.set("stick_radius", 0.19, co2)

    # Strict unified element coloring across FeMo-co, residues, and CO2
    apply_strict_element_colors(
        f"({femoco_core}) or ({hca}) or ({ligs}) or ({pos67}) or ({pos192})",
        f"({co2}) or ({obj} and resi 1005)",
    )
    # Explicit metal/sulfur tags in case PDB element columns vary on MCPB pseudo-atoms
    cmd.color("el_fe", f"{obj} and resi 1026-1032")
    cmd.color("el_mo", f"{obj} and resi 1025")
    cmd.color("el_s",  f"{obj} and resi 1006-1014")
    cmd.color("el_c",  f"{obj} and resi 1005")

    cmd.hide("everything", f"({hca} or {ligs}) and elem H")
    cmd.hide("everything", f"({pos67} or {pos192}) and elem H and not (name HE2+HD1+HE21+HE22)")

    cmd.distance(f"d_{obj}", f"{obj} and resi 1027", f"{obj} and resi 1041 and name C")
    cmd.hide("labels", f"d_{obj}")
    cmd.color(dash_color, f"d_{obj}")


def render_3u7q_trio() -> None:
    init_pymol_pub_style()
    cmd.load(str(ASSETS / "3U7Q_WT_tilted.pdb"), "wt")
    cmd.load(str(ASSETS / "3U7Q_DM_sideon.pdb"), "dm")
    cmd.load(str(ASSETS / "3U7Q_V70A_inner.pdb"), "v70a")

    cmd.pair_fit("dm and resi 1005+1025-1032", "wt and resi 1005+1025-1032")
    cmd.pair_fit("v70a and resi 1005+1025-1032", "wt and resi 1005+1025-1032")

    style_femoco("wt", dash_color="dash_rxn")
    style_femoco("dm", dash_color="dash_rxn")
    style_femoco("v70a", dash_color="dash_rxn")

    cmd.orient("wt and (resi 1025-1032 or resi 1041 or resi 67 or resi 192)")
    cmd.turn("y", 28)
    cmd.turn("x", -18)
    cmd.turn("z", -10)
    cmd.zoom("wt and (resi 1005-1014+1025-1032+1041+67+192)", buffer=1.6)
    view = cmd.get_view()

    for name, out_name in [
        ("wt", "pymol_3u7q_wt.png"),
        ("dm", "pymol_3u7q_dm.png"),
        ("v70a", "pymol_3u7q_v70a.png"),
    ]:
        cmd.disable("all")
        cmd.enable(name)
        cmd.enable(f"d_{name}")
        cmd.set_view(view)
        cmd.ray(1200, 900)
        out_p = ASSETS / out_name
        cmd.png(str(out_p), dpi=300)
        print(f"[OK] Ray-traced {out_p}")


def render_pla2g15() -> None:
    init_pymol_pub_style()
    cmd.load(str(ASSETS / "PLA2G15_DPG_nac.pdb"), "pla")
    cmd.hide("everything", "pla")
    cmd.show("cartoon", "pla and polymer")
    cmd.color("gray85", "pla and polymer")
    cmd.set("cartoon_color", "gray85", "pla and polymer")

    triad = "pla and resi 165+327+359 and not (name N+C+O+H+HA)"
    oxy = "pla and resi 13+166 and not elem H"
    lip_vis = "pla and resi 380 and not elem H and (all within 6.5 of (pla and resi 380 and name C25))"

    cmd.show("sticks", triad)
    cmd.show("sticks", oxy)
    cmd.show("sticks", lip_vis)
    cmd.show("spheres", "pla and ((resi 165 and name OG) or (resi 380 and name C25+O10))")
    cmd.set("sphere_scale", 0.30, "pla and ((resi 165 and name OG) or (resi 380 and name C25+O10))")

    apply_strict_element_colors(f"({triad}) or ({oxy})", lip_vis)
    cmd.hide("everything", "pla and elem H")

    cmd.distance("d_att", "pla and resi 165 and name OG", "pla and resi 380 and name C25")
    cmd.distance("d_ox1", "pla and resi 13 and name N", "pla and resi 380 and name O10")
    cmd.distance("d_ox2", "pla and resi 166 and name N", "pla and resi 380 and name O10")
    for dn, col in [("d_att", "dash_rxn"), ("d_ox1", "dash_hbond"), ("d_ox2", "dash_hbond")]:
        cmd.hide("labels", dn)
        cmd.color(col, dn)
    cmd.set("dash_radius", 0.046, "d_ox1")
    cmd.set("dash_radius", 0.046, "d_ox2")
    cmd.set("dash_gap", 0.28, "d_ox1")
    cmd.set("dash_gap", 0.28, "d_ox2")

    cmd.orient(f"({triad}) or ({lip_vis}) or ({oxy} and name CA+N)")
    cmd.turn("y", 20)
    cmd.turn("x", -15)
    cmd.zoom(f"({triad}) or ({lip_vis}) or ({oxy} and name CA+N)", buffer=0.80)
    cmd.ray(1600, 960)
    out_p = ASSETS / "pymol_pla2g15.png"
    cmd.png(str(out_p), dpi=300)
    print(f"[OK] Ray-traced {out_p}")


def render_aox1() -> None:
    init_pymol_pub_style()
    cmd.load(str(ASSETS / "AOX1_ERL_tail_nac.pdb"), "aox")
    cmd.hide("everything", "aox")
    cmd.show("cartoon", "aox and resi 1-1338")
    cmd.color("gray85", "aox and resi 1-1338")
    cmd.set("cartoon_color", "gray85", "aox and resi 1-1338")

    moa = "aox and resi 2682 and not elem H"
    erl = "aox and resi 2685 and not elem H"
    clamp = "aox and resi 921+1270+808 and not (name N+C+O+H+HA)"
    fes = "aox and resi 1339"

    connect_metal_cluster("aox", "resi 1339", cutoff=2.60)
    cmd.show("sticks", moa)
    cmd.show("sticks", erl)
    cmd.show("sticks", clamp)
    cmd.show("sticks", fes)
    cmd.set("stick_radius", 0.23, f"({moa}) or ({erl}) or ({clamp}) or ({fes})")
    cmd.show("spheres", "aox and ((resi 2682 and name MO+SO+OR) or (resi 2685 and name CET+CIN) or resi 1339)")
    cmd.set("sphere_scale", 0.46, "aox and ((resi 2682 and name MO) or resi 1339)")
    cmd.set("sphere_scale", 0.36, "aox and ((resi 2682 and name SO+OR) or (resi 2685 and name CET+CIN))")

    apply_strict_element_colors(f"({moa}) or ({clamp}) or ({fes})", erl)
    cmd.color("el_mo", "aox and resi 2682 and (elem MO or name MO*)")
    cmd.color("el_fe", "aox and resi 1339 and (elem FE or name FE*)")
    cmd.color("el_s",  "aox and (resi 2682 or resi 1339) and (elem S or name S*)")
    cmd.hide("everything", f"({clamp}) and elem H")

    cmd.distance("d_aox", "aox and resi 2682 and name SO", "aox and resi 2685 and name CET")
    cmd.hide("labels", "d_aox")
    cmd.color("dash_rxn", "d_aox")
    # Camera-distance-compensated dash sizing so AOX1 dashes match 3U7Q/PLA2G15/PETase on page
    cmd.set("dash_radius", 0.125, "d_aox")
    cmd.set("dash_length", 0.36, "d_aox")
    cmd.set("dash_gap", 0.30, "d_aox")

    cmd.orient(f"({fes}) or ({moa} and name MO+SO+OR) or ({erl})")
    cmd.turn("y", -18)
    cmd.turn("x", 15)
    cmd.turn("z", 22)
    cmd.zoom(f"({fes}) or ({moa} and name MO+SO+OR+C2+C4) or ({erl})", buffer=0.65)
    cmd.ray(1600, 960)
    out_p = ASSETS / "pymol_aox1.png"
    cmd.png(str(out_p), dpi=300)
    print(f"[OK] Ray-traced {out_p}")


def render_ispetase() -> None:
    init_pymol_pub_style()
    cmd.load(str(ROOT / "external_petase" / "aligned_inputs" / "FAST_PETase_complex.pdb"), "pet")
    cmd.hide("everything", "pet")
    cmd.show("cartoon", "pet and polymer")
    cmd.color("gray85", "pet and polymer")
    cmd.set("cartoon_color", "gray85", "pet and polymer")

    triad = "pet and resi 160+206+237 and not (name N+C+O+H+HA)"
    gate = "pet and resi 87+161+185 and not (name N+C+O+H+HA)"
    hmt = "pet and resn HMT and not elem H"

    cmd.show("sticks", triad)
    cmd.show("sticks", gate)
    cmd.show("sticks", hmt)
    cmd.show("spheres", "pet and ((resi 160 and name OG) or (resn HMT and name C09+O10))")
    cmd.set("sphere_scale", 0.28, "pet and ((resi 160 and name OG) or (resn HMT and name C09+O10))")

    apply_strict_element_colors(f"({triad}) or ({gate})", hmt)
    cmd.hide("everything", "pet and elem H")

    cmd.distance("d_pet", "pet and resi 160 and name OG", "pet and resn HMT and name C09")
    cmd.hide("labels", "d_pet")
    cmd.color("dash_rxn", "d_pet")
    cmd.set("dash_radius", 0.095, "d_pet")
    cmd.set("dash_length", 0.24, "d_pet")
    cmd.set("dash_gap", 0.20, "d_pet")

    cmd.orient(f"({hmt}) or ({triad}) or ({gate})")
    cmd.turn("x", -25)
    cmd.turn("y", 15)
    cmd.zoom(f"({hmt}) or ({triad}) or ({gate})", buffer=1.05)
    cmd.ray(1600, 960)
    out_p = ASSETS / "pymol_ispetase.png"
    cmd.png(str(out_p), dpi=300)
    print(f"[OK] Ray-traced {out_p}")


def main() -> int:
    only = set(sys.argv[1:])
    pymol.finish_launching(["pymol", "-qc"])
    if not only or "3u7q" in only:
        render_3u7q_trio()
    if not only or "pla" in only:
        render_pla2g15()
    if not only or "aox" in only:
        render_aox1()
    if not only or "pet" in only:
        render_ispetase()
    cmd.quit()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
