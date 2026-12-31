#!/usr/bin/env python3
"""
DynEnzyScreen Cross-Enzyme Comparative Benchmark Runner (Track 1)
=================================================================
Reads `configs/benchmark_v1.toml`, exports hash-verified solute topologies and
aligned NetCDF trajectories via `cpptraj` into an isolated work directory,
computes comparative static-vs-dynamic NAC + LEF + residue-decomposition
metrics via `dynenzy_amber.py`, and emits:
  - benchmark_summary.csv        (flat comparative table across all 3 enzyme families)
  - benchmark_details.json       (full per-system distributions & Top-10 LEF residues)
  - evaluation_receipt.json      (SHA-256 provenance receipt modeled on qmmm-agent v5.5p)
  - benchmark_report.md          (human-readable comparative study table)
"""
from __future__ import annotations

import argparse
import csv
import json
import pathlib
import sys
import time
import tomllib
from typing import Any, Dict, List

import numpy as np
from scipy.io import netcdf_file

import dynenzy_amber as da


def discover_trajectories(sys_cfg: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Read-only trajectory discovery respecting `complete.json` boundaries."""
    mode = sys_cfg["traj_mode"]
    entries: List[Dict[str, Any]] = []

    if mode == "explicit_files":
        for p_str in sys_cfg.get("traj_files", []):
            p = pathlib.Path(p_str)
            if p.exists():
                entries.append({"path": str(p)})
    elif mode in ("completed_segments", "completed_segments_strict"):
        require_complete_json = (mode == "completed_segments_strict")
        seen_names = set()
        for root_str in sys_cfg.get("traj_roots", []):
            root = pathlib.Path(root_str)
            if not root.exists():
                continue
            for seg_dir in sorted(root.glob("prod_*")):
                if not seg_dir.is_dir():
                    continue
                if seg_dir.name.startswith("pending_"):
                    continue
                nc = seg_dir / f"{seg_dir.name}.nc"
                cj = seg_dir / "complete.json"
                if not nc.exists():
                    continue
                if require_complete_json and not cj.exists():
                    continue
                # Avoid duplicating prod_001 if present in two roots; prefer first root
                if seg_dir.name in seen_names:
                    continue
                seen_names.add(seg_dir.name)
                entries.append({"path": str(nc)})
    else:
        raise ValueError(f"Unknown traj_mode: {mode}")

    return entries


def build_summary_rows(details: Dict[str, Any]) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    for sys_id, rec in details["systems"].items():
        if rec.get("status") != "ok":
            rows.append({
                "system_id": sys_id,
                "family": rec.get("family"),
                "variant": rec.get("variant"),
                "status": rec.get("status"),
                "error": rec.get("error", ""),
            })
            continue

        ev = rec["evaluation"]
        # Pick primary NAC channel
        ch_name, ch_val = next(iter(ev["nac_channels"].items()))
        # Pick first two LEF axes
        lef_items = list(ev["lef_axes"].items())
        ax1_name, ax1 = lef_items[0]
        ax2_name, ax2 = lef_items[1] if len(lef_items) > 1 else ("", None)

        top_pos = ax1["top_positive_residues"][0]["residue"] if ax1["top_positive_residues"] else ""
        top_neg = ax1["top_negative_residues"][0]["residue"] if ax1["top_negative_residues"] else ""
        close1 = ax1.get("close_frames_E_parallel_MV_cm") or ax1["all_frames_E_parallel_MV_cm"]
        clean1 = ax1.get("clean_frames_E_parallel_MV_cm") or ax1["all_frames_E_parallel_MV_cm"]
        clean2 = (ax2.get("clean_frames_E_parallel_MV_cm") or ax2["all_frames_E_parallel_MV_cm"]) if ax2 else None

        rows.append({
            "system_id": sys_id,
            "family": rec["family"],
            "dimension": rec["dimension"],
            "variant": rec["variant"],
            "role": rec["role"],
            "stride": rec["export"].get("default_stride"),
            "n_input_trajs": rec["export"]["n_input_trajs"],
            "n_frames": ev["n_frames"],
            "primary_channel": ch_name,
            "static_frame0_nac": ch_val["static_frame0_is_nac"],
            "dynamic_nac_pct": ch_val["nac_pct"],
            "dG_conf_kcal": ch_val["dG_conf_kcal"],
            "lef_axis1": ax1_name,
            "lef1_probe": ax1.get("probe_mode", "midpoint"),
            "lef1_static0_MVcm": ax1["static_frame0_E_parallel_MV_cm"],
            "lef1_median_MVcm": clean1["median"],
            "lef1_iqr_MVcm": clean1.get("iqr"),
            "lef1_close_median_MVcm": close1["median"],
            "lef1_close_n": close1["n"],
            "lef1_nac_median_MVcm": ax1.get("nac_frames_E_parallel_MV_cm", {}).get("median"),
            "lef1_delta_nac_med_MVcm": ax1.get("delta_E_nac_minus_non_nac_median_MV_cm"),
            "lef1_probe_collisions": ax1.get("n_probe_collision_frames", 0),
            "lef1_top_pos_res": top_pos,
            "lef1_top_neg_res": top_neg,
            "lef_axis2": ax2_name,
            "lef2_median_MVcm": clean2["median"] if clean2 else None,
            "lef2_iqr_MVcm": clean2.get("iqr") if clean2 else None,
            "status": "ok",
        })
    return rows


def write_markdown_report(rows: List[Dict[str, Any]], out_md: pathlib.Path, cfg_meta: Dict[str, Any]) -> None:
    lines = [
        f"# DynEnzyScreen Cross-Enzyme Comparative Benchmark ({cfg_meta['name']})",
        "",
        f"- Temperature: `{cfg_meta['temperature_K']} K` | Default stride: `{cfg_meta['stride']}` (overridden per system when configured)",
        "- LEF reported as collision-free **Median (IQR)** and **NAC-frame Median** (MV/cm, $\\varepsilon_{\\text{eff}}=1$), with probe-collision guard `min_probe_env_dist_A = 1.5 Å`.",
        "",
        "| Family | System | Variant | Stride | Frames | Frame-0 NAC | Dynamic NAC% | dG_conf (kcal/mol) | Axis 1 E_par Static0 / Med (IQR) / NAC-Med | Collisions | Top + / - Res | Axis 2 E_par Med (IQR) |",
        "|---|---|---|---:|---:|:---:|---:|---:|---|---:|---|---|",
    ]
    for r in rows:
        if r.get("status") != "ok":
            lines.append(f"| {r.get('family')} | {r.get('system_id')} | {r.get('variant')} | - | - | - | - | - | ERROR: {r.get('error')} | - | - | - |")
            continue
        nac_med = r["lef1_nac_median_MVcm"] if r["lef1_nac_median_MVcm"] is not None else "-"
        ax1_str = f"`{r['lef_axis1']}` ({r['lef1_probe']}): {r['lef1_static0_MVcm']} / {r['lef1_median_MVcm']} ({r['lef1_iqr_MVcm']}) / {nac_med}"
        ax2_str = f"`{r['lef_axis2']}`: {r['lef2_median_MVcm']} ({r['lef2_iqr_MVcm']})" if r.get("lef_axis2") else "-"
        dg = f"{r['dG_conf_kcal']:.2f}" if r["dG_conf_kcal"] is not None else "n.o. (0 hits)"
        lines.append(
            f"| {r['family']} | `{r['system_id']}` | {r['variant']} | {r.get('stride', '-')} | {r['n_frames']} | "
            f"{'YES' if r['static_frame0_nac'] else 'NO'} | {r['dynamic_nac_pct']:.2f}% | {dg} | "
            f"{ax1_str} | {r.get('lef1_probe_collisions', 0)} | {r['lef1_top_pos_res']} / {r['lef1_top_neg_res']} | {ax2_str} |"
        )
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description="Run DynEnzyScreen cross-enzyme comparative benchmark.")
    parser.add_argument("--config", type=pathlib.Path, default=pathlib.Path("configs/benchmark_v1.toml"))
    parser.add_argument("--work-dir", type=pathlib.Path, default=None, help="Override remote_work_root")
    parser.add_argument("--out-dir", type=pathlib.Path, default=None, help="Directory for summary outputs")
    parser.add_argument("--stride", type=int, default=None, help="Override trajectory stride")
    parser.add_argument("--systems", nargs="*", default=None, help="Subset of system IDs to run")
    parser.add_argument("--dry-run", action="store_true", help="Validate config and print planned steps only")
    parser.add_argument("--force-export", action="store_true", help="Re-run cpptraj solute export even if cached")
    parser.add_argument("--reuse-cache", action="store_true", help="Strictly reuse existing cached export_receipt.json & stripped_aligned.nc without invoking cpptraj")
    args = parser.parse_args()

    cfg_raw = args.config.read_bytes()
    cfg = tomllib.loads(cfg_raw.decode("utf-8"))
    bench = cfg["benchmark"]
    temp_k = float(bench.get("temperature_K", 310.15))
    stride = args.stride if args.stride is not None else int(bench.get("default_stride", 10))
    cpptraj_bin = pathlib.Path(bench["cpptraj_bin"])
    work_root = args.work_dir if args.work_dir is not None else pathlib.Path(bench["remote_work_root"])
    out_dir = args.out_dir if args.out_dir is not None else (work_root / "results")

    selected = cfg["systems"]
    if args.systems:
        wanted = set(args.systems)
        selected = [s for s in selected if s["id"] in wanted]
        if not selected:
            print(f"[ERROR] No systems matched: {args.systems}", file=sys.stderr)
            return 2

    if args.dry_run:
        print(f"[DRY-RUN] Config={args.config} (sha256={da.sha256_bytes(cfg_raw)[:16]}...)")
        print(f"  work_root={work_root} | out_dir={out_dir} | stride={stride} | T={temp_k} K")
        for s in selected:
            print(f"  - {s['id']} ({s['family']} / {s['dimension']}): top={s['topology']}, mode={s['traj_mode']}")
        return 0

    t_start = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)
    details: Dict[str, Any] = {
        "benchmark": {
            "name": bench["name"],
            "config_path": str(args.config.resolve()),
            "config_sha256": da.sha256_bytes(cfg_raw),
            "temperature_K": temp_k,
            "stride": stride,
        },
        "systems": {},
    }

    checks: List[Dict[str, Any]] = []
    for sys_cfg in selected:
        sid = sys_cfg["id"]
        print(f"\n=== [{sid}] {sys_cfg['family']} — {sys_cfg['variant']} ===", flush=True)
        try:
            sys_work = work_root / "exports" / sid
            receipt_cache = sys_work / "export_receipt.json"
            if args.reuse_cache and receipt_cache.exists():
                export_rec = json.loads(receipt_cache.read_text(encoding="utf-8"))
                print(
                    f"  Reusing verified cache: {export_rec['frames']} frames, {export_rec['solute_atoms']} solute atoms, "
                    f"Q={export_rec['solute_net_charge_e']} e",
                    flush=True,
                )
            else:
                top_path = pathlib.Path(sys_cfg["topology"])
                if not top_path.exists():
                    raise FileNotFoundError(f"Topology not found: {top_path}")
                trajs = discover_trajectories(sys_cfg)
                if not trajs:
                    raise FileNotFoundError(f"No trajectories discovered for {sid}")
                sys_stride = args.stride if args.stride is not None else int(sys_cfg.get("stride", stride))
                print(f"  Discovered {len(trajs)} trajectory file(s). Exporting solute (stride={sys_stride})...", flush=True)

                export_rec = da.export_solute_with_cpptraj(
                    cpptraj_bin=cpptraj_bin,
                    top_path=top_path,
                    traj_entries=trajs,
                    out_dir=sys_work,
                    anchor_mask=sys_cfg["anchor_mask"],
                    solute_mask=sys_cfg["solute_mask"],
                    align_mask=sys_cfg["align_mask"],
                    default_stride=sys_stride,
                    fixed_mask=sys_cfg.get("fixed_mask"),
                    force_rerun=args.force_export,
                )
                print(
                    f"  Export verified: {export_rec['frames']} frames, {export_rec['solute_atoms']} solute atoms, "
                    f"Q={export_rec['solute_net_charge_e']} e ({export_rec['elapsed_seconds']}s)",
                    flush=True,
                )

            dry_top = da.parse_amber_prmtop(pathlib.Path(export_rec["stripped_prmtop"]))
            with netcdf_file(export_rec["stripped_nc"], "r", mmap=False) as nc:
                xyz = np.array(nc.variables["coordinates"][:], dtype=np.float64)

            eval_res = da.evaluate_comparative_entry(dry_top, xyz, sys_cfg, temp_k=temp_k)
            details["systems"][sid] = {
                "status": "ok",
                "family": sys_cfg["family"],
                "dimension": sys_cfg["dimension"],
                "variant": sys_cfg["variant"],
                "role": sys_cfg["role"],
                "export": export_rec,
                "evaluation": eval_res,
            }
            checks.append({"system_id": sid, "status": "passed", "frames": export_rec["frames"]})
        except Exception as exc:
            print(f"  [ERROR] {sid}: {exc}", file=sys.stderr, flush=True)
            details["systems"][sid] = {
                "status": "failed",
                "family": sys_cfg["family"],
                "dimension": sys_cfg["dimension"],
                "variant": sys_cfg["variant"],
                "error": str(exc),
            }
            checks.append({"system_id": sid, "status": "failed", "error": str(exc)})

    rows = build_summary_rows(details)
    json_path = out_dir / "benchmark_details.json"
    csv_path = out_dir / "benchmark_summary.csv"
    md_path = out_dir / "benchmark_report.md"
    receipt_path = out_dir / "evaluation_receipt.json"

    json_path.write_text(json.dumps(details, indent=2), encoding="utf-8")
    if rows:
        fieldnames = list(dict.fromkeys(k for r in rows for k in r.keys()))
        with csv_path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=fieldnames)
            w.writeheader()
            w.writerows(rows)
    write_markdown_report(rows, md_path, details["benchmark"])

    # Structured evaluation receipt modeled on qmmm-agent-v5.5p/contracts/evaluation.schema.json
    artifacts = []
    for p in (json_path, csv_path, md_path):
        if p.exists():
            artifacts.append({
                "path": p.name,
                "sha256": da.sha256_file(p),
                "bytes": p.stat().st_size,
                "materialized": True,
            })
    all_ok = all(c["status"] == "passed" for c in checks)
    receipt = {
        "schema_version": 1,
        "kind": "dynenzy_comparative_evaluation",
        "config_sha256": details["benchmark"]["config_sha256"],
        "status": "passed" if all_ok else "partial_or_failed",
        "scope": bench["name"],
        "elapsed_seconds": int(round(time.time() - t_start)),
        "checks": checks,
        "artifacts": artifacts,
    }
    receipt_path.write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    print(f"\n[DONE] Outputs written to {out_dir} (status={receipt['status']})", flush=True)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
