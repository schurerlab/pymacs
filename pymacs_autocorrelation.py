"""Shared Step F: dynamics, autocorrelation, and convergence analysis.

This module deliberately consumes the CSV products of Steps C--E.  It can be
called by every analysis driver or directly (`python pymacs_autocorrelation.py`)
which makes numerical/report reruns independent of MD.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

DEFAULTS = {"autocorrelation": True, "acf_mode": "comprehensive", "acf_max_lag_ns": 50.0,
            "acf_frame_step": 1, "acf_contact_threshold": .10,
            "acf_overview_feature_limit": 25, "acf_start_ns": 0.0,
            "acf_end_ns": None, "acf_features": None, "acf_force": False, "acf_rerender": False}

def add_autocorrelation_arguments(parser: argparse.ArgumentParser) -> None:
    group = parser.add_argument_group("Step F — Dynamics, Autocorrelation & Convergence")
    group.add_argument("--autocorrelation", dest="autocorrelation", action="store_true", default=None)
    group.add_argument("--no-autocorrelation", dest="autocorrelation", action="store_false")
    group.add_argument("--acf-mode", choices=("comprehensive", "focused"), default=None)
    group.add_argument("--acf-max-lag-ns", type=float, default=None)
    group.add_argument("--acf-frame-step", type=int, default=None)
    group.add_argument("--acf-contact-threshold", type=float, default=None)
    group.add_argument("--acf-overview-feature-limit", type=int, default=None)
    group.add_argument("--acf-start-ns", type=float, default=None)
    group.add_argument("--acf-end-ns", type=float, default=None)
    group.add_argument("--acf-features", default=None, help="Comma-separated feature ids (focused mode).")
    group.add_argument("--acf-force", action="store_true", default=None)
    group.add_argument("--acf-rerender", action="store_true", default=None)

def resolve_settings(cli=None, saved=None):
    """Resolve CLI > saved `analysis` config > defaults, including old configs."""
    source = saved or {}
    nested = source.get("autocorrelation") if isinstance(source, dict) else None
    # Accept both analysis.autocorrelation: {settings} and the convenient
    # boolean form, while retaining flat legacy/advanced keys.
    saved = nested if isinstance(nested, dict) else (source.get("acf", source) if isinstance(source, dict) else {})
    result = dict(DEFAULTS)
    if isinstance(nested, bool): result["autocorrelation"] = nested
    for key in DEFAULTS:
        if key in saved and saved[key] is not None: result[key] = saved[key]
        if cli is not None and getattr(cli, key, None) is not None: result[key] = getattr(cli, key)
    if result["acf_max_lag_ns"] <= 0 or result["acf_frame_step"] < 1 or result["acf_overview_feature_limit"] < 1:
        raise ValueError("ACF max lag/overview limit must be positive and frame step must be at least one")
    if result["acf_end_ns"] is not None and result["acf_end_ns"] <= result["acf_start_ns"]:
        raise ValueError("--acf-end-ns must be greater than --acf-start-ns")
    return result

def normalized_acf(values, max_lag=None):
    x = np.asarray(values, dtype=float); x = x[np.isfinite(x)]
    if len(x) < 3 or np.ptp(x) == 0: return np.array([1.0]), 0.0, float(len(x))
    x -= x.mean(); n = len(x); limit = min(n - 1, int(max_lag or n - 1))
    acf = np.correlate(x, x, "full")[n - 1:n + limit] / np.dot(x, x)
    # Initial-positive-sequence estimator is robust for noisy finite traces.
    positive = acf[1:][acf[1:] > 0]; tau = max(.5, .5 + positive.sum())
    return acf, float(tau), float(n / max(1., 2 * tau))

def _time_column(cols):
    return next((c for c in cols if c.lower().replace("_", "") in {"time", "timens", "timeps", "frame"}), None)

def _category(path):
    name = path.name.lower()
    if "protac" in name: return "PROTAC"
    if any(x in name for x in ("interface", "chain", "bridge")): return "Interface"
    if any(x in name for x in ("ligand", "contact", "pocket")): return "Ligand"
    return "Protein"

def _load_features(root, settings):
    features = []
    for path in root.rglob("*.csv"):
        if "Autocorrelation" in path.parts or path.stat().st_size == 0: continue
        try:
            data = np.genfromtxt(path, delimiter=",", names=True, dtype=float, encoding="utf-8")
            if data.dtype.names is None: continue
            time_name = _time_column(data.dtype.names)
            time = np.asarray(data[time_name], float) if time_name else np.arange(len(data), dtype=float)
            if time_name and "ps" in time_name.lower(): time /= 1000.
            mask = np.isfinite(time) & (time >= settings["acf_start_ns"])
            if settings["acf_end_ns"] is not None: mask &= time <= settings["acf_end_ns"]
            for col in data.dtype.names:
                if col == time_name: continue
                vals = np.asarray(data[col], float)[mask][::settings["acf_frame_step"]]
                ts = time[mask][::settings["acf_frame_step"]]
                if len(vals) >= 2 and np.isfinite(vals).sum() >= 2:
                    fid = hashlib.sha1((str(path.relative_to(root))+":"+col).encode()).hexdigest()[:12]
                    features.append((fid, _category(path), f"{path.stem}: {col}", ts, vals, str(path.relative_to(root))))
        except Exception: continue
    wanted = {x.strip() for x in (settings["acf_features"] or "").split(",") if x.strip()}
    return [f for f in features if settings["acf_mode"] != "focused" or not wanted or f[0] in wanted or f[2] in wanted]

def run_autocorrelation(outdir="Analysis_Results", settings=None):
    settings = resolve_settings(saved=settings or {})
    if not settings["autocorrelation"]: return None
    root = Path(outdir); target = root / "Autocorrelation"; target.mkdir(parents=True, exist_ok=True)
    manifest_path = target / "autocorrelation_manifest.json"
    if manifest_path.exists() and not settings["acf_force"] and not settings["acf_rerender"]: return json.loads(manifest_path.read_text())
    features = _load_features(root, settings)
    rows=[]; records=[]; detail = target / "Data"; detail.mkdir(exist_ok=True)
    try:
        import matplotlib; matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception: plt = None
    for fid, cat, title, time, values, source in features:
        dt = np.median(np.diff(time)) if len(time)>1 else 1.; maxlag=max(1, int(settings["acf_max_lag_ns"]/dt)) if dt>0 else None
        acf, tau, ess = normalized_acf(values, maxlag)
        datafile = detail / (fid + ".csv")
        np.savetxt(datafile, np.column_stack((time[:len(values)], values)), delimiter=",", header="time_ns,value", comments="")
        figure = None
        if plt is not None:
            figdir=target / "figures" / cat; figdir.mkdir(parents=True, exist_ok=True); figpath=figdir/(fid+".png")
            fig, axes=plt.subplots(1,2,figsize=(9,3)); axes[0].plot(time, values, lw=.8); axes[0].set(title="Trace", xlabel="Time (ns)"); axes[1].plot(np.arange(len(acf))*dt,acf,lw=1); axes[1].axhline(0,color="k",lw=.5); axes[1].set(title="Normalized ACF",xlabel="Lag (ns)"); fig.tight_layout(); fig.savefig(figpath,dpi=140); plt.close(fig); figure=str(figpath.relative_to(root))
        rows.append({"id":fid,"category":cat,"title":title,"correlation_time_frames":tau,"effective_sample_size":ess,"n_frames":len(values),"source":source})
        records.append({"id":fid,"category":cat,"title":title,"data":str(datafile.relative_to(root)),"figure":figure,"correlation_time_frames":tau,"effective_sample_size":ess,"description":"Normalized ACF from existing Step C–E time series.","source":source,"acf":acf.tolist()})
    with gzip.open(target / "feature_timeseries.csv.gz", "wt", newline="") as fh:
        writer=csv.writer(fh); writer.writerow(("id","time_ns","value"))
        for fid,_,_,time,values,_ in features:
            writer.writerows((fid,t,v) for t,v in zip(time,values))
    for name in ("autocorrelation_summary.csv", "effective_sample_size.csv"):
        with (target/name).open("w", newline="") as fh:
            writer=csv.DictWriter(fh, fieldnames=list(rows[0]) if rows else ["id","category","title","correlation_time_frames","effective_sample_size","n_frames","source"]); writer.writeheader(); writer.writerows(rows)
    with (target / "convergence_by_window.csv").open("w", newline="") as fh:
        writer=csv.writer(fh); writer.writerow(("id","first_half_mean","second_half_mean")); writer.writerows((f[0],np.nanmean(f[4][:len(f[4])//2]),np.nanmean(f[4][len(f[4])//2:])) for f in features)
    if plt is not None and rows:
        overview = target / "figures" / "Overview"; overview.mkdir(parents=True, exist_ok=True)
        ranked = sorted(rows, key=lambda r: r["correlation_time_frames"], reverse=True)[:settings["acf_overview_feature_limit"]]
        fig, ax = plt.subplots(figsize=(8, max(3, .28 * len(ranked)))); ax.barh([r["title"][:55] for r in ranked], [r["correlation_time_frames"] for r in ranked]); ax.invert_yaxis(); ax.set_xlabel("Integrated correlation time (frames)"); fig.tight_layout(); fig.savefig(overview / "acf_rankings.png", dpi=150); plt.close(fig)
        if len(records) >= 2:
            matrix=np.array([r["acf"][:min(map(len,[x["acf"] for x in records]))] for r in records])
            fig, ax=plt.subplots(figsize=(8,max(3,.25*len(records)))); image=ax.imshow(matrix,aspect="auto",vmin=-1,vmax=1,cmap="coolwarm"); ax.set_ylabel("Feature"); ax.set_xlabel("Lag frame"); fig.colorbar(image,ax=ax,label="ACF"); fig.tight_layout(); fig.savefig(overview / "acf_heatmap.png",dpi=150); plt.close(fig)
    manifest={"schema_version":1,"created_at":datetime.now(timezone.utc).isoformat(),"resolved_settings":settings,"features":records}
    manifest_path.write_text(json.dumps(manifest, indent=2, allow_nan=False))
    (target / "run_manifest.json").write_text(json.dumps({"step":"F","resolved_settings":settings,"feature_count":len(records)},indent=2))
    return manifest

def main():
    parser=argparse.ArgumentParser(description="Rerun PyMACS Step F from existing analysis CSV files."); parser.add_argument("--outdir",default="Analysis_Results"); add_autocorrelation_arguments(parser); args=parser.parse_args();
    result=run_autocorrelation(args.outdir, resolve_settings(args)); print("Step F complete:" if result else "Step F disabled", args.outdir)
if __name__ == "__main__": main()
