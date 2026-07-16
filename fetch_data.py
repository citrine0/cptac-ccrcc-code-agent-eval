"""Fetch CPTAC clear cell renal cell carcinoma (ccRCC) matrices.

Pulls four aligned layers for the SAME patients so the
CNV -> RNA -> protein -> phospho reasoning chain is anchored on real data.

Source choice is empirical: the preferred providers below were exercised with
`cptac==1.5.14`, with fallbacks retained for package/data-source variability.
    CNV=washu, transcriptomics=bcm, proteomics=umich, phosphoproteomics=umich

Design rules that make this safe to run inside an agent loop:
  * The large matrices are written to data/*.tsv and NEVER printed / returned.
  * Only a small data/fetch_summary.json (shapes, overlap, missingness) is
    emitted for downstream reasoning — the matrices stay on disk.
  * Idempotent & resumable: if all TSVs + summary already exist, exit fast.
Requires: cptac==1.5.14 (see requirements.txt)
"""
from __future__ import annotations

import json
import sys
from importlib.metadata import version
from pathlib import Path

BASE = Path(__file__).parent
DATA = BASE / "data"

CANCER = "Ccrcc"         # clear cell renal cell carcinoma (VHL/3p-loss, HIF axis)
LAYERS = {"cnv": "get_CNV", "transcriptomics": "get_transcriptomics",
          "proteomics": "get_proteomics", "phosphoproteomics": "get_phosphoproteomics"}
# per-layer source preference order (empirically verified working first)
SOURCES = {
    "cnv": ["washu", "bcm"],
    "transcriptomics": ["bcm", "washu", "broad"],
    "proteomics": ["umich", "bcm"],
    "phosphoproteomics": ["umich", "bcm"],
}


def _tsv_path(layer: str) -> Path:
    return DATA / f"{layer}.tsv"


def _flatten_columns(df):
    """Phospho columns arrive as a (gene, site, ...) MultiIndex; join to a str
    so the on-disk TSV has a single stable header row."""
    import pandas as pd  # local import: only needed when actually fetching

    if isinstance(df.columns, pd.MultiIndex):
        df = df.copy()
        df.columns = ["|".join(str(x) for x in tup) for tup in df.columns]
    return df


def _tumor_normal_counts(df) -> dict:
    """cptac indexes normal samples with a '.N' suffix on the Patient_ID."""
    idx = [str(i) for i in df.index]
    normal = sum(1 for i in idx if i.endswith(".N"))
    return {"tumor": len(idx) - normal, "normal": normal}


def fetch() -> None:
    DATA.mkdir(exist_ok=True)
    summary_path = DATA / "fetch_summary.json"

    have_all = summary_path.exists() and all(_tsv_path(l).exists() for l in LAYERS)
    if have_all:
        summary = json.loads(summary_path.read_text())
        if "cptac_package_version" not in summary:
            summary["cptac_package_version"] = version("cptac")
            summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False))
        print("[fetch] cache hit: all layers + summary present, skipping download")
        return

    import cptac  # heavy import kept inside the function
    import pandas as pd
    previous_summary = {}
    if summary_path.exists():
        previous_summary = json.loads(summary_path.read_text())
    previous_sources = previous_summary.get("sources_used", {})

    print(f"[fetch] loading CPTAC {CANCER} ...", flush=True)
    ds = getattr(cptac, CANCER)()

    frames = {}
    used_sources = {}
    for layer, getter in LAYERS.items():
        tsv = _tsv_path(layer)
        if tsv.exists():
            print(f"[fetch] {layer}: cached -> {tsv.name}", flush=True)
            frames[layer] = pd.read_csv(tsv, sep="\t", index_col=0, low_memory=False)
            used_sources[layer] = previous_sources.get(layer, "cached_unknown")
            continue
        # try sources in preference order; cptac has source-specific packaging bugs
        last_err = None
        for src in SOURCES[layer]:
            try:
                print(f"[fetch] {layer}: {getter}(source={src}, tissue_type='both') ...", flush=True)
                df = getattr(ds, getter)(source=src, tissue_type="both")
                df = _flatten_columns(df)
                df.to_csv(tsv, sep="\t")
                frames[layer] = df
                used_sources[layer] = src
                print(f"[fetch] {layer}: wrote {df.shape[0]} samples x {df.shape[1]} features (source={src})", flush=True)
                break
            except Exception as e:  # noqa: BLE001 -- try the next source
                last_err = f"{src}: {type(e).__name__}: {str(e)[:80]}"
                print(f"[fetch] {layer}: source {src} unavailable ({last_err})", flush=True)
        if layer not in frames:
            raise RuntimeError(f"no working source for {layer}; last error = {last_err}")

    # ---- small summary only (matrices stay on disk) ----
    index_sets = {l: set(str(i) for i in frames[l].index) for l in frames}
    overlap_all = set.intersection(*index_sets.values()) if index_sets else set()

    summary = {
        "cancer": CANCER,
        "cptac_package_version": version("cptac"),
        "sources_used": used_sources,
        "layers": {},
        "sample_overlap": {
            "n_common_all_four_layers": len(overlap_all),
            "per_layer_samples": {l: len(s) for l, s in index_sets.items()},
        },
        "note": "matrices in data/*.tsv are NOT loaded into agent context; only shapes/missingness summarized here",
    }
    for layer, df in frames.items():
        cells = df.shape[0] * df.shape[1]
        n_missing = int(df.isna().sum().sum())
        summary["layers"][layer] = {
            "n_samples": int(df.shape[0]),
            "n_features": int(df.shape[1]),
            "tumor_normal": _tumor_normal_counts(df),
            "missing_fraction": round(n_missing / cells, 4) if cells else None,
        }

    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False))
    print(f"[fetch] wrote summary -> {summary_path}")
    print(f"[fetch] common samples across all 4 layers: {len(overlap_all)}")


if __name__ == "__main__":
    try:
        fetch()
    except Exception as e:  # noqa: BLE001
        print(f"[fetch] ERROR: {type(e).__name__}: {e}", file=sys.stderr)
        raise
