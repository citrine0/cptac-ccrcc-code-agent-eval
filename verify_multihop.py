"""Execution verifier for the CPTAC ccRCC multi-hop evaluation case.

Every check returns
    {check, blocking, passed, detail, log/interpretation}
and the run is execution-verified only if no blocking check fails.

Blocking (the case cannot be trusted without these):
  1. data_fetch      four CPTAC layers present + a non-trivial common sample set
  2. gold_syntax     gold/multihop_analysis.R parses under stock R
  3. analysis_runs   the gold script executes and emits its result CSVs

Non-blocking data checks grounded on the real matrices:
  4. incomplete_rna_protein_coupling  median RNA~protein r is modest and a real
                             fraction of genes are not significantly coupled
  5. cis_attenuation         copy-number dosage propagates to RNA but is buffered
                             before protein: median CNV~protein < median CNV~RNA,
                             which flags attenuation at the cohort level
  6. ms_missingness_burden   proteomics/phospho missingness is much higher than
                             RNA missingness; the mechanism needs separate study

No number in this file is hard-coded from expectation: every demonstrated value
is read back from what the gold script actually computed on the real matrices.
"""
from __future__ import annotations

import csv
import json
import subprocess
from pathlib import Path

BASE = Path(__file__).parent
DATA = BASE / "data"
OUT = BASE / "out"
GOLD = BASE / "gold"

LAYERS = ["cnv", "transcriptomics", "proteomics", "phosphoproteomics"]


def _run(cmd: list[str], timeout: int = 900) -> tuple[bool, str]:
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, cwd=BASE)
        return p.returncode == 0, (p.stdout + p.stderr).strip()
    except Exception as e:  # noqa: BLE001
        return False, f"{type(e).__name__}: {e}"


def _read_csv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open() as f:
        return list(csv.DictReader(f))


def _last_line(log: str) -> str:
    return log.splitlines()[-1] if log else ""


# ---- blocking checks -------------------------------------------------------
def check_data_fetch() -> dict:
    summary_path = DATA / "fetch_summary.json"
    tsvs = {l: (DATA / f"{l}.tsv").exists() for l in LAYERS}
    common = None
    if summary_path.exists():
        s = json.loads(summary_path.read_text())
        common = s.get("sample_overlap", {}).get("n_common_all_four_layers")
    passed = all(tsvs.values()) and summary_path.exists() and (common or 0) >= 20
    return {"check": "data_fetch", "blocking": True, "passed": passed,
            "detail": f"layers present={tsvs}, common_samples={common}",
            "log": "" if passed else "run fetch_data.py first"}


def check_gold_syntax() -> dict:
    gold = GOLD / "multihop_analysis.R"
    ok, log = _run(["Rscript", "-e", f'invisible(parse("{gold.as_posix()}")); cat("parse OK")'], timeout=60)
    return {"check": "gold_syntax", "blocking": True, "passed": ok and "parse OK" in log,
            "detail": "gold multi-hop R script parses under stock R (no Bioconductor needed)",
            "log": _last_line(log)}


def check_analysis_runs() -> dict:
    ok, log = _run(["Rscript", "gold/multihop_analysis.R"])
    produced = [f for f in ["hop_correlations.csv", "decoupling_summary.csv",
                            "cis_protein_candidates.csv"] if (OUT / f).exists()]
    passed = ok and len(produced) == 3
    return {"check": "analysis_runs", "blocking": True, "passed": passed,
            "detail": f"gold script executed, produced {produced}",
            "log": _last_line(log)}


# ---- non-blocking demonstrations (grounded on real numbers) ----------------
def check_incomplete_coupling() -> dict:
    """Quantify cohort-level coupling and the fraction of genes whose
    RNA-protein correlation is not significant after BH correction."""
    rows = _read_csv(OUT / "decoupling_summary.csv")
    if not rows:
        return {"check": "incomplete_rna_protein_coupling", "blocking": False, "passed": False,
                "detail": "decoupling_summary.csv missing (analysis did not run)"}
    d = rows[0]
    rna_pro = float(d["median_rna_pro_r"])
    r2 = float(d["squared_median_rna_pro_r"])
    not_sig = float(d["frac_rna_pro_not_sig"])
    var_unexplained = round(1 - r2, 4)
    # regularity: even at the median, mRNA explains a minority of protein variance,
    # and a non-trivial share of genes are not significantly coupled at all.
    demonstrated = r2 < 0.5 and not_sig > 0.05
    return {"check": "incomplete_rna_protein_coupling", "blocking": False, "passed": demonstrated,
            "detail": {"median_rna_pro_r": rna_pro,
                       "squared_median_rna_pro_r": r2,
                       "one_minus_squared_median_r": var_unexplained,
                       "frac_genes_not_significantly_coupled": not_sig,
                       "n_genes": int(float(d["n_genes"]))},
            "interpretation": (
                f"On real CPTAC ccRCC: median RNA~protein r={rna_pro}; squaring that "
                f"median gives {r2} (this is not the median per-gene r-squared). "
                f"Also, {int(not_sig*100)}% of genes are not significantly coupled "
                f"after BH correction. An RNA-level hit therefore needs protein-level "
                f"confirmation.")}


def check_cis_attenuation() -> dict:
    """Copy-number dosage propagates strongly to mRNA but is BUFFERED before
    protein: median CNV~protein < median CNV~RNA. This check does not determine
    whether an individual gene is amplified or causal."""
    rows = _read_csv(OUT / "decoupling_summary.csv")
    if not rows:
        return {"check": "cis_attenuation", "blocking": False, "passed": False,
                "detail": "decoupling_summary.csv missing"}
    d = rows[0]
    cnv_rna = float(d["median_cnv_rna_r"])
    cnv_pro = float(d["median_cnv_pro_r"])
    drop = float(d["attenuation_cnv_drop"])
    attenuates = cnv_pro < cnv_rna
    return {"check": "cis_attenuation", "blocking": False, "passed": attenuates,
            "detail": {"median_cnv_rna_r": cnv_rna, "median_cnv_pro_r": cnv_pro,
                       "attenuation_drop": drop},
            "interpretation": (
                f"Copy-number dosage attenuates along CNV -> protein: median CNV~RNA "
                f"r={cnv_rna} but median CNV~protein r={cnv_pro} (drop={drop}). Dosage "
                f"shows up in mRNA yet is buffered before protein. This is a cohort-level "
                f"association pattern, not evidence that an individual gene is amplified "
                f"or causal.")}


def check_ms_missingness() -> dict:
    summary_path = DATA / "fetch_summary.json"
    if not summary_path.exists():
        return {"check": "ms_missingness_burden", "blocking": False, "passed": False,
                "detail": "fetch_summary.json missing"}
    s = json.loads(summary_path.read_text())
    layers = s.get("layers", {})
    rna_miss = layers.get("transcriptomics", {}).get("missing_fraction", 0) or 0
    pro_miss = layers.get("proteomics", {}).get("missing_fraction", 0) or 0
    ph_miss = layers.get("phosphoproteomics", {}).get("missing_fraction", 0) or 0
    # This check quantifies missingness burden only. Missing fractions alone do
    # not identify the missingness mechanism (MCAR/MAR/MNAR).
    demonstrated = ph_miss > pro_miss >= rna_miss and ph_miss > 0.1
    return {"check": "ms_missingness_burden", "blocking": False, "passed": demonstrated,
            "detail": {"rna_missing": rna_miss, "protein_missing": pro_miss,
                       "phospho_missing": ph_miss},
            "interpretation": (
                f"Missingness RNA={rna_miss} < protein={pro_miss} < phospho={ph_miss}. "
                f"The high MS-layer burden requires an explicit missingness analysis "
                f"before complete-case estimates are trusted. These rates alone do not "
                f"prove an MNAR mechanism or justify a particular imputation method.")}


def main() -> int:
    OUT.mkdir(exist_ok=True)
    checks = [
        check_data_fetch(),
        check_gold_syntax(),
        check_analysis_runs(),
        check_incomplete_coupling(),
        check_cis_attenuation(),
        check_ms_missingness(),
    ]
    blocking_failed = [c for c in checks if c["blocking"] and not c["passed"]]
    status = "execution_verified" if not blocking_failed else "rejected"

    report = {"case_status": status, "checks": checks,
              "gate_note": ("case is admitted only if status == execution_verified; "
                            "this certifies execution, not biological truth")}
    (OUT / "verifier_report.json").write_text(json.dumps(report, indent=2, ensure_ascii=False))

    print(f"\n{'='*64}\nCPTAC ccRCC VERIFIER -> case_status = {status.upper()}\n{'='*64}")
    for c in checks:
        mark = "PASS" if c["passed"] else ("FAIL" if c["blocking"] else "warn")
        tag = "" if c["blocking"] else " (non-blocking demo)"
        print(f"  [{mark}] {c['check']}{tag}")
        det = c["detail"]
        if isinstance(det, dict):
            for k, v in det.items():
                print(f"         {k:20s}: {v}")
        else:
            print(f"         {det}")
        if "interpretation" in c:
            print(f"         => {c['interpretation']}")
    print(f"{'='*64}")
    print("case admission:", "ADMITTED" if status == "execution_verified" else "BLOCKED")
    return 0 if status == "execution_verified" else 1


if __name__ == "__main__":
    raise SystemExit(main())
