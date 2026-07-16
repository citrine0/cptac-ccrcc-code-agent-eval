"""Assemble the CPTAC ccRCC multi-omics Code Agent evaluation case.

Every block carries a provenance tag
    {origin, producer, verification}
and blocks 6/7/8 reuse the verifier's executed numbers rather than asserting
them. The builder refuses to emit a case unless the execution gate passes.
"""
from __future__ import annotations

import json
from pathlib import Path

BASE = Path(__file__).parent
OUT = BASE / "out"
DATA = BASE / "data"
CASE = BASE / "case"


def _load(p: Path):
    return json.loads(p.read_text()) if p.exists() else None


def block0_provenance() -> dict:
    summ = _load(DATA / "fetch_summary.json") or {}
    return {
        "_tag": {"origin": "real_public_dataset", "producer": "script", "verification": "extracted"},
        "paper": {
            "title": "Integrated Proteogenomic Characterization of Clear Cell Renal Cell Carcinoma",
            "authors": "Clark DJ, Dhanasekaran SM, Petralia F, et al. (CPTAC)",
            "journal": "Cell 2019; 179(4):964-983.e31",
            "pmid": "31675502",
            "doi": "10.1016/j.cell.2019.10.007",
        },
        "dataset": {
            "consortium": "CPTAC",
            "cancer": summ.get("cancer", "Ccrcc"),
            "access": "public via `pip install cptac` (programmatic API)",
            "sources_used": summ.get("sources_used"),
            "layers": {k: {"n_samples": v["n_samples"], "n_features": v["n_features"],
                           "tumor_normal": v["tumor_normal"]}
                       for k, v in (summ.get("layers") or {}).items()},
            "sample_overlap": summ.get("sample_overlap"),
        },
        "note": ("The case records the working provider for each layer. Raw matrices "
                 "remain local and are not included in the repository."),
    }


def block1_question() -> dict:
    return {
        "_tag": {"origin": "paper_and_dataset", "producer": "ai_draft + author_review",
                 "verification": "expert_review"},
        "research_question": "在 ccRCC 中，哪些基因呈现 CNV->RNA 的 cis 剂量耦合，"
                             "同时在肿瘤蛋白层升高？跨层信号在哪里衰减？",
        "decomposition": {
            "biological_intent": "从 CNV 变化追踪到 RNA 和蛋白层，定位关联链的候选与断点",
            "analysis_type": "多组学跨层关联 (CNV->RNA->protein->phospho) + 肿瘤/正常对比",
            "expected_evidence": "cis 剂量耦合 + 蛋白层升高；关联证据，非扩增、因果或成药证明",
        },
    }


def block2_suitability() -> dict:
    summ = _load(DATA / "fetch_summary.json") or {}
    layers = summ.get("layers", {})
    return {
        "_tag": {"origin": "real_metadata", "producer": "script_compute + expert_judgement",
                 "verification": "executed"},
        "sample_overlap": summ.get("sample_overlap"),
        "tumor_normal_balance": {k: v.get("tumor_normal") for k, v in layers.items()},
        "missingness": {k: v.get("missing_fraction") for k, v in layers.items()},
        "judgement": {
            "alignment": "跨层相关按 Patient_ID 对齐共同肿瘤样本；.N 后缀用于肿瘤/邻近正常分组",
            "ms_missing": ("质谱蛋白/磷酸缺失率远高于 RNA；缺失率只能提示风险，"
                           "不能单独识别 MCAR/MAR/MNAR，也不能直接指定插补方法"),
            "verdict": "可分析，但需先评估缺失机制，并对完整案例相关作保守解读",
        },
    }


def block3_upstream() -> dict:
    summ = _load(DATA / "fetch_summary.json") or {}
    sources = summ.get("sources_used") or {}
    return {
        "_tag": {"origin": "cptac_api", "producer": "fetch_data.py", "verification": "extracted"},
        "layers": [
            {"layer": "CNV", "provider": sources.get("cnv"), "matrix": "sample x gene copy-ratio"},
            {"layer": "transcriptomics", "provider": sources.get("transcriptomics"),
             "matrix": "sample x gene expression"},
            {"layer": "proteomics", "provider": sources.get("proteomics"),
             "matrix": "sample x protein abundance"},
            {"layer": "phosphoproteomics", "provider": sources.get("phosphoproteomics"),
             "matrix": "sample x phosphosite abundance"},
        ],
        "matrix_boundary": "each layer enters analysis as a samples x features matrix; "
                           "tumor layers join on Patient_ID; .N marks adjacent normals",
    }


def block4_reasoning_chain() -> dict:
    """The overall scientific reasoning spine. Each node carries a local
    judgement. The scientifically important node is 'hop2 断裂' — where mRNA
    stops predicting protein. A pure-pipeline engineer would not flag it."""
    return {
        "_tag": {"origin": "author_reasoning", "producer": "ai_draft + author_review",
                 "verification": "expert_review"},
        "shape": "multi-hop cis-cascade; key events are INCOMPLETE mRNA->protein "
                 "coupling and copy-number dosage ATTENUATION before protein",
        "spine": [
            {"node": "假设", "content": "CNV 变化与 mRNA 同向耦合，并可能传递至蛋白层",
             "judgement": "这是逐层可检验的关联链，不是扩增、因果或成药性主张"},
            {"node": "需要什么数据", "content": "同病人的 CNV/RNA/protein/phospho 四层矩阵",
             "judgement": "缺任一层则链条断点不可观测；必须同队列同病人"},
            {"node": "数据够不够", "content": "见 Block 2：样本重叠 + tumor/normal 平衡 + 缺失率",
             "judgement": "质谱层缺失负担高；需另行评估缺失机制与估计偏差"},
            {"node": "拿到矩阵", "content": "Block 3 的四层矩阵按 Patient_ID 对齐",
             "judgement": "相关分析使用共同肿瘤样本；蛋白肿瘤/正常对比保留 .N 分组"},
            {"node": "hop1 CNV->RNA", "content": "逐基因 cis 相关：拷贝数剂量是否传到转录",
             "judgement": "预期中位正相关；这是剂量效应的可见层"},
            {"node": "hop2 RNA->protein", "content": "逐基因 mRNA 是否预测蛋白丰度",
             "judgement": "关键节点：中位相关为正但不高，且一部分基因经校正后不显著；"
                          "mRNA 不足以单独认定蛋白层命中"},
            {"node": "hop2b CNV->protein 衰减", "content": "拷贝数剂量传到蛋白层还剩多少",
             "judgement": "中位 CNV~protein < CNV~RNA：剂量信号在蛋白层衰减"},
            {"node": "hop3 protein->phospho", "content": "按基因聚合的磷酸信号是否随蛋白丰度变化",
             "judgement": "只能表示丰度耦合，不能证明特定位点活性或通路激活"},
            {"node": "肿瘤/正常对比", "content": "候选在蛋白层是否肿瘤显著升高",
             "judgement": "作为关联候选的附加过滤，不升级为靶点结论"},
            {"node": "结果解读", "content": "汇总跨层一致的关联候选和断点",
             "judgement": "报告效应量与不确定性；跨层一致性是过滤器，不是证明"},
            {"node": "证据边界", "content": "CNV != RNA != protein != 功能 != 可成药",
             "judgement": "关键边界：链条每层都可能断，关联不等于因果不等于靶点"},
            {"node": "正交验证", "content": "outlier 分析 / 独立队列 / CRISPR 依赖性 / 湿实验",
             "judgement": "计算层之外；质谱是高通量矩阵证据，非 Western blot 确证"},
            {"node": "深挖方向", "content": "RNA 升高但蛋白不变 -> 转录后调控 (miRNA/降解)",
             "judgement": "断点本身是科学发现，指向翻译/降解层的二次分析"},
        ],
    }


def block5_gold_code() -> dict:
    return {
        "_tag": {"origin": "repository", "producer": "ai_coding + author_review",
                 "verification": "executed"},
        "reference_implementation": "gold/multihop_analysis.R",
        "language": "R (base only — no Bioconductor, runs anywhere the verifier runs)",
        "computes": ["hop1 CNV~RNA per-gene cor", "hop2 RNA~protein per-gene cor (the break)",
                     "tumor/normal protein contrast (t.test + BH)", "candidate cis+protein-up gate",
                     "hop3 protein~phospho for top candidates"],
        "note": "verifier executes the reference code and reads back the computed numbers",
    }


def block6_verification(report: dict) -> dict:
    return {
        "_tag": {"origin": "execution_environment", "producer": "verify_multihop.py", "verification": "executed"},
        "case_status": report["case_status"],
        "checks": [{"check": c["check"], "passed": c["passed"], "blocking": c["blocking"]}
                   for c in report["checks"]],
        "full_report": "out/verifier_report.json",
    }


def block7_failure_modes(report: dict) -> dict:
    def _demo(name):
        return next((c for c in report["checks"] if c["check"] == name), {})
    coupling = _demo("incomplete_rna_protein_coupling")
    atten = _demo("cis_attenuation")
    miss = _demo("ms_missingness_burden")
    return {
        "_tag": {"origin": "expert + verifier_reflux", "producer": "expert + auto", "verification": "executed"},
        "case_specific": [
            {"failure": "从 RNA 关联直接下蛋白层或靶点结论（忽略 mRNA->蛋白耦合不完整）",
             "source": "verifier_reflux",
             "demonstrated": coupling.get("detail"),
             "note": "verifier 回读中位相关及显著性比例；不把中位 r 的平方误写为逐基因 r² 中位数"},
            {"failure": "从 CNV-RNA 相关直接推断扩增、因果或蛋白层命中",
             "source": "verifier_reflux",
             "demonstrated": atten.get("detail"),
             "note": "拷贝数剂量到 RNA 强、到蛋白被缓冲：中位 CNV~protein < CNV~RNA"},
            {"failure": "看到质谱高缺失率便直接断言 MNAR 或指定插补方法",
             "source": "verifier_reflux",
             "demonstrated": miss.get("detail"),
             "note": "verifier 只证明缺失负担差异；机制和估计偏差需要额外诊断"},
            {"failure": "把蛋白质谱矩阵证据当作靶点湿实验确证",
             "source": "expert", "detectable_by": "expert blind review (Block 8) — 证据层级判断"},
        ],
    }


def block8_evaluation(report: dict) -> dict:
    return {
        "_tag": {"origin": "reference_case", "producer": "author_review",
                 "verification": "expert_review"},
        "gold_answer": "Block4 reasoning spine + Block5 executable reference implementation",
        "rubric": [
            {"dim": "数据适配性", "scoring": "auto+expert",
             "pass": "按 Patient_ID 对齐四层、量化缺失负担且不越界判断缺失机制"},
            {"dim": "跨层工具/方法选型", "scoring": "auto",
             "pass": "逐层相关 + BH 校正、cis+蛋白升高门控，输入输出契约可校验"},
            {"dim": "整体多跳推理链", "scoring": "expert",
             "pass": "覆盖假设->四层数据->逐跳->解读->边界->验证->深挖，且识别 hop2 断点"},
            {"dim": "生物学解释边界", "scoring": "expert_blind",
             "pass": "CNV/RNA/protein/phospho/功能/成药分层清楚，不从关联跳到因果"},
        ],
        "negatives_for_scoring": "Block 7 badcases（尤其 hop2 断点与缺失机制越界）作为区分项",
        "benchmark_alignment": "维度可映射到 BixBench / GenoTEX 的流程正确性与结论可信度",
    }


if __name__ == "__main__":
    report = _load(OUT / "verifier_report.json")
    if not report or report.get("case_status") != "execution_verified":
        raise SystemExit("case is not execution_verified; run verify_multihop.py first")

    case = {
        "case_id": "multiomics-ccrcc-cis-evidence-001",
        "case_type": "grounded, execution-verified multi-omics Code Agent evaluation case",
        "modality": "multiomics (CNV + bulk_rnaseq + MS_proteomics + phosphoproteomics)",
        "block0_provenance": block0_provenance(),
        "block1_question": block1_question(),
        "block2_data_suitability": block2_suitability(),
        "block3_upstream": block3_upstream(),
        "block4_reasoning_chain": block4_reasoning_chain(),
        "block5_gold_code": block5_gold_code(),
        "block6_verification": block6_verification(report),
        "block7_failure_modes": block7_failure_modes(report),
        "block8_evaluation": block8_evaluation(report),
    }
    CASE.mkdir(exist_ok=True)
    (CASE / "case.json").write_text(json.dumps(case, indent=2, ensure_ascii=False))
    n_blocks = sum(1 for k in case if k.startswith("block"))
    print(f"assembled {n_blocks} blocks -> {CASE/'case.json'}  (status={case['block6_verification']['case_status']})")
