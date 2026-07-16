# CPTAC ccRCC Code Agent Eval

将真实公开的 CPTAC 肾透明细胞癌（ccRCC）四层组学数据，整理为一个可执行、带 admission gate 的 Code Agent 评测 case。

项目重点不是再做一遍常规生信分析，而是把以下内容绑定在同一个可审计工件中：

- 真实科研问题与四层数据契约；
- 可执行的 R reference pipeline；
- 运行、产物和关键数值的自动 verifier；
- 专家 rubric、failure modes 与证据边界；
- verifier 通过后才能生成的结构化 case。

数据锚点：Clark DJ et al., *Integrated Proteogenomic Characterization of Clear Cell Renal Cell Carcinoma*, Cell 2019（PMID 31675502，DOI 10.1016/j.cell.2019.10.007）。

## 评测问题

> 在 ccRCC 中，哪些基因呈现 CNV→RNA 的 cis 剂量耦合，同时在肿瘤蛋白层升高？这些信号在 RNA→protein 与 protein→phospho 环节分别有哪些证据断点？

这是一条逐层可检验的关联链，不把 CNV、RNA、蛋白、功能或成药性混为同一层证据。

```text
问题定义 → 数据适配性 → 四层矩阵对齐
  → CNV→RNA cis 耦合
  → RNA→protein 耦合与衰减
  → 肿瘤/正常蛋白对比
  → protein→phospho 丰度耦合
  → 证据边界、失败模式与后续验证
```

## 已执行结果

以下数字由 `gold/multihop_analysis.R` 在真实矩阵上计算，再由 `verify_multihop.py` 回读；不在 verifier 中硬编码。

| 检查 | ccRCC 结果 | 能支持的判断 |
|---|---:|---|
| RNA→protein 耦合 | 中位 `r=0.4462`，该中位相关对应 `r²=0.1991`；25.02% 基因经 BH 校正后不显著 | RNA 命中不能单独证明蛋白层命中 |
| cis 剂量衰减 | 中位 CNV→RNA `r=0.3033`，CNV→protein `r=0.1615`，下降 `0.1418` | CNV 剂量信号在蛋白层明显减弱 |
| 质谱缺失负担 | RNA `0%`，protein `21.17%`，phospho `67.99%` | 必须评估缺失机制；仅凭缺失率不能证明 MNAR |

这里的 `r²=0.1991` 是“中位相关系数的平方”，不是逐基因 `r²` 的中位数。`case_status=execution_verified` 只表示数据、reference code 和产物通过阻断式检查，不等价于生物学结论已经获得因果或实验验证。

已执行的小型证据保存在 [`examples/`](examples/)；原始矩阵、逐基因大表和日志不进入 Git。

## Verifier

阻断式检查：

1. 四层矩阵存在，且共同样本数满足最低要求；
2. reference R 脚本可以被 base R 解析；
3. 脚本可以执行并生成约定产物。

非阻断式数据检查：

- RNA→protein 耦合不完整；
- CNV 剂量信号在蛋白层衰减；
- 质谱层缺失负担显著高于 RNA 层。

只有阻断式检查全部通过，`build_case.py` 才生成 `case/case.json`。这些确定性检查可以作为 Code Agent 评测信号，但本项目没有实现 RL 训练环境，也没有报告任何特定目标模型的得分。

## 文件

| 路径 | 作用 |
|---|---|
| `fetch_data.py` | 通过 `cptac` Python 包获取四层矩阵，只向下游暴露形状、来源和缺失率摘要 |
| `gold/multihop_analysis.R` | base R reference implementation，执行跨层相关、蛋白差异和候选过滤 |
| `verify_multihop.py` | 执行阻断式检查和数据规律检查，输出结构化 report |
| `build_case.py` | 组装带 provenance、reasoning、failure modes 和 rubric 的 9-block case |
| `run.sh` | fetch → verify → build 的端到端入口 |
| `examples/` | 本地真实运行后保留的小型结果快照 |

## 运行

已验证环境：Python 3.12、`cptac==1.5.14`、R 4.2.1；R 代码只使用 base R。

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
bash run.sh
```

首次运行需要下载 CPTAC 数据，耗时和磁盘占用取决于网络及 `cptac` 本地缓存。项目目录中的四个 TSV 约占 195 MB，因此被 `.gitignore` 排除。

## 来源、作者边界与许可

- CPTAC 数据与论文结论属于原数据提供方和论文作者，本仓库不重新分发矩阵；使用者应遵循 CPTAC 的数据使用条款。
- `cptac` Python 包由 Payne Lab 维护并采用 Apache-2.0 许可，本仓库只调用其公开 API。
- 本项目采用 AI Coding 辅助实现：Python/R 代码由 AI Coding 起草并经过本地执行验证；case schema、评测维度、结果解释与证据边界由项目作者审阅和取舍。不将 AI 生成代码表述为纯手写。
- 本仓库原创代码和文档使用 [MIT License](LICENSE)。

## 当前边界

- 这是一个真实数据的单 case 原型，不是覆盖多个任务的 benchmark。
- 当前 verifier 验证执行契约和部分可计算规律；生物学解释仍需要专家 rubric。
- 缺失率只能提示 MNAR 风险，不能单独识别缺失机制。
- protein→phospho 使用按基因聚合的相关性，只表示丰度耦合，不能证明位点活性或通路激活。
