# Plan C 闭环代码说明（GSE32534 审计数据 × B1/B3 护栏）

## 1. 目标与定位

把护栏论文中**已验证的 B1、B3 算法**应用到审计所分析的真实数据 GSE32534
（肿瘤周边皮质 FFPE，5 癫痫 vs 5 无癫痫；25 个 leave-one-out 4v4 管线），
让"问题（审计）→ 方案（护栏）"在同一真实数据集上建立衔接。

这是 B1/B3 固定数学定义在 GSE32534 上的**新应用**，不是调用原始 B1/B3 工程
脚本——那些脚本硬编码绑定各自的数据集、路径与断言，无法直接传入外部矩阵。

## 2. 架构（R 桥接 + Python 主分析，文件桥接）

```
r_bridge/01_prepare_pipelines.R   R 4.4.3 + Bioconductor
   复用审计 71_bootstrap.R 的预处理与 25 管线逻辑，导出中间表
        ↓ CSV/TSV
python/02_closed_loop_b1_b3.py    numpy/pandas/scipy
   B1 方向解析评分 + B3 污染门控，输出结果
```

## 3. 复现步骤

```powershell
# 步骤 1：R 桥接（约 1–2 分钟）
& "D:\R\R-4.4.3\bin\Rscript.exe" ".\code\r_bridge\01_prepare_pipelines.R"

# 步骤 2：Python 闭环
python ".\code\python\02_closed_loop_b1_b3.py"
```

## 4. 输入 / 输出文件

R 桥接输出（`code/intermediate/`）：
- `probe_symbol_map.csv`：矩阵探针 → symbol（hgu133plus2.db）
- `expr_symbol.csv`：symbol 级表达矩阵（多探针映射同一 symbol 取均值）
- `pipeline_manifest.csv`：25 管线的留除样本与 DEG 计数
- `pipeline_deg/p01–p25_deg.csv`：每个管线完整 DEG 表（probe, logFC, P, sym）
- `bootstrap_summary_check.csv`：与审计 71 结果的交叉验证

Python 输出（`code/output/`）：
- `b1_pipeline_scores.csv`：25 管线 × merged/armnet 的 delta、Welch p、方向
- `b1_summary.csv`：方向翻转、显著数、方向分歧汇总
- `b3_gate.csv`：1366 个候选的门控全字段
- `closed_loop_summary.json`：闭环汇总

## 5. 关键结果（真实计算，无编造）

**数据基础可信**：R 桥接重算与审计手稿完全一致——union 7662、中位列表 1572
（1213–2987）、≥80% 稳定 444 个、全 25 次出现 261 个、稳定比例 5.8%。

**B1（方向解析）**：
- 不区分方向的 merged 评分在 25/25 管线判 down；方向解析的 armnet 在 20/25
  管线判 up；两者在 20/25（80%）管线方向系统性相反。
- 两种评分在 4v4 小样本下均无统计显著（Welch p 全部 >0.05）。
- 正确解读：分析时"是否区分方向"会系统性反转通路方向判定，证明 B1 针对的
  方向混合歧义在审计真实数据中确实存在；不是高功效效应估计。

**B3（污染门控）**：
- 1366 个反复出现的候选中 591 个被门控标记，但 79.6% 候选偏相关 p>0.05，
  高标记率主要由 n=10 偏相关功效不足驱动，**不能解读为 43% 污染率**。
- 可靠的高功效 B3 门控证据已存在于 GSE168375（n=49，完整 DESeq2 padj，
  门控排除 LPCAT2、SPP1），手稿引用该结果作为 B3 主力证据。
- B3 论文自身已界定：门控是保守的固定规则，降低部分污染暴露，但不替代
  细胞组成校正（pseudobulk 模拟门控后仍有 AUC 虚增）。

## 6. 限制（诚实披露）

1. GSE32534 仅 10 样本（4v4 管线 8 样本），Welch 与偏相关检验功效低，
   本闭环定位为方法学演示，不产生高功效效应估计。
2. B3 门控在小样本下偏保守，存在假标记（部分神经基因被标记），
   高功效结论以 GSE168375 为准。
3. 本闭环 Python 仅依赖 numpy/pandas/scipy；原始护栏 B1 vendor 另需 numba，
   但 numba 未列入原 `code_requirements.txt`，复现原始工程时需补。
