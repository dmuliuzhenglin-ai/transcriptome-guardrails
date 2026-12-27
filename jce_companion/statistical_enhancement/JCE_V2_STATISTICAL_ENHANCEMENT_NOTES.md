# JCE v2 三项统计补强说明（2026-12-27）

本说明对应审稿前自查中列出的三项更强分析。所有结果由本目录脚本在本机生成，随机种子固定；150 个管道仍是确定性算法网格，不是独立研究，因此下列 P 值与区间均为描述性/校准性证据，不构成独立样本推断。

## 1. 表达丰度 / 检测概率匹配的置换零模型

- 脚本：`jce_v2_expression_matched_null.py`
- 输出：
  - `jce_v2_expression_matched_overlap.csv`（210 个 same-dataset 管道–列表对，逐对分层期望与 Monte Carlo P）
  - `jce_v2_expression_matched_summary.csv`
  - `jce_v2_expression_matched_by_block.csv`
  - `jce_v2_expression_matched_metadata.json`
- 种子 `2026122702`，每对 `10,000` 次分层超几何抽样。

### 背景口径（重要）

| 数据集 | 平台 | 平台映射 symbol 全集 | 解析表达矩阵中的 symbol | 未进入表达矩阵的检测/过滤层 |
|---|---|---:|---:|---:|
| GSE32534 | GPL570 | 21,467 | 21,467 | 0 |
| GSE16969 | GPL570 | 21,467 | 21,467 | 0 |
| GSE143272 | GPL10558 | 31,416 | 10,556 | 20,860 |

GSE143272 原始系列说明明确记载：作者按“至少 50% 芯片中 detection P<0.05”把 47,231 个探针过滤到 13,165 行，并做了 SNM 校正。因此“未出现在解析矩阵”的基因被单列为检测/过滤层（stratum = -1），而不是当作随机缺失；已检测基因再按平均表达分 10 个十分位层。每层内分别匹配 DEG 与已发表列表的层内边际，再求和。

- 用表达背景重算的 210 个 overlap 与冻结 `overlap_long.csv` **完全一致（210/210，差值 0）**，验证了 symbol 映射。
- L1（同数据集、同对比）48 个非空比较：观察重叠中位 **84.5**；平台均匀期望 **5.66**；仅检测基因背景期望 **10.50**；检测+表达分层期望 **12.27**；分层零分布 97.5 分位中位 18.5。
- 48 对中 **30 对**分层 Monte Carlo 上尾 P<0.05，全部来自 Sun/C2（30/30）；Yang/C3 为 **0/18**。
- 全部 158 个非空 same-dataset 比较：观察中位 3.0、分层期望 0.81，46/158 的 P<0.05。

与第一轮 `jce_random_overlap_summary.csv` 中“L1 非空中位期望 5.56、42/48 解析超几何 P<0.05”的关系：5.56 与本版 5.66 同为**平台均匀**口径，微小差异来自 symbol 大写/去空与平台 unique 集合清洗；正文统一表述为约 5.6。5.56/42 是未匹配表达且使用解析超几何尾概率的较弱零模型；12.27/30 是匹配检测与丰度边际、并使用离散 Monte Carlo 零分布后的更保守结果。两者回答不同零假设，不应混用为同一估计。

**仍未匹配**：效应方向、通路共调控、已发表列表的阈值与筛选过程、各引擎内部过滤历史。因此该模型只排除“单纯高表达/易检测基因更容易重叠”这一解释。

## 2. 不依赖 FC/FDR 阈值的排序型分析

- R 全排名脚本：`jce_v2_full_rankings.R`（R 4.4.3；复用 `04_build_150.R` 的分组与 limma/edgeR/DESeq2 拟合，每个 contrast×engine 只拟合一次，导出全基因结果，不做 FC/FDR 筛选）。
- Python 汇总：`jce_v2_rank_concordance.py`
- 输出：
  - `jce_v2_rank_engine_concordance.csv`
  - `jce_v2_rank_list_enrichment.csv`
  - `jce_v2_rank_direction_yang.csv`
  - `jce_v2_rank_summary.json`
  - `full_rankings/`（15 个 probe 级 CSV，约 50 MB；因体积不打入轻量补充包，可由 R 脚本一键再生成）

### 结果

- 15 个 contrast×engine 配对的全基因 log2FC Spearman 相关中位 **ρ=0.983**，符号一致率中位 **95.9%**。分对比中位 ρ：C1 0.753、C2 0.949、C3 0.989、C4 0.989、C5 0.983（小样本 C1 最低）。
- 已发表列表对连续 |logFC| 排名的富集 AUC：
  - Sun/C2：limma 0.930、edgeR 0.965、DESeq2 0.969（144–145 个可评估基因）。
  - Yang/C3：0.537、0.544、0.543（33/40 个基因可评估），渐近 MWU P≈0.19–0.23。
  - Yang 连续方向（列表自带 log2FC）：C3 Spearman 0.166/0.188/0.188，符号一致 51.5%/54.5%/54.5%，精确二项 P=1.00/0.73/0.73。
  - Zhang 列表仅 9 个可评估基因，在 C3/C4 为弱至中等富集（AUC≈0.67–0.73），C5 不显著；因 n=9 仅作描述。
- C4/C5 中 Yang 同样无富集且方向一致率≤48.5%。

解释：阈值后 DEG 列表的零重叠与全基因排序高度相关可以同时存在——阈值/筛选造成“悬崖式”列表发散；但 Yang/C3 在去掉 pipeline 阈值、改用连续排名和连续方向后仍不一致，说明该对比的差异不能完全归因于 FC/FDR 截断。Mann–Whitney 与符号检验把基因视为可交换单位，而基因共表达、管道为确定性网格，故 P 值仅为描述性。edgeR `filterByExpr` 与 DESeq2 独立过滤属于表达/检测过滤，不是显著性 FC/FDR 阈值，仍保留在排名生成过程中。

## 3. GSE32534 相关系数等价检验（TOST）

- 脚本：`jce_v2_gse32534_tost.py`
- 输出：
  - `jce_v2_gse32534_partial_tost.csv`（21,467 个基因的偏 Spearman、90% Fisher 区间与两种界值分类）
  - `jce_v2_gse32534_tost_summary.json`

### 口径与限制（必须随结果一起陈述）

本机与固定提交中**未找到**旧“591/1,366 个 recurrent candidates”对应的逐基因相关系数/P 值/候选集合归档，因此**不能**把本分析宣称为对旧 1,366 候选集的精确 TOST 复现。这里采用与已验证 GSE168375 门控相同的秩残差偏相关思路，在全部可映射基因上做预先声明的**功效/等价演示**：

- n=10（5 癫痫 / 5 对照）；控制变量为固定的 10 个小胶质 marker（P2RY12、TMEM119、CX3CR1、AIF1、C1QA/B/C、TYROBP、CSF1R、ITGAM）z-score 合成的 composite。
- 估计量：控制 composite 后，诊断与基因表达的秩残差偏 Spearman 相关。
- Fisher z 区间使用 `n-3-k = 6` 的方差自由度；等价界预设 |ρ|<0.30 与 |ρ|<0.50（敏感性选择，非临床验证界值）。

### 结果

- 21,467 个基因中 **94.8%** 的名义偏相关 P>0.05。
- |ρ|<0.30：**0% 等价**、98.4% 区间跨界（不确定）、1.6% 区间完全在界外。
- |ρ|<0.50：**0% 等价**、99.5% 不确定、0.5% 完全在界外。
- 90% 区间宽度中位 **1.13**（相关系数尺度）。

结论：n=10 时“P>0.05”主要反映低功效，既不能证明无组成关联，也不能在预设界值内证明等价；这不是旧候选集的污染率估计，也不改变“不能把 10 样本演示解释为 43% 污染率”的原稿边界。

## 4. 一键复现

```powershell
$env:PYTHONIOENCODING='utf-8'
python jce_v2_expression_matched_null.py
& 'D:\R\R-4.4.3\bin\Rscript.exe' --vanilla jce_v2_full_rankings.R
python jce_v2_rank_concordance.py
python jce_v2_gse32534_tost.py
```

运行环境：Python 3（pandas/numpy/scipy）、R 4.4.3（GEOquery、Biobase、limma、edgeR、DESeq2）。R 脚本直接读取本地 GEO series matrix 且设置 `getGPL=FALSE`，平台映射使用 `audit_rebuild/output/map_GPL570.csv` 与 `map_GPL10558.csv`。

## 5. 仍未解决、需作者知悉

- 旧 GSE32534 recurrent-candidate 逐基因表与污染门选择嵌套 CV 仍未恢复；若后续从原作者邮件/旧工程或 GitHub 历史中找到候选集，应在**同一候选集**上重跑 TOST 并替换本全背景演示。
- 文献双提取、作者顺序/通讯信息、PLOS 账号状态、GitHub 新 release/Zenodo 与实际投稿仍需作者本人确认或操作。
