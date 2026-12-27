# Data dictionary · 数据字典

[English overview](../README.md) · [Validation code](../R/study.R) · [SHA-256 checksums](SHA256SUMS)

Both CSV files preserve the original headers, row order and content. Only the filenames have been shortened. Each file uses UTF-8, comma separators, one header row and CRLF line endings.

| File | Original export name | Records | Columns |
| :--- | :--- | ---: | ---: |
| [master.csv](master.csv) | Master Test Table for 10 Models under Three Prompt Instructions.csv | 35,250 | 19 |
| [rag.csv](rag.csv) | With and Without RAG Test Summary.csv | 3,525 | 8 |

## Master table · 主表

Each row records one response. The unique key is **`Question ID` × `Exact Model Version` × `Test Condition`**. Each question occurs 30 times. `Model Name` groups the ten versions into six families.

| Column | Meaning and values | 中文说明 |
| :--- | :--- | :--- |
| `Question ID` | Integer from 1 to 1,175, shared by both files | 两张表通用的题号 |
| `Textbook Answer` | Reference option A–D | 教材参考答案字母 |
| `Model Answer` | Selected option A–D | 模型选择的答案字母 |
| `tumor_category` | One of 14 tumor categories | 肿瘤类别 |
| `knowledge` | Biology, Evidence, Management, Staging, Technique or Toxicity | 六个知识领域之一 |
| `polarity` | `positive` or `negative` | 题目设问方向 |
| `stem_chars` | Recorded stem length in characters, 20–600 | 已记录的题干字符数 |
| `Model Name` | ChatGPT, Claude, DeepSeek, GLM, Kimi or Qwen | 模型系列，不能单独标识版本 |
| `Exact Model Version` | Version label used for pairing, see below | 配对使用的具体模型版本 |
| `B-C Consistency` | 1 if the answers in columns B and C match, 0 otherwise | 与教材答案一致记 1，否则记 0 |
| `Text Check` | `Stem and four options complete` | 题干与四个选项的完整性记录 |
| `Content Check` | `Passed` | 内容核查结果 |
| `Format Compliance` | `Compliant` | 格式合规性记录 |
| `Answer Clarity` | `Unique and clear` | 答案明确性记录 |
| `Test Condition` | `No instruction`, `Chinese instruction` or `English instruction` | 无指令、中文指令或英文指令 |
| `Reasoning Effort` | `High` | 记录的推理强度 |
| `Internet Access` | `Internet disabled`, `Internet prohibited` or `No` | 原始联网状态标签 |
| `Temperature` | 1 or 0.2 | 记录的温度参数 |
| `Test Date` | Calendar date, year/month/day | 测试日期 |

The five item attributes (reference answer, tumor category, knowledge domain, polarity and length) are consistent across all 30 responses for each question. There are 739 positive and 436 negative questions. The export contains the length of each stem and the chosen letters. The stem and option texts are omitted.

## RAG table · 检索增强测试表

The unique key is **`Question ID` × `Model Name`**. In this file, `Model Name` identifies a specific version. Each row contains three choices for one model and question.

| Column | Meaning and values | 中文说明 |
| :--- | :--- | :--- |
| `Question ID` | Same item ID as in the master table | 与主表相同的题号 |
| `Model Name` | Figure label of M05, M06 or M09 | 具体模型版本 |
| `Model Original Answer under English Instruction` | Original English-instruction choice, A–D | 主表英文指令下的原始作答 |
| `Without-RAG Model Choice` | Choice in the separate no-RAG run, A–D | 无 RAG 测试的作答 |
| `With-RAG Model Choice` | Choice in the RAG run, A–D | 有 RAG 测试的作答 |
| `Textbook Answer` | Reference option A–D | 教材参考答案字母 |
| `Consistency between With-RAG Answer and Textbook Answer` | `Consistent` or `Inconsistent` | 有 RAG 答案与教材是否一致 |
| `Consistency between Without-RAG Answer and Textbook Answer` | `Consistent` or `Inconsistent` | 无 RAG 答案与教材是否一致 |

**Pairing rule.** Select the English-instruction rows in `master.csv`. Map the two spelling variants below, then match by question ID and version. All 3,525 original English choices and reference answers match across the two exports. The original English choice differs from the separate no-RAG choice in 23 rows. Use the without-RAG and with-RAG columns for a direct retrieval comparison.

**跨表配对。** 先筛选主表的英文指令记录，按下表统一两个版本名称，再按题号和版本配对。两张表的 3,525 条英文原始作答及参考答案均一致。英文原始作答与另一次无 RAG 测试有 23 条选项不同。直接比较检索效果时使用无 RAG 和有 RAG 两列。

## Model labels · 模型编号

The labels below follow the study exports. Only M05 and M08 change spelling in memory. The files on disk remain unchanged.

| ID | Master table · 原始版本名 | Figure label · 图中版本名 | RAG |
| :--- | :--- | :--- | :---: |
| M01 | ChatGPT-6.3-Astra | ChatGPT-6.3-Astra | — |
| M02 | Claude-Opus-5.5 | Claude-Opus-5.5 | — |
| M03 | Claude-Sonnet-5.5 | Claude-Sonnet-5.5 | — |
| M04 | Claude-Haiku-5.5 | Claude-Haiku-5.5 | — |
| M05 | GPT-6.2 Astra | ChatGPT-6.2-Astra | ✓ |
| M06 | GLM-5.4 | GLM-5.4 | ✓ |
| M07 | Kimi-K-3.1-Pro | Kimi-K-3.1-Pro | — |
| M08 | ChatGPT6-Astra | ChatGPT-6-Astra | — |
| M09 | DeepSeek-V4-Pro | DeepSeek-V4-Pro | ✓ |
| M10 | Qwen4-Max | Qwen4-Max | — |

## Validation · 校验

From the repository root, run `Rscript --vanilla run.R --check`. The checker reads the pinned study exports, checks the SHA-256 values (allowing an LF-only checkout), verifies the expected combinations and recomputes answer agreement. It also checks the item attributes and cross-file matches. Any substantive CSV change stops the run.

从项目根目录运行 `Rscript --vanilla run.R --check`。脚本检查文件校验值、作答组合、题目属性和跨表匹配关系，并按答案字母重新判分。若表格软件重新保存 CSV 后校验失败，请恢复本仓库中的原始文件。
