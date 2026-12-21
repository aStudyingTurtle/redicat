# REDICAT 全流程：`redicat_bench_2611` 与 `slam`

本文按当前代码核对两个项目实际怎样调用 REDICAT 0.4.3，重点回答四件事：

1. 全流程有哪些步骤，先后关系是什么；
2. 每一步吃什么输入、产出什么；
3. 每一步实际做了什么、不做什么；
4. 两个项目同名步骤的差别在哪里。

范围以当前活动链路为准：

- benchmark 看 `benchmark_2610` 的活动方案 `RB2610.434.v9`；
- slam 看 `starsolo_run`、`gse155726/starsolo_run` 和 `pathway_lit_analysis` 三层；
- REDICAT 0.4.2、旧 V4/V3 方案、停用的 A1/A3/SPLASH 不再展开。

> 命令里的 `redicat` 都指 0.4.3。脚本中保留了不同日期的绝对路径；本文用相对项目根目录的路径说明结构。

---

## 1. 一页总览

### 1.1 公共数据流

```text
FASTQ / SRA
   │  STARsolo（只有 slam 做这一步）
   ▼
坐标排序 BAM + CB/UB 标签 + filtered barcodes
   │
   ├──────────────► redicat bulk BAM
   │                     │
   │                     ▼
   │              bulk.tsv.gz（全 BAM 候选位点，不是编辑 call）
   │                     │
   │                     ├─ 与 BED 求交 → whitelist（CHR/POS，带表头）
   │                     │
   └──► redicat bam2mtx ◄┘
         输入：BAM + bulk.tsv.gz + barcodes
         输出：cell × site 的碱基计数 H5AD（+ skipped_sites）
                   │
                   ▼
        redicat call ◄── 参考 FASTA + whitelist + --editingtype
         输入：bam2mtx 的 H5AD（完整矩阵）
         输出：call H5AD；位点 flag、ref/alt/others/coverage、逐细胞 scEI
```

三个容易混淆的点：

- `bulk` 产出的是**候选位点**，不是编辑位点判定。
- `bam2mtx` 产出的是**逐细胞碱基计数矩阵**，不是编辑分数。
- `call` 才按编辑类型和阈值给出 `is_editing_site`、`filter_pass`、等位基因计数和 `scEI = alt / (ref + alt)`。

### 1.2 两个项目的定位差异

| 维度 | `redicat_bench_2611` | `slam` |
|---|---|---|
| 目的 | 受控 benchmark：性能和准确性测量、固定输入与参数 | 生物学分析：区域/通路层面的编辑信号 |
| 起点 | 已准备好的 BAM、barcodes、FASTA、BED | 从 SRA/FASTQ 做 STARsolo，得 BAM 和 barcodes 后再跑 REDICAT |
| 版本 | 固定 0.4.3，0.4.2 已退役 | 包装到 benchmark 树中的 0.4.3 |
| 主线命令 | 取决于路线：只 `bulk`；`bulk→过滤→bam2mtx`；或完整 `bulk→bam2mtx→call` | 固定基础链路 `bulk→bam2mtx`，再按区域做多种 `call` |
| `bam2mtx` 的 bulk 输入 | 完整原生 bulk，或 benchmark 自定义过滤后的 bulk | 完整原生 bulk，不过滤 |
| `call` | 准确性和生物学路线使用；性能矩阵路线不用 | 区域分析的核心步骤 |
| 参数 | 显式冻结 bulk/matrix/call 参数 | 基础步骤大多用 REDICAT 默认值；call 显式给 FASTA、whitelist、editingtype、线程 |
| 主要产物 | 候选位点、计数矩阵、call/索引及其校验证据 | 每样本 bulk/H5AD，随后 AG/CT 的区域 call H5AD 和下游统计 |

---

## 2. REDICAT 原生三个子命令

依据：`redicat_bench_2611/software/src/redicat-user/redicat/docs/cli.md`，以及 `benchmark_2610/rb2610/adapters/redicat.py`。

### 2.1 `bulk`：候选位点发现

```bash
redicat bulk input.bam --output bulk.tsv.gz --threads T
```

- **输入**：坐标排序且带索引的 BAM；不需要 FASTA，不需要 barcodes。
- **做什么**：沿 BAM 做 pileup，按深度、碱基组成和 `editing-threshold` 等条件筛出“有多个碱基支持”的候选位置，并记录各碱基计数及插入、删除、跳过等信息。
- **输出**：gzip TSV，列包括 `CHR/POS/DEPTH/A/C/G/T/N/INS/DEL/REF_SKIP/FAIL/NEAR_MAX_DEPTH`。坐标默认 1-based。
- **不代表什么**：候选位点不是编辑 call，不区分 A→G 还是 C→T，也不做 SNP 数据库过滤。

主要默认值：`--threads 10`、`--min-baseq 30`、`--mapquality 255`、`--min-depth 5`、`--max-depth 10000`、`--editing-threshold 10000`、`--max-n-fraction 10`、`--chunksize 500000`。

### 2.2 `bam2mtx`：逐细胞位点计数

```bash
redicat bam2mtx \
  --bam input.bam \
  --barcodes barcodes.tsv.gz \
  --tsv bulk.tsv.gz \
  --output base_counts.h5ad \
  --threads T
```

- **输入**：
  - 坐标排序、带索引的 BAM，read 上要有 `CB`（cell barcode）和 `UB`（UMI）标签；
  - barcode 白名单（每行一个；条目和 read 标签都在第一个 `-` 处截断）；
  - `bulk` 输出的 1-based `CHR/POS` 清单（或兼容表头）。
- **做什么**：只在这些候选位置上，按 `(cell, UMI)` 在单个位点内做去重，统计每个 cell 在该位点的 ref/alt 等碱基支持，写出稀疏 cell × site H5AD。默认非链特异计数，`--stranded` 才按比对反向标志分链。
- **输出**：`base_counts.h5ad`，以及 `<output_stem>_skipped_sites.txt`（达到/超过深度上限而跳过的位点）。
- **不做什么**：不调用编辑类型，不给 scEI，不决定哪些位点最终是编辑位点。

使用 `--tsv` 时是复用外部清单。`--max-depth` 默认 `65536`，`--min-mapq 255`、`--min-baseq 30`、`--cb-tag CB`、`--umi-tag UB`、`--chunksize 100000`、`--chunk-size-max-depth 2`；不传 `--stranded` 时为非链特异。

> 不使用 `--tsv` 而用内部两遍模式时，第一遍深度上限为 10000，第二遍 `--max-depth` 默认 65536；本文两条实际链路都使用了 `--tsv`。

### 2.3 `call`：位点判定与逐细胞 scEI

```bash
redicat call \
  --input base_counts.h5ad \
  --fa reference.fa \
  --site-white-list whitelist.tsv.gz \
  --editingtype ag \
  --output editing_calls.h5ad \
  --threads T
```

- **输入**：
  - `bam2mtx` 得到的完整计数 H5AD；
  - 与 BAM 同一基因组构建的参考 FASTA（需要 `.fai`）；
  - 带表头的 whitelist，前两列为染色体和 1-based 位置，后续列忽略；
  - 编辑类型：`ag/ac/at/ca/cg/ct`。A→I 对应 `ag`，C→U 对应 `ct`。
- **做什么**：对矩阵中的位点按参考碱基、目标编辑类型、覆盖度、alt/ref/other 比例和链兼容性分类；whitelist 与编辑类型共同限制最终保留的位点。
- **输出**：call H5AD。位点上有 `is_editing_site`、`filter_pass` 等 flag；有 `ref/alt/others/coverage` 层；逐细胞有 ref/alt/others 汇总和 `scEI = alt / (ref + alt)`。分母为 0 时保留 `NaN`。0.4.3 的指标名是 `scEI`；旧 0.4.2 的 `CEI` 命名已随版本退役，不在本文当前链路中。
- **边界**：
  - whitelist 只作用于 `call`，**不会**先裁剪 `bam2mtx` 的矩阵；
  - 默认阈值：`--min-coverage 2`、`--min-edited-threshold 0.001`、`--min-ref-threshold 0.001`、`--max-other-threshold 0.1`；
  - `--max-memory-gb` 只是记录预算，不是硬内存上限。

---

## 3. `redicat_bench_2611` 怎样运行 REDICAT

### 3.1 入口和运行框架

- 活动任务由 `benchmark_2610/rb2610/design.py` 生成，清单在 `benchmark_2610/plans/active-434-v9/tasks.jsonl`。
- 执行器加载 `benchmark_2610/rb2610/adapters/redicat.py` 的 `run(ctx, runner)`。适配器不自己写临时脚本，而是组装 argv，通过 runner 作为 native 进程逐个启动 REDICAT。
- 二进制默认是 `software/redicat/0.4.3/bin/redicat`，运行时核对 `--version`；带 `0.4.2` 的路径会被直接拒绝。
- 每个任务使用新的 `attempt_dir`，输出只允许落在该 attempt 的 `redicat/` 下；不复用历史科学输出。
- 每次原生命令都记录 argv、环境、参数清单、stdout/stderr 诊断和返回码，并在适配器层检查版本、BAM contig 范围、矩阵轴/跳过位点、参数是否被改动等。

活动 v9 清单中有 121 个 REDICAT 任务：性能 88（单细胞矩阵 44、伪批量矩阵 44）、准确性 3、生物学 30。它们归为下面四种执行形态。

### 3.2 输入清单

| 输入 | 用途 | 校验/说明 |
|---|---|---|
| `input.bam` + `.bai` | `bulk`、`bam2mtx` | 必须坐标排序且有可读索引；按 `contigs` 核对全 BAM 不混入未准入 contig |
| barcodes | `bam2mtx --barcodes` | 每行一个 barcode；决定矩阵的 cell 轴 |
| 参考 FASTA + `.fai` | `call --fa` | 参考碱基、坐标和 BAM 必须同一构建 |
| 区域 BED | 为 `Alu_AG`、`Cyto_AG` 等区域 query 生成 whitelist | 只作用于 call；Genome query 没有 BED 时使用全部准入候选 |
| `queries` | 决定 call 的 `editingtype` 和 whitelist 范围 | 默认发现路线是 6 个 `Genome_*`；索引路线是 `Alu_AG` |
| `contigs` | 准入染色体集合 | 默认 chr1–22、X、Y、M；越界输入直接失败，不裁剪 |
| `threads` / `profile` | 控制并发和固定参数 | 参数必须与冻结值一致，未知或无效旋钮直接拒绝 |

### 3.3 四种实际执行形态

#### A. 准确性任务（A2，3 个任务）

- **配置**：`case=D1`、无自定义 `pipeline`、单细胞、W2，一次 bulk/bam2mtx 构建后对 8 个 query 依次 call：
  `Genome_AG/AC/AT/CA/CG/CT`，以及区域 query `Alu_AG`、`Cyto_AG`。
- **命令链**：

```text
redicat bulk BAM ...
  → redicat bam2mtx --bam BAM --tsv bulk.tsv.gz --barcodes ...
      → redicat call --input base_counts.h5ad --fa FASTA \
           --site-white-list <每个query的whitelist> --editingtype <query类型> ...
```

- **whitelist**：每个 query 从原始 bulk 候选坐标投影；Genome query 不设 BED，区域 query 取与 BED 的交集。whitelist 不改变 bam2mtx 的输入。
- **产物**：原生 bulk、矩阵、每个 query 的 `native_call.h5ad`、`calls.tsv.gz`、`indices.tsv.gz`。准确性评估在适配器之外对照注入真值进行。

#### B. 性能：单细胞计数矩阵（D1 / `redicat_sc`，44 个任务）

- **配置**：`pipeline=pseudobulk_then_singlecell_matrix`、W2、单细胞；虽然任务带有 6 个 `Genome_*` query，但该形态**不运行任何 `redicat call`**。
- **命令链**：

```text
redicat bulk BAM ...
  → benchmark 过滤：保留 n_alt >= 2 且 DEPTH < 10000 的候选行
      → redicat bam2mtx --bam BAM --tsv filtered_bulk.tsv.gz --barcodes ... ...
```

- **过滤规则**（在 `filter_bulk_by_edited_site` 中实现，不是 REDICAT 功能）：
  - 从 FASTA 取位点参考碱基，`n_alt = A+C+G+T - 参考碱基`；
  - 参考碱基不在 A/C/G/T 中则跳过，不猜；
  - `n_alt < 2` 或 `DEPTH >= 10000` 的行不进入矩阵轴；
  - 保留原生表头和原始行文本；被排除的位点不补 0。
- **产物**：原始 `bulk.tsv.gz`、过滤后的 `filtered_bulk.tsv.gz`、`base_counts.h5ad`、跳过位点及相关对账 JSON。这里的矩阵是计数，不是编辑 call。

#### C. 性能：伪批量矩阵（D1 / `redicat_bulk`，44 个任务）

- **配置**：`pipeline=pseudobulk_matrix_only`、W2。
- **命令链**：只跑 `redicat bulk`；然后仅在需要时生成一个按 `DEPTH < 10000` 的查看视图；**不跑 `bam2mtx`，也不跑 `call`**。
- **与 B 的区别**：不做 `n_alt >= 2` 过滤，不需要参考碱基；如果原生 bulk 中没有 `DEPTH >= 10000` 的行，就直接保留未修改的原生 bulk。
- **产物**：未修改的 `bulk.tsv.gz`，必要时有 `pseudobulk_depth_filtered_bulk.tsv.gz`，以及位点级伪批量端点。

#### D. 生物学：原生 Alu scEI（I1，30 个任务）

- **配置**：`case=I1`、无自定义 `pipeline`、单细胞；唯一 query 是 `Alu_AG`，附带 Alu BED。24 个 PBMC 输入 + 6 个 natural 输入，线程 20。
- **命令链**：

```text
redicat bulk BAM ...
  → 从原始 bulk 取候选坐标与 Alu BED 交集，写 whitelist
  → redicat bam2mtx --bam BAM --tsv bulk.tsv.gz --barcodes ...
  → redicat call --input base_counts.h5ad --fa FASTA \
       --site-white-list whitelist.tsv.gz --editingtype ag ...
```

- **关键点**：`bam2mtx` 吃完整 bulk；BED 只生成 call 的 whitelist。`cell_editing_index=AluEditingIndex` 是任务标签，实际计算是 REDICAT 原生的逐细胞 `scEI`（候选 Alu_AG 位点上的编辑比例），不是 RNAEditingIndexer 的 AEI 公式。
- **产物**：逐细胞 `indices.tsv.gz`（保留原生 cell ID、顺序、`scEI`，不把缺失补 0）、`calls.tsv.gz`（`is_editing_site & filter_pass` 的位点级结果，不是逐细胞 call）和原始 call H5AD。

### 3.4 benchmark 显式固定的参数

| 阶段 | 实际参数 |
|---|---|
| `bulk` | `--min-baseq 30 --mapquality 255 --min-depth 5 --max-depth 10000 --editing-threshold 10000 --max-n-fraction 10 --chunksize 500000 --threads T` |
| `bam2mtx` | `--min-baseq 30 --min-mapq 255 --max-depth 10000 --chunksize 100000 --chunk-size-max-depth 2 --cb-tag CB --umi-tag UB --threads T`；`profile.stranded` 默认为 false，为 true 才追加 `--stranded` |
| `call` | `--min-coverage 2 --min-edited-threshold 0.001 --min-ref-threshold 0.001 --max-other-threshold 0.1 --threads T` |

此外：

- 线程环境变量 `RAYON_NUM_THREADS`、`POLARS_MAX_THREADS`、`OMP_NUM_THREADS`、`OPENBLAS_NUM_THREADS` 设置为 T，`RUST_LOG=info`。
- 该流程不接受 `call_max_memory_gb` 配置，因为它不能限制实际内存占用。
- `bulk_max_depth` 和 `matrix_max_depth` 都是 10000，但含义不同：bulk 的 `--max-depth` 是候选发现时的 pileup 深度上限，矩阵的 `--max-depth` 决定哪些位点被 `bam2mtx` 跳过。自定义矩阵路线还额外把 `DEPTH >= 10000` 的行直接排除在矩阵轴之外。

### 3.5 输出与验证边界

适配器统一保留原始原生文件，并在 `validation.json` 中记录：

- 版本、BAM 范围证明、实际 argv/环境参数；
- 原生日志中的错误/警告诊断、线程数观测；
- bulk chunk 计数和“矩阵轴 + skipped sites = 候选位点”的对账；
- 解码出的 `site_call_flags`（`is_editing_site & filter_pass`）与 `native_indices`（原生 `scEI`、支持度、`NaN`/缺失状态）。

一个明确的保留项：`native_traversal_complete_proven=false`。适配器可以对账日志、矩阵和跳过位点，但不能证明原生 bulk 在单个位点内部的 pileup 完全无遗漏；这部分不被当作已验证的科学完整性。

---

## 4. `slam` 怎样运行 REDICAT

### 4.1 二进制和项目结构

`slam/*/bin/redicat` 是薄包装脚本，核心内容是：

```bash
export LD_LIBRARY_PATH="<redicat_bench_2611>/software/envs/redicat-build/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
exec "<redicat_bench_2611>/software/redicat/0.4.3/bin/redicat" "$@"
```

也就是复用 benchmark 树里编译的 0.4.3 二进制和运行库。不同子项目包装脚本中的日期前缀不同（如 `/scratch/2026-12-04`、`/scratch/2026-12-11`、`/work/med-lijx/scratch`），说明它们依赖当时的目录快照，不是互相独立的 REDICAT 安装。Snakemake 里写的是 `redicat ...`，实际解析依赖运行时 PATH。

Slam 的数据流分三层：

1. **STARsolo 层**：读 FASTQ/SRA，产出 BAM、CB/UB 和 filtered barcodes；
2. **REDICAT 基础层**：每个样本一次 `bulk`、一次 `bam2mtx`，得到 base H5AD；
3. **REDICAT 区域 call 层**：用基础 bulk 和 BED 生成 whitelist，在已有 H5AD 上按 AG 或 CT 调 `call`；再往下才是统计/绘图。

### 4.2 上游：STARsolo 提供什么

初始数据的 `slam/pipeline.sh` 负责把 SRA 下载并转成 FASTQ；两套 `starsolo_run` 再用 `scripts/starsolo_10x_auto.sh` 对每个样本跑 STARsolo。

- **输入**：双端 FASTQ（10x 文库）、GRCh38 STAR 索引、genes GTF、10x barcode 白名单。
- **关键动作**：自动识别 10x 化学版本和链方向；用 `--soloType CB_UMI_Simple`、`--soloCellFilter EmptyDrops_CR`、`--soloFeatures Gene GeneFull Velocyto SJ` 做定量；最终命令输出 `CB UB` 等 SAM 标签；用 `samtools index` 建 BAM 索引。
- **给 REDICAT 的产物**：
  - `{sample}/Aligned.sortedByCoord.out.bam` 和 `.bai`；
  - `{sample}/output/GeneFull/filtered/barcodes.tsv.gz`：STARsolo 判定为 cell 的 barcode 集合，也是 REDICAT 矩阵的细胞轴。

两套数据：

| 目录 | 样本 | 说明 |
|---|---|---|
| `slam/starsolo_run` | GSM8339160–62、GSM9302162–63，共 5 个 | 初始 STARsolo 与区域分析；其中 GSM8339160 后来被用作背景样本 |
| `slam/gse155726/starsolo_run` | GSM4711280–84，共 5 个 | GSE155726 STAMP 数据；GEO 的处理后 edits 表**不是** REDICAT 输入，REDICAT 用的是 STARsolo BAM、barcodes 和 bulk |

上游是 REDICAT 的前置条件，但不属于 REDICAT 本体：REDICAT 只要求有一个坐标排序、带 CB/UB 的 BAM 和 barcode 白名单。

### 4.3 公共基础链路：`bulk` 和 `bam2mtx`

对每个样本，两套运行日志（`starsolo_run/redicat_snakemake.log` 和 `gse155726/starsolo_run/redicat_snakemake.log`）显示基础规则依次跑两条命令；`gse155726/starsolo_run/redicat_local.smk` 保留了对应的规则定义：

```bash
# 1. 候选位点
redicat bulk {sample}/Aligned.sortedByCoord.out.bam \
  --threads 20 \
  -o redicat_out/{sample}.redicat_bulk.tsv.gz

# 2. 逐细胞计数矩阵
redicat bam2mtx \
  --bam {sample}/Aligned.sortedByCoord.out.bam \
  --threads 20 \
  --barcodes {sample}/output/GeneFull/filtered/barcodes.tsv.gz \
  --tsv redicat_out/{sample}.redicat_bulk.tsv.gz \
  --output redicat_out/{sample}.redicat.h5ad \
  --chunksize 50000
```

`bulk` 只显式指定线程和输入输出；`bam2mtx` 再加 `--chunksize 50000`，其余全部用 0.4.3 默认值：

- `bulk`：默认深度、碱基质量、mapping quality、候选富集阈值；
- `bam2mtx`：默认 `--min-baseq 30 --min-mapq 255`、`CB/UB`、非链特异；因为传入 `--tsv`，深度上限采用该模式默认的 `65536`。

因此 slam 的矩阵输入是**未经改写的完整原生 bulk TSV**。其 `redicat_skipped_sites.txt` 记录的是达到该矩阵深度上限（默认 65536）的位点，不是 10000；这一点与 benchmark 显式设置 `matrix_max_depth=10000` 不同。

每个样本的产物：

| 文件 | 含义 |
|---|---|
| `redicat_out/{sample}.redicat_bulk.tsv.gz` | 全 BAM 候选位点及深度/碱基计数 |
| `redicat_out/{sample}.redicat.h5ad` | cell（STARsolo filtered barcodes）× 候选位点的稀疏碱基计数矩阵 |
| `redicat_out/{sample}.redicat_skipped_sites.txt` | 超过矩阵深度上限而跳过的位点 |
| `redicat_summary.tsv` | 每样本 bulk 和 H5AD 是否存在的检查表 |

`slam` 中**没有**把 `bam2mtx` 结果直接当作编辑分数；真正的编辑判定全部在后面的区域 `call` 里完成。

### 4.4 区域 `call` 的共同模式

所有区域分析都复用上面的 `redicat_out/*.redicat.h5ad` 和 `*.redicat_bulk.tsv.gz`，不重跑 bulk/bam2mtx。

**第一步：从候选位点生成 whitelist。**

使用 `redicat_bench_2611/filter_loci_by_bed.py`（运行在 benchmark 的 MARINE Python 环境中）：

```bash
python filter_loci_by_bed.py \
  -i redicat_out/{sample}.redicat_bulk.tsv.gz \
  -b {region}.bed \
  --include \
  -o {sitelist}/{sample}__{region}.tsv.gz -v
```

- 只读取 bulk 的 `CHR/POS`，按 BED 区间保留位点（1-based POS 转成 `POS-1` 后做半开区间成员判断）；
- 去重、按染色体和位置排序；
- 输出两列带表头 `CHR POS`，恰好是 `redicat call --site-white-list` 需要的格式。
- 这个工具不认识编辑类型；AG 和 CT 使用的是同一套“bulk 候选位点 ∩ 区域 BED”的 whitelist。

**第二步：在完整矩阵上做 `call`。**

```bash
redicat call \
  --fa /work/med-lijx/datas/cellranger/refdata-gex-GRCh38-2024-A/fasta/genome.fa \
  --input redicat_out/{sample}.redicat.h5ad \
  --site-white-list {sitelist}/{sample}__{region}.tsv.gz \
  --editingtype <ag|ct> \
  --threads 4 \
  --max-memory-gb 64 \
  --output {call_dir}/{sample}__{region}__<ag|ct>.h5ad
```

- **输入**：完整 `bam2mtx` H5AD（不预裁剪）、参考 FASTA、区域 whitelist、编辑类型。
- **做什么**：对每个细胞，在 whitelist 允许的位点上按所选编辑类型判断 `is_editing_site`/`filter_pass`，汇总 ref/alt/others/coverage，并计算逐细胞 `scEI`。
- **阈值**：没有显式传 `--min-coverage` 等，使用默认值 2 / 0.001 / 0.001 / 0.1。
- **线程和内存**：线程 4；AG 脚本常写 `--max-memory-gb 64`，CT 脚本写 128。该参数只是预算记录，不是硬上限。
- **AG 与 CT**：不是两次建矩阵。同一个 H5AD 可以分别用 `--editingtype ag` 和 `--editingtype ct` 解释不同碱基方向；CT 是 C→U，AG 是 A→I（观察为 A→G）。

### 4.5 各数据集的具体变体

| 分析 | 脚本/规则 | 样本 × 区域 | whitelist 来源 | call 类型 | 输出 |
|---|---|---|---|---|---|
| 初始数据 Reactome AG | `starsolo_run/reactome_call/redicat_call_reactome.smk` | 5 × 29 条 Reactome 通路 BED | bulk ∩ 通路 BED | `ag` | `starsolo_run/redicat_call/*__ag.h5ad`（145 个） |
| 初始数据背景剔除后 AG | `build_bg_blacklist.py` → `make_bgx_sitelists.py` → `redicat_call_bgx.smk` | 4 个实验样本 × 29 通路 | 原 sitelist 减去背景阳性位点 | `ag` | `starsolo_run/sitelist_bgx/`、`redicat_call_bgx/*__ag.h5ad`（116 个） |
| GSE155726 Reactome CT | `gse155726/starsolo_run/reactome_call/redicat_call_reactome_ct.smk` | 5 × 29 条 Reactome 通路 BED | bulk ∩ 通路 BED | `ct` | `gse155726/starsolo_run/sitelist/`、`redicat_call/*__ct.h5ad`（145 个） |
| 文献通路 CT | `pathway_lit_analysis/lit_call_smk/lit_call.smk` | 5 × 6 个文献区域 BED（RBFOX2、RPS2、SLBP、TIA1、union、control） | GSE155726 bulk ∩ `lit_regions/*.bed` | `ct` | `pathway_lit_analysis/lit_sitelist/`、`lit_calls/*__ct.h5ad`（30 个） |

补充说明：

- `starsolo_run/reactome_call/` 下还有 `make_bgx_sitelists.py`、`build_bg_blacklist.py` 等脚本。`bg_blacklist` 的判定来自背景样本 GSM8339160 的 AG call：取 `is_editing_site & filter_pass` 且 `AG_ref + AG_alt >= 2` 的位点，按通路写成黑名单；这是 slam 自己的对照处理，不是 REDICAT 步骤。
- `gse155726/starsolo_run/reactome_call/` 下只有 CT 版 `redicat_call_reactome_ct.smk`；当前 `redicat_call/` 下 145 个结果全部是 `__ct.h5ad`，没有 `__ag.h5ad`。不要把它写成同时产出 AG 和 CT。
- `pathway_lit_analysis` 的 6 个 BED 来自文献/补充表区域（`lit_regions/`、`lit_tables/`、`scripts/extract_lit_regions.py`），不是 Reactome BED。它直接复用 GSE155726 的 `redicat_out/*.redicat.h5ad` 和 `redicat_bulk.tsv.gz`，只重做 whitelist 和 CT call。
- 区域 call 之后生成的 CLR、通路差异、细胞水平统计等表格属于下游分析，不是 REDICAT 命令。

### 4.6 slam 的输入/输出清单

| 阶段 | 输入 | 输出 |
|---|---|---|
| 下载/解包 | SRA/FASTQ | `fastq/`、`reads/` |
| STARsolo | FASTQ、GRCh38 索引、GTF、10x barcode 白名单 | `Aligned.sortedByCoord.out.bam(.bai)`、`output/GeneFull/filtered/barcodes.tsv.gz` |
| `bulk` | BAM | `redicat_bulk.tsv.gz` |
| `bam2mtx` | BAM、barcodes、bulk TSV | `redicat.h5ad`、`redicat_skipped_sites.txt` |
| whitelist | bulk TSV、区域 BED | 带表头 `CHR POS` 的 sitelist TSV.GZ |
| `call` | base H5AD、FASTA、whitelist、editingtype | `__ag.h5ad` 或 `__ct.h5ad` |

---

## 5. 两个项目的关键差异和易混点

### 5.1 同一步，输入并不相同

| 步骤 | benchmark | slam |
|---|---|---|
| 起点 | 现成 BAM/barcodes/FASTA/BED | 从 FASTQ/SRA 做 STARsolo |
| `bam2mtx --tsv` | 准确性和生物学路线用完整 bulk；性能单细胞路线用 benchmark 过滤后的 bulk | 始终用完整原始 bulk |
| 矩阵深度 | 显式 `--max-depth 10000`；自定义矩阵路线还先排除 `DEPTH >= 10000` | 不传 `--max-depth`，用 `--tsv` 模式默认 65536；skipped 文件阈值相应是 65536 |
| call | 只有准确性、生物学路线跑；性能矩阵路线不跑 | 区域分析核心；在已有矩阵上按区域多次跑 AG/CT |
| call 的 whitelist | 每个 query 从原始 bulk 投影；Alu/Cyto 加 BED；生物学是 Alu_AG | bulk ∩ 区域 BED；背景分析先做黑名单减法 |
| 参数 | 冻结并显式传入 bulk/matrix/call 阈值 | 基础步骤和 call 阈值基本走默认值；只显式给线程、FASTA、whitelist、editingtype、内存记录 |

### 5.2 不能混用的结论

1. **候选位点不是编辑位点。** `bulk` 只提供候选坐标；判断 A→G 或 C→T 必须等 `call`。
2. **矩阵不是 scEI。** `bam2mtx` 的 H5AD 是 ref/alt/other 等碱基计数；`scEI` 是 `call` 输出中的派生量。
3. **whitelist 不裁剪矩阵。** 它是 `call` 的保留位点集合；把 BED 直接当成 `bam2mtx` 输入是错误的。
4. **benchmark 的自定义伪批量过滤不是 REDICAT 原生步骤。** `n_alt >= 2 & DEPTH < 10000` 是 benchmark 为了统一矩阵轴做的预处理；slam 不做这一步，也不能把 benchmark 的性能数值直接解释成“REDICAT 原生默认流程”的耗时。
5. **AG 和 CT 共享基础矩阵。** 在 slam 中切换编辑类型只是对同一个 `redicat.h5ad` 再跑一次 `call`，不需要重做 bulk/bam2mtx；不同数据集实际采用了其中一种或两种类型。
6. **`--stranded` 默认关闭。** 上述两条链路都没有显式打开链特异计数（benchmark 仅在 profile 指定 true 时才会加）；如果更换文库类型，需要重新评估这一设置。
7. **`--max-memory-gb` 不是硬上限。** slam 传入的 64/128 只记录预算；benchmark 直接拒绝把它当调优旋钮。
8. **硬编码路径不等于同一环境。** slam 的脚本把不同日期的 `redicat_bench_2611` 目录写死在包装器或 `BENCH` 变量中；复现前要先确认实际解析到的 0.4.3 二进制、Python 环境（MARINE 环境）和参考 FASTA 路径一致。

---

## 6. 复现索引

### 6.1 benchmark 关键文件

| 路径 | 作用 |
|---|---|
| `redicat_bench_2611/benchmark_2610/rb2610/adapters/redicat.py` | 参数校验、命令拼接、四条执行路径、产物解码 |
| `redicat_bench_2611/benchmark_2610/rb2610/design.py` | 活动任务和执行形态定义 |
| `redicat_bench_2611/benchmark_2610/plans/active-434-v9/tasks.jsonl` | 活动任务清单 |
| `redicat_bench_2611/benchmark_2610/docs/redicat.md` | 适配器契约与限制说明 |
| `redicat_bench_2611/benchmark_2610/docs/execution-plan.md` | 活动方案与任务矩阵 |
| `redicat_bench_2611/software/src/redicat-user/redicat/docs/cli.md` | REDICAT 0.4.3 原生命令契约与默认值 |

### 6.2 slam 关键文件

| 路径 | 作用 |
|---|---|
| `slam/pipeline.sh` | SRA 下载、fasterq-dump 和 pigz 压缩 |
| `slam/gse155726/starsolo_run/scripts/starsolo_10x_auto.sh` | STARsolo 命令与 CB/UB 输出 |
| `slam/gse155726/starsolo_run/redicat_local.smk`、两套 `starsolo_run/redicat_snakemake.log` | 每样本 `bulk` + `bam2mtx` 的规则或实际命令日志 |
| `slam/starsolo_run/reactome_call/redicat_call_reactome.smk` | 初始数据 Reactome AG call |
| `slam/starsolo_run/reactome_call/redicat_call_bgx.smk` | 背景过滤后的 AG call |
| `slam/starsolo_run/reactome_call/build_bg_blacklist.py`、`make_bgx_sitelists.py` | 背景阳性位点黑名单和 whitelist 减法 |
| `slam/gse155726/starsolo_run/reactome_call/redicat_call_reactome_ct.smk` | GSE155726 Reactome CT call |
| `slam/pathway_lit_analysis/lit_call_smk/lit_call.smk` | 文献区域 CT call |
| `slam/pathway_lit_analysis/lit_regions/`、`lit_tables/`、`scripts/extract_lit_regions.py` | 文献区域 BED 的来源 |
| `slam/*/bin/redicat` | 指向 0.4.3 和运行库的包装器 |

### 6.3 最小命令骨架

**benchmark 生物学完整路线（I1）**

```text
bulk -> bam2mtx(--tsv 原始 bulk, --max-depth 10000) -> whitelist(bulk ∩ Alu BED)
     -> call(--fa FASTA, --editingtype ag) -> scEI
```

**benchmark 性能单细胞矩阵路线（D1_sc）**

```text
bulk -> 过滤 bulk(n_alt>=2 且 DEPTH<10000) -> bam2mtx(--tsv 过滤后 bulk, --max-depth 10000)
     -> 结束（不 call）
```

**slam 基础 + 区域路线**

```text
STARsolo -> BAM + filtered barcodes
         -> bulk -> bulk.tsv.gz
         -> bam2mtx(BAM + barcodes + bulk.tsv.gz) -> redicat.h5ad
         -> filter_loci_by_bed(bulk.tsv.gz, region.bed) -> whitelist
         -> call(redicat.h5ad + FASTA + whitelist, ag/ct) -> 区域 call H5AD
```
