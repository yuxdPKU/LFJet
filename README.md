# LFJet

**LFJet（Light Flavor in Jets）** 用于 sPHENIX 轻味强子与喷注关联分析。核心观测量是随 V⁰ 横动量变化的 `(Λ + Λ̄) / (2 K⁰ₛ)`。分析从 Fun4All 重建开始，依次完成同事例 V⁰–jet 匹配、质量谱拟合、效率与 Ξ feed-down 研究、独立闭合检验和产额比计算。

主要数据集为 Run 3 p+p（√s = 200 GeV）。仓库也保留 Run 3 O+O 的数据入口，以及 MDC2 Run 28 和 Run 29 的模拟流程。本文按 **2026 年 12 月 21 日** 的代码和生产配置整理。

[分析状态](#status) · [目录](#layout) · [构建与测试](#build) · [数据分析](#data) · [MC 生产](#production) · [离线修正](#corrections) · [后续计划](#plan)

<a id="status"></a>
## 当前状态

| 工作 | 已完成或已有实现 | 使用时的限制 |
|---|---|---|
| Run 3 p+p 数据 | 使用 50 个 run 的 Track、Seed 和 CaloFitting 输入研究 V⁰ 质量谱及 jet 内原始产额比 | 不同顶点、jet 接受度及跟踪版本的输出须分开 |
| Run 28 MC | 完成 MB 2,000 万和四个 jet 样本各 1,000 万事例的重建与修正研究 | Jet8 单独交叉检查。保留原生产与改变 streaming 设置的测试差别 |
| Run 29 MC | 已用 MB、Jet10、Jet12、Jet20 各 1,000 万事例完成一版合并、匹配、效率、迁移和闭合研究 | 12 月 17 日的离线结果属于历史快照。当前 LFJet 顶点配置的生产有独立版本标识 |
| 效率与纯度 | 已有双轨、硅匹配、终选、衰变半径、PPG-16 对照及候选纯度诊断 | 低动量 jet 的部分箱受权重和统计量限制，不能将所有修正结果视作已通过闭合 |
| Tracking embedding | 已确定 Run 79516 的参考实现和试验范围 | 真实背景的端到端验证待做。此仓库尚不提供可运行的 embedding 工作流 |

**复现前先核对生产版本。** Run 29 当前生产的 [code.json](MC/pp_sim_run29_condor/code.json) 和 [合并程序](MC/pp_sim_run29_condor/merge/run29_merge.cc) 使用以 `c3557b18` 开头的摘要。历史 [z10 驱动](analysis/run29_z10/control.py) 和 [读取器](analysis/run29_z10/mc/manifest.h) 使用 `53c5eec1`。两者的 `full_40000` 名称可能相同。请先比较完整摘要、输入清单及顶点定义，不要混用旧匹配文件或通过删除校验强行运行。

本次整理时，当前 Run 29 每个样本的 `manifests` 目录各有 10,000 个分段标记，活动的 `merge` 和 `match` 目录尚为空。这个计数只反映标记文件数，完整性仍由提交回执、分段校验和合并验证确定。

<a id="layout"></a>
## 仓库结构

下图只列 Git 管理的源码目录及关键入口。原始 DST、逐作业清单、ROOT 输出、图片、日志、缓存和编译产物由外部存储管理。

```text
LFJet/
├── src/                         Fun4All 模块与 Autotools 构建文件
├── macro/                       数据和 MC 的重建宏、候选选择与数据作业入口
├── MC/
│   ├── pp_sim_run28_condor/     Run 28 分段提交、重建及清单压缩
│   └── pp_sim_run29_condor/     Run 29 输入、分批提交、状态及合并控制
│       ├── macro/               与生产摘要绑定的宏副本
│       └── merge/               分通道合并和分段索引
├── analysis/
│   ├── include/                 数据输入、事件关联、选择及拟合公共定义
│   ├── QA/                      jet、顶点和两种 V⁰ 的质量检查
│   ├── matching/                同事例配对及 MC 匹配树
│   ├── fit/                     K⁰ₛ、Λ 和 inclusive 质量谱拟合
│   ├── ratio/                   读取拟合结果、应用修正和计算产额比
│   ├── plot/                    V⁰–jet 与 MC 绘图
│   ├── mc/                      Run 28 离线命令行程序、测试及工作流
│   ├── mc_run29_leading/        Run 29 生成曝光、首喷注谱和样本重叠
│   ├── run29/                   早期 Run 29 独立分析版本
│   ├── run29_z10/               带顶点 z 要求的 Run 29 独立分析版本
│   ├── geometric_acceptance/    子粒子接受度
│   ├── tracking_efficiency/     轨迹匹配、硅效率、顶点及衰变几何诊断
│   ├── selection_efficiency/    质量窗、质量假设、候选选择和去重
│   ├── feed_down/               初级粒子、Ξ 来源和其他来源分类
│   ├── closure/                 独立样本的质量拟合及闭合
│   └── purity/                  重建候选的真值匹配及质量谱分解
├── generate_dst_lists.py        按同一量能器分段组织 Track/Seed 清单
├── getFiles*.sh                 早期输入清单工具，内含特定版本路径
├── submitCondorJobs*.sh         数据作业提交入口
└── myCondor*.job                数据、Seed、Run 28 和 Run 29 作业描述
```

`analysis/run29/` 与 `analysis/run29_z10/` 各自包含 C++ 源码和选择头文件。修改 `analysis/include/` 不会自动同步这些版本。比较不同生产结果时，记录实际编译的目录和 Git 提交。

<a id="build"></a>
## 环境、构建与快速检查

以下示例在 SDCC 的 Bash 环境运行。需要 sPHENIX 软件栈、ROOT（含 RooFit）、C++17 编译器、Autotools、Libtool、Boost.JSON、OpenSSL libcrypto 和 Python 3。批处理还需要 HTCondor、相关文件系统和 CDB 访问权限。

```bash
cd /sphenix/user/xyu3/LFJet
export LFJET_ROOT="$PWD"
export LFJET_GUARD="$LFJET_ROOT/MC/pp_sim_run29_condor/run_guarded.py"
export MYINSTALL="/sphenix/u/$(id -un)/install"
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
git rev-parse HEAD
root-config --version
```

构建前确认安装前缀。以下命令会写入 `MYINSTALL`。在冻结生产期间请使用独立的开发前缀，并同步调整作业加载路径，避免更换运行中的库。

```bash
mkdir -p "$LFJET_ROOT/src/build" "$MYINSTALL"
(
  cd "$LFJET_ROOT/src/build" || exit 1
  python3 "$LFJET_GUARD" --timeout 1800 -- bash -ec '
    sh ../autogen.sh --prefix="$MYINSTALL"
    make -j2
    make install
  '
)
source /opt/sphenix/core/bin/setup_local.sh "$MYINSTALL"
```

[构建配置](src/Makefile.am) 安装公共头文件到 `include/lfjet/`，生成三套共享库。

| 库 | 主要职责 |
|---|---|
| `libLFJetVertexSelection.so` | 顶点选择、SVTX 与 MBD 信息及全局顶点构建 |
| `libLFJetReco.so` | 量能器 jet、JES 研究和重建树输出 |
| `libLFJetMCWriters.so` | 事例键、真值 jet、V⁰ 衰变及 daughter–track 关联输出 |

### 无需提交作业的检查

从仓库根目录执行。前两条检查参数，后两条编译离线程序并运行测试。离线脚本使用 `new.5` 及固定安装前缀，换环境时先核对脚本。重编译会更改本地二进制文件，正式生产使用的程序应保持冻结。

```bash
python3 -B generate_dst_lists.py --help
python3 -B MC/pp_sim_run29_condor/submit_run29.py --help
bash analysis/mc/workflow.sh check
bash analysis/run29_z10/run29.sh build
```

只想快速检查选择、匹配、feed-down 和分箱逻辑时，在独立工作副本运行以下命令。无需读取生产 ROOT 样本。

```bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.5
for d in analysis/mc analysis/run29_z10/mc; do
  python3 "$LFJET_GUARD" --timeout 600 -- bash -ec '
    cd "$1"
    make -s -j2 test_scan
    ./test_scan
  ' lfjet-test "$d" || break
done
```

<a id="data"></a>
## 数据重建与离线分析

### 1. 准备 Track 和 Seed 输入

[清单生成器](generate_dst_lists.py) 以 Run 3 p+p 的 `ana585_2026p006_v001` 和 `pro001_pcdb001_v001` 为默认配置，按 run、tracking segment 和对应的 CaloFitting segment 对齐。以下命令向独立位置写清单，再进行只读比对。

```bash
mkdir -p "$LFJET_ROOT/analysis/out"
LIST_BASE="$LFJET_ROOT/analysis/out/input_lists_ana585"
python3 -B generate_dst_lists.py --output "$LIST_BASE" --timeout 300
python3 -B generate_dst_lists.py --output "$LIST_BASE" --check --timeout 300
```

生成的目录名为 `track_list/` 和 `seed_list/`。数据提交脚本读取 `track_list_<dataset>/` 和 `seed_list_<dataset>/`，Seed 专用入口另用 `seed_list_run3pp_ana591/`。提交前将脚本的目录变量指向经过核对的清单，并检查文件名匹配规则。相同 run 并不保证事件一一对应。

### 2. 运行 Fun4All

| 数据输入 | ROOT 宏 | Condor 执行脚本 |
|---|---|---|
| 已有轨迹和 seed | [Fun4All_LF_jet.C](macro/Fun4All_LF_jet.C) | [runHFreco.sh](macro/runHFreco.sh) |
| 从 seed 开始 | [Fun4All_LF_jet_seed.C](macro/Fun4All_LF_jet_seed.C) | [runHFreco_seed.sh](macro/runHFreco_seed.sh) |

两条路径共用 [KFParticle_selections.C](macro/KFParticle_selections.C)。本地小样本可在加载 `new` 和对应的 `MYINSTALL` 后直接调用宏。下例读取一对已生成的同名清单，运行 10 个事件，使用 CaloFitting，跳过 0 个事件。先确认示例 run、列表、JES 文件和输出目录实际可用。

```bash
(
  cd "$LFJET_ROOT/macro" || exit 1
  pair=79516/run3pp-00079516-calo-00000.list
  trk="$LIST_BASE/track_list/$pair"
  seed="$LIST_BASE/seed_list/$pair"
  test -s "$trk" && test -s "$seed" || exit 1
  dest=$(mktemp -d "$LFJET_ROOT/analysis/out/reco_79516.XXXXXX") || exit 1
  python3 "$LFJET_GUARD" --timeout 1800 -- root.exe -l -b -q \
    "Fun4All_LF_jet.C(10,\"$trk\",\"$seed\",\"$dest/\",false,true,0)"
)
```

批处理脚本依赖 `_CONDOR_SCRATCH_DIR`。核对 [myCondor.job](myCondor.job) 和 [myCondor_seed.job](myCondor_seed.job) 的 `Initialdir`、`OutDir`、量能器模式及实际工作区，尤其是 `workarea/LFJet` 与当前仓库是否对应。**以下两条会真正提交作业，按需要选择一条。** 标准脚本省略参数会选择 run3oo，做 p+p 时应显式指定。

```bash
python3 "$LFJET_GUARD" --timeout 900 -- bash submitCondorJobs.sh run3pp
python3 "$LFJET_GUARD" --timeout 900 -- bash submitCondorJobs_seed.sh run3pp 79516
```

### 3. 同事例匹配、拟合与产额比

从已合并的数据集开始。先确认合并后的 ROOT 文件保留正确事例键。数据匹配检查 run 和 event，MC 还要核对 sample 和 segment。对不同分段中重复出现的 event，不能按 event 单独关联。

```bash
cd "$LFJET_ROOT/analysis"
export V0_JET_FIGURE_TAG="review_$(date +%Y%m%d_%H%M%S)"
python3 "$LFJET_GUARD" --timeout 21600 -- root -l -b <<'ROOT'
.x matching/build_v0_jet_ntuple.C("merged_root_calofitting")
.x matching/plot_v0_jet.C("both", true, nullptr, "merged_root_calofitting")
.x fit/fit_ks_mass.C("merged_root_calofitting")
.x fit/fit_lambda_mass.C("merged_root_calofitting")
.x ratio/plot_fit_yields.C("merged_root_calofitting")
.q
ROOT
cd "$LFJET_ROOT"
```

短名 `merged_root_calofitting` 指向 [merged_run_inputs.h](analysis/include/merged_run_inputs.h) 中配置的 Run 3 p+p 目录。若数据已归档或另存，所有宏要改用同一个实际合并目录的绝对路径。不要把逐作业输出直接当作合并输入。结果写入 `analysis/out/<tag>/<系统>/<模式>/`，依次检查 `matching/ntuple/`、`fit/R04/` 和 `ratio/R04/`。独立 QA 和 inclusive 拟合见 [数据分析说明](analysis/README_v0_jet.md)。

**当前数据选择。** 以 R = 0.4 为例，先确定合格 jet 中的 leading jet，再检查整锥包含条件 `|ηjet| ≤ 0.7` 和 PC 重叠 veto。V⁰ 要求 `|η| < 1.1`、双轨 BC0 和有限的 `|primary_vertex_z| < 10 cm`。以 V⁰ 在衰变顶点的方向计算 ΔR。JC 和 PC± 半径为 0.4，PC 轴方位角相差 ±π/2。jet pₜ > 5 和 > 10 GeV/c 是嵌套选择。候选级质量与区域选择见 [jet_mass_spectra.h](analysis/include/jet_mass_spectra.h) 和 [v0_candidate_categories.h](analysis/include/v0_candidate_categories.h)。

<a id="production"></a>
## MC 输入与生产

### 1. 输入和重建路径

|  | Run 28 | Run 29 |
|---|---|---|
| 样本 | MB、Jet5、Jet8、Jet12、Jet20 | MB、Jet10、Jet12、Jet20 |
| 跟踪起点 | [从 G4Hits 运行模拟与重建](macro/Fun4All_LF_jet_sim.C) | [从数字化 tracker hits 开始重建](macro/Fun4All_LF_jet_sim_run29.C) |
| 每个样本的输入 | G4Hits、Calo Cluster、Truth Jet、MBD/EPD | 前四项加 DST_TRKR_HIT 和 DST_TRUTH |
| 控制入口 | [Run 28 说明](MC/pp_sim_run28_condor/README.md) | [Run 29 说明](MC/pp_sim_run29_condor/RUN29.md) |

Run 29 仍用 G4Hits 提供真值和生成历史，用 DST_TRUTH 提供底层关联，针对新重建的轨迹重新建立 truth–reco 关联。Run 29 批处理读取 [冻结宏副本](MC/pp_sim_run29_condor/macro/)，仅修改顶层 `macro/` 不会改变已冻结的作业。复现时还要核对安装的头文件、共享库及工作脚本摘要。

### 2. 清单和预览

默认从项目根目录下的 `list_run28/<样本>/` 或 `list_run29/<样本>/` 读入清单。两版都需要 `g4hits.list`、`dst_calo_cluster.list`、`dst_truth_jet.list` 和 `dst_mbd_epd.list`，Run 29 另需 `dst_trkr_hit.list` 和 `dst_truth.list`。文件范围按物理文件名中的 segment ID 选择。每个作业处理一个 segment 的各路 DST，目标为 1,000 个事件。以下示例都不提交作业。

```bash
cd "$LFJET_ROOT"
C28="$LFJET_ROOT/MC/pp_sim_run28_condor"
C29="$LFJET_ROOT/MC/pp_sim_run29_condor"

# 查看当前程序接受的参数
python3 -B "$C28/submit_run28.py" --help
python3 -B "$C29/prepare_inputs.py" --help

# 需要相应输入清单、软件和 Condor 环境
python3 "$LFJET_GUARD" --timeout 300 -- python3 -B "$C28/submit_run28.py" Jet5GeV --first 0 --count 5000 --dry-run
python3 "$LFJET_GUARD" --timeout 300 -- python3 -B "$C29/submit_run29.py" MB --first 0 --count 10 --dry-run
```

首条预览选择 Jet5GeV 的 000000–004999。Run 28 去掉 `--dry-run` 会正式提交。Run 29 的 `submit_run29.py` 只允许预览。

Run 29 新生产可用 [create_lists.py](MC/pp_sim_run29_condor/create_lists.py) 从中心存储建立六份清单和分批输入。若已有经过验证的清单，用下列方法生成输入表。准备命令会写文件，已有同名内容不一致时先查明版本差异。

```bash
mkdir -p "$C29"/{inputs,monitor,receipts,logs}
python3 "$LFJET_GUARD" --timeout 600 -- python3 -B "$C29/prepare_inputs.py" MB Jet10GeV Jet12GeV Jet20GeV
python3 "$LFJET_GUARD" --timeout 180 -- python3 -B "$C29/campaign.py" status
```

### 3. 正式提交和合并

[节点配置](MC/pp_sim_run29_condor/nodes.tsv) 为每个样本分配两批各 5,000 段。控制程序根据当前主机名选择所属批次。先核对目标主机、已完成记录、运行中作业和输出目录。不要仅根据 Condor 的 DONE 判断文件是否齐全。

合并前要有与本批版本相符的 `merge/run29_merge` 可执行文件。仓库只保留源码。若需要从新副本构建，使用与作业一致的 `new` 环境。运行中的生产不要替换二进制。

```bash
(
  cd "$C29/merge" || exit 1
  source /opt/sphenix/core/bin/sphenix_setup.sh -n new || exit 1
  python3 "$LFJET_GUARD" --timeout 600 -- c++ -std=c++17 -O2 \
    $(root-config --cflags) run29_merge.cc $(root-config --libs) -o run29_merge
)
```

**以下命令会提交作业。** 只在计划运行相应批次时执行。重建在对应提交节点启动，合并由每个样本负责前 5,000 段的节点推进。使用新的生产版本时给它独立输出空间和清单，避免混入旧结果。

```bash
# 重建
python3 "$LFJET_GUARD" --timeout 900 -- python3 -B "$C29/campaign.py" launch

# 每个样本的分段齐全、重建队列清空后，再按需推进合并
python3 "$LFJET_GUARD" --timeout 900 -- python3 -B "$C29/pipeline.py" advance
```

合并状态通过 `pipeline.py status` 查看。当前 [pipeline.py](MC/pp_sim_run29_condor/pipeline.py) 先检查 `wave1_20000`，再处理 `full_40000`。全量包含前半批，两者不能相加。七个通道由 [channels.txt](MC/pp_sim_run29_condor/merge/channels.txt) 定义。检查有序分段索引、输出和验证标记，再进入匹配。

| 通道 | 关键内容 |
|---|---|
| `jet_reco` | 事件和重建 jet |
| `mctruth` | `truth_jet`、`truth_v0`、`hepmc_v0`、`decay_finder` |
| `mc_track_match` | `TrackTruthMatches` 中目标 daughter 的重建关联 |
| `pipi_reco`、`ppi_reco` | 异号 K⁰ₛ、Λ 和 Λ̄ 候选 |
| `pipi_likesign_reco`、`ppi_likesign_reco` | 同号背景对照 |

MC 样本按目录分开，样本内用 `(run, segment, event)` 关联。无候选的 KFP 通道可以没有文件，应按清单核对。分段使用共享通道目录，作业先写临时位置，校验后发布并记录完成状态。

<a id="corrections"></a>
## 离线效率、纯度和修正

### 归一化与计数口径

Run 29 的四个样本按每事例最高 pₜ 的 R = 0.4 truth jet 做拼接。下列区间使用所有已保存的 truth jet，和分析时选参考 jet 的 η 条件分开。

| 样本 | leading truth jet pₜ (GeV/c) |
|---|---|
| MB | [0, 10) |
| Jet10GeV | [10, 14) |
| Jet12GeV | [14, 21) |
| Jet20GeV | [21, 32) |

用实际参与的完整分段计算曝光。单事例权重为 `w = σ / N_input`，其中 `N_input` 在拼接和分析选择之前统计。Run 29 也可由 PHGenIntegral 求 `w = 1 / ΣL`。对每个分箱先分别求加权分子、分母，再相除。Run 28 使用独立的 [run28.tsv](analysis/mc/run28.tsv)，Jet8 不进入 nominal 拼接。

- **效率**按真值母粒子计数，成功重建时同一母粒子最多算一次。用两条不同轨迹及正确电荷、质量假设检查匹配，默认关联权重要求大于 15。
- **纯度**按重建候选计数，分母是全部终选异号候选，分子要求两轨匹配同一合格真值母粒子。迁入、非初级来源和重复候选可使它与效率分子不同。
- **历史计数的命名有差别。** 在 `run29_z10` 中，`K` 还要求真值 daughter 在接受度内，`F` 包含接受度外成功重建的部分。后续 [purity 研究](analysis/purity/review.cc) 用 `K` 表示全部成功重建的初级母粒子，双轨效率用 `M/T`，总效率用 `K/T`，`A/T` 独立检查。引用结果时同时写明代码目录和分母。
- **Feed-down 与闭合。** 用 G4 和 HepMC 祖先区分 prompt 和 Ξ 来源。若使用包含 Ξ 贡献的联合修正因子，不再单独扣除同一来源。分开检查独立样本的真值匹配计数、质量拟合、迁移和各箱有效统计量。

### 运行入口

```bash
cd "$LFJET_ROOT"
bash analysis/mc/workflow.sh help
# 已有同版本的 Run 28 match 输入时使用新的输出标签
bash analysis/mc/workflow.sh from-match out/run28_from_match_review

# 历史 Run 29 z10 流程，需先准备匹配的曝光索引和分析工具
bash analysis/run29_z10/run29.sh plan full_40000
bash analysis/run29_z10/run29.sh check full_40000
```

Run 29 的 `plan` 只预览，`check` 核对进度。驱动读取 `analysis/out/MC/run29_leading/full/` 的分段曝光和校验记录。每个匹配作业处理 500 段。**只有**在生产摘要、合并结果、分析程序和数据选择都一致时，才在 `sphnxuser06` 用 `bash analysis/run29_z10/run29.sh advance full_40000` 提交缺少的匹配、统计和数据修正作业。此命令会操作真实队列。

- [Run 28 离线工作流](analysis/mc/README.md) 与 [匹配树说明](analysis/matching/README_MC.md)
- [Run 29 早期版本](analysis/run29/README.md) 与 [z10 驱动](analysis/run29_z10/control.py)
- [双轨效率诊断](analysis/tracking_efficiency/README.md) 与 [PPG-16 对照](analysis/tracking_efficiency/ppg16_comparison/README.md)

### 输出与复现边界

大型产物位于共享存储。当前作业默认使用 `/sphenix/u/xyu3/hftg01/LFJet`。数据分析表及图片使用 `analysis/out/`。路径、run 列表、CDB、JES 标定和安装前缀是站点相关设置。换账号或从空白副本开始时，应同时检查脚本、宏和作业描述中的固定路径。

- Run 28 的合并与匹配参考标签为 `final_20261215`。原始 streaming-on 生产与后续测试独立保存。
- Run 29 历史的 `merge/full_40000` 和 `match/full_40000_eta07_z10` 已归档。对应分析表使用 `analysis/out/MC/run29/full_40000/eta07_z10/tables/`。检查 `provenance.json`、`weights.csv`、`bins.csv`、`factors.csv` 及 `fit_closure.csv`。重新生成时要给新版本分配独立位置。
- 数据的 `eta07_20261217`、`eta07_z10`、`eta07_pvlt10` 分别对应无显式 PV 切选、含边界的 z 窗及严格 z 窗。历史 z10 重建采用 `|z| ≤ 10 cm`，当前数据选择采用 `|z| < 10 cm`。
- 保留 Git 提交、release、CDB 标签、输入段号及摘要、编译产物摘要和实际分箱权重。Git 管理核心代码与少数必要配置，不能单独恢复外部数据、安装库或旧生产状态。

<a id="plan"></a>
## 后续计划

1. 核对当前顶点版本的合并输入与曝光，建立对应的匹配和分析快照，复查统计不足及独立闭合失败的分箱。
2. 计划补充 Jet3、Jet5、Jet8 低阈值模拟，使用样本重叠区验证拼接。新增样本不属于上面的四样本结果。
3. 先以 Run 79516 复现 [sPHENIX TrkEmbedding 参考实现](https://github.com/sPHENIX-Collaboration/analysis/tree/da9d6bfcd9981aaf9417dc6cf37882bd02268a70/TrkEmbedding)，核对坏道、畸变、对准、软件与 CDB。第一阶段固定原始量能器 jet，考察 BC0 tracking 和 V⁰ 重建效率。
4. 在相同背景的独立副本中，按 jet 轴选择 JC、PC+、PC− 的注入方向，分别运行 Geant4。验证偶然匹配、衰变长度截断和角分布的影响，再考虑多 run 的加权组合。量能器联合 embedding 后续另行评估。
