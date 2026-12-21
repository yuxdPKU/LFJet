# Run 28 MC 合并、匹配与修正代码审核

本文对应 `/sphenix/user/xyu3/LFJet/analysis`。建议先在 ROOT 里打开第 1 节的样例，对照第 4 节中的两个 Kshort，再顺着代码查分母和分子。这里所有的输出路径和新命令都只用于 MC。

## 1. 先看一个实际事例

五个样本各有一份取自真实模拟分段 000000、000001 的小文件。每份文件包含 2,000 个输入事例。它们保存在独立的 `match/preview/` 子目录，正式扫描只读取 `match/` 本层符合命名规则的 ROOT 文件。

在有进程组超时保护的 ROOT 会话内执行

```cpp
auto f = TFile::Open("/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28/Jet8GeV/match/preview/matched_000000_000001.root");
auto ev = f->Get<TTree>("match_events");
auto v  = f->Get<TTree>("matched_v0");
auto os = f->Get<TTree>("reco_os");

ev->Scan("segment:event:lead_truth_pt:truth_jet_pt:reco_jet_pt:n_matched_v0:n_reco_os",
         "segment==0 && (event==583 || event==624)");
v->Scan("segment:event:mother_id:pdg:truth_region:reco_region:pair:selected:reco_mass",
        "segment==0 && (mother_id==-52454 || mother_id==-108749)");
v->Scan("daughter_id[0]:daughter_id[1]:reco_id[0]:reco_id[1]:truth_dr:reco_dr",
        "segment==0 && event==583 && mother_id==-52454");
os->Scan("segment:event:pdg:id[0]:id[1]:mass:region:selected","segment==0 && event==583");
```

一个事例可以有多行 V0 和多行重建候选。不能按三棵树的 entry 序号一对一关联。先看文件中的 `lfmc_match_sample`，再使用 `run, segment, event`。识别 truth 母粒子时还要加 `mother_id`。同一事例里不同质量假设还要比较 PDG 和轨迹对。

## 2. 文件之间的调用关系

```text
pp_sim_run28/<sample>/
  <channel>/*.root              每个通道按段号命名的正式文件
  manifests/<segment>.json     原始完成标记，段号六位
  <segment>/<channel>/*.root    兼容尚未整理的原始输出
              │
              ├── merge/segments.jsonl    按段号保存完整的原始完成记录
              └── merge/all_<channel>_28.root × 7
                           │
            mc/reader.cc · MergedReader::read
                           │
    truth_jet ─┐           │        ┌─ jettree
    truth_v0 ──┼─ 匹配同一事例 ──────┼─ ππ、pπ 的 DecayTree
    TrackTruthMatches ─────┘        └─ HepMC、DecayFinder 做 QA
                           │
             matching/mc_event.h · match_event
                           │
              mc/match_io.cc · MatchWriter
                           │
   match/matched_000000_000499.root
        ├── match_events   事例级分母和两套参考 jet
        ├── matched_v0     truth 母粒子、来源、匹配和重建结果
        └── reco_os        不依赖 truth 匹配的 OS 候选
                           │
          mc/analysis.h · analyze_match
                           │
        mc/summarize.cc · summarize / add_closure
                           │
      接受度、tracking、selection、feed-down、响应和 closure
```

推荐阅读顺序如下。行号对应本次交付，修改后以函数名为准。

| 源文件 | 入口 | 审核重点 |
|---|---|---|
| [mc/workflow.sh](../mc/workflow.sh)、[mc/main.cc](../mc/main.cc) | match、from-match | 环境、输入模式和输出位置 |
| [mc/reader.cc](../mc/reader.cc) | MergedReader::read、read_segment | 按段号取范围，确认事例来自同一段 |
| [matching/build_mc_matches.cc](build_mc_matches.cc) | build_blocks 第 66 行、scan_matches 第 132 行 | 每段 1,000 事例，文件分块、去重和重读校验 |
| [matching/mc_event.h](mc_event.h) | reference、cone、match_event 第 54 行 | 参考 jet、JC/PC、双轨与候选关联、保留哪些母粒子 |
| [tracking_efficiency/matching.h](../tracking_efficiency/matching.h) | track_pairs | 对每对真值 daughter 枚举满足权重条件的不同 reco ID |
| [selection_efficiency/selection.h](../selection_efficiency/selection.h) | score、select | BC0、硅命中、质量假设、两轨和共同母粒子、去重 |
| [mc/match_io.h](../mc/match_io.h)、[mc/match_io.cc](../mc/match_io.cc) | bind_event、bind_v0、bind_os、read_match | 小树的分支和读回完整性 |
| [mc/analysis.h](../mc/analysis.h) | analyze_match 第 59 行 | 输入曝光、样本拼接、按 truth 与 reco 分箱 |
| [geometric_acceptance/acceptance.h](../geometric_acceptance/acceptance.h)、[feed_down/origin.h](../feed_down/origin.h) | accepted、origin | 角接受度和 primary、Ξ 来源定义 |
| [mc/run.cc](../mc/run.cc)、[mc/summarize.cc](../mc/summarize.cc) | publish_counts、measures、add_closure | 截面权重、分子分母、闭合检查 |
| [closure/fit_mass.C](../closure/fit_mass.C)、[ratio/apply_mc.C](../ratio/apply_mc.C) | fit_mass、apply_mc | OS 质量拟合、分支比、PC 扣除和最终比值 |

## 3. 合并为什么需要保留 segment

例如，第 0 段的 event 583 和第 1 段的 event 583，可能都有 `run=28`。原本 `jettree` 的 `run_id,event_id` 和 `DecayTree` 的 `runNumber,eventNumber` 无法单独区分它们。仅把同名树接在一起会丢失原文件携带的段号。

每个样本 `merge/` 里的 `run28_merge.cc` 校验生产摘要、样本、段号、事件数、文件名及大小。`merge_trees.h` 按段号顺序复制 TTree，逐棵树核对分支结构与条目数。合并程序为缺少段号的树补写 `Int_t segment`，检查原有 truth 分支，并写入 `LFJetSegments`。

| 元数据 | 含义 |
|---|---|
| LFJetSample、LFJetCode | 样本名与生产代码摘要 |
| segment、events | 本段段号和输入事例数 |
| first_truth_jet、count_truth_jet | 本段 truth_jet 从哪个条目开始，共多少行 |
| first_truth_v0、count_truth_v0 | 本段 truth_v0 自己的条目范围 |
| first_DecayTree、count_DecayTree | 对应 KFP 通道自己的条目范围，允许长度为 0 |

例如某段有 1,000 个输入事例、791 个目标 truth V0、9 个 ππ OS 候选时，三棵树分别推进 1,000、791、9 行。绝不能对所有树统一使用 `segment × 1000` 作为起点。Jet 事例缺失也不会缩小 truth 事例分母。

`MergedReader` 打开 mctruth、mc_track_match、jet_reco、pipi_reco、ppi_reco 共五个合并文件，读一次索引，按需访问每段。两个同号文件也合并，留给同号本底研究，目前不用于 OS 质量拟合。没有候选的通道按原始成功记录处理，不能简单按文件大小过滤。

## 4. 从 truth 母粒子到重建候选

### 4.1 选 jet 和分区域

truth、reco 独立选择参考 jet。用 [include/jet_mass_spectra.h](../include/jet_mass_spectra.h) 中的 `pc_reference_jet` 和 `jet_region` 复用数据拟合定义。要求 E>0、pT>5 GeV/c、角度有效。reco 用校准后 pT。选最高 pT 合格 jet，要求 |ηjet|+0.4≤1.1。任一 PC 与其他合格 jet 相距小于 0.8 时，这一层整组锥被 veto。该选择在两层独立进行，参考轴有可能来自不同的 jet。

计算母粒子与参考轴的 Δη 和折回到 [−π,π) 的 Δφ。JC 半径与 PC 半径均为 0.4，边界严格小于 0.4。PC 轴的 η 和参考 jet 相同。

| 编码 | 含义 | 方位角中心 |
|---:|---|---|
| 0 | 锥外、无有效参考轴，或重建侧没有通过选择的候选 | 无 |
| 1 | JC | φjet |
| 2 | PC+ | φjet + π/2 |
| 3 | PC− | φjet − π/2 |

`truth_dr` 和 `reco_dr` 均是相对 **jet 轴** 的距离。PC 中的粒子出现大于 0.4 的 dr 完全正常。判断 PC 要读区域编码。角度无定义时 dr 为 NaN。

### 4.2 三棵小树

**match_events** 每个输入事例一行。主要使用如下信息。

| 分支 | 用途 |
|---|---|
| run、segment、event | 定位事件 |
| lead_truth_pt | 全部 R04 truth jet 的最高 pT，在任何参考 jet 切选前取值。无 jet 为 0 |
| truth_ref、reco_ref | 是否有满足共同锥要求的参考轴 |
| truth_jet_pt/eta/phi、reco_jet_pt/eta/phi | 通过要求的两套参考轴。对应 ref 为假时不要读作有效物理量 |
| has_reco_jets、max_raw_pt | 是否存在 reco jet 事件行、存储的最高未校准 jet pT |
| n_matched_v0、n_reco_os | 本事件在另外两棵树中各有多少行 |
| qa_names、qa_counts、alternatives | 保存压缩前的统计和竞争候选数 |

**matched_v0** 每个保留的 truth 母粒子一行。名称中的 matched 表示完成了匹配尝试，包含未找到轨迹或候选的母粒子。保存 truth 或 reco 任一侧落在 JC/PC 内的母粒子，并保留满足 inclusive 对照分析范围的行。不能把这棵树的全部行直接当作 JC 分母。

| 分支 | 用途 |
|---|---|
| mother_id、pdg、px/py/pz/e | G4 母粒子身份与四动量。母粒子 pT 用 hypot(px,py) |
| primary_id、parent_id、parent_pdg、xi_origin、xi_root | 区分 G4 primary、直接母粒子和 Ξ 祖先 |
| daughter_id[2]、daughter_pdg[2]、daughter_px/py/pz/e[2] | 两条真值 daughter 及其四动量 |
| covered | 两条 daughter 在 TrackTruthMatches 中都有记录，显式未匹配也算有记录 |
| pair | 至少存在一对不同 reco tracks，各自 match_weight>15 |
| selected | 已找到同一母粒子的两条 daughter 所构成的正确质量假设候选，通过 BC0、硅条件及最终选择 |
| reco_id[2] | 按 truth daughter 顺序排列的最终候选轨迹号。selected 为假时用无效值，轨迹号 0 有效 |
| reco_pt、reco_eta、reco_phi、reco_mass | 最终候选的运动学和质量，未选中时使用 NaN |
| truth_region、reco_region | 用于分别构造分母、分子和迁移表 |

**reco_os** 每个 reco 锥中的 OS 候选一行，包括错配、反射和组合本底。看 `pdg, id[2], mass, pt, eta, phi, region, dr, selected`。这棵树的 selected 表示候选通过数据式切选，不要求有真值匹配。仅对 matched_v0 拟合会人为降低背景，不能检验真实的信号提取。

### 4.3 一个完整的 Kshort 例子

Jet8GeV，segment 0，event 583。`mother_id = −52454`，PDG=310。它的直接母粒子是 PDG 311，parent_id 和 primary_id 都是 39，满足 Kshort 来源要求。

```text
K0 (G4 ID 39)
  └── Kshort (G4 ID −52454)
        ├── daughter −52689 → reco track 3
        └── daughter −52455 → reco track 8
                                  ↓
                     Mππ = 0.496436 GeV/c²
```

- truth jet pT 为 10.0253，truth Kshort pT 为 0.85153 GeV/c。母粒子 ΔR 为 0.3234，truth_region=1。
- 两条轨迹匹配成功且通过最终选择，pair=1，selected=1。
- reco jet pT 为 9.5498，reco Kshort pT 为 0.84378 GeV/c。reco_region=1。
- 因此它在 JC 内重建成功，V0 的 pT 区间没有变化，jet 却从 >10 迁入 (5,10]。对 pt5_inf 它是同 bin 的候选，对细分的 jet 组则要记为迁移。

Jet8 目前单独做 QA，尚未参与名义拼接。下面这些也是拼接前的真实记录，适合逐条检查。

| 样本 | segment / event | mother_id | truth → reco | pair / selected | 解释 |
|---|---|---:|---|---|---|
| Jet5 | 0 / 9 | −70845 | JC → 无候选 | 0 / 0 | 两条 daughter 有记录但没有合格双轨。母粒子仍留在小树 |
| Jet5 | 0 / 32 | −116658 | JC → 无参考轴 | 1 / 1 | 找到了候选，但 reco_ref 为假。效率和区域保留率必须分开 |
| Jet8 | 0 / 624 | −108749 | PC+ → PC+ | 1 / 1 | truth_dr 为 1.29342，轨迹号 10 和 17，质量为 0.499651 GeV/c² |
| Jet12 | 1 / 319 | −88857 | 锥外 → JC | 1 / 1 | truth_dr 为 2.87974，属于迁入。只保存 truth 锥内粒子会丢掉它 |
| Jet20 | 0 / 48 | 32 | PC+ → 无候选 | 0 / 0 | 反 Λ，truth jet pT 22.4293 GeV/c，未重建也须保留 |

Jet5 的两个例子分别只有 5.178 和 5.174 GeV/c 的 leading truth jet。它们在小树中可见，之后会被 Jet5 的 [7,14) 事件拼接区间去除。由此可以检查事件级拼接与母粒子关联的先后关系。

## 5. 物理切选和分母怎样查

### 5.1 轨迹与 KFP 对应

1. `track_pairs` 用两条 daughter 的 G4 ID 分别查 `TrackTruthMatches`。对两个匹配集合做组合，两条权重都必须严格大于 15，且 reco ID 不同。通过的组合可以有多对。这里的权重描述轨迹匹配贡献，与 PYTHIA 截面权重无关。
2. `score` 检查母粒子种类、同一轨迹对、两条有符号的 daughter PDG。允许 KFP 与 truth 存储顺序相反。BC0、两条轨迹各有 MVTX 和 INTT 命中、KFP 选择及拟合质量范围统一归在 selection。质量范围对 Kshort 为 [0.4,0.6)，对 Λ 及反 Λ 为 [1.09,1.14) GeV/c²。
3. `select` 按两条权重的和从大到小选，冲突时每条重建轨迹和每个母粒子最多计一次。平局按输入序号处理。应监视 `alternatives`。全 OS 谱保留反射与本底，不能施加这个真值去重规则。

### 5.2 效率与 feed-down

信号来源选择在 `feed_down/origin.h`。Kshort 取 G4 primary 或直接母粒子为 primary K0、反 K0 的记录。Λ 与反 Λ 分开。G4 primary 且 xi_origin=1 进入暂定 primary 分母。xi_origin=2、3 分别表示带电和中性 Ξ 祖先，保留生成器已衰变和 G4 primary Ξ 衰变两类。其他 secondary、祖先不清及歧义记录另列。检查这部分对重建峰的贡献。这个定义没有排除所有可能的弱衰变。

对每一个物种、区域和分箱，先按 `mc/run28.tsv` 施加拼接并归一化，再对以下计数求比值。

| 计数 | 必须满足的条件 | 使用哪一层的分箱 |
|---|---|---|
| T | 已完整保存的目标末态，符合 primary 定义 | truth |
| A | T 且两条真值 daughter 的绝对 η 都小于 1.1，默认不额外设 pT 下限 | truth |
| M | A 且 pair | truth |
| K | M 且 selected | truth |
| F | T 且 selected，允许 daughter 从角接受度边界外迁入 | truth |
| Same | F 且在 reco 保留同一区域、V0 和 jet pT 区间 | truth 和 reco |
| R | selected 且属于 primary，含外部迁入 | reco |
| X | selected 且属于 charged Xi 或 neutral Xi | reco |

```
接受度              A / T
tracking            M / A
selection           K / M
三项乘积            K / T
含角接受度外贡献    F / T
分箱保留效率        Same / T
重建层 Ξ 比例       X / (R + X)
逐 bin 修正因子     T / (R + X)
```

使用 `mc/analysis.h` 的 `analyze_match` 查这些计数，使用 `mc/summarize.cc` 的 `measures` 查分母为零时的处理。质量拟合产额先按物种分别乘修正因子并除以分析确定的带电道分支比，再按 JC − PC/2 减除 UE，最后计算 (Λ+反Λ)/(2 Kshort)。这里 PC 为两个垂直锥的合并产额。代码保留单独的 PC+、PC− 便于核对。

### 5.3 后续哪些变化需要重做匹配

| 研究内容 | 是否需要重做 match |
|---|---|
| 更改各样本归一化、leading truth jet 拼接范围 | 不需要。match_events 保留所有原始输入事例，分母为切选前的 N_input |
| 改变 truth daughter 的接受度 pT 下限、检查已保存的来源标签及 UE 产额 | 不需要。可直接读取 match |
| 调整 truth-reco 权重阈值、BC0、硅切选、选择不同半径、换参考 jet 或 cone 定义 | 需要。小树压缩了匹配组合和 jet 列表，不能恢复完整关联 |
| 重新寻找未写入 G4Hits 的低动量 daughter | 现有合并和匹配均不能恢复。绝对接受度仍需检查原始真值保存率 |

事件曝光的计数位置在 `mc/analysis.h` 的 `Q,input`。同一个样本内使用 σ/N_input。先按权重累加分子和分母，再取比值。偶数段训练、奇数段验证，各自按其输入数归一化。Jet8 保留 QA，名义组合使用 MB、Jet5、Jet12、Jet20，leading truth jet 区间依次为 [0,7)、[7,14)、[14,21)、[21,32) GeV/c。见 [完整权重和修正说明](../mc/README.md)。

## 6. 运行路径及如何复查

原始输入、合并输出和匹配产物均位于 `/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28/<sample>/`。数据分析的 `analysis/out/.../matching/ntuple` 保持原状。合并单独准备，在所有原作业和清单验证通过后进行。每个样本 7 个通道，共 35 个合并作业。具体配置见各自 `merge/README.md`。本次没有提交正式合并或批量匹配作业。

在 `/sphenix/user/xyu3/LFJet/analysis` 下使用以下命令。每条命令由现有项目超时监督器管理。大批量扫描应使用计算资源。

```bash
# 检查编译及已知答案
bash mc/workflow.sh check

# 完整合并文件可用后，按样本生成小树
bash mc/workflow.sh match Jet5GeV
bash mc/workflow.sh match Jet8GeV
bash mc/workflow.sh match Jet12GeV
bash mc/workflow.sh match Jet20GeV
bash mc/workflow.sh match MB

# 全部样本的匹配文件齐全后，从小树计算各修正
bash mc/workflow.sh from-match out/run28_from_match

# 仅使用已有的正式块做部分样本 QA
bash mc/workflow.sh match-preview out/run28_partial
```

- 默认每个文件覆盖 500 段，含 50 万个原始事例。四个 Jet 样本各 20 个，MB 40 个，共 120 个。路径形如 `Jet5GeV/match/matched_000000_000499.root`。当前预览另放 `match/preview/`，不会加入这 120 个文件。
- 可以用 `--first 0 --count 500` 指定一个完整块，下一块从 500 开始。最终一块以实际目标数为限。并发任务须分配不重叠的范围。同名文件存在时会完整检查后跳过，范围重叠会报错。
- 平铺通道目录和原始段号目录都支持 `--source segments`，先核对该段唯一的完成标记及文件字节数。正式合并和匹配结果分别保留在 merge/final_20261215 和 match/final_20261215_eta11。不要混用两个不同选择版本的匹配文件。
- `from-match` 只开匹配文件，逐段检查事件数、版本、样本、阈值以及缺失或重叠块。`match-preview` 不要求满统计量，结果明确标为 preview，不能直接应用到 data。已有的 `workflow.sh merge` 是合并旧流程扫描缓存，与样本下的 Condor ROOT 合并是两个操作。
- 当前程序固定 R=0.4。若修改已经固化在匹配中的选择，应换输出位置，更新 `mc/match_io.cc` 的 schema_version 并重建匹配文件。不能将旧的 matched 文件直接用于新切选。

## 7. 本次验收记录

服务器 ROOT 6.32.06，每个样本各取 000000 和 000001 两段。在节点私有目录中合并 7 个通道，既验证当前段号目录，也验证临时模拟的通道平铺目录。表中 JC 和 PC 是 **拼接前** 以 truth_region 统计的母粒子行数，尚未套 primary 或分析 pT 条件。

| 样本 | match_events | matched_v0 | reco_os | JC | PC+ | PC− |
|---|---:|---:|---:|---:|---:|---:|
| MB | 2000 | 237 | 0 | 0 | 0 | 0 |
| Jet5GeV | 2000 | 1054 | 22 | 186 | 21 | 16 |
| Jet8GeV | 2000 | 1209 | 30 | 193 | 19 | 17 |
| Jet12GeV | 2000 | 1548 | 35 | 254 | 31 | 32 |
| Jet20GeV | 2000 | 1613 | 42 | 338 | 21 | 29 |

总共 10,000 个输入事例。七通道合并文件合计 59,483,462 字节，匹配文件合计 1,058,546 字节，约为前者的 1.78%。这只是小样本实测，包含未用于匹配的 LS 合并文件，不能直接外推全样本大小或速度。

逐字节比较了原版直接计算、新版直接计算、分段原始文件生成小树再计算、合并文件生成小树再计算四条路径。weights、qa、bins、factors、geometric_acceptance、tracking_efficiency、selection_efficiency、feed_down、response、mass、closure 共 11 个 CSV 均一致。也验证了缺段、重复区间和匹配阈值不一致的拒绝逻辑。该测试检验文件组织和计数的一致性，物理闭合还需完整统计量和独立质量拟合。

## Run 28 合并完成标记

如果样本下没有某个分段的独立 JSON，原始读取器会在该样本的 `merge/segments.jsonl` 中查找对应的单行记录。已核验的合并索引按段号从 0 连续排序，每行包含原标记的全部字段。一个样本的行偏移只扫描一次。单段标记有误时直接报错，不能用历史记录掩盖错误。首轮正式合并的 60,000 段与新的配置测试单独管理，不能将其他配置的作业当作原始生产。
