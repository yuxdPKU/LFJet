# Run 28 pp 模拟的离线修正

从 `/sphenix/user/xyu3/LFJet/analysis` 运行。入口为 `mc/workflow.sh`，调用项目已有的进程组超时监督器，加载与本批生产一致的 new.5 环境。这个流程只读重建文件，不提交 Condor，不改 `macro/`、`src/` 或已安装库。

## MC 专用合并和匹配路径

新流程先将本轮各通道合并，再在 hftg01 各样本的 `match/` 下生成小型匹配树，后续运行 `bash mc/workflow.sh from-match out/run28_from_match` 直接计算修正。见 [匹配代码审核、实例和运行命令](../matching/README_MC.md)。下方 `full`、`preview`、`prepare` 和 `merge` 仍是直接读取原段号目录的对照流程。

## 源码和入口

离线分析使用 C++ 和 ROOT。用 `make -C mc` 编译 `mc/lfjet_mc`，用 `mc/lfjet_mc --help` 查看各子命令。依赖 ROOT（含 RooFit）、Boost.JSON 头文件和 OpenSSL libcrypto。服务器的 new.5 环境已经提供这些依赖。建议从下方的 `workflow.sh` 运行，脚本负责环境和命令编排，项目原有的 Python 监督器仅负责超时和进程组回收。

| 入口 | 作用 |
|---|---|
| `mc/manifest.cc`、`mc/manifest.h` | 检查生产清单、分段、版本和文件大小 |
| `mc/run.cc`、`mc/campaign.h` | 校验输入、分块读取、管理缓存和合并 |
| `mc/reader.cc`、`mc/analysis.h` | ROOT 事件读取和逐事例计数 |
| `mc/summarize.cc` | 加权、三阶段效率、feed-down、迁移和匹配计数 closure |
| `mc/export_root.C` | 将 `bins.csv` 转为 ROOT 直方图 |
| `plot/plot_mc.C` | 绘制样本拼接和效率 QA |
| `closure/fit_mass.C` | 独立验证样本的质量拟合和闭合检查 |
| `ratio/apply_mc.C` | 从 data 的 `fit_summary` 读取产额并应用修正 |
| `mc/test.cc`、`mc/test_tables.cc` | 测试分段范围、物理选择、加权和闭合 |

四个 `.C` 文件也可以单独在已由监督器启动的 ROOT 中使用。下列路径相对于 `analysis/`。数据修正所需的两个带电衰变分支比应由分析者指定。

```cpp
.L mc/export_root.C
export_root("out/run28_mc/tables", "out/run28_mc/tables/corrections.root")
.L plot/plot_mc.C
plot_mc("out/run28_mc/tables", "out/run28_mc/tables/plots", "pt5_inf")
.L closure/fit_mass.C
fit_mass("out/run28_mc/tables/mass.csv", "out/run28_mc/tables/factors.csv", "out/run28_mc/tables/fit_closure.csv")
.L ratio/apply_mc.C
// apply_mc(ksFits, lambdaFits, factors, output, brKS, brLambda, "all")
```

## 运行

```bash
bash mc/workflow.sh check
bash mc/workflow.sh preview out/run28_preview
bash mc/workflow.sh full out/run28_mc
```

- `check` 编译 C++，验证匹配、边界、迁移、权重和 closure 的已知答案。
- `preview` 仅纳入通过校验的已完成段。缺段结果仅用于 QA，早完成的作业可能偏向低多重数。没有完成段时不产生新修正表。
- `full` 要求五个样本的 60,000 个分段齐全，共 60,000,000 个事例。它生成清单、扫描、合并、导出 ROOT 直方图并执行质量拟合 closure。单次默认最长 21,600 秒，可用环境变量 `LFJET_TIMEOUT` 设置有限时限。超时后用同样的命令续跑。建议在批处理计算资源上执行大规模扫描。
- 并行时先运行一次 `bash mc/workflow.sh prepare out/run28_mc` 生成扩容后的清单。用同一清单和可执行文件分别执行 `bash mc/workflow.sh shard out/run28_mc 0 20` 到 `bash mc/workflow.sh shard out/run28_mc 19 20`，完成后执行 `bash mc/workflow.sh merge out/run28_mc`。同一目录只能有一个合并进程。缺失任何需要的缓存块都会阻止合并。
- 每 50 个同一样本的分段为一个缓存块。清单中相同的样本和段号只能出现一次。缓存键覆盖二进制、匹配阈值、daughter 接受度参数、路径、生产版本及拼接边界。更换输入文件内容时应换工作目录。合并只取本次清单指定的块。新一轮输出放在 `tables/`，原有表格保存在同级 `previous-*/`。
- 如需单独检查 100 事件测试目录，先在设置好环境的监督器下运行 `mc/lfjet_mc manifest --pilot DIRECTORY --out out/pilot.tsv`，然后运行 `mc/lfjet_mc run --manifest out/pilot.tsv --work out/pilot`。该模式限 MB 的 0 号段，禁止与生产清单混合。

## 输入和样本归一化

清单在 `/sphenix/u/xyu3/hftg01/LFJet/pp_sim_run28/<sample>/` 下读取 `manifests/<segment:06d>.json`，也可读取原有的 `<segment:06d>/_SUCCESS.json`。同一段只能有一种完成标记。平铺清单的第 4 列指向样本目录，从通道目录精确查找指定段的文件，忽略 `inReconstruction/`。旧清单保留原来的六位段号路径也可读取。只使用已提交的范围，核对 Run 28、输入 DST、有效事例数、生产版本及 ROOT 文件清单和字节数。忽略未发布和历史目录。事件键由样本、run、段号和 event 组成，单段读入时以 `truth_jet` 建立完整事例表。下游缺少 reco jet 行或 KFP 候选时仍保留分母。空的或未产生的 OS 候选流须与生产清单一致。

`run28.tsv` 采用本分析提供的 sPHENIX jet substructure wiki 截图中 **Run 28，0 mrad，PYTHIA，单次相互作用** 的截面和 R=0.4 拼接表。MB 使用 0–19,999 号段，四个 Jet 样本各使用 0–9,999 号段，每段 1,000 事例。表中的事例数只用于核对本轮全量生产预期。

| sample | 截面 pb | 本轮计划事例数 | 本轮完整时每事例 pb | leading truth jet pT GeV/c |
|---|---:|---:|---:|---|
| MB | 4.1970e10 | 20,000,000 | 2098.5 | [0,7) |
| Jet5GeV | 1.3878e8 | 10,000,000 | 13.878 | [7,14) |
| Jet8GeV | 1.3013e7 | 10,000,000 | 1.3013 | 单独 QA |
| Jet12GeV | 1.4903e6 | 10,000,000 | 0.14903 | [14,21) |
| Jet20GeV | 6.2623e4 | 10,000,000 | 0.0062623 | [21,32) |

参考 `plot/plot_mc.C` 输出的 `tables/plots/leading_truth_jet.png` 检查拼接边界。默认的 `v0_corrections.png` 画出 JC 和 PC 的接受度、总候选效率、Ξ 占比和修正。`--jet-group` 允许单独选择 jet 分组。

实际每个样本的权重为 `w = sigma_pb / N_input`。N_input 是该样本本次使用的全部输入事例数，在拼接、顶点、jet、候选选择之前统计。预期每个样本 `sum w = sigma_pb` 只在拼接前成立。使用实际输入数已经处理了不同曝光，MB 不再额外除以二。对每个分箱先分别相加带权计数，再取比值。保存 `sumw2` 及 `neff = sumw^2 / sumw2`。同事例多候选的协方差未包括在内。

逐事件在完整 `truth_jet_r04_pt` 中找最高 pT，无 jet 记 0。拼接在 jet 筛选之前进行。当前没有 Jet30，32 及以上单列越界统计。Jet8 未给出互斥边界，完整扫描并单独归一化。确认边界后可改 TSV，名义区间必须首尾连续且不重叠。wiki 的未校准 reco jet 上限为初步值，MB、Jet5、Jet20 分别是 14、24、59。统计 `jettree` 已保存 raw jet 超限的事例数作诊断，不裁掉事例。Jet10、Jet15 的上限不可移用于 Jet8、Jet12。

## 计数定义

- 使用 `include/jet_mass_spectra.h` 的 `eligible_jet`、`pc_reference_jet` 和 `jet_region`。分别在 truth 和 reco 选择正能量、pT 大于 5 的最高 pT 合格 jet，reco 使用校准值。JC 和两个 PC 均为 R=0.4，距离严格小于 0.4。两 PC 与参考 jet 同 η，方位角相差正负 π/2。要求完整锥在 |η|≤1.1 内。任意 PC 与另一合格 jet 中心距小于 0.8 时不使用这一组锥。MC 不要求数据 GL1 触发。
- V0 方向取母粒子。沿用数据的 8 个 pT 区间和边界处理。jet 分组为 `pt5_inf`、`pt5_10`、`pt10_inf`，分别对应 >5、(5,10] 和 >10。汇总组与子组不可相加。额外的 `Inclusive/all` 用来诊断与 jet 无关的重建损失。
- `truth_v0` 已选择同一衰变顶点、完整保存的 π+π−、pπ− 或反粒子末态。Kshort 接受 G4 primary 或直接母粒子为 primary K0 或反 K0。Λ 与反 Λ 分开。暂用 G4 primary 且 `xi_origin=1` 定义无已识别 Ξ 的信号。已标记的带电或中性 Ξ 分开计数，允许生成器已衰变或 G4 链追溯到 primary Ξ。其余 secondary 和祖先信息不足者分别列为 `Other`、`Unknown`，不自动归入 primary。此定义仍需评估其他弱衰变及材料来源。
- `A/T` 是两条 truth daughter 都满足 |η|<1.1 的角度接受度估计。默认不附加 truth pT cut。`mc/lfjet_mc run --daughter-pt` 仅影响接受度诊断。它不等价于穿过特定硅层的几何概率。
- `tracking_efficiency/matching.h` 从两条 truth daughter 出发，要求不同 reco ID，各自 `match_weight > 15`。这是参考 PPG-16 的初始值，可通过 `--min-weight` 调整。ID 0 有效，匹配权重与事例截面权重相互独立。这一步在质量和硅命中选择之前计数。
- `selection_efficiency/selection.h` 将 BC0 和硅命中要求统一计入 selection。每条轨迹均须有效 BC0、nMVTX≥1 且 nINTT≥1。与数据保持相同的 OS 选择和质量拟合范围。通过两轨 ID、带符号 daughter PDG 和同一 truth mother 匹配，拒绝错误质量假设。出现多个竞争候选时按两轨贡献和从高到低保留，每个母粒子和 reco 轨迹最多使用一次，平局按输入次序。全 OS 质量谱保留所有通过数据选择的候选。
- `T → A → M → K` 在同一 truth bin 内依次施加 daughter 角接受度、双轨匹配和最终选择。三项效率为 `acceptance = A/T`、`tracking = M/A`、`selection = K/M`。分母均非零时乘积是 `inside_efficiency = K/T`。原表中的 selection 为 K/S，新旧定义不能混用。当前表和 ROOT 不再输出 B、S、bc0 和 silicon 单项。并行计数 `Pair, F` 不预先施加 daughter 的 truth 接受度。总候选效率 `efficiency = F/T` 包含接受度外重建成功的贡献 `F-K`。用 `Same/T` 检查留在同一测量分箱内的比例。`R` 为在 reco 区域和分箱内找到的 primary，包含迁入，通常与 F 不等。

## 修正和 closure

在物种、jet 分箱、V0 分箱和 JC 或合并 PC 内单独计算。令 X 为选中 reco 层的带电和中性 Ξ 之和。数据拟合产额 Y 的初步修正定义为

```
f_Xi = X / (R + X)
C = (1 - f_Xi) T / R = T / (R + X)
Y_corrected = Y C / BR
Y_jet = Y_corrected(JC) - Y_corrected(PC) / 2
ratio = (Y_jet(Lambda) + Y_jet(LambdaBar)) / (2 Y_jet(Kshort))
```

表中 `primary_bin_factor` 为 T/R，`primary_fraction` 为 1−f_Xi。`xi_truth_fraction` 是目标衰变 truth 层的相应比例，和 reco 层的 `xi_fraction` 分开保存。C 是包含迁移的逐 bin 模型修正，依赖 MC 先验。独立响应表用于评估是否需要展开。零分母和无统计量的修正为 NaN。`Other` 和 `Unknown` 对峰的贡献尚未扣除。PC 合并组先合并计数再求修正，与现有两个 PC 合并拟合一致。只有两个 PC 和 JC 都有效且等面积时才使用 1/2。分支比只除一次。目标带电道 closure 内不除分支比。

偶数段训练，奇数段验证，两份在每个样本内各用自身的 N_input。先比较独立验证段的 `C_train (R+X)_test` 与 `T_test`，再比较扣 UE 后的各物种和比值。第二层使用所有通过选择的 OS 候选做分箱质量拟合，单高斯加二次 Bernstein 背景，检查拟合产额与匹配数的差异。它可暴露错配、重复、反射及其他来源。检查 fit 状态及有效统计量。`ok` 表示数值可用，物理闭合仍须判断与 1 的偏离。

| tables/ 内的文件 | 主要用途 |
|---|---|
| weights.csv、qa.csv | 检查曝光、拼接前 leading jet 谱、越界、匹配、G4 与 HepMC 及 DecayFinder 的覆盖 |
| geometric_acceptance.csv、tracking_efficiency.csv、selection_efficiency.csv | 三阶段条件效率及分子分母 |
| feed_down.csv、factors.csv | 分来源计数、Ξ 占比和与数据匹配的 JC、PC 因子 |
| bins.csv、corrections.root | 完整计数及直方图。ROOT 目录按样本、fold、物种、jet 组和区域组织 |
| response.csv | 互斥的 truth 到 reco 区域、jet 组和 V0 pT 迁移。`lost` 为无合格候选，`out` 为未进锥，bin −1 为超出 V0 分箱 |
| mass.csv、closure.csv、fit_closure.csv | 所有 OS 的带权质量谱、匹配数 closure 及独立质量拟合 closure |
| provenance.json | 本次清单、程序哈希、阈值及配置 |

验证后用 `bash mc/workflow.sh apply out/run28_mc --br-ks "$BR_KS" --br-lambda "$BR_LAMBDA" --jet-group all` 读取已有数据拟合。BR 取分析确认的带电末态分支比。默认读取 `out/merged_all_20261208/run3pp/calofitting/fit/R04`，可用 `LFJET_FITS` 指定同一选择下的文件夹。输出 `corrected_data.csv`。当前仅传播假设独立的拟合统计误差。未纳入 MC 有限统计、锥间协方差和系统误差。

## 质量谱测试的含义

用于检查程序的 Kshort 测试谱有 200 个质量 bin，范围为 0.4–0.6 GeV/c²。先用均值 0.4976、宽度 0.005 GeV/c² 的高斯分布填入期望总量 9,000，加上线性背景并逐 bin 取整，再对每个计数赋权 2，得到取整前加权信号期望 18,000。这里的 2 仅用于测试，实际生产使用上表的截面权重。服务器 ROOT 6.32.06 的拟合给出约 17,986 ± 242。误差来自带权拟合的协方差。这个确定性输入只检查模型、权重、归一化和拟合接口。真实产额和闭合程度仍要用独立生产分段检查。

## 正式使用前的检查

1. 核查 Run 28 的 truth 保存完整性。旧 G4Hits 可能缺低 pT daughter，重跑 tracking 无法找回。HepMC 与 G4 按事例、embedding、barcode、带符号 PDG 交叉核对，DecayFinder 按 decay_pdgs 识别。HepMC 来源包含其他末态，简单比值不能解释为重建效率。
2. 检查来源未知比例、重复候选、未记录的匹配行、raw jet 高尾、迁入和有效统计量。用 `response.csv` 查看 jet 分箱和区域迁移，尤其关注不再是相同 leading jet 的事例。先看 JC、PC+、PC− 再看 JC−UE。
3. 这里只实现以已记录目标衰变为条件的修正。缺失的 truth、其他弱衰变、材料背景、触发或顶点效率以及显著的 jet 迁移都可能需要额外处理。所有数据结果在这些验证通过前只作研究用。

## Run 28 正式样本与数据输出

在 analysis 目录执行 bash mc/workflow.sh apply final_20261215 即可在临时目录重算数据修正并核对已发布表。不会提交作业或覆盖已有结果。正式数据输入为 out/merged_all_20261208/run3pp/calofitting/fit 的 R04 和 inclusive/BC0。校正数据输出在该数据集的 corrected/R04/final_20261215/ 中。

正式样本 out/MC/final_20261215/eta11/ 使用完整 60,000 段，包括 20,000 段 MB 和各 10,000 段的四种 Jet 模拟。Jet8 为独立检查，其余四样本分别按切选前曝光归一。独立重建检查在 out/MC/run28_controls/ 中，不进入正式分子或分母。

正式合并基于原生产代码。分析使用 |ηjet|<1.1、|ηV0|<1.1，保持垂直锥重叠 veto。两条真值 daughter 均有 |η|<1.1 才进入 A。双轨 M 要求各自超过 15 个贡献 cluster 且对应不同轨迹。F 包括超出 daughter 真值接受度的匹配候选。数据修正使用同分箱 T/(R+X)，不再叠乘 F/T。正式样本覆盖完成不代表质量谱闭合通过，空谱和低有效统计量分箱保留诊断状态。

## Run 28 合并完成标记

如果样本下没有某个分段的独立 JSON，原始读取器会在该样本的 `merge/segments.jsonl` 中查找对应的单行记录。已核验的合并索引按段号从 0 连续排序，每行包含原标记的全部字段。一个样本的行偏移只扫描一次。单段标记有误时直接报错，不能用历史记录掩盖错误。首轮正式合并的 60,000 段与新的配置测试单独管理，不能将其他配置的作业当作原始生产。
