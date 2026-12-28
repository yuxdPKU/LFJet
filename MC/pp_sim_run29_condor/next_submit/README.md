# Run 29 下轮 merge 与 match 模板

这是独立的 GPFS 提交模板，未入队。保留原版 merge/run29.dag 依赖和 merge/items.tsv。这四份提交文件使用现有冻结版本的共享执行脚本、二进制文件和 full_40000 命名，仍会访问原有结果路径。当前结果已存在，请勿直接重跑。新生产先冻结新输入与代码摘要，检查输出版本、索引缓存和结果冲突，并同步更新脚本内的固定路径。

控制目录与作业 initialdir 为本目录，标准输出和错误日志位于本目录 logs/，事件日志位于提交机 /tmp/，ROOT 产物仍由原执行脚本写入 TG01。所有 worker 使用 GPFS 绝对路径，关闭 Condor 文件传输。保留原始 CPU、内存重试与上限、运行超时、异常退出和 DAG 验收依赖，并对已启动后回到 Idle 的作业保留内存驱逐例外。

新版本在提交节点先对 index.sub 和各类 DAG 节点做 condor_submit -dry-run，对依赖使用 condor_submit_dag -no_submit -maxjobs 64 run29.dag，控制文件请写入全新预检目录。实际运行须另获授权。先验证 160 份索引分片，再运行各样本的组装、8 个合并节点、验收及 20 个匹配节点。index.sub 未包含在 DAG 中。
