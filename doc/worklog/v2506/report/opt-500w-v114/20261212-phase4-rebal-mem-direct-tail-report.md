# opt-500w-v114 Phase 4 Wave 2 换主内存与直通采样技术报告

2026-12-12 · bjm8 `amd_9755-m83` · `phase4-p2-bjm8-01`

**总判为未达标/受阻收口。** 九臂均完成 500 步，求解、物理、绑核及内部机制检查均达标。监控脚本遗漏 cgroup v1 分支，九臂均无节点级内存样本，冻结的同机峰值 **≤105%** 门禁无法验收，候选放行失败。按决策卡 `dc-20261212-p4p2mem` 确认不再补跑，直接收口。候选 `cand-v114p4s-20261212` 暂留隔离态，暂不合入主树和生产 `$D`。决策来自本次委托记录，所列归档未见决策卡原件。 [冻结计划 v1.0-frozen](../../plan/opt-500w-v114/20261212-phase4-rebal-mem-direct-tail-opt.md) · [轻量清单](evidence/bjm8-p4-p2-manifest.json)

| 档位 | 臂 | ClockTime 10→490（s） | 相对同作业 IFB | 实际换主次数 | 节点 cgroup 峰值 / IFB |
|---|---|---:|---:|---:|---|
| 8×64 | IFB | 284 | 对照 | 3 | 缺样 |
| 8×64 | PkgAll | 245 | −13.73% | 2 | 缺样 |
| 8×64 | PkgAll+M1M2 | 245 | −13.73% | 2 | 缺样 |
| 8×64 | PkgAll+M1M2+F1F2 | 244 | −14.08% | 3 | 缺样 |
| 8×64 | PD-next2（诊断） | 243 | −14.44% | 3 | 缺样 |
| 16×32 | IFB | 245 | 对照 | 3 | 缺样 |
| 16×32 | PkgAll | 225 | −8.16% | 3 | 缺样 |
| 16×32 | **PkgAll+M1M2+F1F2** | **234** | **−4.49%** | **4（多了第 400 步）** | **缺样** |
| 16×32 | PD-next2（诊断） | 224 | −8.57% | 3 | 缺样 |

| 关键对照 | 原值 → 实测值 | 可确认结论 |
|---|---|---|
| 16×32 同作业 PkgAll → 全开 | 225 → **234 s（+9 s，+4.00%）** | 全开臂第 400 步额外换主，变更 47,363 个单元，迁移 2,287,309 个粒子。 |
| PD-next2 换主局部快照 | 160 组 rank×步×轮的 `postReleasePreUnpack.sendBufBytes` 均为 0 | 提前释放已发生。净接收 rank 的 `unpackNewBlocks` 仍非零，例如 8×64 r7 为 687、16×32 r6 为 570。 |
| 同机节点内存证据 | Wave 1 PkgAll 为 108.40%（8×64）、98.90%（16×32） → Wave 2 两档均缺样 | Wave 2 的 IFB 与各臂都无样本，无法确认压降、旧尖峰复现或 ≤105% 合规。 |

上表的变化率由原始整秒差与同作业 IFB 复算，原汇总的正式变化率字段因门禁失败留空。计时为单轮观测，诊断臂仅供定位，本轮无正式加速结论。 [九臂汇总](evidence/bjm8-p4-p2-summary.csv) · [换主记录](evidence/bjm8-p4-p2-dlb.csv) · [D1 四点快照](evidence/bjm8-p4-p2-d1-snapshots.csv) · [原始节点内存表](../../../../../worklog/log/opt-500w-v114/phase4-p2-bjm8-01/collected/archive/memory.csv)

## 五项 worktree 基线与候选实现

| 基线项 | 归档核对 |
|---|---|
| 工作树 HEAD | 主树 `bca0e92360323a33454ff5c632799781b7aeb9e3`，隔离树 `.worktrees/opt-500w-v114` 的 detached HEAD 为 `a606c70e4c9aca5894be68b3e36f7b334c1c4dc3`。 |
| 业务基线 | 累计源码审查相对主树 `bca0e923`。实测用同一候选二进制内的 IFB 和 PkgAll 作对照。IFB 保留已有入口和直通采样优化，PkgAll 再启用 Wave 1 的 N1–N5。 |
| 开工前快照 | 冻结记录为 Wave 1 累计 12 个业务文件、0 个未跟踪文件。归档开工补丁 SHA-256 为 `336374836f9891581101d6bcb7411acf991421bbf18f75a179be21ec0718c2c8`。 |
| 本轮增量 | `dsmcReplicatedMesh.{H,C}`、`dsmcVolFields.{H,C}`、`dsmcCloud.{H,C}` 共六文件。增量补丁 SHA-256 为 `73d6e245f4d29410b082c12a80f297db22c0b580a1668a226d2fd22605595acf`。 |
| 实测版本 | 累计补丁 SHA-256 为 `05472c8e9854803ea99858794cafd1b3482b11a2994b8e71f1457273998a402a`，与隔离树相对主树的业务 diff、开发归档和 m83 构建源补丁一致。WSL 和 m83 各自核验六件平台产物。 |

M1 仅在 flat 批量换主中提前删除本轮已打包的出站粒子，统一推进删除游标并校验收发与粒子数守恒。M2 在解包前等待本轮发送请求完成，释放发送缓冲容量。F1 在原直通平衡路径计入活跃单元固定权重（实测 24，默认 0），覆盖 base-vib 与通用路径。F2 在 owner 检查后缓存 owned 索引，粒子数查询与 `dsmcN_` 入口仍接收全局 cell。M1、M2、F2 和 D1 默认关闭。D1 记录每 rank 开关及命中、采样线程实际 team 与负载，以及换主四点的本地缓冲容量和 arena 指标。 [Wave 1 补丁](evidence/phase4-p1.patch) · [Wave 2 累计补丁](evidence/phase4-p2.patch) · [Wave 2 增量补丁](evidence/phase4-p2-delta.patch) · [开发记录](../../../../../worklog/log/opt-500w-v114/phase4-p2-dev/phase4-p2-delta-note.txt) · [m83 六件 SHA](evidence/bjm8-p4-p2-m83.sha256)

开发归档保留了首次 WSL 构建退出 20（3 件未重建库未通过新旧检查）、强制重建和 reconstruct 补编退出 0、六件路径与 `ldd` 校验及三个 `-help` 退出 0。主树六件 SHA 前后一致。50 步开发冒烟在第 40 步换主，`nChanged=1974`，两 rank 均命中新开关，50/50 步无 stuck。m83 构建归档为 `VERIFY_OK`，八目标均为 PASS，探针退出 0。六件清单与两档候选清单及九份逐臂运行清单逐条一致。 [开发构建和冒烟记录](../../../../../worklog/log/opt-500w-v114/phase4-p2-dev/phase4-p2-delta-note.txt) · [m83 构建归档](../../../../../worklog/log/opt-500w-v114/phase4-p2-bjm8-01/collected/archive/build/)

## 三轮 WSL 独立验证

三轮统计回归使用静态网格 `zb-cylinder-react-validate`、2r×4t、种子 412153，并在第 40 步强制换主。统计门槛依次为打印帧粒子数 <0.05%、打印帧能量 <0.05%、打印帧累计碰撞 <0.20% 和末帧单步碰撞 <2.0%，另要求全帧 stuck=0。以下保留各轮原判。

- **local-01（整体失败）。** M1/M2 八组四态共 **32/32** 通过，覆盖 4096/4097 与 1/4 线程、确实发生的多轮迁移和批间 compact、send-only、recv-only、旁观、零迁移、extended、BatchMB=0。串行核对含 origId 的写盘字段，并行核对物理字段与粒子顺序并单验 ID 唯一性及计数。F1/F2 六组 **6/6** 的五个宏量场逐字节一致，含 base-vib/通用、稀疏/单大 cell、不同物种覆盖、owned/resident、换主后采样及隔离的空云。负权重和越界值被拒绝，文本 NaN/Inf 在字典转换被拒，注入 IEEE 非有限值另命中业务守卫。
- **local-01 的反例。** 常规 WSL 空云保留 `FOAM_SIGFPE` 时，既有 `dsmcDynamicLoadBalancing::update()` 计算 0/0，退出 255。四个空云采样臂仅在关闭该浮点陷阱的隔离专项通过，保留 `Maximum imbalance = -nan%`。两个通用路径初版附加热流夹具的张量未分配错误也保留，各四态退出 1。100 步三臂求解均退出 0，绑核与 D1 检查通过。全开、PD-next2 累计碰撞分别为 703,573、704,656，IFB 为 706,236，绝对差 **0.377069%、0.223721%**，均超过 0.20%。其余三项符合门槛。 [local-01](evidence/phase4-p2-local-01.json)
- **local-02（整体失败）。** 300 步三臂共 90 帧，均退出 0、无 stuck。全开臂四项偏差按上述顺序为 **0.023724%、0.035224%、0.024346%、0.130991%**，全部达标。PD-next2 第 200 步能量从 IFB 的 0.0018054022583154632 变为 0.0018044251914316716，相对差 **0.054119%**，超过 0.05%，为本轮唯一门禁失败。 [local-02](evidence/phase4-p2-local-02.json)
- **local-03（闭合）。** 输入逐字节一致、启动配置一致的 `IFB-1` 与 `IFB-2` 自重复，另加全开与 PD-next2，共四臂均退出 0、120 个打印帧均无 stuck。两候选对 IFB-1 的 300 步正式比较通过。七对比较按 100/200/300 三窗口、四指标合计 **84/84** 达标，含 IFB 自重复、IFB-2 对照与双 IFB 逐帧均值对照。IFB 自重复在 300 步窗口的四项偏差为 **0.029133%、0.033018%、0.027302%、0.141915%**，说明相同输入下有统计波动。严格阈值等值拒绝及零差通过的反例回放通过。首两轮超限仍保留，现有重复数不足以单独估计开关的统计影响。 [local-03](evidence/phase4-p2-local-03.json)

## bjm8 门禁与九臂归因

冻结方案 1 使用 500w 静态网格、500 步、每臂 50 帧、种子 412153。两档均独占双节点 512 核。8×64 额外设 M1M2 单独归因臂，PD-next2 打开 D1 和阶段诊断。九臂的 `solver.exit` 和 `run.exit` 均为 0，450 个归档打印帧全部无 stuck，合计 26 次实际换主。104 条 rank 记录逐臂核对，`openmpThreads`、`OMP_NUM_THREADS`、绑核域宽度相等，每机核号 0–255 各覆盖一次，独立绑核与分 rank 日志完整，求解输出无绑核混入。开项命中、关项为零，允许无本地工作的 rank 零命中。两档原比较器与独立复核的九臂唯一报错均为节点内存证据缺失，逐臂 `verify.exit=1`。 [逐 rank 证据](evidence/bjm8-p4-p2-ranks.csv) · [DLB 事件](evidence/bjm8-p4-p2-dlb.csv) · [原比较器、独立 audit 与逐臂日志](../../../../../worklog/log/opt-500w-v114/phase4-p2-bjm8-01/collected/archive/)

| 物理对照（组内最大绝对相对差） | 末帧粒子数 | 末帧能量 | 末帧碰撞 | 打印帧累计碰撞 |
|---|---:|---:|---:|---:|
| 8×64 对同作业 IFB | 0.0007943% | 0.0025639% | 0.0840849% | 0.0175284% |
| 8×64 对历史 GW（6504776） | 0.0007900% | 0.0018564% | 0.1246250% | 0.0264381% |
| 16×32 对同作业 IFB | 0.0007010% | 0.0025852% | 0.0824827% | 0.0211440% |
| 16×32 对历史 GW（6504778） | 0.0044327% | 0.0022651% | 0.1190047% | 0.0139238% |
| 冻结门槛（严格小于） | 0.05% | 0.02% | 0.20% | 0.20% |

8×64 的 PkgAll → M1M2 → 全开为 245 → 245 → 244 s，后者比前两臂多一次第 300 步换主。16×32 的全开臂比 PkgAll 慢 9 s，第 400 步是同组唯一额外实际换主。rank 0 的第 390→400 步 ClockTime 从 PkgAll 的 206→210 s 变为全开臂的 213→219 s。全开臂在这十步多用 2 s，到第 390 步时已落后 7 s；这次额外换主与回退相伴，两臂更早的迁移量也有差异，9 s 总差无法单独归因于第 400 步或某一开关。 [九臂原始计时](evidence/bjm8-p4-p2-summary.csv) · [DLB 事件](evidence/bjm8-p4-p2-dlb.csv) · [16×32 原始 rank 日志](../../../../../worklog/log/opt-500w-v114/phase4-p2-bjm8-01/collected/archive/16x32/)

### 换主内部内存

两档 PD-next2 在步 100、200、300 实际换主，轮数分别为 3/2/1、3/3/1。共 640 条四点快照。以启用臂计数求和，8×64 的 M1M2 单独臂提前删除 48,309,521 粒子、释放 5,797,142,520 B。两档 PD-next2 分别提前删除 49,241,732、92,760,040 粒子，释放 5,909,007,840、11,131,204,800 B。释放量是跨步与轮累计。所有 `postReleasePreUnpack` 快照的发送容量已降到 0；`earlySendWait` 的单条最大值在两档分别为 0.0415 ms 与 35.116 ms。非末轮的 `postReturn` 仍可见供后续轮次使用的接收容量。

提前删除可提供可复用槽位，净接收侧仍可能新增块。8×64 的步 100、轮 0、r7 打包时发送/接收容量为 1,257,120 / 344,411,160 B；解包后新增 687 个块。16×32 的步 200、轮 0、r6 为 401,646,000 / 698,089,800 B；解包后新增 570 个块。局部容量、arena 槽位和累计释放量支持机制命中，无法测得节点同时驻留的峰值。冻结计划引用的历史峰值和理论压降只能作为待验证假设。 [逐 rank 命中](evidence/bjm8-p4-p2-ranks.csv) · [四点原始快照](evidence/bjm8-p4-p2-d1-snapshots.csv)

### 直通采样线程尾差

| 历史诊断对象（Wave 1 PD-next → Wave 2 PD-next2） | 线程最大累计（s） | 线程均值累计（s） | 最大/均值 | 全 rank 最坏比 |
|---|---:|---:|---:|---:|
| 8×64 r4 | 23.392 → 16.338 | 12.617 → 12.215 | 1.854 → 1.338 | 1.854（r4）→ 1.398（r7） |
| 16×32 r7 | 21.340 → 17.961 | 13.061 → 14.676 | 1.634 → 1.224 | 1.675（r15）→ 1.449（r0） |

这一诊断对照显示尾差收窄，16×32 r7 的均值同时上升。两轮的换主、粒子与活跃单元分布有变化，本轮也无 F1、F2 各自独立的 bjm8 计时臂，现有数据不足以拆分两项贡献。第 500 步 D1 的 `preBarrierA / midMig / postBarrier` 跨 rank 累计极差从 Wave 1 的 37.36 / 18.62 / 16.52 s 变为 32.03 / 15.00 / 13.91 s（8×64），从 33.22 / 9.93 / 13.78 s 变为 33.03 / 8.18 / 15.33 s（16×32）。16×32 后段极差上升，累计极差也不能当作墙钟收益。 [Wave 1 技术报告](20261212-phase4-barrier-serial-report.md) · [Wave 1 内存](evidence/bjm8-p4-p1-memory.csv) · [Wave 1 线程诊断](evidence/bjm8-p4-p1-diagnostics.csv) · [Wave 2 线程诊断](evidence/bjm8-p4-p2-diagnostics.csv) · [Wave 2 D1 极差](evidence/bjm8-p4-p2-d1-extrema.csv)

## 脚本事故复盘与防复发硬规矩

Wave 1 已验真的 `p4next_job.sh` 在遍历 `/proc/self/cgroup` 时同时处理 v1 与 v2。Wave 2 的 `p4p2_job.sh` 在这段分派里恰好删掉一行，归档脚本对照如下。

```diff
                 '') mount=/sys/fs/cgroup; file=memory.current ;;
-                *memory*) mount=/sys/fs/cgroup/memory; file=memory.usage_in_bytes ;;
                 *) continue ;;
```

bjm8 的 v1 memory controller 行因缺少此分支落入 `continue`，无法找到作业 cgroup 文件。`current` 为空，子进程在 `set -e` 下于 `[[ -n "$current" ]]` 退出 1，连 TSV 首样本都没写出。九臂各自的 `monitor.stdout` 均记录两节点的采样任务退出 1。外层虽然发现 `memory sampler exited before ready` 和 `memory sampler readiness incomplete`，仍调用求解、随后把监控非零退出记为警告。归档三个 `memory.csv` 均仅有表头，预期的 18 条“臂×节点”曲线全部缺失，两份求解作业在比较阶段退出 1。Wave 1 的原始 TSV 可直接看到实际读取的是 `/sys/fs/cgroup/memory/…/job_6508603/memory.usage_in_bytes`。 [Wave 1 脚本](../../../../../worklog/log/opt-500w-v114/phase4-p1-bjm8-01/collected/archive/8x64/p4next_job.sh) · [Wave 2 脚本](../../../../../worklog/log/opt-500w-v114/phase4-p2-bjm8-01/collected/archive/8x64/p4p2_job.sh) · [Wave 1 原始采样](../../../../../worklog/log/opt-500w-v114/phase4-p1-bjm8-01/collected/archive/8x64/) · [Wave 2 慢例监控输出](../../../../../worklog/log/opt-500w-v114/phase4-p2-bjm8-01/collected/archive/16x32/16x32-PkgAll+M1M2+F1F2/monitor.stdout)

本地 WSL 的 cgroup v2 条目形如 `0::/`，不会触发带 memory controller 的 v1 分支。空目录替身干跑的 `stub_srun()` 直接写入带 `memory.current` 路径的两节点 TSV，未执行真实采样器对 `/proc/self/cgroup` 的解析。历史正负样本回放消费现成证据，只验证比较逻辑。原自检日志中的干跑、回放及语法检查退出 0，因此均未拦住这次采样回归。此外，[bjm8 站点卡](../../../../ops/sites/bjm8.md#L52) 原文仅列出 `memory.current`、未写明 bjm8 已验真的 cgroup v1 读取路径（`memory.usage_in_bytes`），存在文字误导风险；但事故直接原因仍为本轮脚本删去已验真的 v1 分支，且自检未覆盖真实采样解析、监控就绪失败未阻止求解。 [替身源码](../../../../../worklog/log/opt-500w-v114/phase4-p2-bjm8-01/test_p4p2.py) · [原自检日志](../../../../../worklog/log/opt-500w-v114/phase4-p2-bjm8-01/selftest.log)

1. **禁止删减旧版已验真的监控分支。** 从已验真的 worker 继承采样段。审查脚本 diff 时逐项确认 v1/v2 controller 分派、作业根路径上溯和样本格式均保留。任一分支缺失即拦截。
2. **离线自检必须覆盖 v1 和 v2 的 `/proc/self/cgroup` 路径。** 各用一种带 Slurm job 路径的输入和对应伪挂载，执行生产采样器的解析与读值，分别断言命中 `memory.usage_in_bytes`、`memory.current` 并生成有效首行。删去任一分支或构造不可读文件时，检查必须失败。预制 TSV 继续用于比较器回放。
3. **大算例放行前必须有首样本落盘。** 独立预检阶段与正式作业内每臂启动求解前，均须确认各预期节点写出具备该作业 JobID、主机名及有效字节数的首条 `srun-start` 样本；采样进程提前退出、证据无效或就绪超时即 fail-fast 中止，保留退出与现场日志。完跑仍按冻结规则核验求解窗内有效 `interval` 与同机峰值 ≤105%。

## 作业账目、证据边界与后续

| 作业 | JobID | Slurm / 退出 | 节点 | 用时（s） | 已结算节点秒 |
|---|---:|---|---:|---:|---:|
| 隔离构建（16 核） | 6509600 | COMPLETED / 0:0 | 1 | 150 | 150 |
| 8×64（5 臂） | 6509614 | FAILED / 1:0 | 2 | 1,533 | 3,066 |
| 16×32（4 臂） | 6509631 | FAILED / 1:0 | 2 | 1,088 | 2,176 |
| 合计 | 3 个 JobID | 均已回收 | — | — | **5,392** |

已结算 **1.498 节点时**，占硬上限 **2.933 节点时**（176 节点分钟，10,560 节点秒）的 51.06%，余 5,168 节点秒，3 个授权 JobID 已用满。三份归档队列快照均为空，批次日志显示已全部回收，归档口径为 **0 在途作业**。回收日志同时保留了 `ledger.json` 未传回（rsync 23）及原、独立审计失败。此处依据三份 `scheduler.json`、`slurm-accounting.psv` 的主作业行、回执和回收日志交叉复算，未在线查询。 [轻量清单与六件 SHA](evidence/bjm8-p4-p2-manifest.json) · [原始作业账目](../../../../../worklog/log/opt-500w-v114/phase4-p2-bjm8-01/collected/archive/) · [批次回收日志](../../../../../worklog/log/opt-500w-v114/phase4-p2-bjm8-01/run-batch.log)

本轮局限为单种子、每档单轮的 bjm8 观测，缺整条节点 cgroup 曲线。Slurm MaxRSS、rank 局部缓冲容量和 Wave 1 历史值均无法补齐当前同机 IFB 作业 cgroup 峰值。静态网格证据只覆盖静态算例，常规空云浮点陷阱仍保留为历史问题。后续获单独授权时，优先复用已编好的 `cand-v114p4s-20261212` 并复核六件 SHA，或在后续四档验证中一并采集 v1 节点内存曲线。恢复采样后按同作业 IFB 判定，保留 PkgAll 的实测超门限判决（若发生），以及每个候选臂的独立放行判决。当前批次按决策卡直接结束。

本次整理直接核对冻结计划、开发记录和两份补丁、三轮本地 JSON、m83 原始构建及逐臂归档、六张轻量 CSV 和六件 SHA，以及 Wave 1 对照报告。六张 Wave 2 CSV 与回收归档对应文件逐字节一致。 [冻结计划](../../plan/opt-500w-v114/20261212-phase4-rebal-mem-direct-tail-opt.md) · [轻量证据清单](evidence/bjm8-p4-p2-manifest.json)
