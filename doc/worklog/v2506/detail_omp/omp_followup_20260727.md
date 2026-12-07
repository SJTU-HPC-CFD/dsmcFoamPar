# OMP follow-up analysis and optimization log - 2026-07-27

## Rule for this round

Do not repeat earlier OMP work. The exclusion list is based on the current
technical report and source, not only on old log names:

- move ports, tracking cache, uniform-dt/stationary-tet and no-delete fast path;
- move/collision schedule and chunk sweeps;
- post local accumulation/shared cache/boundary mask;
- occupancy sparse clear, active reset, DynamicList and appended-aware ordered
  path;
- rejected stages 16, 23 and 24;
- the `infoMeasurements()` parallel scan implemented on 2026-07-26.

## Current source map

The current `zb-cylinder-react/omp8` fast-RNG profile has the following
qualitative order:

1. move is the dominant remaining phase;
2. collision and `buildCellOccupancy()` follow;
3. post is negligible for this no-write 300-step case;
4. `dsmc.info()` is no longer dominant after the 2026-07-26 scan.

The current move kernel contains two OpenMP paths. After each parallel move
region, both paths unconditionally enter `dsmcMoveDetailProfile` critical and
accumulate per-thread detail fields. In the formal control, `profileDetail` is
false and `moveDetailProfile` is therefore false, so these accumulations are
zero-valued diagnostics that still serialize one short critical section per
thread and move call.

This is a new candidate, distinct from the historical move algorithm changes:
guard only the disabled diagnostic reduction. When detail is enabled, preserve
the original critical reduction exactly.

## Diagnostic instrumentation

The existing counters in `dsmcParcel::trackingData` were already collected but
not printed by `dsmcCloud::printProfileSummary()`. This round adds a
`profileDetail && moveDetailProfile`-only report for:

- track calls and same-tet/internal-tet/face-hit counts;
- processor/cyclic/patch/stuck boundary-hit counts;
- thread-summed `trackToFace`, tracker and boundary wall times.

These are diagnostic sums across OpenMP threads, not critical-path wall time.
They must not be used as production timings, and the formal case keeps
`profileDetail false`.

## Planned experiment matrix

| ID | Source/configuration | Purpose | Status |
|---|---|---|---|
| D0 | current source, `profileDetail=true`, `moveDetailProfile=true` | expose current move sub-costs | completed |
| O1 | guard disabled detail critical; detail off | test new low-risk optimization | completed, no stable speedup |
| O1-D | O1 with detail enabled | confirm diagnostics still work | completed |
| O1-R | O1 repeat with formal profile | test repeatability and correctness | completed |

Case and runtime controls for formal comparisons:

```text
run/hyStrath/dsmcFoam+/xcx_test/zb-cylinder-react/omp8
OMP_NUM_THREADS=8
OMP_DYNAMIC=false
OMP_PROC_BIND=spread
OMP_PLACES=cores
fastRng true
profileSummary true
profileDetail false
```

## Acceptance criteria

1. Build exits successfully and `git diff --check` passes.
2. D0 finishes 300 steps and reports all detail counters without fatal/NaN/FPE
   or segmentation markers.
3. O1/O1-R finish 300 steps with unchanged termination and physical metrics.
4. O1 is only retained if `move`, `full evolve` or external wall improvement is
   repeatable beyond the observed OMP stochastic/runtime variation.
5. Any further boundary/tracker/occupancy change is deferred unless D0 shows a
   large, previously unaddressed cost.

## 2026-07-27 实际结果补充

### D0/D1/D2 post detail

`zb-cylinder-react/omp8` 的 D2 详细 profile 正常完成 300 steps。`post clean`
总时间为 `0.197569761 s`，其中：

| 子项 | 时间 [s] | 占 clean |
|---|---:|---:|
| `trackingInfo_.clean()` | 0.169219831 | 85.7% |
| `boundaryMeas_.clean()` | 0.015592042 | 7.9% |
| `cellMeas_.clean()` | 0.011010968 | 5.6% |

子项之和为 `0.195822841 s`，与总 clean 的差值约 `0.00175 s`；整个 post
subphase sum 为 `0.206376448 s`，post residual 为 `0.000531403 s`。因此
profile 计时自洽。tracking clean 虽然是当前 OMP8 clean 热点，但历史 worklog
已经覆盖 sparse clean、last-touch 和 reset 类方案，本轮不重复实现。

### O1 disabled-detail guard

正式 profile 关闭时，`Cloud::move()` 不再进入无效的
`dsmcMoveDetailProfile` critical；详细 profile 开启时，原有 thread-summed
diagnostics 仍保留。O1/O1R 均 300 steps 正常结束、stuck=0：

| run | total_loop [s] | full_evolve [s] | move [s] | dsmc.info [s] | real [s] |
|---|---:|---:|---:|---:|---:|
| O1 | 57.325 | 56.578 | 43.087 | 0.742 | 60.33 |
| O1R | 65.294 | 64.396 | 49.076 | 0.893 | 68.51 |

两次差异明显，不能把 O1 的端到端差异归因于该 guard；实现保留为低风险
无回归清理，但不单独报告 speedup。

### M1 regular migration local parallelism

在 `mpi4omp2`、4 MPI ranks、2 OMP threads、300 steps 中，flat ordered transfer
路径新增 owner 分类/count、parallel pack、指针数组填充和 receive unpack。MPI
通信与 intrusive Cloud list 插入保持串行。首次和复跑均正常到达 `End main`，
stuck=0：

| run | total_loop [s] | regular wall [s] | comm [s] | pack [s] | local prep [s] | deserialize [s] |
|---|---:|---:|---:|---:|---:|---:|
| M1 | 74.915 | 22.624 | 20.356 | 2.729 | 0.490 | 0.624 |
| M1R | 77.272 | 24.507 | 21.778 | 2.841 | 0.548 | 0.683 |

两次运行存在明显 runtime/collision 波动，当前只能确认 correctness 和新增
profile 可用，不能确认 M1 speedup。m8-new 显示 regular migration 是主要
communication 类别，但 migration wall 与 explicit comm 的差值很大；后续应
单独拆 Cloud 链表插入、删除和 cache invalidation，而不是继续扩大 MPI 或 DLB
范围。

### m8-new 对 OMP 优先级的结论

在 64 有效线程的超算测试中，最佳配置为 `MPI16xOMP4`，`ClockTime=1501 s`；
`MPI32xOMP2=1505 s`。最佳配置的 `move/coll/build/post` 分别为
`673.591/261.245/116.551/265.171 s`。因此：

- move 约占 full evolve 的 47.9%，但已有 move port、tracking cache、fast
  path 和 schedule/chunk 工作，下一步必须先补 m8 tracking 子阶段 profile；
- post 约占 18.9%，且扩展性最差，优先做 m8 post 子阶段归因；
- build occupancy 约占 8.3%，当前扩展性不是第一优先级；
- DLB wall 只有约 6.7 s，不进行 DLB OMP 重复优化；
- OMP64 的 `dsmc.info()` 仍为约 826.9 s，说明超大粒子数下信息统计仍有
  规模效应，cell-block `infoMeasurements()` 已作为新候选完成 OMP8 验证。

### C1/C1R cell-block infoMeasurements

新路径以 `occupancyCellOffsets_` 为边界，按 cell 进行 OpenMP 静态分配，每个
cell 只读取一次 `coordSystem().nParticles(cell)`；offset 不满足条件时回退到
旧粒子级并行扫描。`zb-cylinder-react/omp8` 的 C1/C1R 均正常 300 steps：

| run | total_loop [s] | full_evolve [s] | dsmc.info [s] | final particles | stuck |
|---|---:|---:|---:|---:|---:|
| C1 | 54.030 | 53.299 | 0.726 | 1957872 | 0 |
| C1R | 53.373 | 52.649 | 0.718 | 1958058 | 0 |

此前 B1/B2 的 info 为 `0.808/0.872 s`，因此 cell-block 对 info 子项有约 14%
的进一步下降。C1/C1R 的整体时间不能全部归因于该改动，因为 move/collision
存在随机轨迹和机器状态波动。大规模 m8 尚未复测，当前保留代码并列入下一轮
`OMP64`、`MPI16xOMP4` 规模化验证。

## 2026-07-27 后续执行结果

### Profile 修正和 post clean 拆分

详细 profile 已增加三个 clean 子项，并保持 `post clean` 的总计时区间不变：

- `trackingInfo_.clean()`：face tracker 各物种通量场清零；
- `boundaryMeas_.clean()`：已触碰边界测量项清零；
- `cellMeas_.clean()`：cell measurement field 清零。

第一次实现曾错误地用会重置起点的通用 timer 统计三个子项，导致总项被覆盖；
已改为独立子项起点加一个总 clean 起点。修正后的 D2 日志为
`zb-cylinder-react/omp8/log.codex_omp_followup_post_clean_D2_20260727`：

| 项目 | max wall [s] |
|---|---:|
| post | 0.206908 |
| post clean | 0.197570 |
| tracking clean | 0.169220 |
| boundary meas clean | 0.015592 |
| cell meas clean | 0.011011 |
| post residual | 0.000531 |

`tracking clean` 占 clean 总项约 85.7%，是当前 post 中唯一值得继续单独研究的
部分；但其实现是 face flux 整面清零，不能直接套用已完成的 boundary sparse
clean 方案。

### M1 regular migration 局部并行化

基于 m8-new 的结果，新增 M1 到 flat POD ordered migration：

1. OMP 并行统计目标 rank 数量；
2. 前缀偏移后并行稳定 pack `TransferData`，并填充删除/保留指针数组；
3. all-to-all 接收路径并行 `unpackTransfer()`；
4. Cloud 链表删除和插入保留串行，MPI 通信和 no-alltoall/fallback 保持不变。

编译日志为 `omp_followup_migration_build_20260727.log`。在
`run/hyStrath/dsmcFoam+/xcx_test/zb-cylinder-react/mpi4omp2`、
`flatTransfer=true`、`fastRng=true`、MPI4 x OMP2 下，两次 300-step 运行均
正常结束：

| run | total_loop [s] | regular wall [s] | migration comm [s] | pack [s] | local prep [s] | deserialize [s] |
|---|---:|---:|---:|---:|---:|---:|
| M1 | 74.915 | 22.624 | 20.095 | 2.729 | 0.490 | 0.624 |
| M1 repeat | 77.272 | 24.507 | 21.517 | 2.841 | 0.548 | 0.683 |

两次都为 `Total Iterations=300`、`End main`、stuck=0。由于没有 M1 关闭开关，
且运行时波动已经大于局部差异，本结果只证明正确性和 active path 覆盖，不能
作为 speedup 结论。下一次万核实验应显式增加 A/B 控制，分别报告 regular wall、
MPI size exchange、pack/local prep/deserialize 和 updateParticleCounts。

`updateParticleCounts` 已确认是每次迁移后的 `MPI_Allgather`，属于通信，不纳入
OMP 算法优化。m8-new 中的 13.8--35.4 s 应在大规模报告中单列为通信成本。

### O1 和 face tracker 候选

O1（关闭无效 move detail critical）两次 formal OMP8 运行：

| run | full evolve [s] | total_loop [s] | move [s] | status |
|---|---:|---:|---:|---|
| O1 | 56.578 | 57.325 | 43.087 | 300 steps/End main |
| O1R | 64.396 | 65.294 | 49.076 | 300 steps/End main |

相对 B1/B2 基线没有稳定可测收益，但 guard 保留为低风险诊断开销清理；详细
profile 开启时仍保留原诊断数据。

随后临时按物种并行 `dsmcFaceTracker::clean()`。D3/D4 的 tracking clean 为
0.154603/0.168448 s，D2 未并行为 0.169220 s，不能证明稳定收益，代码已撤回。

最终 OMP8 formal 日志为
`log.codex_omp8_final_formal_20260727`，控制恢复为
`profileSummary=true; profileDetail=false; fastRng=true`，300 步正常结束，
`full evolve=59.556007 s`、`total_loop=60.385006 s`、末步 stuck=0。
