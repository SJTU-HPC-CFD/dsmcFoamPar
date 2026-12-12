# 跨站文字防呆清单（Pitfalls）

> 仅记「报错/误跑特征 → 处置动作与详述入口」，每条 ≤2 行；同步/编译/6 件校验细则统一见 `doc/ops/baseline.md`，单站坑见各自站点卡。

- **`replicatedMesh` 误执行 `decomposePar` 或传 `-parallel`** → 立刻判无效；**保留误跑现场，另建干净副本重跑**（勿在原目录删 `processor*`，防损日志或误删 `processor` 写盘输出）。
- **日志 `OpenMP max threads` 或绑核与预期不符** → 核对 `controlDict` `openmpThreads`、`OMP_NUM_THREADS` 与每 rank 核域宽度三处一致。
- **远端编报 `No rule to make target /home/superxcx/...` 或缺 `timeData.H` / 改头文件后崩溃** → 按 `doc/ops/baseline.md` §1 清理 `.dep` 与 `src/lagrangian/applications/` 并按 8 目标顺序全量重编。
- **仅改 `.C` 后核对 `dsmcFoam+` 哈希未变误判未生效** → 按 `doc/ops/baseline.md` §1 同步校验 `libdsmcFoam+.so` 与全套 6 件产物。
- **稳态不平衡度持续高于 DLB 阈值导致反复空转重平衡** → 先短跑记录触发频次、迁移耗时与收益，再调阈值或冷却步（单站参考见对应站点卡）。
- **跨站照搬单站硬件/工具链特例**（如把 `bjm8` 并行初始化外推到 `sgty`，或套用别站留核/IB 网卡参数）→ 严禁跨站外推，按目标站点卡独立验真。
- **高 rank 密度纯 MPI（如 256 ppn / 512 ranks 只读 `base`）在 `Cloud::move()` 陷入全核 `Rl` 忙等挂起** → 停用运行期并发 `srun --overlap`，保持 `I_MPI_COLL_EXTERNAL=0` 并按站点卡切换稳定 OFI provider（`bjm8` `amd_9755-m83` 实测 `I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp`，详见 `doc/ops/sites/bjm8.md`）。
