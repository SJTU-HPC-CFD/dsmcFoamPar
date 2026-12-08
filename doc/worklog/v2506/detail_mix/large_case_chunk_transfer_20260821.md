# 大 case MPI 分块传输实现记录

日期：2026-08-21

## 目标

针对 `linux64IccDPInt32Opt` 的 32 位 `label` 和 MPI 传统 `int count` 限制，避免一次迁移累积接收缓冲区溢出为负长度，例如 `List::setSize()` 报 `bad size -130511021`。

本次实现遵循：

- 单个 MPI 数据 chunk 默认 256 MiB，可配置为 1--512 MiB；
- 每个 rank 由同一个 solver 主线程提交多个 `MPI_Isend`/`MPI_Irecv`；
- 接收端只保留两个 chunk 缓冲，收到后立即解包并加入 cloud；
- MPI 调用不放入 OpenMP 并行区，不引入 `MPI_THREAD_MULTIPLE`；
- 64 位只用于交换总字节数，单个 MPI 数据 count 始终小于 512 MiB，仍使用 `MPI_BYTE`。

## 代码

主要修改：

- `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.H`
  - 增加 `transferChunkBytes_`。
- `src/lagrangian/dsmc/replicatedMesh/dsmcReplicatedMesh.C`
  - 读取 `replicatedMeshTransferChunkMB`，默认 256，限制到 `[1, 512]` MiB；
  - flat POD 迁移的总字节数改为 `std::uint64_t`，长度交换使用 `MPI_UINT64_T`；
  - 普通配置保留 `MPI_Alltoall/Ialltoall` 长度交换；`replicatedMeshNoAlltoall=true` 使用点对点 64 位 header；
  - 数据按 `TransferData` 记录切成受控 chunk，发送端提交多个 `MPI_Isend`；
  - 接收端预挂两个 `MPI_Irecv`，按发送顺序等待、解包和复用缓冲；
  - flat gathered 写出改为 64 位字节 header、分块 `MPI_Isend/Irecv`，rank0 不再创建完整远端 `recvBuf`。

## 控制参数

```foam
replicatedMeshFlatTransfer true;
replicatedMeshTransferChunkMB 256;
```

`replicatedMeshTransferChunkMB 512` 可用于内存较充足、希望减少 request 数量的节点。当前实现会将大于 512 的值钳制为 512；小于 1 的值钳制为 1。

## 验证

构建环境：

- OF-1706；
- `linux64IccDPInt32Opt`，`WM_LABEL_SIZE=32`；
- Intel oneAPI MPI；
- `source doc/scripts/env.sh`；
- `wmake -j libso` 和 `wmake -j` 均通过，仅保留 OF-1706 原有模板实例化告警。

临时副本测试均未修改正式算例：

1. 4 MPI x 2 OpenMP，`replicatedMeshNoAlltoall=false`，1 MiB chunk，300 步：正常结束，`Total Iterations = 300`，迁移 303 次，发生 2 次 DLB，无 `bad size` 或死锁。
2. 4 MPI x 2 OpenMP，1 MiB chunk，`replicatedMeshWriteMode gathered`，1 步：rank0 正常写出 1,309,120 个粒子，`Total Iterations = 1`。
3. 默认配置不显式设置 chunk，日志打印 `transfer chunk limit=256 MiB`，1 步正常结束。
4. `replicatedMeshNoAlltoall=true`，1 MiB chunk，1 步正常结束。
5. `replicatedMeshOverlapSizeExchange=true`，普通 Alltoall 路径，1 MiB chunk，1 步正常结束。

## 当前边界

本次正式覆盖的是当前大 case 使用的 `replicatedMeshFlatTransfer=true` 路径，以及 flat gathered 写出路径。旧的 `replicatedMeshFlatTransfer=false` stream fallback 和其非 flat `migrateBegin()` 异步路径仍保留原有 32 位单消息实现，不能宣称已经具备大于 2 GiB 的安全性；大 case 应保持 flat POD 传输开启。

此外，发送端的 `sendTD` 仍按本轮每个目标 rank 完整打包保存，当前修复解决的是 MPI 单消息计数和接收端总缓冲区溢出；若单 rank 的待迁移粒子本身超过可用内存，仍需后续做发送端流式 pack。
