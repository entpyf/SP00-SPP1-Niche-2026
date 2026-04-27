# SP00-SPP1-Niche-2026

在 Visium 空间转录组数据中，以单细胞为参考做细胞比例推断（RCTD），围绕 **SPP1 相关巨噬细胞** 看空间分布与邻域（niche）组成，并做多张切片的整合比较。

**Author:** Yufei

## 环境

- **WSL (Ubuntu) + [pixi](https://github.com/prefix-dev/pixi)** 管理 R 与依赖，与系统 R 隔离。

## 快速开始（clone 到本机后）

在仓库根目录执行 `pixi install`，再按 `docs/project_plan.md` 中的说明配置数据路径并依次运行 `scripts/` 下脚本。单细胞与 Visium 原始数据不在本仓库，需在本地自行准备。

## 文档

| 内容 | 位置 |
|------|------|
| 分析流程、参数、路径、输出与图表清单 | [`docs/project_plan.md`](docs/project_plan.md) |
| 给自动化工具 / Agent 的约定 | [`AGENTS.md`](AGENTS.md) |
