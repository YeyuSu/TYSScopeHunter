# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.1.0] - 2025-01

### Added

#### 骨架快速筛选工具 (`skeleton_filter.py`)
- 新增独立的骨架筛选脚本，用于大批量快速筛选结构文件
- 不依赖AF3预测结果和PyRosetta
- 支持自定义残基名称（UNK、TYS等）、链ID、距离阈值
- 自动扫描文件夹中的所有PDB/CIF文件
- 输出详细的筛选结果CSV和通过列表

#### 共享工具模块 (`utils/`)
- `utils/residue_environment.py`: 通用的残基环境检查函数
- `utils/structure_io.py`: 统一的结构文件加载函数
- `utils/__init__.py`: 模块导出接口

### Changed

- `bindcraft_filter.py`: 优化TYS检查函数，支持使用共享模块（向后兼容）
- 默认距离阈值：骨架筛选从5.0Å改为6.0Å
- 筛选标准简化：骨架筛选只需R+K总数≥3，不限制R/K比例

### Fixed

- 修复了残基环境检查函数中同时匹配UNK和TYR导致的问题
- 修复了文件重复处理的问题
- 修复了Windows编码问题（Unicode字符显示）

### Performance

- 骨架快速筛选：~1秒/文件，1000个文件约15分钟
- 完整分析快速模式：~1-2分钟/文件
- 完整分析标准模式：~5-10分钟/文件

## [1.0.0] - 2024-11

### Added

- 从BindCraft提取的完整过滤系统
- 支持CIF格式和TYS非标准氨基酸
- 自动查找BindCraft工具（dssp, DAlphaBall）
- 快速模式（5倍加速）
- iptm预筛选功能
- 进度条实时显示
- 多进程并行处理
- 所有BindCraft过滤器
- TYS正电荷环境特异性检查
- 多样本一致性RMSD评估
- 完整的PyRosetta界面分析

---

[1.1.0]: https://github.com/yeyusu/BindCraft_filter/releases/tag/v1.1.0
[1.0.0]: https://github.com/yeyusu/BindCraft_filter/releases/tag/v1.0.0

