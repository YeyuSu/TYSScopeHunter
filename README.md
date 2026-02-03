# TYSScopeHunter

[![Python 3.7+](https://img.shields.io/badge/python-3.7+-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

专业的蛋白质结合子（binder）筛选系统，专门用于评估包含非标准氨基酸TYS（磺基酪氨酸）或UNK残基的binder设计。从BindCraft提取并优化的独立过滤工具，帮助您快速发现高质量的binder候选。

## ✨ 主要特性

- 🚀 **快速筛选**: 骨架快速筛选工具，无需AF3和PyRosetta，~1秒/文件
- ⚡ **性能优化**: 快速模式5倍加速，iptm预筛选进一步节省时间
- 🔬 **完整分析**: PyRosetta界面能量分析、结构优化、二级结构分析
- 🎯 **智能过滤**: 40+个BindCraft指标 + 自定义过滤器
- 🔧 **易于使用**: 自动查找工具、支持CIF格式、多进程并行

## 快速使用

### 1. 安装依赖

```bash
pip install -r requirements.txt
```

### 2. 运行（推荐使用快速模式）

```bash
# 激活BindCraft环境
conda activate BindCraft

# 在binder数据目录下运行（快速模式，5倍速度）
cd /path/to/binder/data
python /path/to/bindcraft_filter.py --fast
```

**快速模式**: 只分析第一个sample，速度快5倍（26小时 vs 130小时）

**标准模式**: 分析所有5个sample并平均（更准确但更慢）
```bash
python /path/to/bindcraft_filter.py
```

### 3. 查看结果

```bash
python analyze_results.py bindcraft_filter_results.csv
```

## 文件说明

### 核心文件
- **`bindcraft_filter.py`** - 主过滤脚本（完整分析，需要AF3结果和PyRosetta）
- **`skeleton_filter.py`** - 骨架快速筛选脚本（仅检查残基环境，无需AF3和PyRosetta）⭐ 新增
- **`default_filters.json`** - 标准过滤器配置
- **`requirements.txt`** - Python依赖

### 辅助工具
- **`test_single_binder.py`** - 测试单个binder
- **`analyze_results.py`** - 结果分析工具

### 共享模块
- **`utils/`** - 共享工具函数库（残基环境检查、结构文件IO等）

### 运行脚本
- **`scripts/run_on_your_cluster.sh`** - 集群运行脚本示例
- **`scripts/run_slurm.slurm`** - SLURM作业脚本示例

### 文档
- **`docs/QUICKSTART.md`** - 快速开始指南
- **`docs/USER_GUIDE.md`** - 完整使用指南
- **`docs/FILTER_CRITERIA.md`** - 过滤标准详细说明
- **`docs/CHANGELOG.md`** - 版本更新日志

## 功能特点

### BindCraft标准功能
- ✅ 结构松弛和优化
- ✅ 界面能量分析 (dG, dSASA)
- ✅ 形状互补性
- ✅ 氢键分析
- ✅ 二级结构分析
- ✅ 所有BindCraft过滤器

### 自定义功能
- ✅ TYS正电荷环境检查（6Å内1R+2K，用于完整分析）
- ✅ 骨架快速筛选（6Å内R+K≥3，用于初步筛选）
- ✅ 样本间RMSD检查（< 3Å）
- ✅ 界面SASA计算

### 技术特性
- ✅ 自动查找BindCraft工具
- ✅ CIF格式支持
- ✅ TYS氨基酸处理
- ✅ 多样本平均计算
- ✅ 多进程并行（CPU-5）

## 使用示例

### 🚀 骨架快速筛选（新功能，推荐用于大规模初步筛选）⚡⚡⚡

```bash
# 快速筛选PDB/CIF文件，检查UNK残基环境（无需AF3和PyRosetta，默认6Å）
python skeleton_filter.py -i thrombin_designs/ --residue-name UNK

# 检查TYS残基，自定义距离阈值
python skeleton_filter.py -i designs/ --residue-name TYS --distance 5.0

# 自定义链ID和输出文件
python skeleton_filter.py -i designs/ --target-chain A --binder-chain B -o results.csv
```

**筛选标准**: 
- 非天然残基（UNK/TYS）周围指定距离内（默认6Å）
- 至少 **3个** 正电荷残基（R+K总数）
- 不限制R和K的比例（只要总数≥3即可）

**适用场景**: 
- 大规模骨架设计的初步筛选（100+文件）
- 速度极快（~1秒/文件）
- 无需AF3预测结果和PyRosetta
- 适合在完整分析前快速过滤低质量设计

### 完整分析模式

#### 快速模式 + iptm预筛选（最推荐）⚡⚡⚡

```bash
# 只处理iptm > 0.5的binder，6小时完成
python bindcraft_filter.py --fast --iptm-threshold 0.5
```

#### 快速模式⚡

```bash
# 5倍速度，26小时完成13000个binder
python bindcraft_filter.py --fast
```

#### 标准模式

```bash
# 更准确但更慢，130小时完成13000个binder
python bindcraft_filter.py
```

#### 指定参数

```bash
python bindcraft_filter.py \
    --fast \
    --input_dir /path/to/binders \
    --output results.csv \
    --filters default_filters.json \
    --processes 20
```

### 测试单个binder

```bash
python test_single_binder.py /path/to/binder/folder
```

### 推荐的两步筛选流程

```bash
# 第一步：骨架快速筛选
python skeleton_filter.py -i all_designs/ --residue-name UNK -o skeleton_results.csv

# 第二步：对通过的结构进行完整分析
python bindcraft_filter.py -i selected_designs/ --fast --iptm-threshold 0.0
```

### 使用SLURM

```bash
# 编辑run_slurm.slurm中的路径
sbatch run_slurm.slurm
```

## 输出说明

### `bindcraft_filter.py` 输出

输出CSV包含：
- Binder名称
- 所有BindCraft指标（40+个）
- 自定义指标（TYS环境、Sample RMSD、Interface SASA）
- 过滤结果（Pass_All_Filters）
- 失败原因（Unmet_Filters）

### `skeleton_filter.py` 输出

输出文件：
- **CSV文件** (`skeleton_filter_results.csv`): 
  - `File_Name`: 文件名
  - `Passed`: 是否通过筛选（True/False）
  - `Message`: 详细信息（如 "UNK environment OK: 3R + 2K (total=5)"）
  - `Residue_Name`: 检查的残基名称
  - `File_Path`: 完整文件路径

- **通过列表** (`skeleton_filter_results_passed.txt`): 
  - 通过筛选的文件名列表（每行一个）
  - 便于后续批量处理

## 常见问题

### DSSP或DAlphaBall未找到

脚本会自动在以下位置查找BindCraft：
- `~/BindCraft`
- `~/AI_proteindesign/BindCraft`
- `/appsnew/home/liutao/liutao_syy/lustre1/BindCraft`

如果自动查找失败，手动指定：
```bash
python bindcraft_filter.py \
    --dssp /path/to/BindCraft/functions/dssp \
    --dalphaball /path/to/BindCraft/functions/DAlphaBall.gcc
```

### 处理速度

**骨架快速筛选** (`skeleton_filter.py`):
- 单个文件: ~1秒
- 1000个文件: ~15分钟 ⚡⚡⚡
- 无需AF3和PyRosetta，启动快

**完整分析 - 标准模式** (`bindcraft_filter.py`):
- 单个binder: 2-5分钟
- 13000个binder: 130小时（20进程）

**完整分析 - 快速模式** (推荐):
- 单个binder: 30-60秒
- 13000个binder: 26小时（20进程）⚡

**完整分析 - 快速模式 + iptm预筛选** (最推荐):
- iptm > 0.5: 约3000个binder
- 处理时间: 6小时（20进程）⚡⚡⚡
- iptm > 0.75: 约1300个binder
- 处理时间: 2.5小时（60进程）🚀🚀🚀

### 通过率

**骨架快速筛选** (`skeleton_filter.py`):
- 预期通过率: 20-40%（取决于设计质量和距离阈值）
- 实际测试（50个文件，6Å，R+K≥3）: 36%通过率

**完整分析** (`bindcraft_filter.py`):
- 预期通过率: 5-20%（取决于原始设计质量）

## 常见问题补充

### skeleton_filter.py 相关问题

**Q: 为什么某些文件显示0R+0K，但肉眼看到有R/K？**
A: 可能原因：
1. 链ID设置错误（检查 `--target-chain` 和 `--binder-chain` 参数）
2. 距离阈值太小（尝试增加 `--distance` 参数）
3. 残基名称不匹配（确认 `--residue-name` 参数正确）

**Q: 如何选择合适的距离阈值？**
A: 
- 默认6Å适合大多数情况
- 如果通过率太低，可以尝试7-8Å
- 如果通过率太高，可以降低到5Å

**Q: skeleton_filter 和 bindcraft_filter 的区别？**
A:
- `skeleton_filter.py`: 快速筛选，只检查残基环境，无需AF3和PyRosetta
- `bindcraft_filter.py`: 完整分析，包含能量计算、结构优化等，需要AF3结果和PyRosetta

## 📚 文档

- **[快速开始](docs/QUICKSTART.md)** - 快速命令参考和使用示例
- **[完整使用指南](docs/USER_GUIDE.md)** - 详细的使用说明和参数说明
- **[过滤标准](docs/FILTER_CRITERIA.md)** - 所有过滤标准的详细说明
- **[更新日志](docs/CHANGELOG.md)** - 版本更新历史

## 🤝 贡献

欢迎提交Issue和Pull Request！

## 📄 许可证

本项目采用 [MIT License](LICENSE) 许可证。

## 🙏 致谢

- [BindCraft](https://github.com/martinpacesa/BindCraft) - 原始BindCraft项目（本项目基于此开发）
- [PyRosetta](https://www.pyrosetta.org) - 蛋白质结构分析工具
- [AlphaFold3](https://alphafoldserver.com) - 蛋白质结构预测
