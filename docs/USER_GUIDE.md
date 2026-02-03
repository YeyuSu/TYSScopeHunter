# BindCraft Filter - 完整使用指南

## 一、脚本概述

`bindcraft_filter.py` 是一个用于筛选和评估预生成的蛋白质binder结构的工具。该脚本专门针对包含非标准氨基酸TYS（磺基酪氨酸）的binder设计进行优化。

### 主要功能

1. **iptm预筛选**：根据AlphaFold3预测的iptm值快速过滤低质量binder
2. **结构分析**：计算clash、RMSD、二级结构等结构指标
3. **界面分析**：使用PyRosetta评估binder-target界面质量
4. **TYS特异性检查**：验证TYS残基是否处于合适的正电荷环境
5. **多样本一致性**：评估5个预测样本的结构一致性
6. **多进程并行**：支持大规模binder的快速筛选

---

## 二、安装依赖

### 必需依赖

```bash
pip install numpy pandas biopython scipy
```

或使用requirements.txt：

```bash
pip install -r requirements.txt
```

### 可选依赖

- **PyRosetta**：用于详细的界面能量分析（推荐）
  - 下载地址：https://www.pyrosetta.org
  - 需要学术许可证
  
- **DSSP**：用于二级结构分析
  - 通常包含在BindCraft工具包中
  - 脚本会自动查找BindCraft安装目录

- **DAlphaBall**：用于计算埋藏的未饱和氢键
  - 通常包含在BindCraft工具包中

---

## 三、使用方法

### 基本用法

```bash
python bindcraft_filter.py -i <输入目录> -o <输出文件.csv>
```

### 完整参数说明

| 参数 | 简写 | 默认值 | 说明 |
|------|------|--------|------|
| `--input_dir` | `-i` | `.` | 包含binder文件夹的目录 |
| `--output` | `-o` | `bindcraft_filter_results.csv` | 输出CSV文件名 |
| `--filters` | `-f` | `None` | 自定义过滤器JSON文件路径 |
| `--dssp` | - | 自动检测 | DSSP可执行文件路径 |
| `--dalphaball` | - | 自动检测 | DAlphaBall可执行文件路径 |
| `--processes` | `-p` | CPU数-5 | 并行进程数 |
| `--skip-pyrosetta` | - | False | 跳过PyRosetta计算 |
| `--fast` | - | False | 快速模式（仅分析第一个样本，速度提升5倍） |
| `--iptm-threshold` | - | `0.0` | iptm预筛选阈值（推荐0.5） |

### 使用示例

#### 1. 标准模式（完整分析）

```bash
python bindcraft_filter.py \
    -i /path/to/binders \
    -o results.csv \
    --iptm-threshold 0.85 \
    -p 20
```

#### 2. 快速模式（5倍速度，推荐）

```bash
python bindcraft_filter.py \
    -i /path/to/binders \
    -o results_fast.csv \
    --fast \
    --iptm-threshold 0.5 \
    -p 40
```

#### 3. 使用自定义过滤器

```bash
python bindcraft_filter.py \
    -i /path/to/binders \
    -o results.csv \
    -f custom_filters.json \
    --iptm-threshold 0.5
```

#### 4. 无PyRosetta环境

```bash
python bindcraft_filter.py \
    -i /path/to/binders \
    -o results.csv \
    --skip-pyrosetta \
    --iptm-threshold 0.5
```

---

## 四、快速模式详解

### 快速模式优化策略

**标准模式**（慢）:
- 分析所有5个sample
- 每个sample都做松弛和评分
- 计算5个sample的平均值
- 预计时间：130小时（13000个binder）

**快速模式**（快5倍）:
- 只对第一个sample做完整分析
- 其他4个sample只转换为PDB用于RMSD计算
- 使用第一个sample的数据作为代表
- 预计时间：26小时（13000个binder）

### 快速模式的权衡

**优点**:
- ✅ 速度快5倍
- ✅ 仍然计算Sample RMSD（使用所有5个sample）
- ✅ 保留所有关键指标
- ✅ 过滤器逻辑不变

**缺点**:
- ⚠️ 不是真正的5个sample平均值
- ⚠️ 使用第一个sample作为代表
- ⚠️ 如果第一个sample质量差，可能误判

### 建议

- 对于初步筛选：使用快速模式
- 对于最终验证：使用标准模式
- 或者：快速模式筛选后，对通过的binder用标准模式重新评估

---

## 五、iptm预筛选功能

### 功能说明

iptm预筛选可以在详细分析前快速过滤掉低质量的binder，大幅节省计算时间。

### iptm 是什么？

- **iptm** (interface predicted TM-score): AlphaFold3预测的界面质量分数
- 范围：0-1，越高越好
- 通常 > 0.4 表示较好的界面预测

### 预筛选效果

| iptm阈值 | 处理数量（约） | 快速模式时间 | 标准模式时间 |
|----------|--------------|--------------|--------------|
| 0.0 (无) | 13000 | 26小时 | 130小时 |
| 0.3 | 8000 | 16小时 | 80小时 |
| 0.4 | 5000 | 10小时 | 50小时 |
| 0.5 (推荐) | 3000 | 6小时 | 30小时 ⭐ |
| 0.6 | 1500 | 3小时 | 15小时 |

### 推荐阈值

- **0.4 (保守)**: 保留约38%，10小时
- **0.5 (推荐)**: 保留约23%，6小时 ⭐
- **0.6 (严格)**: 保留约12%，3小时

### 使用方法

```bash
# 快速模式 + iptm预筛选（最推荐）
python bindcraft_filter.py --fast --iptm-threshold 0.5
```

---

## 六、输入文件结构要求

脚本期望的输入目录结构：

```
input_directory/
├── binder_name_1/
│   ├── seed-1_sample-0/
│   │   └── *_model.cif
│   ├── seed-1_sample-1/
│   │   └── *_model.cif
│   ├── seed-1_sample-2/
│   │   └── *_model.cif
│   ├── seed-1_sample-3/
│   │   └── *_model.cif
│   ├── seed-1_sample-4/
│   │   └── *_model.cif
│   └── *_summary_confidences.json
├── binder_name_2/
│   └── ...
└── ...
```

**要求**：
- 每个binder文件夹必须包含5个sample子文件夹
- 每个sample包含一个`*_model.cif`文件
- binder文件夹根目录包含`*_summary_confidences.json`（用于iptm预筛选）

---

## 七、输出CSV文件列定义

### 7.1 基本信息列

| 列名 | 类型 | 说明 |
|------|------|------|
| `Binder_Name` | 字符串 | Binder文件夹名称 |
| `Initial_iptm` | 浮点数 | 从summary_confidences.json读取的iptm值（0-1） |

### 7.2 过滤器结果列

| 列名 | 类型 | 说明 |
|------|------|------|
| `Pass_All_Filters` | 布尔值 | 是否通过所有过滤器（标准+自定义） |
| `Pass_Filters` | 布尔值 | 是否通过标准过滤器 |
| `Pass_Custom_Filters` | 布尔值 | 是否通过自定义过滤器 |
| `Unmet_Filters` | 字符串 | 未通过的标准过滤器列表（用`;`分隔） |
| `Custom_Filter_Notes` | 字符串 | 未通过的自定义过滤器列表（用`;`分隔） |

### 7.3 TYS特异性指标

| 列名 | 类型 | 说明 | 过滤标准 |
|------|------|------|----------|
| `TYS_Positive_Charge_OK` | 布尔值 | TYS是否处于合适的正电荷环境 | **必须为True** |
| `TYS_Environment` | 字符串 | TYS周围的正电荷氨基酸统计（格式：`XR + YK`） | - |

**TYS正电荷环境要求**：
- 6Å范围内至少有**3个正电荷残基**（R或K）
- 至少包含**1个精氨酸（R）**
- 至少包含**2个赖氨酸（K）**
- 赖氨酸数量**不能为3个**（避免全是K）

### 7.4 结构一致性指标

| 列名 | 类型 | 说明 | 过滤标准 |
|------|------|------|----------|
| `Sample_RMSD` | 浮点数 | 5个样本间binder链（B链）Cα原子的平均RMSD（Å） | **< 3.0 Å** |

### 7.5 PyRosetta界面能量指标

| 列名 | 类型 | 说明 | 过滤标准 |
|------|------|------|----------|
| `binder_score` | 浮点数 | Binder链的Rosetta总能量 | **≤ 0** REU |
| `interface_dG` | 浮点数 | 界面结合自由能（REU） | **< -10** REU（越负越好） |
| `interface_sc` | 浮点数 | 界面形状互补性（Shape Complementarity） | **≥ 0.6** |
| `interface_packstat` | 浮点数 | 界面堆积统计（0-1） | **≥ 0.6** |
| `interface_dSASA` | 浮点数 | 界面埋藏的溶剂可及表面积（Å²） | **≥ 800** Å² |
| `interface_nres` | 整数 | 界面残基总数 | **≥ 7** |
| `interface_interface_hbonds` | 整数 | 界面处跨链氢键数量 | **≥ 3** |

更多指标说明请参考 [过滤标准文档](FILTER_CRITERIA.md)。

---

## 八、工作流程

### 8.1 处理流程图

```
1. 扫描输入目录 → 找到所有binder文件夹
                ↓
2. iptm预筛选 → 并行读取summary_confidences.json
                ↓
3. 筛选后的binders → 多进程并行处理
                ↓
4. 对每个binder：
   a. 转换CIF → PDB
   b. TYS → TYR（PyRosetta兼容）
   c. 计算冲突
   d. PyRosetta弛豫
   e. 界面能量分析
   f. 二级结构分析
   g. 计算样本RMSD
   h. 应用过滤器
                ↓
5. 汇总结果 → 输出CSV
```

### 8.2 快速模式 vs 标准模式

| 特性 | 标准模式 | 快速模式 (`--fast`) |
|------|----------|---------------------|
| 分析样本数 | 5个（全部） | 1个（仅sample-0） |
| Sample_RMSD | 5个样本平均 | 5个样本平均（仍计算） |
| 能量/界面指标 | 5个样本平均 | 仅sample-0 |
| 处理速度 | 基准 | ~5倍加速 |
| 适用场景 | 最终筛选 | 初步快速筛选 |

---

## 九、最佳实践建议

### 9.1 推荐的两步筛选流程

**第一步：快速初筛**

```bash
python bindcraft_filter.py \
    -i binders/ \
    -o round1_fast.csv \
    --fast \
    --iptm-threshold 0.5 \
    -p 40
```

**第二步：精细分析**

```bash
# 从第一步结果中提取通过的binder名称
python bindcraft_filter.py \
    -i selected_binders/ \
    -o round2_detailed.csv \
    --iptm-threshold 0.0 \
    -p 20
```

### 9.2 批量处理大型数据集

对于1000+个binder：
1. 先用iptm>0.5筛选（通常能过滤掉70-90%）
2. 使用快速模式初筛
3. 挑选Top 50-100用标准模式精细分析
4. 人工检查Top 10-20结构

---

## 十、常见问题与故障排除

### Q1: 提示"PyRosetta not available"
**A**: PyRosetta未安装。有两个选择：
1. 安装PyRosetta（推荐，获取完整功能）
2. 使用`--skip-pyrosetta`跳过（仅基础分析）

### Q2: "DSSP not found"警告
**A**: 脚本会尝试自动查找DSSP。如果找不到：
1. 检查BindCraft安装目录：`BindCraft/functions/dssp`
2. 手动指定：`--dssp /path/to/dssp`
3. 接受跳过（将不计算二级结构指标）

### Q3: 处理速度很慢
**A**: 优化建议：
1. 使用`--iptm-threshold 0.5`预筛选（可减少80%工作量）
2. 使用`--fast`快速模式（5倍加速）
3. 增加进程数：`-p 40`（根据CPU核心数）
4. 组合使用：`--fast --iptm-threshold 0.5 -p 40`

### Q4: 所有binder都未通过自定义过滤器
**A**: 检查：
1. `TYS_Positive_Charge_OK`：确认target蛋白有足够的R/K在结合位点
2. `Sample_RMSD`：AlphaFold3预测不一致，可能需要重新设计

### Q5: 输出CSV中某些列为空
**A**: 可能原因：
- PyRosetta未安装 → 界面能量列为空
- DSSP未找到 → 二级结构列为0
- DAlphaBall未找到 → `interface_delta_unsat_hbonds`为空

### Q6: 内存不足错误
**A**: 减少并行进程数：`-p 5`

---

## 十一、引用与相关资源

### 相关工具
- **AlphaFold3**: https://alphafoldserver.com
- **PyRosetta**: https://www.pyrosetta.org
- **BindCraft**: https://github.com/martinpacesa/BindCraft

### 指标解释参考
- **Shape Complementarity**: Lawrence & Colman, J Mol Biol 1993
- **Interface SASA**: Buried surface area analysis
- **Rosetta Energy Function**: REF2015

---

**最后更新**: 2025年1月  
**版本**: BindCraft Filter v1.1

