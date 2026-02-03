# BindCraft Filter - 快速开始

## 🚀 最优命令（6小时完成）⚡⚡⚡

```bash
conda activate BindCraft
cd /path/to/binder/data
python /path/to/bindcraft_filter.py --fast --iptm-threshold 0.5 --processes 20
```

## 📊 速度对比

| 配置                  | 时间      | 说明 |
|---------------------|-----------|----------------------------------|
| 标准模式              | 130小时   | 分析所有5个sample |
| 快速模式              | 26小时    | 只分析第1个sample |
| 快速+iptm>0.5 (推荐) | 6小时     | 只处理高质量binder ⭐ |

从130小时优化到6小时！节省124小时（5天）！

## ⚙️ 参数说明

- `--fast`: 快速模式（5倍速）
- `--iptm-threshold 0.5`: 只处理iptm>0.5的binder
- `--processes 20`: 使用20个并行进程

### 推荐iptm阈值

- `0.4` (保守) - 保留38%，10小时
- `0.5` (推荐) - 保留23%，6小时 ⭐
- `0.6` (严格) - 保留12%，3小时

## 📁 核心文件

- `bindcraft_filter.py` - 主脚本（完整分析）
- `skeleton_filter.py` - 骨架快速筛选脚本（无需AF3和PyRosetta）
- `default_filters.json` - 过滤器配置
- `test_single_binder.py` - 测试单个binder
- `analyze_results.py` - 分析结果

## 🔍 测试命令

```bash
# 测试单个binder
python test_single_binder.py /path/to/test/binder
```

## 📊 查看结果

```bash
# 分析结果
python analyze_results.py bindcraft_filter_results.csv

# 快速查看通过率
python -c "import pandas as pd; df=pd.read_csv('bindcraft_filter_results.csv'); print(f'通过率: {df[\"Pass_All_Filters\"].sum()}/{len(df)} = {df[\"Pass_All_Filters\"].sum()/len(df)*100:.1f}%')"
```

## 🎯 典型使用场景

### 场景1: 快速初筛（6小时）
```bash
python bindcraft_filter.py --fast --iptm-threshold 0.5
```

### 场景2: 保守筛选（10小时）
```bash
python bindcraft_filter.py --fast --iptm-threshold 0.4
```

### 场景3: 不预筛选（26小时）
```bash
python bindcraft_filter.py --fast
```

### 场景4: 最准确（130小时，不推荐）
```bash
python bindcraft_filter.py
```

## 🚀 骨架快速筛选（新功能）

```bash
# 快速筛选PDB/CIF文件，检查UNK残基环境
python skeleton_filter.py -i designs/ --residue-name UNK

# 检查TYS残基，自定义距离
python skeleton_filter.py -i designs/ --residue-name TYS --distance 6.0
```

**筛选标准**: 非天然残基周围6Å内至少3个R+K残基

## 📝 输出文件

### bindcraft_filter.py 输出

- `bindcraft_filter_results.csv` - 主要结果
  - 关键列：`Binder_Name`, `Initial_iptm`, `Pass_All_Filters`, `Average_dG`, `Sample_RMSD`, `TYS_Positive_Charge_OK`

### skeleton_filter.py 输出

- `skeleton_filter_results.csv` - 筛选结果
- `skeleton_filter_results_passed.txt` - 通过筛选的文件列表

## 📚 更多文档

- [完整使用指南](USER_GUIDE.md)
- [过滤标准说明](FILTER_CRITERIA.md)
- [更新日志](CHANGELOG.md)

