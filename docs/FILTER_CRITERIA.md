# BindCraft Filter - 过滤标准速查表

## 快速命令

### 标准完整分析
```bash
python bindcraft_filter.py -i binders/ -o results.csv --iptm-threshold 0.85 -p 20
```

### 快速模式（5倍速）
```bash
python bindcraft_filter.py -i binders/ -o results.csv --fast --iptm-threshold 0.85 -p 40
```

### 骨架快速筛选
```bash
python skeleton_filter.py -i designs/ --residue-name UNK --distance 6.0
```

---

## 核心过滤标准

### 🔴 必须通过（硬性要求）

| 指标 | 标准 | 说明 |
|------|------|------|
| `TYS_Positive_Charge_OK` | **= True** | 6Å内: ≥1R + ≥2K, 总数≥3, K<3 |
| `Sample_RMSD` | **< 3.0 Å** | 5个样本的Cα-RMSD平均值 |
| `Relaxed_Clashes` | **= 0** | 弛豫后不能有原子冲突 |

### 🟡 重要指标（推荐标准）

| 指标 | 优秀 | 良好 | 可接受 |
|------|------|------|--------|
| `Initial_iptm` | ≥0.90 | ≥0.85 | ≥0.80 |
| `interface_dG` (REU) | <-20 | <-15 | <-10 |
| `interface_sc` | ≥0.75 | ≥0.65 | ≥0.60 |
| `interface_dSASA` (Ų) | ≥1200 | ≥1000 | ≥800 |
| `interface_nres` | ≥12 | ≥9 | ≥7 |
| `interface_interface_hbonds` | ≥5 | ≥4 | ≥3 |
| `i_pLDDT` | ≥0.90 | ≥0.85 | ≥0.80 |

### 🟢 优化指标

| 指标 | 推荐范围 | 说明 |
|------|----------|------|
| `binder_score` | < 0 REU | Binder能量，越负越好 |
| `interface_packstat` | 0.6-0.8 | 界面堆积质量 |
| `interface_fraction` | 30-60% | 界面占binder表面积比例 |
| `interface_hydrophobicity` | 30-50% | 界面疏水残基比例 |
| `surface_hydrophobicity` | < 0.3 | Binder表面疏水性 |
| `interface_delta_unsat_hbonds` | < 5 | 未饱和氢键数 |

---

## 骨架快速筛选标准

### skeleton_filter.py 筛选标准

| 指标 | 标准 | 说明 |
|------|------|------|
| R+K总数 | **≥ 3** | 非天然残基周围指定距离内（默认6Å） |
| R/K比例 | 无限制 | 只要总数≥3即可 |

**注意**: 骨架筛选只检查残基环境，不进行能量计算。

---

## 输出CSV关键列说明

### 基本信息
- `Binder_Name`: binder名称
- `Initial_iptm`: 初始iptm值（0-1）

### 过滤结果
- `Pass_All_Filters`: 是否通过所有过滤器 ⭐
- `Pass_Filters`: 是否通过标准过滤器
- `Pass_Custom_Filters`: 是否通过自定义过滤器
- `Unmet_Filters`: 未通过的过滤器列表
- `Custom_Filter_Notes`: 自定义过滤器备注

### TYS特异性
- `TYS_Positive_Charge_OK`: TYS正电荷环境检查 ⭐
- `TYS_Environment`: 环境描述（如"1R + 2K"）

### 结构质量
- `Sample_RMSD`: 样本一致性RMSD ⭐
- `Unrelaxed_Clashes`: 原始结构冲突数
- `Relaxed_Clashes`: 弛豫后冲突数 ⭐

### 界面能量（PyRosetta）
- `interface_dG`: 结合自由能 ⭐
- `interface_sc`: 形状互补性 ⭐
- `interface_dSASA`: 埋藏表面积 ⭐
- `interface_packstat`: 堆积统计
- `interface_nres`: 界面残基数 ⭐
- `interface_interface_hbonds`: 界面氢键数 ⭐
- `interface_delta_unsat_hbonds`: 未饱和氢键数

### Binder性质
- `binder_score`: Binder能量
- `surface_hydrophobicity`: 表面疏水性
- `interface_hydrophobicity`: 界面疏水性
- `interface_fraction`: 界面占比

### 置信度
- `i_pLDDT`: 界面区域pLDDT ⭐
- `ss_pLDDT`: 二级结构pLDDT

### 二级结构（需DSSP）
- `Binder_Helix%`: binder螺旋百分比
- `Binder_BetaSheet%`: binder β折叠百分比
- `Binder_Loop%`: binder环区百分比
- `Interface_Helix%`: 界面螺旋百分比
- `Interface_BetaSheet%`: 界面β折叠百分比
- `Interface_Loop%`: 界面环区百分比

⭐ = 关键指标

---

## 结果筛选Python代码

### 基础筛选
```python
import pandas as pd

df = pd.read_csv('results.csv')

# 筛选通过所有过滤器的binder
passed = df[df['Pass_All_Filters'] == True]
print(f"通过率: {len(passed)}/{len(df)} = {len(passed)/len(df)*100:.1f}%")
```

### 严格筛选（高质量binder）
```python
strict = df[
    (df['Pass_All_Filters'] == True) &
    (df['Initial_iptm'] >= 0.88) &
    (df['interface_dG'] < -15) &
    (df['interface_sc'] >= 0.65) &
    (df['interface_nres'] >= 9) &
    (df['Sample_RMSD'] < 2.0) &
    (df['i_pLDDT'] >= 0.85)
]

# 按质量排序
strict_sorted = strict.sort_values(
    by=['Initial_iptm', 'interface_dG', 'interface_sc'],
    ascending=[False, True, False]
)

print(strict_sorted[['Binder_Name', 'Initial_iptm', 'interface_dG', 
                      'interface_sc', 'interface_nres']].head(20))
```

### 导出Top候选
```python
top20 = strict_sorted.head(20)
top20.to_csv('top20_candidates.csv', index=False)

# 保存binder名称列表（用于后续处理）
with open('top20_names.txt', 'w') as f:
    for name in top20['Binder_Name']:
        f.write(f"{name}\n")
```

---

## 指标优先级总结

### Tier 1：必须通过（否则直接淘汰）
1. ✅ `TYS_Positive_Charge_OK == True`
2. ✅ `Sample_RMSD < 3.0`
3. ✅ `Relaxed_Clashes == 0`

### Tier 2：核心质量指标（决定成败）
1. 🔥 `Initial_iptm ≥ 0.85` - AlphaFold3置信度
2. 🔥 `interface_dG < -15` - 结合能量
3. 🔥 `interface_sc ≥ 0.65` - 形状匹配
4. 🔥 `interface_nres ≥ 9` - 界面大小

### Tier 3：优化指标（锦上添花）
1. ⭐ `interface_dSASA ≥ 1000`
2. ⭐ `interface_interface_hbonds ≥ 4`
3. ⭐ `i_pLDDT ≥ 0.85`
4. ⭐ `surface_hydrophobicity < 0.25`

---

## 单位速查

| 指标 | 单位 | 典型范围 |
|------|------|----------|
| `interface_dG` | REU (Rosetta Energy Unit) | -30 到 0 |
| `interface_dSASA` | Ų (平方埃) | 500-2000 |
| `Sample_RMSD` | Å (埃) | 0-5 |
| `interface_sc` | 无量纲 | 0-1 |
| `interface_packstat` | 无量纲 | 0-1 |
| `*_pLDDT` | 无量纲 | 0-1 (或0-100) |
| `Initial_iptm` | 无量纲 | 0-1 |
| 百分比指标 | % | 0-100 |

---

**详细说明请参考 [完整使用指南](USER_GUIDE.md)**

