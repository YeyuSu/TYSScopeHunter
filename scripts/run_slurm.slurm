#!/bin/bash
#SBATCH --job-name=bindcraft_filter
#SBATCH --output=bindcraft_filter_%j.out
#SBATCH --error=bindcraft_filter_%j.err
#SBATCH --time=48:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=64G
#SBATCH --partition=cpu

# ============================================================================
# SLURM作业脚本 - BindCraft Filter
# ============================================================================

echo "======================================"
echo "Job started at: $(date)"
echo "Job ID: $SLURM_JOB_ID"
echo "Node: $SLURM_NODELIST"
echo "CPUs: $SLURM_CPUS_PER_TASK"
echo "======================================"

# ============================================================================
# 环境配置
# ============================================================================

# 加载必要的模块（根据您的集群修改）
# module load python/3.9
# module load conda
# module load gcc/9.3.0

# 激活conda环境
# source activate bindcraft_filter
# 或
# conda activate bindcraft_filter

# ============================================================================
# 路径配置（修改这些路径）
# ============================================================================

# BindCraft Filter脚本目录
SCRIPT_DIR="/path/to/BindCraft_filter"

# Binder数据目录
BINDER_DIR="/path/to/binder/data"

# 输出文件
OUTPUT_CSV="thrombin_binders_filtered_${SLURM_JOB_ID}.csv"

# 过滤器配置
FILTER_JSON="${SCRIPT_DIR}/default_filters.json"

# DSSP路径（如果不在PATH中）
# DSSP_PATH="/usr/bin/mkdssp"
DSSP_PATH=$(which mkdssp || which dssp || echo "")

# DAlphaBall路径（可选）
# DALPHABALL_PATH="${SCRIPT_DIR}/DAlphaBall.gcc"
DALPHABALL_PATH=""

# ============================================================================
# 计算资源配置
# ============================================================================

# 使用SLURM分配的CPU数量减5
N_PROCESSES=$((SLURM_CPUS_PER_TASK - 5))

echo "使用 ${N_PROCESSES} 个并行进程"
echo "======================================"

# ============================================================================
# 运行过滤脚本
# ============================================================================

# 构建命令
CMD="python ${SCRIPT_DIR}/bindcraft_filter.py \
    --input_dir ${BINDER_DIR} \
    --output ${OUTPUT_CSV} \
    --filters ${FILTER_JSON} \
    --processes ${N_PROCESSES}"

# 添加DSSP路径
if [ -n "${DSSP_PATH}" ] && [ -f "${DSSP_PATH}" ]; then
    CMD="${CMD} --dssp ${DSSP_PATH}"
    echo "使用DSSP: ${DSSP_PATH}"
fi

# 添加DAlphaBall路径
if [ -n "${DALPHABALL_PATH}" ] && [ -f "${DALPHABALL_PATH}" ]; then
    CMD="${CMD} --dalphaball ${DALPHABALL_PATH}"
    echo "使用DAlphaBall: ${DALPHABALL_PATH}"
fi

echo "======================================"
echo "执行命令:"
echo "${CMD}"
echo "======================================"

# 运行
eval ${CMD}

EXIT_CODE=$?

# ============================================================================
# 结果处理
# ============================================================================

if [ ${EXIT_CODE} -eq 0 ]; then
    echo ""
    echo "======================================"
    echo "处理完成！"
    echo "======================================"
    echo "结束时间: $(date)"
    
    # 生成结果摘要
    if [ -f "${OUTPUT_CSV}" ]; then
        python << EOF
import pandas as pd
import sys

try:
    df = pd.read_csv('${OUTPUT_CSV}')
    
    print("\n" + "="*60)
    print("结果摘要")
    print("="*60)
    print(f"总处理数: {len(df)}")
    print(f"通过所有过滤器: {df['Pass_All_Filters'].sum()}")
    print(f"通过率: {df['Pass_All_Filters'].sum()/len(df)*100:.2f}%")
    print()
    
    print("过滤器细分:")
    print(f"  BindCraft过滤器通过: {df['Pass_Filters'].sum()}")
    print(f"  自定义过滤器通过: {df['Pass_Custom_Filters'].sum()}")
    print()
    
    print("失败原因统计:")
    print(f"  TYS环境不合格: {(~df['TYS_Positive_Charge_OK']).sum()}")
    print(f"  Sample RMSD过大: {(df['Sample_RMSD'] >= 3.0).sum()}")
    print()
    
    # Top 10
    passed = df[df['Pass_All_Filters'] == True]
    if len(passed) > 0:
        print("Top 10 通过的Binders (按dG排序):")
        print("-"*60)
        top10 = passed.nsmallest(10, 'Average_dG')
        for idx, row in top10.iterrows():
            print(f"{row['Binder_Name']:50s} dG={row['Average_dG']:6.2f}")
    else:
        print("⚠️  警告: 没有binder通过所有过滤器！")
        print("建议: 检查过滤器配置或使用更宽松的阈值")
    
    print("="*60)
    print(f"完整结果已保存到: ${OUTPUT_CSV}")
    print("="*60)
    
except Exception as e:
    print(f"错误: 无法生成摘要: {e}")
    sys.exit(1)
EOF
    fi
else
    echo ""
    echo "======================================"
    echo "错误: 处理失败！退出码: ${EXIT_CODE}"
    echo "======================================"
    echo "请检查错误日志: bindcraft_filter_${SLURM_JOB_ID}.err"
    exit ${EXIT_CODE}
fi

echo ""
echo "======================================"
echo "Job completed at: $(date)"
echo "======================================"

