#!/bin/bash
# 专门为您的集群环境配置的运行脚本

# ============================================================================
# 您的集群配置
# ============================================================================

# BindCraft目录（您的集群路径）
export BINDCRAFT_DIR="/appsnew/home/liutao/liutao_syy/lustre1/BindCraft"

# 设置工具路径
export DSSP_PATH="${BINDCRAFT_DIR}/functions/dssp"
export DALPHABALL_PATH="${BINDCRAFT_DIR}/functions/DAlphaBall.gcc"

# BindCraft Filter脚本目录（修改为您上传脚本的位置）
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"

# 输出文件
OUTPUT_CSV="thrombin_binders_filtered.csv"

# 过滤器配置
FILTER_JSON="${SCRIPT_DIR}/default_filters.json"

# ============================================================================
# 验证配置
# ============================================================================

echo "======================================"
echo "BindCraft Filter - 集群运行"
echo "======================================"
echo "BindCraft目录: ${BINDCRAFT_DIR}"
echo "脚本目录: ${SCRIPT_DIR}"
echo "当前目录: $(pwd)"
echo "======================================"

# 检查BindCraft工具是否存在
if [ ! -f "${DSSP_PATH}" ]; then
    echo "✗ 错误: DSSP未找到: ${DSSP_PATH}"
    exit 1
else
    echo "✓ DSSP: ${DSSP_PATH}"
    # 确保可执行
    chmod +x "${DSSP_PATH}" 2>/dev/null
fi

if [ ! -f "${DALPHABALL_PATH}" ]; then
    echo "⚠️  警告: DAlphaBall未找到: ${DALPHABALL_PATH}"
    echo "   将跳过buried H-bonds计算"
    DALPHABALL_PATH=""
else
    echo "✓ DAlphaBall: ${DALPHABALL_PATH}"
    # 确保可执行
    chmod +x "${DALPHABALL_PATH}" 2>/dev/null
fi

# 检查过滤器配置
if [ ! -f "${FILTER_JSON}" ]; then
    echo "⚠️  警告: 过滤器配置未找到，将使用默认配置"
    FILTER_JSON=""
else
    echo "✓ 过滤器: ${FILTER_JSON}"
fi

# 计算进程数
N_CORES=$(nproc)
N_PROCESSES=$((N_CORES - 5))
echo "✓ 使用进程数: ${N_PROCESSES} (总核心数: ${N_CORES})"

echo "======================================"
echo "开始处理..."
echo "======================================"

# ============================================================================
# 运行过滤脚本
# ============================================================================

# iptm预筛选阈值（设置为0表示不预筛选）
IPTM_THRESHOLD=0.5  # 推荐值：0.4-0.6

# 构建命令（默认使用快速模式 + iptm预筛选）
CMD="python ${SCRIPT_DIR}/bindcraft_filter.py \
    --fast \
    --iptm-threshold ${IPTM_THRESHOLD} \
    --dssp ${DSSP_PATH} \
    --processes ${N_PROCESSES} \
    --output ${OUTPUT_CSV}"

# 添加DAlphaBall（如果存在）
if [ -n "${DALPHABALL_PATH}" ]; then
    CMD="${CMD} --dalphaball ${DALPHABALL_PATH}"
fi

# 添加过滤器（如果存在）
if [ -n "${FILTER_JSON}" ]; then
    CMD="${CMD} --filters ${FILTER_JSON}"
fi

# 显示完整命令
echo "执行命令:"
echo "${CMD}"
echo ""

# 记录开始时间
START_TIME=$(date +%s)

# 运行
eval ${CMD}

# 检查结果
EXIT_CODE=$?

if [ ${EXIT_CODE} -eq 0 ]; then
    # 计算耗时
    END_TIME=$(date +%s)
    ELAPSED=$((END_TIME - START_TIME))
    HOURS=$((ELAPSED / 3600))
    MINUTES=$(((ELAPSED % 3600) / 60))
    SECONDS=$((ELAPSED % 60))
    
    echo ""
    echo "======================================"
    echo "✓ 处理完成！"
    echo "======================================"
    echo "总耗时: ${HOURS}小时 ${MINUTES}分钟 ${SECONDS}秒"
    
    # 显示结果摘要
    if [ -f "${OUTPUT_CSV}" ]; then
        echo ""
        python << EOF
import pandas as pd
df = pd.read_csv('${OUTPUT_CSV}')
print("结果摘要:")
print(f"  总处理: {len(df)}")
print(f"  通过所有过滤器: {df['Pass_All_Filters'].sum()}")
print(f"  通过率: {df['Pass_All_Filters'].sum()/len(df)*100:.1f}%")
print(f"\n自定义过滤器:")
print(f"  TYS环境合格: {df['TYS_Positive_Charge_OK'].sum()}")
print(f"  Sample RMSD < 3Å: {(df['Sample_RMSD'] < 3.0).sum()}")
EOF
        echo ""
        echo "结果已保存到: ${OUTPUT_CSV}"
    fi
else
    echo ""
    echo "======================================"
    echo "✗ 错误: 处理失败 (退出码: ${EXIT_CODE})"
    echo "======================================"
    exit ${EXIT_CODE}
fi

