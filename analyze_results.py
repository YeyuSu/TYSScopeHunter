#!/usr/bin/env python3
"""
Analyze and visualize TYSScopeHunter filter results
"""

import sys
import argparse
import pandas as pd
import numpy as np
from pathlib import Path


def load_results(csv_file: str) -> pd.DataFrame:
    """Load results CSV"""
    if not Path(csv_file).exists():
        print(f"Error: File not found: {csv_file}")
        sys.exit(1)
    
    df = pd.read_csv(csv_file)
    print(f"Loaded {len(df)} binder results")
    return df


def print_summary(df: pd.DataFrame):
    """Print summary statistics"""
    print("\n" + "="*70)
    print("TYSScopeHunter Results Summary")
    print("="*70)
    
    total = len(df)
    passed_all = df['Pass_All_Filters'].sum()
    passed_bindcraft = df['Pass_Filters'].sum()
    passed_custom = df['Pass_Custom_Filters'].sum()
    
    print(f"\n总体统计:")
    print(f"  总处理数: {total}")
    print(f"  通过所有过滤器: {passed_all} ({passed_all/total*100:.1f}%)")
    print(f"  通过BindCraft过滤器: {passed_bindcraft} ({passed_bindcraft/total*100:.1f}%)")
    print(f"  通过自定义过滤器: {passed_custom} ({passed_custom/total*100:.1f}%)")
    
    print(f"\n自定义过滤器详情:")
    tys_ok = df['TYS_Positive_Charge_OK'].sum()
    rmsd_ok = (df['Sample_RMSD'] < 3.0).sum()
    print(f"  TYS环境合格: {tys_ok} ({tys_ok/total*100:.1f}%)")
    print(f"  Sample RMSD < 3Å: {rmsd_ok} ({rmsd_ok/total*100:.1f}%)")
    
    # 失败原因统计
    print(f"\n失败原因统计:")
    failed = df[df['Pass_All_Filters'] == False]
    if len(failed) > 0:
        tys_failed = (~failed['TYS_Positive_Charge_OK']).sum()
        rmsd_failed = (failed['Sample_RMSD'] >= 3.0).sum()
        print(f"  TYS环境不合格: {tys_failed}")
        print(f"  Sample RMSD过大: {rmsd_failed}")
        
        # 统计最常见的失败过滤器
        unmet_filters = []
        for filters_str in failed['Unmet_Filters'].dropna():
            if filters_str != 'None':
                unmet_filters.extend(filters_str.split(';'))
        
        if unmet_filters:
            from collections import Counter
            filter_counts = Counter(unmet_filters)
            print(f"\n  最常见的失败过滤器:")
            for filter_name, count in filter_counts.most_common(10):
                print(f"    {filter_name}: {count}")


def print_top_designs(df: pd.DataFrame, n: int = 20):
    """Print top N designs"""
    passed = df[df['Pass_All_Filters'] == True]
    
    if len(passed) == 0:
        print("\n⚠️  没有binder通过所有过滤器！")
        return
    
    print(f"\n" + "="*70)
    print(f"Top {min(n, len(passed))} Designs (按 Average_dG 排序)")
    print("="*70)
    
    # 选择关键列
    key_cols = ['Binder_Name', 'Average_dG', 'Average_ShapeComplementarity', 
                'Average_n_InterfaceResidues', 'Average_n_InterfaceHbonds', 
                'Sample_RMSD', 'TYS_Environment']
    
    available_cols = [col for col in key_cols if col in passed.columns]
    top_designs = passed.nsmallest(n, 'Average_dG')[available_cols]
    
    print(top_designs.to_string(index=False))
    print("="*70)


def print_statistics(df: pd.DataFrame):
    """Print detailed statistics"""
    passed = df[df['Pass_All_Filters'] == True]
    
    if len(passed) == 0:
        print("\n没有通过的设计，跳过统计分析")
        return
    
    print(f"\n" + "="*70)
    print("通过设计的统计分析")
    print("="*70)
    
    # 关键指标统计
    metrics = {
        'Average_dG': '结合自由能',
        'Average_ShapeComplementarity': '形状互补性',
        'Average_n_InterfaceResidues': '界面残基数',
        'Average_n_InterfaceHbonds': '界面氢键数',
        'Sample_RMSD': '样本RMSD',
        'Interface_SASA': '界面表面积'
    }
    
    print(f"\n关键指标分布:")
    for metric, name in metrics.items():
        if metric in passed.columns:
            values = passed[metric].dropna()
            if len(values) > 0:
                print(f"\n  {name} ({metric}):")
                print(f"    均值: {values.mean():.2f}")
                print(f"    中位数: {values.median():.2f}")
                print(f"    最小值: {values.min():.2f}")
                print(f"    最大值: {values.max():.2f}")
                print(f"    标准差: {values.std():.2f}")


def export_passed_list(df: pd.DataFrame, output_file: str):
    """Export list of passed binder names"""
    passed = df[df['Pass_All_Filters'] == True]
    
    if len(passed) == 0:
        print("\n没有通过的设计，跳过导出")
        return
    
    # 保存binder名称列表
    passed['Binder_Name'].to_csv(output_file, index=False, header=False)
    print(f"\n通过的binder名称已保存到: {output_file}")


def main():
    parser = argparse.ArgumentParser(description='Analyze TYSScopeHunter filter results')
    parser.add_argument('results_csv', type=str,
                       help='Path to results CSV file')
    parser.add_argument('--top', '-t', type=int, default=20,
                       help='Number of top designs to show (default: 20)')
    parser.add_argument('--export-passed', '-e', type=str, default=None,
                       help='Export passed binder names to file')
    parser.add_argument('--detailed', '-d', action='store_true',
                       help='Show detailed statistics')
    
    args = parser.parse_args()
    
    # Load results
    df = load_results(args.results_csv)
    
    # Print summary
    print_summary(df)
    
    # Print top designs
    print_top_designs(df, args.top)
    
    # Print detailed statistics if requested
    if args.detailed:
        print_statistics(df)
    
    # Export passed list if requested
    if args.export_passed:
        export_passed_list(df, args.export_passed)
    
    print("\n" + "="*70)
    print("分析完成！")
    print("="*70)


if __name__ == '__main__':
    main()

