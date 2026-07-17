#!/usr/bin/env python3
# -*- coding: utf-8 -*-

#如果需要可视化，可以用 matplotlib 将频率分布绘制为柱状图
import matplotlib.pyplot as plt

# 可视化拓扑结构频率分布
def visualize_topologies(topology_counter):
    topologies = list(topology_counter.keys())
    counts = list(topology_counter.values())
    
    plt.figure(figsize=(10, 6))
    plt.bar(range(len(topologies)), counts, color='skyblue')
    plt.xlabel("Topology Index", fontsize=12)
    plt.ylabel("Frequency", fontsize=12)
    plt.title("Topology Frequency Distribution", fontsize=14)
    plt.show()

# 在主函数中调用
visualize_topologies(topology_counter)

