#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import dendropy
from collections import Counter

# 读取树文件并解析
def load_trees(file_path):
    trees = dendropy.TreeList.get(path=file_path, schema="newick")
    return trees

# 计算拓扑结构的唯一性（标准化）
def get_topology(tree):
    tree.encode_bipartitions()  # 将树的分支编码
    return tree.as_string(schema="newick", suppress_edge_lengths=True)

# 统计拓扑结构数量
def count_topologies(trees):
    topology_counter = Counter()
    for tree in trees:
        topology = get_topology(tree)
        topology_counter[topology] += 1
    return topology_counter

# 主函数
def main():
    file_path = "3973_singcopy_gene.tree"  # 替换为你的树文件路径
    trees = load_trees(file_path)
    
    topology_counter = count_topologies(trees)
    
    # 输出结果
    print("Total trees: {}".format(len(trees)))
    print("Unique topologies: {}".format(len(topology_counter)))
    print("\nTopology frequencies:")
    for topology, count in topology_counter.most_common():
        print("{} : {}".format(topology.strip(), count))
    
    # 保存到文件
    with open("topology_statistics.txt", "w") as f:
        f.write("Total trees: {}\n".format(len(trees)))
        f.write("Unique topologies: {}\n".format(len(topology_counter)))
        f.write("\nTopology frequencies:\n")
        for topology, count in topology_counter.most_common():
            f.write("{} : {}\n".format(topology.strip(), count))

if __name__ == "__main__":
    main()

