# WHULab 生物信息学技能集

[English](README.md)

本仓库收录本实验室用于受体鉴定和蛋白结构预测的流程说明、脚本和参考文件。每个技能的 `SKILL.md` 是使用入口。

| 技能 | 准备什么 | 可以做什么 |
| --- | --- | --- |
| [受体鉴定 `receptor-analysis`](receptor-analysis/SKILL.md) | 基因组 FASTA、物种名、目标受体家族 | 从 Sensommatic 哺乳动物参考库提取已确认的家族子集，准备 `Identify/` 和任务清单。已有鉴定结果可继续提取受体序列，TAS2R 提供长度筛选、种内 CDS 去重、7TM 筛查和假基因整理流程。 |
| [蛋白结构预测 `ProteinModeling`](ProteinModeling/SKILL.md) | 蛋白 FASTA，或已有的 AlphaFold3 MSA JSON | 批量预测单链蛋白结构，支持 AlphaFold3 和 ESMFold2-Fast。AlphaFold3 可在 5290 做 CPU MSA，再到 5280 做 GPU 推理。 |

首次使用时，从对应技能的 `SKILL.md` 查看输入格式和运行命令。做受体鉴定时，先确认目标家族和参考来源，再生成 query 和命令清单。启动鉴定任务前，确认执行命令和并发数。详见[受体鉴定准备说明](receptor-analysis/references/prepare_identify.md)。

脚本中的程序、容器、数据库和主机路径按实验室服务器配置编写。在其他环境运行前，请核对并调整这些路径。
