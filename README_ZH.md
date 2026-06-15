# 基于进化算法的低轨卫星巨型星座多目标优化

**作者：** 费尔南多 (Fernando May Fuentes)  
**院校：** 北京航空航天大学 (BUAA) — 电子信息工程学院  
**课程：** 智能优化方法 — 授课教师：路辉 教授  
**学号：** LJ2502204  
**邮箱：** fmayf@buaa.edu.cn  

## 概述

本仓库包含一个完整的低地球轨道（LEO）卫星巨型星座多目标优化研究项目，采用进化算法（NSGA-II）对Walker-Delta星座参数（卫星数量、轨道平面数、轨道高度、轨道倾角）进行优化，同时优化覆盖率、时延和成本三个相互冲突的目标。

## 仓库结构

```
mega-constellation-optimization/
├── mega_constellation_optimizer.py   # NSGA-II + Walker-Delta星座模拟器
├── main_en.tex                        # IEEE论文（英文，5页）
├── main_zh.tex                        # IEEE论文（中文，4页）
├── main_es.tex                        # IEEE论文（西班牙文，5页）
├── presentation.tex                   # Beamer幻灯片（英文，16页）
├── references.bib                     # 24篇参考文献（含DOI）
├── backlog.md                         # 4个研究课题提案
├── nsgaii_results.csv                 # 原始优化数据
├── figures/                           # 生成图表 + LaTeX表格
│   ├── fig1_pareto_front.pdf
│   ├── fig2_coverage_vs_altitude.pdf
│   ├── fig3_constellation_size.pdf
│   ├── fig4_orbital_config.pdf
│   ├── fig5_ground_tracks.pdf
│   └── pareto_summary.tex
├── *.pdf                              # 编译输出文件
└── .gitignore
```

## 仿真结果

NSGA-II优化器以种群大小80运行20代，产生60个Pareto最优解：

| 设计 | $N_{\text{sat}}$ | $P$ | $h$ [km] | 倾角 [$^\circ$] | 覆盖率 | 时延 [ms] | 成本 |
|--------|:---:|:---:|:--------:|:--------------:|:--------:|:------------:|:----:|
| 最大覆盖率 | 13 | 1 | 1,315 | 36 | 59.3% | 37.4 | 0.026 |
| 最低时延 | 320 | 16 | 187 | 36 | 19.3% | 11.6 | 0.640 |
| 最低成本 | 10 | 1 | 1,315 | 36 | 58.0% | 37.4 | 0.020 |

**关键发现：** 成本效益最优的全球覆盖区域约为100–200颗卫星。

## 运行方式

```bash
# 运行优化器（生成图表和数据）
python mega_constellation_optimizer.py 80 20

# 编译论文（需要xelatex + bibtex）
xelatex main_en.tex && bibtex main_en && xelatex main_en.tex && xelatex main_en.tex
xelatex main_zh.tex && bibtex main_zh && xelatex main_zh.tex && xelatex main_zh.tex
xelatex main_es.tex && bibtex main_es && xelatex main_es.tex && xelatex main_es.tex

# 编译演示文稿
xelatex presentation.tex
```

## 依赖环境

- Python 3.8+ 含 numpy, scipy, matplotlib, pandas
- LaTeX 发行版含 xelatex, bibtex, IEEEtran
- xeCJK / fontspec 宏包（支持中文/日文/韩文）

## 待办课题

详见 `backlog.md`，包含4个研究课题提案：
1. ✅ **LEO巨型星座优化**（本项目）
2. ⏳ 基于深度强化学习的ISAC/JASC资源优化
3. ⏳ 基于蚁群算法的星座部署与路由优化
4. ⏳ 通信安全鲁棒优化

## 许可

学术用途。作为北京航空航天大学智能优化方法课程项目发布。
