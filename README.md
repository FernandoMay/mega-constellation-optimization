# Multi-Objective Optimization of LEO Satellite Mega-Constellations Using Evolutionary Algorithms

**Author:** Fernando May Fuentes (费尔南多)  
**Institution:** Beihang University (BUAA) — School of Information and Communication Engineering  
**Course:** Intelligent Optimization Methods (智能优化方法) — Prof. Lu Hui (路辉)  
**Student ID:** LJ2502204  
**Email:** fmayf@buaa.edu.cn  

## Overview

This repository contains a complete research package for the multi-objective optimization of Low Earth Orbit (LEO) satellite mega-constellations using evolutionary algorithms. The project applies NSGA-II (Non-dominated Sorting Genetic Algorithm II) to optimize the Walker-Delta constellation parameters (number of satellites, orbital planes, altitude, inclination) for three conflicting objectives: coverage, latency, and cost.

## Repository Structure

```
mega-constellation-optimization/
├── mega_constellation_optimizer.py   # NSGA-II + Walker-Delta constellation simulator
├── main_en.tex                        # IEEE paper (English, 5 pages)
├── main_zh.tex                        # IEEE paper (Chinese, 4 pages)
├── main_es.tex                        # IEEE paper (Spanish, 5 pages)
├── presentation.tex                   # Beamer slides (English, 16 slides)
├── references.bib                     # 24 references with DOIs
├── backlog.md                         # 4 proposed research topics
├── nsgaii_results.csv                 # Raw optimization data
├── figures/                           # Generated figures + LaTeX tables
│   ├── fig1_pareto_front.pdf
│   ├── fig2_coverage_vs_altitude.pdf
│   ├── fig3_constellation_size.pdf
│   ├── fig4_orbital_config.pdf
│   ├── fig5_ground_tracks.pdf
│   └── pareto_summary.tex
├── *.pdf                              # Compiled outputs
└── .gitignore
```

## Simulation Results

The NSGA-II optimizer was executed with population size 80 for 20 generations, producing 60 Pareto-optimal solutions:

| Design | $N_{\text{sat}}$ | $P$ | $h$ [km] | inc [$^\circ$] | Coverage | Latency [ms] | Cost |
|--------|:---:|:---:|:--------:|:--------------:|:--------:|:------------:|:----:|
| Max Coverage | 13 | 1 | 1,315 | 36 | 59.3% | 37.4 | 0.026 |
| Min Latency | 320 | 16 | 187 | 36 | 19.3% | 11.6 | 0.640 |
| Min Cost | 10 | 1 | 1,315 | 36 | 58.0% | 37.4 | 0.020 |

**Key finding:** The optimal operating region for cost-effective global coverage is approximately 100–200 satellites.

## How to Run

```bash
# Run the optimizer (generates figures + data)
python mega_constellation_optimizer.py 80 20

# Compile papers (requires xelatex + bibtex)
xelatex main_en.tex && bibtex main_en && xelatex main_en.tex && xelatex main_en.tex
xelatex main_zh.tex && bibtex main_zh && xelatex main_zh.tex && xelatex main_zh.tex
xelatex main_es.tex && bibtex main_es && xelatex main_es.tex && xelatex main_es.tex

# Compile presentation
xelatex presentation.tex
```

## Dependencies

- Python 3.8+ with numpy, scipy, matplotlib, pandas
- LaTeX distribution with xelatex, bibtex, IEEEtran
- xeCJK / fontspec packages (for Chinese/Japanese/Korean support)

## Backlog

See `backlog.md` for 4 proposed research topics:
1. ✅ **LEO Mega-Constellation Optimization** (this project)
2. ⏳ ISAC/JASC Resource Optimization via DRL
3. ⏳ Constellation Deployment & Routing via ACO
4. ⏳ Robust Optimization for Communication Security

## License

Academic use. Published as course project for Intelligent Optimization Methods at Beihang University.
