# Optimización Multi-Objetivo de Mega-Constelaciones de Satélites LEO mediante Algoritmos Evolutivos

**Autor:** Fernando May Fuentes (费尔南多)  
**Institución:** Beihang University (BUAA) — School of Information and Communication Engineering  
**Asignatura:** Intelligent Optimization Methods (智能优化方法) — Prof. Lu Hui (路辉)  
**Matrícula:** LJ2502204  
**Correo:** fmayf@buaa.edu.cn  

## Resumen

Este repositorio contiene un paquete de investigación completo para la optimización multi-objetivo de mega-constelaciones de satélites en órbita baja terrestre (LEO) mediante algoritmos evolutivos. El proyecto aplica NSGA-II (Non-dominated Sorting Genetic Algorithm II) para optimizar los parámetros de constelaciones Walker-Delta (número de satélites, planos orbitales, altitud, inclinación) considerando tres objetivos en conflicto: cobertura, latencia y costo.

## Estructura del Repositorio

```
mega-constellation-optimization/
├── mega_constellation_optimizer.py   # Simulador NSGA-II + Walker-Delta
├── main_en.tex                        # Artículo IEEE (inglés, 5 págs.)
├── main_zh.tex                        # Artículo IEEE (chino, 4 págs.)
├── main_es.tex                        # Artículo IEEE (español, 5 págs.)
├── presentation.tex                   # Diapositivas Beamer (inglés, 16)
├── references.bib                     # 24 referencias con DOI
├── backlog.md                         # 4 temas de investigación propuestos
├── nsgaii_results.csv                 # Datos crudos de optimización
├── figures/                           # Figuras generadas + tablas LaTeX
│   ├── fig1_pareto_front.pdf
│   ├── fig2_coverage_vs_altitude.pdf
│   ├── fig3_constellation_size.pdf
│   ├── fig4_orbital_config.pdf
│   ├── fig5_ground_tracks.pdf
│   └── pareto_summary.tex
├── *.pdf                              # Archivos PDF compilados
└── .gitignore
```

## Resultados de Simulación

El optimizador NSGA-II se ejecutó con población 80 durante 20 generaciones, produciendo 60 soluciones Pareto-óptimas:

| Diseño | $N_{\text{sat}}$ | $P$ | $h$ [km] | inc [$^\circ$] | Cobertura | Latencia [ms] | Costo |
|--------|:---:|:---:|:--------:|:--------------:|:--------:|:------------:|:----:|
| Máx. Cobertura | 13 | 1 | 1,315 | 36 | 59.3% | 37.4 | 0.026 |
| Mín. Latencia | 320 | 16 | 187 | 36 | 19.3% | 11.6 | 0.640 |
| Mín. Costo | 10 | 1 | 1,315 | 36 | 58.0% | 37.4 | 0.020 |

**Hallazgo clave:** La región óptima para cobertura global costo-efectiva es aproximadamente 100–200 satélites.

## Cómo Ejecutar

```bash
# Ejecutar el optimizador (genera figuras + datos)
python mega_constellation_optimizer.py 80 20

# Compilar artículos (requiere xelatex + bibtex)
xelatex main_en.tex && bibtex main_en && xelatex main_en.tex && xelatex main_en.tex
xelatex main_zh.tex && bibtex main_zh && xelatex main_zh.tex && xelatex main_zh.tex
xelatex main_es.tex && bibtex main_es && xelatex main_es.tex && xelatex main_es.tex

# Compilar presentación
xelatex presentation.tex
```

## Dependencias

- Python 3.8+ con numpy, scipy, matplotlib, pandas
- Distribución LaTeX con xelatex, bibtex, IEEEtran
- Paquetes xeCJK / fontspec (para soporte CJK)

## Backlog

Ver `backlog.md` para 4 temas de investigación propuestos:
1. ✅ **Optimización de Mega-Constelaciones LEO** (este proyecto)
2. ⏳ Optimización de Recursos ISAC/JASC mediante DRL
3. ⏳ Despliegue y Ruteo de Constelaciones mediante ACO
4. ⏳ Optimización Robusta para Seguridad en Comunicaciones

## Licencia

Uso académico. Publicado como proyecto de la asignatura Intelligent Optimization Methods en Beihang University.
