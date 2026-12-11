# Практикум по молекулярной динамике: barnase–barstar и мутация D39A

Барназа (рибонуклеаза *Bacillus amyloliquefaciens*) и её ингибитор барстар
образуют один из самых прочных известных белковых комплексов:
$K_d \approx 10^{-14}$ M, время полураспада около суток. Замена одного
остатка барстара, Asp39 → Ala, ослабляет связывание на 7.7 ккал/моль
(в ~10⁵ раз). Мы моделируем оба комплекса в GROMACS, анализируем
траектории в GROMACS, Python и VMD и выясняем, какие изменения в
интерфейсе сопровождают мутацию и что MD может и чего не может сказать о
прочности комплекса.

## С чего начать

| Документ | Содержание |
|---|---|
| [docs/00_md_basics.md](docs/00_md_basics.md) | что такое MD: силовое поле, вода, PBC, PME, термостат, эквилибрация, временные масштабы |
| [docs/01_binding_theory.md](docs/01_binding_theory.md) | $K_d$, ΔG, $k_\text{on}$, $k_\text{off}$; как их измеряют; электростатика, экранирование, десольватация, наведение; как считают ΔG и $k_\text{off}$ |
| [docs/02_practicum_guide.md](docs/02_practicum_guide.md) | пошаговый гайд с командами |

## Установка

```bash
git clone https://github.com/kurzart25/MD_practical_3_stage.git && cd MD_practical_3_stage
CONDA_PLUGINS_USE_SHARDED_REPODATA=false conda env create -f environment.yml && conda activate ib-md
wget https://github.com/kurzart25/MD_practical_3_stage/releases/latest/download/barnase_barstar_md.tar.gz
tar xzf barnase_barstar_md.tar.gz && mv barnase_barstar_md systems
```

`CONDA_PLUGINS_USE_SHARDED_REPODATA=false` отключает новый кэш индекса
пакетов (SQLite) в conda ≥ 25. Если кэш пакетов лежит на сетевом диске
(NFS, домашние папки на кластере), без этой переменной `conda env create`
падает с `sqlite3.OperationalError: database is locked`. На локальном диске
переменная ничего не ломает, только индекс скачивается целиком.

Дальше — по [гайду](docs/02_practicum_guide.md). VMD устанавливается
отдельно: <https://www.ks.uiuc.edu/Research/vmd/>.

## Структура репозитория

```
structures/   1BRS и подготовленные комплексы WT и D39A
mdp/          параметры GROMACS: ions, em, nvt (100 пс), npt (200 пс), md (100 нс)
scripts/      00 подготовка структуры (PDBFixer)    05 снятие артефактов PBC
              01 топология, ячейка, вода, ионы      06 контроль качества
              02 минимизация энергии                07 анализ (RMSD, RMSF, H-связи, контакты, расстояния, вода)
              03 NVT + NPT                          08 энергия взаимодействия Coulomb/LJ
              04 production MD                      09 потенциал поверхности (PDB2PQR + APBS)
                                                    10 файлы для webPIPSA (мутанты barstar)
                                                    11 MM/GBSA и аланиновое сканирование (gmx_MMPBSA)
analysis/     groups.sel (индексные группы), compare.py (сводка WT/D39A),
              interface_hbonds.py (какие H-связи теряются, MDAnalysis),
              alascan_plot.py и alascan_wt.csv (аланиновое сканирование MM/GBSA против эксперимента),
              mmgbsa_d39a_rep1/ (готовый пример расчёта MM/GBSA из гайда),
              electrostatics_toy.py,
              plot_xvg.py (графики .xvg в PNG)
vmd/          01 структура 1BRS и окружение D39    03 траектория: интерфейс, H-связи, вода
              02 мутация и сравнение с WT          04 электростатический потенциал
              view.tcl (общие настройки вида, подключается скриптами)
```

## Инструменты

| Инструмент | Зачем |
|---|---|
| **GROMACS** (2026 или новее) | подготовка систем, MD и анализ траекторий |
| **VMD** | структура, мутация, интерфейс, вода, электростатический потенциал |
| **PDBFixer** | достройка неразрешённых в кристалле остатков и атомов |
| **MDAnalysis** | какие межбелковые водородные связи теряются |
| **numpy, matplotlib** | сводка WT/D39A и графики |
| **PDB2PQR, APBS** | электростатический потенциал поверхностей (по желанию) |
| **gmx_MMPBSA, AmberTools** | MM/GBSA и вычислительное аланиновое сканирование (по желанию, `environment_mmpbsa.yml`) |
| **MolSurfer, webPIPSA** | карта интерфейса и сравнение потенциалов мутантов, веб-сервисы (по желанию) |

Всё, кроме VMD и gmx_MMPBSA, ставится из `environment.yml`.

## Данные и ссылки

Структура 1BRS (Buckle, Schreiber, Fersht, 1994) берётся из Protein Data Bank.
Структура мутантного комплекса для сравнения — PDB 2ZA4 (Urakubo, Ikura,
Ito, 2008). Полный список литературы — в
[docs/01_binding_theory.md](docs/01_binding_theory.md).
