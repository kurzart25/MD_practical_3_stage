#!/usr/bin/env python3
"""Аланиновое сканирование barstar: MM/GBSA (gmx_MMPBSA) против эксперимента.

Готовые результаты по трём репликам WT лежат в analysis/alascan_wt.csv.
Нужны только numpy и matplotlib.

    python analysis/alascan_plot.py --out results

Для каждой мутации: ΔΔH каждой реплики и среднее ± SD по репликам.
Пересобрать таблицу из result_<остаток>.dat, которые пишет
scripts/11_alanine_scan.sh:

    python analysis/alascan_plot.py --from-runs systems
"""
import argparse
import csv
import glob
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# ΔΔG связывания с barnase WT, ккал/моль (Schreiber & Fersht, 1993, 1995)
EXP = {29: ("Y29A", 3.4), 35: ("D35A", 4.5), 39: ("D39A", 7.7), 76: ("E76A", 1.4)}
FIELDS = ["replica", "residue", "mutant", "ddH", "ddH_sem", "dG_wt", "dG_wt_sem"]


def read_dat(path):
    """ΔG WT и ΔΔH мутанта (среднее и стандартная ошибка) из результата gmx_MMPBSA."""
    # столбцы строк ΔTOTAL и ΔΔTOTAL: среднее, SD (prop.), SD, SEM (prop.), SEM
    text = open(path, encoding="utf-8").read()
    dg = re.search(r"^\s*ΔTOTAL\s+(.*)$", text, re.M).group(1).split()
    ddh = re.search(r"^\s*ΔΔTOTAL\s+(.*)$", text, re.M).group(1).split()
    return float(dg[0]), float(dg[-1]), float(ddh[0]), float(ddh[-1])


def from_runs(root, path):
    rows = []
    for d in sorted(glob.glob(os.path.join(root, "WT", "rep*", "alascan"))):
        rep = os.path.basename(os.path.dirname(d))
        for r, (name, _) in EXP.items():
            f = os.path.join(d, f"result_{r}.dat")
            if os.path.exists(f):
                dg, dg_sem, ddh, ddh_sem = read_dat(f)
                rows.append(dict(replica=rep, residue=r, mutant=name, ddH=ddh, ddH_sem=ddh_sem,
                                 dG_wt=dg, dG_wt_sem=dg_sem))
    if not rows:
        raise SystemExit(f"Нет {root}/WT/rep*/alascan/result_*.dat")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    print(f"Таблица: {path}")


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--csv", default=os.path.join(os.path.dirname(__file__), "alascan_wt.csv"))
    p.add_argument("--from-runs", metavar="ROOT", help="пересобрать --csv из ROOT/WT/rep*/alascan/")
    p.add_argument("--out", default="results")
    a = p.parse_args()
    if a.from_runs:
        from_runs(a.from_runs, a.csv)
    os.makedirs(a.out, exist_ok=True)

    rows = list(csv.DictReader(open(a.csv)))
    calc = {r: [float(x["ddH"]) for x in rows if int(x["residue"]) == r] for r in EXP}
    dg = {x["replica"]: float(x["dG_wt"]) for x in rows}   # одинаков для всех мутаций реплики

    print(f"ΔG связывания WT, MM/GBSA: {np.mean(list(dg.values())):.1f} ± "
          f"{np.std(list(dg.values()), ddof=1):.1f} ккал/моль (реплик: {len(dg)}), эксперимент −18.9")
    print(f"{'мутант':8s}{'эксп.':>8s}{'MM/GBSA':>16s}{'отношение':>11s}   по репликам")
    for r, (name, e) in EXP.items():
        x = np.array(calc[r])
        print(f"{name:8s}{e:8.1f}{x.mean():9.1f} ± {x.std(ddof=1):4.1f}{x.mean() / e:11.1f}   "
              + " ".join(f"{v:.1f}" for v in x))

    names = [n for n, _ in EXP.values()]
    pos = np.arange(len(EXP))
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.bar(pos - 0.2, [e for _, e in EXP.values()], 0.4, color="0.6", label="эксперимент (ΔΔG)")
    ax.bar(pos + 0.2, [np.mean(calc[r]) for r in EXP], 0.4, color="tab:blue",
           yerr=[np.std(calc[r], ddof=1) for r in EXP], capsize=3, label="MM/GBSA (ΔΔH), реплики — точки")
    for i, r in enumerate(EXP):
        ax.plot([i + 0.2] * len(calc[r]), calc[r], "k.", ms=4)
    ax.set_xticks(pos, names)
    ax.set_ylabel("ккал/моль")
    ax.legend()
    ax.set_title("Аланиновое сканирование barstar")
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "alascan.png"), dpi=150)
    print(f"\nГрафик: {os.path.join(a.out, 'alascan.png')}")


if __name__ == "__main__":
    main()
