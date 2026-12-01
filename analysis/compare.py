#!/usr/bin/env python3
"""Сравнение WT и D39A по файлам .xvg, которые пишет scripts/07_analysis.sh.

Нужны только numpy и matplotlib.

    python analysis/compare.py --root systems --skip 0.5 --out results

Для каждой реплики считается среднее по времени (после --skip нс),
затем по репликам: среднее ± стандартное отклонение. При одной реплике
вместо SD выводится оценка ошибки по блокам (5 блоков), и это
следует понимать как очень грубую оценку.
"""
import argparse
import csv
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SYSTEMS = {"WT": "tab:blue", "D39A": "tab:red"}

# файл -> (подпись, номер столбца данных, единицы)
SERIES = {
    "rmsd_complex.xvg":            [("RMSD комплекса (backbone)", 1, "нм")],
    "rmsd_barstar_on_barnase.xvg": [("RMSD barstar после подгонки по barnase", 1, "нм")],
    "hbnum.xvg":                   [("Межбелковые H-связи", 1, "шт.")],
    "contacts.xvg":                [("Контакты тяжёлых атомов < 0.45 нм", 1, "шт.")],
    "water_pocket.xvg":            [("Вода у позиции 39 (OW < 0.4 нм)", 1, "шт.")],
    "interaction_energy.xvg": [
        ("Coulomb: barnase – остаток 39", 1, "кДж/моль"),
        ("Coulomb: barnase – остальной barstar", 3, "кДж/моль"),
        ("Coulomb: остаток 39 – вода и ионы", 5, "кДж/моль"),
    ],
    "distances.xvg": [
        ("d(CB39 – R83 CZ)", 1, "нм"),
        ("d(CB39 – R87 CZ)", 2, "нм"),
        ("d(CB39 – H102 CE1)", 3, "нм"),
        ("d(CB39 – K27 NZ)", 4, "нм"),
        ("d(E76 CD – R59 CZ), контроль", 5, "нм"),
    ],
}


def read_xvg(path):
    """Читает .xvg; время переводится в нс, если файл записан в пс."""
    rows, in_ps = [], False
    with open(path) as fh:
        for line in fh:
            if line.startswith("@") and "xaxis" in line and "(ps)" in line:
                in_ps = True
            if line.startswith(("#", "@")) or not line.strip():
                continue
            rows.append([float(x) for x in line.split()])
    data = np.array(rows)
    if in_ps:
        data[:, 0] /= 1000.0
    return data


def block_sem(x, nblocks=5):
    if len(x) < nblocks * 2:
        return np.nan
    blocks = np.array_split(x, nblocks)
    means = np.array([b.mean() for b in blocks])
    return means.std(ddof=1) / np.sqrt(nblocks)


def replicas(root, system):
    return sorted(glob.glob(os.path.join(root, system, "rep*", "analysis")))


def time_series(root, skip, out):
    table = []
    panels = [(f, *spec) for f, specs in SERIES.items() for spec in specs]
    ncol = 2
    nrow = int(np.ceil(len(panels) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(12, 3.0 * nrow), squeeze=False)

    for ax, (fname, label, col, unit) in zip(axes.flat, panels):
        for system, color in SYSTEMS.items():
            per_rep = []
            for i, adir in enumerate(replicas(root, system)):
                path = os.path.join(adir, fname)
                if not os.path.exists(path):
                    continue
                d = read_xvg(path)
                t, y = d[:, 0], d[:, col]
                ax.plot(t, y, color=color, alpha=0.35 if i else 0.8, lw=0.8,
                        label=system if i == 0 else None)
                sel = y[t >= skip] if (t >= skip).sum() > 1 else y
                per_rep.append((sel.mean(), block_sem(sel)))
            if not per_rep:
                continue
            means = np.array([m for m, _ in per_rep])
            if len(means) > 1:
                err, err_kind = means.std(ddof=1), "SD по репликам"
            else:
                err, err_kind = per_rep[0][1], "блочная SEM (1 реплика)"
            table.append({"величина": label, "система": system, "реплик": len(means),
                          "среднее": round(means.mean(), 3), "ошибка": round(err, 3),
                          "тип ошибки": err_kind, "единицы": unit})
        ax.axvline(skip, color="gray", ls=":", lw=0.8)
        ax.set_title(label, fontsize=10)
        ax.set_xlabel("время, нс")
        ax.set_ylabel(unit)
        if ax.get_legend_handles_labels()[0]:
            ax.legend(fontsize=8)
    for ax in axes.flat[len(panels):]:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "timeseries.png"), dpi=150)
    return table


def crystal_rmsf(pdb, chain):
    """RMSF C-alpha из B-факторов кристалла: B = 8π²<u²>/3, то есть RMSF = sqrt(3B/8π²)."""
    res, rmsf_nm = [], []
    with open(pdb) as fh:
        for line in fh:
            if line.startswith("ATOM") and line[12:16] == " CA " and line[21] == chain \
                    and line[16] in " A":
                res.append(int(line[22:26]))
                rmsf_nm.append(np.sqrt(3 * float(line[60:66]) / (8 * np.pi ** 2)) / 10)
    return dict(zip(res, rmsf_nm))


def rmsf(root, out, pdb):
    marks = {"rmsf_barnase.xvg": ("barnase", "A", [27, 59, 83, 87, 102]),
             "rmsf_barstar.xvg": ("barstar", "D", [29, 35, 39, 76])}
    fig, axes = plt.subplots(2, 1, figsize=(11, 6.5))
    for ax, (fname, (name, chain, resids)) in zip(axes, marks.items()):
        xtal = crystal_rmsf(pdb, chain) if os.path.exists(pdb) else {}
        if xtal:
            ax.plot(list(xtal), list(xtal.values()), color="gray", lw=1,
                    label="кристалл 1BRS (из B-факторов)")
        for system, color in SYSTEMS.items():
            curves = [read_xvg(os.path.join(a, fname)) for a in replicas(root, system)
                      if os.path.exists(os.path.join(a, fname))]
            if not curves:
                continue
            res = curves[0][:, 0]
            y = np.array([c[:, 1] for c in curves])
            ax.plot(res, y.mean(0), color=color, label=f"{system} (n={len(curves)})")
            if len(curves) > 1:
                ax.fill_between(res, y.mean(0) - y.std(0), y.mean(0) + y.std(0),
                                color=color, alpha=0.2)
            common = [i for i, r in enumerate(res) if int(r) in xtal]
            if system == "WT" and len(common) > 2:
                md = y.mean(0)[common]
                bx = np.array([xtal[int(res[i])] for i in common])
                print(f"RMSF {name}: MD (WT) {md.mean():.3f} нм, кристалл {bx.mean():.3f} нм, "
                      f"корреляция по остаткам r = {np.corrcoef(md, bx)[0, 1]:.2f}")
        for r in resids:
            ax.axvline(r, color="gray", ls=":", lw=0.8)
            ax.text(r, ax.get_ylim()[1] * 0.95, str(r), fontsize=7, ha="center")
        ax.set_title(f"RMSF C-alpha, {name}", fontsize=10)
        ax.set_xlabel("номер остатка")
        ax.set_ylabel("нм")
        if ax.get_legend_handles_labels()[0]:
            ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "rmsf.png"), dpi=150)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", default="systems", help="папка с WT/ и D39A/")
    p.add_argument("--skip", type=float, default=0.5, help="нс в начале, которые не усредняются")
    p.add_argument("--out", default="results")
    p.add_argument("--pdb", default="structures/1brs.pdb", help="кристалл для сравнения RMSF")
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)

    table = time_series(a.root, a.skip, a.out)
    rmsf(a.root, a.out, a.pdb)

    with open(os.path.join(a.out, "summary.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(table[0].keys()))
        w.writeheader()
        w.writerows(table)

    width = max(len(r["величина"]) for r in table)
    print(f"{'величина':<{width}}  {'WT':>16}  {'D39A':>16}")
    for label in dict.fromkeys(r["величина"] for r in table):
        cells = []
        for system in SYSTEMS:
            r = next((r for r in table if r["величина"] == label and r["система"] == system), None)
            cells.append(f"{r['среднее']:.3f} ± {r['ошибка']:.3f}" if r else "—")
        print(f"{label:<{width}}  {cells[0]:>16}  {cells[1]:>16}")
    print(f"\nГрафики и таблица: {a.out}/timeseries.png, {a.out}/rmsf.png, {a.out}/summary.csv")


if __name__ == "__main__":
    main()
