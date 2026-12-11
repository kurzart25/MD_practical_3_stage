#!/usr/bin/env python3
"""График из файлов .xvg (GROMACS) в PNG.

    python analysis/plot_xvg.py systems/WT/rep1/qc/npt_pressure_density.xvg
    python analysis/plot_xvg.py systems/{WT,D39A}/rep1/analysis/rmsd_complex.xvg -o rmsd.png

Каждый столбец данных рисуется на своей панели; если файлов несколько, они
накладываются друг на друга (подпись - путь к файлу). Названия осей и столбцов
берутся из заголовка .xvg. Картинка по умолчанию пишется в results/<имя файла>.png;
открыть её можно у себя на компьютере, скачав через SFTP (например, в Termius).
Нужны только numpy и matplotlib.
"""
import argparse
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read_xvg(path):
    meta = {"title": "", "xaxis": "", "yaxis": "", "legends": {}}
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("@"):
                m = re.match(r'@\s+(title|xaxis\s+label|yaxis\s+label)\s+"(.*)"', line)
                if m:
                    meta[m.group(1).split()[0]] = m.group(2)
                m = re.match(r'@\s+s(\d+)\s+legend\s+"(.*)"', line)
                if m:
                    meta["legends"][int(m.group(1))] = m.group(2)
                continue
            if line.startswith("#") or not line.strip():
                continue
            rows.append([float(x) for x in line.split()])
    return np.array(rows), meta


def clean(label):
    """Убирает разметку xmgrace: \\S2\\N -> ^2, \\xl\\f{} -> λ и т.п."""
    label = re.sub(r"\\S(.*?)\\N", r"^\1", label)
    label = re.sub(r"\\s(.*?)\\N", r"_\1", label)
    return re.sub(r"\\[a-zA-Z]\{?\}?|\\f\{\}", "", label)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("files", nargs="+", help="файлы .xvg")
    p.add_argument("-o", "--out", help="имя PNG (по умолчанию results/<первый файл>.png)")
    a = p.parse_args()

    data = [(f, *read_xvg(f)) for f in a.files]
    ncol = max(d.shape[1] for _, d, _ in data) - 1
    fig, axes = plt.subplots(ncol, 1, figsize=(8, 2.8 * ncol), squeeze=False, sharex=True)
    for f, d, meta in data:
        name = f if len(data) > 1 else None
        for j in range(1, d.shape[1]):
            ax = axes[j - 1, 0]
            ax.plot(d[:, 0], d[:, j], lw=0.8, label=name)
            ax.set_ylabel(clean(meta["legends"].get(j - 1, meta["yaxis"])))
            print(f"{f} [{clean(meta['legends'].get(j - 1, meta['yaxis']))}]: "
                  f"среднее {d[:, j].mean():.4g}, SD {d[:, j].std():.4g}")
    meta0 = data[0][2]
    axes[0, 0].set_title(clean(meta0["title"]), fontsize=10)
    axes[-1, 0].set_xlabel(clean(meta0["xaxis"]))
    if len(data) > 1:
        axes[0, 0].legend(fontsize=8)
    fig.tight_layout()

    out = a.out or os.path.join("results", os.path.splitext(os.path.basename(a.files[0]))[0] + ".png")
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    fig.savefig(out, dpi=150)
    print(f"График: {out}")


if __name__ == "__main__":
    main()
