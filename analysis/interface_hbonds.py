#!/usr/bin/env python3
"""Заселённость (occupancy) конкретных межбелковых водородных связей.

Отвечает на вопрос "какие именно связи теряются в D39A", чего не видно
по общему числу H-связей из gmx hbond.

    python analysis/interface_hbonds.py systems/WT/rep1 systems/D39A/rep1 --skip 0.5

В каждой папке нужны md.tpr, md_start.gro и md_center.xtc (после scripts/05_postprocess.sh)
или md_center_lite.xtc из архива с готовыми траекториями.
Требуется MDAnalysis >= 2.0.
"""
import argparse
import os
import warnings
from collections import defaultdict

import MDAnalysis as mda
from MDAnalysis.analysis.hydrogenbonds.hbond_analysis import HydrogenBondAnalysis

# molnum в MDAnalysis считается с 0: 0 = barnase, 1 = barstar
BARNASE, BARSTAR = "molnum 0", "molnum 1"


def analyse(run_dir, skip_ns, step):
    traj = next((os.path.join(run_dir, t) for t in ("md_center.xtc", "md_center_lite.xtc")
                 if os.path.exists(os.path.join(run_dir, t))), None)
    if traj is None:
        raise SystemExit(f"{run_dir}: нет md_center.xtc или md_center_lite.xtc")
    u = mda.Universe(os.path.join(run_dir, "md.tpr"), traj)
    # MDAnalysis нумерует остатки из .tpr подряд (barstar D39 стал бы 147).
    # Возвращаем исходную нумерацию PDB из md_start.gro (порядок атомов тот же).
    ref = mda.Universe(os.path.join(run_dir, "md_start.gro"))
    prot, prot_ref = u.select_atoms("protein").residues, ref.select_atoms("protein").residues
    assert len(prot) == len(prot_ref), "число остатков в md.tpr и md_start.gro не совпадает"
    prot.resids = prot_ref.resids

    protein = f"({BARNASE}) or ({BARSTAR})"
    hb = HydrogenBondAnalysis(
        universe=u,
        between=[BARNASE, BARSTAR],     # только связи между цепями
        d_a_cutoff=3.5,                 # Å
        d_h_a_angle_cutoff=150,         # градусы
    )
    # заряды и связи берутся из tpr, поэтому угадывание надёжно
    hb.hydrogens_sel = hb.guess_hydrogens(protein)
    # угадывание по заряду записывает в акцепторы backbone N у Asp/Glu (q < -0.5 в Amber): убираем
    hb.acceptors_sel = f"({hb.guess_acceptors(protein)}) and not name N"

    start = int(round(skip_ns * 1000 / u.trajectory.dt)) if u.trajectory.dt else 0
    hb.run(start=min(start, len(u.trajectory) - 1), step=step)
    nframes = hb.n_frames

    occ = defaultdict(float)
    for donor, _hydrogen, acceptor, count in hb.count_by_ids():
        d, a = u.atoms[donor], u.atoms[acceptor]
        # объединяем эквивалентные атомы (NH1/NH2, OD1/OD2 и т.п.) на уровне остатков
        key = (f"{'bn' if d.molnum == 0 else 'bs'}:{d.resname}{d.resid}",
               f"{'bn' if a.molnum == 0 else 'bs'}:{a.resname}{a.resid}")
        occ[key] += count / nframes
    return occ, nframes


def main():
    warnings.filterwarnings("ignore", module="MDAnalysis")
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("runs", nargs="+", help="папки репликаций, например systems/WT/rep1")
    p.add_argument("--skip", type=float, default=0.5, help="нс в начале, которые пропускаются")
    p.add_argument("--step", type=int, default=1, help="брать каждый N-й кадр")
    p.add_argument("--min-occ", type=float, default=0.10, help="порог вывода")
    a = p.parse_args()

    results = {}
    for run in a.runs:
        occ, n = analyse(run, a.skip, a.step)
        results[run] = occ
        print(f"{run}: {n} кадров, {sum(occ.values()):.2f} H-связей в среднем на кадр")

    names = ["/".join(os.path.normpath(r).split(os.sep)[-2:]) for r in a.runs]   # WT/rep1
    pairs = sorted({k for occ in results.values() for k in occ},
                   key=lambda k: -max(r.get(k, 0) for r in results.values()))
    print("\nЗаселённость по парам остатков (донор -> акцептор); "
          ">1 значит несколько связей между одной парой остатков")
    header = f"{'донор':<16}{'акцептор':<16}" + "".join(f"{n:>18}" for n in names)
    print(header)
    for k in pairs:
        vals = [results[r].get(k, 0.0) for r in a.runs]
        if max(vals) < a.min_occ:
            continue
        print(f"{k[0]:<16}{k[1]:<16}" + "".join(f"{v:>18.2f}" for v in vals))


if __name__ == "__main__":
    main()
