#!/usr/bin/env python3
"""Проверка и достройка структуры перед pdb2gmx (PDBFixer).

* находит пропущенные остатки по записям SEQRES; внутренние разрывы достраивает,
  неупорядоченные концевые хвосты не трогает (их нет и в кристалле);
* достраивает недостающие тяжёлые атомы боковых цепей;
* водороды не добавляет: их строит pdb2gmx (-ignh);
* сохраняет исходные номера остатков и идентификаторы цепей.

    python scripts/fix_structure.py input.pdb output.pdb

Почему это важно: pdb2gmx не останавливается на разрыве цепи. Он пишет
"Long Bond" и соединяет остатки по обе стороны разрыва ковалентной связью,
после чего минимизация стягивает их. Структура молча искажается.
"""
import sys

from openmm.app import PDBFile
from pdbfixer import PDBFixer


def main(src, dst):
    fixer = PDBFixer(filename=src)
    chains = list(fixer.topology.chains())

    fixer.findMissingResidues()
    terminal, internal = {}, {}
    for (ci, ri), names in fixer.missingResidues.items():
        n_res = len(list(chains[ci].residues()))
        (terminal if ri in (0, n_res) else internal)[(ci, ri)] = names
    fixer.missingResidues = internal

    for (ci, ri), names in sorted(internal.items()):
        res = list(chains[ci].residues())
        print(f"  цепь {chains[ci].id}: разрыв после {res[ri - 1].name}{res[ri - 1].id}, "
              f"достраиваю {len(names)} остатк.: {' '.join(names)}")
    for (ci, ri), names in sorted(terminal.items()):
        print(f"  цепь {chains[ci].id}: {len(names)} концевых остатков не разрешено в кристалле, "
              f"не достраиваю ({' '.join(names)})")

    fixer.findMissingAtoms()
    n_atoms = sum(len(v) for v in fixer.missingAtoms.values())
    for res, atoms in fixer.missingAtoms.items():
        print(f"  {res.chain.id} {res.name}{res.id}: недостающие атомы {' '.join(a.name for a in atoms)}")
    fixer.missingTerminals = {}          # концевые OXT pdb2gmx построит сам
    fixer.addMissingAtoms()              # строит и пропущенные остатки, и атомы

    with open(dst, "w") as fh:
        PDBFile.writeFile(fixer.topology, fixer.positions, fh, keepIds=True)

    if not internal and not n_atoms:
        print("  разрывов и недостающих тяжёлых атомов нет")
    print(f"  записано: {dst}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
