#!/usr/bin/env bash
# Входные файлы для webPIPSA (https://pipsa.h-its.org/pipsa/): barstar дикого типа и
# аланиновые мутанты остатков интерфейса. Все структуры уже совмещены (одна геометрия),
# поэтому в webPIPSA можно выбрать "already superimposed" и задать сферу интерфейса.
#   MUTANTS="29 35 39 76" bash scripts/10_pipsa_inputs.sh
source "$(dirname "$0")/config.sh"
MUTANTS="${MUTANTS:-29 35 39 76}"
OUT="$REPO/electrostatics/pipsa"
mkdir -p "$OUT"

# Только barstar (цепь D); стандартные имена HIS: webPIPSA сам добавляет водороды
awk '/^ATOM/ && substr($0,22,1)=="D" {print} END {print "END"}' "$REPO/structures/complex_wt.pdb" \
  | sed 's/HI[EP]/HIS/' > "$OUT/bs_WT.pdb"

for r in $MUTANTS; do
  name=$(awk -v r="$r" '/^ATOM/ && substr($0,23,4)+0==r {print substr($0,18,3); exit}' "$OUT/bs_WT.pdb")
  [[ -z "$name" ]] && { echo "нет остатка $r" >&2; exit 1; }
  one=$(python3 -c "print({'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}['$name'])")
  awk -v r="$r" '
  /^ATOM/ && substr($0,23,4)+0==r {
    an = substr($0,13,4); gsub(/ /,"",an)
    if (an!="N" && an!="CA" && an!="C" && an!="O" && an!="CB") next
    $0 = substr($0,1,17) "ALA" substr($0,21)
  }
  { print }' "$OUT/bs_WT.pdb" > "$OUT/bs_${one}${r}A.pdb"
done

# Центр и радиус сферы интерфейса: CA barstar ближе 8 Å к barnase
python3 - "$REPO/structures/complex_wt.pdb" << 'PY' | tee "$OUT/region.txt"
import sys
import numpy as np
A, D = [], {}
for l in open(sys.argv[1]):
    if not l.startswith("ATOM"):
        continue
    x = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    if l[21] == "A":
        A.append(x)
    elif l[21] == "D" and l[12:16].strip() == "CA":
        D[int(l[22:26])] = x
A = np.array(A)
iface = {r: x for r, x in D.items() if np.linalg.norm(A - x, axis=1).min() < 8.0}
X = np.array(list(iface.values()))
c = X.mean(0)
rad = np.linalg.norm(X - c, axis=1).max() + 4.0
print(f"Остатки интерфейса barstar ({len(iface)}): {' '.join(map(str, sorted(iface)))}")
print(f"Сфера для webPIPSA: центр {c[0]:.1f} {c[1]:.1f} {c[2]:.1f}, радиус {rad:.0f} Å")
PY
ls "$OUT"/*.pdb | xargs -n1 basename | paste -sd' '
