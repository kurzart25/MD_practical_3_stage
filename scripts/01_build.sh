#!/usr/bin/env bash
# Топология -> ячейка -> вода -> ионы -> индексные группы
source "$(dirname "$0")/config.sh"
check_system "${1:-}"; SYS=$1
case $SYS in WT) PDB=complex_wt.pdb ;; D39A) PDB=complex_d39a.pdb ;; esac

mkdir -p "$SYSDIR/$SYS/setup" && cd "$SYSDIR/$SYS/setup"
cp "$STRUCTDIR/$PDB" input.pdb

# 1. Топология. Имена HIE/HID/HIP уже заданы во входном PDB, pdb2gmx их сохраняет.
$GMX pdb2gmx -f input.pdb -o processed.gro -p topol.top -ff "$FF" -water "$WATER" \
     -ignh -chainsep id

# 2. Ячейка: ромбический додекаэдр, белок в центре
$GMX editconf -f processed.gro -o box.gro -c -d "$BOX_D" -bt dodecahedron

# 3. Вода
$GMX solvate -cp box.gro -cs spc216.gro -o solv.gro -p topol.top

# 4. Ионы: нейтрализация + 0.15 M NaCl
$GMX grompp -f "$MDP/ions.mdp" -c solv.gro -p topol.top -o ions.tpr -maxwarn 1
echo "SOL" | $GMX genion -s ions.tpr -o ions.gro -p topol.top \
     -pname NA -nname CL -neutral -conc "$SALT"

# 5. Индексные группы (одинаковые имена для WT и D39A)
$GMX grompp -f "$MDP/em.mdp" -c ions.gro -p topol.top -o em.tpr
$GMX select -s em.tpr -sf "$REPO/analysis/groups.sel" -on index.ndx

echo
echo "== $SYS: атомов в системе: $(sed -n 2p ions.gro)"
for itp in topol_Protein_chain_*.itp; do
  echo "   $itp: заряд $(grep 'qtot' "$itp" | tail -n 1 | awk '{print $NF}')"
done
sed -n '/^\[ molecules \]/,$p' topol.top
