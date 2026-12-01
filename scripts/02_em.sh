#!/usr/bin/env bash
source "$(dirname "$0")/config.sh"
check_system "${1:-}"; SYS=$1
cd "$SYSDIR/$SYS/setup"

$GMX grompp -f "$MDP/em.mdp" -c ions.gro -p topol.top -n index.ndx -o em.tpr
$GMX mdrun -deffnm em $MDRUN_FLAGS

echo "Potential" | $GMX energy -f em.edr -o potential.xvg
grep -E "Potential Energy|Maximum force" em.log | tail -n 2
