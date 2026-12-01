#!/usr/bin/env bash
# Общие настройки. Любую переменную можно переопределить снаружи:
#   FF=amber14sb MDRUN_FLAGS="-nb gpu -pme gpu -update gpu" bash scripts/04_md.sh WT 1
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
GMX="${GMX:-gmx}"
FF="${FF:-amber99sb-ildn}"     # есть во всех версиях GROMACS; в свежих есть и amber14sb
WATER="${WATER:-tip3p}"
BOX_D="${BOX_D:-1.2}"          # нм от белка до края ячейки
SALT="${SALT:-0.15}"           # моль/л NaCl
MDP="${MDP:-$REPO/mdp}"
SYSDIR="$(realpath -m "${SYSDIR:-$REPO/systems}")"
STRUCTDIR="$(realpath -m "${STRUCTDIR:-$REPO/structures}")"   # откуда 01_build.sh берёт комплексы
HIS102="${HIS102:-HIE}"        # протонирование His102 barnase: HIE (по геометрии 1BRS), HID или HIP
MDRUN_FLAGS="${MDRUN_FLAGS:-}" # например "-nt 8" или "-nb gpu -pme gpu -update gpu"
export GMX_MAXBACKUP=-1        # перезаписывать файлы без резервных копий #file.1#

# Траектория для анализа: полная (после 05_postprocess.sh) или облегчённая из релиза
pick_traj() {
  if [[ -n "${TRAJ:-}" ]]; then echo "$TRAJ"
  elif [[ -f md_center.xtc ]]; then echo md_center.xtc
  elif [[ -f md_center_lite.xtc ]]; then echo md_center_lite.xtc
  else echo "Нет md_center.xtc / md_center_lite.xtc в $(pwd)" >&2; exit 1; fi
}

check_system() {
  case "${1:-}" in
    WT|D39A) ;;
    *) echo "Использование: $0 <WT|D39A> [replica]" >&2; exit 1 ;;
  esac
}
