#!/usr/bin/env bash
# Подготовка WT и D39A без VMD (то же самое делает vmd/01_prepare_structure.tcl,
# но этот скрипт дополнительно проверяет и достраивает разрывы цепей).
#  1. цепи A (barnase) и D (barstar) из 1BRS; только ATOM, altloc " " или "A",
#     без воды и водородов; записи SEQRES сохраняются для PDBFixer
#  2. PDBFixer: внутренние пропущенные остатки и недостающие тяжёлые атомы
#  3. фиксированное протонирование His, одинаковое для WT и D39A:
#     barnase H18 = HIE, H102 = $HIS102 (по умолчанию HIE), barstar H17 = HIE.
#     В 1BRS атом NE2 His102 образует водородную связь с карбоксилатом Asp39
#     barstar (донор NE2-H), а ND1 принимает водородную связь от NH остова Gly31,
#     поэтому протон стоит на NE2. Проверка чувствительности к протонированию:
#       HIS102=HIP STRUCTDIR=structures_hip bash scripts/00_prepare_structure.sh
#  4. D39A: удаляем атомы боковой цепи дальше CB и переименовываем ASP -> ALA
source "$(dirname "$0")/config.sh"
case "$HIS102" in HIE|HID|HIP) ;; *) echo "HIS102 должно быть HIE, HID или HIP" >&2; exit 1 ;; esac
SRC="$REPO/structures/1brs.pdb"
[[ -f "$SRC" ]] || wget -q https://files.rcsb.org/download/1BRS.pdb -O "$SRC"
mkdir -p "$STRUCTDIR" && cd "$STRUCTDIR"
echo "His102: $HIS102; результат: $STRUCTDIR"

echo "== 1. Выбор цепей A и D"
awk '
/^SEQRES/ { c = substr($0,12,1); if (c == "A" || c == "D") print; next }
/^ATOM/ {
  ch  = substr($0,22,1); alt = substr($0,17,1)
  el  = substr($0,77,2); gsub(/ /,"",el)
  an  = substr($0,13,4); gsub(/ /,"",an)
  if (ch != "A" && ch != "D") next
  if (alt != " " && alt != "A") next
  if (el == "H" || (el == "" && an ~ /^H/)) next
  print substr($0,1,16) " " substr($0,18)
}
END { print "END" }' "$SRC" > 1brs_AD_raw.pdb

echo "== 2. Проверка разрывов и недостающих атомов (PDBFixer)"
python "$REPO/scripts/fix_structure.py" 1brs_AD_raw.pdb 1brs_AD_fixed.pdb

echo "== 3. Протонирование His и запись WT"
awk -v h102="$HIS102" '
/^(ATOM|HETATM)/ {
  ch = substr($0,22,1); rn = substr($0,23,4) + 0
  line = "ATOM  " substr($0,7)
  if (ch=="A" && rn==18)  line = substr(line,1,17) "HIE" substr(line,21)
  if (ch=="A" && rn==102) line = substr(line,1,17) h102 substr(line,21)
  if (ch=="D" && rn==17)  line = substr(line,1,17) "HIE" substr(line,21)
  if (prev != "" && ch != prev) print "TER"
  prev = ch; print line
}
END { print "TER"; print "END" }' 1brs_AD_fixed.pdb > complex_wt.pdb

echo "== 4. Мутант D39A"
awk '
/^ATOM/ {
  ch = substr($0,22,1); rn = substr($0,23,4) + 0
  an = substr($0,13,4); gsub(/ /,"",an)
  if (ch=="D" && rn==39) {
    if (an!="N" && an!="CA" && an!="C" && an!="O" && an!="CB") next
    $0 = substr($0,1,17) "ALA" substr($0,21)
  }
}
{ print }' complex_wt.pdb > complex_d39a.pdb

# Контроль: расстояние C(i)-N(i+1) внутри цепи должно быть ~1.33 Å
gaps=$(awk '
/^ATOM/ {
  ch = substr($0,22,1); rn = substr($0,23,4)+0; an = substr($0,13,4); gsub(/ /,"",an)
  x = substr($0,31,8); y = substr($0,39,8); z = substr($0,47,8)
  if (an == "N" && ch == pch && rn != prn && pC) {
    d = sqrt((x-cx)^2 + (y-cy)^2 + (z-cz)^2)
    if (d > 2.0) printf "  %s: %d -> %d, %.1f A\n", ch, prn, rn, d
  }
  if (an == "C") { cx = x; cy = y; cz = z; pC = 1; pch = ch; prn = rn }
}' complex_wt.pdb)
if [[ -n "$gaps" ]]; then echo "ОШИБКА: остались разрывы цепи:"; echo "$gaps"; exit 1; fi

echo
for f in complex_wt.pdb complex_d39a.pdb; do
  echo "$f: $(grep -c '^ATOM' $f) атомов; цепь A: остатки $(awk '/^ATOM/ && substr($0,22,1)=="A"{print substr($0,23,4)+0}' $f | sort -n | uniq | sed -n '1p;$p' | paste -sd-), цепь D: $(awk '/^ATOM/ && substr($0,22,1)=="D"{print substr($0,23,4)+0}' $f | sort -n | uniq | sed -n '1p;$p' | paste -sd-)"
done
echo "D39A должен содержать на 3 атома меньше (CG, OD1, OD2):"
grep -hE "^ATOM.{13}(ASP|ALA) D  39" complex_wt.pdb complex_d39a.pdb | cut -c13-26 | paste -sd' '
