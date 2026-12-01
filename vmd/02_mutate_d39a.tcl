# Шаг 2. Мутация D39A и сравнение с WT.
# Запуск из корня репозитория:  vmd -e vmd/02_mutate_d39a.tcl
#
# Asp -> Ala - самая простая замена: у Ala боковая цепь заканчивается на CB,
# поэтому достаточно удалить CG, OD1, OD2 и переименовать остаток.
# Водороды не нужны: их построит pdb2gmx.

source [file join [file dirname [info script]] view.tcl]

mol new structures/complex_wt.pdb waitfor all
set wt [molinfo top]
mol rename $wt WT

set keep [atomselect $wt {not (chain D and resid 39 and not name N CA C O CB)}]
set r39  [atomselect $wt "chain D and resid 39"]
$r39 set resname ALA
$keep writepdb structures/my_complex_d39a.pdb
$r39 set resname ASP                 ;# возвращаем имя в загруженной WT-модели
set nall [[atomselect $wt all] num]
puts "\nWT: $nall атомов; мутант: [$keep num] атомов (разница [expr {$nall - [$keep num]}]: CG, OD1, OD2)"
puts "Записано structures/my_complex_d39a.pdb"
$keep delete; $r39 delete

mol new structures/my_complex_d39a.pdb waitfor all
set mut [molinfo top]
mol rename $mut D39A

# Сверка с эталонным мутантом из репозитория
if {[file exists structures/complex_d39a.pdb]} {
    mol new structures/complex_d39a.pdb waitfor all
    set ref [molinfo top]
    set a [atomselect $mut all]; set b [atomselect $ref all]
    if {[$a num] == [$b num]} {
        puts "Сверка с structures/complex_d39a.pdb: RMSD = [format %.3f [measure rmsd $a $b]] Å (должно быть 0)"
    } else {
        puts "ВНИМАНИЕ: число атомов отличается от structures/complex_d39a.pdb"
    }
    $a delete; $b delete
    mol delete $ref
}

# Изображения: WT и мутант совпадают везде, кроме остатка 39
foreach m [list $wt $mut] {
    mol delrep 0 $m
    mol representation NewCartoon
    mol color Chain
    mol selection protein
    mol material Transparent
    mol addrep $m
    mol representation Licorice 0.2 12 12
    mol color Name
    mol selection "chain A and resid 27 83 87 102"
    mol material Opaque
    mol addrep $m
}
mol representation Licorice 0.35 12 12
mol color Name
mol selection "chain D and resid 39"
mol addrep $wt
mol representation Licorice 0.45 12 12
mol color ColorID 4
mol selection "chain D and resid 39"
mol addrep $mut
# Поверхность barnase у кармана: видно место, освобождённое карбоксилатом
mol representation QuickSurf 1.0 0.5 1.0 1.0
mol color ColorID 6
mol selection "chain A and within 6 of (chain D and resid 39)"
mol material Transparent
mol addrep $mut

# Расстояния от CB39 (есть в обеих моделях) до заряженных групп barnase
foreach {res atom} {83 CZ 87 CZ 102 CE1 27 NZ} {
    set i [[atomselect $mut "chain D and resid 39 and name CB"] get index]
    set j [[atomselect $mut "chain A and resid $res and name $atom"] get index]
    label add Bonds $mut/$i $mut/$j
}
view_interface $mut "chain A" "chain D" "chain D and resid 39"
puts "Жёлтым - Ala39 мутанта, по атомам - Asp39 WT; палочки - K27, R83, R87, H102 barnase."
puts "Вопрос: какие водородные связи и солевые мостики исчезают вместе с карбоксилатом?"
