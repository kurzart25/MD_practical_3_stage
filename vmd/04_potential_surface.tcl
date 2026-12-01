# Электростатический потенциал barnase и barstar (после scripts/09_electrostatics.sh).
# Запуск из корня репозитория:
#   vmd -e vmd/04_potential_surface.tcl                                   # все расчёты
#   vmd -e vmd/04_potential_surface.tcl -args electrostatics/I0.15_eps78.54 electrostatics/I0.01_eps78.54
#
# Для каждого белка два вида:
#   * поверхность, окрашенная потенциалом от -5 (красный) до +5 (синий) kT/e;
#   * изоповерхности +1 kT/e (синяя) и -1 kT/e (красная): показывают, как далеко
#     в раствор простирается потенциал. Включаются двойным щелчком по строке
#     в Graphics > Representations.
# Белки показаны «раскрытой книгой»: barnase слева, barstar справа, оба
# поверхностью связывания к зрителю. Молекулы включаются и выключаются
# галочкой D в окне VMD Main.

source [file join [file dirname [info script]] view.tcl]

set dirs $argv
if {[llength $dirs] == 0} { set dirs [lsort [glob -nocomplain -type d electrostatics/I*]] }
if {[llength $dirs] == 0} { puts "Нет расчётов: сначала bash scripts/09_electrostatics.sh"; return }

proc load_potential {dir name} {
    mol new $dir/$name.pqr type pqr waitfor all
    mol addfile $dir/${name}_masked.dx type dx waitfor all
    set m [molinfo top]
    mol rename $m "$name [file tail $dir]"
    mol delrep 0 $m
    # 0: поверхность, окрашенная потенциалом
    mol representation QuickSurf 1.0 0.5 1.0 1.0
    mol color Volume 0
    mol selection all
    mol material AOChalky
    mol addrep $m
    mol scaleminmax $m 0 -5.0 5.0
    # 1, 2: изоповерхности +1 и -1 kT/e (по умолчанию скрыты)
    foreach {iso color} {1.0 0 -1.0 1} {
        mol representation Isosurface $iso 0 0 0 1 1
        mol color ColorID $color
        mol material Transparent
        mol addrep $m
        mol showrep $m [expr {[molinfo $m get numreps] - 1}] 0
    }
    # 3: остов белка внутри изоповерхностей
    mol representation NewCartoon
    mol color ColorID 6
    mol material Opaque
    mol addrep $m
    return $m
}

color scale method RWB          ;# отрицательный потенциал красный, положительный синий
# сразу видны только barnase и barstar WT при 0.15 M (или первого расчёта в списке)
set shown [lindex $dirs 0]
foreach d $dirs { if {[file tail $d] eq "I0.15_eps78.54"} { set shown $d } }
foreach d $dirs {
    foreach name {barnase barstar_wt barstar_d39a} {
        if {![file exists $d/${name}_masked.dx]} { continue }
        set m [load_potential $d $name]
        set mol($d,$name) $m
        if {$d ne $shown || $name eq "barstar_d39a"} { mol off $m }
    }
}
open_book $mol($shown,barnase) $mol($shown,barstar_wt)
set tags {}
foreach d $dirs { lappend tags [file tail $d] }
puts "\nЗагружены расчёты: [join $tags {, }]"
puts "Сравнение соли: включите изоповерхности (reps 1 и 2) у barnase при 0.15 и 0.01 M по очереди."
puts "Сравнение мутанта: замените barstar_wt на barstar_d39a и посмотрите на область остатка 39."
