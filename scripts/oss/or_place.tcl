# OpenROAD placement of one ISPD 2015 design (RePlAce global placement + OpenDP), the
# OpenROAD-flow-scripts sequence: routability-driven global placement at the contest
# density limit, PDN-aware legalization, detailed placement optimization.
#   env: B (design dir), D (design), LIM (density limit, 0..1), OUT (dir), THREADS,
#        DPL_OPTS (extra detailed_placement options, e.g. -use_diamond_legalizer)
set b $env(B); set out $env(OUT); set d $env(D)
set dpl_opts [expr {[info exists env(DPL_OPTS)] ? $env(DPL_OPTS) : ""}]
set_thread_count $env(THREADS)
read_lef $b/tech.lef
read_lef $b/cells.lef
read_def $b/floorplan.def
# the contest DEFs have no TRACKS: derive them from the LEF layer pitches
make_tracks
set_routing_layers -signal metal2-metal5
set t0 [clock milliseconds]
global_placement -density $env(LIM) -routability_driven
set t1 [clock milliseconds]
detailed_placement -pdn_aware {*}$dpl_opts
improve_placement
set t2 [clock milliseconds]
# OpenDP's own check (cells over supply vias etc.); the Innovus judge counts violations for every placer
if {[catch {check_placement -verbose} err]} { puts "OR_CHECK failed: $err" } else { puts "OR_CHECK ok" }
write_def $out/$d.def
puts [format "OR_TIME %s gp_s=%.1f dp_s=%.1f total_s=%.1f" $d [expr {($t1-$t0)/1e3}] [expr {($t2-$t1)/1e3}] [expr {($t2-$t0)/1e3}]]
exit
