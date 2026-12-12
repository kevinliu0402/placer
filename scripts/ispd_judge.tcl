# Innovus judge for the ISPD 2015 benchmarks (Innovus 21.1, Stylus, physical
# only: the benchmarks have no timing libraries).
#
#   PL_BENCH=<benchmark dir> PL_TOP=<top module> PL_MODE=place|eval PL_OUT=<dir>
#   [PL_DEF=<placed DEF> (eval)] [PL_DENSITY=<max density> (place)]
#   [PL_LAYERS=<bottom> <top> routing layers, default "2 5"] [PL_ROUTE=1]
#   innovus -stylus -no_gui -files ispd_judge.tcl
#
# place: Innovus place_design on the floorplan (fences from the DEF regions and
#        groups, the contest density limit as the maximum density).
# eval:  reads a placed DEF instead.
# Then for both: check_place, early global routing (overflow, hotspots) and,
# with PL_ROUTE=1, full routing (route_design) with the DRC and connectivity
# checks and the routed wirelength.
set_multi_cpu_usage -local_cpu 8
set b    $env(PL_BENCH)
set mode $env(PL_MODE)
set out  $env(PL_OUT)
file mkdir $out
set layers {2 5}
if {[info exists env(PL_LAYERS)]} { set layers $env(PL_LAYERS) }
set bot [lindex $layers 0]
set top [lindex $layers 1]

read_physical -lefs [list $b/tech.lef $b/cells.lef]
read_netlist $b/design.v -top $env(PL_TOP)
init_design
read_def $b/floorplan.def

# The contest DEFs give fence membership as GROUPS patterns (h0b/*) over flat,
# escaped instance names. read_def creates the groups but matches no
# instance (the names are not hierarchical), and place_design then deletes
# the empty groups. Add the members by glob on the full names.
proc pl_fill_groups {def} {
  set f [open $def]
  set txt [read $f]
  close $f
  if {![regexp {\nGROUPS[^\n]*\n(.*?)\nEND GROUPS} $txt -> body]} { return }
  foreach stmt [split $body ";"] {
    set w [regexp -all -inline {\S+} $stmt]
    if {[lindex $w 0] ne "-"} { continue }
    set name [lindex $w 1]
    set insts {}
    foreach t [lrange $w 2 end] {
      if {$t eq "+"} { break }
      set insts [concat $insts [get_db insts $t]]
    }
    if {[llength $insts]} { update_group -name $name -add -objs $insts }
    puts "PL_GROUP $name [llength [get_db group:$name .members]]"
  }
}
pl_fill_groups $b/floorplan.def

set_db route_early_global_bottom_routing_layer $bot
set_db route_early_global_top_routing_layer $top
set_db route_design_bottom_routing_layer $bot
set_db route_design_top_routing_layer $top

set t0 [clock milliseconds]
if {$mode == "place"} {
  set_db place_global_place_io_pins false
  set_db place_global_cong_effort high
  if {[info exists env(PL_DENSITY)]} { set_db place_global_max_density $env(PL_DENSITY) }
  place_design
  puts "PL_RUNTIME_MS [expr {[clock milliseconds] - $t0}]"
  write_def $out/placed.def
} else {
  read_def $env(PL_DEF)
}
check_place $out/check_place.rpt
route_early_global
report_congestion -hotspot > $out/congestion.rpt
report_route -summary > $out/egr_summary.rpt
if {[info exists env(PL_ROUTE)]} {
  set t1 [clock milliseconds]
  route_design
  puts "PL_ROUTE_MS [expr {[clock milliseconds] - $t1}]"
  report_route -summary > $out/route_summary.rpt
  check_drc -limit 100000 -out_file $out/drc.rpt
  check_connectivity -out_file $out/connectivity.rpt
}
exit
