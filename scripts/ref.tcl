# Innovus reference and judge for the placer (Innovus 21.1, Stylus). Run from
# the P&R work directory of a flow that has saved floorplan.db:
#   PL_MODE=export|wl|td|eval PL_OUT=<dir> [PL_DEF=<placed def>] innovus -stylus -files ref.tcl
# Scan designs: PL_SCANDEF=<scan DEF> reads the chains. In wl/td mode Innovus then
# reorders them during placement. In eval mode, PL_ECO=<tcl> applies a scan
# reorder ECO (placer -scan_eco), or PL_REORDER=1 lets Innovus reorder the chains
# at the given placement; either way the netlist is written to <out>/eval.v.
source ../../input/project_setup.tcl
source ../../code/tcl/adam_flow_procs.tcl
set_asap7_units
read_db ../output/dbs/floorplan.db
add_well_taps -cell $vars(cell,welltap) -cell_interval $vars(cell,welltap,gap) \
  -in_row_offset $vars(cell,welltap,offset) -start_row 1 -prefix WELLTAP -checker_board

set mode $env(PL_MODE)
set out  $env(PL_OUT)
file mkdir $out

set_db route_early_global_effort_level low
set_db route_early_global_top_routing_layer $iv::data_top_routing_layer
set_db route_early_global_bottom_routing_layer $iv::data_bottom_routing_layer
reset_db -category place
set_db place_global_cong_effort high
set_db place_global_place_io_pins 0
set_db place_global_ignore_scan true
set_db place_detail_swap_eeq_cells 0

if {$mode == "export"} {
  write_def -netlist $out/floorplan.def
  exit
}
set t0 [clock milliseconds]
if {$mode == "wl" || $mode == "td"} {
  if {[info exists env(PL_SCANDEF)]} {
    read_def $env(PL_SCANDEF)
    set_db place_global_reorder_scan true
  }
  if {$mode == "wl"} {
    eval_legacy {setPlaceMode -timingDriven false}
  } else {
    set_db place_global_timing_effort medium
  }
  place_design -no_pre_place_opt
  puts "PL_RUNTIME_MS [expr {[clock milliseconds] - $t0}]"
  write_def $out/placed.def
} elseif {$mode == "eval"} {
  read_def $env(PL_DEF)
  if {[info exists env(PL_SCANDEF)]} {
    read_def $env(PL_SCANDEF)
    if {[info exists env(PL_ECO)]} {
      source $env(PL_ECO)
    } elseif {[info exists env(PL_REORDER)]} {
      reorder_scan
    }
    report_scan_chain > $out/scan_chains.rpt
    write_netlist $out/eval.v
  }
}
check_place $out/check_place.rpt
route_early_global
report_congestion -hotspot > $out/congestion.rpt
report_route -summary > $out/route_summary.rpt
time_design -pre_cts -report_prefix pl -report_dir $out/timing
write_parasitics -spef_file $out/pl.spef
report_timing -max_paths 5 > $out/worst_paths.rpt
write_sdf -view av_normal_max $out/pl.sdf
exit
