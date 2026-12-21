# Ionosphere delay project: learn and clean up tec.py

## Context
Class project (Principles of Navigation), two students. I am Person 1 (data pipeline, TEC).
GPS TEC over Hong Kong during the September 2017 storm, stations HKQT and T430,
2017-09-02 to 09-10 (DOY 245-253). Quiet baseline: Sep 2-4.

`tec.py` is a working, validated pipeline, but I did not write it myself and found it hard
to follow, with too many options. `combine.py` (15-min dataset, quiet baseline, ΔTEC) I
wrote myself.

## Goal of this phase
Understand `tec.py` function by function and clean it up myself, so the final version is
simpler and I can explain every line in the report and presentation.

## Rules for working with me
- I am learning. For each part: explain the concept briefly, then let me make the change
  myself. Review my edit instead of writing it for me. Give hints before answers.
- Work through one function (or one block) at a time, in pipeline order.
- Before moving on, ask me to explain in my own words what the function does and why.
- After every change: rerun and compare with `results_ref/` (see below). Only continue when
  the results are identical, or when a difference is intended and explained.
- When a concept is unclear, help me make a quick plot of ONE satellite on ONE day
  (T430, DOY 249) in `scratch.py`. That file is throwaway and not part of the project.
- Keep explanations short. Avoid long walls of text.
- Do NOT modify `combine.py`, `results_ref/` or the data.

## Safety net (set up first)
1. Copy the current `results/` folder to `results_ref/` before any change.
2. A small `compare.py` that reruns nothing itself, but compares `results/tec_*.csv` with
   `results_ref/tec_*.csv` (same rows, max absolute difference of `vtec` and `stec`).
   I write this myself as a warm-up.
3. Workflow per change: edit `tec.py` → `python tec.py data/ --ionex data/ionex` →
   `python compare.py`.

## Order of work
1. **Constants and geometry helpers:** `ecef_to_geodetic`, `elev_azim`, `pierce_point`
   (coordinates, elevation, mapping function, 450 km shell)
2. **Orbits:** `gps_seconds_of_week`, `sat_positions` (broadcast ephemeris, transmit time,
   Earth rotation) and the orbit sanity check
3. **Core of `process`:** geometry-free combinations (code P2-C1, phase L1-L2, 9.52 TECU/m)
4. **Arcs and cycle slips:** `find_arcs` (gaps, Melbourne-Wübbena, phase jumps)
5. **Leveling:** phase shifted onto code per arc (weighted by sin² elevation)
6. **IONEX:** `read_ionex` (satellite DCBs, maps), `gim_vtec` (interpolation)
7. **Receiver DCB:** `estimate_receiver_dcb` (minimum-std), `apply_receiver_dcb`,
   fixed per station + firmware (`receiver_version`)
8. **ROT / ROTI, output, `main`**

## Cleanup list
- Remove `read_code_dcb`, `combine_dcb` and the `--dcb` option (P1-C1 not used)
- Remove `--rx-dcb daily`; keep only the fixed receiver DCB method
- Shell height and cutoff as constants at the top instead of command-line options
- Split `process` into smaller functions (it does too much at once)
- Consistent comments and docstrings, one short line per function explaining its purpose
- Keep the output CSV format unchanged so `combine.py` keeps working
- Expected intended difference: none in VTEC, as long as only the unused options are removed

## Check values (from the current tec.py)
- Orbit check: pseudorange residual spread 10-12 m, no satellites below horizon
- Receiver DCB: HKQT 61.0, T430 -15.4 (firmware 4.02), -6.15 (firmware 4.11, from Sep 8) TECU
- VTEC about 3 TECU below CODE GIM on average

## Data
- Observations + nav: `data/2026-Dec-14_100140/r2_30s_24h_<station>_2017_09_DD/`
  (RINEX 2.11, 30 s; obs types C1, L1, P2, L2)
- CODE IONEX maps with satellite DCBs: `data/ionex/codgDDD0.17i`
