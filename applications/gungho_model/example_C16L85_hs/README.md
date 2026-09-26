# `example_C16L85_hs` — lfric_atm's climate dynamical core at L85, forced by Held–Suarez

This directory and its two siblings, `example_C48L85_hs` and
`example_C144L85_hs`, exist for psy-ir-aidev's Phase 8 (plan
`docs/plans/2026-09-25-gc-faster-dycore-evidence.md`, Task G1). That phase
compares the Kokkos device build with Fortran on the dynamical core a climate
run uses: lfric_atm's L85 85 km configuration with its six transported fields.
Held–Suarez forcing stands in for physics, so the runs need no ancillaries and
no JULES.

Select it with `LFRIC_EXAMPLE=example_C16L85_hs`, which `lfric-run` already
reads and `psy-ir-aidev/bin/run-gungho-model` forwards into the container.

## The files are generated, not edited

`configuration.nml` is written by

    psy-ir-aidev/validation/gc-faster/rung-1/scripts/compose-l85-hs.py lfric_apps --report FILE

from four sources:

| Source | What it gives |
|---|---|
| `example/`, `example_C48/`, `example_C144/` | the base: mesh, multigrid chain, I/O, every namelist not listed below |
| `lfric_atm`'s `rose-app.conf` with `opt/rose-app-climate.conf` and `opt/rose-app-l85_85km.conf` | `&extrusion`, `&formulation`, `&timestepping`, `&helmholtz_solver`, `&mixed_solver`, `&solver`, `&transport`, `&departure_points`, `&damping_layer` |
| `gungho_model`'s `opt/rose-app-held-suarez.conf` | `&external_forcing`, `&section_choice`, `&physics`, `&idealised`, `&initial_wind` |
| the script's `CHOICES` table | five keys where the sources disagree or say nothing |

The script drops any key the rose metadata does not declare, and removes any
key a source switches off. It writes each edit and its source to the report. To
change the configuration, change the script and re-run it; do not edit
`configuration.nml` by hand. The report also lists the lfric_atm namelists that
gungho_model does not read (radiation, convection, JULES and the rest). That
list shows what Held–Suarez replaces.

The three directories differ only in `&base_mesh file_prefix`,
`&base_mesh prime_mesh_name` and `&multigrid chain_mesh_tags`. The `.xml` files
and `C<r>_MG.nml` are copies of the base's.

## The five choices

| Key | Value | Why |
|---|---|---|
| `&formulation shallow` | `.true.` | lfric_atm is shallow; the `deep_baroclinic_wave` start supports both geometries |
| `&formulation use_physics` | `.true.` | both sources set it; Held–Suarez runs as slow physics |
| `&timestepping dt` | `900` | the plan's decision O2, at every resolution |
| `&io subroutine_timers` | `.true.` | the plan asks for per-routine timers |
| `&formulation init_exner_bt` | **`.false.`** | see below |

### Why exner is integrated from the top

With the lfric_atm settings as they are, this configuration blows up within
ten steps. At C16 on one rank, `|v|` grows by about 19 m/s a step in the top
five levels and reaches ±161 m/s by step 10.

The cause is the initial state. With moisture on, the analytic start adds
moisture while holding theta fixed, then re-integrates hydrostatic exner
upward from the surface. That integration is additive: the moist troposphere
shifts exner by about 1e-3 at every level above it. At the surface that shift is
negligible. At the 85 km lid, where exner is about 6e-4, it almost triples
exner, and it does so unevenly across the columns. The horizontal pressure
gradient it creates is not balanced by the wind, which was balanced against the
dry state.

`init_exner_bt=.false.` integrates the same equation from the lid downward, so
the offset ends up at the surface, where it is small relative to exner.
`hydrostatic_exner_kernel_mod` is the only reader of the switch, so only the
initial state changes. psy-ir-aidev's
`validation/gc-faster/rung-1/` holds the variant runs that isolated the cause.
Of twelve single-edit variants, only dry, L30 and top-down stayed calm.

## `timestep_end = '10'`

Ten steps is the correctness gate's length. Longer runs set
`LFRIC_TIMESTEP_END` and `LFRIC_DIAGNOSTIC_FREQUENCY`, which make
`run-gungho-model` stage a throwaway copy of this directory.

## The mesh files are generated, not committed

`.gitignore` excludes `*.nc` in all three directories. Build the mesh with

    psy-ir-aidev/bin/generate-mesh \
        applications/gungho_model/example_C16L85_hs/C16_MG.nml \
        applications/gungho_model/example_C16L85_hs

and similarly for C48 and C144. The mesh is the same horizontal mesh as the
base's: the vertical levels come from `&extrusion` at run time, not from the
file. `qrparm.orog.ugrid.nc` is not copied, because `orog_init_option='none'`.
