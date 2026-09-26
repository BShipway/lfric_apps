# `example_C144L85_hs` — the L85 Held–Suarez configuration at C144

This is `example_C16L85_hs`'s configuration on the C144 mesh. The README there
covers what the configuration is, how it is generated and why exner is
integrated from the top.

`configuration.nml` differs from C16's only in `&base_mesh file_prefix`,
`&base_mesh prime_mesh_name` and `&multigrid chain_mesh_tags`. The base is
`example_C144`, whose `C144_MG.nml` and `.xml` files are copied here
unchanged. The mesh is not committed. Build it with

    psy-ir-aidev/bin/generate-mesh \
        applications/gungho_model/example_C144L85_hs/C144_MG.nml \
        applications/gungho_model/example_C144L85_hs
