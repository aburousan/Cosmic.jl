# Makes every table that the package computed itself again. Run it after any change of the physics:
#
#     julia -t auto --project=. data/make_tables.jl           about ten minutes on a server
#     julia -t auto --project=. data/make_tables.jl bias      also the f_NL table, six hours and 300 GB of memory
#
# Each table is used by the ones after it and is read when the package is precompiled, so every step has its own process.
# `compton_kernel.bin` and `dc_gdc.dat` depend on frequency and electron temperature only, not on a cosmology, and are not made here.
steps = ["generate_standard_qke()", "generate_thermal_cache()", "generate_standard_bbn()", "generate_standard_results(bias=$("bias" in ARGS))"]
for step in steps
    println(step)
    run(`$(Base.julia_cmd()) -t $(Threads.nthreads()) --project=$(Base.active_project()) -e "using Cosmic; Cosmic.$step; nothing"`)
end
