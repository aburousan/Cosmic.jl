# The tests are in groups, one file each. A group runs alone with, for example,
#
#     COSMIC_TEST_GROUP="cmb gravity" julia --project -e 'using Pkg; Pkg.test()'
#
# Without the variable all of them run. Each group has its own Julia process: everything compiled by a hundred
# test sets does not have to stay in memory, and a crash in one group does not hide the others.
using Test

const GROUPS = split("background nucleosynthesis perturbations cmb gravity early_universe second_order dark_matter distortions matter inference derivatives")

const wanted = split(get(ENV, "COSMIC_TEST_GROUP", join(GROUPS, " ")))
issubset(wanted, GROUPS) || error("COSMIC_TEST_GROUP knows only: ", join(GROUPS, ", "))

if length(wanted) == 1
    include("common.jl")
    @testset "$(only(wanted))" begin
        include(only(wanted) * ".jl")
    end
else
    @testset "$group" for group in wanted
        command = `$(Base.julia_cmd()) --project=$(Base.active_project()) --threads=$(Threads.nthreads()) $(@__FILE__)`
        @test success(pipeline(addenv(command, "COSMIC_TEST_GROUP" => group); stdout, stderr))
    end
end
