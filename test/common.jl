import KernelAbstractions, LogDensityProblems
using AdvancedHMC, MCMCDiagnosticTools
using Cosmic
using Test
using QuadGK: quadgk
using ForwardDiff
using DelimitedFiles: writedlm
using LinearAlgebra: Diagonal, dot, norm, tr

# Reference values are Planck 2018 (TT,TE,EE+lowE+lensing+BAO, Table 2 of
# arXiv:1807.06209) unless stated otherwise. Tolerances reflect what the physics
# in each layer can actually deliver: the background is exact up to quadrature
# error, while recombination is RECFAST-level and good to a few parts in 1e3.
#
# Nothing here touches the network or plots.

# The full suite includes multi-minute physics closures (CMB spectra, lensing,
# thermalization). Set COSMIC_TEST_FULL=false (as CI does) to run only the fast
# structural and unit-physics tests; the full suite remains the default locally.
const FULL_TESTS = get(ENV, "COSMIC_TEST_FULL", "true") == "true"
