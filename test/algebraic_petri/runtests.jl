# Tests of the AlgebraicPetri extension, in an environment of their own, as
# AlgebraicPetri can't be installed beside the main test dependencies.
#
#   julia --project=test/algebraic_petri test/algebraic_petri/runtests.jl

using TestItemRunner
TestItemRunner.run_tests(@__DIR__)
