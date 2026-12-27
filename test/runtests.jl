using Metacells

using Test

using DataAxesFormats
using NestedTests
using Random
using SparseArrays
using StatsBase
using TanayLabUtilities

Random.seed!(123456)

test_prefixes(ARGS)
abort_on_first_failure(true)

include("analyze_blocks.jl")
include("analyze_cells.jl")
include("analyze_genes.jl")
include("analyze_metacells.jl")
include("analyze_modules.jl")
include("anndata_format.jl")
include("compute_blocks.jl")
include("compute_modules.jl")
include("gmara.jl")
include("pipeline.jl")
include("project_cells.jl")
include("sharpen_metacells.jl")
include("workloads.jl")

run_nested_tests()
