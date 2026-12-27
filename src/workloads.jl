# Compile the common computations of Metacells when the package is precompiled, so that their first use in a session is
# fast. The computations are compile cases, which the tests also run, and which the compile test checks.
module Workloads

using DataAxesFormats
using PrecompileTools
using TanayLabUtilities

using ..AnalyzeBlocks
using ..AnalyzeGenes
using ..AnalyzeMetacells
using ..AnalyzeModules
using ..ComputeBlocks
using ..ComputeModules
using ..Pipeline
using ..ProjectCells
using ..SharpenMetacells

import Random.MersenneTwister
import Random.default_rng

include("fixtures.jl")
using .Fixtures

# A case of the workload: its `name`, the fixture groups of each `Daf` data set it uses (by name), the `call` to make
# with them (given the opened data sets by name), and the storages it runs on in the workload.
struct CompileCase
    name::String
    fixtures_per_daf::Vector{Pair{String, Vector{Function}}}
    call::Function
    workload_storages::Vector{String}
end

# The storages of real repositories: flat files, packed (chunked and compressed) files, and a chain of flat files opened
# to be written to, as each step of a metacells pipeline writes through such a chain. A memory data set gives the same
# array types as flat files, so the tests use it as the reference.
const WORKLOAD_STORAGES = ["files", "packed", "write_chain"]

# The workload storages of a computation of a single data set. Its data set is an unspecialized argument, so a write
# chain compiles nothing that the cases of several data sets don't. Those take their data sets as keyword parameters,
# which compile a keyword call for each combination of their types, so they also run on a write chain.
const SINGLE_DAF_STORAGES = ["files", "packed"]

# Each case calls the computation through `Core.invokelatest`, as a user's call is a dynamic call. A small function
# called directly is inlined into its caller. Then its code isn't cached, so a user's first call compiles it.

# A case of a `computation` of a single data set with the `fixtures`, given the `keywords` that suit the small data.
function single_case(fixtures::Vector{Function}, computation::Function; keywords...)::CompileCase  # NOT COMPILED
    return named_case(string(nameof(computation)), fixtures, computation; keywords...)
end

# A case of a `computation` of a single data set, like `single_case`, under the case `name`. This tells apart the cases
# of one computation that differ in their `keywords`.
function named_case(  # NOT COMPILED
    name::AbstractString,
    fixtures::Vector{Function},
    computation::Function;
    keywords...,
)::CompileCase
    return CompileCase(
        name,
        ["daf" => fixtures],
        daf_per_name -> Core.invokelatest(computation, daf_per_name["daf"]; overwrite = true, keywords...),
        SINGLE_DAF_STORAGES,
    )
end

# A case of a `computation` of several data sets, each given as the keyword parameter of its name, with its fixtures.
function multi_case(  # NOT COMPILED
    fixtures_per_daf::Vector{Pair{String, Vector{Function}}},
    computation::Function;
    keywords...,
)::CompileCase
    return CompileCase(
        string(nameof(computation)),
        fixtures_per_daf,
        daf_per_name -> Core.invokelatest(
            computation;
            (Symbol(daf_name) => daf for (daf_name, daf) in daf_per_name)...,
            overwrite = true,
            keywords...,
        ),
        WORKLOAD_STORAGES,
    )
end

# The fixture groups that each stage of the pipeline has written.
const CELLS = Function[add_cells!]
const METACELLS = Function[CELLS; add_metacells!]
const MARKERS = Function[METACELLS; add_markers!]
const BLOCKS = Function[MARKERS; add_metacell_layout!; add_blocks!]
const NEIGHBORHOODS = Function[BLOCKS; add_neighborhoods!]
const MODULES = Function[NEIGHBORHOODS; add_modules!]
const PROJECTED = Function[MODULES; add_projection!]
const TYPED = Function[METACELLS; add_blocks!; add_projection!; add_types!]
const CELLS_PROJECTED = Function[CELLS; add_projection!]

# The cases, by the module of their computation, with the metacells' UMIs stored dense. To cover a new computation (e.g.
# one a user's compile report shows), add its case.
const DENSE_UMIS_CASES = CompileCase[
    # analyze_metacells.jl
    single_case(METACELLS, compute_matrix_of_UMIs_per_gene_per_metacell!),
    single_case(METACELLS, compute_vector_of_n_cells_per_metacell!),
    single_case(METACELLS, compute_vector_of_total_UMIs_per_metacell!),
    single_case(METACELLS, compute_matrix_of_linear_fraction_per_gene_per_metacell!),
    single_case(METACELLS, compute_matrix_of_log_linear_fraction_per_gene_per_metacell!),
    single_case(MARKERS, compute_matrix_of_correlation_between_markers_per_gene_per_gene!),
    single_case(MARKERS, compute_matrix_of_knn_euclidean_skeleton_fold_distance_per_metacell_per_metacell!),
    single_case(MARKERS, compute_vector_of_correlation_between_cells_and_punctuated_metacells_per_gene!),
    single_case(TYPED, compute_vector_of_type_per_metacell_by_cells!),

    # analyze_genes.jl
    single_case(METACELLS, compute_vector_of_is_marker_per_gene!),
    single_case(MARKERS, compute_vector_of_marker_rank_per_gene!),
    single_case(MARKERS, compute_vector_of_is_skeleton_per_gene!),
    single_case(MARKERS, compute_vector_of_is_correlated_with_skeleton_per_gene!),

    # compute_blocks.jl
    single_case(MARKERS, compute_metacells_blocks!),

    # analyze_blocks.jl
    single_case(BLOCKS, compute_matrix_of_UMIs_per_gene_per_block!),
    single_case(BLOCKS, compute_vector_of_total_UMIs_per_block!),
    single_case(BLOCKS, compute_vector_of_n_cells_per_block!),
    single_case(BLOCKS, compute_vector_of_n_metacells_per_block!),
    single_case(BLOCKS, compute_matrix_of_linear_fraction_per_gene_per_block!),
    single_case(BLOCKS, compute_matrix_of_log_linear_fraction_per_gene_per_block!),
    single_case(BLOCKS, compute_matrix_of_rms_euclidean_skeleton_fold_distance_per_metacell_per_block!),
    single_case(BLOCKS, compute_matrix_of_rms_euclidean_skeleton_fold_distance_between_blocks!),
    single_case(BLOCKS, compute_vector_of_block_closest_by_pertinent_markers_per_cell!),
    single_case(PROJECTED, compute_matrix_of_confusion_by_closest_by_pertinent_markers_per_block_per_block!),
    single_case(PROJECTED, compute_matrix_of_confusion_by_closest_by_pertinent_markers_per_metacell_per_block!),
    single_case(BLOCKS, compute_matrix_of_is_in_neighborhood_per_block_per_block!),
    single_case(NEIGHBORHOODS, compute_matrix_of_is_in_environment_per_metacell_per_block!),
    single_case(NEIGHBORHOODS, compute_vector_of_n_neighborhood_blocks_per_block!),
    single_case(NEIGHBORHOODS, compute_vector_of_n_neighborhood_metacells_per_block!),
    single_case(NEIGHBORHOODS, compute_vector_of_n_neighborhood_cells_per_block!),
    single_case(NEIGHBORHOODS, compute_vector_of_total_neighborhood_UMIs_per_block!),
    single_case(NEIGHBORHOODS, compute_vector_of_n_environment_metacells_per_block!),
    single_case(NEIGHBORHOODS, compute_vector_of_n_environment_cells_per_block!),
    single_case(NEIGHBORHOODS, compute_vector_of_total_environment_UMIs_per_block!),
    single_case(NEIGHBORHOODS, compute_matrix_of_is_neighborhood_marker_per_gene_per_block!),
    single_case(NEIGHBORHOODS, compute_matrix_of_is_environment_marker_per_gene_per_block!),
    single_case(NEIGHBORHOODS, compute_matrix_of_is_environment_distinct_per_gene_per_block!),
    single_case(NEIGHBORHOODS, compute_matrix_of_is_correlated_with_skeleton_in_environment_per_gene_per_block!),
    single_case(TYPED, compute_vector_of_type_per_block_by_metacells!),

    # compute_modules.jl
    single_case(NEIGHBORHOODS, compute_blocks_modules!; max_clusters = 2, min_strong_cells = 2, min_strong_UMIs = 1),
    named_case(
        "compute_blocks_modules!.module_status",
        NEIGHBORHOODS,
        compute_blocks_modules!;
        max_clusters = 2,
        min_strong_cells = 2,
        min_strong_UMIs = 1,
        module_status = true,
    ),

    # analyze_modules.jl
    single_case(MODULES, compute_vector_of_n_modules_per_block!),
    single_case(MODULES, compute_matrix_of_n_genes_per_module_per_block!),
    single_case(MODULES, compute_stats_of_linear_fraction_in_environment_cells_per_module_per_block!),
    single_case(MODULES, compute_tensor_of_mean_cells_z_score_per_block_per_module_per_metacell!),
    single_case(MODULES, compute_stats_of_euclidean_modules_cells_distance_per_metacell!),
    single_case(MODULES, compute_matrix_of_cells_dispersion_per_metacell_per_module!),

    # project_cells.jl
    multi_case(["query_daf" => CELLS, "atlas_daf" => MODULES], compute_cells_projection!),
    multi_case(
        ["query_daf" => CELLS_PROJECTED, "atlas_daf" => MARKERS],
        compute_vector_of_correlation_between_cells_and_projected_metacells!,
    ),
    multi_case(
        ["query_daf" => CELLS_PROJECTED, "atlas_daf" => NEIGHBORHOODS],
        compute_matrix_of_correlation_between_neighborhood_cells_and_projected_metacells_per_gene_per_projected_block!;
        min_neighborhood_query_cells = 2,
    ),

    # analyze_blocks.jl, of a base atlas
    multi_case(
        ["other_daf" => PROJECTED, "base_daf" => NEIGHBORHOODS],
        compute_matrix_of_correlation_between_base_neighborhood_cells_and_projected_metacells_per_gene_per_base_block!,
    ),
    multi_case(
        ["other_daf" => PROJECTED, "base_daf" => NEIGHBORHOODS],
        compute_matrix_of_correlation_between_base_neighborhood_cells_and_projected_punctuated_metacells_per_gene_per_base_block!,
    ),

    # sharpen_metacells.jl
    multi_case(
        ["sharp_daf" => CELLS, "prev_daf" => PROJECTED],
        sharpen_metacells!;
        sharpening_round = 1,
        min_cells_in_metacell = 4,
        min_metacell_total_UMIs = 1,
    ),

    # pipeline.jl
    single_case(Function[CELLS; add_metacell_per_cell!], prepare_metacells!),
    multi_case(
        ["sharp_daf" => CELLS, "prev_daf" => PROJECTED, "score_daf" => PROJECTED],
        sharpen_round!;
        sharpening_round = 1,
    ),
    multi_case(["full_daf" => Function[PROJECTED; add_types!], "focus_daf" => METACELLS], absorb_cells!),
    CompileCase(
        "sharpening_rounds",
        ["daf" => PROJECTED],
        daf_per_name -> Core.invokelatest(first_sharpening_round, daf_per_name["daf"]),
        WORKLOAD_STORAGES,
    ),
]

# The same case, with the metacells' UMIs of each data set that has them stored sparse.
function sparse_UMIs_case(compile_case::CompileCase)::CompileCase  # NOT COMPILED
    return CompileCase(
        "$(compile_case.name).sparse_UMIs",
        Pair{String, Vector{Function}}[
            daf_name => (add_metacells! in fixtures ? Function[fixtures; sparsify_metacells_UMIs!] : fixtures) for
            (daf_name, fixtures) in compile_case.fixtures_per_daf
        ],
        compile_case.call,
        compile_case.workload_storages,
    )
end

# Every case: each of `DENSE_UMIS_CASES`, and again with sparse UMIs if it has metacells.
const COMPILE_CASES = CompileCase[
    DENSE_UMIS_CASES;
    CompileCase[
        sparse_UMIs_case(compile_case) for compile_case in DENSE_UMIS_CASES if
        any(add_metacells! in fixtures for (_, fixtures) in compile_case.fixtures_per_daf)
    ]
]

# The first of the `sharpening_rounds` of the `daf` (as the initial, base and score data), in a temporary directory.
Base.@nospecializeinfer function first_sharpening_round(@nospecialize(daf::DafReader))::Any
    return mktempdir() do directory
        # The pipeline's scripts use the default random generator.
        rng = default_rng()  # NOFLOSS
        rounds =
            Core.invokelatest(sharpening_rounds; initial_daf = daf, base_daf = daf, score_daf = daf, directory, rng)
        return iterate(rounds)
    end
end

# Write the fixture of each data set of a case into memory, then into the `storage` (in the `directory`), and return the
# data sets by name. Each matrix keeps the layouts its fixture wrote.
function open_dafs(
    compile_case::CompileCase,
    storage::AbstractString,
    directory::AbstractString,
)::Dict{String, DafWriter}
    daf_per_name = Dict{String, DafWriter}()
    for (daf_name, fixtures) in compile_case.fixtures_per_daf
        memory = Core.invokelatest(MemoryDaf; name = daf_name)
        for fixture in fixtures
            fixture(memory)
        end
        if storage == "memory"
            daf_per_name[daf_name] = memory
        else
            @assert storage in WORKLOAD_STORAGES
            path = joinpath(directory, "$(compile_case.name).$(storage).$(daf_name).daf")
            files = Core.invokelatest(FilesDaf, path, "w"; name = daf_name)
            is_packed = storage == "packed"
            Core.invokelatest(copy_all!; destination = files, source = memory, relayout = false, packed = is_packed)
            if storage == "write_chain"
                daf_per_name[daf_name] = open_write_chain(path, daf_name)
            else
                daf_per_name[daf_name] = Core.invokelatest(FilesDaf, path, "r+"; name = daf_name)
            end
        end
    end
    return daf_per_name
end

# Open the data in the `path` as a pipeline step does: read it through `complete_daf`, and chain a new files repository
# above it, to be written to.
function open_write_chain(path::AbstractString, daf_name::AbstractString)::DafWriter
    base_daf = Core.invokelatest(complete_daf, path; name = daf_name)
    new_daf = Core.invokelatest(FilesDaf, "$(path).new", "w"; name = "$(daf_name).new")
    return Core.invokelatest(complete_chain!; base_daf, new_daf, name = "$(daf_name).chain")
end

# Run the case on the `storage`, in a temporary directory, and return what its call returned.
function run_case(compile_case::CompileCase, storage::AbstractString)::Any
    return mktempdir() do directory
        return Core.invokelatest(call_case, compile_case, open_dafs(compile_case, storage, directory))
    end
end

# Make the `call` of the `compile_case` with the data sets, with the global random generator seeded. So the workload and
# the compile test compute the same data, and reach the same code. The garbage collector is run before the call, and is
# disabled during it. A lazy matrix holds its materialization weakly, and some code takes another path when it is held.
# So whether a collection frees it doesn't change the code the call reaches.
Base.@nospecializeinfer function call_case(
    compile_case::CompileCase,
    @nospecialize(daf_per_name::AbstractDict{String, DafWriter}),
)::Any
    GC.gc()
    GC.enable(false)
    try
        return Core.invokelatest(with_global_rng, () -> compile_case.call(daf_per_name), MersenneTwister(1))
    finally
        GC.enable(true)
    end
end

# Run every case on each of its workload storages. This runs when the package is precompiled.
function run_workload()::Nothing
    for compile_case in COMPILE_CASES
        for storage in compile_case.workload_storages
            run_case(compile_case, storage)
        end
    end
    return nothing
end

# Debug logging makes progress meters, so the loops compile for them, and a user's session (without debug logging)
# compiles them again. So the workload always runs without it, whoever installs the package.
@compile_workload begin
    withenv(run_workload, "JULIA_DEBUG" => nothing)
end

end  # module
