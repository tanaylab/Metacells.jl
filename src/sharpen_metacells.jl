"""
Compute "better" metacells based on the local linear model approximating the manifold.
"""
module SharpenMetacells

export compute_matrix_of_n_cells_per_prev_block_per_block!
export compute_matrix_of_n_cells_per_prev_block_type_per_block_type!
export compute_matrix_of_n_cells_per_prev_metacell_type_per_metacell_type!
export compute_vector_of_global_flow_order_per_type!
export sharpen_metacells!

using Base.Threads
using Clustering
using DataAxesFormats
using Random
using SparseArrays
using StatsBase
using TanayLabUtilities

using ..AnalyzeBlocks
using ..AnalyzeModules
using ..Contracts
using ..Defaults

import ..AnalyzeCells.batch_cells_of_blocks!
import ..AnalyzeCells.indices_of_positive_entries
import ..AnalyzeCells.indices_where
import ..AnalyzeCells.column_entries_pool_chunks
import ..AnalyzeCells.ColumnEntriesPool
import ..AnalyzeCells.items_per_batch_by_bytes
import ..AnalyzeCells.max_sweep_bytes
import ..AnalyzeCells.regularized_log_fraction
import ..AnalyzeCells.sweep_column_entries_into_pool!
import ..AnalyzeCells.SWEEP_BYTES_OVERRIDE
import ..AnalyzeMetacells.add_cell_UMIs_to_metacell!
import ..AnalyzeModules.compute_punctuated_distance_z_score_per_point!
import ..AnalyzeModules.compute_std_fraction_regularization_per_block
import ..AnalyzeModules.maximal_cells_dispersion_of_modules!
import ..AnalyzeModules.regularized_module_z_score

import ProgressMeter.next!
import ProgressMeter.ProgressUnknown
import Random.default_rng
import SparseArrays.AbstractSparseMatrixCSC

# Needed because of JET:
import Metacells.Contracts.block_axis
import Metacells.Contracts.cell_axis
import Metacells.Contracts.gene_axis
import Metacells.Contracts.matrix_of_UMIs_per_gene_per_cell
import Metacells.Contracts.matrix_of_is_found_per_module_per_block
import Metacells.Contracts.matrix_of_is_in_neighborhood_per_block_per_block
import Metacells.Contracts.matrix_of_is_neighborhood_marker_per_gene_per_block
import Metacells.Contracts.matrix_of_mean_linear_fraction_in_environment_cells_per_module_per_block
import Metacells.Contracts.matrix_of_module_per_gene_per_block
import Metacells.Contracts.matrix_of_UMIs_per_gene_per_metacell
import Metacells.Contracts.matrix_of_n_cells_per_prev_block_per_block
import Metacells.Contracts.matrix_of_n_cells_per_prev_block_type_per_block_type
import Metacells.Contracts.matrix_of_n_cells_per_prev_metacell_type_per_metacell_type
import Metacells.Contracts.matrix_of_std_linear_fraction_in_environment_cells_per_module_per_block
import Metacells.Contracts.metacell_axis
import Metacells.Contracts.module_axis
import Metacells.Contracts.prev_block_axis
import Metacells.Contracts.require_sparse_matrix
import Metacells.Contracts.type_axis
import Metacells.Contracts.vector_of_prev_block_per_metacell
import Metacells.Contracts.vector_of_block_closest_by_pertinent_markers_per_cell
import Metacells.Contracts.vector_of_block_per_metacell
import Metacells.Contracts.vector_of_block_per_metacell
import Metacells.Contracts.vector_of_global_flow_order_per_type
import Metacells.Contracts.vector_of_is_base_outlier_per_cell
import Metacells.Contracts.vector_of_is_excluded_per_cell
import Metacells.Contracts.vector_of_is_lateral_per_gene
import Metacells.Contracts.vector_of_metacell_per_cell
import Metacells.Contracts.vector_of_metacell_per_cell
import Metacells.Contracts.vector_of_n_cells_per_block
import Metacells.Contracts.vector_of_n_metacells_per_block
import Metacells.Contracts.vector_of_n_modules_per_block
import Metacells.Contracts.vector_of_n_neighborhood_cells_per_block
import Metacells.Contracts.vector_of_outlier_actual_UMIs_per_cell
import Metacells.Contracts.vector_of_outlier_by_prev_block_per_cell
import Metacells.Contracts.vector_of_outlier_by_prev_module_per_cell
import Metacells.Contracts.vector_of_outlier_expected_UMIs_per_cell
import Metacells.Contracts.vector_of_outlier_in_metacell_per_cell
import Metacells.Contracts.vector_of_outlier_in_prev_block_per_cell
import Metacells.Contracts.vector_of_total_neighborhood_UMIs_per_block
import Metacells.Contracts.vector_of_total_UMIs_per_cell
import Metacells.Contracts.vector_of_type_per_block
import Metacells.Contracts.vector_of_type_per_metacell

struct KmeansSizesBuffers{T <: AbstractFloat}
    max_best_assignments::Vector{Int}
    max_best_counts::Vector{Int}
    max_best_weight_per_cluster::Vector{Float64}
    max_best_centers::Matrix{T}
    max_current_assignments::Vector{Int}
    max_current_counts::Vector{Int}
    max_current_weight_per_cluster::Vector{Float64}
    max_current_centers::Matrix{T}
    max_candidate_assignments::Vector{Int}
    max_candidate_counts::Vector{Int}
    max_candidate_weight_per_cluster::Vector{Float64}
    max_candidate_centers::Matrix{T}
    max_split_point_indices::Vector{Int}
    max_split_points::Matrix{T}
    is_rejected_for_split_per_max_cluster::BitVector
    max_best_cells_dispersion::Vector{Float32}
    max_current_cells_dispersion::Vector{Float32}
    max_candidate_cells_dispersion::Vector{Float32}
end

struct DispersionScratches
    cluster_cell_indices::Vector{Int}
    cluster_point_positions::Vector{Int}
    cells_dispersion_per_module::Vector{Float32}
    mean_normalized_per_module::Vector{Float32}
    total_UMIs_per_cluster_cell::Vector{Float32}
    normalized_factor_per_cluster_cell::Vector{Float32}
end

function DispersionScratches(; n_points::Integer, n_modules::Integer)
    return DispersionScratches(
        Vector{Int}(undef, n_points),
        Vector{Int}(undef, n_points),
        Vector{Float32}(undef, n_modules),
        Vector{Float32}(undef, n_modules),
        Vector{Float32}(undef, n_points),
        Vector{Float32}(undef, n_points),
    )
end

function KmeansSizesBuffers{T}(; n_dims::Integer, max_k::Integer, n_points::Integer) where {T <: AbstractFloat}
    return KmeansSizesBuffers{T}(
        Vector{Int}(undef, n_points),         # max_best_assignments
        Vector{Int}(undef, max_k),            # max_best_counts
        Vector{Float64}(undef, max_k),        # max_best_weight_per_cluster
        Matrix{T}(undef, n_dims, max_k),      # max_best_centers
        Vector{Int}(undef, n_points),         # max_current_assignments
        Vector{Int}(undef, max_k),            # max_current_counts
        Vector{Float64}(undef, max_k),        # max_current_weight_per_cluster
        Matrix{T}(undef, n_dims, max_k),      # max_current_centers
        Vector{Int}(undef, n_points),         # max_candidate_assignments
        Vector{Int}(undef, max_k),            # max_candidate_counts
        Vector{Float64}(undef, max_k),        # max_candidate_weight_per_cluster
        Matrix{T}(undef, n_dims, max_k),      # max_candidate_centers
        Vector{Int}(undef, n_points),         # max_split_point_indices
        Matrix{T}(undef, n_dims, n_points),   # max_split_points
        BitVector(undef, max_k),              # is_rejected_for_split_per_max_cluster
        Vector{Float32}(undef, max_k),        # max_best_cells_dispersion
        Vector{Float32}(undef, max_k),        # max_current_cells_dispersion
        Vector{Float32}(undef, max_k),        # max_candidate_cells_dispersion
    )
end

@kwdef mutable struct KmeansSolution{T <: AbstractFloat}
    is_filled::Bool
    n_dims::Int
    n_points::Int
    k::Int
    n_too_tight::Int
    n_too_small::Int
    n_too_wide::Int
    n_too_large::Int
    centers::Matrix{T}
    assignments::Vector{Int}
    counts::Vector{Int}
    weight_per_cluster::Vector{Float64}
    cells_dispersion_per_cluster::Vector{Float32}
end

@kwdef struct LocalClusters
    n_clusters::Int
    block_cell_indices::Vector{UInt32}
    cluster_index_per_block_cell::Vector{Int}
end

@kwdef struct DispersionContext{U <: AbstractVector{<:Integer}, M <: AbstractMatrix{UInt32}}
    total_UMIs_per_cell::U
    block_cell_indices::Vector{UInt32}
    module_UMIs_per_found_module_per_block_cell::M
    is_found_per_module::BitVector
    normalized_UMIs_quantile::Float32
    min_module_UMIs::Int
    min_cells_dispersion::Float32
    max_cells_dispersion::Float32
    min_cluster_size::Int
end

# The order of the rows of a block's cells in its fixed and variable values: first the cells whose prev block is known,
# ordered by their prev block, then the others, in the block's order. The cells of each prev block form a run, and the
# runs end before the row `first_run_cell_per_run[end]`. The block's group in an affected prev block's grouped
# correlations holds the runs of the prev blocks in its neighborhood. So the sums of a run read a range of rows.
struct BlockRuns
    block_cell_position_per_row::Vector{Int}
    first_run_cell_per_run::Vector{Int}
    run_indices_per_prev_block::Dict{Int, Vector{Int}}
end

# Per-worker scratch for the sums of a block's runs per pertinent marker, and for the sums of one of its groups per
# series. The series of a group are some of the block's pertinent markers.
struct GroupSumsScratch
    n_active_per_run::Vector{Int}
    sum_fixed_per_pertinent_marker_per_run::Matrix{Float64}
    sum_squared_fixed_per_pertinent_marker_per_run::Matrix{Float64}
    sum_variable_per_pertinent_marker_per_run::Matrix{Float64}
    sum_squared_variable_per_pertinent_marker_per_run::Matrix{Float64}
    sum_product_per_pertinent_marker_per_run::Matrix{Float64}
    sum_fixed_per_series::Vector{Float64}
    sum_squared_fixed_per_series::Vector{Float64}
    sum_variable_per_series::Vector{Float64}
    sum_squared_variable_per_series::Vector{Float64}
    sum_product_per_series::Vector{Float64}
end

function GroupSumsScratch(n_pertinent_markers::Integer, n_runs::Integer)::GroupSumsScratch
    return GroupSumsScratch(
        Vector{Int}(undef, n_runs),
        ntuple(_ -> Matrix{Float64}(undef, n_pertinent_markers, n_runs), 5)...,
        ntuple(_ -> Vector{Float64}(undef, n_pertinent_markers), 5)...,
    )
end

# The fixed values of a walkable block's cells by its pertinent markers, in the passes of the walk: a view of its place
# in the buffer of the fixed values of a batch of walkable blocks.
const FixedValuesView =
    Base.ReshapedArray{Float32, 2, SubArray{Float32, 1, Vector{Float32}, Tuple{UnitRange{Int}}, true}, Tuple{}}

# A view of `n_values` fixed values from the `first_value` of the `buffer`, as a matrix of `n_rows` rows.
function fixed_values_view(
    buffer::Vector{Float32},
    first_value::Integer,
    n_rows::Integer,
    n_columns::Integer,
)::FixedValuesView
    return reshape(view(buffer, first_value:(first_value + n_rows * n_columns - 1)), n_rows, n_columns)
end

@kwdef mutable struct DeltaCorrelationContext{U <: AbstractVector{<:Integer}}
    # Global baseline (shared across walkable blocks).
    grouped_per_prev_block::Vector{GroupedSeriesCorrelations}
    baseline_mean_correlation_per_prev_block::Vector{Float64}
    group_index_per_block_per_prev_block::Matrix{Int}
    total_UMIs_per_cell::U
    gene_fraction_regularization::Float32
    # Per-walkable-block (assigned per work item before the `compute_delta_correlation` call).
    walkable_block_index::Int
    block_cell_indices::Vector{UInt32}
    affected_prev_block_indices::Vector{Int}
    gene_index_per_pertinent_marker::Vector{Int}
    pertinent_marker_position_per_series_per_prev_block::Dict{Int, Vector{Int}}
    block_runs::BlockRuns
    fixed_per_row_per_pertinent_marker::FixedValuesView
    # Per-thread scratch (sized to the walkable blocks' maxima).
    total_UMIs_per_max_cluster::Vector{UInt64}
    UMIs_per_pertinent_marker_per_max_cluster::Matrix{UInt32}
    variable_per_row_per_pertinent_marker::Matrix{Float32}
    is_active_per_row::Vector{Bool}
    punctuated_total_per_row::Vector{Float32}
    group_sums_scratch::GroupSumsScratch
end

struct SolutionCandidate
    k::Int
    counts::Vector{Int}
    weight_per_cluster::Vector{Float64}
    assignments::Vector{Int}
end

struct SolutionCandidates
    n_points::Int
    candidates::Vector{SolutionCandidate}
end

"""
    function sharpen_metacells!(;
        sharp_daf::DafWriter,
        prev_daf::DafReader,
        prefix::AbstractString = $(DEFAULT.prefix),
        min_cells_in_metacell::Integer = $(DEFAULT.min_cells_in_metacell),
        max_cells_in_metacell::Integer = $(DEFAULT.max_cells_in_metacell),
        target_cell_total_UMIs_quantile::AbstractFloat = $(DEFAULT.target_cell_total_UMIs_quantile),
        min_metacell_total_UMIs::Integer = $(DEFAULT.min_metacell_total_UMIs),
        min_migration_likelihood::AbstractFloat = $(DEFAULT.min_migration_likelihood),
        max_cells_dispersion_in_metacell::AbstractFloat = $(DEFAULT.max_cells_dispersion_in_metacell),
        min_cells_dispersion_in_metacell::AbstractFloat = $(DEFAULT.min_cells_dispersion_in_metacell),
        normalized_UMIs_quantile::AbstractFloat = $(DEFAULT.normalized_UMIs_quantile),
        min_module_UMIs::Integer = $(DEFAULT.min_module_UMIs),
        kmeans_rounds::Integer = $(DEFAULT.kmeans_rounds),
        sharpening_round::Integer,
        improvement_half_life::Maybe{Integer} = $(DEFAULT.improvement_half_life),
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        std_UMIs_regularization::AbstractFloat = $(DEFAULT.std_UMIs_regularization),
        min_outlier_fold::AbstractFloat = $(DEFAULT.min_outlier_fold),
        min_foreign_outlier_fold::AbstractFloat = $(DEFAULT.min_foreign_outlier_fold),
        outlier_UMIs_regularization::AbstractFloat = $(DEFAULT.outlier_UMIs_regularization),
        outlier_min_significant_UMIs::Integer = $(DEFAULT.outlier_min_significant_UMIs),
        max_modules_z_score::AbstractFloat = $(DEFAULT.max_modules_z_score),
        rng::AbstractRNG = default_rng(),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Given a `prev_daf` metacells repository with a blocks structure and local gene modules that describe the cell state
manifold, compute a `sharp_daf` metacells repository, which hopefully more faithfully captures this manifold.

 1. We cluster using K-means all the cells in each neighborhood using the z-score of the expression of the modules of
    that neighborhood. The z-score compares the module's linear fraction in the cell to the mean and the standard
    deviation of the module's linear fraction in the cells of the block's environment. It is regularized - we move the
    difference from the mean away from zero by `std_fraction_regularization`, and increase the standard deviation by
    it - so that modules with a tiny standard deviation will not turn single-UMI noise into a large z-score. This
    regularization is specified in UMIs (`std_UMIs_regularization`) and is converted to a linear fraction by dividing
    it by the mean total UMIs of a cell in the block's neighborhood. The number of clusters is the number of previous
    round's metacells in that neighborhood.
 2. We assign to each cluster the previous round's block which is most frequent in the cluster cells.
    Cells of the block whose neighborhood this is, which belong to a cluster that is assigned to a different
    block, and which also belong to a cluster of that block in the neighborhood of that block, are migrated to that
    block, but only if the enrichment of the cells of that block in the cluster is at least `min_migration_likelihood`
    times what would be expected assuming random clustering based on the relative sizes of the two blocks.
 3. Having finalized the block to which each cell belongs to, we cluster all the cells in each block using K-means using
    the modules of the neighborhood of that block. We start with the expected number of metacells in that block (based
    on the mean number of cells per metacell in the previous round's block) and adjust the number of clusters to try and
    enforce the sizes of the clusters - not more than twice that mean, no more than `max_cells_in_metacell`, and no less
    than `min_cells_in_metacell`. A cluster is also considered too-large if it is larger than `max_cells_in_metacell`,
    if its maximal `cells_dispersion` (across the block's modules) is above `max_cells_dispersion_in_metacell`, and
    too-small if its maximal `cells_dispersion` is below `min_cells_dispersion_in_metacell`. In edge cases we dissolve
    too-small clusters, relocating each of their cells to the nearest surviving cluster, by the distance to the
    cluster's center in the same module z-score space K-means clustered them in. A block's last cluster is never
    dissolved, so every clustered cell always ends up in some cluster. We increase the number of target metacells for
    every input metacell whose maximal `cells_dispersion` is above `max_cells_dispersion_in_metacell`. This still leaves
    us with multiple possible numbers of clusters for the block; we break the tie using a prediction of the mean
    correlation, across the pertinent (non-lateral) marker genes of each (previous round's) neighborhood, between each
    cell's log gene fraction and the punctuated (leave-one-out) log fraction of the same gene in the metacell we are
    considering placing the cell in. This is the measure reported by
    [`matrix_of_correlation_between_neighborhood_cells_and_punctuated_metacells_per_gene_per_block`](@ref Metacells.Contracts.matrix_of_correlation_between_neighborhood_cells_and_punctuated_metacells_per_gene_per_block),
    evaluated against the previous round's neighborhoods. To stabilize the choice as sharpening proceeds, a candidate
    whose number of clusters differs from the expected number must improve this prediction by an extra `cooldown_margin`
    for each cluster of difference. The `sharpening_round` is 1-based: the first sharpening round
    (`sharpening_round == 1`) applies no cooldown (the plain correlation tie-break), and for each later round the
    margin's distance from its maximum halves every `improvement_half_life` rounds. Passing
    `improvement_half_life == nothing` disables the cooldown entirely.
 4. We detect the outlier cells and eject them from their metacell. For each cell in each metacell, and for every found
    module instance in the previous round's repository (across all blocks, not just the modules of the cell's own
    region), we compare the actual UMIs of the module's genes in the cell to the expected UMIs. The expectation is
    punctuated - the module's linear fraction in the cell's metacell excluding the cell itself, times the cell's total
    UMIs - so a strong outlier cannot inflate its own baseline. The comparison is a fold factor
    `log2((actual + outlier_UMIs_regularization) / (expected + outlier_UMIs_regularization))`, using a strong UMIs
    regularization so low-count modules do not trigger. The fold is absolute, so a cell with too few UMIs of a module is
    an outlier as well as a cell with too many. A fold counts only if the actual plus the expected UMIs are at least
    `outlier_min_significant_UMIs`. A counted fold flags the cell if it exceeds `min_outlier_fold` for a module instance
    of the block of the cell's metacell, or `min_foreign_outlier_fold` for a module instance of any other block. A
    flagged cell is an outlier: it loses its metacell, and we record the certificate (the metacell it was ejected from,
    the previous round's block and module that flagged it, and the expected and actual UMIs) of the flagging module
    instance that most deviates. A cell is also an outlier if its modules z score exceeds `max_modules_z_score`. This is
    the distance of the cell from its metacell's center, in the module z-score space of its block, compared with the
    mean and standard deviation of the distances of the metacell's other cells. It is punctuated too: the center is that
    of the metacell's other cells. A cell flagged only by its modules z score has no module certificate (the previous
    round's block and module that flagged it are empty, and its expected and actual UMIs are zero). Ejecting the
    outliers can drop a metacell below `min_cells_in_metacell`; we dissolve such a metacell, relocate all its cells to
    the nearest surviving metacell of its block (by the same module z-score distance used above), and detect the
    outliers again - so a cell forced into a metacell it does not fit is caught. This repeats until no metacell is
    dissolved. When all the metacells of a block would be dissolved, the largest gets one chance to absorb the others'
    cells; a block's single metacell below `min_cells_in_metacell` is dissolved, leaving the block's cells with no
    metacell. So every final metacell has at least `min_cells_in_metacell` cells, and every outlier's certificate names
    a metacell that survives.
 5. The final clusters are the sharp metacells. We name them using the `prefix`. The prefixes
    [`sharpening_rounds`](@ref Metacells.Pipeline.sharpening_rounds) gives each round are one way to choose it.

Whenever we call K-means we repeat the call `kmeans_rounds` times and pick the best result.

Choosing between the candidate clusterings of the blocks reads the UMIs of the cells' pertinent markers many times. One
sweep over the UMIs of the cells keeps these in memory.

# Sharpened Metacells

$(CONTRACT1)

# Original Metacells

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(;
    name = "sharp_daf",
    axes = [cell_axis(RequiredInput), gene_axis(RequiredInput), metacell_axis(CreatedOutput)],
    data = [
        vector_of_metacell_per_cell(CreatedOutput),
        matrix_of_UMIs_per_gene_per_metacell(CreatedOutput),
        vector_of_prev_block_per_metacell(CreatedOutput),
        vector_of_outlier_in_prev_block_per_cell(CreatedOutput),
        vector_of_outlier_in_metacell_per_cell(CreatedOutput),
        vector_of_outlier_by_prev_block_per_cell(CreatedOutput),
        vector_of_outlier_by_prev_module_per_cell(CreatedOutput),
        vector_of_outlier_expected_UMIs_per_cell(CreatedOutput),
        vector_of_outlier_actual_UMIs_per_cell(CreatedOutput),
    ],
) Contract(;
    name = "prev_daf",
    axes = [
        cell_axis(RequiredInput),
        metacell_axis(RequiredInput),
        block_axis(RequiredInput),
        gene_axis(RequiredInput),
        module_axis(RequiredInput),
    ],
    data = [
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        vector_of_total_UMIs_per_cell(RequiredInput),
        vector_of_is_base_outlier_per_cell(RequiredInput),
        vector_of_is_excluded_per_cell(RequiredInput),
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_closest_by_pertinent_markers_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        vector_of_n_cells_per_block(RequiredInput),
        vector_of_n_metacells_per_block(RequiredInput),
        matrix_of_cells_dispersion_per_metacell_per_module(RequiredInput),
        matrix_of_module_per_gene_per_block(RequiredInput),
        vector_of_n_modules_per_block(RequiredInput),
        matrix_of_is_found_per_module_per_block(RequiredInput),
        vector_of_n_neighborhood_cells_per_block(RequiredInput),
        vector_of_total_neighborhood_UMIs_per_block(RequiredInput),
        matrix_of_is_in_neighborhood_per_block_per_block(RequiredInput),
        vector_of_is_lateral_per_gene(RequiredInput),
        matrix_of_is_neighborhood_marker_per_gene_per_block(RequiredInput),
        matrix_of_mean_linear_fraction_in_environment_cells_per_module_per_block(RequiredInput),
        matrix_of_std_linear_fraction_in_environment_cells_per_module_per_block(RequiredInput),
    ],
) function sharpen_metacells!(;
    sharp_daf::DafWriter,
    prev_daf::DafReader,
    prefix::AbstractString = "M",
    min_cells_in_metacell::Integer = 12,
    max_cells_in_metacell::Integer = 800,
    target_cell_total_UMIs_quantile::AbstractFloat = 0.25,
    min_metacell_total_UMIs::Integer = 40000,
    min_migration_likelihood::AbstractFloat = 1.5,
    max_cells_dispersion_in_metacell::AbstractFloat = 3.0,
    min_cells_dispersion_in_metacell::AbstractFloat = 1.0,
    normalized_UMIs_quantile::AbstractFloat = function_default(
        compute_matrix_of_cells_dispersion_per_metacell_per_module!,
        :normalized_UMIs_quantile,
    ),
    min_module_UMIs::Integer = function_default(
        compute_matrix_of_cells_dispersion_per_metacell_per_module!,
        :min_module_UMIs,
    ),
    kmeans_rounds::Integer = function_default(kmeans_in_rounds, :rounds),
    sharpening_round::Integer,
    improvement_half_life::Maybe{Integer} = 2,
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_CELLS,
    std_UMIs_regularization::AbstractFloat = function_default(
        compute_tensor_of_mean_cells_z_score_per_block_per_module_per_metacell!,
        :std_UMIs_regularization,
    ),
    min_outlier_fold::AbstractFloat = 2.0,
    min_foreign_outlier_fold::AbstractFloat = 3.0,
    outlier_UMIs_regularization::AbstractFloat = 2.0,
    outlier_min_significant_UMIs::Integer = MIN_SIGNIFICANT_GENE_UMIS,
    max_modules_z_score::AbstractFloat = 4.0,
    rng::AbstractRNG = default_rng(),
    overwrite::Bool = false,
)::Nothing
    @assert min_cells_in_metacell >= 4
    @assert max_cells_in_metacell >= 2 * min_cells_in_metacell
    @assert gene_fraction_regularization > 0
    @assert std_UMIs_regularization > 0
    @assert outlier_UMIs_regularization > 0
    @assert 0 < target_cell_total_UMIs_quantile < 1
    @assert min_metacell_total_UMIs > 0
    @assert min_migration_likelihood > 0
    @assert 0 <= min_cells_dispersion_in_metacell <= max_cells_dispersion_in_metacell
    @assert 0 <= normalized_UMIs_quantile <= 1
    @assert min_module_UMIs >= 0
    @assert kmeans_rounds > 0
    @assert sharpening_round >= 1
    @assert improvement_half_life === nothing || improvement_half_life > 0
    @assert std_UMIs_regularization > 0
    @assert min_outlier_fold > 0
    @assert min_foreign_outlier_fold > 0
    @assert outlier_UMIs_regularization > 0
    @assert outlier_min_significant_UMIs >= 0
    @assert max_modules_z_score > 0

    n_cells = axis_length(prev_daf, "cell")
    n_blocks = axis_length(prev_daf, "block")
    n_prev_metacells = axis_length(prev_daf, "metacell")
    n_modules = axis_length(prev_daf, "module")
    stored_name_per_cell = axis_vector(prev_daf, "cell")
    stored_name_per_block = axis_vector(prev_daf, "block")
    stored_name_per_module = axis_vector(prev_daf, "module")

    stored_UMIs_per_gene_per_cell = get_matrix(prev_daf, "gene", "cell", "UMIs")
    stored_total_UMIs_per_cell = get_vector(prev_daf, "cell", "total_UMIs")

    stored_mean_linear_fraction_in_environment_cells_per_module_per_block =
        get_matrix(prev_daf, "module", "block", "mean_linear_fraction_in_environment_cells")
    stored_std_linear_fraction_in_environment_cells_per_module_per_block =
        get_matrix(prev_daf, "module", "block", "std_linear_fraction_in_environment_cells")

    std_fraction_regularization_per_block =
        compute_std_fraction_regularization_per_block(prev_daf; std_UMIs_regularization)

    stored_is_in_neighborhood_per_other_block_per_prev_block =
        get_matrix(prev_daf, "block", "block", "is_in_neighborhood")
    stored_is_found_per_module_per_block = get_matrix(prev_daf, "module", "block", "is_found")
    stored_module_index_per_gene_per_block = get_query(prev_daf, "@ gene @ block :: module ?? 0 : index")

    stored_metacell_block_index_per_cell = get_query(prev_daf, "@ cell : metacell ?? 0 : block : index")
    stored_is_base_outlier_per_cell = get_vector(prev_daf, "cell", "is_base_outlier")
    stored_is_excluded_per_cell = get_vector(prev_daf, "cell", "is_excluded")
    stored_closest_block_index_per_cell = prev_daf["@ cell : block.closest_by_pertinent_markers ?? 0 : index"]

    stored_n_metacells_per_block = get_vector(prev_daf, "block", "n_metacells")
    stored_block_index_per_metacell = get_query(prev_daf, "@ metacell : block : index")
    stored_max_cells_dispersion_per_metacell = prev_daf["@ module @ metacell :: cells_dispersion >- Max"]
    stored_n_modules_per_block = get_vector(prev_daf, "block", "n_modules")

    stored_is_lateral_per_gene = get_vector(prev_daf, "gene", "is_lateral")
    stored_is_neighborhood_marker_per_gene_per_prev_block =
        get_matrix(prev_daf, "gene", "block", "is_neighborhood_marker")

    @barrier sharp_daf::DafWriter begin
        require_sparse_matrix(prev_daf, "gene", "cell", "UMIs", stored_UMIs_per_gene_per_cell.array)
        name_per_block = stored_name_per_block
        # The steps below read the cell UMIs one column at a time, in storage order, so all of them are never held.
        UMIs_per_gene_per_cell = canonical_array(stored_UMIs_per_gene_per_cell.array)
        total_UMIs_per_cell = plain_array(densify(stored_total_UMIs_per_cell))
        mean_linear_fraction_in_environment_cells_per_module_per_block =
            plain_array(stored_mean_linear_fraction_in_environment_cells_per_module_per_block)
        std_linear_fraction_in_environment_cells_per_module_per_block =
            plain_array(stored_std_linear_fraction_in_environment_cells_per_module_per_block)
        is_in_neighborhood_per_other_block_per_prev_block =
            plain_array(stored_is_in_neighborhood_per_other_block_per_prev_block)
        is_found_per_module_per_block = plain_array(stored_is_found_per_module_per_block)
        module_index_per_gene_per_block = stored_module_index_per_gene_per_block.array

        metacell_block_index_per_cell = stored_metacell_block_index_per_cell.array
        is_base_outlier_per_cell = plain_array(stored_is_base_outlier_per_cell)
        is_excluded_per_cell = plain_array(stored_is_excluded_per_cell)
        closest_block_index_per_cell = stored_closest_block_index_per_cell.array
        # Base outliers and excluded cells are never clustered. Every other cell gets a block: grouped cells use their
        # metacell's block; round outliers (lost their metacell in a previous sharpening round) use the closest block by
        # pertinent markers as a synthetic previous block.
        pre_migration_block_index_per_cell = ifelse.(
            is_base_outlier_per_cell .| is_excluded_per_cell,
            zero(eltype(metacell_block_index_per_cell)),
            ifelse.(metacell_block_index_per_cell .> 0, metacell_block_index_per_cell, closest_block_index_per_cell),
        )
        pre_migration_cell_indices_per_block =
            collect_group_members(pre_migration_block_index_per_cell; n_groups = n_blocks)
        n_cells_per_block = length.(pre_migration_cell_indices_per_block)

        # Floor on metacell size (in cells) needed for each block to clear `min_metacell_total_UMIs`, assuming each cell
        # contributes at the `target_cell_total_UMIs_quantile` of the block's per-cell UMI distribution.
        target_min_cells_per_block = Vector{Int}(undef, n_blocks)
        parallel_loop_wo_rng(
            1:n_blocks;
            name = "target_min_cells_per_block",
            weights = n_cells_per_block,
            progress = DebugProgress(sum(n_cells_per_block); group = :mcs_loops, desc = "target_min_cells_per_block"),
        ) do block_index
            @views block_total_UMIs_per_cell = total_UMIs_per_cell[pre_migration_cell_indices_per_block[block_index]]
            if isempty(block_total_UMIs_per_cell)
                target_min_cells_per_block[block_index] = min_cells_in_metacell  # UNTESTED
            else
                target_total_UMIs_per_cell = quantile(block_total_UMIs_per_cell, target_cell_total_UMIs_quantile)
                n_cells_for_min_UMIs = Int(ceil(min_metacell_total_UMIs / target_total_UMIs_per_cell))
                target_min_cells_per_block[block_index] =
                    min(max(n_cells_for_min_UMIs, min_cells_in_metacell), div(max_cells_in_metacell, 2))
            end
            return nothing
        end

        n_metacells_per_block = plain_array(stored_n_metacells_per_block)
        block_index_per_metacell = stored_block_index_per_metacell.array
        max_cells_dispersion_per_metacell = stored_max_cells_dispersion_per_metacell.array
        @assert_vector(max_cells_dispersion_per_metacell, n_prev_metacells)

        n_target_metacells_per_block = copy_array(n_metacells_per_block)
        n_added_metacells = 0
        for metacell_index in 1:n_prev_metacells
            if max_cells_dispersion_per_metacell[metacell_index] > max_cells_dispersion_in_metacell
                block_index = block_index_per_metacell[metacell_index]  # UNTESTED
                if (n_target_metacells_per_block[block_index] + 1) * target_min_cells_per_block[block_index] * 2 <  # UNTESTED
                   n_cells_per_block[block_index]
                    n_added_metacells += 1  # UNTESTED
                    n_target_metacells_per_block[block_index_per_metacell[metacell_index]] += 1  # UNTESTED
                end
            end
        end
        @debug "Adding metacells: $(n_added_metacells) to prev: $(n_prev_metacells) due to cells dispersion" _group =
            :mcs_results

        mean_metacell_cells_per_block = Float32.(n_cells_per_block ./ max.(n_target_metacells_per_block, 1))

        n_modules_per_block = plain_array(stored_n_modules_per_block)
        max_n_block_modules = maximum(n_modules_per_block)
        n_neighborhood_cells_per_block =
            vec(transpose(is_in_neighborhood_per_other_block_per_prev_block) * n_cells_per_block)
        max_n_neighborhood_cells = maximum(n_neighborhood_cells_per_block)

        n_genes = size(module_index_per_gene_per_block, 1)
        pre_max_n_kmeans_points = max(max_n_neighborhood_cells, maximum(n_cells_per_block))
        pre_max_n_kmeans_clusters =
            2 * maximum(
                max(
                    Int(
                        round(
                            max(n_neighborhood_cells_per_block[block_index], n_cells_per_block[block_index]) /
                            mean_metacell_cells_per_block[block_index],
                        ),
                    ),
                    1,
                ) for block_index in 1:n_blocks
            )
        # Channel pool of `KMeansBuffers` for `kmeans_in_rounds`'s nested parallel rounds, shared across
        # `compute_preferred_block_index_per_cell_per_block` and `compute_local_clusters` (which run sequentially
        # below). Each round holds a buffer in a single non-yielding scope, so it is sized to the workers of all the
        # rounds of all the blocks. Each round runs serially, so the buffers prune the assignments.
        n_kmeans_buffers = max_worker_id(n_blocks * kmeans_rounds)
        kmeans_buffer_pool = Channel{KMeansBuffers{Float32}}(n_kmeans_buffers)
        for _ in 1:n_kmeans_buffers
            put!(
                kmeans_buffer_pool,
                KMeansBuffers{Float32}(;
                    n_dims = max_n_block_modules,
                    max_k = pre_max_n_kmeans_clusters,
                    n_points = pre_max_n_kmeans_points,
                    pruning = true,
                ),
            )
        end

        scoring = FoundModulesScoring(;
            is_found_per_module_per_block,
            module_index_per_gene_per_block,
            mean_linear_fraction_in_environment_cells_per_module_per_block,
            std_linear_fraction_in_environment_cells_per_module_per_block,
            std_fraction_regularization_per_block,
        )

        preferred_block_index_per_cell_per_block = compute_preferred_block_index_per_cell_per_block(;
            kmeans_rounds,
            name_per_block,
            n_cells_per_block,
            n_neighborhood_cells_per_block,
            block_index_per_cell = pre_migration_block_index_per_cell,
            block_cell_indices_per_block = pre_migration_cell_indices_per_block,
            UMIs_per_gene_per_cell,
            total_UMIs_per_cell,
            mean_metacell_cells_per_block,
            is_in_neighborhood_per_other_block_per_prev_block,
            scoring,
            min_migration_likelihood,
            kmeans_buffer_pool,
            rng,
        )

        block_index_per_cell = compute_preferred_block_index_of_cells(;
            block_index_per_cell = pre_migration_block_index_per_cell,
            preferred_block_index_per_cell_per_block,
        )

        # Post-migration blocks can have more cells than pre-migration; grow the pre-migration `kmeans_buffer_pool` if
        # needed (`kmeans_sizes_max_buffers_per_worker` is allocated once below, after the maxes are final).
        post_migration_cell_indices_per_block = collect_group_members(block_index_per_cell; n_groups = n_blocks)
        post_migration_n_cells_per_block = length.(post_migration_cell_indices_per_block)
        post_max_n_kmeans_points = maximum(post_migration_n_cells_per_block)
        post_max_n_kmeans_clusters =
            2 * maximum(
                max(
                    Int(
                        round(
                            post_migration_n_cells_per_block[block_index] / mean_metacell_cells_per_block[block_index],
                        ),
                    ),
                    1,
                ) for block_index in 1:n_blocks
            )
        max_n_kmeans_points = max(pre_max_n_kmeans_points, post_max_n_kmeans_points)
        max_n_kmeans_clusters = max(pre_max_n_kmeans_clusters, post_max_n_kmeans_clusters)
        if max_n_kmeans_points > pre_max_n_kmeans_points || max_n_kmeans_clusters > pre_max_n_kmeans_clusters
            # The pool holds references to the old (smaller) buffers. Rebuild to match the new maxes. Only fires when at
            # least one of the maxes actually grew (gated by the surrounding `if`).
            close(kmeans_buffer_pool)  # UNTESTED
            kmeans_buffer_pool = Channel{KMeansBuffers{Float32}}(n_kmeans_buffers)  # UNTESTED
            for _ in 1:n_kmeans_buffers  # UNTESTED
                put!(  # UNTESTED
                    kmeans_buffer_pool,
                    KMeansBuffers{Float32}(;
                        n_dims = max_n_block_modules,
                        max_k = max_n_kmeans_clusters,
                        n_points = max_n_kmeans_points,
                        pruning = true,
                    ),
                )
            end
        end

        # Sized to the final maxes; consumed only by the loop over the blocks of `compute_local_clusters` below.
        kmeans_sizes_max_buffers_per_worker = KmeansSizesBuffers{Float32}[
            KmeansSizesBuffers{Float32}(;
                n_dims = max_n_block_modules,
                max_k = max_n_kmeans_clusters,
                n_points = max_n_kmeans_points,
            ) for _ in 1:max_worker_id(n_blocks)
        ]

        # The tie-break evaluates against the previous round (prev_daf), so its blocks are the prev blocks.
        prev_block_index_per_cell = metacell_block_index_per_cell
        is_in_prev_neighborhood_per_other_prev_block_per_prev_block = is_in_neighborhood_per_other_block_per_prev_block
        is_lateral_per_gene = plain_array(stored_is_lateral_per_gene)
        is_neighborhood_marker_per_gene_per_prev_block =
            plain_array(stored_is_neighborhood_marker_per_gene_per_prev_block)
        n_prev_blocks = n_blocks

        # Per prev block, the genes whose correlation series the tie-break evaluates, as raw (global) gene indices: the
        # pertinent (non-lateral) markers of the prev block's neighborhood. This is the gene set
        # `compute_matrix_of_correlation_between_neighborhood_cells_and_punctuated_metacells_per_gene_per_block!`
        # averages over, so the tie-break optimizes the measure the analysis reports. Consumed by
        # `compute_block_indirection`, which builds each block's gene subspace for `fill_grouped_correlations!` and
        # `precompute_walkable_indirection`.
        pertinent_neighborhood_marker_gene_indices_per_prev_block = Vector{Vector{Int}}(undef, n_prev_blocks)
        is_pertinent_neighborhood_marker_per_gene = BitVector(undef, n_genes)
        for prev_block_index in 1:n_prev_blocks
            @views is_neighborhood_marker_per_gene = is_neighborhood_marker_per_gene_per_prev_block[:, prev_block_index]
            @. is_pertinent_neighborhood_marker_per_gene = is_neighborhood_marker_per_gene & !is_lateral_per_gene
            pertinent_neighborhood_marker_gene_indices_per_prev_block[prev_block_index] =
                findall(is_pertinent_neighborhood_marker_per_gene)
        end

        # The cells keep their blocks from here on, so their z-scores are computed once, for the clustering and for the
        # outliers.
        block_position_per_cell,
        z_score_per_found_module_per_block_cell_per_block,
        module_UMIs_per_found_module_per_block_cell_per_block =
            compute_z_score_and_module_UMIs_per_found_module_per_block_cell_per_block(;
                scoring,
                block_index_per_cell,
                block_cell_indices_per_block = post_migration_cell_indices_per_block,
                UMIs_per_gene_per_cell,
                total_UMIs_per_cell,
            )

        local_clusters_per_block = compute_local_clusters(;
            n_modules,
            n_modules_per_block,
            z_score_per_found_module_per_block_cell_per_block,
            module_UMIs_per_found_module_per_block_cell_per_block,
            UMIs_per_gene_per_cell,
            total_UMIs_per_cell,
            min_cells_in_metacell,
            max_cells_in_metacell,
            min_metacell_total_UMIs,
            min_cells_dispersion_in_metacell,
            max_cells_dispersion_in_metacell,
            normalized_UMIs_quantile,
            min_module_UMIs,
            kmeans_rounds,
            sharpening_round,
            improvement_half_life,
            is_found_per_module_per_block,
            block_cell_indices_per_block = post_migration_cell_indices_per_block,
            mean_metacell_cells_per_block,
            prev_block_index_per_cell,
            is_in_prev_neighborhood_per_other_prev_block_per_prev_block,
            pertinent_neighborhood_marker_gene_indices_per_prev_block,
            gene_fraction_regularization,
            max_n_kmeans_clusters,
            kmeans_sizes_max_buffers_per_worker,
            kmeans_buffer_pool,
            rng,
        )

        cells_of_sharp_metacells, block_index_per_sharp_metacell =
            combine_local_clusters(; local_clusters_per_block, n_prev_metacells)

        outlier_certificates, UMIs_per_gene_per_sharp_metacell = eject_outliers!(;
            cells_of_sharp_metacells,
            block_index_per_sharp_metacell,
            min_cells_in_metacell,
            min_outlier_fold,
            min_foreign_outlier_fold,
            outlier_UMIs_regularization,
            outlier_min_significant_UMIs,
            max_modules_z_score,
            block_cell_indices_per_block = post_migration_cell_indices_per_block,
            block_position_per_cell,
            z_score_per_found_module_per_block_cell_per_block,
            is_found_per_module_per_block,
            scoring,
            UMIs_per_gene_per_cell,
            total_UMIs_per_cell,
            name_per_block,
            name_per_module = stored_name_per_module,
            n_cells,
            n_genes,
            n_blocks,
        )

        name_per_sharp_metacell = group_names(stored_name_per_cell, cells_of_sharp_metacells; prefix)
        sharp_metacell_name_per_cell = fill("", n_cells)
        for (sharp_metacell_name, cells_of_sharp_metacell) in zip(name_per_sharp_metacell, cells_of_sharp_metacells)
            sharp_metacell_name_per_cell[cells_of_sharp_metacell] .= sharp_metacell_name
        end

        # Each outlier cell names the block it was clustered in, and the metacell it was ejected from (the metacell
        # whose punctuated expectation flagged it, which always survives). Both are the empty string for a cell that
        # kept its metacell, and for base outliers and excluded cells (which are never clustered).
        outlier_in_block_name_per_cell = fill("", n_cells)
        outlier_in_metacell_name_per_cell = fill("", n_cells)
        for cell_index in 1:n_cells
            if outlier_certificates.is_outlier_per_cell[cell_index]
                outlier_in_block_name_per_cell[cell_index] = name_per_block[block_index_per_cell[cell_index]]  # UNTESTED
                outlier_in_metacell_name_per_cell[cell_index] =  # UNTESTED
                    name_per_sharp_metacell[outlier_certificates.in_metacell_index_per_cell[cell_index]]
            end
        end

        add_axis!(sharp_daf, "metacell", name_per_sharp_metacell; overwrite)
        @assert is_same_axis(; first_daf = sharp_daf, second_daf = prev_daf, first_axis = "gene")
        set_matrix!(sharp_daf, "gene", "metacell", "UMIs", bestify(UMIs_per_gene_per_sharp_metacell); overwrite)
        set_vector!(sharp_daf, "cell", "metacell", sharp_metacell_name_per_cell; overwrite)
        set_vector!(sharp_daf, "metacell", "prev_block", name_per_block[block_index_per_sharp_metacell]; overwrite)
        set_vector!(sharp_daf, "cell", "prev_block.outlier_in", outlier_in_block_name_per_cell; overwrite)
        set_vector!(sharp_daf, "cell", "metacell.outlier_in", outlier_in_metacell_name_per_cell; overwrite)
        set_vector!(
            sharp_daf,
            "cell",
            "prev_block.outlier_by",
            outlier_certificates.by_prev_block_name_per_cell;
            overwrite,
        )
        set_vector!(
            sharp_daf,
            "cell",
            "prev_module.outlier_by",
            outlier_certificates.by_prev_module_name_per_cell;
            overwrite,
        )
        set_vector!(sharp_daf, "cell", "outlier_expected_UMIs", outlier_certificates.expected_UMIs_per_cell; overwrite)
        set_vector!(sharp_daf, "cell", "outlier_actual_UMIs", outlier_certificates.actual_UMIs_per_cell; overwrite)
    end

    return nothing
end

# What the z-scores of a cell in the found modules of a block take. These are the found modules of each block (in
# ascending order), the position of each module among its block's found modules (0 if it isn't found), the module of
# each gene in each block, and the environment's statistics of each module in each block.
struct FoundModulesScoring{
    G <: AbstractMatrix{<:Integer},
    M <: AbstractMatrix{<:AbstractFloat},
    S <: AbstractMatrix{<:AbstractFloat},
    R <: AbstractVector{<:AbstractFloat},
}
    found_module_indices_per_block::Vector{Vector{UInt32}}
    found_position_per_module_per_block::Matrix{UInt32}
    module_index_per_gene_per_block::G
    mean_linear_fraction_in_environment_cells_per_module_per_block::M
    std_linear_fraction_in_environment_cells_per_module_per_block::S
    std_fraction_regularization_per_block::R
end

function FoundModulesScoring(;
    is_found_per_module_per_block::AbstractMatrix{Bool},
    module_index_per_gene_per_block::AbstractMatrix{<:Integer},
    mean_linear_fraction_in_environment_cells_per_module_per_block::AbstractMatrix{<:AbstractFloat},
    std_linear_fraction_in_environment_cells_per_module_per_block::AbstractMatrix{<:AbstractFloat},
    std_fraction_regularization_per_block::AbstractVector{<:AbstractFloat},
)::FoundModulesScoring
    n_modules, n_blocks = size(is_found_per_module_per_block)
    @assert n_modules <= typemax(UInt32)
    found_module_indices_per_block = Vector{UInt32}[
        Vector{UInt32}(findall(view(is_found_per_module_per_block, :, block_index))) for block_index in 1:n_blocks
    ]
    found_position_per_module_per_block = zeros(UInt32, size(is_found_per_module_per_block))
    for (block_index, found_module_indices) in enumerate(found_module_indices_per_block)
        found_position_per_module_per_block[found_module_indices, block_index] .= 1:length(found_module_indices)
    end
    return FoundModulesScoring(
        found_module_indices_per_block,
        found_position_per_module_per_block,
        module_index_per_gene_per_block,
        mean_linear_fraction_in_environment_cells_per_module_per_block,
        std_linear_fraction_in_environment_cells_per_module_per_block,
        std_fraction_regularization_per_block,
    )
end

# Set the z-scores of a cell in the found modules of the `block_index`, from its stored genes, their UMIs, and its total
# UMIs. The cell's UMIs of each found module are summed in the start of the `module_UMIs_per_max_found_module`. This is
# the formula of `compute_z_score_per_found_module_per_region_cell!`, for a single cell.
@inline function compute_cell_z_score_per_found_module!(
    z_score_per_found_module::AbstractVector{<:AbstractFloat},
    module_UMIs_per_max_found_module::AbstractVector{UInt32},
    scoring::FoundModulesScoring;
    block_index::Integer,
    gene_index_per_stored::AbstractVector{<:Integer},
    UMIs_per_stored::AbstractVector{<:Integer},
    total_UMIs::Integer,
)::Nothing
    found_module_indices = scoring.found_module_indices_per_block[block_index]
    n_found_modules = length(found_module_indices)
    @assert length(z_score_per_found_module) == n_found_modules
    @views module_UMIs_per_found_module = module_UMIs_per_max_found_module[1:n_found_modules]
    fill!(module_UMIs_per_found_module, 0)

    module_index_per_gene_per_block = scoring.module_index_per_gene_per_block
    found_position_per_module_per_block = scoring.found_position_per_module_per_block
    @inbounds for stored_index in eachindex(gene_index_per_stored)
        module_index = module_index_per_gene_per_block[gene_index_per_stored[stored_index], block_index]
        if module_index > 0
            found_position = found_position_per_module_per_block[module_index, block_index]
            if found_position > 0
                module_UMIs_per_found_module[found_position] += UMIs_per_stored[stored_index]
            end
        end
    end

    std_fraction_regularization = scoring.std_fraction_regularization_per_block[block_index]
    @inbounds for (found_position, module_index) in enumerate(found_module_indices)
        std_linear_fraction =
            scoring.std_linear_fraction_in_environment_cells_per_module_per_block[module_index, block_index]
        @assert std_linear_fraction > 0
        z_score_per_found_module[found_position] = regularized_module_z_score(
            module_UMIs_per_found_module[found_position],
            total_UMIs,
            scoring.mean_linear_fraction_in_environment_cells_per_module_per_block[module_index, block_index],
            std_linear_fraction,
            std_fraction_regularization,
        )
    end

    return nothing
end

function compute_preferred_block_index_per_cell_per_block(;
    kmeans_rounds::Integer,
    name_per_block::AbstractVector{<:AbstractString},
    n_cells_per_block::AbstractVector{<:Integer},
    n_neighborhood_cells_per_block::AbstractVector{<:Integer},
    block_index_per_cell::AbstractVector{<:Integer},
    block_cell_indices_per_block::AbstractVector{<:AbstractVector{UInt32}},
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
    total_UMIs_per_cell::AbstractVector{<:Integer},
    mean_metacell_cells_per_block::AbstractVector{<:AbstractFloat},
    is_in_neighborhood_per_other_block_per_prev_block::Union{AbstractMatrix{Bool}, BitMatrix},
    min_migration_likelihood::AbstractFloat,
    scoring::FoundModulesScoring,
    kmeans_buffer_pool::Channel{KMeansBuffers{Float32}},
    rng::AbstractRNG,
)::Vector{Maybe{SparseVector{Int, UInt32}}}
    n_cells = length(block_index_per_cell)
    n_blocks = length(name_per_block)
    max_n_neighborhood_cells = maximum(n_neighborhood_cells_per_block)

    preferred_block_index_per_cell_per_block = Vector{Maybe{SparseVector{Int, UInt32}}}(undef, n_blocks)
    preferred_block_index_per_cell_per_block .= nothing

    n_workers = max_worker_id(n_blocks)
    max_n_neighborhood_clusters = maximum(1:n_blocks) do block_index
        n_clusters =
            Int(round(n_neighborhood_cells_per_block[block_index] / mean_metacell_cells_per_block[block_index]))
        return max(n_clusters, 1)
    end
    preferred_block_index_per_cluster_per_worker =
        Vector{Int}[Vector{Int}(undef, max_n_neighborhood_clusters) for _ in 1:n_workers]
    n_cluster_cells_per_block_scratch_per_worker = Vector{Int}[zeros(Int, n_blocks) for _ in 1:n_workers]
    preferred_block_index_per_max_neighborhood_cell_per_worker =
        Vector{Int}[Vector{Int}(undef, max_n_neighborhood_cells) for _ in 1:n_workers]

    # The blocks are done in batches, whose neighborhood cells, their z-scores, and their places in the z-scores fit the
    # memory of a sweep. Each block gets the generator it would get in one loop over all of them.
    loop_seed = new_loop_seed(nothing, rng)
    bytes_per_block = Int[
        (4 * length(scoring.found_module_indices_per_block[block_index]) + 12) *
        n_neighborhood_cells_per_block[block_index] for block_index in 1:n_blocks
    ]
    for batch_block_indices in items_per_batch_by_bytes(bytes_per_block)
        indices_of_neighborhood_cells_per_batch_block, z_score_per_found_module_per_neighborhood_cell_per_batch_block =
            compute_z_score_per_found_module_per_neighborhood_cell_per_batch_block(;
                batch_block_indices,
                block_index_per_cell,
                block_cell_indices_per_block,
                is_in_neighborhood_per_other_block_per_prev_block,
                UMIs_per_gene_per_cell,
                total_UMIs_per_cell,
                scoring,
            )

        parallel_loop_with_rng(
            batch_block_indices;
            seed = loop_seed,
            rng,
            weights = view(n_neighborhood_cells_per_block, batch_block_indices),
            nesting = true,
            name = "compute_preferred_block_index_per_cell_per_block",
            progress = DebugProgress(
                sum(view(n_neighborhood_cells_per_block, batch_block_indices));
                group = :mcs_loops,
                desc = "preferred_block_index_per_cell_per_block",
            ),
        ) do block_index, rng
            batch_position = block_index - first(batch_block_indices) + 1
            indices_of_neighborhood_cells = indices_of_neighborhood_cells_per_batch_block[batch_position]
            n_neighborhood_cells = n_neighborhood_cells_per_block[block_index]
            @assert n_neighborhood_cells == length(indices_of_neighborhood_cells)
            @assert n_neighborhood_cells > 0

            worker_id = current_worker_id(batch_position, length(batch_block_indices))
            n_neighborhood_clusters =
                max(Int(round(n_neighborhood_cells / mean_metacell_cells_per_block[block_index])), 1)
            kmeans_result = flame_timed("kmeans_in_rounds") do
                return kmeans_in_rounds(
                    z_score_per_found_module_per_neighborhood_cell_per_batch_block[batch_position],
                    n_neighborhood_clusters;
                    buffer_pool = kmeans_buffer_pool,
                    rounds = kmeans_rounds,
                    rng,
                )
            end
            cluster_index_per_neighborhood_cell = assignments(kmeans_result)
            n_cells_per_cluster = counts(kmeans_result)

            preferred_block_index_per_max_neighborhood_cell =
                preferred_block_index_per_max_neighborhood_cell_per_worker[worker_id]
            preferred_block_index_per_neighborhood_cell = pick_preferred_block_index_per_neighborhood_cell(;
                block_index,
                min_migration_likelihood,
                n_cells_per_block,
                block_index_per_cell,
                indices_of_neighborhood_cells,
                cluster_index_per_neighborhood_cell,
                n_cells_per_cluster,
                preferred_block_index_per_cluster = preferred_block_index_per_cluster_per_worker[worker_id],
                n_cluster_cells_per_block = n_cluster_cells_per_block_scratch_per_worker[worker_id],
                preferred_block_index_per_max_neighborhood_cell,
            )

            preferred_block_index_per_cell_per_block[block_index] = SparseVector(
                n_cells,
                indices_of_neighborhood_cells,
                Vector(preferred_block_index_per_neighborhood_cell),
            )
            return nothing
        end
    end

    return preferred_block_index_per_cell_per_block
end

# The neighborhood cells of each of the `batch_block_indices` (in ascending order), and their z-scores of the block's
# found modules. A block's neighborhood cells are the cells of the blocks in its neighborhood. The z-scores are computed
# in one sweep over the cells in storage order. Each cell's places in the z-scores are its (batch block, column) pairs,
# in the order of the batch blocks.
function compute_z_score_per_found_module_per_neighborhood_cell_per_batch_block(;
    batch_block_indices::AbstractUnitRange{<:Integer},
    block_index_per_cell::AbstractVector{<:Integer},
    block_cell_indices_per_block::AbstractVector{<:AbstractVector{UInt32}},
    is_in_neighborhood_per_other_block_per_prev_block::Union{AbstractMatrix{Bool}, BitMatrix},
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
    total_UMIs_per_cell::AbstractVector{<:Integer},
    scoring::FoundModulesScoring,
)::Tuple{Vector{Vector{UInt32}}, Vector{Matrix{Float32}}}
    @assert UMIs_per_gene_per_cell isa AbstractSparseMatrixCSC
    n_cells = length(block_index_per_cell)
    n_blocks = length(block_cell_indices_per_block)
    n_batch_blocks = length(batch_block_indices)
    @assert n_batch_blocks <= typemax(UInt32)

    # The positions of the batch blocks whose neighborhood holds each block, in ascending order.
    batch_positions_per_block = Vector{UInt32}[UInt32[] for _ in 1:n_blocks]
    for (batch_position, block_index) in enumerate(batch_block_indices)
        for other_block_index in findall(view(is_in_neighborhood_per_other_block_per_prev_block, :, block_index))
            push!(batch_positions_per_block[other_block_index], batch_position)
        end
    end

    indices_of_neighborhood_cells_per_batch_block = Vector{Vector{UInt32}}(undef, n_batch_blocks)
    parallel_loop_wo_rng(1:n_batch_blocks; name = "neighborhood_cells_per_batch_block") do batch_position
        block_index = batch_block_indices[batch_position]
        indices_of_neighborhood_cells = members_of_groups(
            block_cell_indices_per_block,
            view(is_in_neighborhood_per_other_block_per_prev_block, :, block_index),
        )
        indices_of_neighborhood_cells_per_batch_block[batch_position] = indices_of_neighborhood_cells
        return nothing
    end
    z_score_per_found_module_per_neighborhood_cell_per_batch_block = Matrix{Float32}[
        Matrix{Float32}(
            undef,
            length(scoring.found_module_indices_per_block[block_index]),
            length(indices_of_neighborhood_cells_per_batch_block[batch_position]),
        ) for (batch_position, block_index) in enumerate(batch_block_indices)
    ]

    # The (batch block, column) pairs of each cell are from its first pair to just before the first pair of the next.
    first_pair_per_cell = Vector{Int}(undef, n_cells + 1)
    first_pair_per_cell[1] = 1
    for cell_index in 1:n_cells
        block_index = block_index_per_cell[cell_index]
        n_cell_pairs = block_index == 0 ? 0 : length(batch_positions_per_block[block_index])
        first_pair_per_cell[cell_index + 1] = first_pair_per_cell[cell_index] + n_cell_pairs
    end
    n_pairs = first_pair_per_cell[n_cells + 1] - 1
    batch_position_per_pair = Vector{UInt32}(undef, n_pairs)
    column_per_pair = Vector{UInt32}(undef, n_pairs)

    # A cell's pair of a batch block is at the position of the batch block among those whose neighborhood holds the
    # cell's block, so each batch block fills its own pairs.
    parallel_loop_wo_rng(
        1:n_batch_blocks;
        weights = length.(indices_of_neighborhood_cells_per_batch_block),
        name = "neighborhood_pairs_per_cell",
    ) do batch_position
        for (column, cell_index) in enumerate(indices_of_neighborhood_cells_per_batch_block[batch_position])
            batch_positions = batch_positions_per_block[block_index_per_cell[cell_index]]
            pair_index = first_pair_per_cell[cell_index] + searchsortedfirst(batch_positions, batch_position) - 1
            batch_position_per_pair[pair_index] = batch_position
            column_per_pair[pair_index] = column
        end
        return nothing
    end

    indices_of_swept_cells =
        indices_where(cell_index -> first_pair_per_cell[cell_index + 1] > first_pair_per_cell[cell_index], n_cells)
    n_swept_cells = length(indices_of_swept_cells)
    max_n_block_modules = maximum(length, scoring.found_module_indices_per_block; init = 0)
    module_UMIs_per_max_found_module_per_worker =
        Vector{UInt32}[Vector{UInt32}(undef, max_n_block_modules) for _ in 1:max_worker_id(n_swept_cells)]

    parallel_foreach_column_wo_rng(
        UMIs_per_gene_per_cell;
        columns = indices_of_swept_cells,
        name = "z_score_per_found_module_per_neighborhood_cell_per_batch_block",
        progress = DebugProgress(
            n_swept_cells;
            group = :mcs_loops,
            desc = "z_score_per_found_module_per_neighborhood_cell_per_batch_block",
        ),
        progress_chunk = 100,
    ) do position, cell_index, UMIs_per_gene
        gene_index_per_stored = SparseArrays.nonzeroinds(UMIs_per_gene)
        UMIs_per_stored = nonzeros(UMIs_per_gene)
        module_UMIs_per_max_found_module =
            module_UMIs_per_max_found_module_per_worker[current_worker_id(position, n_swept_cells)]
        total_UMIs = total_UMIs_per_cell[cell_index]
        for pair_index in first_pair_per_cell[cell_index]:(first_pair_per_cell[cell_index + 1] - 1)
            batch_position = batch_position_per_pair[pair_index]
            z_score_per_found_module_per_neighborhood_cell =
                z_score_per_found_module_per_neighborhood_cell_per_batch_block[batch_position]
            column = column_per_pair[pair_index]
            @views z_score_per_found_module = z_score_per_found_module_per_neighborhood_cell[:, column]
            compute_cell_z_score_per_found_module!(
                z_score_per_found_module,
                module_UMIs_per_max_found_module,
                scoring;
                block_index = batch_block_indices[batch_position],
                gene_index_per_stored,
                UMIs_per_stored,
                total_UMIs,
            )
        end
        return nothing
    end

    return indices_of_neighborhood_cells_per_batch_block, z_score_per_found_module_per_neighborhood_cell_per_batch_block
end

function pick_preferred_block_index_per_neighborhood_cell(;
    block_index::Integer,
    min_migration_likelihood::AbstractFloat,
    n_cells_per_block::AbstractVector{<:Integer},
    block_index_per_cell::AbstractVector{<:Integer},
    indices_of_neighborhood_cells::AbstractVector{<:Integer},
    cluster_index_per_neighborhood_cell::AbstractVector{<:Integer},
    n_cells_per_cluster::AbstractVector{<:Integer},
    preferred_block_index_per_cluster::AbstractVector{<:Integer},
    n_cluster_cells_per_block::AbstractVector{<:Integer},
    preferred_block_index_per_max_neighborhood_cell::AbstractVector{<:Integer},
)::AbstractVector{<:Integer}
    n_block_cells = n_cells_per_block[block_index]
    n_clusters = length(n_cells_per_cluster)
    n_neighborhood_cells = length(indices_of_neighborhood_cells)

    @views preferred_block_index_per_cluster[1:n_clusters] .= 0

    for cluster_index in 1:n_clusters
        fill!(n_cluster_cells_per_block, 0)
        n_block_cells_in_cluster = 0

        for neighborhood_cell_position in 1:n_neighborhood_cells
            if cluster_index_per_neighborhood_cell[neighborhood_cell_position] == cluster_index
                cell_block_index = block_index_per_cell[indices_of_neighborhood_cells[neighborhood_cell_position]]
                n_cluster_cells_per_block[cell_block_index] += 1
                if cell_block_index == block_index
                    n_block_cells_in_cluster += 1
                end
            end
        end

        if n_block_cells_in_cluster > 0
            most_frequent_block_index = block_index
            most_frequent_count = n_block_cells_in_cluster
            for other_block_index in eachindex(n_cluster_cells_per_block)
                if n_cluster_cells_per_block[other_block_index] > most_frequent_count
                    most_frequent_count = n_cluster_cells_per_block[other_block_index]  # UNTESTED
                    most_frequent_block_index = other_block_index  # UNTESTED
                end
            end

            if most_frequent_block_index == block_index
                preferred_block_index_per_cluster[cluster_index] = most_frequent_block_index
            else
                n_most_frequent_block_cells = n_cells_per_block[most_frequent_block_index]  # UNTESTED
                n_most_frequent_block_cells_in_cluster = most_frequent_count  # UNTESTED
                n_cluster_cells = n_cells_per_cluster[cluster_index]  # UNTESTED

                block_fraction_in_cluster = n_block_cells_in_cluster / n_cluster_cells  # UNTESTED
                most_frequent_block_fraction_in_cluster = n_most_frequent_block_cells_in_cluster / n_cluster_cells  # UNTESTED

                most_frequent_block_fraction_out_of_both =  # UNTESTED
                    most_frequent_block_fraction_in_cluster /
                    (block_fraction_in_cluster + most_frequent_block_fraction_in_cluster)

                neutral_block_fraction_out_of_both =  # UNTESTED
                    n_most_frequent_block_cells / (n_block_cells + n_most_frequent_block_cells)

                if most_frequent_block_fraction_out_of_both >=  # UNTESTED
                   min_migration_likelihood * neutral_block_fraction_out_of_both
                    preferred_block_index_per_cluster[cluster_index] = most_frequent_block_index  # UNTESTED
                end
            end
        end
    end

    @views preferred_block_index_per_neighborhood_cell =
        preferred_block_index_per_max_neighborhood_cell[1:n_neighborhood_cells]
    for neighborhood_cell_position in eachindex(preferred_block_index_per_neighborhood_cell)
        preferred_block_index_per_neighborhood_cell[neighborhood_cell_position] =
            preferred_block_index_per_cluster[cluster_index_per_neighborhood_cell[neighborhood_cell_position]]
    end
    return preferred_block_index_per_neighborhood_cell
end

function compute_preferred_block_index_of_cells(;
    block_index_per_cell::AbstractVector{<:Integer},
    preferred_block_index_per_cell_per_block::Vector{Maybe{SparseVector{Int, UInt32}}},
)::Vector{<:Integer}
    n_cells = length(block_index_per_cell)

    n_stationary = Atomic{Int}(0)
    n_restless = Atomic{Int}(0)
    n_migrated = Atomic{Int}(0)

    new_block_index_per_cell = zeros(UInt32, n_cells)
    parallel_loop_wo_rng(
        1:n_cells;
        name = "compute_preferred_block_index_of_cells",
        progress = DebugProgress(n_cells; group = :mcs_loops, desc = "preferred_block_index_of_cells"),
        progress_chunk = 100,
    ) do cell_index
        prev_block_index_of_cell = block_index_per_cell[cell_index]
        if prev_block_index_of_cell == 0
            return nothing  # UNTESTED
        end

        preferred_block_index_per_block = preferred_block_index_per_cell_per_block[prev_block_index_of_cell]
        if preferred_block_index_per_block === nothing
            new_block_index_per_cell[cell_index] = prev_block_index_of_cell  # UNTESTED
            atomic_add!(n_stationary, 1)  # UNTESTED
            return nothing  # UNTESTED
        end

        preferred_block_index_of_cell = preferred_block_index_per_block[cell_index]
        if preferred_block_index_of_cell == 0
            preferred_block_index_per_other_block = nothing  # UNTESTED
        else
            preferred_block_index_per_other_block =
                preferred_block_index_per_cell_per_block[preferred_block_index_of_cell]
        end

        if preferred_block_index_per_other_block === nothing
            new_block_index_per_cell[cell_index] = prev_block_index_of_cell  # UNTESTED
            atomic_add!(n_stationary, 1)  # UNTESTED
            return nothing  # UNTESTED
        end

        back_preferred_block_index_of_cell = preferred_block_index_per_other_block[cell_index]
        if preferred_block_index_of_cell == prev_block_index_of_cell
            new_block_index_per_cell[cell_index] = prev_block_index_of_cell
            atomic_add!(n_stationary, 1)
        elseif back_preferred_block_index_of_cell != preferred_block_index_of_cell  # UNTESTED
            new_block_index_per_cell[cell_index] = prev_block_index_of_cell  # UNTESTED
            atomic_add!(n_restless, 1)  # UNTESTED
        else
            new_block_index_per_cell[cell_index] = preferred_block_index_of_cell  # UNTESTED
            atomic_add!(n_migrated, 1)  # UNTESTED
        end
        return nothing
    end

    @debug (
        "Cells: $(n_cells)" *
        " Stationary: $(n_stationary[]) ($(percent(n_stationary[], n_cells)))" *
        " Restless: $(n_restless[]) ($(percent(n_restless[], n_cells)))" *
        " Migrated: $(n_migrated[]) ($(percent(n_migrated[], n_cells)))"
    ) _group = :mcs_results

    return new_block_index_per_cell
end

function compute_local_clusters(;
    n_modules::Integer,
    n_modules_per_block::AbstractVector{<:Integer},
    z_score_per_found_module_per_block_cell_per_block::AbstractVector{<:AbstractMatrix{<:AbstractFloat}},
    module_UMIs_per_found_module_per_block_cell_per_block::AbstractVector{<:AbstractMatrix{UInt32}},
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
    total_UMIs_per_cell::U,
    min_cells_in_metacell::Integer,
    max_cells_in_metacell::Integer,
    min_metacell_total_UMIs::Integer,
    min_cells_dispersion_in_metacell::AbstractFloat,
    max_cells_dispersion_in_metacell::AbstractFloat,
    normalized_UMIs_quantile::AbstractFloat,
    min_module_UMIs::Integer,
    kmeans_rounds::Integer,
    sharpening_round::Integer,
    improvement_half_life::Maybe{Integer},
    is_found_per_module_per_block::AbstractMatrix{Bool},
    block_cell_indices_per_block::AbstractVector{<:AbstractVector{<:Integer}},
    mean_metacell_cells_per_block::AbstractVector{<:AbstractFloat},
    prev_block_index_per_cell::AbstractVector{<:Integer},
    is_in_prev_neighborhood_per_other_prev_block_per_prev_block::Union{AbstractMatrix{Bool}, BitMatrix},
    pertinent_neighborhood_marker_gene_indices_per_prev_block::AbstractVector{<:AbstractVector{<:Integer}},
    gene_fraction_regularization::AbstractFloat,
    max_n_kmeans_clusters::Integer,
    kmeans_sizes_max_buffers_per_worker::AbstractVector{<:KmeansSizesBuffers},
    kmeans_buffer_pool::Channel{KMeansBuffers{Float32}},
    rng::AbstractRNG,
)::AbstractVector{Maybe{LocalClusters}} where {U <: AbstractVector{<:Integer}}
    n_cells = length(total_UMIs_per_cell)
    n_blocks = size(is_found_per_module_per_block, 2)
    n_genes = size(UMIs_per_gene_per_cell, 1)
    n_prev_blocks = size(is_in_prev_neighborhood_per_other_prev_block_per_prev_block, 1)

    local_clusters_per_block = Vector{Maybe{LocalClusters}}(undef, n_blocks)
    local_clusters_per_block .= nothing
    solution_candidates_per_block = Vector{Maybe{SolutionCandidates}}(undef, n_blocks)
    solution_candidates_per_block .= nothing
    expected_n_clusters_per_block = zeros(Int, n_blocks)

    n_cells_per_block = length.(block_cell_indices_per_block)
    max_n_block_cells = maximum(n_cells_per_block)

    n_workers = max_worker_id(n_blocks)
    @assert length(kmeans_sizes_max_buffers_per_worker) >= n_workers
    is_found_per_module_per_worker = BitVector[BitVector(undef, n_modules) for _ in 1:n_workers]

    # `DispersionScratches` channel pool for the nested parallel dispersion loops (compute_all_dispersions! /
    # compute_changed_dispersions!) and the serial split-then-disperse path in `split_one_cluster!`. Every take/put is a
    # single non-yielding scope, so each running task holds at most one scratch, and it is sized to the workers of all
    # the clusters of all the blocks.
    n_dispersion_scratches = max_worker_id(n_blocks * max_n_kmeans_clusters)
    dispersion_scratches_pool = Channel{DispersionScratches}(n_dispersion_scratches)
    for _ in 1:n_dispersion_scratches
        put!(dispersion_scratches_pool, DispersionScratches(; n_points = max_n_block_cells, n_modules))
    end

    # ===== Phase 1: per-block walk to a perfect K (or exhaustion) =====
    parallel_loop_with_rng(
        1:n_blocks;
        rng,
        weights = n_cells_per_block,
        nesting = true,
        name = "compute_local_clusters.clustering_options",
        progress = DebugProgress(sum(n_cells_per_block); group = :mcs_loops, desc = "clustering_options"),
    ) do block_index, rng
        block_cell_indices = block_cell_indices_per_block[block_index]
        n_block_cells = n_cells_per_block[block_index]
        if n_block_cells == 0
            return nothing  # UNTESTED
        end

        worker_id = current_worker_id(block_index, n_blocks)
        is_found_per_module = is_found_per_module_per_worker[worker_id]
        is_found_per_module .= view(is_found_per_module_per_block, :, block_index)
        @assert n_modules_per_block[block_index] == sum(is_found_per_module)

        z_score_per_found_module_per_block_cell = z_score_per_found_module_per_block_cell_per_block[block_index]
        # The dispersion of each candidate cluster reads the module UMIs of the block cells, instead of summing the
        # module genes again.
        module_UMIs_per_found_module_per_block_cell = module_UMIs_per_found_module_per_block_cell_per_block[block_index]

        n_block_clusters = max(Int(round(n_block_cells / mean_metacell_cells_per_block[block_index])), 1)
        expected_n_clusters_per_block[block_index] = n_block_clusters
        sizes_buffers = kmeans_sizes_max_buffers_per_worker[worker_id]
        @views weight_per_block_cell = total_UMIs_per_cell[block_cell_indices]

        dispersion_context = DispersionContext(;
            total_UMIs_per_cell,
            block_cell_indices,
            module_UMIs_per_found_module_per_block_cell,
            is_found_per_module,
            normalized_UMIs_quantile = Float32(normalized_UMIs_quantile),
            min_module_UMIs = Int(min_module_UMIs),
            min_cells_dispersion = Float32(min_cells_dispersion_in_metacell),
            max_cells_dispersion = Float32(max_cells_dispersion_in_metacell),
            min_cluster_size = Int(min_cells_in_metacell),
        )

        # The block's single cluster is also its last one, so it is kept even if it is too small.
        if n_block_clusters == 1
            local_clusters_per_block[block_index] = LocalClusters(;  # UNTESTED
                n_clusters = 1,
                block_cell_indices,
                cluster_index_per_block_cell = fill(1, n_block_cells),
            )
            return nothing  # UNTESTED
        end

        candidates = flame_timed("kmeans_with_sizes_candidates") do
            return kmeans_with_sizes_candidates(
                z_score_per_found_module_per_block_cell,
                weight_per_block_cell,
                n_block_clusters;
                max_k = 2 * n_block_clusters,
                min_cluster_size = min_cells_in_metacell,
                max_cluster_size = max_cells_in_metacell,
                min_cluster_weight = min_metacell_total_UMIs,
                kmeans_rounds,
                sizes_buffers,
                kmeans_buffer_pool,
                dispersion_scratches_pool,
                dispersion_context,
                rng,
            )
        end
        solution_candidates_per_block[block_index] = candidates
        # Tentative LocalClusters from the baseline (candidates[1]); Phase 2 may overwrite for walkable blocks.
        local_clusters_per_block[block_index] =
            build_local_clusters_from_candidate(candidates.candidates[1], block_cell_indices)
        return nothing
    end

    # The grouped correlations of each prev block, filled by `fill_grouped_correlations!`.
    grouped_per_prev_block = Vector{GroupedSeriesCorrelations}(undef, n_prev_blocks)
    baseline_mean_correlation_per_prev_block = Vector{Float64}(undef, n_prev_blocks)
    group_index_per_block_per_prev_block = zeros(Int, n_blocks, n_prev_blocks)

    # ===== Walkable blocks: those whose Phase 1 produced more than one candidate K =====
    walkable_block_indices = Int[]
    for block_index in 1:n_blocks
        solution_candidates = solution_candidates_per_block[block_index]
        if solution_candidates !== nothing && length(solution_candidates.candidates) > 1
            push!(walkable_block_indices, block_index)
        end
    end

    if isempty(walkable_block_indices)
        return local_clusters_per_block  # UNTESTED
    end

    (
        affected_prev_block_indices_per_walkable_block,
        gene_index_per_pertinent_marker_per_walkable_block,
        pertinent_marker_position_per_series_per_prev_block_per_walkable_block,
        block_runs_per_walkable_block,
    ) = precompute_walkable_indirection(
        walkable_block_indices,
        block_cell_indices_per_block,
        prev_block_index_per_cell,
        is_in_prev_neighborhood_per_other_prev_block_per_prev_block,
        pertinent_neighborhood_marker_gene_indices_per_prev_block,
        n_prev_blocks,
        n_genes,
    )

    n_walkable_blocks = length(walkable_block_indices)
    max_n_runs =
        maximum(block_runs -> length(block_runs.first_run_cell_per_run) - 1, block_runs_per_walkable_block; init = 0)

    # Flatten (walkable_position, candidate_index) into a single work list covering *all* candidates - whichever index
    # is the current baseline for a walkable block is short-circuited inside the Phase 2 body to `delta = 0`. Going
    # through all candidates lets the optimization-pass loop change which candidate is the baseline across passes
    # without rebuilding the list.
    work_item_start_per_walkable_block = Vector{Int}(undef, n_walkable_blocks + 1)
    work_item_start_per_walkable_block[1] = 1
    walkable_position_per_work_item = Int[]
    candidate_index_per_work_item = Int[]
    n_block_cells_per_work_item = Int[]
    max_n_pertinent_markers = maximum(length, gene_index_per_pertinent_marker_per_walkable_block; init = 0)
    max_n_walkable_block_cells =
        maximum(block_index -> solution_candidates_per_block[block_index].n_points, walkable_block_indices; init = 0)
    for walkable_position in 1:n_walkable_blocks
        block_index = walkable_block_indices[walkable_position]
        solution_candidates = solution_candidates_per_block[block_index]
        n_candidates = length(solution_candidates.candidates)
        n_block_cells = solution_candidates.n_points
        for candidate_index in 1:n_candidates
            push!(walkable_position_per_work_item, walkable_position)
            push!(candidate_index_per_work_item, candidate_index)
            push!(n_block_cells_per_work_item, n_block_cells)
        end
        work_item_start_per_walkable_block[walkable_position + 1] =
            work_item_start_per_walkable_block[walkable_position] + n_candidates
    end
    n_work_items = length(walkable_position_per_work_item)

    # Shared by the loop over the work items and the loop over the walkable blocks.
    delta_context_per_worker = DeltaCorrelationContext{U}[
        DeltaCorrelationContext(;
            grouped_per_prev_block,
            baseline_mean_correlation_per_prev_block,
            group_index_per_block_per_prev_block,
            total_UMIs_per_cell,
            gene_fraction_regularization = Float32(gene_fraction_regularization),
            # Per-walkable-block fields - re-assigned per work item.
            walkable_block_index = 0,
            block_cell_indices = UInt32[],
            affected_prev_block_indices = Int[],
            gene_index_per_pertinent_marker = Int[],
            pertinent_marker_position_per_series_per_prev_block = Dict{Int, Vector{Int}}(),
            block_runs = BlockRuns(Int[], [1], Dict{Int, Vector{Int}}()),
            fixed_per_row_per_pertinent_marker = fixed_values_view(Float32[], 1, 0, 0),
            # Per-worker scratch.
            total_UMIs_per_max_cluster = Vector{UInt64}(undef, max_n_kmeans_clusters),
            UMIs_per_pertinent_marker_per_max_cluster = Matrix{UInt32}(
                undef,
                max_n_pertinent_markers,
                max_n_kmeans_clusters,
            ),
            variable_per_row_per_pertinent_marker = Matrix{Float32}(
                undef,
                max_n_walkable_block_cells,
                max_n_pertinent_markers,
            ),
            is_active_per_row = Vector{Bool}(undef, max_n_walkable_block_cells),
            punctuated_total_per_row = Vector{Float32}(undef, max_n_walkable_block_cells),
            group_sums_scratch = GroupSumsScratch(max_n_pertinent_markers, max_n_runs),
        ) for _ in 1:max_worker_id(max(n_work_items, n_walkable_blocks))
    ]
    delta_per_work_item = Vector{Float32}(undef, n_work_items)

    # Per walkable block, the candidate index currently treated as the baseline. Initialized to `1` (the minimal-K
    # candidate, which is also what `local_clusters_per_block` was built from after Phase 1). Each optimization pass
    # updates this to whatever candidate it picks.
    chosen_candidate_index_per_walkable_block = fill(1, n_walkable_blocks)

    n_block_cells_per_walkable_block =
        Int[solution_candidates_per_block[block_index].n_points for block_index in walkable_block_indices]

    # Which walkable blocks chose another candidate in a pass, and which prev blocks they affect. Allocated once and
    # reused across all optimization passes.
    is_changed_per_walkable_block = Vector{Bool}(undef, n_walkable_blocks)
    is_changed_per_prev_block = Vector{Bool}(undef, n_prev_blocks)

    # One-time setup: fill the per-prev-block grouped correlations from the Phase-1 `local_clusters_per_block`. All
    # later updates happen in place via the optimization loop's `replace_group!`.
    (total_UMIs_per_baseline_metacell, baseline_metacell_index_per_cell, first_baseline_metacell_per_block) =
        compute_baseline_metacell_aggregates(local_clusters_per_block, total_UMIs_per_cell, n_cells)

    # The walkable blocks' entries are kept in the order of their main prev block, which holds most of their cells, so
    # the blocks that affect the same prev blocks are near each other. The passes visit them in this order.
    main_prev_block_per_walkable_block = Int[
        main_prev_block_index(
            block_runs_per_walkable_block[walkable_position],
            block_cell_indices_per_block[walkable_block_indices[walkable_position]],
            prev_block_index_per_cell,
        ) for walkable_position in 1:n_walkable_blocks
    ]
    walkable_position_per_walk_position = sortperm(main_prev_block_per_walkable_block)

    walkable_entries = fill_grouped_correlations!(;  # NOJET
        grouped_per_prev_block,
        group_index_per_block_per_prev_block,
        block_cell_indices_per_block,
        prev_block_index_per_cell,
        is_in_prev_neighborhood_per_other_prev_block_per_prev_block,
        pertinent_neighborhood_marker_gene_indices_per_prev_block,
        walkable_block_indices,
        walkable_position_per_walk_position,
        gene_index_per_pertinent_marker_per_walkable_block,
        pertinent_marker_position_per_series_per_prev_block_per_walkable_block,
        block_runs_per_walkable_block,
        baseline_metacell_index_per_cell,
        total_UMIs_per_baseline_metacell,
        first_baseline_metacell_per_block,
        UMIs_per_gene_per_cell,
        total_UMIs_per_cell,
        gene_fraction_regularization,
    )
    first_entry_per_row_per_walkable_block, walkable_pertinent_marker_position_per_entry, walkable_UMIs_per_entry =
        walkable_entries

    # The passes visit the walkable blocks in batches, whose fixed values fit in `max_walk_batch_bytes`. The fixed
    # values of each batch are computed once per pass, into one buffer that fits the largest batch, where each walkable
    # block has its own place, which it shares with the blocks of the other batches.
    n_pertinent_markers_per_walkable_block = Int[
        length(gene_index_per_pertinent_marker_per_walkable_block[walkable_position]) for
        walkable_position in 1:n_walkable_blocks
    ]
    walk_positions_per_batch = items_per_batch_by_bytes(
        Int[
            sizeof(Float32) *
            n_block_cells_per_walkable_block[walkable_position] *
            n_pertinent_markers_per_walkable_block[walkable_position] for
            walkable_position in walkable_position_per_walk_position
        ];
        max_batch_bytes = max_walk_batch_bytes(),
    )
    first_fixed_value_per_walkable_block = Vector{Int}(undef, n_walkable_blocks)
    n_buffer_fixed_values = 0
    for walk_positions in walk_positions_per_batch
        next_fixed_value = 1
        for walk_position in walk_positions
            walkable_position = walkable_position_per_walk_position[walk_position]
            first_fixed_value_per_walkable_block[walkable_position] = next_fixed_value
            next_fixed_value +=
                n_block_cells_per_walkable_block[walkable_position] *
                n_pertinent_markers_per_walkable_block[walkable_position]
        end
        n_buffer_fixed_values = max(n_buffer_fixed_values, next_fixed_value - 1)
    end
    work_indices_per_batch = Vector{Int}[
        Int[
            work_index for walk_position in walk_positions for work_index in
            work_item_start_per_walkable_block[walkable_position_per_walk_position[walk_position]]:(work_item_start_per_walkable_block[walkable_position_per_walk_position[walk_position] + 1] - 1)
        ] for walk_positions in walk_positions_per_batch
    ]
    n_block_cells_per_work_item_per_batch =
        Vector{Int}[n_block_cells_per_work_item[work_indices] for work_indices in work_indices_per_batch]
    fixed_values_buffer = Vector{Float32}(undef, n_buffer_fixed_values)
    regularization = Float32(gene_fraction_regularization)

    fixed_per_row_per_pertinent_marker_per_walkable_block = FixedValuesView[
        fixed_values_view(
            fixed_values_buffer,
            first_fixed_value_per_walkable_block[walkable_position],
            n_block_cells_per_walkable_block[walkable_position],
            n_pertinent_markers_per_walkable_block[walkable_position],
        ) for walkable_position in 1:n_walkable_blocks
    ]

    parallel_loop_wo_rng(1:n_prev_blocks; name = "compute_local_clusters.baseline_totals") do prev_block_index
        grouped_for_prev_block = grouped_per_prev_block[prev_block_index]
        update_totals!(grouped_for_prev_block)
        baseline_mean_correlation_per_prev_block[prev_block_index] = mean_correlation(grouped_for_prev_block)
        return nothing
    end

    baseline_correlation = mean(baseline_mean_correlation_per_prev_block)
    @debug "Baseline mean correlation: $(baseline_correlation)" _group = :mcs_results

    epsilon = 1e-6
    cooldown_margin_per_k_distance = if improvement_half_life === nothing
        0.0  # UNTESTED
    else
        max_cooldown_margin_per_k_distance = 100 * epsilon
        max_cooldown_margin_per_k_distance * (1 - 2.0^(-(sharpening_round - 1) / improvement_half_life))
    end
    @debug "Cooldown margin per K distance: $(cooldown_margin_per_k_distance)" _group = :mcs_results
    pass_index = 0
    delta_correlation = 1
    while (delta_correlation < -epsilon || epsilon < delta_correlation) && pass_index < 50
        pass_index += 1

        for (batch_index, walk_positions) in enumerate(walk_positions_per_batch)
            n_batch_blocks = length(walk_positions)
            parallel_loop_wo_rng(
                1:n_batch_blocks;
                weights = view(
                    n_block_cells_per_walkable_block,
                    view(walkable_position_per_walk_position, walk_positions),
                ),
                name = "compute_local_clusters.pass_$(pass_index).fixed_values",
            ) do batch_position
                walkable_position = walkable_position_per_walk_position[walk_positions[batch_position]]
                fill_walkable_block_fixed_values!(
                    fixed_per_row_per_pertinent_marker_per_walkable_block[walkable_position];
                    block_cell_indices = block_cell_indices_per_block[walkable_block_indices[walkable_position]],
                    block_runs = block_runs_per_walkable_block[walkable_position],
                    first_entry_per_row = first_entry_per_row_per_walkable_block[walkable_position],
                    pertinent_marker_position_per_entry = walkable_pertinent_marker_position_per_entry,
                    UMIs_per_entry = walkable_UMIs_per_entry,
                    total_UMIs_per_cell,
                    n_pertinent_markers = n_pertinent_markers_per_walkable_block[walkable_position],
                    regularization,
                )
                return nothing
            end

            work_indices = work_indices_per_batch[batch_index]
            n_batch_work_items = length(work_indices)
            parallel_loop_wo_rng(
                1:n_batch_work_items;
                weights = n_block_cells_per_work_item_per_batch[batch_index],
                progress = DebugProgress(
                    sum(n_block_cells_per_work_item_per_batch[batch_index]);
                    group = :mcs_loops,
                    desc = "pass_$(pass_index).evaluate_options",
                ),
                name = "compute_local_clusters.pass_$(pass_index).evaluate_options",
            ) do batch_work_position
                work_index = work_indices[batch_work_position]
                walkable_position = walkable_position_per_work_item[work_index]
                candidate_index = candidate_index_per_work_item[work_index]
                if candidate_index == chosen_candidate_index_per_walkable_block[walkable_position]
                    delta_per_work_item[work_index] = 0.0
                else
                    block_index = walkable_block_indices[walkable_position]
                    solution_candidates = solution_candidates_per_block[block_index]
                    candidate = solution_candidates.candidates[candidate_index]
                    delta_context = delta_context_per_worker[current_worker_id(batch_work_position, n_batch_work_items)]
                    set_walkable_block!(
                        delta_context;
                        walkable_position,
                        walkable_block_indices,
                        block_cell_indices_per_block,
                        affected_prev_block_indices_per_walkable_block,
                        gene_index_per_pertinent_marker_per_walkable_block,
                        pertinent_marker_position_per_series_per_prev_block_per_walkable_block,
                        block_runs_per_walkable_block,
                        fixed_per_row_per_pertinent_marker_per_walkable_block,
                    )
                    delta_per_work_item[work_index] = compute_delta_correlation(
                        candidate,
                        solution_candidates.n_points,
                        delta_context,
                        walkable_pertinent_marker_position_per_entry,
                        walkable_UMIs_per_entry,
                        first_entry_per_row_per_walkable_block[walkable_position],
                    )
                end
                return nothing
            end
        end

        n_changes = Threads.Atomic{Int}(0)
        fill!(is_changed_per_walkable_block, false)
        parallel_loop_wo_rng(
            1:n_walkable_blocks;
            weights = n_block_cells_per_walkable_block,
            name = "compute_local_clusters.pass_$(pass_index).select_options",
            progress = DebugProgress(
                sum(n_block_cells_per_walkable_block);
                group = :mcs_loops,
                desc = "pass_$(pass_index).select_options",
            ),
        ) do walkable_position
            block_index = walkable_block_indices[walkable_position]
            solution_candidates = solution_candidates_per_block[block_index]
            candidates = solution_candidates.candidates
            previous_candidate_index = chosen_candidate_index_per_walkable_block[walkable_position]
            expected_n_clusters = expected_n_clusters_per_block[block_index]
            current_distance_from_expected = abs(candidates[previous_candidate_index].k - expected_n_clusters)
            best_candidate_index = previous_candidate_index
            # Seed with the current candidate's penalized score: its delta is 0, but it still owes its K-distance
            # penalty.
            best_score = -cooldown_margin_per_k_distance * current_distance_from_expected
            slice_start = work_item_start_per_walkable_block[walkable_position]
            slice_end = work_item_start_per_walkable_block[walkable_position + 1] - 1
            for work_index in slice_start:slice_end
                candidate_index = candidate_index_per_work_item[work_index]
                candidate_distance_from_expected = abs(candidates[candidate_index].k - expected_n_clusters)
                score =
                    delta_per_work_item[work_index] - cooldown_margin_per_k_distance * candidate_distance_from_expected
                if score > best_score + epsilon
                    best_score = score
                    best_candidate_index = candidate_index
                end
            end
            if best_candidate_index == previous_candidate_index
                return nothing
            end
            Threads.atomic_add!(n_changes, 1)
            is_changed_per_walkable_block[walkable_position] = true
            chosen_candidate_index_per_walkable_block[walkable_position] = best_candidate_index
            local_clusters_per_block[block_index] = build_local_clusters_from_candidate(
                candidates[best_candidate_index],
                block_cell_indices_per_block[block_index],
            )
            return nothing
        end

        # Apply the changes to the groups of the changed blocks in the grouped correlations of their affected prev
        # blocks, batch by batch, since this needs their fixed values. No other walkable block changes the same
        # group, so no lock is needed; the totals are updated after the loop.
        for walk_positions in walk_positions_per_batch
            changed_walkable_positions = Int[
                walkable_position_per_walk_position[walk_position] for walk_position in walk_positions if
                is_changed_per_walkable_block[walkable_position_per_walk_position[walk_position]]
            ]
            n_batch_changes = length(changed_walkable_positions)
            parallel_loop_wo_rng(
                1:n_batch_changes;
                weights = view(n_block_cells_per_walkable_block, changed_walkable_positions),
                name = "compute_local_clusters.pass_$(pass_index).apply_options",
            ) do change_position
                walkable_position = changed_walkable_positions[change_position]
                block_index = walkable_block_indices[walkable_position]
                fill_walkable_block_fixed_values!(
                    fixed_per_row_per_pertinent_marker_per_walkable_block[walkable_position];
                    block_cell_indices = block_cell_indices_per_block[block_index],
                    block_runs = block_runs_per_walkable_block[walkable_position],
                    first_entry_per_row = first_entry_per_row_per_walkable_block[walkable_position],
                    pertinent_marker_position_per_entry = walkable_pertinent_marker_position_per_entry,
                    UMIs_per_entry = walkable_UMIs_per_entry,
                    total_UMIs_per_cell,
                    n_pertinent_markers = n_pertinent_markers_per_walkable_block[walkable_position],
                    regularization,
                )

                # Populate this worker's variable + mask scratch under the chosen candidate.
                solution_candidates = solution_candidates_per_block[block_index]
                chosen = solution_candidates.candidates[chosen_candidate_index_per_walkable_block[walkable_position]]
                delta_context = delta_context_per_worker[current_worker_id(change_position, n_batch_changes)]
                set_walkable_block!(
                    delta_context;
                    walkable_position,
                    walkable_block_indices,
                    block_cell_indices_per_block,
                    affected_prev_block_indices_per_walkable_block,
                    gene_index_per_pertinent_marker_per_walkable_block,
                    pertinent_marker_position_per_series_per_prev_block_per_walkable_block,
                    block_runs_per_walkable_block,
                    fixed_per_row_per_pertinent_marker_per_walkable_block,
                )
                populate_candidate_scratches!(
                    chosen,
                    solution_candidates.n_points,
                    delta_context,
                    walkable_pertinent_marker_position_per_entry,
                    walkable_UMIs_per_entry,
                    first_entry_per_row_per_walkable_block[walkable_position],
                    delta_context.variable_per_row_per_pertinent_marker,
                    delta_context.is_active_per_row,
                )

                fill_run_sums!(delta_context)
                for prev_block_index in delta_context.affected_prev_block_indices
                    group_index_in_prev_block = group_index_per_block_per_prev_block[block_index, prev_block_index]
                    @assert group_index_in_prev_block > 0
                    replace_group!(
                        grouped_per_prev_block[prev_block_index],
                        group_index_in_prev_block;
                        prev_block_group_sums!(
                            delta_context.group_sums_scratch,
                            delta_context.block_runs,
                            prev_block_index,
                            delta_context.pertinent_marker_position_per_series_per_prev_block[prev_block_index],
                        )...,
                    )
                end
                return nothing
            end
        end

        fill!(is_changed_per_prev_block, false)
        for walkable_position in 1:n_walkable_blocks
            if is_changed_per_walkable_block[walkable_position]
                is_changed_per_prev_block[affected_prev_block_indices_per_walkable_block[walkable_position]] .= true
            end
        end
        parallel_loop_wo_rng(
            findall(is_changed_per_prev_block);
            name = "compute_local_clusters.pass_$(pass_index).update_totals",
        ) do prev_block_index
            grouped_for_prev_block = grouped_per_prev_block[prev_block_index]
            update_totals!(grouped_for_prev_block)
            baseline_mean_correlation_per_prev_block[prev_block_index] = mean_correlation(grouped_for_prev_block)
            return nothing
        end

        pass_correlation = mean(baseline_mean_correlation_per_prev_block)
        delta_correlation = pass_correlation - baseline_correlation
        baseline_correlation = pass_correlation

        @debug (
            "Pass $(pass_index) " *
            "changes: $(n_changes[]) " *
            "out of: $(n_blocks) " *
            "delta: $(delta_correlation) " *
            "updated: $(baseline_correlation)"
        ) _group = :mcs_results
    end

    return local_clusters_per_block
end

# The most bytes of the fixed values of the walkable blocks of one batch of the passes of the walk.
const WALK_BATCH_BYTES = 8 * 2^30

# The most bytes of the fixed values of the walkable blocks of one batch of the passes of the walk. The tests override
# this with `SWEEP_BYTES_OVERRIDE`.
function max_walk_batch_bytes()::Int
    bytes_override = SWEEP_BYTES_OVERRIDE[]
    if bytes_override === nothing
        return WALK_BATCH_BYTES
    else
        return bytes_override
    end
end

# Set the walkable block at the `walkable_position` in a worker's `delta_context`.
function set_walkable_block!(
    delta_context::DeltaCorrelationContext;
    walkable_position::Integer,
    walkable_block_indices::AbstractVector{<:Integer},
    block_cell_indices_per_block::AbstractVector{<:AbstractVector{<:Integer}},
    affected_prev_block_indices_per_walkable_block::AbstractVector{<:AbstractVector{<:Integer}},
    gene_index_per_pertinent_marker_per_walkable_block::AbstractVector{<:AbstractVector{<:Integer}},
    pertinent_marker_position_per_series_per_prev_block_per_walkable_block::AbstractVector{Dict{Int, Vector{Int}}},
    block_runs_per_walkable_block::AbstractVector{BlockRuns},
    fixed_per_row_per_pertinent_marker_per_walkable_block::AbstractVector{FixedValuesView},
)::Nothing
    block_index = walkable_block_indices[walkable_position]
    delta_context.walkable_block_index = block_index
    delta_context.block_cell_indices = block_cell_indices_per_block[block_index]
    delta_context.affected_prev_block_indices = affected_prev_block_indices_per_walkable_block[walkable_position]
    delta_context.gene_index_per_pertinent_marker =
        gene_index_per_pertinent_marker_per_walkable_block[walkable_position]
    delta_context.pertinent_marker_position_per_series_per_prev_block =
        pertinent_marker_position_per_series_per_prev_block_per_walkable_block[walkable_position]
    delta_context.block_runs = block_runs_per_walkable_block[walkable_position]
    delta_context.fixed_per_row_per_pertinent_marker =
        fixed_per_row_per_pertinent_marker_per_walkable_block[walkable_position]
    return nothing
end

# Collect the clusters of all the blocks into a single flat list of the candidate sharp metacells (every clustered cell
# is in exactly one of them), and the block each was clustered in.
function combine_local_clusters(;
    local_clusters_per_block::AbstractVector{Maybe{LocalClusters}},
    n_prev_metacells::Integer,
)::Tuple{Vector{Vector{Int}}, Vector{Int}}
    cells_of_new_metacells = Vector{Vector{Int}}()
    block_index_per_new_metacell = Vector{Int}()

    for (block_index, local_clusters) in enumerate(local_clusters_per_block)
        if local_clusters !== nothing
            for cluster_index in 1:local_clusters.n_clusters
                cell_indices_of_new_metacell =
                    local_clusters.block_cell_indices[local_clusters.cluster_index_per_block_cell .== cluster_index]
                push!(cells_of_new_metacells, Vector{Int}(cell_indices_of_new_metacell))
                push!(block_index_per_new_metacell, block_index)
            end
        end
    end

    @debug ("Metacells Original: $(n_prev_metacells) Sharpened: $(length(block_index_per_new_metacell))") _group =
        :mcs_results

    return (cells_of_new_metacells, block_index_per_new_metacell)
end

# The flattened enumeration of every found module instance across all blocks in a repository, indexed by
# `total_found_module_index`. The parallel vectors hold each instance's block index, its block and module names, and the
# gene indices of the module in that block.
struct TotalFoundModules
    block_index_per_total_found_module::Vector{Int}
    block_name_per_total_found_module::Vector{String}
    module_name_per_total_found_module::Vector{String}
    gene_indices_per_total_found_module::Vector{Vector{Int}}
end

# Collect every found module instance across all blocks into a single flat enumeration.
function collect_total_found_modules(;
    is_found_per_module_per_block::AbstractMatrix{Bool},
    module_index_per_gene_per_block::AbstractMatrix{<:Integer},
    name_per_block::AbstractVector{<:AbstractString},
    name_per_module::AbstractVector{<:AbstractString},
)::TotalFoundModules
    n_modules = size(is_found_per_module_per_block, 1)
    n_blocks = size(is_found_per_module_per_block, 2)
    n_genes = size(module_index_per_gene_per_block, 1)

    block_index_per_total_found_module = Int[]
    block_name_per_total_found_module = String[]
    module_name_per_total_found_module = String[]
    gene_indices_per_total_found_module = Vector{Vector{Int}}()
    for block_index in 1:n_blocks
        @views module_index_per_gene = module_index_per_gene_per_block[:, block_index]
        @views is_found_per_module = is_found_per_module_per_block[:, block_index]
        gene_indices_per_module = Vector{Int}[Int[] for _ in 1:n_modules]
        for gene_index in 1:n_genes
            module_index = module_index_per_gene[gene_index]
            if module_index > 0
                push!(gene_indices_per_module[module_index], gene_index)
            end
        end
        for module_index in 1:n_modules
            if is_found_per_module[module_index]
                push!(block_index_per_total_found_module, block_index)
                push!(block_name_per_total_found_module, name_per_block[block_index])
                push!(module_name_per_total_found_module, name_per_module[module_index])
                push!(gene_indices_per_total_found_module, gene_indices_per_module[module_index])
            end
        end
    end

    return TotalFoundModules(
        block_index_per_total_found_module,
        block_name_per_total_found_module,
        module_name_per_total_found_module,
        gene_indices_per_total_found_module,
    )
end

# The per-cell certificates of the outlier detection. For each outlier cell, the metacell it was ejected from, the name
# of the most-deviant previous round's block and module that flagged it, and the expected and actual UMIs of that
# module's genes in the cell. All entries are the "not an outlier" defaults (zero / empty string) for cells that are not
# outliers.
struct OutlierCertificates
    is_outlier_per_cell::BitVector
    in_metacell_index_per_cell::Vector{Int}
    by_prev_block_name_per_cell::Vector{String}
    by_prev_module_name_per_cell::Vector{String}
    expected_UMIs_per_cell::Vector{Float32}
    actual_UMIs_per_cell::Vector{UInt32}
end

# The most module instances whose UMIs a cell sums at a time when testing it for outliers, or for deviance when
# projecting it. Their counters take at most 128 KB. On 64 threads (two per core), with the real instances of mouse
# focus.R0 (5 chunks of 27,993), summing a chunk at a time took 1.21 ns per visit, against 1.29 ns into an array of all
# the instances.
const OUTLIER_CHUNK_INSTANCES = 32 * 1024

# The module instances of each gene, split into equal chunks, so a cell sums its UMIs of the instances one chunk at a
# time. Each gene's entries hold the 0-based offsets of its instances in their chunk, in ascending order of the
# instances. The entries of a gene in a chunk are from its first entry of the chunk to just before its first entry of
# the next one.
struct ChunkedGeneInstances
    n_instances::Int
    n_chunks::Int
    n_chunk_instances::Int
    offset_in_chunk_per_entry::Vector{UInt16}
    first_entry_per_chunk_per_gene::Matrix{Int32}
end

# The `instances_per_gene` (each in ascending order) of `n_instances`, in equal chunks of at most `max_chunk_instances`.
function ChunkedGeneInstances(
    instances_per_gene::AbstractVector{<:AbstractVector{<:Integer}};
    n_instances::Integer,
    max_chunk_instances::Integer = OUTLIER_CHUNK_INSTANCES,
)::ChunkedGeneInstances
    @assert 0 < max_chunk_instances <= typemax(UInt16) + 1
    n_entries = sum(length, instances_per_gene; init = 0)
    @assert n_entries < typemax(Int32)
    n_chunks = max(cld(n_instances, max_chunk_instances), 1)
    n_chunk_instances = max(cld(n_instances, n_chunks), 1)

    offset_in_chunk_per_entry = Vector{UInt16}(undef, n_entries)
    first_entry_per_chunk_per_gene = Matrix{Int32}(undef, n_chunks + 1, length(instances_per_gene))
    n_filled_entries = 0
    for (gene_index, instances) in enumerate(instances_per_gene)
        @assert issorted(instances)
        instance_position = 1
        for chunk_index in 1:n_chunks
            first_entry_per_chunk_per_gene[chunk_index, gene_index] = n_filled_entries + 1
            instance_before_chunk = (chunk_index - 1) * n_chunk_instances
            last_chunk_instance = min(chunk_index * n_chunk_instances, n_instances)
            while instance_position <= length(instances) && instances[instance_position] <= last_chunk_instance
                n_filled_entries += 1
                offset_in_chunk_per_entry[n_filled_entries] = instances[instance_position] - instance_before_chunk - 1
                instance_position += 1
            end
        end
        @assert instance_position > length(instances)
        first_entry_per_chunk_per_gene[n_chunks + 1, gene_index] = n_filled_entries + 1
    end
    @assert n_filled_entries == n_entries

    return ChunkedGeneInstances(
        n_instances,
        n_chunks,
        n_chunk_instances,
        offset_in_chunk_per_entry,
        first_entry_per_chunk_per_gene,
    )
end

# The instances of a chunk of the `chunked_gene_instances`.
function chunk_instances(chunked_gene_instances::ChunkedGeneInstances, chunk_index::Integer)::UnitRange{Int}
    n_chunk_instances = chunked_gene_instances.n_chunk_instances
    return ((chunk_index - 1) * n_chunk_instances + 1):min(
        chunk_index * n_chunk_instances,
        chunked_gene_instances.n_instances,
    )
end

# Add a cell's UMIs of each stored gene to the actual UMIs of each of the gene's module instances in a chunk, indexed by
# their offsets in the chunk.
@inline function add_chunk_instance_UMIs!(
    actual_UMIs_per_chunk_instance::AbstractVector{UInt32},
    chunked_gene_instances::ChunkedGeneInstances;
    chunk_index::Integer,
    gene_index_per_stored::AbstractVector{<:Integer},
    UMIs_per_stored::AbstractVector{<:Integer},
)::Nothing
    @assert length(UMIs_per_stored) == length(gene_index_per_stored)
    @assert length(actual_UMIs_per_chunk_instance) >= chunked_gene_instances.n_chunk_instances
    offset_in_chunk_per_entry = chunked_gene_instances.offset_in_chunk_per_entry
    first_entry_per_chunk_per_gene = chunked_gene_instances.first_entry_per_chunk_per_gene
    @inbounds for stored_position in eachindex(gene_index_per_stored)
        UMIs = UMIs_per_stored[stored_position]
        gene_index = gene_index_per_stored[stored_position]
        first_entry = first_entry_per_chunk_per_gene[chunk_index, gene_index]
        last_entry = first_entry_per_chunk_per_gene[chunk_index + 1, gene_index] - 1
        for entry_position in first_entry:last_entry
            actual_UMIs_per_chunk_instance[offset_in_chunk_per_entry[entry_position] + 1] += UMIs
        end
    end
    return nothing
end

# The state of the outlier detection that `eject_outliers!` keeps between its passes. The found module instances of the
# previous round, the instances of each gene, and the buffers of each worker don't change while metacells are dissolved.
# Each metacell keeps its total UMIs, and its UMIs per gene (a column of `UMIs_per_gene_per_sharp_metacell`, the first
# columns of which are of the current metacells), each changed under the metacell's lock. Each cell keeps the
# certificate of its metacell's fold test: the module instance (0 for none), and the expected and actual UMIs of the
# instance's genes.
@kwdef struct OutlierCertificatesContext
    prev_total_modules::TotalFoundModules
    chunked_gene_instances::ChunkedGeneInstances
    total_UMIs_per_sharp_metacell::Vector{UInt64}
    UMIs_per_gene_per_sharp_metacell::Matrix{UInt32}
    lock_per_sharp_metacell::Vector{SpinLock}
    total_found_module_index_per_cell::Vector{Int}
    expected_UMIs_per_cell::Vector{Float32}
    actual_UMIs_per_cell::Vector{UInt32}
    actual_UMIs_per_chunk_instance_per_worker::Vector{Vector{UInt32}}
end

# A context for the outlier detection of `n_sharp_metacells` metacells, none of them tested yet, with no UMIs per gene.
# A cell sums its UMIs of at most `max_chunk_instances` module instances at a time.
function new_outlier_certificates_context(;
    is_found_per_module_per_block::AbstractMatrix{Bool},
    module_index_per_gene_per_block::AbstractMatrix{<:Integer},
    name_per_block::AbstractVector{<:AbstractString},
    name_per_module::AbstractVector{<:AbstractString},
    n_sharp_metacells::Integer,
    n_cells::Integer,
    n_genes::Integer,
    max_chunk_instances::Integer = OUTLIER_CHUNK_INSTANCES,
)::OutlierCertificatesContext
    prev_total_modules = collect_total_found_modules(;
        is_found_per_module_per_block,
        module_index_per_gene_per_block,
        name_per_block,
        name_per_module,
    )
    n_total_found_modules = length(prev_total_modules.gene_indices_per_total_found_module)

    # The found module instances of each gene, in ascending order.
    total_found_module_indices_per_gene = Vector{Int32}[Int32[] for _ in 1:n_genes]
    for (total_found_module_index, gene_indices) in enumerate(prev_total_modules.gene_indices_per_total_found_module)
        for gene_index in gene_indices
            push!(total_found_module_indices_per_gene[gene_index], total_found_module_index)
        end
    end
    chunked_gene_instances = ChunkedGeneInstances(
        total_found_module_indices_per_gene;
        n_instances = n_total_found_modules,
        max_chunk_instances,
    )

    n_workers = max_worker_id(n_cells)
    return OutlierCertificatesContext(;
        prev_total_modules,
        chunked_gene_instances,
        total_UMIs_per_sharp_metacell = zeros(UInt64, n_sharp_metacells),
        UMIs_per_gene_per_sharp_metacell = zeros(UInt32, n_genes, n_sharp_metacells),
        lock_per_sharp_metacell = SpinLock[SpinLock() for _ in 1:n_sharp_metacells],
        total_found_module_index_per_cell = zeros(Int, n_cells),
        expected_UMIs_per_cell = zeros(Float32, n_cells),
        actual_UMIs_per_cell = zeros(UInt32, n_cells),
        actual_UMIs_per_chunk_instance_per_worker = Vector{UInt32}[
            zeros(UInt32, chunked_gene_instances.n_chunk_instances) for _ in 1:n_workers
        ],
    )
end

# Forget the dissolved metacells, keeping the others in their order, as `relocate_dissolved_metacell_cells!` compacts
# them.
function forget_dissolved_metacells!(
    context::OutlierCertificatesContext,
    is_dissolved_per_sharp_metacell::BitVector,
)::Nothing
    UMIs_per_gene_per_sharp_metacell = context.UMIs_per_gene_per_sharp_metacell
    n_kept_sharp_metacells = 0
    for sharp_metacell_index in eachindex(is_dissolved_per_sharp_metacell)
        if !is_dissolved_per_sharp_metacell[sharp_metacell_index]
            n_kept_sharp_metacells += 1
            if n_kept_sharp_metacells < sharp_metacell_index
                UMIs_per_gene_per_sharp_metacell[:, n_kept_sharp_metacells] .=
                    @view UMIs_per_gene_per_sharp_metacell[:, sharp_metacell_index]
            end
        end
    end
    keepat!(context.total_UMIs_per_sharp_metacell, .!is_dissolved_per_sharp_metacell)
    return nothing
end

# Add the UMIs of a cell to the UMIs per gene of its sharp metacell, or subtract them if `is_subtracted`, under the
# metacell's lock.
@inline function add_cell_UMIs_to_sharp_metacell!(
    context::OutlierCertificatesContext,
    sharp_metacell_index::Integer,
    gene_index_per_stored::AbstractVector{<:Integer},
    UMIs_per_stored::AbstractVector{<:Integer};
    is_subtracted::Bool = false,
)::Nothing
    add_cell_UMIs_to_metacell!(
        context.UMIs_per_gene_per_sharp_metacell,
        context.lock_per_sharp_metacell[sharp_metacell_index],
        sharp_metacell_index,
        gene_index_per_stored,
        UMIs_per_stored;
        is_subtracted,
    )
    return nothing
end

# The metacell of each cell of the `sharp_metacell_indices` of the `cells_of_sharp_metacells` (0 for other cells), and
# these cells, in ascending order.
function sharp_metacell_index_of_cells(;
    cells_of_sharp_metacells::AbstractVector{<:AbstractVector{<:Integer}},
    sharp_metacell_indices::AbstractVector{<:Integer},
    n_cells::Integer,
)::Tuple{Vector{UInt32}, Vector{UInt32}}
    @assert length(cells_of_sharp_metacells) <= typemax(UInt32)
    sharp_metacell_index_per_cell = zeros(UInt32, n_cells)
    for sharp_metacell_index in sharp_metacell_indices
        sharp_metacell_index_per_cell[cells_of_sharp_metacells[sharp_metacell_index]] .= sharp_metacell_index
    end
    return sharp_metacell_index_per_cell, indices_of_positive_entries(sharp_metacell_index_per_cell)
end

# Set the UMIs per gene of the `sharp_metacell_indices` in the `context` to the sums of their cells, in one sweep over
# their cells in storage order.
function sum_UMIs_per_gene_per_sharp_metacell!(
    context::OutlierCertificatesContext;
    cells_of_sharp_metacells::AbstractVector{<:AbstractVector{<:Integer}},
    sharp_metacell_indices::AbstractVector{<:Integer},
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
)::Nothing
    @assert UMIs_per_gene_per_cell isa AbstractSparseMatrixCSC
    UMIs_per_gene_per_sharp_metacell = context.UMIs_per_gene_per_sharp_metacell
    for sharp_metacell_index in sharp_metacell_indices
        UMIs_per_gene_per_sharp_metacell[:, sharp_metacell_index] .= 0
    end
    sharp_metacell_index_per_cell, indices_of_summed_cells = sharp_metacell_index_of_cells(;
        cells_of_sharp_metacells,
        sharp_metacell_indices,
        n_cells = size(UMIs_per_gene_per_cell, 2),
    )
    parallel_foreach_column_wo_rng(
        UMIs_per_gene_per_cell;
        columns = indices_of_summed_cells,
        name = "sum_UMIs_per_gene_per_sharp_metacell",
    ) do _, cell_index, UMIs_per_gene
        add_cell_UMIs_to_sharp_metacell!(
            context,
            sharp_metacell_index_per_cell[cell_index],
            SparseArrays.nonzeroinds(UMIs_per_gene),
            nonzeros(UMIs_per_gene),
        )
        return nothing
    end
    return nothing
end

# Test the cells of the `sharp_metacell_indices` for outliers by their fold, and keep their certificates in the
# `context`. Cells whose expression of some prev found module wildly differs from what their metacell predicts are
# outliers. For every found module instance in the previous round's repository (across all blocks, not just the modules
# of a cell's own region), and for each cell, compare the cell's actual UMIs of the module's genes to the expected UMIs.
# The expectation is punctuated - the module's linear fraction in the cell's metacell excluding the cell itself, times
# the cell's total UMIs - so a strong outlier cannot inflate its own baseline. The fold is absolute, so a cell with too
# few UMIs of a module is an outlier as well as a cell with too many. A fold counts only if the actual plus the expected
# UMIs are at least `outlier_min_significant_UMIs`. A counted fold flags the cell if it exceeds `min_outlier_fold` for a
# module instance of the metacell's block, or `min_foreign_outlier_fold` for a module instance of any other block. A
# flagged cell's certificate is the flagging module instance that most deviates.
#
# The UMIs per gene of the tested metacells in the `context` must be the sums of all their cells. Each outlier, by its
# certificate or by `is_modules_z_score_outlier_per_cell`, is subtracted from them. A metacell whose cells didn't change
# keeps its certificates from an earlier call.
#
# The metacells are tested in batches whose UMIs per module instance fit in a share of the available memory. Each batch
# sums the UMIs of each module instance of each of its metacells from their UMIs per gene. Then one sweep over the cells
# of the batch, in storage order, has each cell sum its own UMIs of the instances, one chunk of the context's
# `chunked_gene_instances` at a time, and test them against every instance of the chunk. A cell's certificate is the
# instance with its largest fold. Equal folds go to the lowest instance, so the certificate doesn't depend on the
# threads or on the order of the cells.
function compute_outlier_certificates!(
    context::OutlierCertificatesContext;
    cells_of_sharp_metacells::AbstractVector{<:AbstractVector{<:Integer}},
    block_index_per_sharp_metacell::AbstractVector{<:Integer},
    sharp_metacell_indices::AbstractVector{<:Integer},
    is_modules_z_score_outlier_per_cell::AbstractVector{Bool},
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
    total_UMIs_per_cell::AbstractVector{<:Integer},
    min_outlier_fold::AbstractFloat,
    min_foreign_outlier_fold::AbstractFloat,
    outlier_UMIs_regularization::AbstractFloat,
    outlier_min_significant_UMIs::Integer,
)::Nothing
    if isempty(sharp_metacell_indices)
        return nothing  # UNTESTED
    end
    n_cells = size(UMIs_per_gene_per_cell, 2)
    n_total_found_modules = context.chunked_gene_instances.n_instances
    total_UMIs_per_sharp_metacell = context.total_UMIs_per_sharp_metacell

    # A metacell has at least `min_cells_in_metacell` cells, so each cell has a punctuated baseline to compare against.
    for sharp_metacell_index in sharp_metacell_indices
        cell_indices = cells_of_sharp_metacells[sharp_metacell_index]
        @assert length(cell_indices) > 1
        metacell_total_UMIs = UInt64(0)
        for cell_index in cell_indices
            metacell_total_UMIs += total_UMIs_per_cell[cell_index]
        end
        total_UMIs_per_sharp_metacell[sharp_metacell_index] = metacell_total_UMIs
    end

    n_batch_sharp_metacells =
        clamp(fld(max_sweep_bytes(), 4 * max(n_total_found_modules, 1)), 1, length(sharp_metacell_indices))
    module_total_UMIs_per_total_found_module_per_batch_sharp_metacell =
        Matrix{UInt32}(undef, n_total_found_modules, n_batch_sharp_metacells)

    n_tested_sharp_metacells = length(sharp_metacell_indices)
    for first_position in 1:n_batch_sharp_metacells:n_tested_sharp_metacells
        batch_sharp_metacell_indices = view(
            sharp_metacell_indices,
            first_position:min(first_position + n_batch_sharp_metacells - 1, n_tested_sharp_metacells),
        )
        sum_module_total_UMIs_per_batch_sharp_metacell!(
            module_total_UMIs_per_total_found_module_per_batch_sharp_metacell,
            context;
            batch_sharp_metacell_indices,
        )
        test_batch_cells!(
            context;
            module_total_UMIs_per_total_found_module_per_batch_sharp_metacell,
            cells_of_sharp_metacells,
            block_index_per_sharp_metacell,
            batch_sharp_metacell_indices,
            is_modules_z_score_outlier_per_cell,
            UMIs_per_gene_per_cell,
            total_UMIs_per_cell,
            min_outlier_fold,
            min_foreign_outlier_fold,
            outlier_UMIs_regularization,
            outlier_min_significant_UMIs,
            n_cells,
        )
    end

    return nothing
end

# Sum the UMIs of each module instance of each metacell of a batch, from its UMIs per gene, into its column of
# `module_total_UMIs_per_total_found_module_per_batch_sharp_metacell`. A module is at most 20% of a cell's UMIs, so its
# sum over a metacell fits `UInt32`. An unsigned sum that wraps becomes smaller, which is checked for each addition.
# Such a sum saturates, so it never returns to zero.
function sum_module_total_UMIs_per_batch_sharp_metacell!(
    module_total_UMIs_per_total_found_module_per_batch_sharp_metacell::AbstractMatrix{UInt32},
    context::OutlierCertificatesContext;
    batch_sharp_metacell_indices::AbstractVector{<:Integer},
)::Nothing
    chunked_gene_instances = context.chunked_gene_instances
    offset_in_chunk_per_entry = chunked_gene_instances.offset_in_chunk_per_entry
    first_entry_per_chunk_per_gene = chunked_gene_instances.first_entry_per_chunk_per_gene
    UMIs_per_gene_per_sharp_metacell = context.UMIs_per_gene_per_sharp_metacell
    n_genes = size(UMIs_per_gene_per_sharp_metacell, 1)
    n_batch_sharp_metacells = length(batch_sharp_metacell_indices)

    parallel_loop_wo_rng(
        1:n_batch_sharp_metacells;
        name = "sum_module_total_UMIs_per_batch_sharp_metacell",
    ) do batch_position
        sharp_metacell_index = batch_sharp_metacell_indices[batch_position]
        module_total_UMIs_per_total_found_module =
            view(module_total_UMIs_per_total_found_module_per_batch_sharp_metacell, :, batch_position)
        fill!(module_total_UMIs_per_total_found_module, 0)
        did_overflow = false
        @inbounds for gene_index in 1:n_genes
            gene_UMIs = UMIs_per_gene_per_sharp_metacell[gene_index, sharp_metacell_index]
            if gene_UMIs > 0
                for chunk_index in 1:(chunked_gene_instances.n_chunks)
                    instance_before_chunk = first(chunk_instances(chunked_gene_instances, chunk_index)) - 1
                    first_entry = first_entry_per_chunk_per_gene[chunk_index, gene_index]
                    last_entry = first_entry_per_chunk_per_gene[chunk_index + 1, gene_index] - 1
                    for entry_position in first_entry:last_entry
                        total_found_module_index = instance_before_chunk + offset_in_chunk_per_entry[entry_position] + 1
                        module_total_UMIs = module_total_UMIs_per_total_found_module[total_found_module_index]
                        new_module_total_UMIs = module_total_UMIs + gene_UMIs
                        is_overflow = new_module_total_UMIs < module_total_UMIs
                        did_overflow |= is_overflow
                        module_total_UMIs_per_total_found_module[total_found_module_index] =
                            ifelse(is_overflow, typemax(UInt32), new_module_total_UMIs)
                    end
                end
            end
        end
        if did_overflow
            error("the UMIs of a found module overflow UInt32\nin the sharp metacell: $(sharp_metacell_index)")
        end
        return nothing
    end

    return nothing
end

# Test each cell of the metacells of a batch, in one sweep over them in storage order, against the module instance UMIs
# of its metacell (see `compute_outlier_certificates!`). Subtract each outlier from its metacell's UMIs per gene.
function test_batch_cells!(
    context::OutlierCertificatesContext;
    module_total_UMIs_per_total_found_module_per_batch_sharp_metacell::AbstractMatrix{UInt32},
    cells_of_sharp_metacells::AbstractVector{<:AbstractVector{<:Integer}},
    block_index_per_sharp_metacell::AbstractVector{<:Integer},
    batch_sharp_metacell_indices::AbstractVector{<:Integer},
    is_modules_z_score_outlier_per_cell::AbstractVector{Bool},
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
    total_UMIs_per_cell::AbstractVector{<:Integer},
    min_outlier_fold::AbstractFloat,
    min_foreign_outlier_fold::AbstractFloat,
    outlier_UMIs_regularization::AbstractFloat,
    outlier_min_significant_UMIs::Integer,
    n_cells::Integer,
)::Nothing
    @assert UMIs_per_gene_per_cell isa AbstractSparseMatrixCSC
    chunked_gene_instances = context.chunked_gene_instances
    block_index_per_total_found_module = context.prev_total_modules.block_index_per_total_found_module
    total_UMIs_per_sharp_metacell = context.total_UMIs_per_sharp_metacell
    total_found_module_index_per_cell = context.total_found_module_index_per_cell
    expected_UMIs_per_cell = context.expected_UMIs_per_cell
    actual_UMIs_per_cell = context.actual_UMIs_per_cell
    actual_UMIs_per_chunk_instance_per_worker = context.actual_UMIs_per_chunk_instance_per_worker

    regularization = Float64(outlier_UMIs_regularization)
    native_min_fold_ratio = exp2(Float64(min_outlier_fold))
    foreign_min_fold_ratio = exp2(Float64(min_foreign_outlier_fold))

    batch_position_per_cell = zeros(UInt32, n_cells)
    for (batch_position, sharp_metacell_index) in enumerate(batch_sharp_metacell_indices)
        batch_position_per_cell[cells_of_sharp_metacells[sharp_metacell_index]] .= batch_position
    end
    indices_of_batch_cells = indices_of_positive_entries(batch_position_per_cell)
    n_batch_cells = length(indices_of_batch_cells)

    parallel_foreach_column_wo_rng(
        UMIs_per_gene_per_cell;
        columns = indices_of_batch_cells,
        name = "compute_outlier_certificates",
        progress = DebugProgress(n_batch_cells; group = :mcs_loops, desc = "outlier_certificates"),
        progress_chunk = 100,
    ) do position, cell_index, UMIs_per_gene
        worker_id = current_worker_id(position, n_batch_cells)
        actual_UMIs_per_chunk_instance = actual_UMIs_per_chunk_instance_per_worker[worker_id]
        batch_position = batch_position_per_cell[cell_index]
        sharp_metacell_index = batch_sharp_metacell_indices[batch_position]
        @views module_total_UMIs_per_total_found_module =
            module_total_UMIs_per_total_found_module_per_batch_sharp_metacell[:, batch_position]
        metacell_block_index = block_index_per_sharp_metacell[sharp_metacell_index]

        cell_total_UMIs = total_UMIs_per_cell[cell_index]
        punctuated_total_UMIs = total_UMIs_per_sharp_metacell[sharp_metacell_index] - cell_total_UMIs
        @assert punctuated_total_UMIs > 0
        cell_fraction_of_punctuated = cell_total_UMIs / punctuated_total_UMIs

        cell_gene_index_per_stored = SparseArrays.nonzeroinds(UMIs_per_gene)
        cell_UMIs_per_stored = nonzeros(UMIs_per_gene)

        certificate_total_found_module_index = 0
        certificate_fold = 0.0
        certificate_expected_UMIs = 0.0f0
        certificate_actual_UMIs = UInt32(0)

        @inbounds for chunk_index in 1:(chunked_gene_instances.n_chunks)
            add_chunk_instance_UMIs!(
                actual_UMIs_per_chunk_instance,
                chunked_gene_instances;
                chunk_index,
                gene_index_per_stored = cell_gene_index_per_stored,
                UMIs_per_stored = cell_UMIs_per_stored,
            )

            # Punctuated fold (in either direction) per instance of the chunk, including the ones the cell has no UMIs
            # of.
            total_found_module_indices = chunk_instances(chunked_gene_instances, chunk_index)
            instance_before_chunk = first(total_found_module_indices) - 1
            for total_found_module_index in total_found_module_indices
                chunk_position = total_found_module_index - instance_before_chunk
                actual_UMIs = actual_UMIs_per_chunk_instance[chunk_position]
                actual_UMIs_per_chunk_instance[chunk_position] = 0
                punctuated_module_UMIs =
                    module_total_UMIs_per_total_found_module[total_found_module_index] - actual_UMIs
                expected_UMIs = punctuated_module_UMIs * cell_fraction_of_punctuated
                min_fold_ratio = ifelse(
                    metacell_block_index == block_index_per_total_found_module[total_found_module_index],
                    native_min_fold_ratio,
                    foreign_min_fold_ratio,
                )
                if is_outlier_fold(
                    actual_UMIs,
                    expected_UMIs,
                    min_fold_ratio,
                    regularization,
                    outlier_min_significant_UMIs,
                )
                    fold = outlier_fold(; actual_UMIs, expected_UMIs, outlier_UMIs_regularization = regularization)
                    if fold > certificate_fold
                        certificate_total_found_module_index = total_found_module_index
                        certificate_fold = fold
                        certificate_expected_UMIs = Float32(expected_UMIs)
                        certificate_actual_UMIs = actual_UMIs
                    end
                end
            end
        end

        total_found_module_index_per_cell[cell_index] = certificate_total_found_module_index
        expected_UMIs_per_cell[cell_index] = certificate_expected_UMIs
        actual_UMIs_per_cell[cell_index] = certificate_actual_UMIs

        if certificate_total_found_module_index > 0 || is_modules_z_score_outlier_per_cell[cell_index]
            add_cell_UMIs_to_sharp_metacell!(
                context,
                sharp_metacell_index,
                cell_gene_index_per_stored,
                cell_UMIs_per_stored;
                is_subtracted = true,
            )
        end
        return nothing
    end

    return nothing
end

# The outlier certificates of the cells of the `cells_of_sharp_metacells`, all of whose metacells were tested by
# `compute_outlier_certificates!` with the `context`. A cell with a fold certificate is an outlier. So is a cell in
# `is_modules_z_score_outlier_per_cell`, which has no module certificate unless a module also flagged it. A metacell
# whose cells are all outliers keeps none of them, so it is dissolved.
function collect_outlier_certificates(
    context::OutlierCertificatesContext;
    cells_of_sharp_metacells::AbstractVector{<:AbstractVector{<:Integer}},
    is_modules_z_score_outlier_per_cell::AbstractVector{Bool},
    n_cells::Integer,
)::OutlierCertificates
    prev_total_modules = context.prev_total_modules

    # The "not an outlier" defaults, for the cells that aren't.
    is_outlier_per_cell = falses(n_cells)
    is_fold_outlier_per_cell = falses(n_cells)
    in_metacell_index_per_cell = zeros(Int, n_cells)
    by_prev_block_name_per_cell = fill("", n_cells)
    by_prev_module_name_per_cell = fill("", n_cells)
    expected_UMIs_per_cell = zeros(Float32, n_cells)
    actual_UMIs_per_cell = zeros(UInt32, n_cells)

    for (sharp_metacell_index, cell_indices) in enumerate(cells_of_sharp_metacells)
        for cell_index in cell_indices
            total_found_module_index = context.total_found_module_index_per_cell[cell_index]
            if total_found_module_index > 0
                is_fold_outlier_per_cell[cell_index] = true
                by_prev_block_name_per_cell[cell_index] =
                    prev_total_modules.block_name_per_total_found_module[total_found_module_index]
                by_prev_module_name_per_cell[cell_index] =
                    prev_total_modules.module_name_per_total_found_module[total_found_module_index]
                expected_UMIs_per_cell[cell_index] = context.expected_UMIs_per_cell[cell_index]
                actual_UMIs_per_cell[cell_index] = context.actual_UMIs_per_cell[cell_index]
            end
            if total_found_module_index > 0 || is_modules_z_score_outlier_per_cell[cell_index]
                is_outlier_per_cell[cell_index] = true
                in_metacell_index_per_cell[cell_index] = sharp_metacell_index
            end
        end
    end

    n_outlier_cells = sum(is_outlier_per_cell)
    n_grouped_cells = sum(length(cell_indices) for cell_indices in cells_of_sharp_metacells; init = 0)
    n_fold_only_outlier_cells =
        sum(is_outlier_per_cell .& is_fold_outlier_per_cell .& .!is_modules_z_score_outlier_per_cell)
    n_z_score_only_outlier_cells =
        sum(is_outlier_per_cell .& .!is_fold_outlier_per_cell .& is_modules_z_score_outlier_per_cell)
    n_both_outlier_cells = sum(is_outlier_per_cell .& is_fold_outlier_per_cell .& is_modules_z_score_outlier_per_cell)
    @debug (
        "Outlier cells: $(n_outlier_cells)" *
        " ($(percent(n_outlier_cells, n_grouped_cells)) of grouped, $(percent(n_outlier_cells, n_cells)) of all)" *
        " By fold only: $(n_fold_only_outlier_cells) By modules z score only: $(n_z_score_only_outlier_cells)" *
        " By both: $(n_both_outlier_cells)"
    ) _group = :mcs_results

    return OutlierCertificates(
        is_outlier_per_cell,
        in_metacell_index_per_cell,
        by_prev_block_name_per_cell,
        by_prev_module_name_per_cell,
        expected_UMIs_per_cell,
        actual_UMIs_per_cell,
    )
end

# Whether a cell's actual UMIs of a module instance flag it as an outlier, relative to its expected UMIs. The fold is
# absolute. It counts only if the actual plus the expected UMIs are at least `outlier_min_significant_UMIs`. A counted
# fold flags the cell if it exceeds `log2(min_fold_ratio)`. The test compares the regularized UMIs without a `log2`, so
# it gives the same result inside and outside `@turbo`. The types are `Real` because `@turbo` calls this with SIMD
# vectors.
@inline function is_outlier_fold(
    actual_UMIs::Real,
    expected_UMIs::Real,
    min_fold_ratio::Real,
    outlier_UMIs_regularization::Real,
    outlier_min_significant_UMIs::Real,
)::Real
    regularized_actual_UMIs = Float64(actual_UMIs) + Float64(outlier_UMIs_regularization)
    regularized_expected_UMIs = Float64(expected_UMIs) + Float64(outlier_UMIs_regularization)
    return (Float64(actual_UMIs) + Float64(expected_UMIs) >= Float64(outlier_min_significant_UMIs)) & (
        (regularized_actual_UMIs > min_fold_ratio * regularized_expected_UMIs) |
        (regularized_expected_UMIs > min_fold_ratio * regularized_actual_UMIs)
    )
end

# The absolute fold of a cell's actual UMIs of a module instance relative to its expected UMIs.
function outlier_fold(; actual_UMIs::Real, expected_UMIs::Real, outlier_UMIs_regularization::AbstractFloat)::Float64
    return abs(log2((actual_UMIs + outlier_UMIs_regularization) / (expected_UMIs + outlier_UMIs_regularization)))
end

# Eject the outlier cells from the sharp metacells. Ejecting the outliers can drop a metacell below
# `min_cells_in_metacell` cells; such a metacell is dissolved, all its cells (outliers included) are relocated to the
# nearest surviving metacell of its block (or are left with no metacell if none survives), and the outliers are detected
# again - so a cell relocated into a metacell it does not fit is caught. This repeats until no metacell is dissolved.
# Mutates `cells_of_sharp_metacells` (and the
# parallel `block_index_per_sharp_metacell`) into the final metacells. Returns the certificates of the cells ejected
# from them, and the UMIs per gene per final metacell.
function eject_outliers!(;
    cells_of_sharp_metacells::Vector{Vector{Int}},
    block_index_per_sharp_metacell::Vector{Int},
    min_cells_in_metacell::Integer,
    min_outlier_fold::AbstractFloat,
    min_foreign_outlier_fold::AbstractFloat,
    outlier_UMIs_regularization::AbstractFloat,
    outlier_min_significant_UMIs::Integer,
    max_modules_z_score::AbstractFloat,
    block_cell_indices_per_block::AbstractVector{<:AbstractVector{<:Integer}},
    block_position_per_cell::AbstractVector{<:Integer},
    z_score_per_found_module_per_block_cell_per_block::AbstractVector{<:AbstractMatrix{<:AbstractFloat}},
    is_found_per_module_per_block::AbstractMatrix{Bool},
    scoring::FoundModulesScoring,
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
    total_UMIs_per_cell::AbstractVector{<:Integer},
    name_per_block::AbstractVector{<:AbstractString},
    name_per_module::AbstractVector{<:AbstractString},
    n_cells::Integer,
    n_genes::Integer,
    n_blocks::Integer,
)::Tuple{OutlierCertificates, AbstractMatrix{UInt32}}
    outlier_certificates_context = new_outlier_certificates_context(;
        is_found_per_module_per_block,
        module_index_per_gene_per_block = scoring.module_index_per_gene_per_block,
        name_per_block,
        name_per_module,
        n_sharp_metacells = length(cells_of_sharp_metacells),
        n_cells,
        n_genes,
    )

    # The first pass tests all the metacells, so it sums the UMIs per gene of all of them.
    sum_UMIs_per_gene_per_sharp_metacell!(
        outlier_certificates_context;
        cells_of_sharp_metacells,
        sharp_metacell_indices = 1:length(cells_of_sharp_metacells),
        UMIs_per_gene_per_cell,
    )

    # The first pass tests all the metacells. Dissolving changes only the metacells of the blocks with a dissolved
    # metacell, so each later pass tests only those.
    tested_sharp_metacell_indices = collect(1:length(cells_of_sharp_metacells))
    while true
        is_modules_z_score_outlier_per_cell = compute_is_modules_z_score_outlier_per_cell(;
            cells_of_sharp_metacells,
            block_index_per_sharp_metacell,
            block_position_per_cell,
            z_score_per_found_module_per_block_cell_per_block,
            max_modules_z_score,
            n_cells,
        )
        compute_outlier_certificates!(
            outlier_certificates_context;
            cells_of_sharp_metacells,
            block_index_per_sharp_metacell,
            sharp_metacell_indices = tested_sharp_metacell_indices,
            is_modules_z_score_outlier_per_cell,
            UMIs_per_gene_per_cell,
            total_UMIs_per_cell,
            min_outlier_fold,
            min_foreign_outlier_fold,
            outlier_UMIs_regularization,
            outlier_min_significant_UMIs,
        )
        outlier_certificates = collect_outlier_certificates(
            outlier_certificates_context;
            cells_of_sharp_metacells,
            is_modules_z_score_outlier_per_cell,
            n_cells,
        )
        is_outlier_per_cell = outlier_certificates.is_outlier_per_cell

        is_dissolved_per_sharp_metacell = pick_dissolved_metacells(;
            cells_of_sharp_metacells,
            block_index_per_sharp_metacell,
            is_outlier_per_cell,
            min_cells_in_metacell,
            n_blocks,
        )

        if !any(is_dissolved_per_sharp_metacell)
            n_ejected_cells = 0
            for (sharp_metacell_index, cell_indices) in enumerate(cells_of_sharp_metacells)
                kept_cell_indices = filter(cell_index -> !is_outlier_per_cell[cell_index], cell_indices)
                n_ejected_cells += length(cell_indices) - length(kept_cell_indices)
                cells_of_sharp_metacells[sharp_metacell_index] = kept_cell_indices
            end
            @debug (
                "Ejected outlier cells: $(n_ejected_cells)" *
                " Remaining metacells: $(length(cells_of_sharp_metacells))"
            ) _group = :mcs_results
            return outlier_certificates,
            view(outlier_certificates_context.UMIs_per_gene_per_sharp_metacell, :, 1:length(cells_of_sharp_metacells))
        end

        has_dissolved_per_block = falses(n_blocks)  # UNTESTED
        has_dissolved_per_block[block_index_per_sharp_metacell[is_dissolved_per_sharp_metacell]] .= true  # UNTESTED
        forget_dissolved_metacells!(outlier_certificates_context, is_dissolved_per_sharp_metacell)  # UNTESTED
        relocate_dissolved_metacell_cells!(;  # UNTESTED
            cells_of_sharp_metacells,
            block_index_per_sharp_metacell,
            is_dissolved_per_sharp_metacell,
            is_outlier_per_cell,
            block_cell_indices_per_block,
            z_score_per_found_module_per_block_cell_per_block,
            n_cells,
            n_blocks,
        )
        tested_sharp_metacell_indices =  # UNTESTED
            findall(block_index -> has_dissolved_per_block[block_index], block_index_per_sharp_metacell)  # UNTESTED

        # The outliers of the tested metacells were subtracted, and some of them gained cells.
        sum_UMIs_per_gene_per_sharp_metacell!(  # UNTESTED
            outlier_certificates_context;
            cells_of_sharp_metacells,
            sharp_metacell_indices = tested_sharp_metacell_indices,
            UMIs_per_gene_per_cell,
        )
    end
end

# The position of each cell among its block's cells (0 for cells with no block), and the z-scores and the UMIs of the
# found modules of each block, of the cells of the block (in the order of `block_cell_indices_per_block`). This is one
# sweep over the cells, in storage order.
function compute_z_score_and_module_UMIs_per_found_module_per_block_cell_per_block(;
    scoring::FoundModulesScoring,
    block_index_per_cell::AbstractVector{<:Integer},
    block_cell_indices_per_block::AbstractVector{<:AbstractVector{<:Integer}},
    UMIs_per_gene_per_cell::AbstractMatrix{<:Integer},
    total_UMIs_per_cell::AbstractVector{<:Integer},
)::Tuple{Vector{Int}, Vector{Matrix{Float32}}, Vector{Matrix{UInt32}}}
    @assert UMIs_per_gene_per_cell isa AbstractSparseMatrixCSC
    n_cells = length(block_index_per_cell)
    block_position_per_cell = zeros(Int, n_cells)
    for block_cell_indices in block_cell_indices_per_block
        for (block_cell_position, cell_index) in enumerate(block_cell_indices)
            block_position_per_cell[cell_index] = block_cell_position
        end
    end

    n_found_modules_per_block = length.(scoring.found_module_indices_per_block)
    n_cells_per_block = length.(block_cell_indices_per_block)
    z_score_per_found_module_per_block_cell_per_block = Matrix{Float32}[
        Matrix{Float32}(undef, n_found_modules, n_block_cells) for
        (n_found_modules, n_block_cells) in zip(n_found_modules_per_block, n_cells_per_block)
    ]
    module_UMIs_per_found_module_per_block_cell_per_block = Matrix{UInt32}[
        Matrix{UInt32}(undef, n_found_modules, n_block_cells) for
        (n_found_modules, n_block_cells) in zip(n_found_modules_per_block, n_cells_per_block)
    ]

    indices_of_swept_cells = indices_of_positive_entries(block_index_per_cell)
    n_swept_cells = length(indices_of_swept_cells)
    parallel_foreach_column_wo_rng(
        UMIs_per_gene_per_cell;
        columns = indices_of_swept_cells,
        name = "z_score_and_module_UMIs_per_found_module_per_block_cell_per_block",
        progress = DebugProgress(
            n_swept_cells;
            group = :mcs_loops,
            desc = "z_score_and_module_UMIs_per_found_module_per_block_cell_per_block",
        ),
        progress_chunk = 100,
    ) do _, cell_index, UMIs_per_gene
        block_index = block_index_per_cell[cell_index]
        block_cell_position = block_position_per_cell[cell_index]
        @views compute_cell_z_score_per_found_module!(
            z_score_per_found_module_per_block_cell_per_block[block_index][:, block_cell_position],
            module_UMIs_per_found_module_per_block_cell_per_block[block_index][:, block_cell_position],
            scoring;
            block_index,
            gene_index_per_stored = SparseArrays.nonzeroinds(UMIs_per_gene),
            UMIs_per_stored = nonzeros(UMIs_per_gene),
            total_UMIs = total_UMIs_per_cell[cell_index],
        )
        return nothing
    end

    return block_position_per_cell,
    z_score_per_found_module_per_block_cell_per_block,
    module_UMIs_per_found_module_per_block_cell_per_block
end

# The cells whose punctuated modules z score in their sharp metacell (see
# `compute_punctuated_distance_z_score_per_point!`) is above `max_modules_z_score`, in the found modules of the
# metacell's block.
function compute_is_modules_z_score_outlier_per_cell(;
    cells_of_sharp_metacells::AbstractVector{<:AbstractVector{<:Integer}},
    block_index_per_sharp_metacell::AbstractVector{<:Integer},
    block_position_per_cell::AbstractVector{<:Integer},
    z_score_per_found_module_per_block_cell_per_block::AbstractVector{<:AbstractMatrix{Float32}},
    max_modules_z_score::AbstractFloat,
    n_cells::Integer,
)::Vector{Bool}
    is_modules_z_score_outlier_per_cell = zeros(Bool, n_cells)
    n_sharp_metacells = length(cells_of_sharp_metacells)
    n_cells_per_sharp_metacell = length.(cells_of_sharp_metacells)

    max_n_found_modules = maximum(size.(z_score_per_found_module_per_block_cell_per_block, 1); init = 0)
    max_n_metacell_cells = maximum(n_cells_per_sharp_metacell; init = 0)
    n_workers = max_worker_id(n_sharp_metacells)
    punctuated_distance_buffers_per_worker = AnalyzeModules.PunctuatedDistanceBuffers[
        AnalyzeModules.PunctuatedDistanceBuffers(;
            max_n_dims = max_n_found_modules,
            max_n_points = max_n_metacell_cells,
        ) for _ in 1:n_workers
    ]
    modules_z_score_per_max_metacell_cell_per_worker =
        undef_vectors_per_worker(Float32, max_n_metacell_cells, n_workers)

    parallel_loop_wo_rng(
        1:n_sharp_metacells;
        weights = n_cells_per_sharp_metacell .^ 2,
        name = "is_modules_z_score_outlier_per_cell",
    ) do sharp_metacell_index
        worker_id = current_worker_id(sharp_metacell_index, n_sharp_metacells)
        cell_indices = cells_of_sharp_metacells[sharp_metacell_index]
        z_score_per_found_module_per_block_cell =
            z_score_per_found_module_per_block_cell_per_block[block_index_per_sharp_metacell[sharp_metacell_index]]
        @views modules_z_score_per_metacell_cell =
            modules_z_score_per_max_metacell_cell_per_worker[worker_id][1:length(cell_indices)]
        compute_punctuated_distance_z_score_per_point!(
            modules_z_score_per_metacell_cell,
            z_score_per_found_module_per_block_cell,
            view(block_position_per_cell, cell_indices);
            buffers = punctuated_distance_buffers_per_worker[worker_id],
        )
        for (metacell_cell_position, cell_index) in enumerate(cell_indices)
            if modules_z_score_per_metacell_cell[metacell_cell_position] > max_modules_z_score
                is_modules_z_score_outlier_per_cell[cell_index] = true  # UNTESTED
            end
        end
        return nothing
    end

    return is_modules_z_score_outlier_per_cell
end

# The metacells to dissolve: those left with fewer than `min_cells_in_metacell` cells once their outliers are ejected. A
# block's last metacell is never dissolved - there would be nowhere to relocate its cells to - so if all the metacells
# of a block would be dissolved, the one that keeps the most cells survives to absorb the rest. If it keeps no cells,
# it is dissolved too.
function pick_dissolved_metacells(;
    cells_of_sharp_metacells::AbstractVector{<:AbstractVector{<:Integer}},
    block_index_per_sharp_metacell::AbstractVector{<:Integer},
    is_outlier_per_cell::Union{AbstractVector{Bool}, BitVector},
    min_cells_in_metacell::Integer,
    n_blocks::Integer,
)::BitVector
    n_kept_cells_per_sharp_metacell = Int[
        count(cell_index -> !is_outlier_per_cell[cell_index], cell_indices) for cell_indices in cells_of_sharp_metacells
    ]
    is_dissolved_per_sharp_metacell = BitVector(n_kept_cells_per_sharp_metacell .< min_cells_in_metacell)

    sharp_metacell_indices_per_block = Vector{Int}[Int[] for _ in 1:n_blocks]
    for (sharp_metacell_index, block_index) in enumerate(block_index_per_sharp_metacell)
        push!(sharp_metacell_indices_per_block[block_index], sharp_metacell_index)
    end

    # When all the metacells of a block are dissolved, the largest gets one chance to absorb the others' cells. A
    # block's single metacell has nothing to absorb, so it is dissolved, and the block is left with no metacells. So is
    # a block whose metacells keep no cells, since none of them has a center to absorb the cells into.
    for sharp_metacell_indices in sharp_metacell_indices_per_block
        if length(sharp_metacell_indices) > 1 &&
           all(sharp_metacell_index -> is_dissolved_per_sharp_metacell[sharp_metacell_index], sharp_metacell_indices)
            surviving_sharp_metacell_index =
                sharp_metacell_indices[argmax(n_kept_cells_per_sharp_metacell[sharp_metacell_indices])]
            if n_kept_cells_per_sharp_metacell[surviving_sharp_metacell_index] > 0
                is_dissolved_per_sharp_metacell[surviving_sharp_metacell_index] = false
            end
        end
    end

    return is_dissolved_per_sharp_metacell
end

# Relocate all the cells of each dissolved metacell to the nearest surviving metacell of its block, in the
# environment-normalized module z-score space K-means clustered the block's cells in. The cells of each block, and their
# z-scores, are given. A surviving metacell's center is the mean z-score of the cells it keeps (its outliers are exactly
# the cells that do not belong in it, so they do not contribute), and it is updated as it absorbs cells. Compacts
# `cells_of_sharp_metacells` and the parallel `block_index_per_sharp_metacell` to the surviving metacells.
function relocate_dissolved_metacell_cells!(;
    cells_of_sharp_metacells::Vector{Vector{Int}},
    block_index_per_sharp_metacell::Vector{Int},
    is_dissolved_per_sharp_metacell::BitVector,
    is_outlier_per_cell::Union{AbstractVector{Bool}, BitVector},
    block_cell_indices_per_block::AbstractVector{<:AbstractVector{<:Integer}},
    z_score_per_found_module_per_block_cell_per_block::AbstractVector{<:AbstractMatrix{<:AbstractFloat}},
    n_cells::Integer,
    n_blocks::Integer,
)::Nothing
    n_sharp_metacells = length(cells_of_sharp_metacells)

    sharp_metacell_index_per_cell = zeros(Int, n_cells)
    for (sharp_metacell_index, cell_indices) in enumerate(cells_of_sharp_metacells)
        sharp_metacell_index_per_cell[cell_indices] .= sharp_metacell_index
    end

    sharp_metacell_indices_per_block = Vector{Int}[Int[] for _ in 1:n_blocks]
    for (sharp_metacell_index, block_index) in enumerate(block_index_per_sharp_metacell)
        push!(sharp_metacell_indices_per_block[block_index], sharp_metacell_index)
    end
    has_dissolved_per_block = Bool[
        any(sharp_metacell_index -> is_dissolved_per_sharp_metacell[sharp_metacell_index], sharp_metacell_indices)
        for sharp_metacell_indices in sharp_metacell_indices_per_block
    ]

    weight_per_block = Int[
        has_dissolved_per_block[block_index] ? length(block_cell_indices_per_block[block_index]) : 0 for
        block_index in 1:n_blocks
    ]

    # Parallel over the blocks that dissolved a metacell (each writes only its own cells, so the shared
    # `sharp_metacell_index_per_cell` is not contended).
    parallel_loop_wo_rng(
        1:n_blocks;
        weights = weight_per_block,
        name = "relocate_dissolved_metacell_cells",
        progress = DebugProgress(sum(weight_per_block); group = :mcs_loops, desc = "relocate_dissolved_metacell_cells"),
    ) do block_index
        if !has_dissolved_per_block[block_index]
            return nothing
        end

        block_cell_indices = block_cell_indices_per_block[block_index]
        z_score_per_found_module_per_block_cell = z_score_per_found_module_per_block_cell_per_block[block_index]

        # The block's metacells, as clusters of its cells - `relocate_dissolved_points!` works in the block's local
        # numbering, so map back to the global metacell indices when writing the results.
        sharp_metacell_indices = sharp_metacell_indices_per_block[block_index]
        if all(sharp_metacell_index -> is_dissolved_per_sharp_metacell[sharp_metacell_index], sharp_metacell_indices)
            sharp_metacell_index_per_cell[block_cell_indices] .= 0  # No metacell survived to take the block's cells.
            return nothing
        end

        local_index_per_sharp_metacell = Dict(
            sharp_metacell_index => local_index for
            (local_index, sharp_metacell_index) in enumerate(sharp_metacell_indices)
        )
        local_index_per_block_cell = Int[
            local_index_per_sharp_metacell[sharp_metacell_index_per_cell[cell_index]] for
            cell_index in block_cell_indices
        ]

        relocate_dissolved_points!(;
            cluster_index_per_point = local_index_per_block_cell,
            value_per_dim_per_point = z_score_per_found_module_per_block_cell,
            is_dissolved_per_cluster = is_dissolved_per_sharp_metacell[sharp_metacell_indices],
            is_center_per_point = Bool[!is_outlier_per_cell[cell_index] for cell_index in block_cell_indices],
        )

        for (block_cell_position, cell_index) in enumerate(block_cell_indices)
            sharp_metacell_index_per_cell[cell_index] =
                sharp_metacell_indices[local_index_per_block_cell[block_cell_position]]
        end
        return nothing
    end

    # Compact the metacells, keeping the cells of each in ascending order.
    new_sharp_metacell_index_per_sharp_metacell = zeros(Int, n_sharp_metacells)
    n_new_sharp_metacells = 0
    for sharp_metacell_index in 1:n_sharp_metacells
        if !is_dissolved_per_sharp_metacell[sharp_metacell_index]
            n_new_sharp_metacells += 1
            new_sharp_metacell_index_per_sharp_metacell[sharp_metacell_index] = n_new_sharp_metacells
        end
    end

    cells_of_new_sharp_metacells = Vector{Int}[Int[] for _ in 1:n_new_sharp_metacells]
    for cell_index in 1:n_cells
        sharp_metacell_index = sharp_metacell_index_per_cell[cell_index]
        if sharp_metacell_index > 0
            push!(
                cells_of_new_sharp_metacells[new_sharp_metacell_index_per_sharp_metacell[sharp_metacell_index]],
                cell_index,
            )
        end
    end
    block_index_per_new_sharp_metacell = block_index_per_sharp_metacell[.!is_dissolved_per_sharp_metacell]

    resize!(cells_of_sharp_metacells, n_new_sharp_metacells)
    cells_of_sharp_metacells .= cells_of_new_sharp_metacells
    resize!(block_index_per_sharp_metacell, n_new_sharp_metacells)
    block_index_per_sharp_metacell .= block_index_per_new_sharp_metacell

    @debug (
        "Dissolved metacells: $(n_sharp_metacells - n_new_sharp_metacells)" *
        " Remaining metacells: $(n_new_sharp_metacells)"
    ) _group = :mcs_results
    return nothing
end

# New vectors of the position of the gene of each of `n_entries` entries among the pertinent markers of the cell's
# block, and of its UMIs. Their entries are undefined until written.
function new_entries_vectors(n_entries::Integer, ::Type{T})::Tuple{Vector{UInt16}, Vector{T}} where {T <: Integer}
    return (Vector{UInt16}(undef, n_entries), Vector{T}(undef, n_entries))
end

# Fill the fixed values of the cell at the `row` of a block, `log2(marker_UMIs / cell_total + reg)` per pertinent
# marker, from the cell's `entries` of the UMIs of its pertinent markers.
@inline function fill_cell_fixed_values!(
    fixed_per_row_per_pertinent_marker::AbstractMatrix{Float32},
    row::Integer;
    cell_total::Integer,
    entries::AbstractUnitRange{<:Integer},
    pertinent_marker_position_per_entry::AbstractVector{<:Integer},
    UMIs_per_entry::AbstractVector{<:Integer},
    n_pertinent_markers::Integer,
    regularization::Float32,
)::Nothing
    fixed_of_no_UMIs = Float32(regularized_log_fraction(0, cell_total, regularization))
    @inbounds for pertinent_marker_position in 1:n_pertinent_markers
        fixed_per_row_per_pertinent_marker[row, pertinent_marker_position] = fixed_of_no_UMIs
    end
    @inbounds for entry_index in entries
        fixed_per_row_per_pertinent_marker[row, Int(pertinent_marker_position_per_entry[entry_index])] =
            regularized_log_fraction(Int(UMIs_per_entry[entry_index]), cell_total, regularization)
    end
    return nothing
end

# Fill the fixed values of the cells of a walkable block, in the order of their rows, from their walkable entries.
function fill_walkable_block_fixed_values!(
    fixed_per_row_per_pertinent_marker::AbstractMatrix{Float32};
    block_cell_indices::AbstractVector{<:Integer},
    block_runs::BlockRuns,
    first_entry_per_row::AbstractVector{<:Integer},
    pertinent_marker_position_per_entry::AbstractVector{<:Integer},
    UMIs_per_entry::AbstractVector{<:Integer},
    total_UMIs_per_cell::AbstractVector{<:Integer},
    n_pertinent_markers::Integer,
    regularization::Float32,
)::Nothing
    for (row, block_cell_position) in enumerate(block_runs.block_cell_position_per_row)
        fill_cell_fixed_values!(
            fixed_per_row_per_pertinent_marker,
            row;
            cell_total = Int(total_UMIs_per_cell[block_cell_indices[block_cell_position]]),
            entries = first_entry_per_row[row]:(first_entry_per_row[row + 1] - 1),
            pertinent_marker_position_per_entry,
            UMIs_per_entry,
            n_pertinent_markers,
            regularization,
        )
    end
    return nothing
end

# The prev block holding most of the cells of a block with these `block_runs` (the first of these), or 0 if none of its
# cells has a prev block.
function main_prev_block_index(
    block_runs::BlockRuns,
    block_cell_indices::AbstractVector{<:Integer},
    prev_block_index_per_cell::AbstractVector{<:Integer},
)::Int
    main_prev_block = 0
    max_n_run_cells = 0
    first_run_cell_per_run = block_runs.first_run_cell_per_run
    for run_index in 1:(length(first_run_cell_per_run) - 1)
        n_run_cells = first_run_cell_per_run[run_index + 1] - first_run_cell_per_run[run_index]
        if n_run_cells > max_n_run_cells
            max_n_run_cells = n_run_cells
            block_cell_position = block_runs.block_cell_position_per_row[first_run_cell_per_run[run_index]]
            main_prev_block = Int(prev_block_index_per_cell[block_cell_indices[block_cell_position]])
        end
    end
    return main_prev_block
end

# Fill the baseline grouped correlations of each prev block. A prev block has one group per block whose cells are in its
# neighborhood, in block order, and a group's points are these cells, in the block's cell order. Each block's values are
# computed once per (cell, pertinent marker) and fill all the block's groups. The fixed side is the cell's
# `log2(marker_UMIs / total_UMIs + reg)`. The variable side is the punctuated baseline metacell's
# `log2((baseline_metacell_marker_UMIs - cell_marker_UMIs) / (baseline_metacell_total - cell_total) + reg)`, and the
# cell is inactive when it has no baseline metacell or the punctuated total isn't positive. The baseline metacells
# encode Phase 1's choice of K per block.
#
# One sweep over the cells of the filled blocks, in storage order, keeps the UMIs of each cell's pertinent markers in
# the all entries vectors, and adds them to the sums of its baseline metacell. Then each block fills its groups from its
# cells' entries, and the cells of each walkable block copy theirs to the walkable entries vectors: the blocks in the
# order of their `walkable_position_per_walk_position`, and the cells of each in its cell order.
#
# Returns the first entry of each cell of each walkable block in the walkable entries (and one past the last entry of
# its last cell), and their vectors of the pertinent marker positions and of the UMIs.
function fill_grouped_correlations!(;
    grouped_per_prev_block::AbstractVector{GroupedSeriesCorrelations},
    group_index_per_block_per_prev_block::AbstractMatrix{<:Integer},
    block_cell_indices_per_block::AbstractVector{<:AbstractVector{<:Integer}},
    prev_block_index_per_cell::AbstractVector{<:Integer},
    is_in_prev_neighborhood_per_other_prev_block_per_prev_block::Union{AbstractMatrix{Bool}, BitMatrix},
    pertinent_neighborhood_marker_gene_indices_per_prev_block::AbstractVector{<:AbstractVector{<:Integer}},
    walkable_block_indices::AbstractVector{<:Integer},
    walkable_position_per_walk_position::AbstractVector{<:Integer},
    gene_index_per_pertinent_marker_per_walkable_block::AbstractVector{<:AbstractVector{<:Integer}},
    pertinent_marker_position_per_series_per_prev_block_per_walkable_block::AbstractVector{Dict{Int, Vector{Int}}},
    block_runs_per_walkable_block::AbstractVector{BlockRuns},
    baseline_metacell_index_per_cell::AbstractVector{<:Integer},
    total_UMIs_per_baseline_metacell::AbstractVector{<:Integer},
    first_baseline_metacell_per_block::AbstractVector{<:Integer},
    UMIs_per_gene_per_cell::AbstractMatrix{T},
    total_UMIs_per_cell::AbstractVector{<:Integer},
    gene_fraction_regularization::AbstractFloat,
)::Tuple{Vector{Vector{Int}}, Vector{UInt16}, Vector{T}} where {T <: Integer}
    @assert UMIs_per_gene_per_cell isa AbstractSparseMatrixCSC
    n_genes, n_cells = size(UMIs_per_gene_per_cell)
    n_blocks = length(block_cell_indices_per_block)
    n_prev_blocks = length(grouped_per_prev_block)

    # The points of each (block, prev block) group are the block's cells whose own prev block is in the prev block's
    # neighborhood.
    n_cells_per_block_per_cell_prev_block = zeros(Int, n_blocks, n_prev_blocks)
    for (block_index, block_cell_indices) in enumerate(block_cell_indices_per_block)
        for cell_index in block_cell_indices
            prev_block_of_cell = prev_block_index_per_cell[cell_index]
            if prev_block_of_cell > 0
                n_cells_per_block_per_cell_prev_block[block_index, prev_block_of_cell] += 1
            end
        end
    end
    n_points_per_block_per_prev_block = zeros(Int, n_blocks, n_prev_blocks)
    for prev_block_index in 1:n_prev_blocks
        @views n_points_per_block = n_points_per_block_per_prev_block[:, prev_block_index]
        for cell_prev_block_index in 1:n_prev_blocks
            if is_in_prev_neighborhood_per_other_prev_block_per_prev_block[cell_prev_block_index, prev_block_index]
                @views n_points_per_block .+= n_cells_per_block_per_cell_prev_block[:, cell_prev_block_index]
            end
        end
    end

    fill!(group_index_per_block_per_prev_block, 0)
    for prev_block_index in 1:n_prev_blocks
        n_groups = 0
        for block_index in 1:n_blocks
            if n_points_per_block_per_prev_block[block_index, prev_block_index] > 0
                n_groups += 1
                group_index_per_block_per_prev_block[block_index, prev_block_index] = n_groups
            end
        end
        grouped_per_prev_block[prev_block_index] = GroupedSeriesCorrelations(
            n_groups,
            length(pertinent_neighborhood_marker_gene_indices_per_prev_block[prev_block_index]),
        )
    end

    n_walkable_blocks = length(walkable_block_indices)
    walkable_position_per_block = zeros(Int, n_blocks)
    walkable_position_per_block[walkable_block_indices] .= 1:n_walkable_blocks

    filled_block_indices = Int[
        block_index for block_index in 1:n_blocks if any(>(0), view(n_points_per_block_per_prev_block, block_index, :))
    ]
    n_filled_blocks = length(filled_block_indices)
    n_cells_per_filled_block =
        Int[length(block_cell_indices_per_block[block_index]) for block_index in filled_block_indices]

    n_workers = max_worker_id(n_filled_blocks)
    is_prev_block_of_block_per_worker = BitVector[BitVector(undef, n_prev_blocks) for _ in 1:n_workers]
    is_affected_prev_block_per_worker = BitVector[BitVector(undef, n_prev_blocks) for _ in 1:n_workers]
    is_pertinent_marker_for_block_per_worker = BitVector[BitVector(undef, n_genes) for _ in 1:n_workers]
    pertinent_marker_position_per_gene_per_worker = Vector{Int}[zeros(Int, n_genes) for _ in 1:n_workers]
    # These grow to the largest block, before the block loop.
    UMIs_per_pertinent_marker_per_worker = Vector{UInt32}[UInt32[] for _ in 1:n_workers]
    is_active_per_row_per_worker = Vector{Bool}[Bool[] for _ in 1:n_workers]
    fixed_per_row_per_pertinent_marker_per_worker = Matrix{Float32}[Matrix{Float32}(undef, 0, 0) for _ in 1:n_workers]
    variable_per_row_per_pertinent_marker_per_worker =
        Matrix{Float32}[Matrix{Float32}(undef, 0, 0) for _ in 1:n_workers]
    group_sums_scratch_per_worker = GroupSumsScratch[GroupSumsScratch(0, 0) for _ in 1:n_workers]

    # The indirection of each filled block into the grouped correlations, and the UMIs of its pertinent markers in each
    # of its clusters.
    gene_index_per_pertinent_marker_per_filled_block = Vector{Vector{Int}}(undef, n_filled_blocks)
    pertinent_marker_position_per_series_per_prev_block_per_filled_block =
        Vector{Dict{Int, Vector{Int}}}(undef, n_filled_blocks)
    block_runs_per_filled_block = Vector{BlockRuns}(undef, n_filled_blocks)
    parallel_loop_wo_rng(
        1:n_filled_blocks;
        weights = n_cells_per_filled_block,
        name = "fill_grouped_correlations.indirection",
    ) do filled_position
        block_index = filled_block_indices[filled_position]
        walkable_position = walkable_position_per_block[block_index]
        if walkable_position > 0
            gene_index_per_pertinent_marker_per_filled_block[filled_position] =
                gene_index_per_pertinent_marker_per_walkable_block[walkable_position]
            pertinent_marker_position_per_series_per_prev_block_per_filled_block[filled_position] =
                pertinent_marker_position_per_series_per_prev_block_per_walkable_block[walkable_position]
            block_runs_per_filled_block[filled_position] = block_runs_per_walkable_block[walkable_position]
        else
            worker_id = current_worker_id(filled_position, n_filled_blocks)
            (
                _,
                gene_index_per_pertinent_marker_per_filled_block[filled_position],
                pertinent_marker_position_per_series_per_prev_block_per_filled_block[filled_position],
                block_runs_per_filled_block[filled_position],
            ) = compute_block_indirection(;
                block_cell_indices = block_cell_indices_per_block[block_index],
                prev_block_index_per_cell,
                is_in_prev_neighborhood_per_other_prev_block_per_prev_block,
                pertinent_neighborhood_marker_gene_indices_per_prev_block,
                is_prev_block_of_block = is_prev_block_of_block_per_worker[worker_id],
                is_affected_prev_block = is_affected_prev_block_per_worker[worker_id],
                is_pertinent_marker_for_block = is_pertinent_marker_for_block_per_worker[worker_id],
                pertinent_marker_position_per_gene = pertinent_marker_position_per_gene_per_worker[worker_id],
            )
        end
        return nothing
    end
    UMIs_per_pertinent_marker_per_cluster_per_filled_block = Matrix{UInt32}[
        zeros(
            UInt32,
            length(gene_index_per_pertinent_marker_per_filled_block[filled_position]),
            first_baseline_metacell_per_block[block_index + 1] - first_baseline_metacell_per_block[block_index],
        ) for (filled_position, block_index) in enumerate(filled_block_indices)
    ]

    # Each worker's scratch fits the largest block, so the block loop allocates nothing.
    max_n_block_cells = maximum(n_cells_per_filled_block; init = 0)
    max_n_pertinent_markers = maximum(length, gene_index_per_pertinent_marker_per_filled_block; init = 0)
    max_n_runs =
        maximum(block_runs -> length(block_runs.first_run_cell_per_run) - 1, block_runs_per_filled_block; init = 0)
    @assert max_n_pertinent_markers <= typemax(UInt16)
    for worker_id in 1:n_workers
        grown_scratch_vector!(UMIs_per_pertinent_marker_per_worker, worker_id, max_n_pertinent_markers)
        grown_scratch_vector!(is_active_per_row_per_worker, worker_id, max_n_block_cells)
        grown_scratch_matrix!(
            fixed_per_row_per_pertinent_marker_per_worker,
            worker_id,
            max_n_block_cells,
            max_n_pertinent_markers,
        )
        grown_scratch_matrix!(
            variable_per_row_per_pertinent_marker_per_worker,
            worker_id,
            max_n_block_cells,
            max_n_pertinent_markers,
        )
        grown_group_sums_scratch!(group_sums_scratch_per_worker, worker_id, max_n_pertinent_markers, max_n_runs)
    end

    # The all entries vectors hold the UMIs of the pertinent markers of the filled cells, which are at most their
    # stored entries.
    filled_cell_position_per_cell = zeros(UInt32, n_cells)
    indices_of_filled_cells, filled_block_position_per_filled_cell =
        batch_cells_of_blocks!(filled_cell_position_per_cell, view(block_cell_indices_per_block, filled_block_indices))
    n_filled_cells = length(indices_of_filled_cells)
    n_stored_entries =
        sum(cell_index -> length(nzrange(UMIs_per_gene_per_cell, cell_index)), indices_of_filled_cells; init = 0)
    max_column_entries =
        maximum(cell_index -> length(nzrange(UMIs_per_gene_per_cell, cell_index)), indices_of_filled_cells; init = 0)
    n_sweep_workers = max_worker_id(n_filled_cells)
    chunk_entries, n_chunks =
        column_entries_pool_chunks(; n_stored_entries, max_column_entries, n_workers = n_sweep_workers)
    lock_per_baseline_metacell = SpinLock[SpinLock() for _ in 1:length(total_UMIs_per_baseline_metacell)]

    all_pertinent_marker_position_per_entry, all_UMIs_per_entry = new_entries_vectors(chunk_entries * n_chunks, T)
    pool = ColumnEntriesPool{T}(;
        n_columns = n_filled_cells,
        n_stored_entries,
        max_column_entries,
        n_workers = n_sweep_workers,
        row_position_type = UInt16,
        row_position_per_entry = all_pertinent_marker_position_per_entry,
        value_per_entry = all_UMIs_per_entry,
    )

    # One sweep over the filled cells keeps the UMIs of the pertinent markers of each cell's block, and adds them to
    # the sums of the cell's baseline metacell, if it has one.
    sweep_column_entries_into_pool!(
        pool,
        UMIs_per_gene_per_cell;
        columns = indices_of_filled_cells,
        row_set_per_column_position = filled_block_position_per_filled_cell,
        rows_per_row_set = gene_index_per_pertinent_marker_per_filled_block,
        name = "fill_grouped_correlations.pertinent_markers",
    ) do filled_cell_position, cell_index, entries
        baseline_metacell_index = baseline_metacell_index_per_cell[cell_index]
        if baseline_metacell_index > 0
            filled_position = filled_block_position_per_filled_cell[filled_cell_position]
            block_index = filled_block_indices[filled_position]
            cluster_index = baseline_metacell_index - first_baseline_metacell_per_block[block_index] + 1
            UMIs_per_pertinent_marker_per_cluster =
                UMIs_per_pertinent_marker_per_cluster_per_filled_block[filled_position]
            baseline_metacell_lock = lock_per_baseline_metacell[baseline_metacell_index]
            lock(baseline_metacell_lock)
            try
                @inbounds for entry_index in entries
                    pertinent_marker_position = pool.row_position_per_entry[entry_index]
                    UMIs_per_pertinent_marker_per_cluster[pertinent_marker_position, cluster_index] +=
                        pool.value_per_entry[entry_index]
                end
            finally
                unlock(baseline_metacell_lock)
            end
        end
        return nothing
    end
    first_entry_per_filled_cell = pool.first_entry_per_column_position
    n_entries_per_filled_cell = pool.n_entries_per_column_position

    # The place of each cell of each walkable block in the walkable entries.
    first_entry_per_row_per_walkable_block = Vector{Vector{Int}}(undef, n_walkable_blocks)
    next_walkable_entry = 1
    for walkable_position in walkable_position_per_walk_position
        block_cell_indices = block_cell_indices_per_block[walkable_block_indices[walkable_position]]
        first_entry_per_row = Vector{Int}(undef, length(block_cell_indices) + 1)
        for (row, block_cell_position) in
            enumerate(block_runs_per_walkable_block[walkable_position].block_cell_position_per_row)
            filled_cell_position = filled_cell_position_per_cell[block_cell_indices[block_cell_position]]
            @assert filled_cell_position > 0
            first_entry_per_row[row] = next_walkable_entry
            next_walkable_entry += n_entries_per_filled_cell[filled_cell_position]
        end
        first_entry_per_row[end] = next_walkable_entry
        first_entry_per_row_per_walkable_block[walkable_position] = first_entry_per_row
    end

    regularization = Float32(gene_fraction_regularization)

    walkable_pertinent_marker_position_per_entry, walkable_UMIs_per_entry =
        new_entries_vectors(next_walkable_entry - 1, T)
    parallel_loop_wo_rng(
        1:n_filled_blocks;
        weights = n_cells_per_filled_block,
        name = "fill_grouped_correlations",
        progress = DebugProgress(sum(n_cells_per_filled_block); group = :mcs_loops, desc = "fill_grouped_correlations"),
    ) do filled_position
        block_index = filled_block_indices[filled_position]
        block_cell_indices = block_cell_indices_per_block[block_index]
        n_block_cells = length(block_cell_indices)
        worker_id = current_worker_id(filled_position, n_filled_blocks)
        gene_index_per_pertinent_marker = gene_index_per_pertinent_marker_per_filled_block[filled_position]
        pertinent_marker_position_per_series_per_prev_block =
            pertinent_marker_position_per_series_per_prev_block_per_filled_block[filled_position]
        block_runs = block_runs_per_filled_block[filled_position]
        n_pertinent_markers = length(gene_index_per_pertinent_marker)

        walkable_position = walkable_position_per_block[block_index]
        fixed_per_row_per_pertinent_marker = fixed_per_row_per_pertinent_marker_per_worker[worker_id]
        variable_per_row_per_pertinent_marker = variable_per_row_per_pertinent_marker_per_worker[worker_id]
        is_active_per_row = is_active_per_row_per_worker[worker_id]
        UMIs_per_max_pertinent_marker = UMIs_per_pertinent_marker_per_worker[worker_id]
        @views UMIs_per_pertinent_marker = UMIs_per_max_pertinent_marker[1:n_pertinent_markers]

        # The baseline metacells of the block's cells are the block's own clusters.
        first_baseline_metacell = first_baseline_metacell_per_block[block_index]
        UMIs_per_pertinent_marker_per_cluster = UMIs_per_pertinent_marker_per_cluster_per_filled_block[filled_position]

        for row in 1:n_block_cells
            cell_index = block_cell_indices[block_runs.block_cell_position_per_row[row]]
            cell_total = Int(total_UMIs_per_cell[cell_index])
            baseline_metacell_index = Int(baseline_metacell_index_per_cell[cell_index])
            baseline_metacell_total =
                baseline_metacell_index > 0 ? Int(total_UMIs_per_baseline_metacell[baseline_metacell_index]) : 0
            is_active = baseline_metacell_index > 0 && baseline_metacell_total > cell_total
            is_active_per_row[row] = is_active

            filled_cell_position = filled_cell_position_per_cell[cell_index]
            first_entry = first_entry_per_filled_cell[filled_cell_position]
            n_entries = Int(n_entries_per_filled_cell[filled_cell_position])
            entries = first_entry:(first_entry + n_entries - 1)
            if walkable_position > 0
                first_walkable_entry = first_entry_per_row_per_walkable_block[walkable_position][row]
                copyto!(
                    walkable_pertinent_marker_position_per_entry,
                    first_walkable_entry,
                    all_pertinent_marker_position_per_entry,
                    first_entry,
                    n_entries,
                )
                copyto!(walkable_UMIs_per_entry, first_walkable_entry, all_UMIs_per_entry, first_entry, n_entries)
            end

            fill_cell_fixed_values!(
                fixed_per_row_per_pertinent_marker,
                row;
                cell_total,
                entries,
                pertinent_marker_position_per_entry = all_pertinent_marker_position_per_entry,
                UMIs_per_entry = all_UMIs_per_entry,
                n_pertinent_markers,
                regularization,
            )

            if is_active
                fill!(UMIs_per_pertinent_marker, 0)
                for entry_index in entries
                    UMIs_per_pertinent_marker[all_pertinent_marker_position_per_entry[entry_index]] =
                        all_UMIs_per_entry[entry_index]
                end
                for pertinent_marker_position in 1:n_pertinent_markers
                    cell_marker_UMIs = Int(UMIs_per_pertinent_marker[pertinent_marker_position])
                    baseline_metacell_marker_UMIs = Int(
                        UMIs_per_pertinent_marker_per_cluster[
                            pertinent_marker_position,
                            baseline_metacell_index - first_baseline_metacell + 1,
                        ],
                    )
                    variable_per_row_per_pertinent_marker[row, pertinent_marker_position] = regularized_log_fraction(
                        baseline_metacell_marker_UMIs - cell_marker_UMIs,
                        baseline_metacell_total - cell_total,
                        regularization,
                    )
                end
            else
                @views variable_per_row_per_pertinent_marker[row, 1:n_pertinent_markers] .=  # UNTESTED
                    0.0f0
            end
        end

        group_sums_scratch = group_sums_scratch_per_worker[worker_id]
        fill_run_sums!(;
            group_sums_scratch,
            block_runs,
            n_pertinent_markers,
            fixed_per_row_per_pertinent_marker,
            variable_per_row_per_pertinent_marker,
            is_active_per_row,
        )
        for (prev_block_index, run_indices) in block_runs.run_indices_per_prev_block
            group_index = group_index_per_block_per_prev_block[block_index, prev_block_index]
            @assert group_index > 0
            n_group_cells = 0
            for run_index in run_indices
                n_group_cells +=
                    block_runs.first_run_cell_per_run[run_index + 1] - block_runs.first_run_cell_per_run[run_index]
            end
            @assert n_group_cells == n_points_per_block_per_prev_block[block_index, prev_block_index]
            replace_group!(
                grouped_per_prev_block[prev_block_index],
                group_index;
                prev_block_group_sums!(
                    group_sums_scratch,
                    block_runs,
                    prev_block_index,
                    pertinent_marker_position_per_series_per_prev_block[prev_block_index],
                )...,
            )
        end
        return nothing
    end

    return (
        first_entry_per_row_per_walkable_block,
        walkable_pertinent_marker_position_per_entry,
        walkable_UMIs_per_entry,
    )
end

# The worker's scratch vector, replaced by a larger one if it has fewer than `n_entries` entries.
function grown_scratch_vector!(
    vector_per_worker::AbstractVector{Vector{T}},
    worker_id::Integer,
    n_entries::Integer,
)::Vector{T} where {T}
    vector = vector_per_worker[worker_id]
    if length(vector) < n_entries
        vector = Vector{T}(undef, n_entries)
        vector_per_worker[worker_id] = vector
    end
    return vector
end

# The worker's scratch matrix, replaced by a larger one if it has fewer than `n_rows` rows or `n_columns` columns.
function grown_scratch_matrix!(
    matrix_per_worker::AbstractVector{Matrix{T}},
    worker_id::Integer,
    n_rows::Integer,
    n_columns::Integer,
)::Matrix{T} where {T}
    matrix = matrix_per_worker[worker_id]
    if size(matrix, 1) < n_rows || size(matrix, 2) < n_columns
        matrix = Matrix{T}(undef, max(size(matrix, 1), n_rows), max(size(matrix, 2), n_columns))
        matrix_per_worker[worker_id] = matrix
    end
    return matrix
end

# Given the per-block Phase-1 `LocalClusters`, compute the `total_UMIs_per_baseline_metacell`, the per-cell
# `baseline_metacell_index_per_cell` (the cell's baseline metacell index in the global array, or 0 if the cell was not
# clustered), and `first_baseline_metacell_per_block` indicating where each block's baseline metacells begin in the
# global array, with one more entry past the last block. For a cell in some block whose Phase 1 cluster is
# `cluster_index`, the baseline metacell index is `first_baseline_metacell_per_block[block_index] + cluster_index - 1`.
# Blocks with `local_clusters === nothing` contribute no baseline metacells.
function compute_baseline_metacell_aggregates(
    local_clusters_per_block::AbstractVector{Maybe{LocalClusters}},
    total_UMIs_per_cell::AbstractVector{<:Integer},
    n_cells::Integer,
)::Tuple{Vector{UInt64}, Vector{UInt32}, Vector{Int}}
    n_blocks = length(local_clusters_per_block)

    first_baseline_metacell_per_block = Vector{Int}(undef, n_blocks + 1)
    n_baseline_metacells = 0
    for block_index in 1:n_blocks
        local_clusters = local_clusters_per_block[block_index]
        first_baseline_metacell_per_block[block_index] = n_baseline_metacells + 1
        if local_clusters !== nothing
            n_baseline_metacells += local_clusters.n_clusters
        end
    end
    first_baseline_metacell_per_block[n_blocks + 1] = n_baseline_metacells + 1

    total_UMIs_per_baseline_metacell = zeros(UInt64, n_baseline_metacells)
    baseline_metacell_index_per_cell = zeros(UInt32, n_cells)

    for block_index in 1:n_blocks
        local_clusters = local_clusters_per_block[block_index]
        if local_clusters === nothing
            continue
        end
        block_first_baseline_metacell = first_baseline_metacell_per_block[block_index]
        @inbounds for block_cell_position in eachindex(local_clusters.cluster_index_per_block_cell)
            cluster_index = local_clusters.cluster_index_per_block_cell[block_cell_position]
            cell_index = local_clusters.block_cell_indices[block_cell_position]
            baseline_metacell_index = block_first_baseline_metacell + cluster_index - 1
            baseline_metacell_index_per_cell[cell_index] = UInt32(baseline_metacell_index)
            total_UMIs_per_baseline_metacell[baseline_metacell_index] += total_UMIs_per_cell[cell_index]
        end
    end

    return (total_UMIs_per_baseline_metacell, baseline_metacell_index_per_cell, first_baseline_metacell_per_block)
end

# Per walkable block, precompute the indirection vectors the delta-correlation scoring will need: which prev blocks'
# correlations the block can affect, the block's pertinent-marker subspace (column axis for the per-(block,
# K-candidate) log-fill cache), per (block, affected prev block) the column position in the block's pertinent-marker
# subspace of each series, and the runs of the block's cells by their prev block.
#   * `affected_prev_block_indices_per_walkable_block[walkable_position]`: list of prev blocks whose neighborhoods
#     overlap any of the block's cells.
#   * `gene_index_per_pertinent_marker_per_walkable_block[walkable_position]`: the block's pertinent-marker subspace
#     (global gene index per column). It is the union of the pertinent neighborhood markers of the affected prev blocks.
#   * `pertinent_marker_position_per_series_per_prev_block_per_walkable_block[walkable_position][prev_block_index]`:
#     per (block, prev block), the block's pertinent-marker column for each of the prev block's series genes.
#   * `block_runs_per_walkable_block[walkable_position]`: the runs of the block's cells by their prev block, and the
#     runs of the group of each affected prev block.
function precompute_walkable_indirection(
    walkable_block_indices::AbstractVector{<:Integer},
    block_cell_indices_per_block::AbstractVector{<:AbstractVector{<:Integer}},
    prev_block_index_per_cell::AbstractVector{<:Integer},
    is_in_prev_neighborhood_per_other_prev_block_per_prev_block::Union{AbstractMatrix{Bool}, BitMatrix},
    pertinent_neighborhood_marker_gene_indices_per_prev_block::AbstractVector{<:AbstractVector{<:Integer}},
    n_prev_blocks::Integer,
    n_genes::Integer,
)::Tuple{Vector{Vector{Int}}, Vector{Vector{Int}}, Vector{Dict{Int, Vector{Int}}}, Vector{BlockRuns}}
    n_walkable_blocks = length(walkable_block_indices)

    affected_prev_block_indices_per_walkable_block = Vector{Vector{Int}}(undef, n_walkable_blocks)
    gene_index_per_pertinent_marker_per_walkable_block = Vector{Vector{Int}}(undef, n_walkable_blocks)
    pertinent_marker_position_per_series_per_prev_block_per_walkable_block =
        Vector{Dict{Int, Vector{Int}}}(undef, n_walkable_blocks)
    block_runs_per_walkable_block = Vector{BlockRuns}(undef, n_walkable_blocks)

    n_workers = max_worker_id(n_walkable_blocks)
    is_prev_block_of_block_per_worker = BitVector[BitVector(undef, n_prev_blocks) for _ in 1:n_workers]
    is_affected_prev_block_per_worker = BitVector[BitVector(undef, n_prev_blocks) for _ in 1:n_workers]
    is_pertinent_marker_for_walkable_block_per_worker = BitVector[BitVector(undef, n_genes) for _ in 1:n_workers]
    pertinent_marker_position_per_gene_per_worker = Vector{Int}[zeros(Int, n_genes) for _ in 1:n_workers]

    n_block_cells_per_walkable_block =
        Int[length(block_cell_indices_per_block[block_index]) for block_index in walkable_block_indices]

    parallel_loop_wo_rng(
        1:n_walkable_blocks;
        weights = n_block_cells_per_walkable_block,
        name = "precompute_walkable_indirection",
        progress = DebugProgress(
            sum(n_block_cells_per_walkable_block);
            group = :mcs_loops,
            desc = "precompute_walkable_indirection",
        ),
    ) do walkable_position
        block_index = walkable_block_indices[walkable_position]
        worker_id = current_worker_id(walkable_position, n_walkable_blocks)
        (
            affected_prev_block_indices_per_walkable_block[walkable_position],
            gene_index_per_pertinent_marker_per_walkable_block[walkable_position],
            pertinent_marker_position_per_series_per_prev_block_per_walkable_block[walkable_position],
            block_runs_per_walkable_block[walkable_position],
        ) = compute_block_indirection(;
            block_cell_indices = block_cell_indices_per_block[block_index],
            prev_block_index_per_cell,
            is_in_prev_neighborhood_per_other_prev_block_per_prev_block,
            pertinent_neighborhood_marker_gene_indices_per_prev_block,
            is_prev_block_of_block = is_prev_block_of_block_per_worker[worker_id],
            is_affected_prev_block = is_affected_prev_block_per_worker[worker_id],
            is_pertinent_marker_for_block = is_pertinent_marker_for_walkable_block_per_worker[worker_id],
            pertinent_marker_position_per_gene = pertinent_marker_position_per_gene_per_worker[worker_id],
        )
        return nothing
    end

    return (
        affected_prev_block_indices_per_walkable_block,
        gene_index_per_pertinent_marker_per_walkable_block,
        pertinent_marker_position_per_series_per_prev_block_per_walkable_block,
        block_runs_per_walkable_block,
    )
end

# The indirection of one block into the grouped correlations of the prev blocks: the prev blocks whose neighborhoods
# hold some of the block's cells (the affected prev blocks), the block's pertinent markers (the union of the affected
# prev blocks' series genes), per affected prev block the pertinent marker position of each of its series genes, and the
# runs of the block's cells by their prev block. The bit vectors are scratch. The
# `pertinent_marker_position_per_gene` is left holding the block's pertinent marker positions (zero for other genes).
function compute_block_indirection(;
    block_cell_indices::AbstractVector{<:Integer},
    prev_block_index_per_cell::AbstractVector{<:Integer},
    is_in_prev_neighborhood_per_other_prev_block_per_prev_block::Union{AbstractMatrix{Bool}, BitMatrix},
    pertinent_neighborhood_marker_gene_indices_per_prev_block::AbstractVector{<:AbstractVector{<:Integer}},
    is_prev_block_of_block::BitVector,
    is_affected_prev_block::BitVector,
    is_pertinent_marker_for_block::BitVector,
    pertinent_marker_position_per_gene::AbstractVector{<:Integer},
)::Tuple{Vector{Int}, Vector{Int}, Dict{Int, Vector{Int}}, BlockRuns}
    n_block_cells = length(block_cell_indices)

    fill!(is_prev_block_of_block, false)
    for cell_index in block_cell_indices
        prev_block_index = prev_block_index_per_cell[cell_index]
        if prev_block_index > 0
            is_prev_block_of_block[prev_block_index] = true
        end
    end
    fill!(is_affected_prev_block, false)
    @foreach_true_index is_prev_block_of_block prev_block_index begin
        @views is_affected_prev_block .|=
            is_in_prev_neighborhood_per_other_prev_block_per_prev_block[prev_block_index, :]
    end
    affected_prev_block_indices = findall(is_affected_prev_block)

    fill!(is_pertinent_marker_for_block, false)
    for prev_block_index in affected_prev_block_indices
        for pertinent_marker_gene_index in pertinent_neighborhood_marker_gene_indices_per_prev_block[prev_block_index]
            is_pertinent_marker_for_block[pertinent_marker_gene_index] = true
        end
    end
    fill!(pertinent_marker_position_per_gene, 0)
    gene_index_per_pertinent_marker = findall(is_pertinent_marker_for_block)
    pertinent_marker_position_per_gene[gene_index_per_pertinent_marker] .= 1:length(gene_index_per_pertinent_marker)

    pertinent_marker_position_per_series_per_prev_block = Dict{Int, Vector{Int}}()
    for prev_block_index in affected_prev_block_indices
        pertinent_marker_position_per_series_per_prev_block[prev_block_index] = Int[
            pertinent_marker_position_per_gene[pertinent_marker_gene_index] for pertinent_marker_gene_index in
            pertinent_neighborhood_marker_gene_indices_per_prev_block[prev_block_index]
        ]
    end

    block_cell_position_per_run_cell = Int[
        block_cell_position for block_cell_position in 1:n_block_cells if
        prev_block_index_per_cell[block_cell_indices[block_cell_position]] > 0
    ]
    sort!(
        block_cell_position_per_run_cell;
        by = block_cell_position ->
            (prev_block_index_per_cell[block_cell_indices[block_cell_position]], block_cell_position),
    )
    first_run_cell_per_run = Int[]
    prev_block_index_per_run = Int[]
    for (run_cell, block_cell_position) in enumerate(block_cell_position_per_run_cell)
        prev_block_of_cell = prev_block_index_per_cell[block_cell_indices[block_cell_position]]
        if isempty(prev_block_index_per_run) || prev_block_index_per_run[end] != prev_block_of_cell
            push!(first_run_cell_per_run, run_cell)
            push!(prev_block_index_per_run, prev_block_of_cell)
        end
    end
    push!(first_run_cell_per_run, length(block_cell_position_per_run_cell) + 1)
    run_indices_per_prev_block = Dict{Int, Vector{Int}}()
    for prev_block_index in affected_prev_block_indices
        run_indices_per_prev_block[prev_block_index] = Int[
            run_index for (run_index, prev_block_of_run) in enumerate(prev_block_index_per_run) if
            is_in_prev_neighborhood_per_other_prev_block_per_prev_block[prev_block_of_run, prev_block_index]
        ]
    end
    for block_cell_position in 1:n_block_cells
        if prev_block_index_per_cell[block_cell_indices[block_cell_position]] == 0
            push!(block_cell_position_per_run_cell, block_cell_position)
        end
    end
    @assert length(block_cell_position_per_run_cell) == n_block_cells
    block_runs = BlockRuns(block_cell_position_per_run_cell, first_run_cell_per_run, run_indices_per_prev_block)

    return (
        affected_prev_block_indices,
        gene_index_per_pertinent_marker,
        pertinent_marker_position_per_series_per_prev_block,
        block_runs,
    )
end

# Copy all fields and the active-range data from source to target.
function copy_solution!(target::KmeansSolution{T}, source::KmeansSolution{T})::Nothing where {T <: AbstractFloat}
    @assert source.is_filled
    target.is_filled = true
    target.n_dims = source.n_dims
    target.n_points = source.n_points
    target.k = source.k
    target.n_too_tight = source.n_too_tight
    target.n_too_small = source.n_too_small
    target.n_too_wide = source.n_too_wide
    target.n_too_large = source.n_too_large
    @views target.centers[1:source.n_dims, 1:source.k] .= source.centers[1:source.n_dims, 1:source.k]
    @views target.assignments[1:source.n_points] .= source.assignments[1:source.n_points]
    @views target.counts[1:source.k] .= source.counts[1:source.k]
    @views target.weight_per_cluster[1:source.k] .= source.weight_per_cluster[1:source.k]
    @views target.cells_dispersion_per_cluster[1:source.k] .= source.cells_dispersion_per_cluster[1:source.k]
    return nothing
end

# Recompute weight_per_cluster from the active assignments.
function compute_weight_per_cluster!(solution::KmeansSolution, weight_per_point::AbstractVector{<:Real})::Nothing
    @views fill!(solution.weight_per_cluster[1:solution.k], 0.0)
    @inbounds for point_index in eachindex(weight_per_point)
        cluster_index = solution.assignments[point_index]
        solution.weight_per_cluster[cluster_index] += weight_per_point[point_index]
    end
    return nothing
end

# Recompute the maximal cells_dispersion (across the dispersion context's found modules) for a single cluster and store
# it in solution.cells_dispersion_per_cluster. `dispersion_scratches` is the per-call scratch the caller obtained from
# the `Channel{DispersionScratches}` pool (held for the duration of this call and released by the caller).
function compute_cluster_dispersion!(
    solution::KmeansSolution,
    cluster_index::Integer,
    dispersion_scratches::DispersionScratches,
    dispersion_context::DispersionContext,
)::Nothing
    n_block_cells = length(dispersion_context.block_cell_indices)
    n_cluster_cells = 0
    @inbounds for point_index in 1:n_block_cells
        if solution.assignments[point_index] == cluster_index
            n_cluster_cells += 1
            dispersion_scratches.cluster_cell_indices[n_cluster_cells] =
                dispersion_context.block_cell_indices[point_index]
            dispersion_scratches.cluster_point_positions[n_cluster_cells] = point_index
        end
    end

    @views indices_of_cluster_cells = dispersion_scratches.cluster_cell_indices[1:n_cluster_cells]
    @views point_positions_of_cluster_cells = dispersion_scratches.cluster_point_positions[1:n_cluster_cells]
    dispersion = maximal_cells_dispersion_of_modules!(;
        cells_dispersion_per_module = dispersion_scratches.cells_dispersion_per_module,
        mean_normalized_per_module = dispersion_scratches.mean_normalized_per_module,
        indices_of_cells = indices_of_cluster_cells,
        module_UMIs_per_found_module_per_region_cell = dispersion_context.module_UMIs_per_found_module_per_block_cell,
        region_positions_of_cells = point_positions_of_cluster_cells,
        total_UMIs_per_cell = dispersion_context.total_UMIs_per_cell,
        is_found_per_module = dispersion_context.is_found_per_module,
        total_UMIs_per_max_cells = dispersion_scratches.total_UMIs_per_cluster_cell,
        normalized_factor_per_max_cells = dispersion_scratches.normalized_factor_per_cluster_cell,
        normalized_UMIs_quantile = dispersion_context.normalized_UMIs_quantile,
        min_module_UMIs = dispersion_context.min_module_UMIs,
    )
    # `dispersion` is the maximal spread across the block's found modules, and can legitimately be zero: for a cluster
    # too small to estimate spread, or for a block with a single found module where a large cluster of cells that do
    # not express it has no other module to carry a positive value. Enforce positivity only outside these cases.
    n_found_modules = count(dispersion_context.is_found_per_module)
    @assert dispersion > 0 || n_cluster_cells < dispersion_context.min_cluster_size || n_found_modules <= 1
    solution.cells_dispersion_per_cluster[cluster_index] = dispersion
    return nothing
end

# Recompute the maximal cells_dispersion for every active cluster in the solution. Parallel over clusters with a
# `:greedy` nested loop (the caller - Phase 1 - is itself running under the top-level `parallel_loop_with_rng`); each
# inner task `take!`s a `DispersionScratches` from the pool, runs the per-cluster compute (no yield), and `put!`s it
# back. Every running task holds at most one scratch, so the pool has one for each worker of all the clusters.
function compute_all_dispersions!(  # UNTESTED
    solution::KmeansSolution,
    dispersion_scratches_pool::Channel{DispersionScratches},
    dispersion_context::DispersionContext,
)::Nothing
    parallel_loop_wo_rng(
        1:solution.k;
        nested = true,
        policy = :greedy,
        name = "compute_all_dispersions",
    ) do cluster_index
        dispersion_scratches = take!(dispersion_scratches_pool)
        try
            compute_cluster_dispersion!(solution, cluster_index, dispersion_scratches, dispersion_context)
        finally
            put!(dispersion_scratches_pool, dispersion_scratches)
        end
        return nothing
    end
    return nothing
end

# Incremental dispersion update against a reference solution that shares the same K (typical caller: post-split rerun
# of K-means with the split solution's centers as initial centers, so cluster identity is preserved by Clustering.jl
# and most cells stay in their original cluster). Per point, if the new assignment differs from the reference, both
# cluster indices involved are flagged as `changed`. Changed clusters are re-dispersed (parallel over them, take/put
# from the `DispersionScratches` pool); unchanged clusters copy their dispersion from the reference. The
# change-detection sweep is serial and writes to a locally-allocated `is_changed_per_cluster` (small `BitVector`); the
# `BitVector` is read-only inside the parallel inner tasks.
function compute_changed_dispersions!(
    solution::KmeansSolution,
    reference_assignments::AbstractVector{<:Integer},
    reference_cells_dispersion_per_cluster::AbstractVector{<:AbstractFloat},
    dispersion_scratches_pool::Channel{DispersionScratches},
    dispersion_context::DispersionContext,
)::Nothing
    is_changed_per_cluster = falses(solution.k)
    @inbounds for point_index in 1:solution.n_points
        new_cluster = solution.assignments[point_index]
        old_cluster = reference_assignments[point_index]
        if new_cluster != old_cluster
            is_changed_per_cluster[new_cluster] = true  # UNTESTED
            is_changed_per_cluster[old_cluster] = true  # UNTESTED
        end
    end
    parallel_loop_wo_rng(
        1:solution.k;
        nested = true,
        policy = :greedy,
        name = "compute_changed_dispersions",
    ) do cluster_index
        if is_changed_per_cluster[cluster_index]
            dispersion_scratches = take!(dispersion_scratches_pool)  # UNTESTED
            try  # UNTESTED
                compute_cluster_dispersion!(  # UNTESTED
                    solution,
                    cluster_index,
                    dispersion_scratches,
                    dispersion_context,
                )
            finally
                put!(dispersion_scratches_pool, dispersion_scratches)  # UNTESTED
            end
        else
            solution.cells_dispersion_per_cluster[cluster_index] = reference_cells_dispersion_per_cluster[cluster_index]
        end
        return nothing
    end
    return nothing
end

# Fill `variable_per_row_per_pertinent_marker` and `is_active_per_row` with `candidate`'s punctuated
# cluster-mean log-fractions over the walkable block's cells x pertinent markers; cells in single-cell or
# zero-punctuated-total clusters are masked off and their variable values zeroed. Uses `delta_context`'s per-worker
# cluster-aggregate scratches and reads the walkable block's UMIs from its cells' walkable entries
# (`pertinent_marker_position_per_entry` and `UMIs_per_entry`, from `first_entry_per_row`) - no scattered
# indexing into the global UMI matrix on each call. Allocation-free; the supplied output buffers are the thread's
# `delta_context` scratches, overwritten by each call.
function populate_candidate_scratches!(
    candidate::SolutionCandidate,
    n_block_cells::Integer,
    delta_context::DeltaCorrelationContext,
    pertinent_marker_position_per_entry::AbstractVector{<:Integer},
    UMIs_per_entry::AbstractVector{<:Integer},
    first_entry_per_row::AbstractVector{<:Integer},
    variable_per_row_per_pertinent_marker::AbstractMatrix{Float32},
    is_active_per_row::AbstractVector{Bool},
)::Nothing
    n_pertinent_markers = length(delta_context.gene_index_per_pertinent_marker)
    k = candidate.k
    block_cell_position_per_row = delta_context.block_runs.block_cell_position_per_row

    total_UMIs_per_max_cluster = delta_context.total_UMIs_per_max_cluster
    UMIs_per_pertinent_marker_per_max_cluster = delta_context.UMIs_per_pertinent_marker_per_max_cluster
    punctuated_total_per_row = delta_context.punctuated_total_per_row
    @views fill!(total_UMIs_per_max_cluster[1:k], 0)
    @views fill!(UMIs_per_pertinent_marker_per_max_cluster[1:n_pertinent_markers, 1:k], 0)

    # Per K-candidate cluster: total UMIs of the block's cells in the cluster + per-pertinent-marker UMI sums (only over
    # the walkable block's pertinent-marker subspace, not the full relevant gene set), walking each cell's non-zero
    # pertinent markers. A cluster may hold the whole block, so a marker's `UInt32` sum may overflow. An unsigned sum
    # that wraps becomes smaller, which is checked for each addition.
    did_overflow = false
    @inbounds for row in 1:n_block_cells
        block_cell_position = block_cell_position_per_row[row]
        cluster_index = candidate.assignments[block_cell_position]
        cell_index = delta_context.block_cell_indices[block_cell_position]
        total_UMIs_per_max_cluster[cluster_index] += delta_context.total_UMIs_per_cell[cell_index]
        for entry_index in first_entry_per_row[row]:(first_entry_per_row[row + 1] - 1)
            pertinent_marker_position = Int(pertinent_marker_position_per_entry[entry_index])
            cluster_marker_UMIs = UMIs_per_pertinent_marker_per_max_cluster[pertinent_marker_position, cluster_index]
            new_cluster_marker_UMIs = cluster_marker_UMIs + UInt32(UMIs_per_entry[entry_index])
            did_overflow |= new_cluster_marker_UMIs < cluster_marker_UMIs
            UMIs_per_pertinent_marker_per_max_cluster[pertinent_marker_position, cluster_index] =
                new_cluster_marker_UMIs
        end
    end
    if did_overflow
        error(
            "the UMIs of a pertinent marker in a K-candidate cluster overflow UInt32\n" *
            "in the walkable block: $(delta_context.walkable_block_index)",
        )
    end

    # Pre-pass per block cell: is_active + a safe `punctuated_total` (=1 when inactive, so the inner @turbo loop can
    # divide unconditionally without producing NaN/Inf for inactive cells - the `ifelse` then zeroes those entries).
    @inbounds for row in 1:n_block_cells
        block_cell_position = block_cell_position_per_row[row]
        cluster_index = candidate.assignments[block_cell_position]
        cell_index = delta_context.block_cell_indices[block_cell_position]
        cell_total = delta_context.total_UMIs_per_cell[cell_index]
        cluster_total_UMIs = total_UMIs_per_max_cluster[cluster_index]
        punctuated_total = cluster_total_UMIs - cell_total
        is_active = candidate.counts[cluster_index] >= 2 && punctuated_total > 0
        is_active_per_row[row] = is_active
        punctuated_total_per_row[row] = is_active ? Float32(punctuated_total) : 1.0f0
    end

    # Punctuated cluster-mean log-fraction per (block cell, pertinent marker). First assume the cell has no UMIs of each
    # pertinent marker (writing strided into `variable_per_row_per_pertinent_marker` - @turbo SIMDs the
    # branchless arithmetic with `ifelse` selecting 0 for inactive cells), then redo the cell's non-zero pertinent
    # markers.
    regularization = delta_context.gene_fraction_regularization
    @inbounds for row in 1:n_block_cells
        cluster_index = candidate.assignments[block_cell_position_per_row[row]]
        is_active = is_active_per_row[row]
        punctuated_total = punctuated_total_per_row[row]
        @checked_turbo for pertinent_marker_position in 1:n_pertinent_markers
            cluster_pertinent_marker_UMIs =
                UMIs_per_pertinent_marker_per_max_cluster[pertinent_marker_position, cluster_index]
            result = regularized_log_fraction(cluster_pertinent_marker_UMIs, punctuated_total, regularization)
            variable_per_row_per_pertinent_marker[row, pertinent_marker_position] = ifelse(is_active, result, 0.0f0)
        end
        if is_active
            for entry_index in first_entry_per_row[row]:(first_entry_per_row[row + 1] - 1)
                pertinent_marker_position = Int(pertinent_marker_position_per_entry[entry_index])
                punctuated_pertinent_marker =
                    UMIs_per_pertinent_marker_per_max_cluster[pertinent_marker_position, cluster_index] -
                    UMIs_per_entry[entry_index]
                variable_per_row_per_pertinent_marker[row, pertinent_marker_position] =
                    regularized_log_fraction(punctuated_pertinent_marker, punctuated_total, regularization)
            end
        end
    end
    return nothing
end

# Score one candidate K-solution for a walkable block: returns the delta of grouped mean correlation against the
# current baseline, summed across the block's `affected_prev_block_indices`. Per affected prev block, the mean
# correlation of the grouped correlations when the block's group is replaced (under `candidate`'s assignments) minus
# the cached baseline mean correlation for that prev block. Uses `delta_context`'s per-worker variable + mask scratches
# for the gather, sized to the walkable blocks' global maxima.
function compute_delta_correlation(  # UNTESTED
    candidate::SolutionCandidate,
    n_block_cells::Integer,
    delta_context::DeltaCorrelationContext,
    pertinent_marker_position_per_entry::AbstractVector{<:Integer},
    UMIs_per_entry::AbstractVector{<:Integer},
    first_entry_per_row::AbstractVector{<:Integer},
)::Float64
    variable_per_row_per_pertinent_marker = delta_context.variable_per_row_per_pertinent_marker
    is_active_per_row = delta_context.is_active_per_row
    populate_candidate_scratches!(
        candidate,
        n_block_cells,
        delta_context,
        pertinent_marker_position_per_entry,
        UMIs_per_entry,
        first_entry_per_row,
        variable_per_row_per_pertinent_marker,
        is_active_per_row,
    )
    return query_delta_correlation_from_scratches(delta_context)
end

# Query half of `compute_delta_correlation`: reads `delta_context`'s per-worker variable + mask scratches (assumed
# already populated for some candidate via `populate_candidate_scratches!`) plus the per-walkable indirections, sums
# the per-affected-prev-block delta against the cached baseline mean correlations. Allocation-free.
function query_delta_correlation_from_scratches(delta_context::DeltaCorrelationContext)::Float64
    fill_run_sums!(delta_context)

    # Sum per-prev-block delta: query each affected prev block's grouped correlations with the sums of the block's group
    # under the candidate, subtract the cached baseline mean.
    delta = 0.0
    walkable_block_index = delta_context.walkable_block_index
    for prev_block_index in delta_context.affected_prev_block_indices
        group_index_in_prev_block =
            delta_context.group_index_per_block_per_prev_block[walkable_block_index, prev_block_index]
        if group_index_in_prev_block == 0
            continue  # UNTESTED
        end
        new_mean_correlation = mean_correlation_if_group_replaced(
            delta_context.grouped_per_prev_block[prev_block_index],
            group_index_in_prev_block;
            prev_block_group_sums!(
                delta_context.group_sums_scratch,
                delta_context.block_runs,
                prev_block_index,
                delta_context.pertinent_marker_position_per_series_per_prev_block[prev_block_index],
            )...,
        )
        delta +=
            Float64(new_mean_correlation) - delta_context.baseline_mean_correlation_per_prev_block[prev_block_index]
    end

    return delta
end

# Fill the `group_sums_scratch` with the sums of each of the block's runs per pertinent marker, from the fixed and
# variable values and the mask per block cell.
function fill_run_sums!(;
    group_sums_scratch::GroupSumsScratch,
    block_runs::BlockRuns,
    n_pertinent_markers::Integer,
    fixed_per_row_per_pertinent_marker::AbstractMatrix{Float32},
    variable_per_row_per_pertinent_marker::AbstractMatrix{Float32},
    is_active_per_row::AbstractVector{Bool},
)::Nothing
    first_run_cell_per_run = block_runs.first_run_cell_per_run
    for run_index in 1:(length(first_run_cell_per_run) - 1)
        first_run_cell = first_run_cell_per_run[run_index]
        last_run_cell = first_run_cell_per_run[run_index + 1] - 1
        n_active = @views fill_group_sums!(;
            sum_fixed_per_series = group_sums_scratch.sum_fixed_per_pertinent_marker_per_run[
                1:n_pertinent_markers,
                run_index,
            ],
            sum_squared_fixed_per_series = group_sums_scratch.sum_squared_fixed_per_pertinent_marker_per_run[
                1:n_pertinent_markers,
                run_index,
            ],
            sum_variable_per_series = group_sums_scratch.sum_variable_per_pertinent_marker_per_run[
                1:n_pertinent_markers,
                run_index,
            ],
            sum_squared_variable_per_series = group_sums_scratch.sum_squared_variable_per_pertinent_marker_per_run[
                1:n_pertinent_markers,
                run_index,
            ],
            sum_product_per_series = group_sums_scratch.sum_product_per_pertinent_marker_per_run[
                1:n_pertinent_markers,
                run_index,
            ],
            fixed_per_source_per_series_position = fixed_per_row_per_pertinent_marker,
            variable_per_source_per_series_position = variable_per_row_per_pertinent_marker,
            is_active_per_source = is_active_per_row,
            source_index_per_point = first_run_cell:last_run_cell,
            series_position_per_series = 1:n_pertinent_markers,
        )
        group_sums_scratch.n_active_per_run[run_index] = n_active
    end
    return nothing
end

# Fill the `delta_context`'s `group_sums_scratch` with the sums of each of the block's runs per pertinent marker, from
# its fixed and variable values and mask per block cell.
function fill_run_sums!(delta_context::DeltaCorrelationContext)::Nothing
    fill_run_sums!(;
        delta_context.group_sums_scratch,
        delta_context.block_runs,
        n_pertinent_markers = length(delta_context.gene_index_per_pertinent_marker),
        delta_context.fixed_per_row_per_pertinent_marker,
        delta_context.variable_per_row_per_pertinent_marker,
        delta_context.is_active_per_row,
    )
    return nothing
end

# The sums per series of the block's group in the grouped correlations of `prev_block_index`, and its number of active
# points, as the keyword arguments of `replace_group!` and `mean_correlation_if_group_replaced`. They add up the sums of
# the group's runs, which `fill_run_sums!` put in the `group_sums_scratch`. The sums are views of the
# `group_sums_scratch`.
function prev_block_group_sums!(
    group_sums_scratch::GroupSumsScratch,
    block_runs::BlockRuns,
    prev_block_index::Integer,
    pertinent_marker_position_per_series::AbstractVector{<:Integer},
)::NamedTuple
    run_indices = block_runs.run_indices_per_prev_block[prev_block_index]
    n_active_per_run = group_sums_scratch.n_active_per_run
    sum_fixed_per_pertinent_marker_per_run = group_sums_scratch.sum_fixed_per_pertinent_marker_per_run
    sum_squared_fixed_per_pertinent_marker_per_run = group_sums_scratch.sum_squared_fixed_per_pertinent_marker_per_run
    sum_variable_per_pertinent_marker_per_run = group_sums_scratch.sum_variable_per_pertinent_marker_per_run
    sum_squared_variable_per_pertinent_marker_per_run =
        group_sums_scratch.sum_squared_variable_per_pertinent_marker_per_run
    sum_product_per_pertinent_marker_per_run = group_sums_scratch.sum_product_per_pertinent_marker_per_run
    sum_fixed_per_series = group_sums_scratch.sum_fixed_per_series
    sum_squared_fixed_per_series = group_sums_scratch.sum_squared_fixed_per_series
    sum_variable_per_series = group_sums_scratch.sum_variable_per_series
    sum_squared_variable_per_series = group_sums_scratch.sum_squared_variable_per_series
    sum_product_per_series = group_sums_scratch.sum_product_per_series

    n_active = 0
    for run_index in run_indices
        n_active += n_active_per_run[run_index]
    end
    n_series = length(pertinent_marker_position_per_series)
    @inbounds for series_index in 1:n_series
        pertinent_marker_position = pertinent_marker_position_per_series[series_index]
        sum_fixed = 0.0
        sum_squared_fixed = 0.0
        sum_variable = 0.0
        sum_squared_variable = 0.0
        sum_product = 0.0
        for run_index in run_indices
            sum_fixed += sum_fixed_per_pertinent_marker_per_run[pertinent_marker_position, run_index]
            sum_squared_fixed += sum_squared_fixed_per_pertinent_marker_per_run[pertinent_marker_position, run_index]
            sum_variable += sum_variable_per_pertinent_marker_per_run[pertinent_marker_position, run_index]
            sum_squared_variable +=
                sum_squared_variable_per_pertinent_marker_per_run[pertinent_marker_position, run_index]
            sum_product += sum_product_per_pertinent_marker_per_run[pertinent_marker_position, run_index]
        end
        sum_fixed_per_series[series_index] = sum_fixed
        sum_squared_fixed_per_series[series_index] = sum_squared_fixed
        sum_variable_per_series[series_index] = sum_variable
        sum_squared_variable_per_series[series_index] = sum_squared_variable
        sum_product_per_series[series_index] = sum_product
    end

    return @views (;
        sum_fixed_per_series = sum_fixed_per_series[1:n_series],
        sum_squared_fixed_per_series = sum_squared_fixed_per_series[1:n_series],
        sum_variable_per_series = sum_variable_per_series[1:n_series],
        sum_squared_variable_per_series = sum_squared_variable_per_series[1:n_series],
        sum_product_per_series = sum_product_per_series[1:n_series],
        n_active,
    )
end

# The `group_sums_scratch` of the `worker_id`, grown to fit a block's `n_pertinent_markers` and `n_runs`.
function grown_group_sums_scratch!(
    group_sums_scratch_per_worker::AbstractVector{GroupSumsScratch},
    worker_id::Integer,
    n_pertinent_markers::Integer,
    n_runs::Integer,
)::GroupSumsScratch
    group_sums_scratch = group_sums_scratch_per_worker[worker_id]
    (n_rows, n_columns) = size(group_sums_scratch.sum_fixed_per_pertinent_marker_per_run)
    if n_rows < n_pertinent_markers || n_columns < n_runs
        group_sums_scratch = GroupSumsScratch(max(n_rows, n_pertinent_markers), max(n_columns, n_runs))
        group_sums_scratch_per_worker[worker_id] = group_sums_scratch
    end
    return group_sums_scratch
end

function update_size_statistics!(
    solution::KmeansSolution,
    min_cluster_size::Real,
    max_cluster_size::Real,
    min_cluster_weight::Real,
    dispersion_context::DispersionContext,
)::Nothing
    max_cluster_size = min(max_cluster_size, 2 * solution.n_points / solution.k)
    n_too_tight = 0
    n_too_small = 0
    n_too_wide = 0
    n_too_large = 0
    @inbounds for cluster_index in 1:solution.k
        if solution.counts[cluster_index] < min_cluster_size ||
           solution.weight_per_cluster[cluster_index] < min_cluster_weight
            n_too_small += 1  # UNTESTED
        end
        if solution.counts[cluster_index] > max_cluster_size
            n_too_large += 1
        end
        max_dispersion = solution.cells_dispersion_per_cluster[cluster_index]
        if max_dispersion < dispersion_context.min_cells_dispersion
            n_too_tight += 1
        end
        if max_dispersion > dispersion_context.max_cells_dispersion
            n_too_wide += 1
        end
    end
    solution.n_too_tight = n_too_tight
    solution.n_too_small = n_too_small
    solution.n_too_wide = n_too_wide
    solution.n_too_large = n_too_large
    return nothing
end

function penalty(solution::KmeansSolution)::Tuple{Int, Int, Int}  # UNTESTED
    n_too_tight_or_small = solution.n_too_tight + solution.n_too_small
    n_too_wide_or_large = solution.n_too_wide + solution.n_too_large
    # Third slot is `K` for both perfect and imperfect: smaller K wins on the tiebreaker. Perfect candidates are
    # collected per block by Phase 1 and ranked downstream against the delta-correlation, not here.
    return (n_too_tight_or_small, n_too_wide_or_large, solution.k)
end

# Split a single cluster into two using a 2-cluster kmeans on its points. Replaces the split cluster's center with one
# sub-center, appends the other at a fresh last position (incrementing `candidate_solution.k`), reassigns the points,
# and updates the counts of both sub-clusters.
function split_one_cluster!(
    candidate_solution::KmeansSolution{T},
    old_cluster_index::Integer,
    values_of_points::AbstractMatrix{<:AbstractFloat},
    weight_per_point::AbstractVector{<:Real},
    kmeans_rounds::Integer,
    sizes_buffers::KmeansSizesBuffers{T},
    kmeans_buffer_pool::Channel{KMeansBuffers{T}},
    dispersion_scratches_pool::Channel{DispersionScratches},
    dispersion_context::DispersionContext,
    rng::AbstractRNG,
)::Nothing where {T <: AbstractFloat}
    n_cluster_points = 0
    @inbounds for point_index in 1:candidate_solution.n_points
        if candidate_solution.assignments[point_index] == old_cluster_index
            n_cluster_points += 1
            sizes_buffers.max_split_point_indices[n_cluster_points] = point_index
        end
    end
    @assert n_cluster_points >= 2

    @views split_point_indices = sizes_buffers.max_split_point_indices[1:n_cluster_points]
    @views split_points = sizes_buffers.max_split_points[1:candidate_solution.n_dims, 1:n_cluster_points]
    @views split_points .= values_of_points[:, split_point_indices]

    sub_kmeans_result = flame_timed("kmeans") do
        return kmeans_in_rounds(split_points, 2; buffer_pool = kmeans_buffer_pool, rounds = kmeans_rounds, rng)
    end

    candidate_solution.k += 1
    new_cluster_index = candidate_solution.k
    @views candidate_solution.centers[1:candidate_solution.n_dims, old_cluster_index] .= sub_kmeans_result.centers[:, 1]
    @views candidate_solution.centers[1:candidate_solution.n_dims, new_cluster_index] .= sub_kmeans_result.centers[:, 2]
    sub_assignments = assignments(sub_kmeans_result)
    sub_counts = counts(sub_kmeans_result)
    old_weight = 0.0
    new_weight = 0.0
    @inbounds for cluster_point_position in 1:n_cluster_points
        point_index = split_point_indices[cluster_point_position]
        if sub_assignments[cluster_point_position] == 2
            candidate_solution.assignments[point_index] = new_cluster_index
            new_weight += weight_per_point[point_index]
        else
            old_weight += weight_per_point[point_index]
        end
    end
    candidate_solution.counts[old_cluster_index] = sub_counts[1]
    candidate_solution.counts[new_cluster_index] = sub_counts[2]
    candidate_solution.weight_per_cluster[old_cluster_index] = old_weight
    candidate_solution.weight_per_cluster[new_cluster_index] = new_weight
    # Take a `DispersionScratches` from the pool for both per-cluster dispersion calls (serial, no yield in between).
    dispersion_scratches = take!(dispersion_scratches_pool)
    try
        compute_cluster_dispersion!(candidate_solution, old_cluster_index, dispersion_scratches, dispersion_context)
        compute_cluster_dispersion!(candidate_solution, new_cluster_index, dispersion_scratches, dispersion_context)
    finally
        put!(dispersion_scratches_pool, dispersion_scratches)
    end
    return nothing
end

# Build a candidate solution by splitting the single most-deserving non-rejected cluster of `current_solution` (running
# a 2-cluster kmeans on its points; one sub-center replaces the original, the other is appended). Prefer the largest
# too-large cluster; if none qualifies, fall back to the widest too-wide cluster. A cluster is considered splittable
# only when its count and weight are at least twice the respective minimums (so that each half can plausibly clear
# them), and only when its bit in `is_rejected_for_split_per_cluster` is false. Returns the chosen cluster index in
# `current_solution`, or 0 if no eligible cluster remains.
function split_largest_cluster!(
    candidate_solution::KmeansSolution{T},
    current_solution::KmeansSolution{T},
    is_rejected_for_split_per_cluster::AbstractVector{Bool},
    values_of_points::AbstractMatrix{<:AbstractFloat},
    weight_per_point::AbstractVector{<:Real},
    min_cluster_size::Real,
    max_cluster_size::Real,
    min_cluster_weight::Real,
    kmeans_rounds::Integer,
    sizes_buffers::KmeansSizesBuffers{T},
    kmeans_buffer_pool::Channel{KMeansBuffers{T}},
    dispersion_scratches_pool::Channel{DispersionScratches},
    dispersion_context::DispersionContext,
    rng::AbstractRNG,
)::Integer where {T <: AbstractFloat}
    k = current_solution.k

    min_splittable_size = min(2 * min_cluster_size, max_cluster_size)
    min_splittable_weight = 2 * min_cluster_weight

    target_cluster = 0
    target_size = 2 * current_solution.n_points / current_solution.k
    @inbounds for cluster_index in 1:k
        if !is_rejected_for_split_per_cluster[cluster_index] &&
           current_solution.counts[cluster_index] > target_size &&
           current_solution.counts[cluster_index] >= min_splittable_size &&
           current_solution.weight_per_cluster[cluster_index] >= min_splittable_weight
            target_cluster = cluster_index  # UNTESTED
            target_size = current_solution.counts[cluster_index]  # UNTESTED
        end
    end
    if target_cluster == 0
        target_dispersion = dispersion_context.max_cells_dispersion
        @inbounds for cluster_index in 1:k
            if !is_rejected_for_split_per_cluster[cluster_index] &&
               current_solution.cells_dispersion_per_cluster[cluster_index] > target_dispersion &&
               current_solution.counts[cluster_index] >= min_splittable_size &&
               current_solution.weight_per_cluster[cluster_index] >= min_splittable_weight
                target_cluster = cluster_index
                target_dispersion = current_solution.cells_dispersion_per_cluster[cluster_index]
            end
        end
    end
    if target_cluster == 0
        return 0
    end

    candidate_solution.is_filled = true
    candidate_solution.n_dims = current_solution.n_dims
    candidate_solution.n_points = current_solution.n_points
    candidate_solution.k = k
    @views candidate_solution.assignments[1:current_solution.n_points] .=
        current_solution.assignments[1:current_solution.n_points]
    @views candidate_solution.centers[1:current_solution.n_dims, 1:k] .=
        current_solution.centers[1:current_solution.n_dims, 1:k]
    @views candidate_solution.counts[1:k] .= current_solution.counts[1:k]
    @views candidate_solution.weight_per_cluster[1:k] .= current_solution.weight_per_cluster[1:k]
    @views candidate_solution.cells_dispersion_per_cluster[1:k] .= current_solution.cells_dispersion_per_cluster[1:k]

    split_one_cluster!(
        candidate_solution,
        target_cluster,
        values_of_points,
        weight_per_point,
        kmeans_rounds,
        sizes_buffers,
        kmeans_buffer_pool,
        dispersion_scratches_pool,
        dispersion_context,
        rng,
    )

    update_size_statistics!(
        candidate_solution,
        min_cluster_size,
        max_cluster_size,
        min_cluster_weight,
        dispersion_context,
    )
    return target_cluster
end

# Run kmeans (in rounds), overwrite `rerun_solution` with the result, and if the new solution is perfect push a copy
# into `perfect_candidates`. Every K-means run by the Phase 1 walk flows through here, so this is the single point
# that collects perfect candidates for the block's `SolutionCandidates`.
function rerun_kmeans!(
    rerun_solution::KmeansSolution{T},
    perfect_candidates::Vector{SolutionCandidate},
    values_of_points::AbstractMatrix{<:AbstractFloat},
    weight_per_point::AbstractVector{<:Real},
    initial_centers::Maybe{AbstractMatrix{<:AbstractFloat}},
    new_k::Integer,
    min_cluster_size::Real,
    max_cluster_size::Real,
    min_cluster_weight::Real,
    kmeans_rounds::Integer,
    kmeans_buffer_pool::Channel{KMeansBuffers{T}},
    dispersion_scratches_pool::Channel{DispersionScratches},
    dispersion_context::DispersionContext,
    rng::AbstractRNG;
    reference_assignments::Maybe{AbstractVector{<:Integer}} = nothing,
    reference_cells_dispersion_per_cluster::Maybe{AbstractVector{<:AbstractFloat}} = nothing,
)::Nothing where {T <: AbstractFloat}
    @assert (rerun_solution.n_dims, rerun_solution.n_points) == size(values_of_points)
    # When given centers, kmeans is essentially deterministic from those centers (rng is only used to repick a center
    # if a cluster empties out during iteration), so multiple rounds typically produce the same result.
    rounds = initial_centers === nothing ? kmeans_rounds : 1
    kmeans_result = flame_timed("kmeans_in_rounds") do
        return kmeans_in_rounds(
            values_of_points,
            new_k;
            centers = initial_centers,
            buffer_pool = kmeans_buffer_pool,
            rounds,
            rng,
        )
    end
    rerun_solution.is_filled = true
    rerun_solution.k = new_k
    @views rerun_solution.centers[1:rerun_solution.n_dims, 1:new_k] .= kmeans_result.centers
    copyto!(@view(rerun_solution.assignments[1:rerun_solution.n_points]), assignments(kmeans_result))
    copyto!(@view(rerun_solution.counts[1:new_k]), counts(kmeans_result))
    compute_weight_per_cluster!(rerun_solution, weight_per_point)
    # Incremental dispersion if a same-K reference is supplied (post-split rerun: initial centers came from that
    # reference, so cluster identity is preserved and most cells should stay put). Otherwise full recompute.
    can_incremental =
        reference_assignments !== nothing &&
        reference_cells_dispersion_per_cluster !== nothing &&
        length(reference_assignments) >= rerun_solution.n_points &&
        length(reference_cells_dispersion_per_cluster) >= new_k
    if can_incremental
        compute_changed_dispersions!(
            rerun_solution,
            reference_assignments::AbstractVector{<:Integer},
            reference_cells_dispersion_per_cluster::AbstractVector{<:AbstractFloat},
            dispersion_scratches_pool,
            dispersion_context,
        )
    else
        compute_all_dispersions!(rerun_solution, dispersion_scratches_pool, dispersion_context)
    end
    update_size_statistics!(rerun_solution, min_cluster_size, max_cluster_size, min_cluster_weight, dispersion_context)
    if is_perfect(rerun_solution)
        push!(
            perfect_candidates,
            build_candidate_from_solution(
                rerun_solution,
                values_of_points,
                weight_per_point,
                min_cluster_size,
                min_cluster_weight,
            ),
        )
    end
    return nothing
end

@inline function is_perfect(solution::KmeansSolution)::Bool  # UNTESTED
    return solution.n_too_tight + solution.n_too_small + solution.n_too_wide + solution.n_too_large == 0
end

# Walk K values across `directions` (in order) starting from `best_solution.k`. For each direction, walks K outward
# while the latest `current_solution` stays "pure" in the same direction (no opposite-direction size issues), updating
# `best_solution` whenever a current solution improves on `penalty`. Pushes a fresh `SolutionCandidate` to
# `perfect_candidates` for every perfect `current_solution` encountered.
function walk_directions!(
    best_solution::KmeansSolution{T},
    current_solution::KmeansSolution{T},
    perfect_candidates::Vector{SolutionCandidate},
    directions::AbstractVector{<:Integer},
    values_of_points::AbstractMatrix{<:AbstractFloat},
    weight_per_point::AbstractVector{<:Real},
    max_k::Integer,
    min_cluster_size::Real,
    max_cluster_size::Real,
    min_cluster_weight::Real,
    kmeans_rounds::Integer,
    kmeans_buffer_pool::Channel{KMeansBuffers{T}},
    dispersion_scratches_pool::Channel{DispersionScratches},
    dispersion_context::DispersionContext,
    rng::AbstractRNG,
)::Nothing where {T <: AbstractFloat}
    start_k = best_solution.k
    for direction in directions
        walk_k = start_k
        while true
            walk_k += direction
            if walk_k < 2 || max_k < walk_k
                break
            end

            rerun_kmeans!(
                current_solution,
                perfect_candidates,
                values_of_points,
                weight_per_point,
                nothing,
                walk_k,
                min_cluster_size,
                max_cluster_size,
                min_cluster_weight,
                kmeans_rounds,
                kmeans_buffer_pool,
                dispersion_scratches_pool,
                dispersion_context,
                rng,
            )

            # Continue walking the same direction only while the latest result is "pure" - it carries no
            # opposite-direction size issue. The opposite-direction issue means walking further only worsens things.
            current_is_pure_in_direction = if direction > 0
                current_solution.n_too_tight + current_solution.n_too_small == 0  # UNTESTED
            else
                current_solution.n_too_wide + current_solution.n_too_large == 0
            end
            if !current_is_pure_in_direction
                break
            end
        end
    end
    return nothing
end

# Allocate and return a `SolutionCandidate` whose arrays are sized exactly to `solution`'s active `k` (no aliasing of
# the per-worker max-k buffers), so that the candidate survives subsequent `rerun_kmeans!` overwrites of the working
# buffers. The solution's too-small clusters are dissolved into the surviving ones, so a candidate never contains a
# too-small cluster. A perfect solution has none to dissolve; only the imperfect compromise solution does.
function build_candidate_from_solution(
    solution::KmeansSolution,
    values_of_points::AbstractMatrix{<:AbstractFloat},
    weight_per_point::AbstractVector{<:Real},
    min_cluster_size::Real,
    min_cluster_weight::Real,
)::SolutionCandidate
    k = solution.k
    n_points = solution.n_points

    @views is_dissolved_per_cluster = pick_dissolved_clusters(
        solution.counts[1:k],
        solution.weight_per_cluster[1:k],
        min_cluster_size,
        min_cluster_weight,
    )
    if !any(is_dissolved_per_cluster)
        return SolutionCandidate(
            k,
            copy(@view(solution.counts[1:k])),
            copy(@view(solution.weight_per_cluster[1:k])),
            copy(@view(solution.assignments[1:n_points])),
        )
    end

    cluster_index_per_point = copy(@view(solution.assignments[1:n_points]))  # UNTESTED
    relocate_dissolved_points!(;  # UNTESTED
        cluster_index_per_point,
        value_per_dim_per_point = values_of_points,
        is_dissolved_per_cluster,
        is_center_per_point = trues(n_points),
    )

    # Renumber the assignments to the surviving clusters, and recompute their sizes and weights.
    new_cluster_index_per_cluster = zeros(Int, k)  # UNTESTED
    n_new_clusters = 0  # UNTESTED
    for cluster_index in 1:k  # UNTESTED
        if !is_dissolved_per_cluster[cluster_index]  # UNTESTED
            n_new_clusters += 1  # UNTESTED
            new_cluster_index_per_cluster[cluster_index] = n_new_clusters  # UNTESTED
        end
    end

    counts = zeros(Int, n_new_clusters)  # UNTESTED
    weight_per_cluster = zeros(Float64, n_new_clusters)  # UNTESTED
    for point_index in 1:n_points  # UNTESTED
        new_cluster_index = new_cluster_index_per_cluster[cluster_index_per_point[point_index]]  # UNTESTED
        cluster_index_per_point[point_index] = new_cluster_index  # UNTESTED
        counts[new_cluster_index] += 1  # UNTESTED
        weight_per_cluster[new_cluster_index] += weight_per_point[point_index]  # UNTESTED
    end

    return SolutionCandidate(n_new_clusters, counts, weight_per_cluster, cluster_index_per_point)  # UNTESTED
end

# The clusters to dissolve: the too-small ones, with fewer than `min_cluster_size` points or less than
# `min_cluster_weight` weight. The last cluster is never dissolved - there would be nowhere to relocate its points to -
# so if all the clusters are too small, the largest one survives to absorb the rest.
function pick_dissolved_clusters(
    counts::AbstractVector{<:Integer},
    weight_per_cluster::AbstractVector{<:Real},
    min_cluster_size::Real,
    min_cluster_weight::Real,
)::BitVector
    is_dissolved_per_cluster = (counts .< min_cluster_size) .| (weight_per_cluster .< min_cluster_weight)
    if all(is_dissolved_per_cluster)
        is_dissolved_per_cluster[argmax(counts)] = false  # UNTESTED
    end
    return is_dissolved_per_cluster
end

# Relocate every point of the dissolved clusters into the nearest surviving cluster, in the space
# `value_per_dim_per_point` (the same space K-means clustered the points in). A cluster's center is the mean value of
# its center points, kept as a sum and a count, so absorbing a point immediately updates the center the next
# point is compared against. The points are visited in order, so the result does not depend on the number of threads.
# Updates `cluster_index_per_point` in place; the caller recomputes whatever per-cluster aggregates it needs.
function relocate_dissolved_points!(;
    cluster_index_per_point::AbstractVector{<:Integer},
    value_per_dim_per_point::AbstractMatrix{<:AbstractFloat},
    is_dissolved_per_cluster::Union{AbstractVector{Bool}, BitVector},
    is_center_per_point::Union{AbstractVector{Bool}, BitVector},
)::Nothing
    n_dims, n_points = size(value_per_dim_per_point)
    n_clusters = length(is_dissolved_per_cluster)

    sum_per_dim_per_cluster = zeros(Float64, n_dims, n_clusters)
    n_center_points_per_cluster = zeros(Int, n_clusters)
    for point_index in 1:n_points
        cluster_index = cluster_index_per_point[point_index]
        if is_center_per_point[point_index] && !is_dissolved_per_cluster[cluster_index]
            @views sum_per_dim_per_cluster[:, cluster_index] .+= value_per_dim_per_point[:, point_index]
            n_center_points_per_cluster[cluster_index] += 1
        end
    end

    for point_index in 1:n_points
        if !is_dissolved_per_cluster[cluster_index_per_point[point_index]]
            continue
        end

        nearest_cluster_index = 0
        nearest_distance = Inf  # Only seeds the minimum (approved); the assert below checks a cluster was found.
        for cluster_index in 1:n_clusters
            if is_dissolved_per_cluster[cluster_index] || n_center_points_per_cluster[cluster_index] == 0
                continue
            end
            scale = 1.0 / n_center_points_per_cluster[cluster_index]
            distance = 0.0
            @inbounds for dim_index in 1:n_dims
                difference =
                    value_per_dim_per_point[dim_index, point_index] -
                    sum_per_dim_per_cluster[dim_index, cluster_index] * scale
                distance += difference * difference
            end
            if distance < nearest_distance
                nearest_distance = distance
                nearest_cluster_index = cluster_index
            end
        end
        @assert nearest_cluster_index > 0

        cluster_index_per_point[point_index] = nearest_cluster_index
        @views sum_per_dim_per_cluster[:, nearest_cluster_index] .+= value_per_dim_per_point[:, point_index]
        n_center_points_per_cluster[nearest_cluster_index] += 1
    end

    return nothing
end

# Repeatedly split the largest non-rejected splittable cluster of `best_solution`, accepting the split if it improves
# the penalty (and then running an incremental kmeans seeded from the split centers, accepting the kmeans result while
# it improves further). Terminates naturally once `best_solution` becomes perfect (the next call to
# `split_largest_cluster!` returns 0 because no cluster is too-large or too-wide) or all candidate clusters have been
# rejected.
function walk_split!(
    best_solution::KmeansSolution{T},
    current_solution::KmeansSolution{T},
    candidate_solution::KmeansSolution{T},
    perfect_candidates::Vector{SolutionCandidate},
    values_of_points::AbstractMatrix{<:AbstractFloat},
    weight_per_point::AbstractVector{<:Real},
    max_k::Integer,
    min_cluster_size::Real,
    max_cluster_size::Real,
    min_cluster_weight::Real,
    kmeans_rounds::Integer,
    sizes_buffers::KmeansSizesBuffers{T},
    kmeans_buffer_pool::Channel{KMeansBuffers{T}},
    dispersion_scratches_pool::Channel{DispersionScratches},
    dispersion_context::DispersionContext,
    rng::AbstractRNG,
)::Nothing where {T <: AbstractFloat}
    is_rejected_for_split_per_max_cluster = sizes_buffers.is_rejected_for_split_per_max_cluster
    @views fill!(is_rejected_for_split_per_max_cluster[1:best_solution.k], false)
    while best_solution.k < max_k
        # Split the largest non-rejected splittable cluster (too-large first, then too-wide).
        @views is_rejected_for_split_per_cluster = is_rejected_for_split_per_max_cluster[1:best_solution.k]
        split_cluster_index = split_largest_cluster!(
            candidate_solution,
            best_solution,
            is_rejected_for_split_per_cluster,
            values_of_points,
            weight_per_point,
            min_cluster_size,
            max_cluster_size,
            min_cluster_weight,
            kmeans_rounds,
            sizes_buffers,
            kmeans_buffer_pool,
            dispersion_scratches_pool,
            dispersion_context,
            rng,
        )
        if split_cluster_index == 0
            break  # No more candidate clusters to split.
        end

        if penalty(candidate_solution) < penalty(best_solution)
            copy_solution!(best_solution, candidate_solution)
            # The split appended a cluster, which isn't rejected.
            is_rejected_for_split_per_max_cluster[best_solution.k] = false
            if is_perfect(best_solution)
                push!(
                    perfect_candidates,
                    build_candidate_from_solution(
                        best_solution,
                        values_of_points,
                        weight_per_point,
                        min_cluster_size,
                        min_cluster_weight,
                    ),
                )
            end

            # We can re-K-means based on the split clusters to try and improve the solution. Pass `candidate_solution`'s
            # assignments + cluster dispersions as the reference - K is identical and the initial centers come from the
            # same source, so `rerun_kmeans!` can short-circuit dispersion for clusters whose membership did not move.
            rerun_kmeans!(
                current_solution,
                perfect_candidates,
                values_of_points,
                weight_per_point,
                @view(
                    candidate_solution.centers[1:candidate_solution.n_dims, 1:candidate_solution.k]
                )::AbstractMatrix{T},
                candidate_solution.k,
                min_cluster_size,
                max_cluster_size,
                min_cluster_weight,
                kmeans_rounds,
                kmeans_buffer_pool,
                dispersion_scratches_pool,
                dispersion_context,
                rng;
                reference_assignments = @view(candidate_solution.assignments[1:candidate_solution.n_points]),
                reference_cells_dispersion_per_cluster = @view(
                    candidate_solution.cells_dispersion_per_cluster[1:candidate_solution.k]
                ),
            )

            if penalty(current_solution) < penalty(best_solution)
                copy_solution!(best_solution, current_solution)  # UNTESTED
                # Cluster indices were reshuffled by K-means; rejected mask no longer corresponds.
                @views fill!(is_rejected_for_split_per_max_cluster[1:best_solution.k], false)  # UNTESTED
            end
        else
            # The split did not improve over the unsplit best: revert and mark this cluster rejected.
            is_rejected_for_split_per_max_cluster[split_cluster_index] = true  # UNTESTED
        end
    end
    return nothing
end

function kmeans_with_sizes_candidates(
    values_of_points::AbstractMatrix{T},
    weight_per_point::AbstractVector{<:Real},
    initial_k::Integer;
    max_k::Integer,
    min_cluster_size::Real,
    max_cluster_size::Real,
    min_cluster_weight::Real,
    kmeans_rounds::Integer,
    sizes_buffers::KmeansSizesBuffers{T},
    kmeans_buffer_pool::Channel{KMeansBuffers{T}},
    dispersion_scratches_pool::Channel{DispersionScratches},
    dispersion_context::DispersionContext,
    rng::AbstractRNG,
)::SolutionCandidates where {T <: AbstractFloat}
    @assert max_k >= initial_k
    @assert min_cluster_size >= 2
    @assert max_cluster_size >= 2 * min_cluster_size
    @assert min_cluster_weight > 0
    n_dims, n_points = size(values_of_points)
    @assert length(weight_per_point) == n_points

    best_solution = KmeansSolution{T}(;
        is_filled = false,
        n_dims,
        n_points,
        k = 0,
        n_too_tight = 0,
        n_too_small = 0,
        n_too_wide = 0,
        n_too_large = 0,
        centers = sizes_buffers.max_best_centers,
        assignments = sizes_buffers.max_best_assignments,
        counts = sizes_buffers.max_best_counts,
        weight_per_cluster = sizes_buffers.max_best_weight_per_cluster,
        cells_dispersion_per_cluster = sizes_buffers.max_best_cells_dispersion,
    )
    current_solution = KmeansSolution{T}(;
        is_filled = false,
        n_dims,
        n_points,
        k = 0,
        n_too_tight = 0,
        n_too_small = 0,
        n_too_wide = 0,
        n_too_large = 0,
        centers = sizes_buffers.max_current_centers,
        assignments = sizes_buffers.max_current_assignments,
        counts = sizes_buffers.max_current_counts,
        weight_per_cluster = sizes_buffers.max_current_weight_per_cluster,
        cells_dispersion_per_cluster = sizes_buffers.max_current_cells_dispersion,
    )
    candidate_solution = KmeansSolution{T}(;
        is_filled = false,
        n_dims,
        n_points,
        k = 0,
        n_too_tight = 0,
        n_too_small = 0,
        n_too_wide = 0,
        n_too_large = 0,
        centers = sizes_buffers.max_candidate_centers,
        assignments = sizes_buffers.max_candidate_assignments,
        counts = sizes_buffers.max_candidate_counts,
        weight_per_cluster = sizes_buffers.max_candidate_weight_per_cluster,
        cells_dispersion_per_cluster = sizes_buffers.max_candidate_cells_dispersion,
    )

    perfect_candidates = SolutionCandidate[]

    rerun_kmeans!(
        best_solution,
        perfect_candidates,
        values_of_points,
        weight_per_point,
        nothing,
        initial_k,
        min_cluster_size,
        max_cluster_size,
        min_cluster_weight,
        kmeans_rounds,
        kmeans_buffer_pool,
        dispersion_scratches_pool,
        dispersion_context,
        rng,
    )

    has_too_big = best_solution.n_too_wide + best_solution.n_too_large > 0
    has_too_tiny = best_solution.n_too_tight + best_solution.n_too_small > 0
    # No size issues -> both directions; only one kind of issue -> walk only the direction that fixes it; both at once
    # -> the direction walk is futile, leave it to the split loop.
    directions = if !has_too_big && !has_too_tiny
        [-1, +1]  # UNTESTED
    elseif has_too_big && !has_too_tiny
        [+1]  # UNTESTED
    elseif has_too_tiny && !has_too_big
        [-1]
    else
        Int[]
    end

    if !isempty(directions)
        walk_directions!(
            best_solution,
            current_solution,
            perfect_candidates,
            directions,
            values_of_points,
            weight_per_point,
            max_k,
            min_cluster_size,
            max_cluster_size,
            min_cluster_weight,
            kmeans_rounds,
            kmeans_buffer_pool,
            dispersion_scratches_pool,
            dispersion_context,
            rng,
        )
    end

    walk_split!(
        best_solution,
        current_solution,
        candidate_solution,
        perfect_candidates,
        values_of_points,
        weight_per_point,
        max_k,
        min_cluster_size,
        max_cluster_size,
        min_cluster_weight,
        kmeans_rounds,
        sizes_buffers,
        kmeans_buffer_pool,
        dispersion_scratches_pool,
        dispersion_context,
        rng,
    )

    @assert best_solution.is_filled

    if isempty(perfect_candidates)
        # No perfect found - take the best-by-penalty imperfect compromise as the lone candidate. This is the only
        # candidate that can contain too-small clusters, which are dissolved into the surviving ones.
        return SolutionCandidates(
            n_points,
            [
                build_candidate_from_solution(
                    best_solution,
                    values_of_points,
                    weight_per_point,
                    min_cluster_size,
                    min_cluster_weight,
                ),
            ],
        )
    end

    # Sort ascending by K so `candidates[1]` is the minimal-K baseline.
    sort!(perfect_candidates; by = candidate -> candidate.k)
    return SolutionCandidates(n_points, perfect_candidates)
end

# Build a `LocalClusters` from a `SolutionCandidate`. `block_cell_indices` is shared (not copied); the assignment vector
# is owned by the returned `LocalClusters`.
function build_local_clusters_from_candidate(  # UNTESTED
    candidate::SolutionCandidate,
    block_cell_indices::AbstractVector{<:Integer},
)::LocalClusters
    return LocalClusters(;
        n_clusters = candidate.k,
        block_cell_indices,
        cluster_index_per_block_cell = copy(candidate.assignments),
    )
end

"""
    compute_matrix_of_n_cells_per_prev_block_per_block!(;
        other_daf::DafWriter,
        prev_daf::DafReader,
        overwrite::Bool = false,
    )::Nothing

Compute and set [`matrix_of_n_cells_per_prev_block_per_block`](@ref). This counts, for each pair of a `prev_daf` block
and an `other_daf` block, the cells that are grouped in both. This will also copy [`prev_block_axis`](@ref) from the
`prev_daf` into the `other_daf` if needed.

# Other

$(CONTRACT1)

# Previous

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(;
    name = "other_daf",
    axes = [
        cell_axis(RequiredInput),
        metacell_axis(RequiredInput),
        block_axis(RequiredInput),
        prev_block_axis(GuaranteedOutput),
    ],
    data = [
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        matrix_of_n_cells_per_prev_block_per_block(CreatedOutput),
    ],
) Contract(;
    name = "prev_daf",
    axes = [cell_axis(RequiredInput), metacell_axis(RequiredInput), block_axis(RequiredInput)],
    data = [vector_of_metacell_per_cell(RequiredInput), vector_of_block_per_metacell(RequiredInput)],
) function compute_matrix_of_n_cells_per_prev_block_per_block!(;  # NOT COMPILED
    other_daf::DafWriter,
    prev_daf::DafReader,
    overwrite::Bool = false,
)::Nothing
    @assert is_same_axis(; first_daf = other_daf, second_daf = prev_daf, first_axis = "cell") (
        "the cells differ between `other_daf` and `prev_daf`"
    )

    if has_axis(other_daf, "prev_block")
        @assert is_same_axis(;
            first_daf = other_daf,
            second_daf = prev_daf,
            first_axis = "prev_block",
            second_axis = "block",
        )
    else
        copy_axis!(source = prev_daf, destination = other_daf, axis = "block", rename = "prev_block"; overwrite)
    end

    n_blocks = axis_length(other_daf, "block")
    n_prev_blocks = axis_length(prev_daf, "block")

    stored_block_index_per_cell = get_query(other_daf, "@ cell : metacell ?? 0 : block : index")
    stored_prev_block_index_per_cell = get_query(prev_daf, "@ cell : metacell ?? 0 : block : index")

    n_cells_per_prev_block_per_block = zeros(UInt32, n_prev_blocks, n_blocks)
    @barrier begin
        block_index_per_cell = stored_block_index_per_cell.array
        prev_block_index_per_cell = stored_prev_block_index_per_cell.array
        for (prev_block_index, block_index) in zip(prev_block_index_per_cell, block_index_per_cell)
            if prev_block_index > 0 && block_index > 0
                n_cells_per_prev_block_per_block[prev_block_index, block_index] += 1
            end
        end
    end

    set_matrix!(other_daf, "prev_block", "block", "n_cells", bestify(n_cells_per_prev_block_per_block); overwrite)

    return nothing
end

"""
    compute_matrix_of_n_cells_per_prev_block_type_per_block_type!(;
        other_daf::DafWriter,
        prev_daf::DafReader,
        overwrite::Bool = false,
    )::Nothing

Compute and set [`matrix_of_n_cells_per_prev_block_type_per_block_type`](@ref). This counts, for each pair of a
previous-round block type and an `other_daf` block type, the cells that are of both. The block type of a cell is the
type of the block of the metacell of the cell, so it reflects this repository's blocks rather than any per-cell type
annotation. The (shared) [`type_axis`](@ref) must be identical between the `prev_daf` and the `other_daf`.

# Other

$(CONTRACT1)

# Previous

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(;
    name = "other_daf",
    axes = [
        cell_axis(RequiredInput),
        metacell_axis(RequiredInput),
        block_axis(RequiredInput),
        type_axis(RequiredInput),
    ],
    data = [
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        vector_of_type_per_block(RequiredInput),
        matrix_of_n_cells_per_prev_block_type_per_block_type(CreatedOutput),
    ],
) Contract(;
    name = "prev_daf",
    axes = [
        cell_axis(RequiredInput),
        metacell_axis(RequiredInput),
        block_axis(RequiredInput),
        type_axis(RequiredInput),
    ],
    data = [
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        vector_of_type_per_block(RequiredInput),
    ],
) function compute_matrix_of_n_cells_per_prev_block_type_per_block_type!(;  # NOT COMPILED
    other_daf::DafWriter,
    prev_daf::DafReader,
    overwrite::Bool = false,
)::Nothing
    @assert is_same_axis(; first_daf = other_daf, second_daf = prev_daf, first_axis = "cell") (
        "the cells differ between `other_daf` and `prev_daf`"
    )
    @assert is_same_axis(; first_daf = other_daf, second_daf = prev_daf, first_axis = "type") (
        "the types differ between `other_daf` and `prev_daf`"
    )

    n_types = axis_length(other_daf, "type")

    stored_block_type_index_per_cell = get_query(other_daf, "@ cell : metacell ?? 0 : block : type ?? 0 : index")
    stored_prev_block_type_index_per_cell = get_query(prev_daf, "@ cell : metacell ?? 0 : block : type ?? 0 : index")

    n_cells_per_prev_block_type_per_block_type = zeros(UInt32, n_types, n_types)
    @barrier begin
        block_type_index_per_cell = stored_block_type_index_per_cell.array
        prev_block_type_index_per_cell = stored_prev_block_type_index_per_cell.array
        for (prev_block_type_index, block_type_index) in zip(prev_block_type_index_per_cell, block_type_index_per_cell)
            if prev_block_type_index > 0 && block_type_index > 0
                n_cells_per_prev_block_type_per_block_type[prev_block_type_index, block_type_index] += 1
            end
        end
    end

    set_matrix!(
        other_daf,
        "type",
        "type",
        "n_cells_by_block",
        bestify(n_cells_per_prev_block_type_per_block_type);
        overwrite,
    )

    return nothing
end

"""
    compute_matrix_of_n_cells_per_prev_metacell_type_per_metacell_type!(;
        other_daf::DafWriter,
        prev_daf::DafReader,
        overwrite::Bool = false,
    )::Nothing

Compute and set [`matrix_of_n_cells_per_prev_metacell_type_per_metacell_type`](@ref). This counts, for each pair of a
previous-round metacell type and an `other_daf` metacell type, the cells that are of both. The metacell type of a cell
is the type of the metacell of the cell. The (shared) [`type_axis`](@ref) must be identical between the `prev_daf` and
the `other_daf`.

# Other

$(CONTRACT1)

# Previous

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(;
    name = "other_daf",
    axes = [cell_axis(RequiredInput), metacell_axis(RequiredInput), type_axis(RequiredInput)],
    data = [
        vector_of_metacell_per_cell(RequiredInput),
        vector_of_type_per_metacell(RequiredInput),
        matrix_of_n_cells_per_prev_metacell_type_per_metacell_type(CreatedOutput),
    ],
) Contract(;
    name = "prev_daf",
    axes = [cell_axis(RequiredInput), metacell_axis(RequiredInput), type_axis(RequiredInput)],
    data = [vector_of_metacell_per_cell(RequiredInput), vector_of_type_per_metacell(RequiredInput)],
) function compute_matrix_of_n_cells_per_prev_metacell_type_per_metacell_type!(;  # NOT COMPILED
    other_daf::DafWriter,
    prev_daf::DafReader,
    overwrite::Bool = false,
)::Nothing
    @assert is_same_axis(; first_daf = other_daf, second_daf = prev_daf, first_axis = "cell") (
        "the cells differ between `other_daf` and `prev_daf`"
    )
    @assert is_same_axis(; first_daf = other_daf, second_daf = prev_daf, first_axis = "type") (
        "the types differ between `other_daf` and `prev_daf`"
    )

    n_types = axis_length(other_daf, "type")

    stored_metacell_type_index_per_cell = get_query(other_daf, "@ cell : metacell ?? 0 : type ?? 0 : index")
    stored_prev_metacell_type_index_per_cell = get_query(prev_daf, "@ cell : metacell ?? 0 : type ?? 0 : index")

    n_cells_per_prev_metacell_type_per_metacell_type = zeros(UInt32, n_types, n_types)
    @barrier begin
        metacell_type_index_per_cell = stored_metacell_type_index_per_cell.array
        prev_metacell_type_index_per_cell = stored_prev_metacell_type_index_per_cell.array
        for (prev_metacell_type_index, metacell_type_index) in
            zip(prev_metacell_type_index_per_cell, metacell_type_index_per_cell)
            if prev_metacell_type_index > 0 && metacell_type_index > 0
                n_cells_per_prev_metacell_type_per_metacell_type[prev_metacell_type_index, metacell_type_index] += 1
            end
        end
    end

    set_matrix!(
        other_daf,
        "type",
        "type",
        "n_cells_by_metacell",
        bestify(n_cells_per_prev_metacell_type_per_metacell_type);
        overwrite,
    )

    return nothing
end

# The total weighted crossings of the type flow for a given order, summed over all the consecutive-round transitions.
# Each transition is a list of edges; an edge connects a prev type (in the left column) to a type (in the right column)
# and weighs the number of cells with that prev type and type. Two edges cross when their endpoints are in the opposite
# order in the two columns, and such a crossing weighs the product of the two edges' cell counts. Both columns of every
# transition use the same order, given by `position_per_type`.
function total_type_flow_crossings(  # NOT COMPILED
    position_per_type::AbstractVector{<:Integer},
    prev_type_per_edge_per_transition::AbstractVector{Vector{Int}},
    type_per_edge_per_transition::AbstractVector{Vector{Int}},
    n_cells_per_edge_per_transition::AbstractVector{Vector{UInt64}},
)::UInt64
    total_crossings = UInt64(0)
    @inbounds for transition_index in eachindex(prev_type_per_edge_per_transition)
        prev_type_per_edge = prev_type_per_edge_per_transition[transition_index]
        type_per_edge = type_per_edge_per_transition[transition_index]
        n_cells_per_edge = n_cells_per_edge_per_transition[transition_index]
        n_edges = length(prev_type_per_edge)
        for first_edge_index in 1:(n_edges - 1)
            first_left_position = position_per_type[prev_type_per_edge[first_edge_index]]
            first_right_position = position_per_type[type_per_edge[first_edge_index]]
            first_n_cells = n_cells_per_edge[first_edge_index]
            for second_edge_index in (first_edge_index + 1):n_edges
                second_left_position = position_per_type[prev_type_per_edge[second_edge_index]]
                second_right_position = position_per_type[type_per_edge[second_edge_index]]
                if (first_left_position - second_left_position) * (first_right_position - second_right_position) < 0
                    total_crossings += first_n_cells * n_cells_per_edge[second_edge_index]
                end
            end
        end
    end
    return total_crossings
end

# Fill `position_per_type` with the inverse of the `type_per_position` order (the position holding each type).
function fill_position_per_type!(  # NOT COMPILED
    position_per_type::AbstractVector{<:Integer},
    type_per_position::AbstractVector{<:Integer},
)::Nothing
    @inbounds for position in eachindex(type_per_position)
        position_per_type[type_per_position[position]] = position
    end
    return nothing
end

# Fill `target_per_position` with the order obtained from `source_per_position` by moving the type at `from_position` to
# `to_position`, shifting the types in between by one place.
function fill_type_flow_insertion!(  # NOT COMPILED
    target_per_position::AbstractVector{<:Integer},
    source_per_position::AbstractVector{<:Integer},
    from_position::Integer,
    to_position::Integer,
)::Nothing
    copyto!(target_per_position, source_per_position)
    moved_type = target_per_position[from_position]
    if from_position < to_position
        for position in from_position:(to_position - 1)
            target_per_position[position] = target_per_position[position + 1]
        end
    else
        for position in from_position:-1:(to_position + 1)
            target_per_position[position] = target_per_position[position - 1]
        end
    end
    target_per_position[to_position] = moved_type
    return nothing
end

# How many evaluated moves to lump into a single advance of the progress of the type order search.
MOVES_PROGRESS_CHUNK::Int = 100

# Improve the `type_per_position` order in place by repeatedly applying the best crossing-reducing move (exchanging the
# types at two positions, or moving one type to another position), until reaching a local optimum. Returns the local
# optimum's total weighted crossings. The other vectors are reused scratch buffers.
function hill_climb_type_flow_order!(  # NOT COMPILED
    type_per_position::AbstractVector{Int},
    position_per_type::AbstractVector{Int},
    prev_type_per_edge_per_transition::AbstractVector{Vector{Int}},
    type_per_edge_per_transition::AbstractVector{Vector{Int}},
    n_cells_per_edge_per_transition::AbstractVector{Vector{UInt64}},
    progress::Maybe{ProgressUnknown},
)::UInt64
    n_types = length(type_per_position)
    fill_position_per_type!(position_per_type, type_per_position)
    current_crossings = total_type_flow_crossings(
        position_per_type,
        prev_type_per_edge_per_transition,
        type_per_edge_per_transition,
        n_cells_per_edge_per_transition,
    )

    # The moves to consider, in a fixed order: first exchanging the types at each pair of positions, then moving the
    # type at each position to each other position.
    n_swaps = div(n_types * (n_types - 1), 2)
    n_moves = n_swaps + n_types * (n_types - 1)
    is_swap_per_move = Vector{Bool}(undef, n_moves)
    from_position_per_move = Vector{Int}(undef, n_moves)
    to_position_per_move = Vector{Int}(undef, n_moves)
    move_index = 0
    for first_position in 1:(n_types - 1)
        for second_position in (first_position + 1):n_types
            move_index += 1
            is_swap_per_move[move_index] = true
            from_position_per_move[move_index] = first_position
            to_position_per_move[move_index] = second_position
        end
    end
    for from_position in 1:n_types
        for to_position in 1:n_types
            if from_position != to_position
                move_index += 1
                is_swap_per_move[move_index] = false
                from_position_per_move[move_index] = from_position
                to_position_per_move[move_index] = to_position
            end
        end
    end
    @assert move_index == n_moves

    # Each move gets scratch of its own, which is much faster than repeatedly overwriting a single shared buffer.
    crossings_per_move = Vector{UInt64}(undef, n_moves)
    candidate_per_position_per_move = Matrix{Int}(undef, n_types, n_moves)
    position_per_type_per_move = Matrix{Int}(undef, n_types, n_moves)

    while true
        # Each move has scratch of its own rather than per-thread scratch, so the threads need not be sticky; this also
        # avoids the `@threads :static` of the default policy, which may not be nested in the loop over the restarts.
        parallel_loop_wo_rng(1:n_moves; nested = true, policy = :dynamic) do move_index
            @views candidate_per_position_of_move = candidate_per_position_per_move[:, move_index]
            @views position_per_type_of_move = position_per_type_per_move[:, move_index]

            from_position = from_position_per_move[move_index]
            to_position = to_position_per_move[move_index]
            if is_swap_per_move[move_index]
                copyto!(candidate_per_position_of_move, type_per_position)
                candidate_per_position_of_move[from_position], candidate_per_position_of_move[to_position] =
                    candidate_per_position_of_move[to_position], candidate_per_position_of_move[from_position]
            else
                fill_type_flow_insertion!(candidate_per_position_of_move, type_per_position, from_position, to_position)
            end

            fill_position_per_type!(position_per_type_of_move, candidate_per_position_of_move)
            crossings_per_move[move_index] = total_type_flow_crossings(
                position_per_type_of_move,
                prev_type_per_edge_per_transition,
                type_per_edge_per_transition,
                n_cells_per_edge_per_transition,
            )
            # Advance the progress in chunks, to avoid locking it for every single evaluated move.
            if progress !== nothing && move_index % MOVES_PROGRESS_CHUNK == 0
                next!(progress; step = MOVES_PROGRESS_CHUNK)
            end
            return nothing
        end

        # Pick the best move by scanning them in their fixed order, so ties are broken by the order of the moves.
        best_crossings = current_crossings
        best_move_index = 0
        for move_index in 1:n_moves
            if crossings_per_move[move_index] < best_crossings
                best_crossings = crossings_per_move[move_index]
                best_move_index = move_index
            end
        end

        if best_move_index == 0
            return current_crossings
        end

        @views copyto!(type_per_position, candidate_per_position_per_move[:, best_move_index])
        current_crossings = best_crossings
    end
end

# Compute a global order of the types (the 1-based position of each type) that minimizes the total weighted crossings of
# the type flow across all the consecutive-round transitions. Each transition is described by an `n_cells` matrix whose
# `[prev_type, type]` entry counts the cells of that prev type (left column) and type (right column). Since minimizing
# crossings is NP-hard, we use random-restart hill climbing using the exact crossing count, seeding one restart with the
# types ordered by their total number of cells.
function compute_global_flow_order_per_type(  # NOT COMPILED
    n_cells_per_prev_type_per_type_per_transition::AbstractVector{<:AbstractMatrix{<:Integer}};
    restarts::Integer,
    rng::AbstractRNG,
)::Vector{Int}
    @assert restarts >= 1
    @assert !isempty(n_cells_per_prev_type_per_type_per_transition)
    n_types = size(n_cells_per_prev_type_per_type_per_transition[1], 1)
    n_transitions = length(n_cells_per_prev_type_per_type_per_transition)

    prev_type_per_edge_per_transition = Vector{Vector{Int}}(undef, n_transitions)
    type_per_edge_per_transition = Vector{Vector{Int}}(undef, n_transitions)
    n_cells_per_edge_per_transition = Vector{Vector{UInt64}}(undef, n_transitions)
    total_cells_per_type = zeros(UInt64, n_types)
    for transition_index in 1:n_transitions
        n_cells_per_prev_block_type_per_block_type = n_cells_per_prev_type_per_type_per_transition[transition_index]
        @assert size(n_cells_per_prev_block_type_per_block_type) == (n_types, n_types)
        prev_type_per_edge = Int[]
        type_per_edge = Int[]
        n_cells_per_edge = UInt64[]
        for type in 1:n_types
            for prev_type in 1:n_types
                n_cells = UInt64(n_cells_per_prev_block_type_per_block_type[prev_type, type])
                if n_cells != 0
                    push!(prev_type_per_edge, prev_type)
                    push!(type_per_edge, type)
                    push!(n_cells_per_edge, n_cells)
                    total_cells_per_type[prev_type] += n_cells
                    total_cells_per_type[type] += n_cells
                end
            end
        end
        prev_type_per_edge_per_transition[transition_index] = prev_type_per_edge
        type_per_edge_per_transition[transition_index] = type_per_edge
        n_cells_per_edge_per_transition[transition_index] = n_cells_per_edge
    end

    seed_type_per_position = sortperm(total_cells_per_type; rev = true)

    crossings_per_restart = Vector{UInt64}(undef, restarts)
    type_per_position_per_restart = Vector{Int}[Vector{Int}(undef, n_types) for _ in 1:restarts]
    position_per_type_per_restart = Vector{Int}[Vector{Int}(undef, n_types) for _ in 1:restarts]

    # The hill climbing runs for an unknown number of rounds, so the progress is of the moves evaluated so far rather
    # than of a known total. It is shared by all the restarts, giving a single fine-grained view of the whole search.
    progress = DebugProgressUnknown(; group = :mcs_loops, desc = "global_flow_order_moves")

    parallel_loop_with_rng(
        1:restarts;
        rng,
        nesting = true,
        name = "compute_global_flow_order_per_type",
    ) do restart_index, rng
        type_per_position = type_per_position_per_restart[restart_index]
        if restart_index == 1
            copyto!(type_per_position, seed_type_per_position)
        else
            randperm!(rng, type_per_position)
        end
        crossings_per_restart[restart_index] = hill_climb_type_flow_order!(
            type_per_position,
            position_per_type_per_restart[restart_index],
            prev_type_per_edge_per_transition,
            type_per_edge_per_transition,
            n_cells_per_edge_per_transition,
            progress,
        )
        return nothing
    end

    best_type_per_position = type_per_position_per_restart[argmin(crossings_per_restart)]
    return invperm(best_type_per_position)
end

"""
    compute_vector_of_global_flow_order_per_type!(;
        final_daf::DafReader,
        daf_per_round::AbstractVector{<:DafReader},
        output_daf::DafWriter,
        restarts::Integer = 20,
        rng::AbstractRNG = default_rng(),
        overwrite::Bool = false,
    )::Nothing

Compute and set [`vector_of_global_flow_order_per_type`](@ref), a global order of the types minimizing the total
weighted crossings of the type flow across the sharpening rounds.

The `daf_per_round` are the repositories of the earlier rounds (rounds 0 to N-1) and `final_daf` is the last round
(round N); together they form the full sequence of rounds 0 to N, which must all share the same `type` axis. For each
consecutive pair of rounds we read both the [`matrix_of_n_cells_per_prev_block_type_per_block_type`](@ref) and the
[`matrix_of_n_cells_per_prev_metacell_type_per_metacell_type`](@ref) (the type flow from the previous round, by block
type and by metacell type) from the later round's repository, that is, from every repository except the first (round 0
has no previous round). Both matrices of a transition count the same cells, so they contribute crossings at the same
scale. We minimize the total crossings of both using random-restart hill climbing (`restarts` restarts, since the
problem is NP-hard) and write the resulting order into `output_daf`, which is typically the prev repository shared by
all the rounds, so that they all see the same order.

# Rounds

The contract below is that of `final_daf`. Each of the other repositories satisfies the same contract, except that the
two `n_cells` matrices are absent from the first (round 0).

$(CONTRACT1)

# Order

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(;
    name = "final_daf",
    axes = [type_axis(RequiredInput)],
    data = [
        matrix_of_n_cells_per_prev_block_type_per_block_type(RequiredInput),
        matrix_of_n_cells_per_prev_metacell_type_per_metacell_type(RequiredInput),
    ],
) Contract(;
    name = "output_daf",
    axes = [type_axis(RequiredInput)],
    data = [vector_of_global_flow_order_per_type(CreatedOutput)],
) function compute_vector_of_global_flow_order_per_type!(;  # NOT COMPILED
    final_daf::DafReader,
    @nospecialize(daf_per_round::AbstractVector{<:DafReader}),
    output_daf::DafWriter,
    restarts::Integer = 20,
    rng::AbstractRNG = default_rng(),
    overwrite::Bool = false,
)::Nothing
    @assert restarts >= 1
    n_rounds = length(daf_per_round)
    @assert n_rounds > 0

    for round_daf in daf_per_round
        @assert is_same_axis(; first_daf = round_daf, second_daf = final_daf, first_axis = "type") (
            "the types differ between the round repositories"
        )
    end
    @assert is_same_axis(; first_daf = output_daf, second_daf = final_daf, first_axis = "type") (
        "the types differ between the rounds and the output"
    )

    # The order minimizes the total crossings over both the by-block and by-metacell type-flow matrices of each
    # transition, which (up to a constant factor) is the average of the two.
    #
    # Both matrices of a transition count all the same cells, so they contribute crossings at the same scale and
    # neither needs to be weighted against the other.
    n_cells_per_prev_type_per_type_per_transition = AbstractMatrix{<:Integer}[]

    Base.@nospecializeinfer function push_type_flow!(  # NOT COMPILED
        @nospecialize(daf::DafReader),
        name::AbstractString,
    )::Nothing
        @assert has_matrix(daf, "type", "type", name) "missing the $(name) matrix"
        stored_n_cells_per_prev_type_per_type = get_matrix(daf, "type", "type", name)
        @barrier begin
            push!(n_cells_per_prev_type_per_type_per_transition, plain_array(stored_n_cells_per_prev_type_per_type))
        end
        return nothing
    end

    for round_index in 2:n_rounds
        push_type_flow!(daf_per_round[round_index], "n_cells_by_block")
        push_type_flow!(daf_per_round[round_index], "n_cells_by_metacell")
    end
    push_type_flow!(final_daf, "n_cells_by_block")
    push_type_flow!(final_daf, "n_cells_by_metacell")

    global_flow_order_per_type =
        compute_global_flow_order_per_type(n_cells_per_prev_type_per_type_per_transition; restarts, rng)
    set_vector!(output_daf, "type", "global_flow_order", UInt32.(global_flow_order_per_type); overwrite)

    return nothing
end

end  # module
