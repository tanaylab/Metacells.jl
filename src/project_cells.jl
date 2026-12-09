"""
Project cells on an atlas with modules.
"""
module ProjectCells

export compute_cells_projection!
export compute_vector_of_correlation_between_cells_and_projected_metacells!
export compute_matrix_of_correlation_between_neighborhood_cells_and_projected_metacells_per_gene_per_projected_block!
export compute_tensor_of_UMIs_per_block_per_module_per_metacell!

using Base.Threads
using DataAxesFormats
using LinearAlgebra
using LoopVectorization
using ProgressMeter
using SparseArrays
using StatsBase
using TanayLabUtilities

using ..AnalyzeCells
using ..AnalyzeModules
using ..Contracts
using ..Defaults
using ..SharpenMetacells

import Metacells.AnalyzeBlocks.closest_block_index_per_cell
import Metacells.AnalyzeCells.fill_dense_column!
import Metacells.AnalyzeCells.n_neighborhood_cells_per_target_block
import Metacells.AnalyzeModules.compute_std_fraction_regularization_per_block
import Metacells.AnalyzeModules.floored_distance_variance
import Metacells.AnalyzeModules.regularized_module_z_score
import Metacells.Contracts.require_sparse_matrix
import Metacells.SharpenMetacells.add_chunk_instance_UMIs!
import Metacells.SharpenMetacells.chunk_instances
import Metacells.SharpenMetacells.ChunkedGeneInstances
import Metacells.SharpenMetacells.collect_total_found_modules
import Metacells.SharpenMetacells.is_outlier_fold

# Needed because of JET:
import Metacells.Contracts.block_axis
import Metacells.Contracts.cell_axis
import Metacells.Contracts.gene_axis
import Metacells.Contracts.matrix_of_UMIs_per_gene_per_cell
import Metacells.Contracts.matrix_of_UMIs_per_gene_per_metacell
import Metacells.Contracts.matrix_of_correlation_between_neighborhood_cells_and_projected_metacells_per_gene_per_projected_block
import Metacells.Contracts.matrix_of_is_found_per_module_per_block
import Metacells.Contracts.matrix_of_is_in_neighborhood_per_block_per_block
import Metacells.Contracts.matrix_of_is_neighborhood_marker_per_gene_per_block
import Metacells.Contracts.matrix_of_linear_fraction_per_gene_per_block
import Metacells.Contracts.matrix_of_mean_linear_fraction_in_environment_cells_per_module_per_block
import Metacells.Contracts.matrix_of_module_per_gene_per_block
import Metacells.Contracts.matrix_of_std_linear_fraction_in_environment_cells_per_module_per_block
import Metacells.Contracts.metacell_axis
import Metacells.Contracts.module_axis
import Metacells.Contracts.projected_block_axis
import Metacells.Contracts.tensor_of_mean_cells_z_score_per_block_per_module_per_metacell
import Metacells.Contracts.tensor_of_UMIs_per_block_per_module_per_metacell
import Metacells.Contracts.vector_of_block_per_metacell
import Metacells.Contracts.vector_of_correlation_between_cells_and_projected_metacells_per_gene
import Metacells.Contracts.vector_of_is_deviant_per_cell
import Metacells.Contracts.vector_of_is_excluded_per_cell
import Metacells.Contracts.vector_of_is_excluded_per_gene
import Metacells.Contracts.vector_of_is_lateral_per_gene
import Metacells.Contracts.vector_of_is_marker_per_gene
import Metacells.Contracts.vector_of_mean_euclidean_modules_cells_distance_per_metacell
import Metacells.Contracts.vector_of_metacell_modules_z_score_per_cell
import Metacells.Contracts.vector_of_metacell_per_cell
import Metacells.Contracts.vector_of_n_neighborhood_cells_per_block
import Metacells.Contracts.vector_of_projected_block_per_cell
import Metacells.Contracts.vector_of_projected_metacell_per_cell
import Metacells.Contracts.vector_of_projected_modules_z_score_per_cell
import Metacells.Contracts.vector_of_std_euclidean_modules_cells_distance_per_metacell
import Metacells.Contracts.vector_of_total_neighborhood_UMIs_per_block
import Metacells.Contracts.vector_of_total_UMIs_per_cell
import Metacells.Contracts.vector_of_total_UMIs_per_metacell

"""
    compute_tensor_of_UMIs_per_block_per_module_per_metacell!(
        daf::DafWriter;
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`tensor_of_UMIs_per_block_per_module_per_metacell`](@ref). The UMIs of each found module of each block
in each metacell are the sum of the UMIs of the module's genes. The modules that aren't found have no UMIs.

$(CONTRACT)
"""
@logged :mcs_ops @computation Contract(
    axes = [
        block_axis(RequiredInput),
        metacell_axis(RequiredInput),
        module_axis(RequiredInput),
        gene_axis(RequiredInput),
    ],
    data = [
        matrix_of_is_found_per_module_per_block(RequiredInput),
        matrix_of_module_per_gene_per_block(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        tensor_of_UMIs_per_block_per_module_per_metacell(CreatedOutput),
    ],
) function compute_tensor_of_UMIs_per_block_per_module_per_metacell!(daf::DafWriter; overwrite::Bool = false)::Nothing
    name_per_block = axis_vector(daf, "block")
    is_found_per_module_per_block = plain_array(get_matrix(daf, "module", "block", "is_found"))

    total_found_modules = collect_total_found_modules(;
        is_found_per_module_per_block,
        module_index_per_gene_per_block = get_query(daf, "@ gene @ block :: module ?? 0 : index").array,
        name_per_block,
        name_per_module = axis_vector(daf, "module"),
    )
    foreach_UMIs_per_module_per_metacell_of_block(;
        UMIs_per_metacell_per_gene = get_matrix(daf, "metacell", "gene", "UMIs").array,
        is_found_per_module_per_block,
        gene_indices_per_total_found_module = total_found_modules.gene_indices_per_total_found_module,
    ) do block_index, UMIs_per_module_per_metacell
        set_matrix!(
            daf,
            "module",
            "metacell",
            "$(name_per_block[block_index])_UMIs",
            bestify(UMIs_per_module_per_metacell);
            overwrite,
        )
        return nothing
    end

    return nothing
end

# The number of found modules whose UMIs are summed together. This is enough modules to keep every thread busy, and the
# sums take only 4 bytes per metacell per module.
const BATCH_FOUND_MODULES = 1024

# Call `write_block` with the index of each block and its sparse (module, metacell) UMIs, in the order of the blocks.
# The UMIs of each found module are the sum of the UMIs of its genes in each metacell. The found modules are listed in
# `gene_indices_per_total_found_module`, block by block, each block's in the order of the module axis. The found
# modules of consecutive blocks are summed together, at most `max_batch_found_modules` of them unless a single block
# has more. The matrices of the blocks of a batch are then built in parallel, and given to `write_block` one at a time.
function foreach_UMIs_per_module_per_metacell_of_block(
    write_block::Function;
    UMIs_per_metacell_per_gene::AbstractMatrix{<:Integer},
    is_found_per_module_per_block::AbstractMatrix{Bool},
    gene_indices_per_total_found_module::AbstractVector{<:AbstractVector{<:Integer}},
    max_batch_found_modules::Integer = BATCH_FOUND_MODULES,
)::Nothing
    n_metacells = size(UMIs_per_metacell_per_gene, 1)
    n_modules, n_blocks = size(is_found_per_module_per_block)
    module_indices_per_block =
        Vector{Int}[findall(view(is_found_per_module_per_block, :, block_index)) for block_index in 1:n_blocks]
    n_found_modules_per_block = length.(module_indices_per_block)
    @assert sum(n_found_modules_per_block; init = 0) == length(gene_indices_per_total_found_module)
    last_total_found_module_index_per_block = cumsum(n_found_modules_per_block)
    total_found_module_indices_per_block = UnitRange{Int}[
        (last_total_found_module_index - n_found_modules + 1):last_total_found_module_index for
        (last_total_found_module_index, n_found_modules) in
        zip(last_total_found_module_index_per_block, n_found_modules_per_block)
    ]

    UMIs_per_metacell_per_batch_found_module =
        Matrix{UInt32}(undef, n_metacells, max(max_batch_found_modules, maximum(n_found_modules_per_block; init = 0)))

    first_batch_block_index = 1
    while first_batch_block_index <= n_blocks
        first_batch_total_found_module_index = first(total_found_module_indices_per_block[first_batch_block_index])
        last_batch_block_index = first_batch_block_index
        while last_batch_block_index < n_blocks &&
              last_total_found_module_index_per_block[last_batch_block_index + 1] -
              first_batch_total_found_module_index < max_batch_found_modules
            last_batch_block_index += 1
        end
        batch_block_indices = first_batch_block_index:last_batch_block_index
        batch_total_found_module_indices =
            first_batch_total_found_module_index:last_total_found_module_index_per_block[last_batch_block_index]

        if !isempty(batch_total_found_module_indices)
            compute_grouped_columns_reduction!(
                view(UMIs_per_metacell_per_batch_found_module, :, 1:length(batch_total_found_module_indices)),
                Sum(; type = UInt32),
                UMIs_per_metacell_per_gene,
                view(gene_indices_per_total_found_module, batch_total_found_module_indices),
            )
        end

        UMIs_per_module_per_metacell_per_batch_block =
            Vector{SparseMatrixCSC{UInt32}}(undef, length(batch_block_indices))
        parallel_loop_wo_rng(batch_block_indices; name = "UMIs_per_module_per_metacell_per_block") do block_index
            batch_found_module_positions =
                total_found_module_indices_per_block[block_index] .- (first_batch_total_found_module_index - 1)
            UMIs_per_module_per_metacell_per_batch_block[block_index - first(batch_block_indices) + 1] =
                sparse_UMIs_per_module_per_metacell(;
                    UMIs_per_metacell_per_found_module = view(
                        UMIs_per_metacell_per_batch_found_module,
                        :,
                        batch_found_module_positions,
                    ),
                    module_index_per_found_module = module_indices_per_block[block_index],
                    n_modules,
                )
            return nothing
        end

        for (batch_block_position, block_index) in enumerate(batch_block_indices)
            write_block(block_index, UMIs_per_module_per_metacell_per_batch_block[batch_block_position])
        end
        first_batch_block_index = last_batch_block_index + 1
    end

    return nothing
end

# The sparse (module, metacell) UMIs of a block, given the UMIs of its found modules. The other modules have no UMIs.
# The matrix has the index type `bestify` would choose for it.
function sparse_UMIs_per_module_per_metacell(;
    UMIs_per_metacell_per_found_module::AbstractMatrix{UInt32},
    module_index_per_found_module::AbstractVector{<:Integer},
    n_modules::Integer,
)::SparseMatrixCSC{UInt32}
    n_stored = count(!iszero, UMIs_per_metacell_per_found_module)
    return fill_sparse_UMIs_per_module_per_metacell(
        indtype_for_size(max(n_modules, n_stored));
        UMIs_per_metacell_per_found_module,
        module_index_per_found_module,
        n_modules,
        n_stored,
    )
end

function fill_sparse_UMIs_per_module_per_metacell(
    ::Type{I};
    UMIs_per_metacell_per_found_module::AbstractMatrix{UInt32},
    module_index_per_found_module::AbstractVector{<:Integer},
    n_modules::Integer,
    n_stored::Integer,
)::SparseMatrixCSC{UInt32, I} where {I <: Integer}
    n_metacells, n_found_modules = size(UMIs_per_metacell_per_found_module)
    colptr = Vector{I}(undef, n_metacells + 1)
    rowval = Vector{I}(undef, n_stored)
    nzval = Vector{UInt32}(undef, n_stored)
    colptr[1] = 1
    n_filled = 0
    @inbounds for metacell_index in 1:n_metacells
        for found_module_position in 1:n_found_modules
            UMIs = UMIs_per_metacell_per_found_module[metacell_index, found_module_position]
            if UMIs > 0
                n_filled += 1
                rowval[n_filled] = module_index_per_found_module[found_module_position]
                nzval[n_filled] = UMIs
            end
        end
        colptr[metacell_index + 1] = n_filled + 1
    end
    @assert n_filled == n_stored
    return SparseMatrixCSC(n_modules, n_metacells, colptr, rowval, nzval)
end

"""
    compute_cells_projection!(;
        query_daf::DafWriter,
        atlas_daf::DafReader,
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        std_UMIs_regularization::AbstractFloat = $(DEFAULT.std_UMIs_regularization),
        min_outlier_fold::AbstractFloat = $(DEFAULT.min_outlier_fold),
        min_foreign_outlier_fold::AbstractFloat = $(DEFAULT.min_foreign_outlier_fold),
        outlier_UMIs_regularization::AbstractFloat = $(DEFAULT.outlier_UMIs_regularization),
        outlier_min_significant_UMIs::Integer = $(DEFAULT.outlier_min_significant_UMIs),
        max_modules_z_score::AbstractFloat = $(DEFAULT.max_modules_z_score),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set [`vector_of_projected_metacell_per_cell`](@ref), [`vector_of_projected_block_per_cell`](@ref),
[`vector_of_projected_modules_z_score_per_cell`](@ref) and [`vector_of_is_deviant_per_cell`](@ref). To pick the best
metacell in the `atlas_daf` for each cell of the `query_daf`, we:

  - Pick a provisional block for each cell. This is the block with the minimal Euclidean distance of the non-lateral
    marker genes. It is the cell's first current block.
  - Score the cell in the found modules of its current block, and find the metacell of the block's neighborhood with
    the closest Euclidean distance. The metacells of the other blocks the cell already visited are ignored.
  - If this metacell is in another block, that block becomes the current block, and we repeat.
  - Otherwise, we test whether the cell is deviant for it (see below). If it isn't, we choose it.
  - If the cell is deviant for it, we consider the second closest metacell in the same way.
  - We test at most two metacells for each cell. If the cell is deviant for both, or no metacell is left to consider,
    the cell is deviant. It is projected on the first metacell we tested.

The cell is deviant for a metacell if it would be an outlier of it. This uses the same rules
[`sharpen_metacells!`](@ref Metacells.SharpenMetacells.sharpen_metacells!) uses to detect outliers, with the same
parameters:

  - For every found module of every block of the atlas, we compare the actual UMIs of the module's genes in the cell
    to the expected UMIs. The expectation is the module's linear fraction in the metacell, times the cell's total
    UMIs. The fold is `abs(log2((actual + outlier_UMIs_regularization) / (expected + outlier_UMIs_regularization)))`.
    A fold counts only if the actual plus the expected UMIs are at least `outlier_min_significant_UMIs`. A counted
    fold makes the cell deviant if it exceeds `min_outlier_fold` for a module of the block of the metacell, or
    `min_foreign_outlier_fold` for a module of any other block.
  - The cell is also deviant if the z-score of its distance from the metacell (see below) exceeds
    `max_modules_z_score`.

In a self-projection, where the `query_daf` and the `atlas_daf` are the same, a cell may be tested against the
metacell it belongs to. Such a cell is tested punctuated, exactly as sharpening tests it. Its expected UMIs exclude
the cell's own UMIs from the metacell's UMIs. Its z-score is its [`vector_of_metacell_modules_z_score_per_cell`](@ref)
instead of the z-score of its distance.

Each cell is projected on its own, reading only its own column of the query's `UMIs`. The cells are read in a single
pass over the gene x cell layout.

The provisional block is picked using the log (base 2) of the expression of the marker genes, using the
`gene_fraction_regularization` to handle zero fractions. Unlike other fold factors, this does not require each gene to
be based on at least `MIN_SIGNIFICANT_GENE_UMIS`. A single cell has few UMIs of each gene, so such a floor would ignore
most of them. Instead, the high `gene_fraction_regularization` reduces the effect of genes with few UMIs. The metacells
are compared using the z-scores of the found modules, computed the same way sharpening computes them, using the same
`std_UMIs_regularization` (see [`compute_tensor_of_mean_cells_z_score_per_block_per_module_per_metacell!`](@ref)). Each
metacell is represented by the mean z-scores of its cells. The z-score of the distance between the cell and a metacell
is relative to the mean and standard deviation of the distances of the metacell's own cells (see
[`compute_stats_of_euclidean_modules_cells_distance_per_metacell!`](@ref)). The projected z-score is that of the
projected metacell.

Excluded query cells are not projected. Their projected metacell and block are empty, their z-score is infinite, and
they are not deviant.

# Query

$(CONTRACT1)

# Atlas

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(;
    name = "query_daf",
    axes = [cell_axis(RequiredInput), gene_axis(RequiredInput)],
    data = [
        vector_of_is_excluded_per_cell(RequiredInput),
        vector_of_metacell_per_cell(OptionalInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        vector_of_total_UMIs_per_cell(RequiredInput),
        vector_of_metacell_modules_z_score_per_cell(OptionalInput),
        vector_of_projected_metacell_per_cell(CreatedOutput),
        vector_of_projected_modules_z_score_per_cell(CreatedOutput),
        vector_of_projected_block_per_cell(CreatedOutput),
        vector_of_is_deviant_per_cell(CreatedOutput),
    ],
) Contract(;
    name = "atlas_daf",
    axes = [
        metacell_axis(RequiredInput),
        block_axis(RequiredInput),
        gene_axis(RequiredInput),
        module_axis(RequiredInput),
    ],
    data = [
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_is_lateral_per_gene(RequiredInput),
        matrix_of_is_found_per_module_per_block(RequiredInput),
        matrix_of_module_per_gene_per_block(RequiredInput),
        matrix_of_mean_linear_fraction_in_environment_cells_per_module_per_block(RequiredInput),
        matrix_of_std_linear_fraction_in_environment_cells_per_module_per_block(RequiredInput),
        tensor_of_mean_cells_z_score_per_block_per_module_per_metacell(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        matrix_of_is_in_neighborhood_per_block_per_block(RequiredInput),
        matrix_of_linear_fraction_per_gene_per_block(RequiredInput),
        vector_of_block_per_metacell(RequiredInput),
        vector_of_total_UMIs_per_metacell(RequiredInput),
        vector_of_total_neighborhood_UMIs_per_block(RequiredInput),
        vector_of_n_neighborhood_cells_per_block(RequiredInput),
        vector_of_mean_euclidean_modules_cells_distance_per_metacell(RequiredInput),
        vector_of_std_euclidean_modules_cells_distance_per_metacell(RequiredInput),
    ],
) function compute_cells_projection!(;  # UNTESTED
    query_daf::DafWriter,
    atlas_daf::DafReader,
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_CELLS,
    std_UMIs_regularization::AbstractFloat = function_default(
        compute_tensor_of_mean_cells_z_score_per_block_per_module_per_metacell!,
        :std_UMIs_regularization,
    ),
    min_outlier_fold::AbstractFloat = function_default(sharpen_metacells!, :min_outlier_fold),
    min_foreign_outlier_fold::AbstractFloat = function_default(sharpen_metacells!, :min_foreign_outlier_fold),
    outlier_UMIs_regularization::AbstractFloat = function_default(sharpen_metacells!, :outlier_UMIs_regularization),
    outlier_min_significant_UMIs::Integer = function_default(sharpen_metacells!, :outlier_min_significant_UMIs),
    max_modules_z_score::AbstractFloat = function_default(sharpen_metacells!, :max_modules_z_score),
    overwrite::Bool = false,
)::Nothing
    @assert gene_fraction_regularization > 0
    @assert std_UMIs_regularization > 0
    @assert min_outlier_fold > 0
    @assert min_foreign_outlier_fold > 0
    @assert outlier_UMIs_regularization > 0
    @assert outlier_min_significant_UMIs >= 0
    @assert max_modules_z_score > 0
    gene_fraction_regularization = Float32(gene_fraction_regularization)
    deviance_thresholds = DevianceThresholds(
        exp2(Float64(min_outlier_fold)),
        exp2(Float64(min_foreign_outlier_fold)),
        Float64(outlier_UMIs_regularization),
        Int(outlier_min_significant_UMIs),
        Float64(max_modules_z_score),
    )
    query_gene_index_per_atlas_pertinent_marker, query_gene_index_per_atlas_gene =
        map_query_atlas_genes(; query_daf, atlas_daf)
    projection_atlas = load_projection_atlas(;
        query_daf,
        atlas_daf,
        query_gene_index_per_atlas_pertinent_marker,
        query_gene_index_per_atlas_gene,
        gene_fraction_regularization,
        std_UMIs_regularization,
    )

    is_excluded_per_query_cell = plain_array(get_vector(query_daf, "cell", "is_excluded"))
    total_UMIs_per_query_cell = plain_array(get_vector(query_daf, "cell", "total_UMIs"))
    UMIs_per_query_gene_per_query_cell = get_matrix(query_daf, "gene", "cell", "UMIs")
    require_sparse_matrix(query_daf, "gene", "cell", "UMIs", UMIs_per_query_gene_per_query_cell)

    n_query_cells = length(is_excluded_per_query_cell)
    indices_of_included_query_cells = findall(.!is_excluded_per_query_cell)
    projected_metacell_index_per_query_cell = zeros(UInt32, n_query_cells)
    # An unprojected cell keeps the `Inf` (approved, and documented in the contract).
    projected_modules_z_score_per_query_cell = fill(Inf32, n_query_cells)
    is_deviant_per_query_cell = zeros(Bool, n_query_cells)
    own_metacell_index_per_query_cell, metacell_modules_z_score_per_query_cell =
        own_metacells_of_query_cells(; query_daf, atlas_daf, n_query_cells)

    shifted_log_linear_fraction_per_block_per_pertinent_marker =
        projection_atlas.shifted_log_linear_fraction_per_block_per_pertinent_marker
    provisional_block_index_per_included_query_cell = closest_block_index_per_cell(;
        UMIs_per_gene_per_cell = UMIs_per_query_gene_per_query_cell,
        cell_indices = indices_of_included_query_cells,
        total_UMIs_per_cell = total_UMIs_per_query_cell,
        pertinent_marker_position_per_gene = projection_atlas.pertinent_marker_position_per_query_gene,
        shifted_log_linear_fraction_per_block_per_pertinent_marker,
        squared_norm_per_block = projection_atlas.squared_norm_per_block,
        gene_fraction_regularization,
        name = "provisional_block_per_query_cell",
    )

    n_blocks = length(projection_atlas.squared_norm_per_block)
    max_n_found_modules = maximum(projection_atlas.n_found_modules_per_block)
    n_included_query_cells = length(indices_of_included_query_cells)
    n_workers = max_worker_id(n_included_query_cells)
    max_n_candidate_metacells = maximum(length.(projection_atlas.indices_of_candidate_metacells_per_block))
    module_UMIs_per_found_module_per_worker = undef_vectors_per_worker(UInt32, max_n_found_modules, n_workers)
    z_score_per_found_module_per_worker =
        Vector{Float32}[Vector{Float32}(undef, max_n_found_modules) for _ in 1:n_workers]
    squared_distance_per_candidate_metacell_per_worker =
        undef_vectors_per_worker(Float64, max_n_candidate_metacells, n_workers)
    visited_block_indices_per_worker = Vector{Int}[Int[] for _ in 1:n_workers]
    actual_UMIs_per_chunk_instance_per_worker = Vector{UInt32}[
        zeros(UInt32, projection_atlas.chunked_query_gene_instances.n_chunk_instances) for _ in 1:n_workers
    ]
    is_visited_per_block_per_worker = Vector{Bool}[zeros(Bool, n_blocks) for _ in 1:n_workers]

    parallel_foreach_column_wo_rng(
        UMIs_per_query_gene_per_query_cell;
        columns = indices_of_included_query_cells,
        name = "cells_projection",
        progress = DebugProgress(n_included_query_cells; group = :mcs_loops, desc = "cells_projection"),
        progress_chunk = 100,
    ) do position, query_cell_index, UMIs_per_query_gene
        worker_id = current_worker_id(position, n_included_query_cells)
        query_gene_index_per_stored = SparseArrays.nonzeroinds(UMIs_per_query_gene)
        UMIs_per_stored = nonzeros(UMIs_per_query_gene)
        total_UMIs = total_UMIs_per_query_cell[query_cell_index]

        metacell_index, distance, is_deviant = projected_metacell_of_query_cell(
            projection_atlas,
            deviance_thresholds;
            provisional_block_index = provisional_block_index_per_included_query_cell[position],
            query_gene_index_per_stored,
            UMIs_per_stored,
            total_UMIs,
            own_metacell_index = own_metacell_index_per_query_cell[query_cell_index],
            own_modules_z_score = metacell_modules_z_score_per_query_cell[query_cell_index],
            actual_UMIs_per_chunk_instance = actual_UMIs_per_chunk_instance_per_worker[worker_id],
            module_UMIs_per_found_module = module_UMIs_per_found_module_per_worker[worker_id],
            z_score_per_found_module = z_score_per_found_module_per_worker[worker_id],
            squared_distance_per_candidate_metacell = squared_distance_per_candidate_metacell_per_worker[worker_id],
            visited_block_indices = visited_block_indices_per_worker[worker_id],
            is_visited_per_block = is_visited_per_block_per_worker[worker_id],
        )

        projected_metacell_index_per_query_cell[query_cell_index] = metacell_index
        projected_modules_z_score_per_query_cell[query_cell_index] =
            distance_modules_z_score(projection_atlas; metacell_index, distance)
        is_deviant_per_query_cell[query_cell_index] = is_deviant
        return nothing
    end

    n_deviant_query_cells = sum(is_deviant_per_query_cell)
    @debug (
        "Deviant cells: $(n_deviant_query_cells)" *
        " $(percent(n_deviant_query_cells, n_included_query_cells)) of the included cells"
    ) _group = :mcs_results

    name_per_metacell = axis_vector(atlas_daf, "metacell")
    block_per_metacell = plain_array(get_vector(atlas_daf, "metacell", "block"))
    projected_metacell_per_query_cell = AbstractString[
        metacell_index == 0 ? "" : name_per_metacell[metacell_index] for
        metacell_index in projected_metacell_index_per_query_cell
    ]
    projected_block_per_query_cell = AbstractString[
        metacell_index == 0 ? "" : block_per_metacell[metacell_index] for
        metacell_index in projected_metacell_index_per_query_cell
    ]

    set_vector!(query_daf, "cell", "projected_metacell", projected_metacell_per_query_cell; overwrite)
    set_vector!(
        query_daf,
        "cell",
        "projected_metacell_modules_z_score",
        projected_modules_z_score_per_query_cell;
        overwrite,
    )
    set_vector!(query_daf, "cell", "projected_block", projected_block_per_query_cell; overwrite)
    set_vector!(query_daf, "cell", "is_deviant", is_deviant_per_query_cell; overwrite)

    return nothing
end

function map_query_atlas_genes(;  # UNTESTED
    query_daf::DafReader,
    atlas_daf::DafReader,
)::Tuple{AbstractVector{<:Integer}, AbstractVector{<:Integer}}
    atlas_genes = axis_vector(atlas_daf, "gene")

    is_in_module_per_atlas_gene = atlas_daf["@ block @ gene :: module != '' >- Max"].array
    atlas_in_module_genes = atlas_genes[is_in_module_per_atlas_gene]
    axis_indices(query_daf, "gene", atlas_in_module_genes)

    is_pertinent_marker_per_atlas_gene =
        plain_array(get_vector(atlas_daf, "gene", "is_marker")) .&
        .!plain_array(get_vector(atlas_daf, "gene", "is_lateral"))
    atlas_pertinent_marker_genes = atlas_genes[is_pertinent_marker_per_atlas_gene]

    query_gene_index_per_atlas_pertinent_marker = axis_indices(query_daf, "gene", atlas_pertinent_marker_genes)
    query_gene_index_per_atlas_gene = axis_indices(query_daf, "gene", atlas_genes; allow_missing = true)

    return query_gene_index_per_atlas_pertinent_marker, query_gene_index_per_atlas_gene
end

# The index of the metacell each query cell belongs to (0 if none), and its modules z-score in it. In a
# self-projection, each grouped cell is tested punctuated against its own metacell. Otherwise, no cell has one.
function own_metacells_of_query_cells(;  # UNTESTED
    query_daf::DafReader,
    atlas_daf::DafReader,
    n_query_cells::Integer,
)::Tuple{AbstractVector{<:Integer}, AbstractVector{<:AbstractFloat}}
    query_base_daf = query_daf
    if query_base_daf isa DataAxesFormats.Contracts.ContractDaf
        query_base_daf = query_base_daf.daf
    end
    atlas_base_daf = atlas_daf
    if atlas_base_daf isa DataAxesFormats.Contracts.ContractDaf
        atlas_base_daf = atlas_base_daf.daf
    end

    if query_base_daf === atlas_base_daf
        own_metacell_index_per_query_cell = axis_indices(
            atlas_daf,
            "metacell",
            plain_array(get_vector(query_daf, "cell", "metacell"));
            allow_empty = true,
        )
        metacell_modules_z_score_per_query_cell = plain_array(get_vector(query_daf, "cell", "metacell_modules_z_score"))
        return own_metacell_index_per_query_cell, metacell_modules_z_score_per_query_cell
    else
        return zeros(Int, n_query_cells), zeros(Float32, n_query_cells)
    end
end

# What projecting a query cell needs from the atlas, indexed by the query's genes.
struct ProjectionAtlas
    # The position of each query gene among the atlas's pertinent markers (0 if it isn't one).
    pertinent_marker_position_per_query_gene::Vector{Int32}
    # The `log2(1 + fraction / regularization)` of each pertinent marker in each block.
    shifted_log_linear_fraction_per_block_per_pertinent_marker::Matrix{Float32}
    squared_norm_per_block::Vector{Float64}
    # The position of each query gene among the atlas genes in some module (0 if it is in none).
    module_gene_position_per_query_gene::Vector{Int32}
    # The position of each module gene's module among the found modules of each block (0 if it isn't found there).
    found_module_position_per_module_gene_per_block::Matrix{UInt16}
    n_found_modules_per_block::Vector{Int}
    mean_linear_fraction_in_environment_cells_per_found_module_per_block::Matrix{Float32}
    std_linear_fraction_in_environment_cells_per_found_module_per_block::Matrix{Float32}
    std_fraction_regularization_per_block::Vector{Float32}
    # The metacells of each block's neighborhood, and their mean z-scores in the block's found modules.
    indices_of_candidate_metacells_per_block::Vector{Vector{Int}}
    mean_cells_z_score_per_found_module_per_candidate_metacell_per_block::Vector{Matrix{Float32}}
    block_index_per_metacell::Vector{Int}
    mean_euclidean_modules_cells_distance_per_metacell::Vector{Float32}
    std_euclidean_modules_cells_distance_per_metacell::Vector{Float32}
    # The found modules of all the blocks (as in `collect_total_found_modules`), and their UMIs in each metacell.
    block_index_per_total_found_module::Vector{UInt32}
    module_UMIs_per_total_found_module_per_metacell::Matrix{UInt32}
    # The total found modules each query gene is in.
    chunked_query_gene_instances::ChunkedGeneInstances
    total_UMIs_per_metacell::Vector{UInt64}
end

function load_projection_atlas(;  # UNTESTED
    query_daf::DafReader,
    atlas_daf::DafReader,
    query_gene_index_per_atlas_pertinent_marker::AbstractVector{<:Integer},
    query_gene_index_per_atlas_gene::AbstractVector{<:Integer},
    gene_fraction_regularization::AbstractFloat,
    std_UMIs_regularization::AbstractFloat,
)::ProjectionAtlas
    n_query_genes = axis_length(query_daf, "gene")
    n_blocks = axis_length(atlas_daf, "block")
    n_modules = axis_length(atlas_daf, "module")
    name_per_block = axis_vector(atlas_daf, "block")

    pertinent_marker_position_per_query_gene = zeros(Int32, n_query_genes)
    pertinent_marker_position_per_query_gene[query_gene_index_per_atlas_pertinent_marker] .=
        1:length(query_gene_index_per_atlas_pertinent_marker)

    # As in `compute_vector_of_block_closest_by_pertinent_markers_per_cell!`: the distances use
    # `log2(1 + fraction / regularization)`, so zero fractions stay zero and each query cell's work is proportional to
    # its non-zero UMIs, and the `|cell|^2` term of the squared distance is skipped as it is the same for all blocks.
    linear_fraction_per_block_per_pertinent_marker =
        atlas_daf["@ block @ gene [ is_marker & ! is_lateral ] :: linear_fraction"].array
    shifted_log_linear_fraction_per_block_per_pertinent_marker =
        log2.(1 .+ plain_array(densify(linear_fraction_per_block_per_pertinent_marker)) ./ gene_fraction_regularization)
    squared_norm_per_block =
        vec(sum(value -> Float64(value)^2, shifted_log_linear_fraction_per_block_per_pertinent_marker; dims = 2))

    module_index_per_atlas_gene_per_block = get_query(atlas_daf, "@ gene @ block :: module ?? 0 : index").array
    is_found_per_module_per_block = plain_array(get_matrix(atlas_daf, "module", "block", "is_found"))
    is_in_neighborhood_per_other_block_per_base_block =
        plain_array(get_matrix(atlas_daf, "block", "block", "is_in_neighborhood"))
    block_index_per_metacell = Vector{Int}(get_query(atlas_daf, "@ metacell : block : index").array)
    mean_linear_fraction_in_environment_cells_per_module_per_block =
        plain_array(get_matrix(atlas_daf, "module", "block", "mean_linear_fraction_in_environment_cells"))
    std_linear_fraction_in_environment_cells_per_module_per_block =
        plain_array(get_matrix(atlas_daf, "module", "block", "std_linear_fraction_in_environment_cells"))

    indices_of_module_atlas_genes = findall(vec(any(module_index_per_atlas_gene_per_block .> 0; dims = 2)))
    n_module_genes = length(indices_of_module_atlas_genes)
    query_gene_index_per_module_gene = query_gene_index_per_atlas_gene[indices_of_module_atlas_genes]
    module_gene_position_per_query_gene = zeros(Int32, n_query_genes)
    module_gene_position_per_query_gene[query_gene_index_per_module_gene] .= 1:n_module_genes

    n_found_modules_per_block = vec(sum(is_found_per_module_per_block; dims = 1))
    max_n_found_modules = maximum(n_found_modules_per_block)
    found_module_position_per_module_gene_per_block = zeros(UInt16, n_module_genes, n_blocks)
    mean_linear_fraction_in_environment_cells_per_found_module_per_block = zeros(Float32, max_n_found_modules, n_blocks)
    std_linear_fraction_in_environment_cells_per_found_module_per_block = zeros(Float32, max_n_found_modules, n_blocks)
    indices_of_candidate_metacells_per_block = Vector{Vector{Int}}(undef, n_blocks)
    mean_cells_z_score_per_found_module_per_candidate_metacell_per_block = Vector{Matrix{Float32}}(undef, n_blocks)

    n_total_found_modules = sum(n_found_modules_per_block)
    block_index_per_total_found_module = Vector{UInt32}(undef, n_total_found_modules)
    total_found_module_indices_per_query_gene = Vector{Int32}[Int32[] for _ in 1:n_query_genes]
    first_total_found_module_index = 1

    found_module_position_per_module = zeros(UInt16, n_modules)
    for block_index in 1:n_blocks
        indices_of_found_modules = findall(view(is_found_per_module_per_block, :, block_index))
        n_found_modules = length(indices_of_found_modules)
        @assert n_found_modules > 0

        found_module_position_per_module .= 0
        found_module_position_per_module[indices_of_found_modules] .= 1:n_found_modules
        fill_found_module_position_per_module_gene!(
            view(found_module_position_per_module_gene_per_block, :, block_index),
            view(module_index_per_atlas_gene_per_block, :, block_index),
            indices_of_module_atlas_genes,
            found_module_position_per_module,
        )

        mean_linear_fraction_in_environment_cells_per_found_module_per_block[1:n_found_modules, block_index] .=
            view(mean_linear_fraction_in_environment_cells_per_module_per_block, indices_of_found_modules, block_index)
        std_linear_fraction_in_environment_cells_per_found_module_per_block[1:n_found_modules, block_index] .=
            view(std_linear_fraction_in_environment_cells_per_module_per_block, indices_of_found_modules, block_index)
        @assert all(
            std_linear_fraction_in_environment_cells_per_found_module_per_block[1:n_found_modules, block_index] .> 0,
        )

        # A block is always in its own neighborhood, so its own metacells are among the candidates.
        indices_of_candidate_metacells =
            findall(view(is_in_neighborhood_per_other_block_per_base_block, :, block_index)[block_index_per_metacell])
        indices_of_candidate_metacells_per_block[block_index] = indices_of_candidate_metacells
        mean_cells_z_score_per_module_per_metacell = plain_array(
            get_matrix(atlas_daf, "module", "metacell", "$(name_per_block[block_index])_mean_cells_z_score"),
        )
        mean_cells_z_score_per_found_module_per_candidate_metacell_per_block[block_index] = Matrix{Float32}(
            mean_cells_z_score_per_module_per_metacell[indices_of_found_modules, indices_of_candidate_metacells],
        )

        # The found modules of each block are consecutive total found modules, in the order of the module axis.
        indices_of_block_total_found_modules =
            first_total_found_module_index:(first_total_found_module_index + n_found_modules - 1)
        block_index_per_total_found_module[indices_of_block_total_found_modules] .= block_index
        for (module_gene_position, query_gene_index) in enumerate(query_gene_index_per_module_gene)
            found_module_position = found_module_position_per_module_gene_per_block[module_gene_position, block_index]
            if found_module_position > 0
                push!(
                    total_found_module_indices_per_query_gene[query_gene_index],
                    first_total_found_module_index + found_module_position - 1,
                )
            end
        end
        first_total_found_module_index += n_found_modules
    end
    @assert first_total_found_module_index == n_total_found_modules + 1

    total_found_modules = collect_total_found_modules(;
        is_found_per_module_per_block,
        module_index_per_gene_per_block = module_index_per_atlas_gene_per_block,
        name_per_block,
        name_per_module = axis_vector(atlas_daf, "module"),
    )
    module_UMIs_per_total_found_module_per_metacell = sum_module_UMIs_per_metacell(;
        UMIs_per_atlas_gene_per_metacell = get_matrix(atlas_daf, "gene", "metacell", "UMIs").array,
        gene_indices_per_total_found_module = total_found_modules.gene_indices_per_total_found_module,
    )

    return ProjectionAtlas(
        pertinent_marker_position_per_query_gene,
        shifted_log_linear_fraction_per_block_per_pertinent_marker,
        squared_norm_per_block,
        module_gene_position_per_query_gene,
        found_module_position_per_module_gene_per_block,
        n_found_modules_per_block,
        mean_linear_fraction_in_environment_cells_per_found_module_per_block,
        std_linear_fraction_in_environment_cells_per_found_module_per_block,
        compute_std_fraction_regularization_per_block(atlas_daf; std_UMIs_regularization),
        indices_of_candidate_metacells_per_block,
        mean_cells_z_score_per_found_module_per_candidate_metacell_per_block,
        block_index_per_metacell,
        Vector{Float32}(plain_array(get_vector(atlas_daf, "metacell", "mean_euclidean_modules_cells_distance"))),
        Vector{Float32}(plain_array(get_vector(atlas_daf, "metacell", "std_euclidean_modules_cells_distance"))),
        block_index_per_total_found_module,
        module_UMIs_per_total_found_module_per_metacell,
        ChunkedGeneInstances(total_found_module_indices_per_query_gene; n_instances = n_total_found_modules),
        Vector{UInt64}(plain_array(get_vector(atlas_daf, "metacell", "total_UMIs"))),
    )
end

# The UMIs of each total found module (the sum of its genes) in each metacell. Each metacell's (gene, metacell) column
# is read once into a dense per-worker buffer. The module sums are then written into the metacell's column.
function sum_module_UMIs_per_metacell(;
    UMIs_per_atlas_gene_per_metacell::AbstractMatrix{<:Integer},
    gene_indices_per_total_found_module::AbstractVector{<:AbstractVector{<:Integer}},
)::Matrix{UInt32}
    n_total_found_modules = length(gene_indices_per_total_found_module)
    n_atlas_genes, n_metacells = size(UMIs_per_atlas_gene_per_metacell)

    UMIs_per_atlas_gene_per_worker =
        undef_vectors_per_worker(eltype(UMIs_per_atlas_gene_per_metacell), n_atlas_genes, max_worker_id(n_metacells))
    module_UMIs_per_total_found_module_per_metacell = Matrix{UInt32}(undef, n_total_found_modules, n_metacells)

    parallel_foreach_column_wo_rng(
        UMIs_per_atlas_gene_per_metacell;
        name = "module_UMIs_per_total_found_module_per_metacell",
    ) do position, metacell_index, UMIs_per_atlas_gene_column
        UMIs_per_atlas_gene = UMIs_per_atlas_gene_per_worker[current_worker_id(position, n_metacells)]
        fill_dense_column!(UMIs_per_atlas_gene, UMIs_per_atlas_gene_column)
        @inbounds for (total_found_module_index, atlas_gene_indices) in enumerate(gene_indices_per_total_found_module)
            module_UMIs = UInt64(0)
            for atlas_gene_index in atlas_gene_indices
                module_UMIs += UMIs_per_atlas_gene[atlas_gene_index]
            end
            @assert module_UMIs <= typemax(UInt32)
            module_UMIs_per_total_found_module_per_metacell[total_found_module_index, metacell_index] = module_UMIs
        end
        return nothing
    end

    return module_UMIs_per_total_found_module_per_metacell
end

# Fill the position of the module of each of the `indices_of_module_atlas_genes` among the found modules of a block (0
# if the gene is in no module of the block).
function fill_found_module_position_per_module_gene!(  # UNTESTED
    found_module_position_per_module_gene::AbstractVector{<:Unsigned},
    module_index_per_atlas_gene::AbstractVector{<:Integer},
    indices_of_module_atlas_genes::AbstractVector{<:Integer},
    found_module_position_per_module::AbstractVector{<:Unsigned},
)::Nothing
    for (module_gene_position, atlas_gene_index) in enumerate(indices_of_module_atlas_genes)
        module_index = module_index_per_atlas_gene[atlas_gene_index]
        if module_index > 0
            found_module_position_per_module_gene[module_gene_position] = found_module_position_per_module[module_index]
        end
    end
    return nothing
end

# The z-scores of the query cell in the found modules of a block. This is the formula of
# `compute_z_score_per_found_module_per_region_cell!`, for a single cell.
function compute_z_score_per_found_module_of_query_cell!(
    projection_atlas::ProjectionAtlas;
    block_index::Integer,
    query_gene_index_per_stored::AbstractVector{<:Integer},
    UMIs_per_stored::AbstractVector{<:Integer},
    total_UMIs::Integer,
    module_UMIs_per_found_module::AbstractVector{UInt32},
    z_score_per_found_module::AbstractVector{Float32},
)::Nothing
    module_gene_position_per_query_gene = projection_atlas.module_gene_position_per_query_gene
    found_module_position_per_module_gene_per_block = projection_atlas.found_module_position_per_module_gene_per_block

    module_UMIs_per_found_module .= 0
    @inbounds for stored_index in eachindex(query_gene_index_per_stored)
        module_gene_position = module_gene_position_per_query_gene[query_gene_index_per_stored[stored_index]]
        if module_gene_position > 0
            found_module_position = found_module_position_per_module_gene_per_block[module_gene_position, block_index]
            if found_module_position > 0
                module_UMIs_per_found_module[found_module_position] += UMIs_per_stored[stored_index]
            end
        end
    end

    std_fraction_regularization = projection_atlas.std_fraction_regularization_per_block[block_index]
    @inbounds for found_module_position in eachindex(z_score_per_found_module)
        mean_linear_fraction = projection_atlas.mean_linear_fraction_in_environment_cells_per_found_module_per_block[
            found_module_position,
            block_index,
        ]
        std_linear_fraction = projection_atlas.std_linear_fraction_in_environment_cells_per_found_module_per_block[
            found_module_position,
            block_index,
        ]
        z_score_per_found_module[found_module_position] = regularized_module_z_score(
            module_UMIs_per_found_module[found_module_position],
            total_UMIs,
            mean_linear_fraction,
            std_linear_fraction,
            std_fraction_regularization,
        )
    end

    return nothing
end

# The thresholds of the deviance tests, as `compute_cells_projection!` describes them.
struct DevianceThresholds
    native_min_fold_ratio::Float64
    foreign_min_fold_ratio::Float64
    outlier_UMIs_regularization::Float64
    outlier_min_significant_UMIs::Int
    max_modules_z_score::Float64
end

# The z-score of the distance of a query cell from a metacell, relative to the distances of the metacell's own cells.
function distance_modules_z_score(projection_atlas::ProjectionAtlas; metacell_index::Integer, distance::Real)::Float32
    # The metacell's std is also floored at the rounding error of the query cell's own distance.
    std_distance = sqrt(
        floored_distance_variance(
            Float64(projection_atlas.std_euclidean_modules_cells_distance_per_metacell[metacell_index])^2,
            distance * distance,
        ),
    )
    if std_distance == 0
        # Identical to all the metacell's cells.
        return 0  # UNTESTED
    else
        return (distance - projection_atlas.mean_euclidean_modules_cells_distance_per_metacell[metacell_index]) /
               std_distance
    end
end

# Whether a query cell is deviant for a metacell, by its modules z-score, or by the fold of any total found module. If
# `is_own`, the cell belongs to the metacell, and is tested punctuated.
function is_deviant_for_metacell(
    projection_atlas::ProjectionAtlas,
    deviance_thresholds::DevianceThresholds;
    metacell_index::Integer,
    modules_z_score::Real,
    is_own::Bool,
    query_gene_index_per_stored::AbstractVector{<:Integer},
    UMIs_per_stored::AbstractVector{<:Integer},
    total_UMIs::Integer,
    actual_UMIs_per_chunk_instance::AbstractVector{UInt32},
)::Bool
    if modules_z_score > deviance_thresholds.max_modules_z_score
        return true
    end

    metacell_total_UMIs = Float64(projection_atlas.total_UMIs_per_metacell[metacell_index])
    if is_own
        baseline_total_UMIs = metacell_total_UMIs - total_UMIs
    else
        baseline_total_UMIs = metacell_total_UMIs
    end
    if baseline_total_UMIs <= 0
        return false  # UNTESTED
    end

    return is_any_module_fold_deviant(;
        query_gene_index_per_stored,
        UMIs_per_stored,
        chunked_query_gene_instances = projection_atlas.chunked_query_gene_instances,
        actual_UMIs_per_chunk_instance,
        module_UMIs_per_total_found_module = view(
            projection_atlas.module_UMIs_per_total_found_module_per_metacell,
            :,
            metacell_index,
        ),
        block_index_per_total_found_module = projection_atlas.block_index_per_total_found_module,
        metacell_block_index = projection_atlas.block_index_per_metacell[metacell_index],
        is_own,
        scale = total_UMIs / baseline_total_UMIs,
        native_min_fold_ratio = deviance_thresholds.native_min_fold_ratio,
        foreign_min_fold_ratio = deviance_thresholds.foreign_min_fold_ratio,
        outlier_UMIs_regularization = deviance_thresholds.outlier_UMIs_regularization,
        outlier_min_significant_UMIs = deviance_thresholds.outlier_min_significant_UMIs,
    )
end

# The metacell a query cell is projected on, its distance from it, and whether the cell is deviant. Starting at the
# provisional block, the cell is scored in the current block's found modules, against the metacells of the block's
# neighborhood, except for the metacells of the other visited blocks. If the nearest is in another block, the cell
# moves there. Otherwise, the cell is tested against it. If the cell is deviant for it, the second nearest is
# considered the same way. If the cell is deviant for two tested metacells, or no candidate is left, the cell is
# deviant, and settles on the first tested metacell. Distance ties are broken by the order of the candidates.
function projected_metacell_of_query_cell(
    projection_atlas::ProjectionAtlas,
    deviance_thresholds::DevianceThresholds;
    provisional_block_index::Integer,
    query_gene_index_per_stored::AbstractVector{<:Integer},
    UMIs_per_stored::AbstractVector{<:Integer},
    total_UMIs::Integer,
    own_metacell_index::Integer,
    own_modules_z_score::Real,
    actual_UMIs_per_chunk_instance::Vector{UInt32},
    module_UMIs_per_found_module::Vector{UInt32},
    z_score_per_found_module::Vector{Float32},
    squared_distance_per_candidate_metacell::Vector{Float64},
    visited_block_indices::Vector{Int},
    is_visited_per_block::Vector{Bool},
)::Tuple{Int, Float32, Bool}
    block_index_per_metacell = projection_atlas.block_index_per_metacell
    block_index = provisional_block_index
    for visited_block_index in visited_block_indices
        is_visited_per_block[visited_block_index] = false  # UNTESTED
    end
    empty!(visited_block_indices)
    n_tests = 0
    first_tested_metacell_index = 0
    first_tested_distance = Inf32

    while true
        push!(visited_block_indices, block_index)
        is_visited_per_block[block_index] = true
        n_found_modules = projection_atlas.n_found_modules_per_block[block_index]
        @views block_z_score_per_found_module = z_score_per_found_module[1:n_found_modules]
        compute_z_score_per_found_module_of_query_cell!(
            projection_atlas;
            block_index,
            query_gene_index_per_stored,
            UMIs_per_stored,
            total_UMIs,
            module_UMIs_per_found_module = view(module_UMIs_per_found_module, 1:n_found_modules),
            z_score_per_found_module = block_z_score_per_found_module,
        )

        indices_of_candidate_metacells = projection_atlas.indices_of_candidate_metacells_per_block[block_index]
        mean_cells_z_score_per_found_module_per_candidate_metacell =
            projection_atlas.mean_cells_z_score_per_found_module_per_candidate_metacell_per_block[block_index]
        n_candidate_metacells = length(indices_of_candidate_metacells)
        @views squared_distance_per_block_candidate_metacell =
            squared_distance_per_candidate_metacell[1:n_candidate_metacells]
        @check_turbo_vector(block_z_score_per_found_module)
        @check_turbo_matrix(mean_cells_z_score_per_found_module_per_candidate_metacell)
        @check_turbo_vector(squared_distance_per_block_candidate_metacell)
        @turbo for candidate_position in 1:n_candidate_metacells
            squared_distance = 0.0
            for found_module_position in 1:n_found_modules
                delta =
                    Float64(block_z_score_per_found_module[found_module_position]) - Float64(
                        mean_cells_z_score_per_found_module_per_candidate_metacell[
                            found_module_position,
                            candidate_position,
                        ],
                    )
                squared_distance += delta * delta
            end
            squared_distance_per_block_candidate_metacell[candidate_position] = squared_distance
        end

        # The `Inf`s only seed the minimums (approved). A block always has its own metacells among its candidates, and
        # none of them was tested yet, so the nearest position is set. The second nearest position may be 0.
        nearest_position = 0
        nearest_squared_distance = Inf
        second_nearest_position = 0
        second_nearest_squared_distance = Inf
        @inbounds for candidate_position in 1:n_candidate_metacells
            metacell_block_index = block_index_per_metacell[indices_of_candidate_metacells[candidate_position]]
            if metacell_block_index == block_index || !is_visited_per_block[metacell_block_index]
                squared_distance = squared_distance_per_block_candidate_metacell[candidate_position]
                if squared_distance < nearest_squared_distance
                    second_nearest_squared_distance = nearest_squared_distance
                    second_nearest_position = nearest_position
                    nearest_squared_distance = squared_distance
                    nearest_position = candidate_position
                elseif squared_distance < second_nearest_squared_distance
                    second_nearest_squared_distance = squared_distance
                    second_nearest_position = candidate_position
                end
            end
        end
        @assert nearest_position > 0

        next_block_index = 0
        for candidate_position in (nearest_position, second_nearest_position)
            if candidate_position == 0
                break
            end

            metacell_index = indices_of_candidate_metacells[candidate_position]
            metacell_block_index = block_index_per_metacell[metacell_index]
            if metacell_block_index != block_index
                next_block_index = metacell_block_index
                break
            end

            distance = Float32(sqrt(squared_distance_per_block_candidate_metacell[candidate_position]))
            is_own = metacell_index == own_metacell_index
            if is_own
                modules_z_score = own_modules_z_score
            else
                modules_z_score = distance_modules_z_score(projection_atlas; metacell_index, distance)
            end
            if !is_deviant_for_metacell(
                projection_atlas,
                deviance_thresholds;
                metacell_index,
                modules_z_score,
                is_own,
                query_gene_index_per_stored,
                UMIs_per_stored,
                total_UMIs,
                actual_UMIs_per_chunk_instance,
            )
                return metacell_index, distance, false
            end

            n_tests += 1
            if n_tests == 1
                first_tested_metacell_index = metacell_index
                first_tested_distance = distance
            else
                return first_tested_metacell_index, first_tested_distance, true
            end
        end

        if next_block_index == 0
            return first_tested_metacell_index, first_tested_distance, true
        end
        block_index = next_block_index
    end
end

# Whether any module flags a query cell as an outlier of a metacell, as `is_outlier_fold` decides for each.
# The expected UMIs of a module are its UMIs in the metacell, without the cell's own UMIs if `is_own`, times the
# `scale`. The cell's actual UMIs of the modules are summed from its stored genes, one chunk of the
# `chunked_query_gene_instances` at a time, in the `actual_UMIs_per_chunk_instance`. This buffer is all zeros before and
# after.
function is_any_module_fold_deviant(;
    query_gene_index_per_stored::AbstractVector{<:Integer},
    UMIs_per_stored::AbstractVector{<:Integer},
    chunked_query_gene_instances::ChunkedGeneInstances,
    actual_UMIs_per_chunk_instance::AbstractVector{UInt32},
    module_UMIs_per_total_found_module::AbstractVector{<:Unsigned},
    block_index_per_total_found_module::AbstractVector{<:Integer},
    metacell_block_index::Integer,
    is_own::Bool,
    scale::Real,
    native_min_fold_ratio::AbstractFloat,
    foreign_min_fold_ratio::AbstractFloat,
    outlier_UMIs_regularization::AbstractFloat,
    outlier_min_significant_UMIs::Integer,
)::Bool
    @assert length(block_index_per_total_found_module) == length(module_UMIs_per_total_found_module)
    @assert chunked_query_gene_instances.n_instances == length(module_UMIs_per_total_found_module)
    own_factor = is_own ? 1.0 : 0.0
    scale = Float64(scale)
    regularization = Float64(outlier_UMIs_regularization)
    native_min_fold_ratio = Float64(native_min_fold_ratio)
    foreign_min_fold_ratio = Float64(foreign_min_fold_ratio)
    min_significant_UMIs = Float64(outlier_min_significant_UMIs)
    metacell_block_index = eltype(block_index_per_total_found_module)(metacell_block_index)

    n_flagged_modules = 0
    for chunk_index in 1:(chunked_query_gene_instances.n_chunks)
        add_chunk_instance_UMIs!(
            actual_UMIs_per_chunk_instance,
            chunked_query_gene_instances;
            chunk_index,
            gene_index_per_stored = query_gene_index_per_stored,
            UMIs_per_stored,
        )

        total_found_module_indices = chunk_instances(chunked_query_gene_instances, chunk_index)
        @views actual_UMIs_per_instance = actual_UMIs_per_chunk_instance[1:length(total_found_module_indices)]
        @views module_UMIs_per_instance = module_UMIs_per_total_found_module[total_found_module_indices]
        @views block_index_per_instance = block_index_per_total_found_module[total_found_module_indices]
        @check_turbo_vector(actual_UMIs_per_instance)
        @check_turbo_vector(module_UMIs_per_instance)
        @check_turbo_vector(block_index_per_instance)
        @turbo for instance_position in eachindex(actual_UMIs_per_instance)
            actual_UMIs = Float64(actual_UMIs_per_instance[instance_position])
            actual_UMIs_per_instance[instance_position] = UInt32(0)
            expected_UMIs = (Float64(module_UMIs_per_instance[instance_position]) - own_factor * actual_UMIs) * scale
            min_fold_ratio = ifelse(
                block_index_per_instance[instance_position] == metacell_block_index,
                native_min_fold_ratio,
                foreign_min_fold_ratio,
            )
            is_flagged =
                is_outlier_fold(actual_UMIs, expected_UMIs, min_fold_ratio, regularization, min_significant_UMIs)
            n_flagged_modules += ifelse(is_flagged, 1, 0)
        end
    end
    return n_flagged_modules > 0
end

"""
    function compute_vector_of_correlation_between_cells_and_projected_metacells!(;
        atlas_daf::DafReader,
        query_daf::DafWriter,
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        overwrite::Bool = $(DEFAULT.overwrite),
    )::Nothing

Compute and set (in query) [`vector_of_correlation_between_cells_and_projected_metacells_per_gene`](@ref).

# Query

$(CONTRACT1)

# Atlas

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(;
    name = "query_daf",
    axes = [gene_axis(RequiredInput), cell_axis(RequiredInput)],
    data = [
        vector_of_is_excluded_per_cell(RequiredInput),
        vector_of_is_excluded_per_gene(RequiredInput),
        vector_of_projected_metacell_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        vector_of_total_UMIs_per_cell(RequiredInput),
        vector_of_correlation_between_cells_and_projected_metacells_per_gene(CreatedOutput),
    ],
) Contract(
    name = "atlas_daf",
    axes = [metacell_axis(RequiredInput), gene_axis(RequiredInput)],
    data = [
        vector_of_is_excluded_per_gene(RequiredInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
        vector_of_total_UMIs_per_metacell(RequiredInput),
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_is_lateral_per_gene(RequiredInput),
    ],
) function compute_vector_of_correlation_between_cells_and_projected_metacells!(;  # UNTESTED
    query_daf::DafWriter,
    atlas_daf::DafReader,
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_CELLS,
    overwrite::Bool = false,
)::Nothing
    @assert gene_fraction_regularization > 0
    gene_fraction_regularization = Float32(gene_fraction_regularization)
    n_genes_in_atlas = axis_length(atlas_daf, "gene")
    n_genes_in_query = axis_length(query_daf, "gene")

    # Only the atlas marker genes are correlated (the consumed mean uses a subset); zero for non-marker genes.
    query_included_genes = get_query(query_daf, "@ gene [ ! is_excluded ]")
    atlas_included_genes = get_query(atlas_daf, "@ gene [ is_marker ]")
    common_included_genes = intersect(query_included_genes, atlas_included_genes)
    n_common_included_genes = length(common_included_genes)

    @debug "Common included genes: $(n_common_included_genes)" *
           " ($(percent(n_common_included_genes, n_genes_in_atlas)) out of $(n_genes_in_atlas) atlas genes" *
           ", $(percent(n_common_included_genes, n_genes_in_query)) out of $(n_genes_in_query) query genes)" _group =
        :mcs_results

    indices_of_common_included_atlas_genes = axis_indices(atlas_daf, "gene", common_included_genes)
    indices_of_common_included_query_genes = axis_indices(query_daf, "gene", common_included_genes)

    indices_of_included_query_cells = query_daf["@ cell [ ! is_excluded ] : index"].array

    UMIs_per_gene_per_query_cell = get_matrix(query_daf, "gene", "cell", "UMIs").array
    require_sparse_matrix(query_daf, "gene", "cell", "UMIs", UMIs_per_gene_per_query_cell)
    total_UMIs_per_query_cell = plain_array(get_vector(query_daf, "cell", "total_UMIs"))

    projected_metacell_per_query_cell = plain_array(get_vector(query_daf, "cell", "projected_metacell"))
    atlas_metacell_index_per_query_cell =
        axis_indices(atlas_daf, "metacell", projected_metacell_per_query_cell; allow_empty = true, allow_missing = true)

    UMIs_per_atlas_gene_per_atlas_metacell = get_matrix(atlas_daf, "gene", "metacell", "UMIs").array
    total_UMIs_per_atlas_metacell = plain_array(get_vector(atlas_daf, "metacell", "total_UMIs"))

    # All included query cells form a single block, each mapped to its projected atlas metacell (cells without one do
    # not participate); the kernel then correlates each gene over these cells against their projected metacells.
    n_query_cells = axis_length(query_daf, "cell")
    own_block_index_per_query_cell = zeros(Int, n_query_cells)
    own_block_index_per_query_cell[indices_of_included_query_cells] .= 1

    correlation_between_cells_and_projected_metacells_per_query_gene_per_group = zeros(Float32, n_genes_in_query, 1)

    own_block_reference_correlation_per_gene_per_block!(
        correlation_between_cells_and_projected_metacells_per_query_gene_per_group,
        own_block_index_per_query_cell,
        trues(1, 1),
        UMIs_per_gene_per_query_cell,
        total_UMIs_per_query_cell,
        atlas_metacell_index_per_query_cell,
        UMIs_per_atlas_gene_per_atlas_metacell,
        total_UMIs_per_atlas_metacell,
        indices_of_common_included_query_genes,
        indices_of_common_included_atlas_genes,
        gene_fraction_regularization;
        name = "correlation_between_cells_and_projected_metacells",
    )
    correlation_between_cells_and_projected_metacells_per_query_gene =
        vec(correlation_between_cells_and_projected_metacells_per_query_gene_per_group)

    set_vector!(
        query_daf,
        "gene",
        "correlation_between_cells_and_projected_metacells",
        bestify(correlation_between_cells_and_projected_metacells_per_query_gene);
        overwrite,
    )

    atlas_pertinent_markers = atlas_daf["@ gene [ is_marker & ! is_lateral ]"].array
    common_pertinent_markers = intersect(atlas_pertinent_markers, common_included_genes)
    index_in_query_per_common_pertinent_marker = axis_indices(query_daf, "gene", common_pertinent_markers)

    if query_daf isa DataAxesFormats.Contracts.ContractDaf
        query_daf = query_daf.daf
    end
    if atlas_daf isa DataAxesFormats.Contracts.ContractDaf
        atlas_daf = atlas_daf.daf
    end
    if query_daf === atlas_daf
        qualifier = "self"
    else
        qualifier = "common"
    end
    @debug (
        "Mean correlation of $(qualifier) pertinent marker genes between cells and their projected metacells: " *
        "$(mean(correlation_between_cells_and_projected_metacells_per_query_gene[
            index_in_query_per_common_pertinent_marker
        ]))"
    ) _group = :mcs_results

    return nothing
end

"""
    compute_matrix_of_correlation_between_neighborhood_cells_and_projected_metacells_per_gene_per_projected_block!(
        query_daf::DafWriter,
        atlas_daf::DafReader,
        gene_fraction_regularization::AbstractFloat = $(DEFAULT.gene_fraction_regularization),
        min_neighborhood_query_cells::Integer = $(DEFAULT.min_neighborhood_query_cells),
        overwrite::Bool = false,
    )::Nothing

Compute and set
[`matrix_of_correlation_between_neighborhood_cells_and_projected_metacells_per_gene_per_projected_block`](@ref). If
there are less than `min_neighborhood_query_cells`, we set this to zero. This will create [`projected_block_axis`](@ref)
in the `query_daf` if necessary.

# Query

$(CONTRACT1)

# Atlas

$(CONTRACT2)
"""
@logged :mcs_ops @computation Contract(
    name = "query_daf",
    axes = [gene_axis(RequiredInput), cell_axis(RequiredInput), projected_block_axis(GuaranteedOutput)],
    data = [
        vector_of_is_excluded_per_gene(RequiredInput),
        vector_of_total_UMIs_per_cell(RequiredInput),
        vector_of_projected_metacell_per_cell(RequiredInput),
        vector_of_projected_block_per_cell(RequiredInput),
        matrix_of_UMIs_per_gene_per_cell(RequiredInput),
        matrix_of_correlation_between_neighborhood_cells_and_projected_metacells_per_gene_per_projected_block(
            CreatedOutput,
        ),
    ],
) Contract(
    name = "atlas_daf",
    axes = [block_axis(RequiredInput), metacell_axis(RequiredInput), gene_axis(RequiredInput)],
    data = [
        vector_of_is_excluded_per_gene(RequiredInput),
        vector_of_is_lateral_per_gene(RequiredInput),
        vector_of_is_marker_per_gene(RequiredInput),
        vector_of_total_UMIs_per_metacell(RequiredInput),
        matrix_of_is_in_neighborhood_per_block_per_block(RequiredInput),
        matrix_of_is_neighborhood_marker_per_gene_per_block(OptionalInput),
        matrix_of_UMIs_per_gene_per_metacell(RequiredInput),
    ],
) function compute_matrix_of_correlation_between_neighborhood_cells_and_projected_metacells_per_gene_per_projected_block!(;  # UNTESTED
    query_daf::DafWriter,
    atlas_daf::DafReader,
    gene_fraction_regularization::AbstractFloat = GENE_FRACTION_REGULARIZATION_FOR_CELLS,
    min_neighborhood_query_cells::Integer = 30,
    overwrite::Bool = false,
    bin::Maybe{Integer} = nothing,
)::Nothing
    @assert 0 < gene_fraction_regularization <= 1
    gene_fraction_regularization = Float32(gene_fraction_regularization)
    @assert min_neighborhood_query_cells > 1

    if has_axis(query_daf, "projected_block")
        @assert is_equal_array(axis_vector(atlas_daf, "block"), axis_vector(query_daf, "projected_block"))
    else
        copy_axis!(source = atlas_daf, destination = query_daf, axis = "block", rename = "projected_block"; overwrite)
    end

    n_atlas_blocks = axis_length(atlas_daf, "block")
    n_genes_in_atlas = axis_length(atlas_daf, "gene")
    n_genes_in_query = axis_length(query_daf, "gene")

    name_per_atlas_block = axis_vector(atlas_daf, "block")
    # Only the atlas marker genes are correlated (the consumed mean uses a subset); zero for non-marker genes.
    query_included_genes = get_query(query_daf, "@ gene [ ! is_excluded ]")
    atlas_included_genes = get_query(atlas_daf, "@ gene [ is_marker ]")
    common_included_genes = intersect(query_included_genes, atlas_included_genes)
    n_common_included_genes = length(common_included_genes)

    @debug "Common included genes: $(n_common_included_genes)" *
           " ($(percent(n_common_included_genes, n_genes_in_atlas)) out of $(n_genes_in_atlas) atlas genes" *
           ", $(percent(n_common_included_genes, n_genes_in_query)) out of $(n_genes_in_query) query genes)" _group =
        :mcs_results

    indices_of_common_included_atlas_genes = axis_indices(atlas_daf, "gene", common_included_genes)
    indices_of_common_included_query_genes = axis_indices(query_daf, "gene", common_included_genes)

    UMIs_per_gene_per_query_cell = get_matrix(query_daf, "gene", "cell", "UMIs").array
    require_sparse_matrix(query_daf, "gene", "cell", "UMIs", UMIs_per_gene_per_query_cell)
    total_UMIs_per_query_cell = plain_array(get_vector(query_daf, "cell", "total_UMIs"))

    projected_metacell_per_query_cell = plain_array(get_vector(query_daf, "cell", "projected_metacell"))
    atlas_metacell_index_per_query_cell =
        axis_indices(atlas_daf, "metacell", projected_metacell_per_query_cell; allow_empty = true, allow_missing = true)

    projected_block_per_query_cell = plain_array(get_vector(query_daf, "cell", "projected_block"))
    atlas_block_index_per_query_cell =
        axis_indices(atlas_daf, "block", projected_block_per_query_cell; allow_empty = true, allow_missing = true)

    UMIs_per_atlas_gene_per_atlas_metacell = get_matrix(atlas_daf, "gene", "metacell", "UMIs").array
    total_UMIs_per_atlas_metacell = plain_array(get_vector(atlas_daf, "metacell", "total_UMIs"))

    is_lateral_per_atlas_gene = plain_array(get_vector(atlas_daf, "gene", "is_lateral"))
    is_lateral_per_common_included_gene = is_lateral_per_atlas_gene[indices_of_common_included_atlas_genes]

    is_marker_per_atlas_gene = plain_array(get_vector(atlas_daf, "gene", "is_marker"))
    is_marker_per_common_included_gene = is_marker_per_atlas_gene[indices_of_common_included_atlas_genes]
    is_pertinent_marker_per_common_included_gene =
        is_marker_per_common_included_gene .& .! is_lateral_per_common_included_gene

    is_in_neighborhood_per_other_block_per_base_block =
        plain_array(get_matrix(atlas_daf, "block", "block", "is_in_neighborhood"))
    is_neighborhood_marker_per_atlas_gene_per_atlas_block =
        get_matrix(atlas_daf, "gene", "block", "is_neighborhood_marker"; default = nothing)
    if is_neighborhood_marker_per_atlas_gene_per_atlas_block !== nothing
        is_neighborhood_marker_per_atlas_gene_per_atlas_block =
            plain_array(is_neighborhood_marker_per_atlas_gene_per_atlas_block)
    end

    correlation_between_neighborhood_query_cells_and_projected_metacells_per_query_gene_per_atlas_block =
        zeros(Float32, n_genes_in_query, n_atlas_blocks)

    mean_pertinent_marker_genes_correlation_per_atlas_block = nothing

    mean_neighborhood_pertinent_markers_correlation_per_atlas_block = nothing

    is_in_bin_per_common_included_gene = nothing
    is_in_bin_pertinent_marker_per_common_included_gene = nothing
    is_out_bin_pertinent_marker_per_common_included_gene = nothing

    in_bin_mean_pertinent_markers_correlation_per_atlas_block = nothing
    out_bin_mean_pertinent_markers_correlation_per_atlas_block = nothing

    in_bin_mean_neighborhood_pertinent_markers_correlation_per_atlas_block = nothing
    out_bin_mean_neighborhood_pertinent_markers_correlation_per_atlas_block = nothing

    if bin === nothing
        mean_pertinent_marker_genes_correlation_per_atlas_block = zeros(Float32, n_atlas_blocks)
        if is_neighborhood_marker_per_atlas_gene_per_atlas_block !== nothing
            mean_neighborhood_pertinent_markers_correlation_per_atlas_block = zeros(Float32, n_atlas_blocks)
        end

    else
        if atlas_daf isa DataAxesFormats.Contracts.ContractDaf
            daf = atlas_daf.daf
        else
            daf = atlas_daf
        end
        is_in_bin_per_atlas_gene = plain_array(get_vector(daf, "gene", "bin")) .== bin
        is_in_bin_per_common_included_gene = is_in_bin_per_atlas_gene[indices_of_common_included_atlas_genes]
        @assert any(is_in_bin_per_common_included_gene)
        @assert !all(is_in_bin_per_common_included_gene)

        is_in_bin_pertinent_marker_per_common_included_gene =
            is_pertinent_marker_per_common_included_gene .& is_in_bin_per_common_included_gene
        is_out_bin_pertinent_marker_per_common_included_gene =
            is_pertinent_marker_per_common_included_gene .& .!is_in_bin_per_common_included_gene
        @assert any(is_in_bin_pertinent_marker_per_common_included_gene)
        @assert any(is_out_bin_pertinent_marker_per_common_included_gene)

        in_bin_mean_pertinent_markers_correlation_per_atlas_block = zeros(Float32, n_atlas_blocks)
        out_bin_mean_pertinent_markers_correlation_per_atlas_block = zeros(Float32, n_atlas_blocks)
        if is_neighborhood_marker_per_atlas_gene_per_atlas_block !== nothing
            in_bin_mean_neighborhood_pertinent_markers_correlation_per_atlas_block = zeros(Float32, n_atlas_blocks)
            out_bin_mean_neighborhood_pertinent_markers_correlation_per_atlas_block = zeros(Float32, n_atlas_blocks)
        end
    end

    # Correlate each query gene's expression across each atlas block's neighborhood query cells against those cells'
    # projected metacells, filling the (gene, block) matrix. Each query cell's own block is the atlas block it projected
    # onto, so it is in the neighborhoods of the atlas blocks whose neighborhood includes that block; a cell without a
    # projected metacell or block participates in none.
    own_block_index_per_query_cell = Int[
        atlas_metacell_index > 0 ? atlas_block_index : 0 for (atlas_block_index, atlas_metacell_index) in
        zip(atlas_block_index_per_query_cell, atlas_metacell_index_per_query_cell)
    ]
    n_neighborhood_query_cells_per_atlas_block = n_neighborhood_cells_per_target_block(
        own_block_index_per_query_cell,
        is_in_neighborhood_per_other_block_per_base_block,
    )

    own_block_reference_correlation_per_gene_per_block!(
        correlation_between_neighborhood_query_cells_and_projected_metacells_per_query_gene_per_atlas_block,
        own_block_index_per_query_cell,
        is_in_neighborhood_per_other_block_per_base_block,
        UMIs_per_gene_per_query_cell,
        total_UMIs_per_query_cell,
        atlas_metacell_index_per_query_cell,
        UMIs_per_atlas_gene_per_atlas_metacell,
        total_UMIs_per_atlas_metacell,
        indices_of_common_included_query_genes,
        indices_of_common_included_atlas_genes,
        gene_fraction_regularization;
        min_block_cells = min_neighborhood_query_cells,
        name = "correlation_between_neighborhood_cells_and_projected_metacells_per_gene_per_projected_block",
    )

    if mean_neighborhood_pertinent_markers_correlation_per_atlas_block === nothing &&
       in_bin_mean_neighborhood_pertinent_markers_correlation_per_atlas_block === nothing
        is_neighborhood_pertinent_marker_per_common_included_gene = nothing
        is_in_bin_neighborhood_pertinent_marker_per_common_included_gene = nothing
        is_out_bin_neighborhood_pertinent_marker_per_common_included_gene = nothing
    else
        is_neighborhood_pertinent_marker_per_common_included_gene = BitVector(undef, n_common_included_genes)
        if in_bin_mean_neighborhood_pertinent_markers_correlation_per_atlas_block === nothing
            is_in_bin_neighborhood_pertinent_marker_per_common_included_gene = nothing
            is_out_bin_neighborhood_pertinent_marker_per_common_included_gene = nothing
        else
            is_in_bin_neighborhood_pertinent_marker_per_common_included_gene = BitVector(undef, n_common_included_genes)
            is_out_bin_neighborhood_pertinent_marker_per_common_included_gene =
                BitVector(undef, n_common_included_genes)
        end
    end

    for atlas_block_index in 1:n_atlas_blocks
        n_neighborhood_query_cells = n_neighborhood_query_cells_per_atlas_block[atlas_block_index]
        if n_neighborhood_query_cells < min_neighborhood_query_cells
            if n_neighborhood_query_cells > 0
                @warn (
                    "Ignoring too few query cells: $(n_neighborhood_query_cells) for the neighborhood of the atlas" *
                    " block: $(name_per_atlas_block[atlas_block_index])"
                )
            end

        else
            if is_neighborhood_pertinent_marker_per_common_included_gene !== nothing
                is_neighborhood_pertinent_marker_per_common_included_gene .=
                    is_neighborhood_marker_per_atlas_gene_per_atlas_block[
                        indices_of_common_included_atlas_genes,
                        atlas_block_index,
                    ] .& .! is_lateral_per_common_included_gene
                if !any(is_neighborhood_pertinent_marker_per_common_included_gene)
                    n_block_neighborhood_markers =
                        sum(@view(is_neighborhood_marker_per_atlas_gene_per_atlas_block[:, atlas_block_index]))
                    n_common_included_block_neighborhood_markers = sum(
                        @view(
                            is_neighborhood_marker_per_atlas_gene_per_atlas_block[
                                indices_of_common_included_atlas_genes,
                                atlas_block_index,
                            ]
                        ),
                    )
                    n_common_included_lateral = sum(is_lateral_per_common_included_gene)
                    @warn (
                        "Skipping atlas block: $(name_per_atlas_block[atlas_block_index]): no non-lateral" *
                        " neighborhood markers\n" *
                        "  block neighborhood markers: $(n_block_neighborhood_markers)\n" *
                        "  common+included block neighborhood markers:" *
                        " $(n_common_included_block_neighborhood_markers)\n" *
                        "  common+included lateral genes: $(n_common_included_lateral)\n" *
                        "  common+included genes: $(length(indices_of_common_included_atlas_genes))"
                    )
                    continue
                end

                if is_in_bin_neighborhood_pertinent_marker_per_common_included_gene !== nothing
                    @. is_in_bin_neighborhood_pertinent_marker_per_common_included_gene =
                        is_neighborhood_pertinent_marker_per_common_included_gene & is_in_bin_per_common_included_gene
                    @. is_out_bin_neighborhood_pertinent_marker_per_common_included_gene =
                        is_neighborhood_pertinent_marker_per_common_included_gene & !is_in_bin_per_common_included_gene
                    @assert any(is_in_bin_neighborhood_pertinent_marker_per_common_included_gene)
                    @assert any(is_out_bin_neighborhood_pertinent_marker_per_common_included_gene)
                end
            end

            for (mean_per_atlas_block, is_in_mask_per_common_included_genes) in (
                (mean_pertinent_marker_genes_correlation_per_atlas_block, is_pertinent_marker_per_common_included_gene),
                (
                    mean_neighborhood_pertinent_markers_correlation_per_atlas_block,
                    is_neighborhood_pertinent_marker_per_common_included_gene,
                ),
                (
                    in_bin_mean_pertinent_markers_correlation_per_atlas_block,
                    is_in_bin_pertinent_marker_per_common_included_gene,
                ),
                (
                    out_bin_mean_pertinent_markers_correlation_per_atlas_block,
                    is_out_bin_pertinent_marker_per_common_included_gene,
                ),
                (
                    in_bin_mean_neighborhood_pertinent_markers_correlation_per_atlas_block,
                    is_in_bin_neighborhood_pertinent_marker_per_common_included_gene,
                ),
                (
                    out_bin_mean_neighborhood_pertinent_markers_correlation_per_atlas_block,
                    is_out_bin_neighborhood_pertinent_marker_per_common_included_gene,
                ),
            )
                if mean_per_atlas_block !== nothing
                    @assert is_in_mask_per_common_included_genes !== nothing
                    sum_correlations = 0.0
                    num_correlations = 0
                    for common_included_gene_position in 1:n_common_included_genes
                        if is_in_mask_per_common_included_genes[common_included_gene_position]
                            sum_correlations +=
                                correlation_between_neighborhood_query_cells_and_projected_metacells_per_query_gene_per_atlas_block[
                                    indices_of_common_included_query_genes[common_included_gene_position],
                                    atlas_block_index,
                                ]
                            num_correlations += 1
                        end
                    end
                    @assert num_correlations > 0
                    mean_per_atlas_block[atlas_block_index] = sum_correlations / num_correlations
                end
            end
        end
    end

    set_matrix!(
        query_daf,
        "gene",
        "projected_block",
        "correlation_between_neighborhood_cells_and_projected_metacells",
        bestify(correlation_between_neighborhood_query_cells_and_projected_metacells_per_query_gene_per_atlas_block);
        overwrite,
    )

    if query_daf isa DataAxesFormats.Contracts.ContractDaf
        query_daf = query_daf.daf
    end
    if atlas_daf isa DataAxesFormats.Contracts.ContractDaf
        atlas_daf = atlas_daf.daf
    end
    if query_daf === atlas_daf
        first_qualifier = "self"
        projected_qualifier = " self"
    else
        first_qualifier = "common"
        if bin === nothing
            projected_qualifier = ""
        else
            projected_qualifier = " cross"
        end
    end

    for (mean_per_atlas_block, second_qualifier) in (
        (mean_pertinent_marker_genes_correlation_per_atlas_block, ""),
        (mean_neighborhood_pertinent_markers_correlation_per_atlas_block, " neighborhood"),
        (in_bin_mean_pertinent_markers_correlation_per_atlas_block, " bin"),
        (out_bin_mean_pertinent_markers_correlation_per_atlas_block, " !bin"),
        (in_bin_mean_neighborhood_pertinent_markers_correlation_per_atlas_block, " bin neighborhood"),
        (out_bin_mean_neighborhood_pertinent_markers_correlation_per_atlas_block, " !bin neighborhood"),
    )
        if mean_per_atlas_block !== nothing
            @debug (
                "Mean correlation of $(first_qualifier)$(second_qualifier) pertinent marker genes between" *
                " neighborhood cells and their$(projected_qualifier) projected metacells: " *
                "$(mean(mean_per_atlas_block[mean_per_atlas_block .!= 0]))"
            ) _group = :mcs_results
        end
    end

    return nothing
end

end  # module
